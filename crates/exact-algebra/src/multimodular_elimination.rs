//! Output-sensitive multimodular elimination behind the exact solvers and kernels.
//!
//! The exact entry points of [`crate::linear_systems`] first try this route and keep
//! their fraction-free elimination as the fallback. Nothing here decides a rank from
//! primes alone; every result is either verified exactly over the integers or follows
//! from an explicit size bound.
//!
//! * Each row of a rational matrix is scaled by the least common multiple of its
//!   denominators, which changes neither the solutions nor the pivot columns.
//! * The integer matrix is reduced modulo word-size primes (just below `2^62`), with
//!   the pivot row of a column being the first remaining row with a nonzero entry,
//!   as in the exact elimination. The pivot columns of a prime form its *profile*.
//!   A modular rank is at most the true rank, and the true pivot columns come first
//!   in lexicographic order among all profiles of the same length, so primes with a
//!   worse profile (smaller rank, or lexicographically later columns) are discarded
//!   and a better profile restarts the reconstruction.
//! * Residues of the normalized reduced row-echelon columns are combined by the
//!   Chinese remainder theorem and turned into rationals by rational reconstruction,
//!   as soon as the accumulated modulus allows it (output-sensitive early
//!   termination).
//! * Every reconstructed kernel vector (one per free column, supported on that
//!   column and the pivot columns before it) is checked to be annihilated by the
//!   integer matrix. These vectors show that each free column depends on earlier
//!   columns over `Q`, so the rank over `Q` of every leading block of columns is at
//!   most the number of profile columns in it; the modular profile gives the
//!   opposite inequality. Hence the profile is the true one. A reconstructed
//!   solution of `A x = b` is likewise checked exactly. A solution supported on the
//!   true pivot columns is unique, so it equals the one the exact elimination
//!   returns (free variables zero).
//! * Inconsistency is reported only when a prime with the certified profile has a
//!   contradictory row: then `rank [A | b] >= rank A + 1` over `Q`.
//! * An augmented system that has free columns and no contradictory row modulo a prime
//!   is left to the fraction-free elimination at once: its profile could only be
//!   certified through the whole kernel basis, which the solvers do not return.
//! * Reconstruction is attempted on a geometric schedule of prime counts (see
//!   [`ReconstructionSchedule`]), not after every prime.
//! * For a kernel certificate, the pivot rows chosen by the exact elimination are
//!   taken from a prime with the certified profile when every row it skips vanishes on
//!   the pivot columns so far (so its residual is zero over `Q` too); otherwise the
//!   exact elimination decides. The inverse of the pivot minor is computed exactly by
//!   the caller: its entries have the size of the minor's determinant, where
//!   fraction-free elimination is already output-sized.
//!
//! A prime budget derived from Hadamard bounds stops the route; the caller then
//! falls back to the fraction-free elimination.

use super::Q;
use crate::chinese_remainder::ChineseRemainderAccumulator;
use crate::modular_arithmetic::PrimeField64;
use crate::primes::{DescendingPrimes, ValidatedPrime};
use crate::rational::{
    divide_big_rationals, lcm_bigint, least_common_denominator, reduced_big_rational,
};
use crate::rational_reconstruction::rational_reconstruction_with_bounds;
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Signed, Zero};
use std::cell::{Cell, RefCell};
use std::cmp::Ordering;
use std::sync::OnceLock;
use std::time::Instant;

/// Primes are taken in descending order from this bound; every prime used exceeds
/// `2^61`, so each contributes at least [`BITS_PER_PRIME`] bits to the modulus.
pub(crate) const PRIME_UPPER_BOUND: u64 = (1 << 62) - 1;
const BITS_PER_PRIME: u64 = 61;
const CACHED_PRIMES: usize = 64;
/// Primes allowed beyond the Hadamard count, for unlucky primes.
const EXTRA_PRIMES: u64 = 6;

fn cached_primes() -> &'static [ValidatedPrime] {
    static PRIMES: OnceLock<Vec<ValidatedPrime>> = OnceLock::new();
    PRIMES.get_or_init(|| {
        DescendingPrimes::new(PRIME_UPPER_BOUND)
            .take(CACHED_PRIMES)
            .collect()
    })
}

/// The descending stream of word-size primes below `2^62` used by this module
/// and the modular polynomial gcd (the first ones are computed once).
pub(crate) fn word_primes() -> impl Iterator<Item = ValidatedPrime> {
    let cached = cached_primes();
    let below = cached.last().map_or(PRIME_UPPER_BOUND, |p| p.get() - 1);
    cached.iter().copied().chain(DescendingPrimes::new(below))
}

/// Number of primes allowed to reach a modulus of `bits` bits.
fn prime_budget(bits: u64) -> usize {
    let budget = usize::try_from(bits / BITS_PER_PRIME + 1 + EXTRA_PRIMES).unwrap_or(usize::MAX);
    #[cfg(test)]
    let budget = tests::PRIME_LIMIT.with(|limit| limit.get().map_or(budget, |l| l.min(budget)));
    budget
}

/// An upper bound `e` on `log2 ||row||` (so `||row|| <= 2^e`) from the bit
/// lengths alone: every nonzero entry has `|x| < 2^b`, so
/// `||row||^2 < sum 4^(b_i) = 4^B s` with `B = max b_i` and
/// `s = sum 4^(b_i - B) <= count`, and `e = B + ceil(log2(s) / 2)`.  The sum
/// `s` is accumulated in `f64` with an upward safety factor (every term is a
/// power of two at least `2^-1022`, or replaced by that), so the bound only
/// overestimates, by less than one bit compared with the exact norm; it
/// avoids squaring every entry.
fn norm_exponent<'a>(
    entries: impl IntoIterator<Item = &'a BigInt>,
    extra: Option<&'a BigInt>,
) -> u64 {
    let bits: Vec<u64> = entries
        .into_iter()
        .chain(extra)
        .filter(|entry| !entry.is_zero())
        .map(BigInt::bits)
        .collect();
    let Some(&largest) = bits.iter().max() else {
        return 0;
    };
    let mut sum = 0.0f64;
    for &b in &bits {
        let gap = largest - b;
        sum += if gap >= 511 {
            f64::MIN_POSITIVE
        } else {
            // 4^(-gap) = 2^(-2 gap), exact for 2 gap <= 1022.
            f64::from_bits((1023 - 2 * gap) << 52)
        };
    }
    // Round up: the f64 sum may have rounded down by a few ulps.
    let sum = sum * (1.0 + 1e-12) + f64::MIN_POSITIVE;
    let half_log = (sum.log2() / 2.0 + 1e-12).ceil();
    largest + half_log.max(0.0) as u64
}

#[cfg(test)]
fn exact_norm_exponent<'a>(
    entries: impl IntoIterator<Item = &'a BigInt>,
    extra: Option<&'a BigInt>,
) -> u64 {
    let mut squared = BigInt::zero();
    for entry in entries.into_iter().chain(extra) {
        if !entry.is_zero() {
            squared += entry * entry;
        }
    }
    squared.bits().div_ceil(2)
}

/// Sum of the `count` largest exponents: a bound `2^result` on every minor of at
/// most `count` rows, by Hadamard's inequality (every factor is at least one).
fn largest_exponent_sum(mut exponents: Vec<u64>, count: usize) -> u64 {
    exponents.sort_unstable_by(|a, b| b.cmp(a));
    exponents.iter().take(count).sum()
}

/// Rows of residues, stored contiguously.
struct ResidueMatrix {
    rows: usize,
    width: usize,
    data: Vec<u64>,
}

impl ResidueMatrix {
    /// Reduce `rows`, keeping the listed columns (all columns if `columns` is `None`).
    fn reduce(field: &PrimeField64, rows: &[Vec<BigInt>], columns: Option<&[usize]>) -> Self {
        let width = columns.map_or_else(|| rows.first().map_or(0, Vec::len), <[usize]>::len);
        let mut data = Vec::with_capacity(rows.len() * width);
        for row in rows {
            match columns {
                None => data.extend(row.iter().map(|entry| field.reduce_bigint(entry))),
                Some(columns) => {
                    data.extend(columns.iter().map(|&c| field.reduce_bigint(&row[c])));
                }
            }
        }
        Self {
            rows: rows.len(),
            width,
            data,
        }
    }

    fn entry(&self, row: usize, column: usize) -> u64 {
        self.data[row * self.width + column]
    }
}

/// `floor(w 2^64 / p)` for a residue `w < p < 2^63`: Shoup's precomputed quotient,
/// which turns every later product by `w` into one high and two low multiplications.
#[inline]
fn shoup_quotient(w: u64, p: u64) -> u64 {
    ((u128::from(w) << 64) / u128::from(p)) as u64
}

/// `w v mod p` for residues `w, v < p < 2^63`, with `quotient = shoup_quotient(w, p)`.
/// The estimate `floor(quotient v / 2^64)` of `floor(w v / p)` is short by at most one,
/// so `w v - q p` lies in `[0, 2p)` and is computed exactly modulo `2^64`.
#[inline]
fn shoup_multiply(w: u64, quotient: u64, v: u64, p: u64) -> u64 {
    let q = ((u128::from(quotient) * u128::from(v)) >> 64) as u64;
    let r = w.wrapping_mul(v).wrapping_sub(q.wrapping_mul(p));
    if r >= p {
        r - p
    } else {
        r
    }
}

/// Forward elimination modulo a prime.
struct ModularEchelon {
    /// Pivot columns in ascending order.
    pivots: Vec<usize>,
    /// For each pivot, the position (in the current row order) of the chosen row.
    positions: Vec<usize>,
    /// Physical row at each position; the first `pivots.len()` are the pivot rows.
    order: Vec<usize>,
}

/// Forward elimination over the first `pivot_columns` columns (later columns are carried
/// along). The pivot row of a column is the first remaining row, in the current order,
/// with a nonzero entry; it is swapped into place, as in the exact elimination. Pivot
/// rows are normalized to a leading one.
fn forward_eliminate(
    field: &PrimeField64,
    matrix: &mut ResidueMatrix,
    pivot_columns: usize,
) -> ModularEchelon {
    let (rows, width) = (matrix.rows, matrix.width);
    let modulus = field.modulus();
    debug_assert!(modulus < 1 << 63);
    let mut order: Vec<usize> = (0..rows).collect();
    let mut pivots = Vec::new();
    let mut positions = Vec::new();
    let mut support: Vec<usize> = Vec::with_capacity(width);
    let mut values: Vec<u64> = Vec::with_capacity(width);
    for column in 0..pivot_columns {
        let k = pivots.len();
        if k == rows {
            break;
        }
        let Some(position) = (k..rows).find(|&position| matrix.entry(order[position], column) != 0)
        else {
            continue;
        };
        order.swap(k, position);
        let start = order[k] * width;
        let inverse = field
            .inverse(matrix.data[start + column])
            .expect("a nonzero residue modulo a prime is invertible");
        matrix.data[start + column] = 1;
        support.clear();
        values.clear();
        for j in column + 1..width {
            let entry = &mut matrix.data[start + j];
            if *entry != 0 {
                *entry = field.mul(*entry, inverse);
                support.push(j);
                values.push(*entry);
            }
        }
        for &target in &order[k + 1..] {
            let target_start = target * width;
            let factor = matrix.data[target_start + column];
            if factor == 0 {
                continue;
            }
            matrix.data[target_start + column] = 0;
            let factor_quotient = shoup_quotient(factor, modulus);
            for (&j, &value) in support.iter().zip(&values) {
                let entry = &mut matrix.data[target_start + j];
                *entry = field.sub(
                    *entry,
                    shoup_multiply(factor, factor_quotient, value, modulus),
                );
            }
        }
        pivots.push(column);
        positions.push(position);
    }
    ModularEchelon {
        pivots,
        positions,
        order,
    }
}

/// Column `column` of the normalized reduced row-echelon form, restricted to the pivot
/// rows, by back substitution in the forward echelon form.
fn reduced_column(
    field: &PrimeField64,
    matrix: &ResidueMatrix,
    echelon: &ModularEchelon,
    column: usize,
) -> Vec<u64> {
    let rank = echelon.pivots.len();
    let mut values = vec![0u64; rank];
    for i in (0..rank).rev() {
        let row = echelon.order[i];
        let mut value = matrix.entry(row, column);
        for j in i + 1..rank {
            let coefficient = matrix.entry(row, echelon.pivots[j]);
            if coefficient != 0 && values[j] != 0 {
                value = field.sub(value, field.mul(coefficient, values[j]));
            }
        }
        values[i] = value;
    }
    values
}

/// Profiles ordered from best to worst: larger rank first, then lexicographically
/// smaller pivot columns.
fn compare_profiles(candidate: &[usize], best: &[usize]) -> Ordering {
    best.len()
        .cmp(&candidate.len())
        .then_with(|| candidate.cmp(best))
}

/// When to attempt rational reconstruction of an accumulator: after the first prime and
/// then whenever the number of combined primes has grown by a quarter (at least one),
/// and always at the last prime of the budget.
///
/// An attempt costs a rational reconstruction per value up to the first failure, each
/// quadratic in the size of the modulus, so attempting after every prime makes large
/// outputs (hundreds of primes) cost cubically in the prime count. With geometric
/// attempts the reconstruction work is within a constant factor of one successful
/// attempt, and at most a quarter more primes than necessary are reduced.
#[derive(Debug, Clone, Copy)]
struct ReconstructionSchedule {
    combined: usize,
    next_attempt: usize,
}

impl ReconstructionSchedule {
    const fn new() -> Self {
        Self {
            combined: 0,
            next_attempt: 1,
        }
    }

    /// Record one more combined prime; whether to attempt a reconstruction now.
    fn record_prime(&mut self, last_prime: bool) -> bool {
        self.combined += 1;
        if self.combined >= self.next_attempt {
            self.next_attempt = self.combined + (self.combined / 4).max(1);
            return true;
        }
        last_prime
    }
}

/// Rational reconstruction of every residue with the symmetric bound
/// `floor(sqrt((modulus - 1) / 2))`. With `common_denominator`, each residue is first
/// multiplied by the common denominator of the earlier values, which usually turns it
/// into a small integer. The results are candidates only; callers verify them.
fn reconstruct_rationals(
    residues: &[BigInt],
    modulus: &BigInt,
    common_denominator: bool,
) -> Option<Vec<Q>> {
    if residues.is_empty() {
        return Some(Vec::new());
    }
    let bound: BigInt = ((modulus - 1u8) / 2u8).sqrt();
    if bound.is_zero() {
        return None;
    }
    let half = modulus / 2u8;
    let mut denominator = BigInt::one();
    let mut values = Vec::with_capacity(residues.len());
    for residue in residues {
        if residue.is_zero() {
            values.push(Q::zero());
            continue;
        }
        if common_denominator {
            let scaled = if denominator.is_one() {
                residue.clone()
            } else {
                (residue * &denominator).mod_floor(modulus)
            };
            let centered = if scaled > half {
                &scaled - modulus
            } else {
                scaled.clone()
            };
            if centered.abs() <= bound {
                values.push(reduced_big_rational(centered, denominator.clone()));
                continue;
            }
            if let Ok(value) = rational_reconstruction_with_bounds(&scaled, modulus, &bound, &bound)
            {
                let value = divide_big_rationals(&value, &Q::from_integer(denominator.clone()));
                denominator = lcm_bigint(&denominator, value.denom());
                values.push(value);
                continue;
            }
        }
        let value = rational_reconstruction_with_bounds(residue, modulus, &bound, &bound).ok()?;
        if common_denominator {
            denominator = lcm_bigint(&denominator, value.denom());
        }
        values.push(value);
    }
    Some(values)
}

/// The former [`reconstruct_rationals`] with num-integer gcds, kept as the test oracle.
#[cfg(test)]
fn reconstruct_rationals_oracle(
    residues: &[BigInt],
    modulus: &BigInt,
    common_denominator: bool,
) -> Option<Vec<Q>> {
    if residues.is_empty() {
        return Some(Vec::new());
    }
    let bound: BigInt = ((modulus - 1u8) / 2u8).sqrt();
    if bound.is_zero() {
        return None;
    }
    let half = modulus / 2u8;
    let mut denominator = BigInt::one();
    let mut values = Vec::with_capacity(residues.len());
    for residue in residues {
        if residue.is_zero() {
            values.push(Q::zero());
            continue;
        }
        if common_denominator {
            let scaled = if denominator.is_one() {
                residue.clone()
            } else {
                (residue * &denominator).mod_floor(modulus)
            };
            let centered = if scaled > half {
                &scaled - modulus
            } else {
                scaled.clone()
            };
            if centered.abs() <= bound {
                values.push(Q::new(centered, denominator.clone()));
                continue;
            }
            if let Ok(value) = rational_reconstruction_with_bounds(&scaled, modulus, &bound, &bound)
            {
                let value = value / Q::from_integer(denominator.clone());
                denominator = denominator.lcm(value.denom());
                values.push(value);
                continue;
            }
        }
        let value = rational_reconstruction_with_bounds(residue, modulus, &bound, &bound).ok()?;
        if common_denominator {
            denominator = denominator.lcm(value.denom());
        }
        values.push(value);
    }
    Some(values)
}

/// Whether `sum_j row[c_j] * v_j = 0` for every row, with `vector` given by its support.
fn annihilates(rows: &[Vec<BigInt>], vector: &[(usize, Q)]) -> bool {
    let denominator = least_common_denominator(vector.iter().map(|(_, value)| value));
    let scaled: Vec<(usize, BigInt)> = vector
        .iter()
        .filter(|(_, value)| !value.is_zero())
        .map(|(column, value)| (*column, value.numer() * (&denominator / value.denom())))
        .collect();
    rows.iter().all(|row| {
        let mut total = BigInt::zero();
        for (column, value) in &scaled {
            let entry = &row[*column];
            if !entry.is_zero() {
                total += entry * value;
            }
        }
        total.is_zero()
    })
}

/// A rank profile certified by exact null vectors, with the kernel basis it implies
/// and, for an augmented system, the verified particular solution.
pub(super) struct CertifiedReduction {
    /// Pivot columns over `Q`.
    pub(super) pivots: Vec<usize>,
    /// One verified null vector per free column, in ascending order of free columns.
    pub(super) basis: Vec<Vec<Q>>,
    /// The solution with every free variable zero (augmented systems only).
    pub(super) solution: Option<Vec<Q>>,
    /// For each pivot, the position of the row chosen by the last prime (whose profile is
    /// the certified one), in its current row order (see [`ModularEchelon`]).
    pub(super) positions: Vec<usize>,
}

/// Outcome of the multimodular reduction.
pub(super) enum MultimodularOutcome {
    /// The profile is certified; for an augmented system the solution is verified.
    Certified(CertifiedReduction),
    /// The augmented system is inconsistent over `Q`.
    Inconsistent,
    /// No certificate within the prime budget; use the exact elimination.
    Undecided,
}

/// Per-profile reconstruction state.
struct ProfileState {
    pivots: Vec<usize>,
    free: Vec<usize>,
    kernel: ChineseRemainderAccumulator,
    kernel_schedule: ReconstructionSchedule,
    basis: Option<Vec<Vec<Q>>>,
    solution: Option<ChineseRemainderAccumulator>,
    solution_schedule: ReconstructionSchedule,
    verified_solution: Option<Vec<Q>>,
    /// A prime with this profile had a contradictory row.
    contradicted: bool,
}

impl ProfileState {
    fn new(pivots: Vec<usize>, columns: usize) -> Self {
        let free: Vec<usize> = (0..columns).filter(|c| !pivots.contains(c)).collect();
        let width = free
            .iter()
            .map(|&f| pivots.iter().take_while(|&&p| p < f).count())
            .sum();
        Self {
            pivots,
            free,
            kernel: ChineseRemainderAccumulator::new(width),
            kernel_schedule: ReconstructionSchedule::new(),
            basis: None,
            solution: None,
            solution_schedule: ReconstructionSchedule::new(),
            verified_solution: None,
            contradicted: false,
        }
    }

    /// The kernel basis from the accumulated residues, if it reconstructs and every
    /// vector is annihilated by `rows` (restricted to the first `columns` columns).
    fn certify_basis(&self, rows: &[Vec<BigInt>], columns: usize) -> Option<Vec<Vec<Q>>> {
        if self.kernel.modulus().is_one() && !self.kernel.residues().is_empty() {
            return None;
        }
        let residues = self.kernel.residues();
        let modulus = self.kernel.modulus();
        for common_denominator in [true, false] {
            let Some(values) = reconstruct_rationals(residues, modulus, common_denominator) else {
                continue;
            };
            let mut values = values.into_iter();
            let mut basis = Vec::with_capacity(self.free.len());
            let mut verified = true;
            for &f in &self.free {
                let mut support = vec![(f, Q::one())];
                for &p in self.pivots.iter().take_while(|&&p| p < f) {
                    support.push((p, values.next().expect("one residue per entry")));
                }
                if !annihilates(rows, &support) {
                    verified = false;
                    break;
                }
                let mut vector = vec![Q::zero(); columns];
                for (column, value) in support {
                    vector[column] = value;
                }
                basis.push(vector);
            }
            if verified {
                return Some(basis);
            }
        }
        None
    }

    /// The particular solution from the accumulated residues, if it reconstructs and
    /// satisfies the augmented system exactly.
    fn certify_solution(&self, rows: &[Vec<BigInt>], columns: usize) -> Option<Vec<Q>> {
        let accumulator = self.solution.as_ref()?;
        for common_denominator in [true, false] {
            let Some(values) = reconstruct_rationals(
                accumulator.residues(),
                accumulator.modulus(),
                common_denominator,
            ) else {
                continue;
            };
            let mut support: Vec<(usize, Q)> = self.pivots.iter().copied().zip(values).collect();
            support.push((columns, -Q::one()));
            if annihilates(rows, &support) {
                let mut solution = vec![Q::zero(); columns];
                for (column, value) in support.into_iter().take(self.pivots.len()) {
                    solution[column] = value;
                }
                return Some(solution);
            }
        }
        None
    }
}

/// A left null vector `y` of the coefficient matrix with `y . b != 0`, supported on the
/// pivot rows of a prime and one contradictory row, being reconstructed.
struct ContradictionState {
    /// The pivot rows, then the contradictory row.
    support: Vec<usize>,
    /// Residues of the multipliers of the pivot rows.
    multipliers: ChineseRemainderAccumulator,
    schedule: ReconstructionSchedule,
}

impl ContradictionState {
    /// Whether the reconstructed `y` (one for the contradictory row, minus the
    /// multipliers on the pivot rows) annihilates every coefficient column of `rows`
    /// but not the right-hand side: a proof that the system is inconsistent over `Q`.
    fn certifies_inconsistency(&self, rows: &[Vec<BigInt>], columns: usize) -> bool {
        let (contradiction, pivot_rows) = self.support.split_last().expect("nonempty support");
        for common_denominator in [true, false] {
            let Some(values) = reconstruct_rationals(
                self.multipliers.residues(),
                self.multipliers.modulus(),
                common_denominator,
            ) else {
                continue;
            };
            let denominator = least_common_denominator(&values);
            let mut weights: Vec<(usize, BigInt)> = pivot_rows
                .iter()
                .zip(&values)
                .filter(|(_, value)| !value.is_zero())
                .map(|(&row, value)| (row, -(value.numer() * (&denominator / value.denom()))))
                .collect();
            weights.push((*contradiction, denominator));
            let combination = |column: usize| {
                weights.iter().fold(BigInt::zero(), |acc, (row, weight)| {
                    let entry = &rows[*row][column];
                    if entry.is_zero() {
                        acc
                    } else {
                        acc + entry * weight
                    }
                })
            };
            if (0..columns).all(|column| combination(column).is_zero())
                && !combination(columns).is_zero()
            {
                return true;
            }
        }
        false
    }
}

/// Multipliers `l` with `sum_i l_i A[pivot_row_i, P] = A[contradiction, P]` modulo a
/// prime, from the original residues.
fn contradiction_multipliers(
    field: &PrimeField64,
    rows: &[Vec<BigInt>],
    pivots: &[usize],
    support: &[usize],
) -> Option<Vec<u64>> {
    let (contradiction, pivot_rows) = support.split_last()?;
    let rank = pivot_rows.len();
    let width = rank + 1;
    // Row j of the transposed system: sum_i A[R_i, p_j] l_i = A[c, p_j].
    let mut data = vec![0u64; rank * width];
    for (j, &column) in pivots.iter().enumerate() {
        for (i, &row) in pivot_rows.iter().enumerate() {
            data[j * width + i] = field.reduce_bigint(&rows[row][column]);
        }
        data[j * width + rank] = field.reduce_bigint(&rows[*contradiction][column]);
    }
    gauss_jordan_modular(field, &mut data, rank, width)?;
    Some((0..rank).map(|i| data[i * width + rank]).collect())
}

/// Gauss-Jordan elimination of a row-major `n x width` matrix whose first `n` columns
/// form a square block; afterwards that block is the identity. `None` if it is
/// singular modulo the prime.
fn gauss_jordan_modular(
    field: &PrimeField64,
    data: &mut [u64],
    n: usize,
    width: usize,
) -> Option<()> {
    let mut pivot_row: Vec<u64> = Vec::with_capacity(width);
    for column in 0..n {
        let pivot = (column..n).find(|&r| data[r * width + column] != 0)?;
        if pivot != column {
            for j in 0..width {
                data.swap(pivot * width + j, column * width + j);
            }
        }
        let inverse = field.inverse(data[column * width + column])?;
        for j in column..width {
            let entry = &mut data[column * width + j];
            *entry = field.mul(*entry, inverse);
        }
        pivot_row.clear();
        pivot_row.extend_from_slice(&data[column * width..(column + 1) * width]);
        for r in 0..n {
            if r == column {
                continue;
            }
            let factor = data[r * width + column];
            if factor == 0 {
                continue;
            }
            for j in column..width {
                if pivot_row[j] != 0 {
                    let entry = &mut data[r * width + j];
                    *entry = field.sub(*entry, field.mul(factor, pivot_row[j]));
                }
            }
        }
    }
    Some(())
}

/// Diagnostics of one call of the multimodular reduction, recorded only while
/// [`set_reduction_profiling`] is enabled on the calling thread.
#[derive(Debug, Clone)]
pub struct ReductionCallProfile {
    /// Number of matrix rows.
    pub rows: usize,
    /// Number of coefficient columns (excluding a right-hand side).
    pub columns: usize,
    /// Primes processed before the call returned.
    pub primes_used: usize,
    /// Prime budget derived from the Hadamard bound.
    pub prime_budget: usize,
    /// Total wall time of the call in nanoseconds.
    pub total_nanoseconds: u64,
    /// Time reducing the matrix modulo the primes and eliminating, in nanoseconds.
    pub modular_elimination_nanoseconds: u64,
    /// Outcome: `certified`, `inconsistent` or `undecided`.
    pub outcome: &'static str,
}

thread_local! {
    static REDUCTION_PROFILING: Cell<bool> = const { Cell::new(false) };
    static REDUCTION_PROFILES: RefCell<Vec<ReductionCallProfile>> = const { RefCell::new(Vec::new()) };
}

/// Enable or disable recording of [`ReductionCallProfile`] records on this thread
/// (off by default; the computation itself is unaffected).
///
/// The records are thread-local, so while profiling is enabled every parallel region
/// entered on this thread runs inline (see [`crate::parallel`]); otherwise the work of
/// worker threads would go unrecorded.
pub fn set_reduction_profiling(enabled: bool) {
    REDUCTION_PROFILING.with(|flag| flag.set(enabled));
}

/// Whether reduction profiling is enabled on the calling thread.
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
pub(crate) fn reduction_profiling_enabled() -> bool {
    REDUCTION_PROFILING.with(Cell::get)
}

/// Remove and return the records collected on this thread, in call order.
pub fn take_reduction_profiles() -> Vec<ReductionCallProfile> {
    REDUCTION_PROFILES.with(|records| std::mem::take(&mut *records.borrow_mut()))
}

/// Per-call counters of the reduction loop; inert unless profiling is enabled.
struct ReductionProbe {
    enabled: bool,
    primes_used: usize,
    elimination_nanoseconds: u128,
}

/// Certify the pivot columns of the first `columns` columns of the integer `rows`, with
/// the kernel basis, and (if `augmented`, the last column being a right-hand side) the
/// particular solution or the inconsistency of the system. Rows must all have
/// `columns + augmented as usize` entries.
pub(super) fn multimodular_reduction(
    rows: &[Vec<BigInt>],
    columns: usize,
    augmented: bool,
) -> MultimodularOutcome {
    if !REDUCTION_PROFILING.with(Cell::get) {
        let mut probe = ReductionProbe {
            enabled: false,
            primes_used: 0,
            elimination_nanoseconds: 0,
        };
        return multimodular_reduction_probed(rows, columns, augmented, &mut probe);
    }
    let mut probe = ReductionProbe {
        enabled: true,
        primes_used: 0,
        elimination_nanoseconds: 0,
    };
    let start = Instant::now();
    let outcome = multimodular_reduction_probed(rows, columns, augmented, &mut probe);
    let total_nanoseconds = u64::try_from(start.elapsed().as_nanos()).unwrap_or(u64::MAX);
    let row_exponents = rows
        .iter()
        .map(|row| norm_exponent(row, None))
        .collect::<Vec<_>>();
    let width = columns + usize::from(augmented);
    let needed_bits = 2 * largest_exponent_sum(row_exponents, rows.len().min(width)) + 2;
    REDUCTION_PROFILES.with(|records| {
        records.borrow_mut().push(ReductionCallProfile {
            rows: rows.len(),
            columns,
            primes_used: probe.primes_used,
            prime_budget: prime_budget(needed_bits),
            total_nanoseconds,
            modular_elimination_nanoseconds: u64::try_from(probe.elimination_nanoseconds)
                .unwrap_or(u64::MAX),
            outcome: match outcome {
                MultimodularOutcome::Certified(_) => "certified",
                MultimodularOutcome::Inconsistent => "inconsistent",
                MultimodularOutcome::Undecided => "undecided",
            },
        });
    });
    outcome
}

fn multimodular_reduction_probed(
    rows: &[Vec<BigInt>],
    columns: usize,
    augmented: bool,
    probe: &mut ReductionProbe,
) -> MultimodularOutcome {
    if super::integer_elimination::multimodular_route_disabled() || rows.is_empty() {
        return MultimodularOutcome::Undecided;
    }
    let width = columns + usize::from(augmented);
    debug_assert!(rows.iter().all(|row| row.len() == width));
    // Every reconstructed value is a ratio of two minors of the (augmented) matrix.
    let minor_bits = largest_exponent_sum(
        rows.iter().map(|row| norm_exponent(row, None)).collect(),
        rows.len().min(width),
    );
    let needed_bits = 2 * minor_bits + 2;
    let mut state: Option<ProfileState> = None;
    let mut contradiction: Option<ContradictionState> = None;
    let budget = prime_budget(needed_bits);
    for (prime_index, prime) in word_primes().take(budget).enumerate() {
        let last_prime = prime_index + 1 == budget;
        let eliminate_start = probe.enabled.then(Instant::now);
        probe.primes_used += 1;
        let field = PrimeField64::new(prime);
        let mut matrix = ResidueMatrix::reduce(&field, rows, None);
        let echelon = forward_eliminate(&field, &mut matrix, columns);
        if let Some(start) = eliminate_start {
            probe.elimination_nanoseconds += start.elapsed().as_nanos();
        }
        let rank = echelon.pivots.len();
        let profile_order = state.as_ref().map_or(Ordering::Less, |s| {
            compare_profiles(&echelon.pivots, &s.pivots)
        });
        match profile_order {
            Ordering::Greater => {}
            Ordering::Less => state = Some(ProfileState::new(echelon.pivots.clone(), columns)),
            Ordering::Equal => {}
        }
        let contradictory_position = if augmented {
            (rank..rows.len()).find(|&position| matrix.entry(echelon.order[position], columns) != 0)
        } else {
            None
        };
        // Full column rank modulo a prime is full column rank over Q, and then a
        // contradictory row proves rank [A | b] > rank A.
        if contradictory_position.is_some() && rank == columns {
            return MultimodularOutcome::Inconsistent;
        }
        // A system that looks consistent with free columns: certifying its profile takes
        // the whole kernel basis, whose entries are quotients of minors, although the
        // caller only wants the particular solution. The fraction-free elimination
        // computes just that and is cheaper (issue #113: recurrence fits with nullity
        // 10 to 30 spent most of their time reconstructing kernel bases).
        if augmented && rank < columns && contradictory_position.is_none() {
            return MultimodularOutcome::Undecided;
        }
        if profile_order != Ordering::Greater {
            let s = state.as_mut().expect("a profile was recorded");
            if s.basis.is_none() {
                let mut residues = Vec::with_capacity(s.kernel.residues().len());
                for &f in &s.free {
                    let column = reduced_column(&field, &matrix, &echelon, f);
                    let below = s.pivots.iter().take_while(|&&p| p < f).count();
                    residues.extend(column[..below].iter().map(|&v| field.neg(v)));
                }
                s.kernel
                    .combine_prime(&residues, prime)
                    .expect("distinct primes and matching widths");
                if s.kernel_schedule.record_prime(last_prime) {
                    s.basis = s.certify_basis(rows, columns);
                }
            }
            s.contradicted |= contradictory_position.is_some();
            // A contradictory row at the certified profile: rank [A | b] > rank A.
            if s.contradicted && s.basis.is_some() {
                return MultimodularOutcome::Inconsistent;
            }
        }
        if let Some(position) = contradictory_position {
            let mut support = echelon.order[..rank].to_vec();
            support.push(echelon.order[position]);
            if contradiction.as_ref().is_none_or(|c| c.support != support) {
                contradiction = Some(ContradictionState {
                    support,
                    multipliers: ChineseRemainderAccumulator::new(rank),
                    schedule: ReconstructionSchedule::new(),
                });
            }
            let c = contradiction
                .as_mut()
                .expect("a contradiction was recorded");
            let multipliers = contradiction_multipliers(&field, rows, &echelon.pivots, &c.support)
                .expect("the pivot rows have a nonzero pivot minor modulo this prime");
            c.multipliers
                .combine_prime(&multipliers, prime)
                .expect("distinct primes and matching widths");
            if c.schedule.record_prime(last_prime) && c.certifies_inconsistency(rows, columns) {
                return MultimodularOutcome::Inconsistent;
            }
            continue;
        }
        if profile_order == Ordering::Greater {
            continue;
        }
        let s = state.as_mut().expect("a profile was recorded");
        if augmented && s.verified_solution.is_none() {
            let values = reduced_column(&field, &matrix, &echelon, columns);
            s.solution
                .get_or_insert_with(|| ChineseRemainderAccumulator::new(rank))
                .combine_prime(&values, prime)
                .expect("distinct primes and matching widths");
            if s.solution_schedule.record_prime(last_prime) {
                s.verified_solution = s.certify_solution(rows, columns);
            }
        }
        if s.basis.is_some() && (!augmented || s.verified_solution.is_some()) {
            let s = state.take().expect("a profile was recorded");
            return MultimodularOutcome::Certified(CertifiedReduction {
                pivots: s.pivots,
                basis: s.basis.expect("certified"),
                solution: s.verified_solution,
                positions: echelon.positions,
            });
        }
    }
    MultimodularOutcome::Undecided
}

/// The pivot rows chosen by the exact elimination (first remaining row with a nonzero
/// entry, with row swaps) for the certified pivot columns `pivots`, from the choices
/// (`positions`) of a prime with that profile, or `None` if they are not certified.
///
/// A row chosen modulo a prime has a nonzero residual over `Q` as well. A row skipped
/// at step `k` must have a zero residual over `Q`; this is certified when the row
/// vanishes on the pivot columns `p_1, ..., p_k` (its bordered minor has a zero row).
/// Any other skip is left to the exact elimination. By induction on the steps the
/// exact elimination then makes the same choices, with the same row swaps.
fn certified_pivot_rows(
    rows: &[Vec<BigInt>],
    pivots: &[usize],
    positions: &[usize],
) -> Option<Vec<usize>> {
    let mut order: Vec<usize> = (0..rows.len()).collect();
    for (k, &position) in positions.iter().enumerate() {
        for &skipped in &order[k..position] {
            if pivots[..=k].iter().any(|&c| !rows[skipped][c].is_zero()) {
                return None;
            }
        }
        order.swap(k, position);
    }
    order.truncate(pivots.len());
    Some(order)
}

/// An upper bound on the operations charged by the exact kernel computation (Gauss-Jordan
/// elimination of `rows x columns`, the basis, and the elimination of the `rank x 2 rank`
/// augmented pivot minor with its inverse), for the given pivot columns.
fn kernel_operation_bound(rows: usize, columns: usize, pivots: &[usize]) -> u128 {
    let rank = pivots.len() as u128;
    let (rows, columns) = (rows as u128, columns as u128);
    let targets = rows.saturating_sub(1);
    let elimination: u128 = pivots
        .iter()
        .map(|&p| targets * (1 + columns - p as u128))
        .sum();
    let basis = (columns - rank) * rank;
    let minor_targets = rank.saturating_sub(1);
    let minor: u128 = (0..rank).map(|k| minor_targets * (1 + 2 * rank - k)).sum();
    elimination + basis + minor + rank * rank
}

/// A bound on the bit length (numerator and denominator in lowest terms) of every value
/// checked by the exact kernel computation of the row-scaled integer matrix `rows`
/// (`rows[r] = scales[r] * A[r]`, `scales` the least common multiples of the row
/// denominators).
///
/// After `k` pivots (pivot rows `R`, columns `P`) the Gauss-Jordan entries are, up to
/// sign, `b(R+r, P+j) / (s_r b(R, P))` in a remaining row and
/// `b(R_i, P_i) b(R, P with p_i -> j) / (s_(r_i) b(R_(i-1), P_(i-1)) b(R, P))` in pivot
/// row `i`; the elimination factors have the same shape with one more scale factor, and
/// the basis and inverse entries are quotients of two minors. Here `b` are minors of
/// the integer matrix, bounded by `2^h` (Hadamard). The same holds for the augmented
/// pivot minor `[A[R, P] | I]`, whose integer rows are dominated by `[B_r | s_r]`.
fn kernel_value_bit_bound(rows: &[Vec<BigInt>], scales: &[BigInt], columns: usize) -> u64 {
    let scale_bits = scales.iter().map(BigInt::bits).max().unwrap_or(0);
    let minor_bits = largest_exponent_sum(
        rows.iter()
            .zip(scales)
            .map(|(row, scale)| norm_exponent(row, Some(scale)))
            .collect(),
        rows.len().min(columns + 1),
    );
    2 * minor_bits + scale_bits + 2
}

/// The kernel basis, pivot columns and pivot rows of the kernel certificate by the
/// multimodular route; the caller adds the inverse of the pivot minor. `None` when the
/// exact route must decide (route disabled, limits not provably sufficient, a row
/// choice not certified, or no certificate within the prime budget).
///
/// The exact route charges an operation for every checked value and fails when a value
/// exceeds the bit limit. Every value it checks is a quotient of products of at most two
/// minors of the row-scaled integer matrix (or of the augmented pivot minor) and one row
/// scale, so [`kernel_value_bit_bound`] bounds all of them; the multimodular result is
/// used only when this bound and [`kernel_operation_bound`] fit the limits, so the exact
/// route would have succeeded with the same (unique) result.
pub(super) fn multimodular_kernel(
    a: &[Vec<Q>],
    columns: usize,
    max_operations: usize,
    max_coefficient_bits: u64,
) -> Option<MultimodularKernel> {
    if super::integer_elimination::multimodular_route_disabled() || a.is_empty() || columns == 0 {
        return None;
    }
    let (rows, scales) = crate::denominators::clear_matrix_row_denominators(a);
    if kernel_value_bit_bound(&rows, &scales, columns) > max_coefficient_bits {
        return None;
    }
    let MultimodularOutcome::Certified(reduction) = multimodular_reduction(&rows, columns, false)
    else {
        return None;
    };
    if kernel_operation_bound(rows.len(), columns, &reduction.pivots) > max_operations as u128 {
        return None;
    }
    let independent_rows = certified_pivot_rows(&rows, &reduction.pivots, &reduction.positions)?;
    Some(MultimodularKernel {
        basis: reduction.basis,
        pivot_columns: reduction.pivots,
        independent_rows,
    })
}

/// The part of a [`crate::linear_systems::RationalKernel`] certified by the multimodular route.
pub(super) struct MultimodularKernel {
    /// Kernel basis, one vector per free column in ascending order.
    pub(super) basis: Vec<Vec<Q>>,
    /// Pivot columns in ascending order.
    pub(super) pivot_columns: Vec<usize>,
    /// Pivot rows chosen by the exact elimination, one per pivot column.
    pub(super) independent_rows: Vec<usize>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::integer_elimination::{ForcedFallback, ForcedFractionFreeRoute};
    use crate::linear_systems::{
        rational_kernel_with_certificate, solve_full_rank_square_linear_system,
        solve_integer_fit_system, solve_linear_system_with_rank, RationalKernelLimits,
    };
    use std::cell::Cell;

    thread_local! {
        /// Test override of the prime budget of every multimodular computation.
        pub(super) static PRIME_LIMIT: Cell<Option<usize>> = const { Cell::new(None) };
    }

    /// Restores the default prime budget when dropped.
    struct PrimeLimit;

    impl PrimeLimit {
        fn set(limit: usize) -> Self {
            PRIME_LIMIT.with(|cell| cell.set(Some(limit)));
            Self
        }
    }

    impl Drop for PrimeLimit {
        fn drop(&mut self) {
            PRIME_LIMIT.with(|cell| cell.set(None));
        }
    }

    #[test]
    fn rational_reconstruction_matches_the_num_integer_oracle() {
        let mut rng = Rng(0x5EED_0F01);
        let primes = [
            (1u64 << 61) - 1,
            (1u64 << 62) - 57,
            (1u64 << 62) - 87,
            4_294_967_291,
        ];
        for round in 0..400 {
            let modulus = primes[..1 + round % 4]
                .iter()
                .fold(BigInt::one(), |product, prime| product * prime);
            let length = 1 + rng.next(8) as usize;
            let residues: Vec<BigInt> = (0..length)
                .map(|_| match rng.next(4) {
                    // Random residues: usually no bounded reconstruction.
                    0 => rng.big(140).mod_floor(&modulus),
                    1 => BigInt::zero(),
                    _ => {
                        let numerator = rng.big_random_size(1, 40);
                        let denominator = BigInt::from(1 + rng.next(1 << 20));
                        let inverse = denominator.extended_gcd(&modulus).x;
                        (numerator * inverse).mod_floor(&modulus)
                    }
                })
                .collect();
            for common_denominator in [true, false] {
                assert_eq!(
                    reconstruct_rationals(&residues, &modulus, common_denominator),
                    reconstruct_rationals_oracle(&residues, &modulus, common_denominator),
                    "round {round}"
                );
            }
        }
    }

    /// A small deterministic linear congruential generator.
    struct Rng(u64);

    impl Rng {
        fn next(&mut self, bound: u64) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (self.0 >> 33) % bound.max(1)
        }

        fn small(&mut self, radius: i64) -> i64 {
            self.next((2 * radius + 1) as u64) as i64 - radius
        }

        /// A signed integer of `offset + next(range)` bits at most.
        fn big_random_size(&mut self, offset: u64, range: u64) -> BigInt {
            let bits = offset + self.next(range);
            self.big(bits)
        }

        /// A signed integer of up to `bits` bits.
        fn big(&mut self, bits: u64) -> BigInt {
            let mut value = BigInt::zero();
            let mut remaining = bits;
            while remaining > 0 {
                let chunk = remaining.min(30);
                value = (value << chunk) + BigInt::from(self.next(1 << chunk));
                remaining -= chunk;
            }
            if self.next(2) == 0 {
                -value
            } else {
                value
            }
        }
    }

    fn q(value: i64) -> Q {
        Q::from_integer(value.into())
    }

    fn first_prime() -> BigInt {
        BigInt::from(cached_primes()[0].get())
    }

    fn second_prime() -> BigInt {
        BigInt::from(cached_primes()[1].get())
    }

    /// The kinds of entries of a random matrix.
    #[derive(Clone, Copy, Debug)]
    enum Entries {
        Small,
        Fractions,
        Huge,
        LargeDenominators,
    }

    /// A random matrix with zero rows and columns, repeated, scaled and combined rows.
    fn random_matrix(rng: &mut Rng, rows: usize, columns: usize, entries: Entries) -> Vec<Vec<Q>> {
        let zero_column = (columns > 0 && rng.next(4) == 0).then(|| rng.next(columns as u64));
        let mut matrix: Vec<Vec<Q>> = Vec::new();
        for r in 0..rows {
            let kind = rng.next(7);
            let row: Vec<Q> = if r >= 1 && kind == 0 {
                let source = rng.next(r as u64) as usize;
                let factor = Q::new(BigInt::from(rng.small(3) | 1), (1 + rng.next(3)).into());
                matrix[source].iter().map(|x| x * &factor).collect()
            } else if r >= 2 && kind == 1 {
                let (s, t) = (rng.next(r as u64) as usize, rng.next(r as u64) as usize);
                let (x, y) = (q(rng.small(3)), q(rng.small(3)));
                (0..columns)
                    .map(|c| &matrix[s][c] * &x + &matrix[t][c] * &y)
                    .collect()
            } else if kind == 2 && rng.next(3) == 0 {
                vec![Q::zero(); columns]
            } else {
                (0..columns)
                    .map(|c| {
                        if Some(c as u64) == zero_column || rng.next(5) < 2 {
                            return Q::zero();
                        }
                        match entries {
                            Entries::Small => q(rng.small(9)),
                            Entries::Fractions => Q::new(
                                rng.small(9).into(),
                                BigInt::from(1 + rng.next(6) as i64) * (rng.small(1) | 1),
                            ),
                            Entries::Huge => Q::from_integer(rng.big_random_size(1, 220)),
                            Entries::LargeDenominators => {
                                let denominator = rng.big_random_size(1, 90);
                                if denominator.is_zero() {
                                    q(1)
                                } else {
                                    Q::new(rng.big_random_size(1, 40), denominator)
                                }
                            }
                        }
                    })
                    .collect()
            };
            matrix.push(row);
        }
        matrix
    }

    fn random_entries(rng: &mut Rng) -> Entries {
        match rng.next(4) {
            0 => Entries::Small,
            1 => Entries::Fractions,
            2 => Entries::Huge,
            _ => Entries::LargeDenominators,
        }
    }

    fn mat_vec(a: &[Vec<Q>], x: &[Q]) -> Vec<Q> {
        a.iter()
            .map(|row| row.iter().zip(x).map(|(u, v)| u * v).sum())
            .collect()
    }

    /// A right-hand side in the column space (with a solution of large height) or not.
    fn random_rhs(rng: &mut Rng, a: &[Vec<Q>], columns: usize) -> Vec<Q> {
        if rng.next(2) == 0 {
            let x: Vec<Q> = (0..columns)
                .map(|_| Q::new(rng.big_random_size(1, 70), BigInt::from(1 + rng.next(1000))))
                .collect();
            mat_vec(a, &x)
        } else {
            (0..a.len())
                .map(|_| Q::from_integer(rng.big_random_size(0, 40)))
                .collect()
        }
    }

    #[derive(Default, Debug)]
    struct Coverage {
        certified: usize,
        inconsistent: usize,
        /// Consistent systems with free columns, left to the fraction-free route.
        deferred: usize,
        undecided: usize,
    }

    /// Compare every solver with its fraction-free route on one system; record how the
    /// multimodular route decided.
    fn check_solvers(a: &[Vec<Q>], b: &[Q], columns: usize, tag: &str, coverage: &mut Coverage) {
        let oracle = |f: &dyn Fn() -> String| {
            let _guard = ForcedFractionFreeRoute::engage();
            f()
        };
        let general = || format!("{:?}", solve_linear_system_with_rank(a, b));
        assert_eq!(general(), oracle(&general), "with rank {tag}");
        let rank_deficient_consistent = {
            let _guard = ForcedFractionFreeRoute::engage();
            solve_linear_system_with_rank(a, b).is_some_and(|solution| solution.rank < columns)
        };
        if a.len() == columns {
            let square = || format!("{:?}", solve_full_rank_square_linear_system(a, b));
            assert_eq!(square(), oracle(&square), "square {tag}");
        }
        let integral = a.iter().flatten().chain(b).all(|x| x.denom().is_one());
        if integral && !a.is_empty() {
            let integer_a: Vec<Vec<BigInt>> = a
                .iter()
                .map(|row| row.iter().map(|x| x.numer().clone()).collect())
                .collect();
            let integer_b: Vec<BigInt> = b.iter().map(|x| x.numer().clone()).collect();
            for square in [false, true] {
                if square && a.len() != columns {
                    continue;
                }
                let fit = || {
                    format!(
                        "{:?}",
                        solve_integer_fit_system(integer_a.clone(), integer_b.clone(), square)
                    )
                };
                assert_eq!(fit(), oracle(&fit), "fit (square {square}) {tag}");
            }
        }
        if !a.is_empty() {
            let rows: Vec<Vec<BigInt>> = a
                .iter()
                .zip(b)
                .map(|(row, rhs)| {
                    let augmented: Vec<Q> = row.iter().chain([rhs]).cloned().collect();
                    crate::denominators::clear_row_denominators(&augmented).0
                })
                .collect();
            match multimodular_reduction(&rows, columns, true) {
                MultimodularOutcome::Certified(_) => coverage.certified += 1,
                MultimodularOutcome::Inconsistent => coverage.inconsistent += 1,
                MultimodularOutcome::Undecided if rank_deficient_consistent => {
                    coverage.deferred += 1;
                }
                MultimodularOutcome::Undecided => coverage.undecided += 1,
            }
        }
    }

    fn kernel_text(a: &[Vec<Q>], columns: usize, limits: RationalKernelLimits) -> String {
        match rational_kernel_with_certificate(a, columns, limits) {
            Ok(k) => format!(
                "{:?} {:?} {:?} {:?} {:?}",
                k.basis, k.free_columns, k.pivot_columns, k.independent_rows, k.inverse_minor
            ),
            Err(error) => format!("{error:?}"),
        }
    }

    fn unlimited() -> RationalKernelLimits {
        RationalKernelLimits {
            max_entries: usize::MAX / 4,
            max_operations: usize::MAX,
            max_coefficient_bits: u64::MAX,
        }
    }

    /// The kernel by both routes, under several limits; returns whether the unlimited
    /// multimodular route produced it.
    fn check_kernel(a: &[Vec<Q>], columns: usize, tag: &str) -> bool {
        let tight = [
            unlimited(),
            RationalKernelLimits {
                max_coefficient_bits: 40,
                ..unlimited()
            },
            RationalKernelLimits {
                max_coefficient_bits: 300,
                ..unlimited()
            },
            RationalKernelLimits {
                max_operations: 60,
                ..unlimited()
            },
            RationalKernelLimits {
                max_operations: 400,
                max_coefficient_bits: 120,
                ..unlimited()
            },
            RationalKernelLimits {
                max_entries: 20,
                ..unlimited()
            },
        ];
        for limits in tight {
            let fast = kernel_text(a, columns, limits);
            let exact = {
                let _guard = ForcedFractionFreeRoute::engage();
                kernel_text(a, columns, limits)
            };
            assert_eq!(fast, exact, "kernel {tag}, limits {limits:?}");
        }
        multimodular_kernel(a, columns, usize::MAX, u64::MAX).is_some()
    }

    #[test]
    fn solvers_match_the_fraction_free_route_on_random_systems() {
        let mut rng = Rng(0x6d75_6c74_6900_0001);
        let mut coverage = Coverage::default();
        for case in 0..3000 {
            let rows = rng.next(11) as usize;
            let columns = if rng.next(3) == 0 {
                rows
            } else {
                rng.next(11) as usize
            };
            let entries = random_entries(&mut rng);
            let a = random_matrix(&mut rng, rows, columns, entries);
            let b = random_rhs(&mut rng, &a, columns);
            let tag = format!("case {case} ({entries:?}): a={a:?} b={b:?}");
            check_solvers(&a, &b, columns, &tag, &mut coverage);
        }
        // The route decides essentially everything except the consistent systems with
        // free columns, which it leaves to the fraction-free route.
        assert!(
            coverage.certified > 400
                && coverage.inconsistent > 600
                && coverage.deferred > 1000
                && coverage.undecided < 30,
            "{coverage:?}"
        );
    }

    #[test]
    fn kernels_match_the_fraction_free_route_including_budgets() {
        let mut rng = Rng(0x6b65_726e_656c_0002);
        let (mut fast, mut total) = (0, 0);
        for case in 0..1500 {
            let rows = rng.next(10) as usize;
            let columns = rng.next(10) as usize;
            let entries = random_entries(&mut rng);
            let a = random_matrix(&mut rng, rows, columns, entries);
            let tag = format!("case {case} ({entries:?}): a={a:?}");
            if check_kernel(&a, columns, &tag) {
                fast += 1;
            }
            if rows > 0 && columns > 0 {
                total += 1;
            }
        }
        // Dependent rows ahead of a pivot row leave the row choice to the exact route.
        assert!(fast * 5 >= total, "multimodular kernels: {fast} of {total}");
    }

    /// Smallest limit for which `succeeds` holds (monotone), by bisection.
    fn minimal_limit(mut succeeds: impl FnMut(u64) -> bool) -> u64 {
        let (mut low, mut high) = (0u64, 1u64 << 20);
        assert!(succeeds(high));
        while low < high {
            let middle = low + (high - low) / 2;
            if succeeds(middle) {
                high = middle;
            } else {
                low = middle + 1;
            }
        }
        low
    }

    #[test]
    fn the_kernel_budget_bounds_dominate_the_exact_route() {
        let mut rng = Rng(0x626f_756e_6400_0003);
        for case in 0..250 {
            let rows = 1 + rng.next(7) as usize;
            let columns = 1 + rng.next(7) as usize;
            let entries = random_entries(&mut rng);
            let a = random_matrix(&mut rng, rows, columns, entries);
            let exact = |limits: RationalKernelLimits| {
                let _guard = ForcedFractionFreeRoute::engage();
                rational_kernel_with_certificate(&a, columns, limits)
            };
            let pivots = exact(unlimited()).expect("unlimited kernel").pivot_columns;
            let bits = minimal_limit(|bits| {
                exact(RationalKernelLimits {
                    max_coefficient_bits: bits,
                    ..unlimited()
                })
                .is_ok()
            });
            let operations = minimal_limit(|operations| {
                exact(RationalKernelLimits {
                    max_operations: operations as usize,
                    ..unlimited()
                })
                .is_ok()
            });
            let (integer_rows, scales) = crate::denominators::clear_matrix_row_denominators(&a);
            assert!(
                kernel_value_bit_bound(&integer_rows, &scales, columns) >= bits,
                "bits, case {case}: a={a:?}"
            );
            assert!(
                kernel_operation_bound(rows, columns, &pivots) >= u128::from(operations),
                "operations, case {case}: a={a:?}"
            );
            // At the smallest sufficient limits both routes agree.
            for limits in [
                RationalKernelLimits {
                    max_coefficient_bits: bits,
                    ..unlimited()
                },
                RationalKernelLimits {
                    max_coefficient_bits: bits.saturating_sub(1),
                    ..unlimited()
                },
                RationalKernelLimits {
                    max_operations: operations as usize,
                    ..unlimited()
                },
                RationalKernelLimits {
                    max_operations: operations.saturating_sub(1) as usize,
                    ..unlimited()
                },
            ] {
                let expected = {
                    let _guard = ForcedFractionFreeRoute::engage();
                    kernel_text(&a, columns, limits)
                };
                assert_eq!(kernel_text(&a, columns, limits), expected, "case {case}");
            }
        }
    }

    #[test]
    fn unlucky_primes_are_discarded() {
        let p = first_prime();
        let pq = Q::from_integer(p.clone());
        let p2 = second_prime();
        let systems: Vec<(Vec<Vec<Q>>, Vec<Q>)> = vec![
            // The first column vanishes modulo the first prime: worse profile.
            (
                vec![vec![pq.clone(), q(1)], vec![q(0), q(1)]],
                vec![q(1), q(2)],
            ),
            // The first prime skips row 0 when choosing the first pivot row.
            (
                vec![vec![pq.clone(), q(0)], vec![q(1), q(0)], vec![q(0), q(1)]],
                vec![q(1), Q::new(1.into(), p.clone()), q(3)],
            ),
            // A solution with the first prime as denominator.
            (vec![vec![pq.clone()]], vec![q(1)]),
            // Inconsistent over Q, consistent modulo the first prime.
            (
                vec![vec![q(1), q(1)], vec![q(1), q(1)]],
                vec![q(0), pq.clone()],
            ),
            // A kernel vector with the product of two primes as denominator.
            (
                vec![vec![Q::from_integer(&p * &p2), q(1), q(0)]],
                vec![q(5)],
            ),
            // Rank one modulo both of the first two primes.
            (
                vec![vec![q(1), q(1)], vec![q(1), Q::from_integer(&p * &p2 + 1)]],
                vec![q(1), q(1)],
            ),
        ];
        for (index, (a, b)) in systems.iter().enumerate() {
            let columns = a[0].len();
            let tag = format!("system {index}");
            let mut coverage = Coverage::default();
            check_solvers(a, b, columns, &tag, &mut coverage);
            // Systems 3 and 5 look consistent with a free column modulo the first prime, so
            // the route leaves them to the fraction-free elimination (which finds the
            // contradiction, respectively the full rank); the solvers above still agree
            // with that route.
            assert_eq!(
                coverage.undecided,
                usize::from(index == 3 || index == 5),
                "{tag}"
            );
            // System 1 skips a nonzero row whose residual vanishes: the exact route decides.
            assert_eq!(check_kernel(a, columns, &tag), index != 1, "{tag}");
        }
        let kernel =
            rational_kernel_with_certificate(&systems[1].0, 2, unlimited()).expect("kernel");
        assert_eq!(kernel.independent_rows, vec![0, 2]);
        let kernel =
            rational_kernel_with_certificate(&systems[4].0, 3, unlimited()).expect("kernel");
        assert_eq!(
            kernel.basis[0],
            vec![Q::new((-1).into(), &p * &p2), q(1), q(0)]
        );
    }

    #[test]
    fn shoup_multiplication_matches_the_field() {
        let mut rng = Rng(0x7368_6f75_7000_0005);
        for prime in cached_primes().iter().take(4).copied() {
            let field = PrimeField64::new(prime);
            let p = prime.get();
            for _ in 0..2000 {
                let w = ((rng.next(1 << 31) << 31) | rng.next(1 << 31)) % p;
                let v = ((rng.next(1 << 31) << 31) | rng.next(1 << 31)) % p;
                for (w, v) in [(w, v), (p - 1, v), (w, p - 1), (p - 1, p - 1), (0, v)] {
                    let quotient = shoup_quotient(w, p);
                    assert_eq!(shoup_multiply(w, quotient, v, p), field.mul(w, v));
                }
            }
        }
    }

    #[test]
    fn skipped_zero_rows_are_certified_and_other_skips_fall_back() {
        let zero_rows = vec![
            vec![q(0), q(0), q(0)],
            vec![q(0), q(2), q(1)],
            vec![q(1), q(0), q(3)],
            vec![q(0), q(0), q(0)],
            vec![q(0), q(0), q(5)],
        ];
        let kernel = multimodular_kernel(&zero_rows, 3, usize::MAX, u64::MAX).expect("certified");
        assert_eq!(kernel.independent_rows, vec![2, 1, 4]);
        assert!(check_kernel(&zero_rows, 3, "zero rows"));
        // Row 1 is twice row 0 and precedes the second pivot row.
        let dependent = vec![vec![q(1), q(1)], vec![q(2), q(2)], vec![q(0), q(1)]];
        assert!(multimodular_kernel(&dependent, 2, usize::MAX, u64::MAX).is_none());
        assert!(!check_kernel(&dependent, 2, "dependent rows"));
        let exact = rational_kernel_with_certificate(&dependent, 2, unlimited()).unwrap();
        assert_eq!(exact.independent_rows, vec![0, 2]);
    }

    #[test]
    fn test_hooks_disable_the_multimodular_route() {
        let a = vec![vec![q(2), q(1)], vec![q(1), q(3)]];
        let rows: Vec<Vec<BigInt>> = vec![
            vec![2.into(), 1.into(), 5.into()],
            vec![1.into(), 3.into(), 7.into()],
        ];
        assert!(matches!(
            multimodular_reduction(&rows, 2, true),
            MultimodularOutcome::Certified(_)
        ));
        assert!(multimodular_kernel(&a, 2, usize::MAX, u64::MAX).is_some());
        for forced in 0..2 {
            let _fraction_free = (forced == 0).then(ForcedFractionFreeRoute::engage);
            let _fallback = (forced == 1).then(ForcedFallback::engage);
            assert!(matches!(
                multimodular_reduction(&rows, 2, true),
                MultimodularOutcome::Undecided
            ));
            assert!(multimodular_kernel(&a, 2, usize::MAX, u64::MAX).is_none());
        }
        assert!(multimodular_kernel(&a, 2, usize::MAX, u64::MAX).is_some());
    }

    #[test]
    fn exhausted_prime_budgets_fall_back_to_the_fraction_free_route() {
        let mut rng = Rng(0x6275_6467_6574_0004);
        let mut undecided = 0;
        for case in 0..300 {
            let limit = rng.next(3) as usize;
            let _limit = PrimeLimit::set(limit);
            let rows = 1 + rng.next(8) as usize;
            let columns = 1 + rng.next(8) as usize;
            let a = random_matrix(&mut rng, rows, columns, Entries::Huge);
            let b = random_rhs(&mut rng, &a, columns);
            let tag = format!("case {case}, prime limit {limit}");
            let mut coverage = Coverage::default();
            check_solvers(&a, &b, columns, &tag, &mut coverage);
            undecided += coverage.undecided;
            check_kernel(&a, columns, &tag);
        }
        assert!(undecided > 50, "{undecided}");
    }

    /// The fit system of a holonomic recurrence ansatz: unknown coefficients
    /// `c[r][i]` of `n^i a(n - r)` for `r <= order`, `i <= degree`, one row per `n`.
    fn recurrence_matrix(terms: &[BigInt], order: usize, degree: usize) -> Vec<Vec<Q>> {
        (order..terms.len())
            .map(|n| {
                let mut row = Vec::new();
                for r in 0..=order {
                    let mut power = BigInt::one();
                    for _ in 0..=degree {
                        row.push(Q::from_integer(&terms[n - r] * &power));
                        power *= n;
                    }
                }
                row
            })
            .collect()
    }

    fn catalan(count: usize) -> Vec<BigInt> {
        let mut terms = vec![BigInt::one()];
        for n in 1..count {
            let previous = terms[n - 1].clone();
            terms.push(previous * (4 * n - 2) / (n + 1));
        }
        terms
    }

    fn motzkin(count: usize) -> Vec<BigInt> {
        let mut terms = vec![BigInt::one(), BigInt::one()];
        for n in 2..count {
            let next = (BigInt::from(2 * n + 1) * &terms[n - 1]
                + BigInt::from(3 * n - 3) * &terms[n - 2])
                / (n + 2);
            terms.push(next);
        }
        terms.truncate(count);
        terms
    }

    #[test]
    fn recurrence_shaped_systems_match_the_fraction_free_route() {
        for (name, terms) in [("catalan", catalan(40)), ("motzkin", motzkin(40))] {
            for (order, degree) in [(1, 1), (2, 1), (2, 2), (3, 2)] {
                let a = recurrence_matrix(&terms, order, degree);
                let columns = a[0].len();
                let tag = format!("{name} order {order} degree {degree}");
                assert!(check_kernel(&a, columns, &tag), "{tag}");
                // Pin the leading coefficient: an inhomogeneous fit.
                let b: Vec<Q> = a.iter().map(|row| -row[0].clone()).collect();
                let reduced: Vec<Vec<Q>> = a.iter().map(|row| row[1..].to_vec()).collect();
                let mut coverage = Coverage::default();
                check_solvers(&reduced, &b, columns - 1, &tag, &mut coverage);
                check_solvers(
                    &reduced[..columns - 1],
                    &b[..columns - 1],
                    columns - 1,
                    &tag,
                    &mut coverage,
                );
                assert_eq!(coverage.undecided, 0, "{tag}");
            }
        }
    }

    /// Timings of both routes on recurrence-shaped systems:
    /// `cargo test --release -p exact-algebra multimodular_timings -- --ignored --nocapture`.
    #[test]
    #[ignore = "timing report"]
    fn multimodular_timings() {
        use std::time::Instant;
        let time = |f: &dyn Fn()| {
            let start = Instant::now();
            for _ in 0..3 {
                f();
            }
            start.elapsed().as_secs_f64() * 1000.0 / 3.0
        };
        for (name, terms) in [("catalan", catalan(90)), ("motzkin", motzkin(90))] {
            for (order, degree) in [(2, 2), (3, 4), (4, 6), (5, 8)] {
                let a = recurrence_matrix(&terms, order, degree);
                let columns = a[0].len();
                let b: Vec<Q> = a.iter().map(|row| -row[0].clone()).collect();
                let reduced: Vec<Vec<Q>> = a.iter().map(|row| row[1..].to_vec()).collect();
                let square = &reduced[..columns - 1];
                let square_b = &b[..columns - 1];
                let kernel = || {
                    rational_kernel_with_certificate(&a, columns, unlimited()).unwrap();
                };
                let solve = || {
                    solve_linear_system_with_rank(&reduced, &b);
                };
                let square_solve = || {
                    solve_full_rank_square_linear_system(square, square_b);
                };
                for (label, f) in [
                    ("kernel", &kernel as &dyn Fn()),
                    ("solve", &solve as &dyn Fn()),
                    ("square", &square_solve as &dyn Fn()),
                ] {
                    let fast = time(f);
                    let exact = {
                        let _guard = ForcedFractionFreeRoute::engage();
                        time(f)
                    };
                    println!(
                        "{name} order {order} degree {degree} ({} x {columns}) {label}: \
                         fraction-free {exact:.3} ms, multimodular {fast:.3} ms",
                        a.len()
                    );
                }
            }
        }
    }
}

#[cfg(test)]
mod norm_bound_tests {
    use super::*;

    #[test]
    fn bit_length_norm_bound_is_an_upper_bound_within_one_bit() {
        let mut state = 0x6e6f_726du64;
        for round in 0..2000 {
            let length = 1 + (round % 40);
            let row: Vec<BigInt> = (0..length)
                .map(|_| {
                    state = state
                        .wrapping_mul(6364136223846793005)
                        .wrapping_add(1442695040888963407);
                    let bits = (state >> 50) % 300;
                    if state % 5 == 0 {
                        BigInt::zero()
                    } else {
                        (BigInt::one() << bits) - BigInt::from(state % 7) * BigInt::from(state % 3)
                    }
                })
                .collect();
            let exact = exact_norm_exponent(&row, None);
            let bound = norm_exponent(&row, None);
            // ||row|| <= 2^exact; the bound must not be smaller, and is at most one larger.
            assert!(bound >= exact, "round {round}: {bound} < {exact}");
            assert!(bound <= exact + 1, "round {round}: {bound} > {exact} + 1");
        }
    }
}
