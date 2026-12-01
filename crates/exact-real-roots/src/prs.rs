//! Signed pseudo-remainder sequences and exact Sturm--Tarski root counts.
//! Uses the integer arithmetic helpers and shares Sturm chains with isolation.

#[cfg(test)]
use crate::arithmetic::trim;
use crate::arithmetic::{
    degree, leading, poly_derivative, poly_mul, poly_neg, primitive_keep_sign, primitive_positive,
    pseudo_remainder_positive_multiplier, pseudo_remainder_positive_multiplier_into, sign_i8,
    squarefree_part_primitive_bigint_coeffs, trim_slice,
};
use crate::sturm_habicht::{
    modular_remainder_degrees, multimodular_derivative_summary, multimodular_work_estimate,
};
use num_bigint::BigInt;
use num_traits::{One, Signed, Zero};

/// Exact sign distribution of one polynomial evaluated at the real roots of another.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct RootSignCounts {
    /// Number of distinct real roots `r` of the root polynomial with `q(r)>0`.
    pub positive: usize,
    /// Number of distinct real roots `r` of the root polynomial with `q(r)<0`.
    pub negative: usize,
    /// Number of distinct real roots `r` of the root polynomial with `q(r)=0`.
    pub zero: usize,
    /// Total number of distinct real roots of the square-free part of the root polynomial.
    pub total: usize,
}

pub(super) fn sturm_chain_from_squarefree(p0: Vec<BigInt>) -> Vec<Vec<BigInt>> {
    if p0.is_empty() || degree(&p0).unwrap_or(0) == 0 {
        return vec![p0];
    }
    let p1 = primitive_keep_sign(poly_derivative(&p0));
    let mut chain = vec![p0, p1];

    loop {
        let n = chain.len();
        let prem = pseudo_remainder_positive_multiplier(&chain[n - 2], &chain[n - 1]);
        if prem.is_empty() {
            break;
        }
        let next = primitive_keep_sign(poly_neg(&primitive_keep_sign(prem)));
        if next.is_empty() {
            break;
        }
        chain.push(next);
    }
    chain
}

fn sturm_chain_squarefree(coeffs: &[BigInt]) -> Vec<Vec<BigInt>> {
    sturm_chain_from_squarefree(squarefree_part_primitive_bigint_coeffs(coeffs))
}

pub(super) fn signed_remainder_sequence(a: &[BigInt], b: &[BigInt]) -> Vec<Vec<BigInt>> {
    let p0 = primitive_positive(trim_slice(a));
    if p0.is_empty() || degree(&p0).unwrap_or(0) == 0 {
        return vec![p0];
    }
    let p1 = primitive_keep_sign(trim_slice(b));
    if p1.is_empty() {
        return vec![p0];
    }

    let mut chain = vec![p0, p1];
    loop {
        let n = chain.len();
        let prem = pseudo_remainder_positive_multiplier(&chain[n - 2], &chain[n - 1]);
        if prem.is_empty() {
            break;
        }
        let next = primitive_keep_sign(poly_neg(&primitive_keep_sign(prem)));
        if next.is_empty() {
            break;
        }
        chain.push(next);
    }
    chain
}

/// Build the same signed pseudo-remainder sequence without removing content.
///
/// This avoids coefficient GCDs at small fixed degrees, where the chain is
/// short enough that coefficient swell costs less than repeated normalization.
#[cfg(test)]
fn signed_remainder_sequence_unreduced(a: &[BigInt], b: &[BigInt]) -> Vec<Vec<BigInt>> {
    // The derivative driver already supplies a primitive, positive-leading
    // first member. Avoid repeating its coefficient-content GCD here.
    let p0 = trim_slice(a);
    debug_assert!(p0.is_empty() || leading(&p0).is_positive());
    if p0.is_empty() || degree(&p0).unwrap_or(0) == 0 {
        return vec![p0];
    }
    let p1 = trim_slice(b);
    if p1.is_empty() {
        return vec![p0];
    }

    let mut chain = vec![p0, p1];
    loop {
        let n = chain.len();
        let prem = pseudo_remainder_positive_multiplier(&chain[n - 2], &chain[n - 1]);
        if prem.is_empty() {
            break;
        }
        chain.push(poly_neg(&prem));
    }
    chain
}

/// Build a signed subresultant PRS using the Collins--Brown scaling rule.
///
/// Each pseudo-remainder has a predictable factor derived from earlier
/// leading coefficients and degree drops. Dividing by that factor is much
/// cheaper than computing the full coefficient content at every step. We use
/// its positive absolute value and negate the remainder, preserving the
/// Sturm sign convention.
#[cfg(test)]
pub(super) fn signed_remainder_sequence_subresultant(
    a: &[BigInt],
    b: &[BigInt],
) -> Vec<Vec<BigInt>> {
    // The derivative driver already supplies a primitive, positive-leading
    // first member. Avoid repeating its coefficient-content GCD here.
    let p0 = trim_slice(a);
    debug_assert!(p0.is_empty() || leading(&p0).is_positive());
    if p0.is_empty() || degree(&p0).unwrap_or(0) == 0 {
        return vec![p0];
    }
    let p1 = primitive_keep_sign(trim_slice(b));
    if p1.is_empty() {
        return vec![p0];
    }

    let mut chain = vec![p0, p1];
    let mut g = BigInt::one();
    let mut h = BigInt::one();

    loop {
        let n = chain.len();
        let previous_degree = degree(&chain[n - 2]).expect("nonzero PRS member");
        let current_degree = degree(&chain[n - 1]).expect("nonzero PRS member");
        let delta = previous_degree - current_degree;
        let prem = pseudo_remainder_positive_multiplier(&chain[n - 2], &chain[n - 1]);
        if prem.is_empty() {
            break;
        }

        let divisor = &g * h.pow(delta as u32);
        debug_assert!(divisor.is_positive());
        let mut next = Vec::with_capacity(prem.len());
        for coefficient in prem {
            debug_assert!((&coefficient % &divisor).is_zero());
            next.push(-(coefficient / &divisor));
        }
        let next = trim(next);
        if next.is_empty() {
            break;
        }

        g = leading(&chain[n - 1]).abs();
        h = if delta == 1 {
            g.clone()
        } else {
            let numerator = g.pow(delta as u32);
            let denominator = h.pow((delta - 1) as u32);
            debug_assert!((&numerator % &denominator).is_zero());
            numerator / denominator
        };
        debug_assert!(h.is_positive());
        chain.push(next);
    }
    chain
}

/// Build the signed PRS of `p` and `p'` and recover the square-free degree
/// from its final nonzero member, which is the gcd up to a nonzero scalar.
///
/// Sturm variations are unchanged when the common gcd is divided out of every
/// member.  Consequently this one sequence both counts the distinct roots of
/// `p` and supplies `deg(p / gcd(p, p'))`, without first constructing the
/// square-free quotient and starting a second Euclidean pass.
#[cfg(test)]
pub(super) fn derivative_sturm_chain(coeffs: &[BigInt]) -> (Vec<Vec<BigInt>>, usize) {
    let p = primitive_positive(trim_slice(coeffs));
    let Some(p_degree) = degree(&p) else {
        return (Vec::new(), 0);
    };
    if p_degree == 0 {
        return (vec![p], 0);
    }

    let derivative = poly_derivative(&p);
    // Very short chains do not repay the scaling bookkeeping. From degree
    // six onward, predictable subresultant divisions avoid both coefficient
    // swell and a coefficient-content GCD at every step.
    let chain = if (2..=5).contains(&p_degree) {
        signed_remainder_sequence_unreduced(&p, &derivative)
    } else {
        signed_remainder_sequence_subresultant(&p, &derivative)
    };
    let gcd_degree = chain.last().and_then(|last| degree(last)).unwrap_or(0);
    (chain, p_degree.saturating_sub(gcd_degree))
}

fn sign_at_pos_infinity(p: &[BigInt]) -> i8 {
    sign_i8(&leading(p))
}

fn sign_at_neg_infinity(p: &[BigInt]) -> i8 {
    let d = match degree(p) {
        Some(d) => d,
        None => return 0,
    };
    let s = sign_i8(&leading(p));
    if d % 2 == 0 {
        s
    } else {
        -s
    }
}

fn sign_at_zero_plus(p: &[BigInt]) -> i8 {
    for c in p {
        let s = sign_i8(c);
        if s != 0 {
            return s;
        }
    }
    0
}

pub(super) fn sign_variations<I>(signs: I) -> usize
where
    I: IntoIterator<Item = i8>,
{
    let mut prev = 0i8;
    let mut changes = 0usize;
    for s in signs {
        if s == 0 {
            continue;
        }
        if prev != 0 && prev != s {
            changes += 1;
        }
        prev = s;
    }
    changes
}

pub(super) fn variations_at_neg_infinity(chain: &[Vec<BigInt>]) -> usize {
    sign_variations(chain.iter().map(|p| sign_at_neg_infinity(p)))
}

pub(super) fn variations_at_pos_infinity(chain: &[Vec<BigInt>]) -> usize {
    sign_variations(chain.iter().map(|p| sign_at_pos_infinity(p)))
}

#[cfg(test)]
pub(super) fn variations_at_zero_plus(chain: &[Vec<BigInt>]) -> usize {
    sign_variations(chain.iter().map(|p| sign_at_zero_plus(p)))
}

#[derive(Clone, Copy, Debug, Default)]
struct RunningVariations {
    previous: i8,
    changes: usize,
}

impl RunningVariations {
    fn push(&mut self, sign: i8) {
        if sign == 0 {
            return;
        }
        if self.previous != 0 && self.previous != sign {
            self.changes += 1;
        }
        self.previous = sign;
    }
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub(super) struct DerivativeSturmSummary {
    pub(super) real_roots: usize,
    pub(super) positive_roots: usize,
    pub(super) squarefree_degree: usize,
}

fn observe_sturm_member(
    polynomial: &[BigInt],
    count_real_roots: bool,
    count_positive_roots: bool,
    negative_infinity: &mut RunningVariations,
    positive_infinity: &mut RunningVariations,
    zero_plus: &mut RunningVariations,
) {
    if count_real_roots {
        negative_infinity.push(sign_at_neg_infinity(polynomial));
    }
    if count_real_roots || count_positive_roots {
        positive_infinity.push(sign_at_pos_infinity(polynomial));
    }
    if count_positive_roots {
        zero_plus.push(sign_at_zero_plus(polynomial));
    }
}

fn negate_in_place(polynomial: &mut [BigInt]) {
    for coefficient in polynomial {
        *coefficient = -std::mem::take(coefficient);
    }
}

/// Sturm data of `p` and `p'`: distinct real roots, positive roots and the
/// square-free degree.
///
/// From [`MULTIMODULAR_MINIMUM_DEGREE`] on, counts that do not need positive
/// roots use the multimodular Sturm--Habicht route (`sturm_habicht`), which
/// returns the same numbers; everything else streams the signed PRS.
pub(super) fn derivative_sturm_summary(
    coeffs: &[BigInt],
    count_real_roots: bool,
    count_positive_roots: bool,
) -> DerivativeSturmSummary {
    let polynomial = primitive_positive(trim_slice(coeffs));
    let Some(polynomial_degree) = degree(&polynomial) else {
        return DerivativeSturmSummary::default();
    };
    if polynomial_degree == 0 {
        return DerivativeSturmSummary::default();
    }
    // Signs at zero are not determined by the principal subresultant
    // coefficients, so positive-root counts always stream the PRS.
    if !count_positive_roots && polynomial_degree >= MULTIMODULAR_MINIMUM_DEGREE {
        // Probe: the PRS is much cheaper whenever its coefficients stay far
        // below the bounds the modular route must assume (large gcds, products
        // of small linear factors). It runs while its extrapolated total work
        // stays below the modular estimate; both routes are exact.
        let mut probe = PseudoRemainderProbe::new(&polynomial);
        if let Some(summary) = derivative_sturm_summary_prs_normalized(
            polynomial.clone(),
            polynomial_degree,
            count_real_roots,
            count_positive_roots,
            Some(&mut probe),
        ) {
            return summary;
        }
        if let Some(summary) = multimodular_derivative_summary(&polynomial) {
            return summary;
        }
    }
    derivative_sturm_summary_prs_normalized(
        polynomial,
        polynomial_degree,
        count_real_roots,
        count_positive_roots,
        None,
    )
    .expect("an unprobed run always completes")
}

/// Work accounting that stops the pseudo-remainder sequence once it is
/// predicted to cost more than the multimodular route.
///
/// Work is counted in coefficient operations, [`product_work`] units for a
/// product of `a`- and `b`-word factors (about a nanosecond each in release
/// builds, like the units of [`multimodular_work_estimate`]) and
/// [`exact_division_work`] for the exact divisions of the subresultant
/// scaling. Until the spent work reaches [`PROBE_MINIMUM_SHARE`] of the
/// budget only the work cap stops the sequence: early extrapolations
/// overshoot when coefficients stop growing (large gcds), and cheap sequences
/// are never worth abandoning. After that, each step predicts the remaining
/// work from the degrees of the remainder sequence modulo one prime and the
/// observed growth of the coefficients (see [`Self::record_step`]). The
/// prediction only steers the choice of route; both routes are exact.
pub(super) struct PseudoRemainderProbe<'a> {
    polynomial: &'a [BigInt],
    /// The multimodular work estimate, computed when first needed.
    budget: Option<u64>,
    /// Degrees of the remainder sequence modulo one prime, computed when the
    /// first prediction is needed.
    degrees: Option<Vec<usize>>,
    work: u64,
    steps: usize,
    /// Significant words of the leading coefficients at the first step.
    first_words: Option<u64>,
}

impl<'a> PseudoRemainderProbe<'a> {
    fn new(polynomial: &'a [BigInt]) -> Self {
        Self {
            polynomial,
            budget: None,
            degrees: None,
            work: 0,
            steps: 0,
            first_words: None,
        }
    }

    /// Add work that belongs to the current step (exact divisions).
    fn add_work(&mut self, work: u64) {
        self.work = self.work.saturating_add(work);
    }

    /// Record one pseudo-division step whose inputs have leading coefficients
    /// of `words` significant words; `false` means stop.
    ///
    /// The sequence stops when [`PROBE_REMAINING_FACTOR`] times its predicted
    /// *remaining* work exceeds the multimodular estimate (spent work is
    /// sunk), or when the spent work exceeds [`PROBE_WORK_CAP`] times the
    /// estimate (a guard against a poor prediction). The remaining work is predicted from the modular degree
    /// sequence, step `t` (from degree `d_(t-1)` to `d_t`) costing
    /// `(d_(t-1) + d_t)(d_(t-1) - d_t + 1)` coefficient products plus `d_t`
    /// exact divisions, on coefficients whose size grows linearly at the rate
    /// observed so far.
    fn record_step(&mut self, step_work: u64, words: u64) -> bool {
        self.work = self.work.saturating_add(step_work);
        self.steps += 1;
        let first_words = *self.first_words.get_or_insert(words);
        if self.work < PROBE_FREE_WORK {
            return true;
        }
        let polynomial = self.polynomial;
        let budget = *self
            .budget
            .get_or_insert_with(|| multimodular_work_estimate(polynomial));
        if self.work > budget.saturating_mul(PROBE_WORK_CAP) {
            return false;
        }
        if self.work < budget / PROBE_MINIMUM_SHARE {
            return true;
        }
        let degrees = self
            .degrees
            .get_or_insert_with(|| modular_remainder_degrees(polynomial));
        let growth = words.saturating_sub(first_words) as f64 / self.steps as f64;
        let mut remaining = 0f64;
        for t in self.steps + 1..=degrees.len() {
            let size = (words as f64 + (t - self.steps) as f64 * growth).ceil() as u64;
            let product = product_work(size, size) as f64 + 4.0 * size as f64;
            let (previous, current) = match degrees.get(t) {
                Some(&current) => (degrees[t - 1], current),
                // The step whose remainder vanishes.
                None => (degrees[t - 1], 0),
            };
            // The pseudo-division rows, then the exact division of the
            // `current` remainder coefficients (about two products each).
            let products = ((previous + current) * (previous - current + 1) + 2 * current) as f64;
            remaining += products * product;
            if PROBE_REMAINING_FACTOR * remaining > budget as f64 {
                return false;
            }
        }
        true
    }
}

/// Work below which the probe neither estimates nor stops anything: such a
/// sequence finishes in some microseconds.
const PROBE_FREE_WORK: u64 = 4_000;

/// The probe stops a sequence once this multiple of its predicted remaining
/// work exceeds the multimodular estimate (the prediction tends to be low).
const PROBE_REMAINING_FACTOR: f64 = 2.0;

/// The probe stops a sequence whose spent work exceeds this multiple of the
/// multimodular estimate, whatever the prediction.
const PROBE_WORK_CAP: u64 = 3;

/// The probe extrapolates only once the spent work exceeds this fraction
/// (one over the value) of the multimodular estimate.
const PROBE_MINIMUM_SHARE: u64 = 16;

/// Cost units of a product of an `a`-word and a `b`-word integer, following
/// `num-bigint`'s algorithms: schoolbook below 32 words in the smaller
/// factor, then Karatsuba (`3^log2` growth) and Toom-3 (`5^log3` growth)
/// above 256 words, on `max / min` balanced chunks; plus a fixed overhead.
fn product_work(a: u64, b: u64) -> u64 {
    let (small, large) = (a.min(b).max(1), a.max(b).max(1));
    let balanced = if small < 32 {
        (small * small) as f64
    } else if small < 256 {
        1024.0 * (small as f64 / 32.0).powf(1.585)
    } else {
        // Karatsuba at 256 words, continued with Toom-3's exponent.
        1024.0 * 8f64.powf(1.585) * (small as f64 / 256.0).powf(1.465)
    };
    16 + (balanced * (large as f64 / small as f64)) as u64
}

/// Size of a coefficient for the probe's cost model.
#[derive(Clone, Copy, Debug)]
struct OperandSize {
    /// 64-bit words (at least one).
    words: u64,
    /// Words above the trailing zero words (at least one).
    significant: u64,
}

impl OperandSize {
    fn of(value: &BigInt) -> Self {
        Self {
            words: coefficient_words(value),
            significant: significant_words(value),
        }
    }

    /// A typical coefficient of a sequence member, in constant time: the mean
    /// of the leading and the constant coefficient (members of the remainder
    /// sequence have coefficients of similar sizes).
    fn typical(member: &[BigInt]) -> Self {
        let (Some(first), Some(last)) = (member.first(), member.last()) else {
            return Self {
                words: 1,
                significant: 1,
            };
        };
        let (first, last) = (Self::of(first), Self::of(last));
        Self {
            words: (first.words + last.words).div_ceil(2),
            significant: (first.significant + last.significant).div_ceil(2),
        }
    }

    /// Cost units of a product by `other`: [`product_work`] on the
    /// significant words, plus writing and accumulating the full-size result.
    fn product_work(self, other: Self) -> u64 {
        product_work(self.significant, other.significant) + 2 * (self.words + other.words)
    }
}

/// Cost units of the exact division of an `a`-word integer by a `b`-word one:
/// about twice the product of quotient and divisor (`num-bigint` release
/// measurements from 4 to 5,000 words).
fn exact_division_work(a: u64, b: u64) -> u64 {
    32 + 2 * product_work(a.saturating_sub(b) + 1, b)
}

/// Smallest degree routed to the multimodular Sturm--Habicht count.
///
/// Below it both routes take well under a millisecond and the probe overhead
/// outweighs the gains (release measurements on dense, sparse, linear-factor,
/// square and Eulerian inputs).
pub(super) const MULTIMODULAR_MINIMUM_DEGREE: usize = 16;

/// The streamed pseudo-remainder route of [`derivative_sturm_summary`] alone:
/// the test oracle of the multimodular count.
#[cfg(test)]
pub(super) fn derivative_sturm_summary_prs(
    coeffs: &[BigInt],
    count_real_roots: bool,
    count_positive_roots: bool,
) -> DerivativeSturmSummary {
    let polynomial = primitive_positive(trim_slice(coeffs));
    match degree(&polynomial) {
        Some(polynomial_degree) if polynomial_degree > 0 => {
            derivative_sturm_summary_prs_normalized(
                polynomial,
                polynomial_degree,
                count_real_roots,
                count_positive_roots,
                None,
            )
            .expect("an unprobed run always completes")
        }
        _ => DerivativeSturmSummary::default(),
    }
}

/// Whether the probe lets the PRS finish (route-choice tests and timings).
#[cfg(test)]
pub(super) fn pseudo_remainder_probe_completes(polynomial: &[BigInt]) -> bool {
    let degree = degree(polynomial).expect("nonconstant");
    let mut probe = PseudoRemainderProbe::new(polynomial);
    derivative_sturm_summary_prs_normalized(
        polynomial.to_vec(),
        degree,
        true,
        false,
        Some(&mut probe),
    )
    .is_some()
}

/// Stream the signed PRS of `p` and `p'` into the endpoint data Sturm needs.
///
/// `previous` is primitive with positive leading coefficient and degree
/// `polynomial_degree >= 1`. With a `probe`, the function returns `None` as
/// soon as the probe predicts that the sequence costs more than the
/// multimodular route. Only two consecutive sequence members and one
/// reusable remainder buffer are retained. The buffer becomes the polynomial
/// from two steps earlier after each rotation, so both its coefficient vector
/// and its `BigInt` limb storage can be reused by the next pseudo-division.
fn derivative_sturm_summary_prs_normalized(
    mut previous: Vec<BigInt>,
    polynomial_degree: usize,
    count_real_roots: bool,
    count_positive_roots: bool,
    mut probe: Option<&mut PseudoRemainderProbe<'_>>,
) -> Option<DerivativeSturmSummary> {
    let use_subresultant_scaling = polynomial_degree >= 6;
    let derivative = poly_derivative(&previous);
    let mut current = if use_subresultant_scaling {
        primitive_keep_sign(derivative)
    } else {
        derivative
    };
    debug_assert!(!current.is_empty());

    let mut negative_infinity = RunningVariations::default();
    let mut positive_infinity = RunningVariations::default();
    let mut zero_plus = RunningVariations::default();
    observe_sturm_member(
        &previous,
        count_real_roots,
        count_positive_roots,
        &mut negative_infinity,
        &mut positive_infinity,
        &mut zero_plus,
    );
    observe_sturm_member(
        &current,
        count_real_roots,
        count_positive_roots,
        &mut negative_infinity,
        &mut positive_infinity,
        &mut zero_plus,
    );

    let mut scratch = Vec::new();
    let mut g = BigInt::one();
    let mut h = BigInt::one();

    loop {
        let previous_degree = degree(&previous).expect("nonzero PRS member");
        let current_degree = degree(&current).expect("nonzero PRS member");
        let delta = previous_degree - current_degree;
        if let Some(probe) = probe.as_deref_mut() {
            // Each of the delta + 1 pseudo-division rows multiplies every
            // coefficient of `previous` by lc(current) and every coefficient
            // of `current` by a leading coefficient of `previous`.
            let previous_lead = OperandSize::of(&previous[previous_degree]);
            let current_lead = OperandSize::of(&current[current_degree]);
            let row = (previous_degree as u64)
                .saturating_mul(OperandSize::typical(&previous).product_work(current_lead))
                .saturating_add(
                    (current_degree as u64)
                        .saturating_mul(OperandSize::typical(&current).product_work(previous_lead)),
                );
            let words = previous_lead.significant.max(current_lead.significant);
            if !probe.record_step(row.saturating_mul(delta as u64 + 1), words) {
                return None;
            }
        }
        pseudo_remainder_positive_multiplier_into(&mut scratch, &previous, &current);
        if scratch.is_empty() {
            break;
        }

        if use_subresultant_scaling {
            let divisor = &g * h.pow(delta as u32);
            debug_assert!(divisor.is_positive());
            if let Some(probe) = probe.as_deref_mut() {
                let typical = OperandSize::typical(&scratch);
                // The shifts and the result touch every word.
                let division =
                    exact_division_work(typical.significant, significant_words(&divisor))
                        + 2 * typical.words;
                probe.add_work((scratch.len() as u64).saturating_mul(division));
            }
            divide_exactly(&mut scratch, &divisor);

            g = leading(&current).abs();
            h = if delta == 1 {
                g.clone()
            } else {
                let numerator = g.pow(delta as u32);
                let denominator = h.pow((delta - 1) as u32);
                debug_assert!((&numerator % &denominator).is_zero());
                numerator / denominator
            };
            debug_assert!(h.is_positive());
        }
        negate_in_place(&mut scratch);

        observe_sturm_member(
            &scratch,
            count_real_roots,
            count_positive_roots,
            &mut negative_infinity,
            &mut positive_infinity,
            &mut zero_plus,
        );
        std::mem::swap(&mut previous, &mut current);
        std::mem::swap(&mut current, &mut scratch);
    }

    let gcd_degree = degree(&current).unwrap_or(0);
    Some(DerivativeSturmSummary {
        real_roots: negative_infinity
            .changes
            .saturating_sub(positive_infinity.changes),
        positive_roots: zero_plus.changes.saturating_sub(positive_infinity.changes),
        squarefree_degree: polynomial_degree.saturating_sub(gcd_degree),
    })
}

/// Divide every coefficient by a positive `divisor` that divides it exactly.
///
/// A power of two in the divisor is removed by shifts first: `num-bigint`
/// division does not skip low zero words, and the subresultant scaling
/// factors of polynomials with power-of-two root spacings are mostly powers
/// of two.
pub(super) fn divide_exactly(coefficients: &mut [BigInt], divisor: &BigInt) {
    let shift = divisor.trailing_zeros().unwrap_or(0);
    let odd_part = divisor >> shift;
    for coefficient in coefficients {
        debug_assert!((&*coefficient % divisor).is_zero());
        if shift > 0 {
            // Exact: the coefficient is divisible by 2^shift, so the
            // floor shift of a negative value does not round.
            *coefficient >>= shift;
        }
        if !odd_part.is_one() {
            *coefficient /= &odd_part;
        }
    }
}

/// Size of an integer in 64-bit words (at least one).
fn coefficient_words(coefficient: &BigInt) -> u64 {
    coefficient.bits().div_ceil(64).max(1)
}

/// Words of an integer above its trailing zero words (at least one):
/// `num-bigint` multiplication skips low zero words, and subresultants of
/// polynomials with power-of-two root spacings carry large powers of two.
fn significant_words(coefficient: &BigInt) -> u64 {
    let zero_words = coefficient.trailing_zeros().unwrap_or(0) / 64;
    coefficient_words(coefficient)
        .saturating_sub(zero_words)
        .max(1)
}

/// Degree of the square-free part of a `BigInt` polynomial.
///
/// The zero polynomial and nonzero constants both return `0`.
pub fn squarefree_degree_bigint_coeffs(coeffs: &[BigInt]) -> usize {
    derivative_sturm_summary(coeffs, false, false).squarefree_degree
}

/// Count distinct real roots using a signed pseudo-remainder Sturm sequence.
///
/// The input may have repeated roots. The signed PRS of `p` and `p'` ends in
/// their gcd; its endpoint variations count the distinct roots directly.
pub fn count_real_roots_prs_bigint_coeffs(coeffs: &[BigInt]) -> usize {
    derivative_sturm_summary(coeffs, true, false).real_roots
}

/// Count distinct positive roots using a signed pseudo-remainder Sturm sequence.
///
/// The count is over the open interval `(0, +infinity)`.
pub fn count_positive_roots_prs_bigint_coeffs(coeffs: &[BigInt]) -> usize {
    derivative_sturm_summary(coeffs, false, true).positive_roots
}

#[cfg(test)]
pub(super) fn count_positive_roots_from_sturm_chain(chain: &[Vec<BigInt>]) -> usize {
    if chain.is_empty() {
        return 0;
    }
    variations_at_zero_plus(chain).saturating_sub(variations_at_pos_infinity(chain))
}

/// Compute the Sturm--Tarski query of `query` at the real roots of `root_poly`.
///
/// This returns `# {r : query(r)>0} - # {r : query(r)<0}`, where `r` runs over
/// the distinct real roots of the square-free part of `root_poly`.  The
/// implementation uses the signed pseudo-remainder sequence of
/// `P` and `P' * query`, so it avoids isolating roots.
pub fn tarski_query_prs_bigint_coeffs(root_poly: &[BigInt], query: &[BigInt]) -> isize {
    let p = squarefree_part_primitive_bigint_coeffs(root_poly);
    if p.is_empty() || degree(&p).unwrap_or(0) == 0 || trim_slice(query).is_empty() {
        return 0;
    }
    let p_prime_query = poly_mul(&poly_derivative(&p), query);
    if p_prime_query.is_empty() {
        return 0;
    }
    let chain = signed_remainder_sequence(&p, &p_prime_query);
    let variations_neg = variations_at_neg_infinity(&chain);
    let variations_pos = variations_at_pos_infinity(&chain);
    variations_neg as isize - variations_pos as isize
}

/// Count how `test_poly` signs distribute over the distinct real roots of `root_poly`.
///
/// The returned counts are exact.  Roots are not isolated: the function uses
/// Sturm--Tarski queries for `test_poly` and `test_poly^2`.
pub fn count_root_signs_prs_bigint_coeffs(
    root_poly: &[BigInt],
    test_poly: &[BigInt],
) -> RootSignCounts {
    let total = count_real_roots_prs_bigint_coeffs(root_poly);
    if total == 0 {
        return RootSignCounts {
            positive: 0,
            negative: 0,
            zero: 0,
            total: 0,
        };
    }
    let query = trim_slice(test_poly);
    if query.is_empty() {
        return RootSignCounts {
            positive: 0,
            negative: 0,
            zero: total,
            total,
        };
    }

    let signed = tarski_query_prs_bigint_coeffs(root_poly, &query);
    let nonzero = tarski_query_prs_bigint_coeffs(root_poly, &poly_mul(&query, &query));
    debug_assert!(nonzero >= 0);
    debug_assert!(nonzero >= signed.abs());
    debug_assert_eq!((nonzero + signed) % 2, 0);
    debug_assert!(usize::try_from(nonzero).is_ok_and(|n| n <= total));

    // Tarski queries satisfy `|signed| <= nonzero <= total`, so both halves are
    // counts; a violation is a bug that must not pass as a zero count.
    let positive = usize::try_from((nonzero + signed) / 2)
        .expect("Tarski queries give a nonnegative count of positive signs");
    let negative = usize::try_from((nonzero - signed) / 2)
        .expect("Tarski queries give a nonnegative count of negative signs");
    let zero = total.saturating_sub(positive + negative);
    RootSignCounts {
        positive,
        negative,
        zero,
        total,
    }
}

/// Exact real-rootedness via integer Sturm/PRS root counting.
///
/// This is a general method: it works for mixed-sign coefficients as well as
/// one-signed combinatorial polynomials.  It is often useful as a fallback when
/// Bézout matrices become large.
pub fn is_real_rooted_prs_bigint_coeffs(coeffs: &[BigInt]) -> bool {
    let summary = derivative_sturm_summary(coeffs, true, false);
    if summary.squarefree_degree <= 1 {
        return true;
    }
    summary.real_roots == summary.squarefree_degree
}

/// The primitive Sturm chain of the square-free part of `coeffs` (ascending integer
/// coefficients): `p0` is the primitive square-free part with positive leading
/// coefficient, `p1` the primitive part of its derivative, and each further entry the
/// primitive part of the negated pseudo-remainder with a positive multiplier.
///
/// Every entry is a positive multiple of the corresponding polynomial of the
/// Euclidean Sturm chain over `Q`, so it has the same sign at every point, while the
/// coefficients stay integral and primitive. The zero polynomial gives `[[]]`.
///
/// ```
/// use exact_real_roots::primitive_sturm_chain_bigint_coeffs;
/// use num_bigint::BigInt;
/// // (x - 1)^2 (x + 1): square-free part x^2 - 1, derivative 2x -> x, remainder 1.
/// let chain = primitive_sturm_chain_bigint_coeffs(&[1, -1, -1, 1].map(BigInt::from));
/// assert_eq!(chain, [vec![-1, 0, 1], vec![0, 1], vec![1]].map(|p| p.into_iter().map(BigInt::from).collect::<Vec<_>>()));
/// ```
pub fn primitive_sturm_chain_bigint_coeffs(coeffs: &[BigInt]) -> Vec<Vec<BigInt>> {
    sturm_chain_squarefree(coeffs)
}

/// The largest coefficient bit-size seen in a primitive Sturm/PRS chain.
///
/// This is useful for benchmarking and diagnosing coefficient swell.
pub fn primitive_sturm_max_coefficient_bits(coeffs: &[BigInt]) -> u64 {
    sturm_chain_squarefree(coeffs)
        .iter()
        .flat_map(|p| p.iter())
        .map(|c| c.bits())
        .max()
        .unwrap_or(0)
}
