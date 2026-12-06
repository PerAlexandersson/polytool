//! Deterministic streams and matrix constructors shared by the unit tests.

use num_bigint::BigInt;

pub(super) fn bi(v: i64) -> BigInt {
    BigInt::from(v)
}

pub(super) fn bi_mat(rows: &[&[i64]]) -> Vec<Vec<BigInt>> {
    rows.iter()
        .map(|row| row.iter().map(|&v| bi(v)).collect())
        .collect()
}

use num_traits::{One, Zero};
pub(super) fn bareiss_leading_principal_minors_bigint(mat: &[Vec<BigInt>]) -> Option<Vec<BigInt>> {
    let n = mat.len();
    if mat.iter().any(|row| row.len() != n) {
        return None;
    }
    if n == 0 {
        return Some(Vec::new());
    }

    let mut a = mat.to_vec();
    let mut denom = BigInt::one();
    let mut minors = Vec::with_capacity(n);

    for k in 0..n {
        let pivot = a[k][k].clone();
        if pivot.is_zero() {
            if k == n - 1 {
                minors.push(pivot);
                break;
            }
            return None;
        }
        minors.push(pivot.clone());
        if k == n - 1 {
            break;
        }

        let mut next_entries = Vec::with_capacity((n - k - 1) * (n - k - 1));
        for i in (k + 1)..n {
            for j in (k + 1)..n {
                let numerator = &a[i][j] * &pivot - &a[i][k] * &a[k][j];
                if &numerator % &denom != BigInt::zero() {
                    return None;
                }
                next_entries.push((i, j, numerator / &denom));
            }
        }
        for (i, j, value) in next_entries {
            a[i][j] = value;
        }
        denom = pivot;
    }

    Some(minors)
}

/// Preserve the generator and sampling order of each differential suite.
pub(crate) enum Stream {
    SplitMix(u64),
    Lcg(u64),
    Xorshift(u64),
}

impl Stream {
    pub(crate) fn next(&mut self) -> u64 {
        match self {
            Self::SplitMix(state) => {
                *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
                let mut z = *state;
                z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
                z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
                z ^ (z >> 31)
            }
            Self::Lcg(state) => {
                *state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                *state >> 33
            }
            Self::Xorshift(state) => {
                *state ^= *state << 13;
                *state ^= *state >> 7;
                *state ^= *state << 17;
                *state
            }
        }
    }

    pub(crate) fn below(&mut self, bound: u64) -> u64 {
        let bound = if matches!(self, Self::Lcg(_)) {
            bound.max(1)
        } else {
            bound
        };
        self.next() % bound
    }

    pub(crate) fn small(&mut self, radius: i64) -> i64 {
        self.below((2 * radius + 1) as u64) as i64 - radius
    }

    pub(crate) fn signed_bits(&mut self, bits: u32) -> BigInt {
        let mut value = BigInt::zero();
        let mut remaining = bits;
        while remaining > 0 {
            let take = remaining.min(32);
            value = (value << take) + BigInt::from(self.next() >> (64 - take));
            remaining -= take;
        }
        if self.below(2) == 0 {
            -value
        } else {
            value
        }
    }
}
