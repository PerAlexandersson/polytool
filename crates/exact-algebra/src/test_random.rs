//! Deterministic word generators for differential tests and workload fixtures.
//! Callers retain the seed and choose how to reduce each generated word.

/// The next word of the 64-bit linear congruential stream with increment `increment`.
pub fn lcg64_with_increment(state: u64, increment: u64) -> u64 {
    state
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(increment)
}

/// The next word using the standard increment of the workload fixtures.
pub fn lcg64(state: u64) -> u64 {
    lcg64_with_increment(state, 1_442_695_040_888_963_407)
}

/// Advance SplitMix64 and return its mixed output word.
pub fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// The next word of the xorshift64 stream with shifts 13, 7 and 17.
pub fn xorshift64(mut state: u64) -> u64 {
    state ^= state << 13;
    state ^= state >> 7;
    state ^ (state << 17)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixture_streams_keep_their_first_two_words_from_seed_one() {
        let first = lcg64(1);
        assert_eq!(
            [first, lcg64(first)],
            [0x6c57_6fac_43fd_007c, 0x8268_86b3_864a_1b1b]
        );
        let first = lcg64_with_increment(1, 1);
        assert_eq!(
            [first, lcg64_with_increment(first, 1)],
            [0x5851_f42d_4c95_7f2e, 0xc0b1_8ccf_4e25_2d17]
        );
        let first = xorshift64(1);
        assert_eq!(
            [first, xorshift64(first)],
            [0x4082_2041, 0x1000_4106_0c01_1441]
        );
        let mut state = 1;
        assert_eq!(
            [splitmix64(&mut state), splitmix64(&mut state)],
            [0x910a_2dec_8902_5cc1, 0xbeeb_8da1_658e_ec67]
        );
    }
}
