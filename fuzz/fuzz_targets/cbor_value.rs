//! Deterministic CBOR values: no panic, limits hold, and every accepted value
//! re-encodes to exactly the input bytes (canonical form).
#![no_main]

use libfuzzer_sys::fuzz_target;
use polytool::exact_binary::{decode_value, encode_value, ExactBinaryLimits};

fuzz_target!(|data: &[u8]| {
    let limits = ExactBinaryLimits {
        max_depth: 32,
        max_integer_bits: 1 << 16,
        max_item_bytes: 1 << 20,
    };
    if let Ok(value) = decode_value(data, limits) {
        assert_eq!(encode_value(&value), data);
    }
});
