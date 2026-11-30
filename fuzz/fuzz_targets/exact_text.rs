//! Canonical text and byte codecs: no panic, and every accepted input
//! re-encodes to the same text or bytes.
#![no_main]

use libfuzzer_sys::fuzz_target;
use polytool::exact_encoding::{
    format_integer, format_rational, integer_from_bytes, integer_to_bytes, parse_integer,
    parse_rational, ByteOrder, IntegerEncoding,
};

/// Bit limit checked before any allocation (decoders must honour it).
const MAX_BITS: u64 = 1 << 16;

fuzz_target!(|data: &[u8]| {
    if let Ok(text) = std::str::from_utf8(data) {
        for encoding in [IntegerEncoding::Decimal, IntegerEncoding::Hex] {
            if let Ok(value) = parse_integer(text, encoding, MAX_BITS) {
                assert_eq!(format_integer(&value, encoding), text);
            }
            if let Ok(value) = parse_rational(text, encoding, MAX_BITS) {
                assert_eq!(format_rational(&value, encoding), text);
            }
        }
    }
    for order in [ByteOrder::LittleEndian, ByteOrder::BigEndian] {
        if let Ok(value) = integer_from_bytes(data, order, MAX_BITS) {
            assert_eq!(integer_to_bytes(&value, order), data);
        }
    }
});
