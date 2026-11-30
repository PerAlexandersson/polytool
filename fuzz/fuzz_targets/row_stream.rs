//! Row streams (exact binary containers and JSON lines): no panic and bounded
//! work on arbitrary input; reading stops at the first error.
#![no_main]

use libfuzzer_sys::fuzz_target;
use num_bigint::BigInt;
use num_rational::BigRational;
use polytool::exact_binary::{ExactBinaryLimits, ExactRowReader, RowStreamFormat};

fn drain<T: polytool::exact_binary::ExactRowElement>(data: &[u8], format: RowStreamFormat) {
    let limits = ExactBinaryLimits {
        max_depth: 32,
        max_integer_bits: 1 << 16,
        max_item_bytes: 1 << 20,
    };
    let Ok(mut reader) = ExactRowReader::<T, _>::new(data, format, limits) else {
        return;
    };
    while let Ok(Some(_)) = reader.read_row() {}
}

fuzz_target!(|data: &[u8]| {
    for format in [RowStreamFormat::Cbor, RowStreamFormat::JsonLines] {
        drain::<BigInt>(data, format);
        drain::<BigRational>(data, format);
    }
});
