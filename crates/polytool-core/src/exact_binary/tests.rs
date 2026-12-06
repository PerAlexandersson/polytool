//! Canonical encodings, rejection cases, container verification, JSON mirrors
//! and the seeded mutation gate of the exact binary format.

use super::*;
use num_bigint::{BigInt, BigUint, Sign};
use num_rational::BigRational;
use num_traits::{One, Zero};
use std::collections::BTreeMap;

/// Deterministic splitmix64 stream.
struct SplitMix64(u64);

impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn below(&mut self, bound: usize) -> usize {
        (self.next() % bound as u64) as usize
    }

    fn integer_with_bits(&mut self, bits: u64) -> BigInt {
        if bits == 0 {
            return BigInt::zero();
        }
        let bytes: Vec<u8> = (0..bits.div_ceil(8)).map(|_| self.next() as u8).collect();
        let mut magnitude = BigUint::from_bytes_le(&bytes);
        magnitude &= (BigUint::one() << bits) - 1u32;
        magnitude |= BigUint::one() << (bits - 1);
        let sign = if self.next() & 1 == 1 {
            Sign::Minus
        } else {
            Sign::Plus
        };
        BigInt::from_biguint(sign, magnitude)
    }

    fn value(&mut self, depth: usize) -> ExactValue {
        match self.below(if depth == 0 { 4 } else { 6 }) {
            0 => {
                let bits = self.next() % 150;
                ExactValue::Integer(self.integer_with_bits(bits))
            }
            1 => ExactValue::Text(
                ["", "a", "é", "rows", "polytool", "x\u{0}y"][self.below(6)].to_string(),
            ),
            2 => [
                ExactValue::Null,
                ExactValue::Boolean(false),
                ExactValue::Boolean(true),
            ][self.below(3)]
            .clone(),
            3 => {
                let (numerator_bits, denominator_bits) = (self.next() % 80, 1 + self.next() % 80);
                ExactValue::from_rational(&BigRational::new(
                    self.integer_with_bits(numerator_bits),
                    self.integer_with_bits(denominator_bits),
                ))
            }
            4 => ExactValue::Array((0..self.below(5)).map(|_| self.value(depth - 1)).collect()),
            _ => ExactValue::Map(
                (0..self.below(5))
                    .map(|_| {
                        (
                            ["a", "b", "aa", "id", "rows", "é", ""][self.below(7)].to_string(),
                            self.value(depth - 1),
                        )
                    })
                    .collect(),
            ),
        }
    }
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|byte| format!("{byte:02x}")).collect()
}

fn unhex(text: &str) -> Vec<u8> {
    (0..text.len())
        .step_by(2)
        .map(|index| u8::from_str_radix(&text[index..index + 2], 16).unwrap())
        .collect()
}

fn int(text: &str) -> ExactValue {
    ExactValue::Integer(text.parse().unwrap())
}

fn limits() -> ExactBinaryLimits {
    ExactBinaryLimits::default()
}

#[test]
fn rfc_8949_examples_encode_and_decode() {
    // RFC 8949 Appendix A (the deterministic subset).
    let cases = [
        (int("0"), "00"),
        (int("1"), "01"),
        (int("10"), "0a"),
        (int("23"), "17"),
        (int("24"), "1818"),
        (int("25"), "1819"),
        (int("100"), "1864"),
        (int("1000"), "1903e8"),
        (int("1000000"), "1a000f4240"),
        (int("1000000000000"), "1b000000e8d4a51000"),
        (int("18446744073709551615"), "1bffffffffffffffff"),
        (int("18446744073709551616"), "c249010000000000000000"),
        (int("-18446744073709551616"), "3bffffffffffffffff"),
        (int("-18446744073709551617"), "c349010000000000000000"),
        (int("-1"), "20"),
        (int("-10"), "29"),
        (int("-100"), "3863"),
        (int("-1000"), "3903e7"),
        (ExactValue::Boolean(false), "f4"),
        (ExactValue::Boolean(true), "f5"),
        (ExactValue::Null, "f6"),
        (ExactValue::from(""), "60"),
        (ExactValue::from("a"), "6161"),
        (ExactValue::from("IETF"), "6449455446"),
        (ExactValue::from("\u{00fc}"), "62c3bc"),
        (ExactValue::Array(vec![]), "80"),
        (
            ExactValue::Array(vec![int("1"), int("2"), int("3")]),
            "83010203",
        ),
        (ExactValue::Map(BTreeMap::new()), "a0"),
        (
            ExactValue::map([
                ("a", int("1")),
                ("b", ExactValue::Array(vec![int("2"), int("3")])),
            ]),
            "a26161016162820203",
        ),
    ];
    for (value, expected) in cases {
        let bytes = encode_value(&value);
        assert_eq!(hex(&bytes), expected, "{value:?}");
        assert_eq!(decode_value(&bytes, limits()).unwrap(), value, "{expected}");
    }
}

#[test]
fn integer_edge_values_round_trip() {
    let mut values = vec![BigInt::zero(), BigInt::one(), -BigInt::one()];
    for exponent in [5u32, 8, 16, 32, 63, 64, 65, 128, 1000] {
        let power = BigInt::one() << exponent;
        for value in [&power - 1, power.clone(), &power + 1] {
            values.push(-&value);
            values.push(value);
        }
    }
    let mut rng = SplitMix64(0x5eed_0099);
    for bits in [10_000u64, 100_000, 1_000_000] {
        values.push(rng.integer_with_bits(bits));
    }
    for value in values {
        let mut bytes = Vec::new();
        encode_integer_into(&value, &mut bytes);
        let decoded = decode_value(&bytes, limits()).unwrap();
        assert_eq!(decoded.as_integer(), Some(&value));
        // Bignums exactly outside [-2^64, 2^64 - 1].
        let in_range = value >= -(BigInt::one() << 64u32) && value < (BigInt::one() << 64u32);
        assert_eq!(bytes[0] >> 5 == 6, !in_range, "{value}");
        let tight = ExactBinaryLimits {
            max_integer_bits: value.bits(),
            ..limits()
        };
        assert!(decode_value(&bytes, tight).is_ok());
        if value.bits() > 0 {
            let too_tight = ExactBinaryLimits {
                max_integer_bits: value.bits() - 1,
                ..limits()
            };
            assert!(matches!(
                decode_value(&bytes, too_tight),
                Err(ExactBinaryError::IntegerTooLarge { .. })
            ));
        }
    }
}

#[test]
fn map_keys_are_sorted_length_first() {
    let value = ExactValue::map([("b", 1), ("aa", 2), ("a", 3), ("ab", 4)]);
    assert_eq!(
        hex(&encode_value(&value)),
        "a4 616103 616201 62616102 62616204".replace(' ', "")
    );
}

#[test]
fn rationals_and_polynomials_are_canonical_arrays() {
    let half = BigRational::new(BigInt::from(-1), BigInt::from(2));
    assert_eq!(
        hex(&encode_rational_polynomial(std::slice::from_ref(&half))),
        "81822002"
    );
    assert_eq!(
        decode_rational_polynomial(&unhex("81822002"), limits()).unwrap(),
        vec![half]
    );
    let polynomial = [BigInt::from(1), BigInt::from(-3), BigInt::one() << 70u32];
    let bytes = encode_integer_polynomial(&polynomial);
    assert_eq!(
        decode_integer_polynomial(&bytes, limits()).unwrap(),
        polynomial
    );
    // Integers are [n, 1]; non-canonical pairs are valid values but not rationals.
    assert_eq!(
        ExactValue::from_rational(&BigRational::from_integer(BigInt::from(3))),
        ExactValue::Array(vec![int("3"), int("1")])
    );
    for bad in [
        "8202 04",
        "8201 00",
        "8201 20",
        "8200 02",
        "8201",
        "820102 03",
    ] {
        let bytes = unhex(&bad.replace(' ', ""));
        if let Ok(value) = decode_value(&bytes, limits()) {
            assert!(value.to_rational().is_err(), "{bad}");
        }
    }
}

#[test]
fn rejects_everything_outside_the_canonical_subset() {
    use ExactBinaryError as E;
    use NonCanonicalReason as N;
    use UnsupportedItem as U;
    type Check = fn(&ExactBinaryError) -> bool;
    let cases: Vec<(&str, Check)> = vec![
        ("1817", |e| {
            matches!(
                e,
                E::NonCanonical {
                    reason: N::NonShortestHead,
                    ..
                }
            )
        }),
        ("190017", |e| {
            matches!(
                e,
                E::NonCanonical {
                    reason: N::NonShortestHead,
                    ..
                }
            )
        }),
        ("1a0000ffff", |e| {
            matches!(
                e,
                E::NonCanonical {
                    reason: N::NonShortestHead,
                    ..
                }
            )
        }),
        ("1b00000000ffffffff", |e| {
            matches!(
                e,
                E::NonCanonical {
                    reason: N::NonShortestHead,
                    ..
                }
            )
        }),
        ("7801 61", |e| {
            matches!(
                e,
                E::NonCanonical {
                    reason: N::NonShortestHead,
                    ..
                }
            )
        }),
        ("c248 0100000000000000", |e| {
            matches!(
                e,
                E::NonCanonical {
                    reason: N::BignumInIntegerRange,
                    ..
                }
            )
        }),
        ("c240", |e| {
            matches!(
                e,
                E::NonCanonical {
                    reason: N::BignumInIntegerRange,
                    ..
                }
            )
        }),
        ("c349 000100000000000000", |e| {
            matches!(
                e,
                E::NonCanonical {
                    reason: N::BignumLeadingZero,
                    ..
                }
            )
        }),
        ("a2 6162 01 6161 02", |e| {
            matches!(
                e,
                E::NonCanonical {
                    reason: N::UnsortedMapKeys,
                    ..
                }
            )
        }),
        ("a2 6261 61 01 6162 02", |e| {
            matches!(
                e,
                E::NonCanonical {
                    reason: N::UnsortedMapKeys,
                    ..
                }
            )
        }),
        ("a2 6161 01 6161 02", |e| {
            matches!(
                e,
                E::NonCanonical {
                    reason: N::DuplicateMapKey,
                    ..
                }
            )
        }),
        ("a1 01 01", |e| {
            matches!(
                e,
                E::Unsupported {
                    item: U::NonTextMapKey,
                    ..
                }
            )
        }),
        ("f97e00", |e| {
            matches!(e, E::Unsupported { item: U::Float, .. })
        }),
        ("fa47c35000", |e| {
            matches!(e, E::Unsupported { item: U::Float, .. })
        }),
        ("fb3ff199999999999a", |e| {
            matches!(e, E::Unsupported { item: U::Float, .. })
        }),
        ("f7", |e| {
            matches!(
                e,
                E::Unsupported {
                    item: U::SimpleValue,
                    ..
                }
            )
        }),
        ("f0", |e| {
            matches!(
                e,
                E::Unsupported {
                    item: U::SimpleValue,
                    ..
                }
            )
        }),
        ("f818", |e| {
            matches!(
                e,
                E::Unsupported {
                    item: U::SimpleValue,
                    ..
                }
            )
        }),
        ("ff", |e| {
            matches!(
                e,
                E::Unsupported {
                    item: U::IndefiniteLength,
                    ..
                }
            )
        }),
        ("9f01ff", |e| {
            matches!(
                e,
                E::Unsupported {
                    item: U::IndefiniteLength,
                    ..
                }
            )
        }),
        ("7f6161ff", |e| {
            matches!(
                e,
                E::Unsupported {
                    item: U::IndefiniteLength,
                    ..
                }
            )
        }),
        ("bf6161 01ff", |e| {
            matches!(
                e,
                E::Unsupported {
                    item: U::IndefiniteLength,
                    ..
                }
            )
        }),
        ("1c", |e| {
            matches!(
                e,
                E::Unsupported {
                    item: U::ReservedHead,
                    ..
                }
            )
        }),
        ("4100", |e| {
            matches!(
                e,
                E::Unsupported {
                    item: U::ByteString,
                    ..
                }
            )
        }),
        ("c100", |e| matches!(e, E::Unsupported { item: U::Tag, .. })),
        ("d8 02 49 010000000000000000", |e| {
            matches!(
                e,
                E::NonCanonical {
                    reason: N::NonShortestHead,
                    ..
                }
            )
        }),
        ("d8 18 00", |e| {
            matches!(e, E::Unsupported { item: U::Tag, .. })
        }),
        ("c2 6161", |e| {
            matches!(e, E::Unsupported { item: U::Tag, .. })
        }),
        ("62 c328", |e| matches!(e, E::InvalidUtf8 { .. })),
        ("8201", |e| matches!(e, E::Truncated { .. })),
        ("", |e| matches!(e, E::Truncated { .. })),
        ("1b ffff", |e| matches!(e, E::Truncated { .. })),
        ("9b ffffffffffffffff", |e| matches!(e, E::Truncated { .. })),
        ("bb ffffffffffffffff", |e| matches!(e, E::Truncated { .. })),
        ("7b ffffffffffffffff 61", |e| {
            matches!(e, E::Truncated { .. })
        }),
        ("c2 5b ffffffffffffffff 01", |e| {
            matches!(e, E::IntegerTooLarge { .. })
        }),
        ("0101", |e| matches!(e, E::TrailingData { offset: 1 })),
    ];
    for (input, expected) in cases {
        let bytes = unhex(&input.replace(' ', ""));
        let error = decode_value(&bytes, limits()).expect_err(input);
        assert!(expected(&error), "{input}: {error:?}");
        assert!(!error.to_string().is_empty());
        assert!(projection_parity(&container_with_array_element(&bytes), limits()).is_err());
    }
}

#[test]
fn depth_and_item_limits() {
    let nested = |depth: usize| {
        let mut bytes = vec![0x81; depth];
        bytes.push(0x00);
        bytes
    };
    let shallow = ExactBinaryLimits {
        max_depth: 4,
        ..limits()
    };
    assert!(decode_value(&nested(4), shallow).is_ok());
    assert!(matches!(
        decode_value(&nested(5), shallow),
        Err(ExactBinaryError::DepthLimit { max_depth: 4, .. })
    ));
    let small = ExactBinaryLimits {
        max_item_bytes: 4,
        ..limits()
    };
    assert!(decode_value(&unhex("83010203"), small).is_ok());
    assert!(matches!(
        decode_value(&unhex("8401020304"), small),
        Err(ExactBinaryError::ItemTooLarge { .. })
    ));
    assert!(matches!(
        decode_value(&unhex("65616263646566"), small),
        Err(ExactBinaryError::ItemTooLarge { .. })
    ));
}

fn sample_header() -> ExactBinaryHeader {
    let mut header = ExactBinaryHeader::new(OEIS_ROWS_SCHEMA, ExactValueKind::Rows)
        .with_metadata("first_index", 1)
        .with_metadata("first_row", 1)
        .with_metadata("id", "A008292")
        .with_metadata("row_count", 3);
    header.producer = "polytool 0.9.0".to_string();
    header
}

fn sample_rows() -> Vec<Vec<BigInt>> {
    [vec![1], vec![1, 1], vec![1, 4, 1]]
        .iter()
        .map(|row| row.iter().map(|&value| BigInt::from(value)).collect())
        .collect()
}

fn sample_container() -> Vec<u8> {
    let mut writer = ExactBinaryWriter::new(Vec::new(), &sample_header()).unwrap();
    for row in sample_rows() {
        writer.write_integer_row(&row).unwrap();
    }
    writer.finish().unwrap().0
}

/// The worked example of `doc/binary-format.md`, pinned as format version 1.
/// The expected bytes were produced independently with Python's `cbor2`
/// (`dumps(..., canonical=True)`) and `hashlib.sha256`.
const GOLDEN_CONTAINER_HEX: &str = concat!(
    "a666666f726d617475706f6c79746f6f6c2e65786163742d62696e61727966736368656d6175706f",
    "6c79746f6f6c2e6f6569732d726f77732e7631686d65746164617461a46269646741303038323932",
    "6966697273745f726f770169726f775f636f756e74036b66697273745f696e646578016870726f64",
    "756365726e706f6c79746f6f6c20302e392e306a76616c75655f6b696e6464726f77736e666f726d",
    "61745f76657273696f6e01810182010183010401a363656e6475706f6c79746f6f6c2e6578616374",
    "2d62696e617279667368613235367840396631386232636136333565613066373730373634646436",
    "64313435356265323733666564323330613630316136333238326130386261626562376138643862",
    "6a6974656d5f636f756e7403",
);

#[test]
fn golden_container_pins_format_version_one() {
    let bytes = sample_container();
    assert_eq!(hex(&bytes), GOLDEN_CONTAINER_HEX);
}

#[test]
fn containers_round_trip_and_verify_the_trailer() {
    let bytes = sample_container();
    let mut reader = ExactBinaryReader::new(bytes.as_slice(), limits()).unwrap();
    assert_eq!(reader.header(), &sample_header());
    let mut rows = Vec::new();
    while let Some(row) = reader.read_integer_row().unwrap() {
        rows.push(row);
    }
    assert_eq!(rows, sample_rows());
    let trailer = reader.trailer().unwrap().clone();
    assert_eq!(trailer.item_count, 3);
    let trailer_bytes = encode_value(&trailer.to_value());
    let content = &bytes[..bytes.len() - trailer_bytes.len()];
    assert_eq!(trailer.sha256, crate::digest::sha256_hex(content));
    assert_eq!(reader.read_value().unwrap(), None);
    assert_eq!(reader.next().map(|item| item.is_ok()), None);
}

#[test]
fn every_truncation_is_detected() {
    let bytes = sample_container();
    let header_length = encode_value(&sample_header().to_value()).len();
    let mut boundaries = vec![header_length];
    for row in sample_rows() {
        let last = *boundaries.last().unwrap();
        boundaries.push(last + encode_integer_polynomial(&row).len());
    }
    for length in 0..bytes.len() {
        let result = ExactBinaryReader::new(&bytes[..length], limits())
            .and_then(|reader| reader.collect::<Result<Vec<_>, _>>());
        let error = result.expect_err("a strict prefix is never a valid container");
        if boundaries.contains(&length) {
            assert!(
                matches!(error, ExactBinaryError::MissingTrailer { .. }),
                "{length}: {error:?}"
            );
        } else {
            assert!(
                matches!(
                    error,
                    ExactBinaryError::Truncated { .. } | ExactBinaryError::InvalidHeader { .. }
                ),
                "{length}: {error:?}"
            );
        }
    }
}

#[test]
fn trailer_mismatches_and_trailing_data_are_rejected() {
    let bytes = sample_container();
    let header_length = encode_value(&sample_header().to_value()).len();
    // Change the row [1] into [2]: still canonical, but the digest differs.
    let mut altered = bytes.clone();
    assert_eq!(&altered[header_length..header_length + 2], [0x81, 0x01]);
    altered[header_length + 1] = 0x02;
    let error = ExactBinaryReader::new(altered.as_slice(), limits())
        .unwrap()
        .collect::<Result<Vec<_>, _>>()
        .unwrap_err();
    assert!(
        matches!(error, ExactBinaryError::DigestMismatch { .. }),
        "{error:?}"
    );

    let mut extended = bytes.clone();
    extended.push(0x00);
    let error = ExactBinaryReader::new(extended.as_slice(), limits())
        .unwrap()
        .collect::<Result<Vec<_>, _>>()
        .unwrap_err();
    assert!(matches!(error, ExactBinaryError::TrailingData { .. }));

    // A trailer with a wrong count (and the right digest of what precedes it).
    let mut content = Vec::new();
    encode_value_into(&sample_header().to_value(), &mut content);
    let trailer = ExactBinaryTrailer {
        item_count: 1,
        sha256: crate::digest::sha256_hex(&content),
    };
    encode_value_into(&trailer.to_value(), &mut content);
    let error = ExactBinaryReader::new(content.as_slice(), limits())
        .unwrap()
        .read_value()
        .unwrap_err();
    assert!(matches!(
        error,
        ExactBinaryError::ItemCountMismatch {
            declared: 1,
            actual: 0
        }
    ));
}

#[test]
fn header_validation() {
    let header_bytes = |value: &ExactValue| {
        let mut bytes = encode_value(value);
        bytes.extend(encode_value(
            &ExactBinaryTrailer {
                item_count: 0,
                sha256: crate::digest::sha256_hex(&bytes),
            }
            .to_value(),
        ));
        bytes
    };
    let open = |bytes: &[u8]| ExactBinaryReader::new(bytes, limits()).map(|_| ());
    assert!(open(&header_bytes(&sample_header().to_value())).is_ok());
    let mut future = sample_header().to_value();
    if let ExactValue::Map(entries) = &mut future {
        entries.insert("format_version".into(), int("2"));
        entries.insert("new_field".into(), int("0"));
    }
    assert!(matches!(
        open(&header_bytes(&future)),
        Err(ExactBinaryError::UnsupportedFormatVersion { version: 2 })
    ));
    for key in ["schema", "metadata", "producer", "value_kind"] {
        let mut missing = sample_header().to_value();
        if let ExactValue::Map(entries) = &mut missing {
            entries.remove(key);
        }
        assert!(matches!(
            open(&header_bytes(&missing)),
            Err(ExactBinaryError::InvalidHeader { .. })
        ));
    }
    assert!(matches!(
        open(&encode_value(&int("1"))),
        Err(ExactBinaryError::InvalidHeader { .. })
    ));
    assert!(matches!(
        open(&[]),
        Err(ExactBinaryError::InvalidHeader { .. })
    ));
}

#[test]
fn writer_rules_for_reports_and_trailer_lookalikes() {
    let header = ExactBinaryHeader::new("example.report.v1", ExactValueKind::Report);
    let writer = ExactBinaryWriter::new(Vec::new(), &header).unwrap();
    assert!(matches!(
        writer.finish(),
        Err(ExactBinaryError::ReportItemCount { items: 0 })
    ));
    let mut writer = ExactBinaryWriter::new(Vec::new(), &header).unwrap();
    writer.write_value(&int("1")).unwrap();
    assert!(matches!(
        writer.write_value(&int("2")),
        Err(ExactBinaryError::ReportItemCount { items: 2 })
    ));
    let lookalike = ExactValue::map([("end", EXACT_BINARY_FORMAT)]);
    assert!(matches!(
        writer.write_value(&lookalike),
        Err(ExactBinaryError::RecordResemblesTrailer)
    ));
    let (bytes, trailer) = writer.finish().unwrap();
    assert_eq!(trailer.item_count, 1);
    let values: Vec<ExactValue> = ExactBinaryReader::new(bytes.as_slice(), limits())
        .unwrap()
        .collect::<Result<_, _>>()
        .unwrap();
    assert_eq!(values, [int("1")]);
}

#[test]
fn row_streams_round_trip_in_both_formats() {
    let integer_rows = sample_rows();
    let rational_rows: Vec<Vec<BigRational>> = vec![
        vec![BigRational::new(BigInt::from(1), BigInt::from(2))],
        vec![],
        vec![
            BigRational::from_integer(BigInt::from(-7)),
            BigRational::new(BigInt::one() << 80u32, BigInt::from(3)),
        ],
    ];
    let header = ExactBinaryHeader::new("example.rows.v1", ExactValueKind::Rows);
    for format in [RowStreamFormat::JsonLines, RowStreamFormat::Cbor] {
        let rows = integer_rows.iter().map(Ok::<_, std::convert::Infallible>);
        let (bytes, count) = write_rows(Vec::new(), format, &header, rows).unwrap();
        assert_eq!(count, 3);
        let read: Vec<Vec<BigInt>> = ExactRowReader::new(bytes.as_slice(), format, limits())
            .unwrap()
            .collect::<Result<_, _>>()
            .unwrap();
        assert_eq!(read, integer_rows);

        let rows = rational_rows.iter().map(Ok::<_, std::convert::Infallible>);
        let (bytes, _) = write_rows(Vec::new(), format, &header, rows).unwrap();
        let read: Vec<Vec<BigRational>> = ExactRowReader::new(bytes.as_slice(), format, limits())
            .unwrap()
            .collect::<Result<_, _>>()
            .unwrap();
        assert_eq!(read, rational_rows);
    }
    let (lines, _) = write_rows(
        Vec::new(),
        RowStreamFormat::JsonLines,
        &header,
        rational_rows.iter().map(Ok::<_, std::convert::Infallible>),
    )
    .unwrap();
    assert_eq!(
        String::from_utf8(lines).unwrap(),
        "[\"1/2\"]\n[]\n[\"-7\",\"1208925819614629174706176/3\"]\n"
    );
}

#[test]
fn a_failing_row_source_leaves_a_detectably_truncated_container() {
    let header = ExactBinaryHeader::new("example.rows.v1", ExactValueKind::Rows);
    let rows = vec![Ok(vec![BigInt::one()]), Err("row 1 failed")];
    let mut sink = Vec::new();
    let error = write_rows(&mut sink, RowStreamFormat::Cbor, &header, rows).unwrap_err();
    assert!(matches!(error, RowStreamError::Source("row 1 failed")));
    let mut reader =
        ExactRowReader::<BigInt, _>::new(sink.as_slice(), RowStreamFormat::Cbor, limits()).unwrap();
    assert_eq!(reader.next().unwrap().unwrap(), vec![BigInt::one()]);
    assert!(matches!(
        reader.next(),
        Some(Err(ExactBinaryError::MissingTrailer { items_read: 1 }))
    ));
    assert!(reader.next().is_none());
}

#[test]
fn json_lines_rows_are_strict() {
    for line in [
        "[\"01\"]\n",
        "[1]\n",
        "{}\n",
        "[\"0x1\"]\n",
        "[\"2/4\"]\n",
        "\n",
    ] {
        let mut reader = ExactRowReader::<BigRational, _>::new(
            line.as_bytes(),
            RowStreamFormat::JsonLines,
            limits(),
        )
        .unwrap();
        assert!(reader.next().unwrap().is_err(), "{line:?}");
    }
}

fn round_trip_json(text: &str) -> (Vec<u8>, String) {
    let document: serde_json::Value = serde_json::from_str(text).unwrap();
    let (bytes, _) = json_document_to_exact_binary(&document, Vec::new(), limits()).unwrap();
    let reader = ExactBinaryReader::new(bytes.as_slice(), limits()).unwrap();
    let json = write_exact_binary_as_json(reader, Vec::new(), JsonLayout::Pretty).unwrap();
    (bytes, String::from_utf8(json).unwrap())
}

#[test]
fn json_mirrors_round_trip_byte_for_byte() {
    let big = (BigInt::one() << 200u32).to_string();
    let oeis = serde_json::json!({
        "schema": OEIS_ROWS_SCHEMA,
        "id": "A008292",
        "first_row": 1,
        "first_index": 1,
        "row_count": 3,
        "rows": [["1"], [], ["-1", big, "0"]],
    });
    let recurrence = serde_json::json!({
        "first_index": 0,
        "polynomials": [["1"], ["1/2", "-3", "5/7"]],
    });
    let report = serde_json::json!({
        "schema": "polytool.example-report.v1",
        "nested": {"flag": true, "nothing": null, "list": [1, -2, "3"]},
        "count": u64::MAX,
        "negative": i64::MIN,
    });
    for (document, schema, kind) in [
        (&oeis, OEIS_ROWS_SCHEMA, ExactValueKind::Rows),
        (&recurrence, RECURRENCE_ROWS_SCHEMA, ExactValueKind::Rows),
        (
            &report,
            "polytool.example-report.v1",
            ExactValueKind::Report,
        ),
        (
            &serde_json::json!([1, 2]),
            UNSPECIFIED_SCHEMA,
            ExactValueKind::Report,
        ),
    ] {
        let text = serde_json::to_string_pretty(document).unwrap() + "\n";
        let (bytes, json) = round_trip_json(&text);
        assert_eq!(json, text);
        let header = ExactBinaryReader::new(bytes.as_slice(), limits())
            .unwrap()
            .header()
            .clone();
        assert_eq!((header.schema.as_str(), header.value_kind), (schema, kind));
    }
    // The rows are native integers in the container.
    let (bytes, _) = round_trip_json(&serde_json::to_string(&oeis).unwrap());
    let mut reader = ExactBinaryReader::new(bytes.as_slice(), limits()).unwrap();
    assert!(!reader.header().metadata.contains_key("schema"));
    reader.read_integer_row().unwrap();
    reader.read_integer_row().unwrap();
    assert_eq!(
        reader.read_integer_row().unwrap().unwrap()[1],
        BigInt::one() << 200u32
    );
    // Compact layout.
    let (bytes, _) = round_trip_json(&serde_json::to_string(&recurrence).unwrap());
    let reader = ExactBinaryReader::new(bytes.as_slice(), limits()).unwrap();
    let compact = write_exact_binary_as_json(reader, Vec::new(), JsonLayout::Compact).unwrap();
    assert_eq!(
        String::from_utf8(compact).unwrap(),
        serde_json::to_string(&recurrence).unwrap() + "\n"
    );
}

#[test]
fn json_mirror_rejections() {
    let convert = |document: serde_json::Value| {
        json_document_to_exact_binary(&document, Vec::new(), limits()).map(|_| ())
    };
    assert!(matches!(
        convert(serde_json::json!({"value": 1.5})),
        Err(ExactBinaryError::UnsupportedJson { .. })
    ));
    assert!(matches!(
        convert(serde_json::json!({"schema": OEIS_ROWS_SCHEMA, "rows": [["007"]]})),
        Err(ExactBinaryError::InvalidExactText { .. })
    ));
    assert!(matches!(
        convert(serde_json::json!({"schema": OEIS_ROWS_SCHEMA, "rows": [[7]]})),
        Err(ExactBinaryError::UnsupportedJson { .. })
    ));
    assert!(matches!(
        convert(serde_json::json!({"first_index": 0, "polynomials": [["2/4"]]})),
        Err(ExactBinaryError::InvalidExactText { .. })
    ));
    // A rows container of an unregistered schema has no JSON form.
    let header = ExactBinaryHeader::new("example.rows.v1", ExactValueKind::Rows);
    let (bytes, _) = write_rows(
        Vec::new(),
        RowStreamFormat::Cbor,
        &header,
        sample_rows()
            .into_iter()
            .map(Ok::<_, std::convert::Infallible>),
    )
    .unwrap();
    let reader = ExactBinaryReader::new(bytes.as_slice(), limits()).unwrap();
    assert!(matches!(
        write_exact_binary_as_json(reader, Vec::new(), JsonLayout::Pretty),
        Err(ExactBinaryError::UnsupportedJson { .. })
    ));
    // Header metadata must not hold the rows field.
    let fields = BTreeMap::from([("rows".to_string(), ExactValue::Null)]);
    assert!(exact_binary_rows_header(OEIS_ROWS_SCHEMA, &fields).is_err());
}

#[test]
fn json_rows_document_streams_serde_json_bytes() {
    let fields = BTreeMap::from([
        ("first_index".to_string(), ExactValue::from(0)),
        ("schema".to_string(), ExactValue::from(OEIS_ROWS_SCHEMA)),
        ("z".to_string(), ExactValue::from("last")),
    ]);
    for rows in [vec![], sample_rows()] {
        let expected_document = serde_json::json!({
            "first_index": 0,
            "schema": OEIS_ROWS_SCHEMA,
            "z": "last",
            "rows": rows
                .iter()
                .map(|row| row.iter().map(ToString::to_string).collect::<Vec<_>>())
                .collect::<Vec<_>>(),
        });
        for layout in [JsonLayout::Pretty, JsonLayout::Compact] {
            let expected = match layout {
                JsonLayout::Pretty => serde_json::to_string_pretty(&expected_document),
                JsonLayout::Compact => serde_json::to_string(&expected_document),
            }
            .unwrap()
                + "\n";
            let (bytes, count) = write_json_rows_document(
                Vec::new(),
                layout,
                &fields,
                "rows",
                rows.iter().map(Ok::<_, std::convert::Infallible>),
            )
            .unwrap();
            assert_eq!(count, rows.len() as u64);
            assert_eq!(String::from_utf8(bytes).unwrap(), expected);
        }
    }
    let failing = vec![Ok(vec![BigInt::one()]), Err("generator failed")];
    let error = write_json_rows_document(Vec::new(), JsonLayout::Pretty, &fields, "rows", failing)
        .unwrap_err();
    assert!(matches!(error, RowStreamError::Source("generator failed")));
}

/// Mutations of `bytes`: bit flips, truncations, insertions and edits of
/// head bytes (which carry the lengths and counts).
fn mutate(rng: &mut SplitMix64, bytes: &[u8]) -> Vec<u8> {
    let mut mutated = bytes.to_vec();
    for _ in 0..1 + rng.below(3) {
        if mutated.is_empty() {
            mutated.push(rng.next() as u8);
            continue;
        }
        let position = rng.below(mutated.len());
        match rng.below(5) {
            0 => mutated[position] ^= 1 << rng.below(8),
            1 => mutated.truncate(position),
            2 => mutated.insert(position, rng.next() as u8),
            3 => {
                // Keep the major type, change the length/argument bits.
                mutated[position] = (mutated[position] & 0xe0) | (rng.next() as u8 & 0x1f)
            }
            _ => mutated[position] = [0x18, 0x19, 0x1a, 0x1b, 0x5b, 0x7b, 0x9b, 0xbb][rng.below(8)],
        }
    }
    mutated
}

#[test]
fn seeded_mutations_never_panic_and_accepted_input_re_encodes_identically() {
    let mut rng = SplitMix64(0x5eed_0103);
    let small = ExactBinaryLimits {
        max_depth: 16,
        max_integer_bits: 4096,
        max_item_bytes: 1 << 16,
    };
    let mut accepted_values = 0;
    for _ in 0..3000 {
        let value = rng.value(4);
        let bytes = encode_value(&value);
        assert_eq!(decode_value(&bytes, limits()).unwrap(), value);
        let mut suffix = bytes.as_slice();
        skip_value(&mut suffix, small).unwrap();
        assert!(suffix.is_empty());
        let mutated = mutate(&mut rng, &bytes);
        let mut suffix = mutated.as_slice();
        let skipped = skip_value(&mut suffix, small);
        assert_eq!(
            skipped.is_ok() && suffix.is_empty(),
            decode_value(&mutated, small).is_ok()
        );
        if skipped.is_err() {
            assert_eq!(suffix, mutated);
        }
        let _ = projection_parity(&container_with_array_element(&mutated), small);
        if let Ok(decoded) = decode_value(&mutated, small) {
            assert_eq!(encode_value(&decoded), mutated);
            accepted_values += 1;
        }
    }
    let container = sample_container();
    let mut accepted_containers = 0;
    for _ in 0..3000 {
        let mutated = mutate(&mut rng, &container);
        let _ = projection_parity(&mutated, small);
        if mutated == container {
            continue;
        }
        let Ok(mut reader) = ExactBinaryReader::new(mutated.as_slice(), small) else {
            continue;
        };
        let mut records = Vec::new();
        let complete = loop {
            match reader.read_value() {
                Ok(Some(record)) => records.push(record),
                Ok(None) => break true,
                Err(_) => break false,
            }
        };
        if complete {
            // Re-encode header, records and trailer.
            let mut writer = ExactBinaryWriter::new(Vec::new(), reader.header()).unwrap();
            for record in &records {
                writer.write_value(record).unwrap();
            }
            assert_eq!(writer.finish().unwrap().0, mutated);
            accepted_containers += 1;
        }
    }
    // Some value mutations stay valid (for example a flipped integer bit); a
    // container mutation survives only if it keeps the digest, which in
    // practice none does.
    assert!(accepted_values > 100, "{accepted_values}");
    assert!(accepted_containers <= 1, "{accepted_containers}");
}

/// Timing probe: encode and decode one row of large integers
/// (`cargo test --release --lib exact_binary -- --ignored --nocapture`).
#[test]
#[ignore = "timing report, run on demand in release mode"]
fn binary_row_timings() {
    let mut rng = SplitMix64(0x5eed_7136);
    println!("bits\tcount\tcbor_encode_us\tcbor_decode_us\tjson_decimal_us");
    for (bits, count) in [(1_000u64, 1000usize), (10_000, 100), (100_000, 10)] {
        let row: Vec<BigInt> = (0..count).map(|_| rng.integer_with_bits(bits)).collect();
        let start = std::time::Instant::now();
        let bytes = encode_integer_polynomial(&row);
        let encode = start.elapsed().as_secs_f64() * 1e6;
        let start = std::time::Instant::now();
        let decoded = decode_integer_polynomial(&bytes, limits()).unwrap();
        let decode = start.elapsed().as_secs_f64() * 1e6;
        assert_eq!(decoded, row);
        let start = std::time::Instant::now();
        let text: Vec<String> = row.iter().map(ToString::to_string).collect();
        let parsed: Vec<BigInt> = text.iter().map(|text| text.parse().unwrap()).collect();
        let decimal = start.elapsed().as_secs_f64() * 1e6;
        assert_eq!(parsed, row);
        println!("{bits}\t{count}\t{encode:.0}\t{decode:.0}\t{decimal:.0}");
    }
}

#[test]
fn the_documented_hex_dump_is_the_golden_container() {
    let document = include_str!("../../../../doc/binary-format.md");
    let example = document
        .split("## Worked example")
        .nth(1)
        .and_then(|section| section.split("```text\n").nth(1))
        .and_then(|block| block.split("```").next())
        .expect("worked example block");
    let mut dumped = String::new();
    for line in example.lines() {
        let hex_column = line.trim_start().split("  ").next().unwrap_or("");
        dumped.extend(hex_column.split(' '));
    }
    assert_eq!(dumped, GOLDEN_CONTAINER_HEX);
}

#[test]
fn records_container_for_a_lookup_table() {
    // The consumer example of doc/binary-format.md.
    let header = ExactBinaryHeader::new("example.lookup-table.v1", ExactValueKind::Records)
        .with_metadata("shard", 0);
    let mut writer = ExactBinaryWriter::new(Vec::new(), &header).unwrap();
    let key = [BigInt::from(1), BigInt::from(4), BigInt::from(1)];
    writer
        .write_value(&ExactValue::map([
            ("key", ExactValue::from_integer_polynomial(&key)),
            ("family", ExactValue::from("eulerian")),
            ("total_objects", ExactValue::from(3u64)),
        ]))
        .unwrap();
    let (bytes, trailer) = writer.finish().unwrap();
    assert_eq!(trailer.item_count, 1);
    let mut reader = ExactBinaryReader::new(bytes.as_slice(), limits()).unwrap();
    let mut keys = Vec::new();
    while let Some(record) = reader.read_value().unwrap() {
        keys.push(record.get("key").unwrap().to_integer_polynomial().unwrap());
    }
    assert_eq!(keys, [key.to_vec()]);
    assert_eq!(reader.header().metadata["shard"], ExactValue::from(0));
}

#[test]
fn array_projection_uses_preceding_fields_and_verifies_the_trailer() {
    let header = ExactBinaryHeader::new("example", ExactValueKind::Records);
    let mut writer = ExactBinaryWriter::new(Vec::new(), &header).unwrap();
    let mut rng = SplitMix64(0x5eed_cb01);
    let mut expected = Vec::new();
    for key in 0..128 {
        let values = (0..5).map(|_| rng.value(4)).collect();
        let mut map = BTreeMap::from([
            ("key".into(), ExactValue::from(key)),
            ("values".into(), ExactValue::Array(values)),
        ]);
        writer.write_value(&ExactValue::Map(map.clone())).unwrap();
        if key % 2 == 0 {
            map.insert("values".into(), ExactValue::Array(vec![]));
        }
        expected.push(ExactValue::Map(map));
    }
    let (bytes, trailer) = writer.finish().unwrap();
    let mut reader = ExactBinaryReader::new(&bytes[..], limits()).unwrap();
    for (key, record) in expected.iter().enumerate() {
        let actual = reader
            .read_value_with_array_filter(|prefix, field, count| {
                assert_eq!(field, "values");
                assert_eq!(count, 5);
                assert_eq!(prefix["key"], ExactValue::from(key));
                key % 2 == 1
            })
            .unwrap();
        assert_eq!(actual.as_ref(), Some(record));
    }
    assert!(reader
        .read_value_with_array_filter(|_, _, _| false)
        .unwrap()
        .is_none());
    assert_eq!(reader.trailer(), Some(&trailer));
}

/// Sign even malformed records so a digest mismatch cannot hide a missed validation.
fn container_with_array_element(element: &[u8]) -> Vec<u8> {
    let mut bytes = encode_value(&sample_header().to_value());
    bytes.extend_from_slice(&[0xa1, 0x61, b'a', 0x81]); // {"a": [<element>]}
    bytes.extend_from_slice(element);
    let trailer = ExactBinaryTrailer {
        item_count: 1,
        sha256: crate::digest::sha256_hex(&bytes),
    };
    encode_value_into(&trailer.to_value(), &mut bytes);
    bytes
}

/// Compare the first failing step and diagnostic, or the verified trailer.
fn projection_parity(bytes: &[u8], limits: ExactBinaryLimits) -> Result<u64, String> {
    let drain = |skip| {
        let mut reader = ExactBinaryReader::new(bytes, limits).map_err(|e| e.to_string())?;
        loop {
            let item = if skip {
                reader.read_value_with_array_filter(|_, _, _| false)
            } else {
                reader.read_value()
            };
            match item {
                Ok(Some(_)) => {}
                Ok(None) => return Ok(reader.trailer().unwrap().clone()),
                Err(e) => {
                    assert!(matches!(
                        reader.read_value(),
                        Err(ExactBinaryError::ReaderFailed)
                    ));
                    return Err(format!("after {} records: {e:?}", reader.items_read()));
                }
            }
        }
    };
    let full = drain(false);
    assert_eq!(drain(true), full);
    full.map(|trailer| trailer.item_count)
}

#[test]
fn skipped_elements_enforce_limits_utf8_and_integer_carries() {
    let valid = format!("{}💡{}", "x".repeat(8191), "é".repeat(5000));
    let text = encode_value(&ExactValue::from(valid));
    let bytes = container_with_array_element(&text);
    assert_eq!(projection_parity(&bytes, limits()), Ok(1));
    let mut invalid_utf8 = text.clone();
    invalid_utf8[8192 + 3] = 0xff;
    assert!(projection_parity(&container_with_array_element(&invalid_utf8), limits()).is_err());
    let small = ExactBinaryLimits {
        max_item_bytes: 8192,
        ..limits()
    };
    assert!(projection_parity(&bytes, small)
        .unwrap_err()
        .contains("ItemTooLarge"));
    let shallow = ExactBinaryLimits {
        max_depth: 2,
        ..limits()
    };
    assert!(
        projection_parity(&container_with_array_element(&[0x80]), shallow)
            .unwrap_err()
            .contains("DepthLimit")
    );
    for bits in [65u32, 69, 72, 128] {
        let power: BigInt = BigInt::one() << bits;
        for value in [
            -&power - 1u32,
            -&power,
            -&power + 1u32,
            &power - 1u32,
            power.clone(),
            &power + 1u32,
        ] {
            let bytes =
                container_with_array_element(&encode_value(&ExactValue::Integer(value.clone())));
            for bound in [value.bits() - 1, value.bits()] {
                let limits = ExactBinaryLimits {
                    max_integer_bits: bound,
                    ..limits()
                };
                assert_eq!(
                    projection_parity(&bytes, limits).is_ok(),
                    bound >= value.bits()
                );
            }
        }
    }
    let bytes = container_with_array_element(&encode_value(&ExactValue::map([("nested", 1)])));
    for cut in 0..bytes.len() {
        assert!(projection_parity(&bytes[..cut], limits()).is_err());
    }
}

#[test]
fn skipped_array_bytes_are_hashed_and_counted() {
    let bytes = container_with_array_element(&[1]);
    let mut altered = bytes.clone();
    let element = encode_value(&sample_header().to_value()).len() + 4;
    altered[element] = 2;
    assert!(projection_parity(&altered, limits())
        .unwrap_err()
        .contains("DigestMismatch"));
    let mut wrong_count = bytes.clone();
    *wrong_count.last_mut().unwrap() = 0;
    assert!(projection_parity(&wrong_count, limits())
        .unwrap_err()
        .contains("ItemCountMismatch"));
    let mut trailing = bytes;
    trailing.push(0);
    assert!(projection_parity(&trailing, limits())
        .unwrap_err()
        .contains("TrailingData"));
}

#[test]
fn integer_head_must_fit_the_remaining_item_budget() {
    let tiny = ExactBinaryLimits {
        max_item_bytes: 1,
        ..limits()
    };
    let bytes = [0x18, 24];
    let mut suffix = &bytes[..];
    assert!(matches!(
        decode_value(&bytes, tiny),
        Err(ExactBinaryError::ItemTooLarge { .. })
    ));
    assert!(matches!(
        skip_value(&mut suffix, tiny),
        Err(ExactBinaryError::ItemTooLarge { .. })
    ));
    assert_eq!(suffix, bytes);

    // The final integer straddles the boundary inside a filtered map field.
    let element = ExactValue::Array(vec![
        ExactValue::from("x".repeat(247)),
        ExactValue::from(24),
    ]);
    let container = container_with_array_element(&encode_value(&element));
    let limit = |max_item_bytes| ExactBinaryLimits {
        max_item_bytes,
        ..limits()
    };
    assert_eq!(projection_parity(&container, limit(256)), Ok(1));
    assert!(projection_parity(&container, limit(255))
        .unwrap_err()
        .contains("ItemTooLarge"));
}
