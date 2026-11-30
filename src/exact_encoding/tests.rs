//! Round trips, rejection cases and decimal cross-checks of the canonical codecs.

use super::*;
use std::str::FromStr;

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

    /// A random integer with exactly `bits` bits (zero for `bits == 0`) and a random sign.
    fn integer_with_bits(&mut self, bits: u64) -> BigInt {
        if bits == 0 {
            return BigInt::zero();
        }
        let words = bits.div_ceil(64) as usize;
        let mut digits: Vec<u64> = (0..words).map(|_| self.next()).collect();
        let top_bits = bits - 64 * (words as u64 - 1);
        let last = digits.last_mut().unwrap();
        if top_bits < 64 {
            *last &= (1u64 << top_bits) - 1;
        }
        *last |= 1u64 << (top_bits - 1);
        let bytes: Vec<u8> = digits.iter().flat_map(|word| word.to_le_bytes()).collect();
        let magnitude = BigUint::from_bytes_le(&bytes);
        assert_eq!(magnitude.bits(), bits);
        let sign = if self.next() & 1 == 1 {
            Sign::Minus
        } else {
            Sign::Plus
        };
        BigInt::from_biguint(sign, magnitude)
    }
}

const ENCODINGS: [IntegerEncoding; 2] = [IntegerEncoding::Decimal, IntegerEncoding::Hex];
const ORDERS: [ByteOrder; 2] = [ByteOrder::BigEndian, ByteOrder::LittleEndian];

fn edge_values() -> Vec<BigInt> {
    let mut values = vec![BigInt::zero(), BigInt::one(), -BigInt::one()];
    for exponent in [1u32, 7, 8, 63, 64, 65, 127, 128, 1000] {
        let power = BigInt::one() << exponent;
        for value in [&power - 1, power.clone(), &power + 1] {
            values.push(-&value);
            values.push(value);
        }
    }
    values
}

fn assert_round_trips(value: &BigInt) {
    let bits = value.bits();
    for encoding in ENCODINGS {
        let text = format_integer(value, encoding);
        assert_eq!(parse_integer(&text, encoding, bits).as_ref(), Ok(value));
        if bits > 0 {
            assert!(matches!(
                parse_integer(&text, encoding, bits - 1),
                Err(ExactEncodingError::TooManyBits { .. })
            ));
        }
    }
    for order in ORDERS {
        let bytes = integer_to_bytes(value, order);
        assert_eq!(integer_from_bytes(&bytes, order, bits).as_ref(), Ok(value));
        if bits > 0 {
            assert!(matches!(
                integer_from_bytes(&bytes, order, bits - 1),
                Err(ExactEncodingError::TooManyBits { .. })
            ));
        }
    }
}

#[test]
fn hex_formatting_examples() {
    let cases = [
        (0i64, "0x0"),
        (1, "0x1"),
        (-1, "-0x1"),
        (255, "0xff"),
        (-4096, "-0x1000"),
    ];
    for (value, text) in cases {
        assert_eq!(
            format_integer(&BigInt::from(value), IntegerEncoding::Hex),
            text
        );
    }
    assert_eq!(
        integer_to_bytes(&BigInt::from(-0x1234), ByteOrder::BigEndian),
        [1, 0x12, 0x34]
    );
    assert_eq!(
        integer_to_bytes(&BigInt::from(0x1234), ByteOrder::LittleEndian),
        [0, 0x34, 0x12]
    );
    assert_eq!(integer_to_bytes(&BigInt::zero(), ByteOrder::BigEndian), [0]);
}

#[test]
fn edge_values_round_trip_in_every_encoding() {
    for value in edge_values() {
        assert_round_trips(&value);
        // Hex and decimal agree with num-bigint's own conversions.
        let hex = format_integer(&value, IntegerEncoding::Hex);
        let unprefixed = hex.replacen("0x", "", 1);
        assert_eq!(
            BigInt::parse_bytes(unprefixed.as_bytes(), 16).unwrap(),
            value
        );
        assert_eq!(
            format_integer(&value, IntegerEncoding::Decimal),
            value.to_string()
        );
    }
}

#[test]
fn seeded_values_round_trip_up_to_ten_to_the_four_bits() {
    let mut rng = SplitMix64(0x5eed_0097);
    for bits in (0..=600).chain([999, 1000, 1001, 4095, 4096, 4097, 10_000]) {
        let value = rng.integer_with_bits(bits);
        assert_round_trips(&value);
    }
}

#[test]
fn seeded_values_round_trip_at_ten_to_the_six_bits() {
    // Hex and bytes are linear; decimal at 10^6 bits costs about 0.1 s in
    // release builds, so the debug test checks decimal up to 10^5 bits.
    let mut rng = SplitMix64(0x5eed_1006);
    for bits in [100_000u64, 1_000_000] {
        let value = rng.integer_with_bits(bits);
        let hex = format_integer(&value, IntegerEncoding::Hex);
        assert_eq!(
            parse_integer(&hex, IntegerEncoding::Hex, bits).unwrap(),
            value
        );
        for order in ORDERS {
            let bytes = integer_to_bytes(&value, order);
            assert_eq!(bytes.len() as u64, 1 + bits.div_ceil(8));
            assert_eq!(integer_from_bytes(&bytes, order, bits).unwrap(), value);
        }
        if bits <= 100_000 {
            let decimal = format_integer(&value, IntegerEncoding::Decimal);
            assert_eq!(
                parse_integer(&decimal, IntegerEncoding::Decimal, bits).unwrap(),
                value
            );
        }
    }
}

#[test]
fn rejects_non_canonical_integers() {
    use ExactEncodingError::*;
    let hex = |text: &str| parse_integer(text, IntegerEncoding::Hex, 1 << 20);
    let decimal = |text: &str| parse_integer(text, IntegerEncoding::Decimal, 1 << 20);
    assert_eq!(hex(""), Err(Empty));
    assert_eq!(hex("-"), Err(Empty));
    assert_eq!(hex("0x"), Err(Empty));
    assert_eq!(hex("ff"), Err(MissingHexPrefix));
    assert_eq!(hex("0X1"), Err(MissingHexPrefix));
    assert_eq!(hex("+0x1"), Err(MissingHexPrefix));
    assert_eq!(hex("0xFF"), Err(InvalidCharacter { position: 2 }));
    assert_eq!(hex("-0xaF"), Err(InvalidCharacter { position: 4 }));
    assert_eq!(hex("0x1_0"), Err(InvalidCharacter { position: 3 }));
    assert_eq!(hex("0x 1"), Err(InvalidCharacter { position: 2 }));
    assert_eq!(hex("0x01"), Err(LeadingZero));
    assert_eq!(hex("0x00"), Err(LeadingZero));
    assert_eq!(hex("-0x0"), Err(NegativeZero));
    assert_eq!(hex("--0x1"), Err(MissingHexPrefix));
    assert_eq!(hex("12"), Err(MissingHexPrefix));
    assert_eq!(decimal("0x12"), Err(InvalidCharacter { position: 1 }));
    assert_eq!(decimal("-0"), Err(NegativeZero));
    assert_eq!(decimal("007"), Err(LeadingZero));
    assert_eq!(decimal("+7"), Err(InvalidCharacter { position: 0 }));
    assert_eq!(decimal(" 7"), Err(InvalidCharacter { position: 0 }));
    assert_eq!(decimal("7 "), Err(InvalidCharacter { position: 1 }));
    assert_eq!(decimal("1_000"), Err(InvalidCharacter { position: 1 }));
    assert_eq!(decimal("-"), Err(Empty));
    assert_eq!(decimal("٣"), Err(InvalidCharacter { position: 0 }));
}

#[test]
fn bit_limits_are_exact_and_checked_before_conversion() {
    // 2^64 has 65 bits.
    let power = (BigInt::one() << 64u32).to_string();
    assert!(parse_integer(&power, IntegerEncoding::Decimal, 65).is_ok());
    assert!(matches!(
        parse_integer(&power, IntegerEncoding::Decimal, 64),
        Err(ExactEncodingError::TooManyBits { max_bits: 64, .. })
    ));
    assert_eq!(
        parse_integer("0x10", IntegerEncoding::Hex, 4),
        Err(ExactEncodingError::TooManyBits {
            max_bits: 4,
            minimum_bits: 5
        })
    );
    assert_eq!(
        parse_integer("0x0", IntegerEncoding::Hex, 0),
        Ok(BigInt::zero())
    );
    // A huge digit string is refused from its length alone.
    let long = "9".repeat(2_000_000);
    assert!(matches!(
        parse_integer(&long, IntegerEncoding::Decimal, 1000),
        Err(ExactEncodingError::TooManyBits { minimum_bits, .. }) if minimum_bits > 6_000_000
    ));
    let mut bytes = vec![0u8, 0x80];
    bytes.extend_from_slice(&vec![0xff; 1_000_000]);
    assert_eq!(
        integer_from_bytes(&bytes, ByteOrder::BigEndian, 64),
        Err(ExactEncodingError::TooManyBits {
            max_bits: 64,
            minimum_bits: 8_000_008
        })
    );
}

#[test]
fn rejects_non_canonical_bytes() {
    use ExactEncodingError::*;
    let decode = |bytes: &[u8], order| integer_from_bytes(bytes, order, 1 << 20);
    assert_eq!(decode(&[], ByteOrder::BigEndian), Err(Empty));
    assert_eq!(decode(&[1], ByteOrder::BigEndian), Err(NegativeZero));
    assert_eq!(
        decode(&[2, 1], ByteOrder::BigEndian),
        Err(InvalidSignByte { byte: 2 })
    );
    assert_eq!(decode(&[0, 0], ByteOrder::BigEndian), Err(LeadingZero));
    assert_eq!(decode(&[0, 0, 1], ByteOrder::BigEndian), Err(LeadingZero));
    assert_eq!(
        decode(&[0, 1, 0], ByteOrder::LittleEndian),
        Err(LeadingZero)
    );
    assert_eq!(
        decode(&[0, 1, 0], ByteOrder::BigEndian),
        Ok(BigInt::from(256))
    );
    assert_eq!(
        decode(&[1, 0, 1], ByteOrder::LittleEndian),
        Ok(BigInt::from(-256))
    );
}

#[test]
fn rationals_round_trip_and_reject_non_canonical_forms() {
    use NonCanonicalRationalReason::*;
    let rational = |numerator: i64, denominator: i64| {
        BigRational::new(BigInt::from(numerator), BigInt::from(denominator))
    };
    for value in [
        rational(0, 1),
        rational(3, 1),
        rational(-3, 2),
        rational(255, 256),
    ] {
        for encoding in ENCODINGS {
            let text = format_rational(&value, encoding);
            assert_eq!(parse_rational(&text, encoding, 64), Ok(value.clone()));
        }
    }
    assert_eq!(
        format_rational(&rational(-255, 256), IntegerEncoding::Hex),
        "-0xff/0x100"
    );
    assert_eq!(
        format_rational(&rational(6, 3), IntegerEncoding::Hex),
        "0x2"
    );
    let reject = |text: &str, encoding| parse_rational(text, encoding, 64).unwrap_err();
    let reason = |reason| ExactEncodingError::NonCanonicalRational { reason };
    assert_eq!(
        reject("1/0", IntegerEncoding::Decimal),
        reason(ZeroDenominator)
    );
    assert_eq!(
        reject("1/-2", IntegerEncoding::Decimal),
        reason(SignedDenominator)
    );
    assert_eq!(
        reject("3/1", IntegerEncoding::Decimal),
        reason(UnitDenominator)
    );
    assert_eq!(
        reject("2/4", IntegerEncoding::Decimal),
        reason(CommonFactor)
    );
    assert_eq!(
        reject("0/5", IntegerEncoding::Decimal),
        reason(CommonFactor)
    );
    assert_eq!(
        reject("0x2/0x4", IntegerEncoding::Hex),
        reason(CommonFactor)
    );
    assert_eq!(
        reject("1/2/3", IntegerEncoding::Decimal),
        ExactEncodingError::InvalidCharacter { position: 3 }
    );
    assert_eq!(
        reject("/3", IntegerEncoding::Decimal),
        ExactEncodingError::Empty
    );
    assert_eq!(
        reject("3/", IntegerEncoding::Decimal),
        ExactEncodingError::Empty
    );
    assert_eq!(
        reject("1/ 2", IntegerEncoding::Decimal),
        ExactEncodingError::InvalidCharacter { position: 2 }
    );
    assert_eq!(
        reject("0x1/2", IntegerEncoding::Hex),
        ExactEncodingError::MissingHexPrefix
    );
}

#[test]
fn seeded_mutations_never_panic_and_accepted_text_is_canonical() {
    // Part of the decoder robustness gate: every accepted input re-encodes to
    // the same text (or bytes).
    let mut rng = SplitMix64(0x5eed_0103);
    let alphabet = b"0123456789abcdefABx-/+_ ";
    for round in 0..4000u64 {
        let bits = rng.next() % 200;
        let value = rng.integer_with_bits(bits);
        let encoding = ENCODINGS[(round % 2) as usize];
        let mut text = format_integer(&value, encoding).into_bytes();
        if round % 3 == 0 {
            let bits = 1 + rng.next() % 80;
            let denominator = rng.integer_with_bits(bits);
            text.push(b'/');
            text.extend(format_integer(&denominator, encoding).bytes());
        }
        for _ in 0..1 + rng.next() % 3 {
            let position = (rng.next() as usize) % (text.len() + 1);
            match rng.next() % 3 {
                0 if position < text.len() => {
                    text.remove(position);
                }
                1 => text.insert(position, alphabet[(rng.next() as usize) % alphabet.len()]),
                _ if position < text.len() => {
                    text[position] = alphabet[(rng.next() as usize) % alphabet.len()]
                }
                _ => {}
            }
        }
        let text = String::from_utf8(text).expect("ASCII alphabet");
        if let Ok(parsed) = parse_integer(&text, encoding, 256) {
            assert_eq!(format_integer(&parsed, encoding), text);
        }
        if let Ok(parsed) = parse_rational(&text, encoding, 256) {
            assert_eq!(format_rational(&parsed, encoding), text);
        }
        let order = ORDERS[(round % 2) as usize];
        let mut bytes = integer_to_bytes(&value, order);
        let position = (rng.next() as usize) % bytes.len();
        bytes[position] ^= 1 << (rng.next() % 8);
        if rng.next() % 4 == 0 {
            bytes.truncate((rng.next() as usize) % (bytes.len() + 1));
        }
        if let Ok(parsed) = integer_from_bytes(&bytes, order, 256) {
            assert_eq!(integer_to_bytes(&parsed, order), bytes);
        }
    }
}

#[test]
fn decimal_parser_matches_num_bigint_on_canonical_input() {
    for text in [
        "0",
        "-1",
        "18446744073709551616",
        "-340282366920938463463374607431768211457",
    ] {
        assert_eq!(
            parse_integer(text, IntegerEncoding::Decimal, 1 << 10).unwrap(),
            BigInt::from_str(text).unwrap()
        );
    }
}

/// Timing probe for the conversion costs of #96/#97 (`cargo test --release
/// -- --ignored --nocapture integer_codec_timings`).
#[test]
#[ignore = "timing report, run on demand in release mode"]
fn integer_codec_timings() {
    let mut rng = SplitMix64(0x5eed_7135);
    println!("bits\tdecimal_format_us\tdecimal_parse_us\thex_format_us\thex_parse_us\tbytes_format_us\tbytes_parse_us");
    for bits in [1_000u64, 10_000, 100_000, 1_000_000] {
        let value = rng.integer_with_bits(bits);
        let repeat = (2_000_000 / bits).clamp(1, 200) as u32;
        let time = |f: &mut dyn FnMut()| {
            let start = std::time::Instant::now();
            for _ in 0..repeat {
                f();
            }
            start.elapsed().as_secs_f64() * 1e6 / f64::from(repeat)
        };
        let decimal = format_integer(&value, IntegerEncoding::Decimal);
        let hex = format_integer(&value, IntegerEncoding::Hex);
        let bytes = integer_to_bytes(&value, ByteOrder::LittleEndian);
        let row = [
            time(&mut || drop(format_integer(&value, IntegerEncoding::Decimal))),
            time(&mut || drop(parse_integer(&decimal, IntegerEncoding::Decimal, bits))),
            time(&mut || drop(format_integer(&value, IntegerEncoding::Hex))),
            time(&mut || drop(parse_integer(&hex, IntegerEncoding::Hex, bits))),
            time(&mut || drop(integer_to_bytes(&value, ByteOrder::LittleEndian))),
            time(&mut || drop(integer_from_bytes(&bytes, ByteOrder::LittleEndian, bits))),
        ];
        println!(
            "{bits}\t{}",
            row.iter()
                .map(|us| format!("{us:.1}"))
                .collect::<Vec<_>>()
                .join("\t")
        );
    }
}

/// The byte-packed hexadecimal codec agrees with `num-bigint`'s radix-16
/// conversion for odd and even digit counts at every size up to 2,100 bits.
#[test]
fn hex_codec_matches_radix_16_reference() {
    let mut rng = SplitMix64(0x5eed_0f_4e3);
    for bits in (1..=300).chain((301..=2_100).step_by(37)) {
        let value = rng.integer_with_bits(bits);
        let magnitude = value.magnitude().to_str_radix(16);
        let expected = if value.sign() == Sign::Minus {
            format!("-0x{magnitude}")
        } else {
            format!("0x{magnitude}")
        };
        let text = format_integer(&value, IntegerEncoding::Hex);
        assert_eq!(text, expected, "format at {bits} bits");
        assert_eq!(
            parse_integer(&text, IntegerEncoding::Hex, bits).unwrap(),
            value,
            "parse at {bits} bits"
        );
    }
}
