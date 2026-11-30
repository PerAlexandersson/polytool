//! `polytool bench kernels`: a deterministic micro-benchmark suite of the exact
//! arithmetic kernels (polynomial multiplication, division and gcd over Q,
//! resultants, discriminants, exact real-root counting, integer determinants,
//! leading principal minors over Z[t] and rational kernels) and of the exact
//! integer codecs of `polytool::exact_encoding` (decimal and hexadecimal text,
//! little- and big-endian bytes).
//!
//! Workloads come from a fixed splitmix64 generator seeded per case from the
//! case identifier, so every case is reproducible and independent of which
//! other cases are selected.  Every case records an FNV-1a digest of its exact
//! result.  `--emit-cases` writes the exact inputs (and polytool's results) as
//! neutral JSON for external tools; `--check-results` compares results read
//! from such a directory with the ones computed here.  The file formats are
//! specified in `doc/cli.md`.
//!
//! `--jobs N` computes independent cases concurrently through
//! `polytool::parallel::ordered_map`; output order, results and digests do not
//! depend on it. Concurrent cases distort each other's timings, so a timing run
//! with more than one job needs `--concurrent-timing`.

use crate::bench::BenchOutputFormat;
use crate::bench_jobs::{configure_jobs, parse_jobs, validate_jobs};
use exact_algebra::{rational_kernel_with_certificate, RationalKernelLimits};
use num_bigint::{BigInt, BigUint, Sign};
use num_traits::{One, Zero};
use polytool::exact_encoding::{
    format_integer, integer_from_bytes, integer_to_bytes, parse_integer, ByteOrder, IntegerEncoding,
};
use polytool::linalg::bareiss_determinant_bigint;
use polytool::parallel::{ordered_map, WorkEstimate};
use polytool::real_rootedness::{discriminant_bigint_coeffs, resultant_bigint_coeffs};
use polytool::vec_poly::mul;
use polytool::{
    bareiss_leading_principal_minors_polynomial_bigint, count_real_roots_prs_bigint_coeffs,
    determinant, BigRational, Polynomial,
};
use serde_json::{json, Map, Value};
use std::fs;
use std::hint::black_box;
use std::path::{Path, PathBuf};
use std::time::Instant;

/// Schema tag of the JSON benchmark output.
const SCHEMA: &str = "polytool.bench.kernels.v1";
/// Schema tag of the input case files.
const CASE_SCHEMA: &str = "polytool.bench.kernels.case.v1";
/// Schema tag of the result files.
const RESULT_SCHEMA: &str = "polytool.bench.kernels.result.v1";
/// Schema tag of the manifest.
const MANIFEST_SCHEMA: &str = "polytool.bench.kernels.manifest.v1";
/// Base seed mixed with the case identifier.
const BASE_SEED: u64 = 0x9e37_79b9_7f4a_7c15;

/// All kernel names, in the order cases are listed.
const KERNELS: &[&str] = &[
    "poly_mul",
    "poly_square",
    "poly_divrem_q",
    "poly_gcd_q",
    "resultant",
    "discriminant",
    "real_root_count",
    "determinant",
    "bareiss_determinant",
    "leading_minors_poly",
    "rational_kernel",
    "integer_format",
    "integer_parse",
];

/// Deterministic splitmix64 generator.
struct SplitMix64(u64);

impl SplitMix64 {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// Uniform signed integer with magnitude below `2^bits`.
    fn int(&mut self, bits: u32) -> BigInt {
        let words = bits.div_ceil(32) as usize;
        let mut digits: Vec<u32> = (0..words).map(|_| (self.next_u64() >> 32) as u32).collect();
        let extra = words as u32 * 32 - bits;
        if let Some(top) = digits.last_mut() {
            *top &= u32::MAX >> extra;
        }
        let sign = if self.next_u64() & 1 == 0 {
            Sign::Plus
        } else {
            Sign::Minus
        };
        BigInt::from_biguint(sign, BigUint::from_slice(&digits))
    }

    fn nonzero_int(&mut self, bits: u32) -> BigInt {
        loop {
            let value = self.int(bits);
            if !value.is_zero() {
                return value;
            }
        }
    }

    /// Integer polynomial of the given degree with nonzero leading coefficient.
    fn poly(&mut self, degree: usize, bits: u32) -> Vec<BigInt> {
        let mut coeffs: Vec<BigInt> = (0..degree).map(|_| self.int(bits)).collect();
        coeffs.push(self.nonzero_int(bits));
        coeffs
    }

    fn matrix(&mut self, rows: usize, cols: usize, bits: u32) -> Vec<Vec<BigInt>> {
        (0..rows)
            .map(|_| (0..cols).map(|_| self.int(bits)).collect())
            .collect()
    }
}

/// FNV-1a 64-bit hash.
fn fnv1a(bytes: &[u8]) -> u64 {
    let mut hash: u64 = 0xcbf2_9ce4_8422_2325;
    for &byte in bytes {
        hash ^= u64::from(byte);
        hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
    }
    hash
}

/// Digest of a result: FNV-1a over its compact JSON text, as 16 hex digits.
fn digest(result: &Value) -> String {
    format!("{:016x}", fnv1a(result.to_string().as_bytes()))
}

// --- JSON encodings -------------------------------------------------------

fn int_json(value: &BigInt) -> Value {
    Value::String(value.to_string())
}

fn poly_json(coeffs: &[BigInt]) -> Value {
    Value::Array(coeffs.iter().map(int_json).collect())
}

fn matrix_json(rows: &[Vec<BigInt>]) -> Value {
    Value::Array(rows.iter().map(|row| poly_json(row)).collect())
}

fn rational_json(value: &BigRational) -> Value {
    Value::String(value.to_string())
}

fn rational_poly_json(poly: &Polynomial<BigRational>) -> Value {
    Value::Array(poly.coeffs().iter().map(rational_json).collect())
}

fn to_rational_poly(coeffs: &[BigInt]) -> Polynomial<BigRational> {
    Polynomial::new(
        coeffs
            .iter()
            .map(|c| BigRational::from_integer(c.clone()))
            .collect(),
    )
}

/// Parse `p` or `p/q` as a rational.
fn parse_rational(text: &str) -> Option<BigRational> {
    let (numer, denom) = match text.split_once('/') {
        Some((n, d)) => (n, d),
        None => (text, "1"),
    };
    let numer: BigInt = numer.parse().ok()?;
    let denom: BigInt = denom.parse().ok()?;
    if denom.is_zero() {
        return None;
    }
    Some(BigRational::new(numer, denom))
}

/// Canonicalize every string that parses as a rational, so that `4/2` and `2`
/// compare equal.
fn normalize(value: &Value) -> Value {
    match value {
        Value::String(text) => match parse_rational(text) {
            Some(r) => Value::String(r.to_string()),
            None => value.clone(),
        },
        Value::Array(items) => Value::Array(items.iter().map(normalize).collect()),
        Value::Object(map) => {
            Value::Object(map.iter().map(|(k, v)| (k.clone(), normalize(v))).collect())
        }
        _ => value.clone(),
    }
}

// --- Cases ----------------------------------------------------------------

/// One benchmark case: exact inputs and the computation on them.
struct Case {
    id: String,
    kernel: &'static str,
    parameters: Value,
    inputs: Value,
    /// The computation and its result.
    run: Box<dyn Fn() -> Value + Send + Sync>,
    /// For kernels whose result is a large text or byte buffer: the timed
    /// core alone (returning the output length), so that turning the output
    /// into JSON is not timed.  `run` gives the result for digests.
    timed: Option<Box<dyn Fn() -> usize + Send + Sync>>,
}

fn rng_for(id: &str) -> SplitMix64 {
    SplitMix64(BASE_SEED ^ fnv1a(id.as_bytes()))
}

fn params(pairs: &[(&str, Value)]) -> Value {
    let mut map = Map::new();
    for (key, value) in pairs {
        map.insert((*key).to_string(), value.clone());
    }
    Value::Object(map)
}

/// Degree and coefficient-bit grid of a kernel.
fn degree_bits_grid(kernel: &str, quick: bool) -> Vec<(usize, u32)> {
    let full: &[(usize, u32)] = match kernel {
        "poly_mul" | "poly_square" => {
            &[(5, 8), (20, 64), (50, 64), (100, 8), (100, 64), (100, 256)]
        }
        "poly_divrem_q" => &[(5, 8), (20, 64), (50, 64), (100, 64), (100, 256)],
        "poly_gcd_q" => &[(5, 8), (20, 8), (20, 64), (30, 64), (50, 8)],
        "resultant" => &[
            (5, 8),
            (5, 64),
            (20, 8),
            (20, 64),
            (20, 256),
            (50, 8),
            (50, 64),
        ],
        "discriminant" => &[
            (5, 8),
            (5, 64),
            (20, 8),
            (20, 64),
            (20, 256),
            (50, 8),
            (50, 64),
        ],
        "real_root_count" => &[
            (5, 8),
            (20, 8),
            (20, 64),
            (50, 8),
            (50, 64),
            (100, 8),
            (100, 64),
        ],
        _ => &[],
    };
    let quick_grid: &[(usize, u32)] = match kernel {
        "poly_mul" | "poly_square" => &[(5, 8), (20, 64), (50, 64)],
        "poly_divrem_q" => &[(5, 8), (20, 64)],
        "poly_gcd_q" => &[(5, 8), (20, 8)],
        "resultant" | "discriminant" => &[(5, 8), (10, 64)],
        "real_root_count" => &[(5, 8), (20, 8), (20, 64)],
        _ => &[],
    };
    if quick { quick_grid } else { full }.to_vec()
}

/// Matrix size and entry-bit grid (determinants and rational kernels).
fn size_bits_grid(kernel: &str, quick: bool) -> Vec<(usize, u32)> {
    let full: &[(usize, u32)] = match kernel {
        "determinant" | "bareiss_determinant" => &[
            (10, 8),
            (10, 64),
            (20, 8),
            (20, 64),
            (40, 8),
            (40, 64),
            (80, 8),
            (80, 64),
        ],
        "rational_kernel" => &[(10, 8), (10, 64), (20, 8), (20, 64), (40, 8)],
        _ => &[],
    };
    let quick_grid: &[(usize, u32)] = match kernel {
        "determinant" | "bareiss_determinant" => &[(10, 8), (20, 64)],
        "rational_kernel" => &[(8, 8), (12, 64)],
        _ => &[],
    };
    if quick { quick_grid } else { full }.to_vec()
}

/// Size, polynomial degree and coefficient-bit grid of the minors kernel.
fn minors_grid(quick: bool) -> Vec<(usize, usize, u32)> {
    if quick {
        vec![(4, 2, 8), (6, 2, 64)]
    } else {
        vec![(4, 2, 8), (8, 2, 8), (8, 4, 64), (12, 2, 64), (16, 2, 8)]
    }
}

fn build_cases(selected: &[&str], quick: bool) -> Vec<Case> {
    let mut cases = Vec::new();
    for &kernel in KERNELS {
        if !selected.contains(&kernel) {
            continue;
        }
        match kernel {
            "poly_mul" | "poly_square" | "poly_divrem_q" | "resultant" | "discriminant"
            | "real_root_count" => {
                for (degree, bits) in degree_bits_grid(kernel, quick) {
                    cases.push(degree_case(kernel, degree, bits));
                }
            }
            "poly_gcd_q" => {
                for (degree, bits) in degree_bits_grid(kernel, quick) {
                    cases.push(gcd_case(degree, bits, false));
                    cases.push(gcd_case(degree, bits, true));
                }
            }
            "determinant" | "bareiss_determinant" => {
                for (size, bits) in size_bits_grid(kernel, quick) {
                    cases.push(determinant_case(kernel, size, bits));
                }
            }
            "leading_minors_poly" => {
                for (size, degree, bits) in minors_grid(quick) {
                    cases.push(minors_case(size, degree, bits));
                }
            }
            "rational_kernel" => {
                for (size, bits) in size_bits_grid(kernel, quick) {
                    cases.push(kernel_case(size, bits));
                }
            }
            "integer_format" | "integer_parse" => {
                for bits in codec_bits_grid(quick) {
                    for codec in INTEGER_CODECS {
                        cases.push(codec_case(kernel, bits, codec));
                    }
                }
            }
            _ => unreachable!("kernel list and builders agree"),
        }
    }
    cases
}

fn degree_case(kernel: &'static str, degree: usize, bits: u32) -> Case {
    let id = format!("{kernel}-d{degree}-b{bits}");
    let mut rng = rng_for(&id);
    let mut parameters = vec![("degree", json!(degree)), ("coeff_bits", json!(bits))];
    match kernel {
        "poly_mul" | "poly_divrem_q" | "resultant" => {
            let a = rng.poly(degree, bits);
            // The second operand has degree about 2/3 of the first.
            let second_degree = (degree * 2 / 3).max(1);
            let b = rng.poly(second_degree, bits);
            parameters.push(("second_degree", json!(second_degree)));
            let inputs = json!({"a": poly_json(&a), "b": poly_json(&b)});
            let run: Box<dyn Fn() -> Value + Send + Sync> = match kernel {
                "poly_mul" => Box::new(move || poly_json(&black_box(mul(&a, &b)))),
                "resultant" => {
                    Box::new(move || int_json(&black_box(resultant_bigint_coeffs(&a, &b))))
                }
                _ => {
                    let (pa, pb) = (to_rational_poly(&a), to_rational_poly(&b));
                    Box::new(move || {
                        let (q, r) = black_box(pa.div_rem(&pb));
                        json!({
                            "quotient": rational_poly_json(&q),
                            "remainder": rational_poly_json(&r),
                        })
                    })
                }
            };
            Case {
                id,
                kernel,
                parameters: params(&parameters),
                inputs,
                timed: None,
                run,
            }
        }
        "poly_square" => {
            let a = rng.poly(degree, bits);
            let inputs = json!({"a": poly_json(&a)});
            Case {
                id,
                kernel,
                parameters: params(&parameters),
                inputs,
                timed: None,
                run: Box::new(move || poly_json(&black_box(mul(&a, &a)))),
            }
        }
        "discriminant" => {
            let f = rng.poly(degree, bits);
            let inputs = json!({"f": poly_json(&f)});
            Case {
                id,
                kernel,
                parameters: params(&parameters),
                inputs,
                timed: None,
                run: Box::new(move || int_json(&black_box(discriminant_bigint_coeffs(&f)))),
            }
        }
        "real_root_count" => {
            // Product of `degree` linear factors (t - r) with small random
            // integer roots r, so that many real roots (some repeated) occur;
            // `coeff_bits` bounds the roots by 2^(bits/8).
            let root_bits = (bits / 8).max(2);
            let mut f = vec![BigInt::one()];
            for _ in 0..degree {
                let root = rng.int(root_bits);
                f = mul(&f, &[-root, BigInt::one()]);
            }
            parameters = vec![
                ("degree", json!(degree)),
                ("coeff_bits", json!(bits)),
                ("shape", json!("linear_factors")),
                ("root_bits", json!(root_bits)),
            ];
            let inputs = json!({"f": poly_json(&f)});
            Case {
                id,
                kernel,
                parameters: params(&parameters),
                inputs,
                timed: None,
                run: Box::new(move || json!(black_box(count_real_roots_prs_bigint_coeffs(&f)))),
            }
        }
        _ => unreachable!("not a degree-grid kernel"),
    }
}

/// gcd over Q.  With `common`, both operands share a random factor of degree
/// `degree` and have random cofactors of degree about `degree / 4`.
fn gcd_case(degree: usize, bits: u32, common: bool) -> Case {
    let shape = if common { "common" } else { "coprime" };
    let id = format!("poly_gcd_q-d{degree}-b{bits}-{shape}");
    let mut rng = rng_for(&id);
    let (a, b, cofactor_degree, common_degree) = if common {
        let c = rng.poly(degree, bits);
        let cofactor = (degree / 4).max(1);
        let (u, v) = (rng.poly(cofactor, bits), rng.poly(cofactor + 1, bits));
        (mul(&c, &u), mul(&c, &v), cofactor, degree)
    } else {
        (
            rng.poly(degree, bits),
            rng.poly((degree * 2 / 3).max(1), bits),
            0,
            0,
        )
    };
    let parameters = params(&[
        ("degree", json!(degree)),
        ("coeff_bits", json!(bits)),
        ("shape", json!(shape)),
        ("common_factor_degree", json!(common_degree)),
        ("cofactor_degree", json!(cofactor_degree)),
    ]);
    let inputs = json!({"a": poly_json(&a), "b": poly_json(&b)});
    let (pa, pb) = (to_rational_poly(&a), to_rational_poly(&b));
    Case {
        id,
        kernel: "poly_gcd_q",
        parameters,
        inputs,
        timed: None,
        run: Box::new(move || rational_poly_json(&black_box(pa.gcd(&pb)))),
    }
}

fn determinant_case(kernel: &'static str, size: usize, bits: u32) -> Case {
    let id = format!("{kernel}-n{size}-b{bits}");
    let mut rng = rng_for(&id);
    let mut matrix = rng.matrix(size, size, bits);
    // Strict diagonal dominance: every leading principal minor is nonzero, so
    // the fraction-free elimination never meets a zero pivot.
    let boost = BigInt::from(size) << bits;
    for (i, row) in matrix.iter_mut().enumerate() {
        row[i] += &boost;
    }
    let parameters = params(&[("size", json!(size)), ("entry_bits", json!(bits))]);
    let inputs = json!({"matrix": matrix_json(&matrix)});
    let run: Box<dyn Fn() -> Value + Send + Sync> = if kernel == "determinant" {
        Box::new(move || int_json(&black_box(determinant(&matrix))))
    } else {
        Box::new(
            move || match black_box(bareiss_determinant_bigint(&matrix)) {
                Some(value) => int_json(&value),
                None => Value::Null,
            },
        )
    };
    Case {
        id,
        kernel,
        parameters,
        inputs,
        timed: None,
        run,
    }
}

fn minors_case(size: usize, degree: usize, bits: u32) -> Case {
    let id = format!("leading_minors_poly-n{size}-d{degree}-b{bits}");
    let mut rng = rng_for(&id);
    let matrix: Vec<Vec<Polynomial<BigInt>>> = (0..size)
        .map(|_| {
            (0..size)
                .map(|_| Polynomial::new(rng.matrix(1, degree + 1, bits).remove(0)))
                .collect()
        })
        .collect();
    let parameters = params(&[
        ("size", json!(size)),
        ("entry_degree", json!(degree)),
        ("coeff_bits", json!(bits)),
    ]);
    let inputs = json!({
        "matrix": Value::Array(matrix.iter().map(|row| {
            Value::Array(row.iter().map(|p| poly_json(p.coeffs())).collect())
        }).collect()),
    });
    Case {
        id,
        kernel: "leading_minors_poly",
        parameters,
        inputs,
        timed: None,
        run: Box::new(move || {
            match black_box(bareiss_leading_principal_minors_polynomial_bigint(&matrix)) {
                Some(minors) => {
                    Value::Array(minors.iter().map(|p| poly_json(p.coeffs())).collect())
                }
                None => Value::Null,
            }
        }),
    }
}

/// Rational kernel of a rank-deficient `size x size` matrix of rank
/// `size - size / 4`, with row `i` scaled by `1 / (i + 2)`.
fn kernel_case(size: usize, bits: u32) -> Case {
    let id = format!("rational_kernel-n{size}-b{bits}");
    let mut rng = rng_for(&id);
    let rank = size - (size / 4).max(1);
    let left = rng.matrix(size, rank, bits);
    let right = rng.matrix(rank, size, bits);
    let rows: Vec<Vec<BigRational>> = (0..size)
        .map(|i| {
            (0..size)
                .map(|j| {
                    let entry: BigInt = (0..rank).map(|k| &left[i][k] * &right[k][j]).sum();
                    BigRational::new(entry, BigInt::from(i + 2))
                })
                .collect()
        })
        .collect();
    let parameters = params(&[
        ("size", json!(size)),
        ("entry_bits", json!(bits)),
        ("rank", json!(rank)),
    ]);
    let inputs = json!({
        "columns": size,
        "matrix": Value::Array(rows.iter().map(|row| {
            Value::Array(row.iter().map(rational_json).collect())
        }).collect()),
    });
    Case {
        id,
        kernel: "rational_kernel",
        parameters,
        inputs,
        timed: None,
        run: Box::new(move || {
            let limits = RationalKernelLimits {
                max_entries: 1 << 24,
                max_operations: 1 << 40,
                max_coefficient_bits: 1 << 22,
            };
            match rational_kernel_with_certificate(black_box(&rows), size, limits) {
                Ok(kernel) => json!({
                    "rank": kernel.pivot_columns.len(),
                    "free_columns": kernel.free_columns,
                    "basis": Value::Array(kernel.basis.iter().map(|v| {
                        Value::Array(v.iter().map(rational_json).collect())
                    }).collect()),
                }),
                Err(error) => json!({"error": format!("{error:?}")}),
            }
        }),
    }
}

/// Integer codecs of the `integer_format` and `integer_parse` kernels.
const INTEGER_CODECS: [&str; 4] = ["decimal", "hex", "bytes_le", "bytes_be"];

/// Bit sizes of the codec kernels.
fn codec_bits_grid(quick: bool) -> Vec<u32> {
    if quick {
        vec![1_000, 10_000]
    } else {
        vec![1_000, 10_000, 100_000, 1_000_000]
    }
}

/// Lowercase hexadecimal of a byte string, two digits per byte.
fn bytes_hex(bytes: &[u8]) -> String {
    bytes.iter().map(|byte| format!("{byte:02x}")).collect()
}

/// The codec's encoding of `value`: canonical text, or the bytes of
/// `integer_to_bytes` as lowercase hexadecimal.
fn encode_with(value: &BigInt, codec: &str) -> String {
    match codec {
        "decimal" => format_integer(value, IntegerEncoding::Decimal),
        "hex" => format_integer(value, IntegerEncoding::Hex),
        "bytes_le" => bytes_hex(&integer_to_bytes(value, ByteOrder::LittleEndian)),
        "bytes_be" => bytes_hex(&integer_to_bytes(value, ByteOrder::BigEndian)),
        _ => unreachable!("codec list and encoders agree"),
    }
}

/// Encoding (`integer_format`) or decoding (`integer_parse`) of one random
/// integer of `bits` bits with one codec.  Only the codec call is timed: the
/// format result is the encoding itself (bytes as lowercase hexadecimal), the
/// parse result the decoded integer in decimal, so all codecs of one size give
/// the same parse result.
fn codec_case(kernel: &'static str, bits: u32, codec: &'static str) -> Case {
    let id = format!("{kernel}-b{bits}-{codec}");
    // The integer depends on the size only, not on the kernel or codec.
    let value = rng_for(&format!("integer-b{bits}")).nonzero_int(bits);
    let parameters = params(&[("coeff_bits", json!(bits)), ("codec", json!(codec))]);
    let order = match codec {
        "bytes_be" => ByteOrder::BigEndian,
        _ => ByteOrder::LittleEndian,
    };
    let encoding = match codec {
        "hex" => IntegerEncoding::Hex,
        _ => IntegerEncoding::Decimal,
    };
    let is_bytes = codec.starts_with("bytes");
    if kernel == "integer_format" {
        let inputs = json!({"x": int_json(&value)});
        let shared = std::sync::Arc::new(value);
        let for_timed = std::sync::Arc::clone(&shared);
        let timed: Box<dyn Fn() -> usize + Send + Sync> = if is_bytes {
            Box::new(move || black_box(integer_to_bytes(&for_timed, order)).len())
        } else {
            Box::new(move || black_box(format_integer(&for_timed, encoding)).len())
        };
        Case {
            id,
            kernel,
            parameters,
            inputs,
            timed: Some(timed),
            run: Box::new(move || Value::String(encode_with(&shared, codec))),
        }
    } else {
        let encoded = encode_with(&value, codec);
        let inputs = json!({"encoded": encoded});
        let max_bits = u64::from(bits);
        let decode: std::sync::Arc<dyn Fn() -> BigInt + Send + Sync> = if is_bytes {
            let bytes = integer_to_bytes(&value, order);
            std::sync::Arc::new(move || {
                integer_from_bytes(black_box(&bytes), order, max_bits).expect("canonical bytes")
            })
        } else {
            std::sync::Arc::new(move || {
                parse_integer(black_box(&encoded), encoding, max_bits).expect("canonical text")
            })
        };
        let for_timed = std::sync::Arc::clone(&decode);
        Case {
            id,
            kernel,
            parameters,
            inputs,
            timed: Some(Box::new(move || black_box(for_timed()).bits() as usize)),
            run: Box::new(move || int_json(&decode())),
        }
    }
}

// --- Options and driver ---------------------------------------------------

#[derive(Debug)]
struct Options {
    quick: bool,
    repeat: usize,
    only: Option<Vec<String>>,
    format: BenchOutputFormat,
    emit_cases: Option<PathBuf>,
    check_results: Option<PathBuf>,
    /// Cases computed concurrently (`--jobs`); one runs them in a plain loop.
    jobs: usize,
    /// Accept `--jobs` above one in a timing run.
    concurrent_timing: bool,
}

fn parse_options(args: &[String]) -> Result<Options, String> {
    let mut options = Options {
        quick: false,
        repeat: 1,
        only: None,
        format: BenchOutputFormat::Tsv,
        emit_cases: None,
        check_results: None,
        jobs: 1,
        concurrent_timing: false,
    };
    let mut i = 0;
    while i < args.len() {
        let flag = args[i].as_str();
        let mut value = |name: &str| -> Result<&String, String> {
            i += 1;
            args.get(i).ok_or_else(|| format!("{name} expects a value"))
        };
        match flag {
            "--quick" => options.quick = true,
            "--repeat" => {
                let text = value("--repeat")?;
                options.repeat = text
                    .parse::<usize>()
                    .map_err(|_| format!("--repeat expects a positive integer, got '{text}'"))?
                    .max(1);
            }
            "--only" => {
                let text = value("--only")?;
                let names: Vec<String> = text.split(',').map(|s| s.trim().to_string()).collect();
                for name in &names {
                    if !KERNELS.contains(&name.as_str()) {
                        return Err(format!(
                            "unknown kernel '{name}' (kernels: {})",
                            KERNELS.join(", ")
                        ));
                    }
                }
                options.only = Some(names);
            }
            "--format" => options.format = BenchOutputFormat::parse(value("--format")?)?,
            "--json" => options.format = BenchOutputFormat::Json,
            "--emit-cases" => options.emit_cases = Some(PathBuf::from(value("--emit-cases")?)),
            "--check-results" => {
                options.check_results = Some(PathBuf::from(value("--check-results")?));
            }
            "--jobs" => options.jobs = parse_jobs(value("--jobs")?)?,
            "--concurrent-timing" => options.concurrent_timing = true,
            other => return Err(format!("unknown kernels benchmark option: {other}")),
        }
        i += 1;
    }
    if options.emit_cases.is_some() && options.check_results.is_some() {
        return Err("--emit-cases and --check-results cannot be combined".to_string());
    }
    let timing_run = options.emit_cases.is_none() && options.check_results.is_none();
    validate_jobs(options.jobs, timing_run, options.concurrent_timing)?;
    Ok(options)
}

/// Apply `operation` to every case, `jobs` at a time, with results in case order.
fn map_cases<R: Send>(
    cases: &[Case],
    jobs: usize,
    operation: impl Fn(&Case) -> R + Sync,
) -> Vec<R> {
    if jobs > 1 {
        ordered_map(cases, WorkEstimate::heavy(), operation)
    } else {
        cases.iter().map(operation).collect()
    }
}

fn write_json(path: &Path, value: &Value) -> Result<(), String> {
    let mut text = serde_json::to_string_pretty(value).expect("JSON serializes");
    text.push('\n');
    fs::write(path, text).map_err(|e| format!("cannot write {}: {e}", path.display()))
}

/// Write `<id>.json`, `<id>.result.json` and `manifest.json` into `dir`.
fn emit_cases(dir: &Path, cases: &[Case], options: &Options) -> Result<(), String> {
    fs::create_dir_all(dir).map_err(|e| format!("cannot create {}: {e}", dir.display()))?;
    let mut manifest = Vec::new();
    let results = map_cases(cases, options.jobs, |case| (case.run)());
    for (case, result) in cases.iter().zip(results) {
        write_json(
            &dir.join(format!("{}.json", case.id)),
            &json!({
                "schema": CASE_SCHEMA,
                "id": case.id,
                "kernel": case.kernel,
                "parameters": case.parameters,
                "inputs": case.inputs,
            }),
        )?;
        write_json(
            &dir.join(format!("{}.result.json", case.id)),
            &json!({
                "schema": RESULT_SCHEMA,
                "id": case.id,
                "kernel": case.kernel,
                "result": result,
            }),
        )?;
        println!("{}\t{}", case.id, digest(&result));
        manifest.push(json!({
            "id": case.id,
            "kernel": case.kernel,
            "case_file": format!("{}.json", case.id),
            "result_file": format!("{}.result.json", case.id),
            "digest": digest(&result),
        }));
    }
    write_json(
        &dir.join("manifest.json"),
        &json!({
            "schema": MANIFEST_SCHEMA,
            "quick": options.quick,
            "cases": manifest,
        }),
    )
}

/// Compare results in `dir` with freshly computed ones; return the number of
/// mismatches.
fn check_results(dir: &Path, cases: &[Case], jobs: usize) -> usize {
    let mut mismatches = 0;
    let results = map_cases(cases, jobs, |case| normalize(&(case.run)()));
    for (case, actual) in cases.iter().zip(results) {
        let path = dir.join(format!("{}.result.json", case.id));
        let expected = fs::read_to_string(&path)
            .map_err(|e| format!("cannot read {}: {e}", path.display()))
            .and_then(|text| {
                serde_json::from_str::<Value>(&text)
                    .map_err(|e| format!("invalid JSON in {}: {e}", path.display()))
            })
            .and_then(|value| match value.get("result") {
                Some(result) => Ok(normalize(result)),
                None => Err(format!("{} has no `result` field", path.display())),
            });
        match expected {
            Ok(expected) if expected == actual => println!("{}\tok", case.id),
            Ok(expected) => {
                mismatches += 1;
                println!("{}\tMISMATCH", case.id);
                eprintln!(
                    "mismatch in {}: polytool digest {}, expected digest {}",
                    case.id,
                    digest(&actual),
                    digest(&expected)
                );
            }
            Err(error) => {
                mismatches += 1;
                println!("{}\tMISMATCH", case.id);
                eprintln!("{}: {error}", case.id);
            }
        }
    }
    mismatches
}

struct Record {
    id: String,
    kernel: &'static str,
    parameters: Value,
    repetitions: usize,
    median_seconds: f64,
    min_seconds: f64,
    digest: String,
    consistent: bool,
}

fn time_case(case: &Case, repeat: usize) -> Record {
    let mut seconds = Vec::with_capacity(repeat);
    let mut digests = Vec::new();
    for _ in 0..repeat {
        let result = match &case.timed {
            Some(timed) => {
                let start = Instant::now();
                black_box(timed());
                seconds.push(start.elapsed().as_secs_f64());
                (case.run)()
            }
            None => {
                let start = Instant::now();
                let result = (case.run)();
                seconds.push(start.elapsed().as_secs_f64());
                result
            }
        };
        digests.push(digest(&result));
    }
    seconds.sort_by(f64::total_cmp);
    let median = if seconds.len() % 2 == 1 {
        seconds[seconds.len() / 2]
    } else {
        (seconds[seconds.len() / 2 - 1] + seconds[seconds.len() / 2]) / 2.0
    };
    Record {
        id: case.id.clone(),
        kernel: case.kernel,
        parameters: case.parameters.clone(),
        repetitions: repeat,
        median_seconds: median,
        min_seconds: seconds[0],
        consistent: digests.iter().all(|d| *d == digests[0]),
        digest: digests[0].clone(),
    }
}

fn print_tsv(records: &[Record]) {
    println!("case\tkernel\trepetitions\tmin_seconds\tmedian_seconds\tdigest");
    for r in records {
        println!(
            "{}\t{}\t{}\t{:.6}\t{:.6}\t{}",
            r.id, r.kernel, r.repetitions, r.min_seconds, r.median_seconds, r.digest
        );
    }
}

fn print_json(records: &[Record], options: &Options) {
    let cases: Vec<Value> = records
        .iter()
        .map(|r| {
            json!({
                "id": r.id,
                "kernel": r.kernel,
                "parameters": r.parameters,
                "repetitions": r.repetitions,
                "min_seconds": r.min_seconds,
                "median_seconds": r.median_seconds,
                "digest": r.digest,
            })
        })
        .collect();
    let report = json!({
        "schema": SCHEMA,
        "quick": options.quick,
        "repeat": options.repeat,
        "jobs": options.jobs,
        "threads": polytool::parallel::thread_count(),
        "seed": format!("{BASE_SEED:016x}"),
        "cases": cases,
    });
    println!(
        "{}",
        serde_json::to_string_pretty(&report).expect("benchmark report serializes")
    );
}

pub(crate) fn cmd_bench_kernels(args: &[String]) {
    let options = match parse_options(args) {
        Ok(options) => options,
        Err(error) => crate::input::usage_error("bench", &error),
    };
    if let Err(error) = configure_jobs(options.jobs) {
        crate::input::usage_error("bench", &error);
    }
    let selected: Vec<&str> = match &options.only {
        Some(names) => names.iter().map(String::as_str).collect(),
        None => KERNELS.to_vec(),
    };
    let cases = build_cases(&selected, options.quick);
    if let Some(dir) = &options.emit_cases {
        if let Err(error) = emit_cases(dir, &cases, &options) {
            eprintln!("{error}");
            std::process::exit(1);
        }
        eprintln!(
            "kernels suite: wrote {} cases to {}",
            cases.len(),
            dir.display()
        );
        return;
    }
    if let Some(dir) = &options.check_results {
        let mismatches = check_results(dir, &cases, options.jobs);
        eprintln!(
            "kernels suite: {} cases checked, {mismatches} mismatches",
            cases.len()
        );
        if mismatches > 0 {
            std::process::exit(1);
        }
        return;
    }
    let records: Vec<Record> =
        map_cases(&cases, options.jobs, |case| time_case(case, options.repeat));
    match options.format {
        BenchOutputFormat::Tsv => print_tsv(&records),
        BenchOutputFormat::Json => print_json(&records, &options),
    }
    let inconsistent = records.iter().filter(|r| !r.consistent).count();
    eprintln!(
        "kernels suite: {} cases, {inconsistent} with inconsistent repeats",
        records.len()
    );
    if inconsistent > 0 {
        std::process::exit(1);
    }
}
