# Fuzz targets for the exact decoders

Coverage-guided fuzzing of the decoders and parsers that read untrusted
input (issues #103 and #116), complementing the seeded mutation tests in the library's test
suite:

| Target | Input | Checked |
| --- | --- | --- |
| `exact_text` | arbitrary bytes | `exact_encoding` text (decimal, hex, integers and rationals) and byte codecs: no panic; accepted input re-encodes to itself |
| `cbor_value` | arbitrary bytes | `exact_binary::decode_value` under small limits: no panic; accepted values re-encode to the input bytes |
| `row_stream` | arbitrary bytes | `ExactRowReader` over containers and JSON lines, integer and rational rows: no panic, reading stops at the first error |
| `polynomial_text` | UTF-8 text | `parse::parse_polynomial*` (lists and expanded expressions): no panic; an accepted polynomial printed as a bracketed list parses back to itself; the `i64` parser agrees with the `BigInt` one |
| `stability_text` | UTF-8 text | `stability::parse` rationals, Gaussian rationals and univariate polynomials under small limits: no panic, the degree limit holds |
| `recurrence_json` | arbitrary bytes | `polytool.recurrence.v1` decoding, `to_recurrence_parts` and the first rows: no panic |
| `bkw_symbol` | 16 bytes (an `f64` point) + UTF-8 symbol | `BkwSymbol` parsing and Durand--Kerner roots at any point, NaN and infinities included: no panic, and accepted roots are finite (issue #43) |

This directory is its own Cargo workspace and is not part of the published
package. Run a target on a nightly toolchain with
[cargo-fuzz](https://github.com/rust-fuzz/cargo-fuzz):

```sh
cargo install cargo-fuzz
cd fuzz
cargo +nightly fuzz run cbor_value -- -max_total_time=300
```

The `fuzz` workflow runs every target for five minutes each week and keeps
any crashing input as an artifact. A crash is reproduced with
`cargo +nightly fuzz run TARGET path/to/crash-file`; add the input as a
regression case to the library's tests before fixing it.
