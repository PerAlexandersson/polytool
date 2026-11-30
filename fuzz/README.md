# Fuzz targets for the exact decoders

Coverage-guided fuzzing of the decoders that read untrusted exact data
(issue #103), complementing the seeded mutation tests in the library's test
suite:

| Target | Input | Checked |
| --- | --- | --- |
| `exact_text` | arbitrary bytes | `exact_encoding` text (decimal, hex, integers and rationals) and byte codecs: no panic; accepted input re-encodes to itself |
| `cbor_value` | arbitrary bytes | `exact_binary::decode_value` under small limits: no panic; accepted values re-encode to the input bytes |
| `row_stream` | arbitrary bytes | `ExactRowReader` over containers and JSON lines, integer and rational rows: no panic, reading stops at the first error |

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
