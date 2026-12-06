# Exact binary exchange format

Polytool's default output stays decimal: CLI text, JSON, MCP responses,
fixtures, digests and report identifiers. Decimal conversion of a big integer
is quadratic in its length, however, so pipelines that move many large
integers between programs can use two opt-in alternatives:

- canonical **hexadecimal and byte codecs** for single integers and rationals
  (`polytool::exact_encoding`), and
- the **exact binary container**, a deterministic CBOR sequence of typed
  records (`polytool::exact_binary`, `--format cbor`, `polytool convert`).

Both are linear in the size of the numbers. Measured in a release build (one
format plus one parse of a random integer, microseconds): 10^4 bits decimal
37.5, hexadecimal 4.4, bytes 1.8; 10^5 bits 1,500 / 46 / 19; 10^6 bits
93,000 / 900 / 170.

## Canonical integer and rational text

`exact_encoding::format_integer` and `parse_integer` take an
`IntegerEncoding`:

| Encoding | Form | Examples |
| --- | --- | --- |
| `Decimal` | optional `-`, then `0` or digits without a leading zero | `0`, `-255` |
| `Hex` | optional `-`, mandatory `0x`, lowercase digits without a leading zero | `0x0`, `-0xff` |

The `0x` prefix means a hexadecimal string never parses as decimal and the
reverse. Parsers accept exactly the formatter's output: uppercase digits,
`+`, spaces, `_`, leading zeros, `-0`, `-0x0` and a missing prefix are
rejected with a typed `ExactEncodingError`.

Rationals (`format_rational`, `parse_rational`) are `numerator/denominator`
with both parts in the same encoding, the denominator positive and coprime to
the numerator; an integer is written without `/1` (`-0xff/0x100`, `0x2`).

Bytes (`integer_to_bytes`, `integer_from_bytes`): one sign byte (`0x00` for
zero and positive values, `0x01` for negative ones) followed by the minimal
magnitude in the chosen `ByteOrder`; zero is the single byte `00`, and
-4660 big-endian is `01 12 34`. A zero most significant byte, another sign
byte and a negative zero are rejected.

Every parser takes a `max_bits` limit on the absolute value of each integer
and refuses longer input from its length alone, before converting it.

## The CBOR subset

A value (`ExactValue`) is one CBOR data item (RFC 8949) from this subset:

| Item | Encoding |
| --- | --- |
| integer in [-2^64, 2^64 - 1] | major type 0 or 1, shortest head |
| other integers | tag 2 (non-negative n) or tag 3 (encodes -1 - n) around a byte string of the big-endian magnitude, at least 9 bytes, no leading zero byte |
| text | major type 3, valid UTF-8 |
| array | major type 4 |
| map | major type 5, text keys only, sorted by their encoded bytes (shorter keys first, then bytewise; RFC 8949 §4.2.1), no duplicates |
| false, true, null | `f4`, `f5`, `f6` |

Every head (integer, length, count) is in its shortest form, and every length
is definite. Floats, byte strings outside a bignum, indefinite lengths,
`undefined`, other simple values and every tag other than 2 and 3 are
rejected, as are non-shortest heads, bignums for values in the 64-bit range,
bignums with a leading zero, unsorted and duplicate keys. Consequently each
value has exactly one encoding, and every accepted input re-encodes to the
same bytes. This is RFC 8949's core deterministic encoding restricted to the
types above, so `cbor2.dumps(value, canonical=True)` in Python produces the
same bytes.

Conventions on top of the subset:

- a **rational** is the array `[numerator, denominator]` with a positive
  denominator coprime to the numerator, also for integers (`[3, 1]`);
- a **polynomial** is the array of its coefficients in ascending degree
  (integers, or rationals as above);
- JSON documents map numbers to integers and strings to text, except where a
  registered rows mirror says that a string is an exact number (below).

Examples: 2^64 is `c2 49 01 00 00 00 00 00 00 00 00`, -2^64 - 1 is
`c3 49 01 00 00 00 00 00 00 00 00`, 2^64 - 1 is `1b ff ff ff ff ff ff ff ff`,
and the rational polynomial -1/2 + 3t is `82 82 20 02 82 03 01`.

## Containers

A container is a CBOR sequence (RFC 8742: items concatenated, no framing):

1. a **header** map

   | key | value |
   | --- | --- |
   | `format` | `"polytool.exact-binary"` |
   | `format_version` | `1` |
   | `schema` | identifier of the record schema; for a JSON mirror, the schema of the mirrored document |
   | `producer` | writing program and version, e.g. `"polytool 0.9.0"` |
   | `value_kind` | `"rows"`, `"report"` (exactly one record) or `"records"` |
   | `metadata` | map of fields shared by all records |

   and nothing else;
2. the **records**, one CBOR item each;
3. a **trailer** map `{"end": "polytool.exact-binary", "item_count": n,
   "sha256": "<64 lowercase hex digits>"}`, where the digest covers every
   byte before the trailer (header and records).

A record may not be a map whose `end` field is `"polytool.exact-binary"`
(writers refuse it), so the trailer is unambiguous. Readers verify the
header, the record count, the digest, and that no byte follows the trailer.
A container cut anywhere is detected: inside an item as `Truncated`, at an
item boundary as `MissingTrailer`. A different `format_version` is refused
with `UnsupportedFormatVersion`; versions change only for incompatible
changes, and version 1 is pinned by a golden-file test.

The trailer digest is a property of the container bytes only; report
identifiers and fingerprints elsewhere in polytool are still computed from
canonical decimal JSON.

### Decoder limits

`ExactBinaryLimits` bounds nesting depth (default 128), the bit length of
every integer (default 2^26 bits) and the encoded size of one item (default
1 GiB). Every length and count is checked against the remaining input (or,
for a stream, the item budget) before anything is allocated; a stream decoder
grows its buffers only as bytes actually arrive, so a false length costs no
more memory than the bytes present. A seeded mutation test (bit flips,
truncations, insertions and edited length fields) checks that the decoders
never panic and that every accepted input re-encodes identically. The
coverage-guided targets in `fuzz/` (text and byte codecs, single values, row
streams) check the same properties; the weekly `fuzz.yml` workflow runs each
for five minutes (see `fuzz/README.md`).

## JSON mirrors and the CLI

`oeis generate --format cbor` and `recurrence generate --format cbor` write
containers that mirror the coefficient-array documents below.

| schema | JSON document | rows field | record |
| --- | --- | --- | --- |
| `polytool.oeis-rows.v1` | `families generate --format rows-json` | `rows` | array of integers |
| `polytool.recurrence-rows.v1` | `recurrence generate --format json` (the JSON has no `schema` key) | `polynomials` | array of `[numerator, denominator]` |

The header metadata holds the document's other fields (without `schema`,
which is the header's), and each row is one record. Any other JSON document
without floating-point numbers converts to a `report` container whose single
record is the document.

`polytool convert` converts in both directions (container input is detected by
its first byte `a6`). Converting back writes the JSON that `serde_json` writes
for the document: sorted keys, indented (`--compact`: one line), and a final
newline. So for every polytool rows document

```sh
polytool families generate A008292 --count 100 --format rows-json > rows.json
polytool convert --format cbor --input rows.json > rows.cbor
polytool convert --input rows.cbor | cmp - rows.json        # identical
polytool oeis generate A008292 --count 100 --format cbor | cmp - rows.cbor
```

Documents with unsorted keys come back with sorted keys.

### Streaming

The rows commands write each row as it is generated, through one buffered
standard output (all formats but `bfile`); memory does not depend on the row
count, and a closed pipe ends the command quietly with status 141. If a late
row fails, the rows before it stay written and the command exits with status
2; a container then has no trailer, so readers report it as truncated.
Converting a rows container to JSON streams the same way.

The library offers the same for any rows: `write_rows(writer, format, header,
rows)` writes an iterator of `Result` rows as a container
(`RowStreamFormat::Cbor`) or as JSON lines of decimal strings
(`RowStreamFormat::JsonLines`, `["1","-2/3"]` per line), and
`ExactRowReader<BigInt or BigRational, _>` reads either back one row at a
time. `write_json_rows_document` streams a rows JSON document.

## Reading containers elsewhere

Any CBOR library that reads sequences works. With Python's `cbor2`, big
integers come back as native `int`:

```python
import cbor2, hashlib

with open("rows.cbor", "rb") as file:
    data = file.read()
decoder = cbor2.CBORDecoder(__import__("io").BytesIO(data))
header = decoder.decode()
assert header["format"] == "polytool.exact-binary" and header["format_version"] == 1
items = []
while True:
    start = decoder.fp.tell()
    item = decoder.decode()
    if isinstance(item, dict) and item.get("end") == "polytool.exact-binary":
        assert item["item_count"] == len(items)
        assert item["sha256"] == hashlib.sha256(data[:start]).hexdigest()
        break
    items.append(item)
```

## Worked example

`polytool oeis generate A008292 --count 3 --from-index 1 --format cbor` (with
producer `polytool 0.9.0`) is 292 bytes: the header, three rows and the
trailer.

```text
a6                                       map, 6 entries (the header)
   66 666f726d6174                       "format"
   75 706f6c79746f6f6c2e65786163742d     "polytool.exact-binary"
      62696e617279
   66 736368656d61                       "schema"
   75 706f6c79746f6f6c2e6f6569732d726f   "polytool.oeis-rows.v1"
      77732e7631
   68 6d65746164617461                   "metadata"
   a4                                    map, 4 entries
      62 6964                            "id"
      67 41303038323932                  "A008292"
      69 66697273745f726f77              "first_row"
      01                                 1
      69 726f775f636f756e74              "row_count"
      03                                 3
      6b 66697273745f696e646578          "first_index"
      01                                 1
   68 70726f6475636572                   "producer"
   6e 706f6c79746f6f6c20302e392e30       "polytool 0.9.0"
   6a 76616c75655f6b696e64               "value_kind"
   64 726f7773                           "rows"
   6e 666f726d61745f76657273696f6e       "format_version"
   01                                    1
81 01                                    row 1: [1]
82 01 01                                 row 2: [1, 1]
83 01 04 01                              row 3: [1, 4, 1]
a3                                       map, 3 entries (the trailer)
   63 656e64                             "end"
   75 706f6c79746f6f6c2e65786163742d     "polytool.exact-binary"
      62696e617279
   66 736861323536                       "sha256"
   78 40 396631386232636136333565613066  text, 64 bytes: the digest
         3737303736346464366431343535626532    9f18b2ca635ea0f770764dd6d1455be2
         3733666564323330613630316136333238    73fed230a601a63282a08babeb7a8d8b
         326130386261626562376138643862
   6a 6974656d5f636f756e74               "item_count"
   03                                    3
```

The digest is the SHA-256 of the first 180 bytes (header and rows). Keys
appear in canonical order: `format` and `schema` (6 bytes) before `metadata`
and `producer` (8 bytes), `value_kind` (10) and `format_version` (14). In the
JSON document the same rows are `"rows": [["1"], ["1", "1"], ["1", "4", "1"]]`.

## Using the container in another program

A consumer crate depends on `polytool` and uses `exact_binary` directly, with
no JSON in between (inside a function returning
`Result<_, ExactBinaryError>`; the unit test `records_container_for_a_lookup_table`
runs this code):

```rust
use num_bigint::BigInt;
use polytool::exact_binary::{
    ExactBinaryHeader, ExactBinaryLimits, ExactBinaryReader, ExactBinaryWriter, ExactValue,
    ExactValueKind,
};

// One record per table entry: a map of exact values.
let header = ExactBinaryHeader::new("example.lookup-table.v1", ExactValueKind::Records)
    .with_metadata("shard", 0);
let mut writer = ExactBinaryWriter::new(Vec::new(), &header)?;
let key = [BigInt::from(1), BigInt::from(4), BigInt::from(1)];
writer.write_value(&ExactValue::map([
    ("key", ExactValue::from_integer_polynomial(&key)),
    ("family", ExactValue::from("eulerian")),
    ("total_objects", ExactValue::from(3u64)),
]))?;
let (bytes, trailer) = writer.finish()?;
assert_eq!(trailer.item_count, 1);

let mut reader = ExactBinaryReader::new(bytes.as_slice(), ExactBinaryLimits::default())?;
while let Some(record) = reader.read_value()? {
    let key = record.get("key").unwrap().to_integer_polynomial()?;
    assert_eq!(key, [BigInt::from(1), BigInt::from(4), BigInt::from(1)]);
}
// `None` means the trailer's count and SHA-256 were verified.
```

For a sorted lookup-table store this means:

- one container per shard, `value_kind: "records"`, a schema identifier of
  the store's own (`<store>.table-group.v1`), and shard-level facts (shard
  index, key range, build options digest) in the header metadata;
- each record a map with the canonical key as an integer polynomial and the
  payload fields as integers, text, arrays and maps; sort the records by key
  before writing (the container keeps the given order);
- the trailer replaces a separately stored content hash: the reader verifies
  count and SHA-256 at the end of a scan; a manifest can record the
  trailer's `sha256` (or the SHA-256 of the whole file) as the shard
  commitment;
- a streaming scan with `ExactBinaryReader` holds one record at a time; a
  lookup that stops early has not verified the trailer, so check the file
  digest once when opening a shard if partial reads must be trusted;
- keep JSON for manifests and reports read by people, and use `polytool
  convert` only for registered rows documents and generic reports (record
  containers have no JSON form).
