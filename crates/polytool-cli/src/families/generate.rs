//! Streaming text, structured rows and exact interchange formats for catalog families.
use crate::cli::arguments::Arguments;
use num_bigint::BigInt;
use polytool::format_poly_bigint_coeffs;
use polytool::rows_document::{write_family_rows_document, RowsDocumentFormat};
use std::fmt::Write as _;
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Format {
    Rows,
    Triangle,
    Polynomial,
    Json,
    JsonLines,
    RowsJson,
    Terms,
    Csv,
    BFile,
    Cbor,
}

impl Format {
    fn parse(value: &str) -> Result<Self, String> {
        match value {
            // Hidden aliases (`polynomials`, `b-file`, ...) are mapped by the parser.
            "rows" | "text" => Ok(Self::Rows),
            "triangle" => Ok(Self::Triangle),
            "polynomial" => Ok(Self::Polynomial),
            "json" => Ok(Self::Json),
            "terms" => Ok(Self::Terms),
            "rows-json" => Ok(Self::RowsJson),
            "jsonl" => Ok(Self::JsonLines),
            "csv" => Ok(Self::Csv),
            "bfile" => Ok(Self::BFile),
            "cbor" => Ok(Self::Cbor),
            other => Err(format!("unknown OEIS output format: {other}")),
        }
    }
}

pub(super) fn run(arguments: &Arguments<'_>) {
    let id = arguments.positionals().first().copied();
    let row_count: Option<usize> = arguments.value("count");
    let first_row: Option<i64> = arguments.value("from-index");
    let format = match arguments.last_of(&["json", "format"]) {
        Some("json") => Format::Json,
        Some(_) => Format::parse(arguments.text("format").unwrap_or_default())
            .unwrap_or_else(|error| arguments.fail(&error)),
        None => Format::Polynomial,
    };
    let max_terms: Option<usize> = arguments.value("max-terms");
    let include_experimental = arguments.switch("include-experimental");
    let id = id.unwrap_or_else(|| arguments.fail("missing family ID"));
    let row_count = row_count.unwrap_or(8);
    let entry = arguments.or_fail(polytool::families::by_id(id));
    if entry.generator_status.as_deref() == Some("experimental") && !include_experimental {
        arguments.fail("experimental family requires --include-experimental");
    }
    let first_row = first_row.unwrap_or(entry.first_row);
    if format == Format::BFile && first_row != entry.first_row {
        eprintln!("strict b-file output must begin at row {}", entry.first_row);
        std::process::exit(2);
    }
    if format != Format::BFile && max_terms.is_some() {
        eprintln!("--max-terms is only valid with --format bfile");
        std::process::exit(2);
    }
    if format == Format::BFile {
        print_oeis_bfile(entry, first_row, row_count, max_terms);
        return;
    }
    if matches!(format, Format::RowsJson | Format::Cbor) {
        let document_format = if format == Format::RowsJson {
            RowsDocumentFormat::JsonEncoded(
                polytool::exact_binary::JsonLayout::Pretty,
                crate::json_out::integer_encoding(),
            )
        } else {
            crate::row_output::refuse_binary_terminal("families generate");
            RowsDocumentFormat::ExactBinary
        };
        let out = crate::row_output::stdout_writer();
        if let Err(error) =
            write_family_rows_document(out, entry, first_row, row_count, document_format)
        {
            crate::row_output::exit_on_row_stream_error(error);
        }
        return;
    }
    // Every other format streams the rows as they are generated.
    let rows = entry
        .rows_from(first_row, row_count)
        .unwrap_or_else(|error| {
            eprintln!("{error}");
            std::process::exit(2);
        });
    let index = |offset: usize| first_row + offset as i64;
    match format {
        Format::Rows => crate::row_output::stream_text_rows(rows, |out, _, row| {
            push_joined(out, row, ", ");
            out.push('\n');
        }),
        Format::Triangle => crate::row_output::stream_text_rows(rows, |out, offset, row| {
            write!(out, "{}: ", index(offset)).unwrap();
            push_joined(out, row, " ");
            out.push('\n');
        }),
        Format::Polynomial => crate::row_output::stream_text_rows(rows, |out, offset, row| {
            writeln!(
                out,
                "P_{}(t) = {}",
                index(offset),
                format_poly_bigint_coeffs(row)
            )
            .unwrap();
        }),
        Format::Terms => crate::row_output::stream_framed_rows("", "\n", rows, |out, i, row| {
            if i > 0 {
                out.push_str(", ");
            }
            push_joined(out, row, ", ");
        }),
        Format::Json | Format::JsonLines => {
            let json = format == Format::Json;
            let schema = polytool::families::FAMILY_ROWS_SCHEMA;
            let suffix = if crate::json_out::integer_encoding()
                == polytool::exact_encoding::IntegerEncoding::Hex
            {
                "+hex"
            } else {
                ""
            };
            let header = if json {
                format!(
                    r#"{{"schema":"{schema}{suffix}","id":"{}","first_row":{first_row},"row_count":{row_count},"rows":["#,
                    entry.id
                )
            } else {
                String::new()
            };
            crate::row_output::stream_framed_rows(
                &header,
                if json { "]}\n" } else { "" },
                rows,
                |out, i, row| {
                    let value = serde_json::to_value(polytool::families::FamilyRow::new(
                        index(i),
                        row,
                        crate::json_out::integer_encoding(),
                    ))
                    .unwrap();
                    if json && i > 0 {
                        out.push(',');
                    }
                    write!(out, "{value}").unwrap();
                    if !json {
                        out.push('\n');
                    }
                },
            );
        }
        Format::Csv => {
            let header = std::iter::once(Ok(None));
            let rows = header.chain(rows.map(|row| row.map(Some)));
            crate::row_output::stream_text_rows(rows, |out, offset, row| match row {
                None => out.push_str("n,k,value\n"),
                Some(row) => {
                    for (column, value) in row.iter().enumerate() {
                        writeln!(out, "{},{},{}", index(offset - 1), column, value).unwrap();
                    }
                }
            })
        }
        Format::RowsJson | Format::Cbor => unreachable!("handled above"),
        Format::BFile => unreachable!("handled above"),
    }
}

fn push_joined(out: &mut String, row: &[BigInt], separator: &str) {
    for (position, value) in row.iter().enumerate() {
        if position > 0 {
            out.push_str(separator);
        }
        write!(out, "{value}").unwrap();
    }
}

fn print_oeis_bfile(
    entry: &polytool::families::FamilyRecord,
    first_row: i64,
    row_count: usize,
    max_terms: Option<usize>,
) {
    if !entry
        .oeis_generator()
        .is_some_and(|e| e.bfile_prefix_verified)
    {
        eprintln!(
            "strict b-file output for {} is disabled because its OEIS prefix mapping is not verified",
            entry.id
        );
        std::process::exit(2);
    }
    let rows = entry
        .rows_from(first_row, row_count)
        .and_then(Iterator::collect::<Result<Vec<_>, _>>)
        .unwrap_or_else(|error| {
            eprintln!("{error}");
            std::process::exit(2);
        });
    let options = polytool::oeis::BFileOptions {
        first_index: entry.flattened_offset,
        max_terms,
        ..polytool::oeis::BFileOptions::default()
    };
    let file = polytool::oeis::flatten_rows_to_bfile(&rows, &options).unwrap_or_else(|error| {
        eprintln!("{error}");
        std::process::exit(2);
    });
    let included_rows = file.rows_included;
    print!("{}", file.text);
    if row_count > 0 && included_rows == 0 {
        eprintln!("--max-terms is smaller than the first complete row");
        std::process::exit(2);
    }
}
