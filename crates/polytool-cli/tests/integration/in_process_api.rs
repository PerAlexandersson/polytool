//! The in-process API for other tools (`doc/library.md`, "Using polytool from
//! another Rust tool") produces exactly what the CLI prints.

use crate::common::run_polytool;
use polytool::exact_binary::JsonLayout;
use polytool::rows_document::{
    write_oeis_rows_document, write_recurrence_rows_document, RowsDocumentFormat,
};

fn stdout(args: &[&str], input: &str) -> Vec<u8> {
    let output = run_polytool(args, input);
    assert!(output.status.success(), "{args:?}");
    output.stdout
}

#[test]
fn rows_documents_equal_the_cli_output() {
    for (id, from, count) in [("A008292", 1, 40), ("A001263", 3, 12), ("A008292", 1, 0)] {
        let entry = polytool::oeis::by_id(id).unwrap();
        let count_text = count.to_string();
        let from_text = from.to_string();
        let args = [
            "oeis",
            "generate",
            id,
            "--count",
            &count_text,
            "--from-index",
            &from_text,
        ];
        for (format, document_format) in [
            ("rows-json", RowsDocumentFormat::Json(JsonLayout::Pretty)),
            ("cbor", RowsDocumentFormat::ExactBinary),
        ] {
            let (bytes, _) =
                write_oeis_rows_document(Vec::new(), entry, from, count, document_format).unwrap();
            let cli = stdout(&[&args[..], &["--format", format]].concat(), "");
            assert_eq!(bytes, cli, "{id} {format}");
        }
        // The catalog record generates the same rows document as the CLI
        // does from that record.
        let record = entry.recurrence_json().unwrap();
        let (rule, first_index, seeds) = record.to_recurrence_parts().unwrap();
        let input = serde_json::to_string(&record).unwrap();
        for (format, document_format) in [
            ("json", RowsDocumentFormat::Json(JsonLayout::Pretty)),
            ("cbor", RowsDocumentFormat::ExactBinary),
        ] {
            let (bytes, _) = write_recurrence_rows_document(
                Vec::new(),
                &rule,
                &seeds,
                first_index,
                count,
                document_format,
            )
            .unwrap();
            let cli = stdout(
                &[
                    "recurrence",
                    "generate",
                    "--count",
                    &count_text,
                    "--format",
                    format,
                ],
                &input,
            );
            assert_eq!(bytes, cli, "{id} recurrence {format}");
        }
    }
}
