//! The in-process API for other tools (`doc/library.md`, "Using polytool from
//! another Rust tool") produces exactly what the CLI prints.

use crate::common::run_polytool;
use num_bigint::BigInt;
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
            ("json", RowsDocumentFormat::Json(JsonLayout::Pretty)),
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
                    "recurrence-generate",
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

/// The example of `doc/library.md`.
#[test]
fn library_documentation_example() -> Result<(), Box<dyn std::error::Error>> {
    use polytool::exact_binary::{
        ExactBinaryLimits, ExactRowReader, RowStreamFormat, OEIS_ROWS_SCHEMA,
    };
    use polytool::recurrence::{discover_recurrence_proofs, RealRootednessTheoremOptions};
    use polytool::row_checks::{
        check_consecutive_interlacing_bigint_rows, real_rootedness_of_bigint_rows,
    };

    let entry = polytool::oeis::by_id("A001263").expect("bundled Narayana triangle");
    let (bytes, written) = write_oeis_rows_document(
        Vec::new(),
        entry,
        entry.first_row,
        20,
        RowsDocumentFormat::ExactBinary,
    )?;
    let reader = ExactRowReader::<BigInt, _>::new(
        bytes.as_slice(),
        RowStreamFormat::Cbor,
        ExactBinaryLimits::default(),
    )?;
    assert_eq!(
        reader.header().map(|h| h.schema.as_str()),
        Some(OEIS_ROWS_SCHEMA)
    );
    let rows: Vec<Vec<BigInt>> = reader.collect::<Result<_, _>>()?; // trailer digest verified
    assert_eq!(rows.len() as u64, written);

    // Finite evidence on the rows ...
    assert!(real_rootedness_of_bigint_rows(&rows)
        .iter()
        .all(|&real_rooted| real_rooted));
    let pairs = check_consecutive_interlacing_bigint_rows(&rows);
    assert!(pairs.iter().all(|pair| pair.check.status.interlaces()));

    // ... and a proof for all rows from the catalog recurrence.
    let record = entry.recurrence_json()?;
    let report = discover_recurrence_proofs(&record, &RealRootednessTheoremOptions::default())?;
    assert_eq!(report.status, "proved");
    report.verify()?;
    Ok(())
}
