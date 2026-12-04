//! The in-process API for other tools (`doc/library.md`, "Using polytool from
//! another Rust tool"); the CLI tests check that it produces exactly what the
//! CLI prints.

use num_bigint::BigInt;
use polytool::rows_document::{write_oeis_rows_document, RowsDocumentFormat};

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
