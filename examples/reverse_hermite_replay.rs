//! Export the exact A261139 -> A261318 reverse-Hermite recurrence identity.
//!
//! Run with `--json` for the finite export record, or without arguments for
//! Lean source. The generated source still needs to be compiled in RealRooted.

use polytool::recurrence::{export_reverse_hermite_replay, RecurrenceError, RecurrenceJson};

fn catalog(id: &str) -> Result<RecurrenceJson, RecurrenceError> {
    let entry = polytool::oeis::by_id(id)
        .ok_or_else(|| RecurrenceError::InvalidInput(format!("missing catalog entry {id}")))?;
    let (rule, seeds) = entry.recurrence_parts()?;
    Ok(RecurrenceJson::from_recurrence_rational(
        &rule,
        entry.recurrence_first_index,
        &seeds,
        None,
    ))
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let arguments: Vec<_> = std::env::args().skip(1).collect();
    if arguments.len() > 1
        || arguments
            .first()
            .is_some_and(|argument| argument != "--json")
    {
        return Err(
            "usage: cargo run --features examples --example reverse_hermite_replay -- [--json]"
                .into(),
        );
    }
    let export = export_reverse_hermite_replay(&catalog("A261139")?, &catalog("A261318")?)?;
    if arguments.is_empty() {
        print!(
            "{}",
            export.to_lean("RealRooted.Tactic.Examples.TransformReplayGenerated")?
        );
    } else {
        println!("{}", serde_json::to_string_pretty(&export)?);
    }
    Ok(())
}
