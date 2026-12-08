//! Export Touchard transport for a product with a complex-rooted cubic factor.
//!
//! The source factor is `(X + 1/2)(X^2 + 9/4)`. Its Touchard image is
//! `(X + 1/2)(X + 3/2)^2`, the factor of the independent target's expanded
//! third-order Poisson recurrence. Neither export mode discharges PF hypotheses.

use polytool::recurrence::{
    export_touchard_replay, parse_rational_coeff, BivarPoly, Recurrence, RecurrenceJson,
    RecurrenceTerm,
};
use polytool::BigRational;

fn record(coefficients: &[&[&str]]) -> Result<RecurrenceJson, Box<dyn std::error::Error>> {
    let mut terms = Vec::new();
    for (j, coefficients) in coefficients.iter().enumerate() {
        let row = coefficients
            .iter()
            .map(|value| parse_rational_coeff(value))
            .collect::<Result<Vec<_>, _>>()?;
        terms.push(RecurrenceTerm::new(1, j, BivarPoly { coeffs: vec![row] }));
    }
    Ok(RecurrenceJson::from_recurrence_rational(
        &Recurrence {
            terms,
            denominator: None,
            inhomogeneous: None,
        },
        0,
        &[vec![BigRational::from_integer(1.into())]],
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
            "usage: cargo run --features examples --example touchard_replay -- [--json]".into(),
        );
    }
    let source = record(&[&["9/8", "9/4", "1/2", "1"]])?;
    let target = record(&[
        &["9/8", "15/4", "7/2", "1"],
        &["0", "15/4", "7", "3"],
        &["0", "0", "7/2", "3"],
        &["0", "0", "0", "1"],
    ])?;
    let export = export_touchard_replay(&source, &target)?;
    if arguments.is_empty() {
        print!(
            "{}",
            export.to_lean("RealRooted.Tactic.Examples.TouchardReplayGenerated")?
        );
    } else {
        println!("{}", serde_json::to_string_pretty(&export)?);
    }
    Ok(())
}
