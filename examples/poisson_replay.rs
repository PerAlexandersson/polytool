//! Export the exact expanded cubic Poisson operator and its conditional certificate.
//!
//! The factor is `X^3 + 7/2 X^2 + 15/4 X + 9/8`, the Poisson image of
//! `(N + 1/2) (N^2 + 9/4)` for parameter one. Run with `--json` for the finite
//! record, or without arguments for Lean source. PF hypotheses remain explicit.

use polytool::recurrence::{
    export_poisson_replay, parse_rational_coeff, BivarPoly, Recurrence, RecurrenceJson,
    RecurrenceTerm,
};
use polytool::BigRational;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let arguments: Vec<_> = std::env::args().skip(1).collect();
    if arguments.len() > 1
        || arguments
            .first()
            .is_some_and(|argument| argument != "--json")
    {
        return Err(
            "usage: cargo run --features examples --example poisson_replay -- [--json]".into(),
        );
    }
    let coefficients = [
        ["9/8", "15/4", "7/2", "1"],
        ["0", "15/4", "7", "3"],
        ["0", "0", "7/2", "3"],
        ["0", "0", "0", "1"],
    ];
    let mut terms = Vec::new();
    for (j, coefficient) in coefficients.iter().enumerate() {
        let row = coefficient
            .iter()
            .map(|value| parse_rational_coeff(value))
            .collect::<Result<Vec<_>, _>>()?;
        terms.push(RecurrenceTerm::new(1, j, BivarPoly { coeffs: vec![row] }));
    }
    let rule = Recurrence {
        terms,
        denominator: None,
        inhomogeneous: None,
    };
    let parameter = BigRational::from_integer(1.into());
    let record =
        RecurrenceJson::from_recurrence_rational(&rule, 0, &[vec![parameter.clone()]], None);
    let export = export_poisson_replay(&record, &parameter)?;
    if arguments.is_empty() {
        print!(
            "{}",
            export.to_lean("RealRooted.Tactic.Examples.PoissonReplayGenerated")?
        );
    } else {
        println!("{}", serde_json::to_string_pretty(&export)?);
    }
    Ok(())
}
