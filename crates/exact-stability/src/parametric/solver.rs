//! Optional SMT-LIB subprocess adapter for [`RealQuery`].
//!
//! No solver is linked or required: a caller names an executable that reads
//! an SMT-LIB 2 script on standard input (for example `z3 -in -smt2`). The
//! adapter reports `sat` with the model, `unsat`, `unknown`, a timeout or an
//! error, never more than the solver said. Rational model values are parsed
//! exactly; algebraic values (`root-obj`) are kept as text. A satisfiable
//! answer with a rational model can be replayed exactly with
//! [`RealQuery::evaluate`]. An `unsat` answer is solver-backed, not a proof
//! object.

use super::formula::RealQuery;
use super::polynomial::MAXIMUM_VARIABLES;
use crate::BigRational as Q;
use num_bigint::BigInt;
use num_traits::Zero;
use std::io::{Read, Write};
use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

/// How to run an external SMT solver.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SmtSolverCommand {
    /// Executable.
    pub program: PathBuf,
    /// Arguments making it read SMT-LIB 2 from standard input.
    pub arguments: Vec<String>,
    /// Lines inserted before the script (solver options).
    pub preamble: Vec<String>,
    /// Wall-clock limit; the process is killed when it expires.
    pub time_limit: Duration,
}

impl SmtSolverCommand {
    /// Z3 reading standard input, with exact (non-decimal) model output.
    pub fn z3(program: impl Into<PathBuf>, time_limit: Duration) -> Self {
        Self {
            program: program.into(),
            arguments: vec!["-in".into(), "-smt2".into()],
            preamble: vec!["(set-option :pp.decimal false)".into()],
            time_limit,
        }
    }
}

/// One model value.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SmtValue {
    /// An exact rational value.
    Rational(Q),
    /// A real algebraic value as printed by the solver (e.g. `root-obj`).
    Algebraic(String),
}

/// What the solver answered.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SmtVerdict {
    /// `sat`, with the assignment of each declared variable.
    Satisfiable(Vec<(String, SmtValue)>),
    /// `unsat`.
    Unsatisfiable,
    /// `unknown`, with the first output line.
    Unknown(String),
    /// Killed at the time limit.
    TimedOut,
    /// The process could not run or printed something unexpected.
    Error(String),
}

/// Verdict with timing.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SmtRun {
    /// The answer.
    pub verdict: SmtVerdict,
    /// Wall-clock time of the solver process.
    pub elapsed: Duration,
}

impl SmtRun {
    /// The rational point of a satisfiable model (unassigned slots are zero),
    /// or `None` when a value is algebraic or the answer was not `sat`.
    pub fn rational_point(&self, query: &RealQuery) -> Option<[Q; MAXIMUM_VARIABLES]> {
        let SmtVerdict::Satisfiable(assignments) = &self.verdict else {
            return None;
        };
        let mut point: [Q; MAXIMUM_VARIABLES] = std::array::from_fn(|_| Q::zero());
        for (name, value) in assignments {
            let Some(slot) = query.variable_names.iter().position(|n| n == name) else {
                continue;
            };
            match value {
                SmtValue::Rational(q) => point[slot] = q.clone(),
                SmtValue::Algebraic(_) => return None,
            }
        }
        Some(point)
    }
}

/// Run the solver on a query.
pub fn solve_real_query(query: &RealQuery, solver: &SmtSolverCommand) -> SmtRun {
    let mut script = solver.preamble.join("\n");
    script.push('\n');
    script.push_str(&query.to_smtlib());
    let start = Instant::now();
    let verdict = run(&script, solver);
    SmtRun {
        verdict,
        elapsed: start.elapsed(),
    }
}

fn run(script: &str, solver: &SmtSolverCommand) -> SmtVerdict {
    let mut child = match Command::new(&solver.program)
        .args(&solver.arguments)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::null())
        .spawn()
    {
        Ok(child) => child,
        Err(error) => return SmtVerdict::Error(format!("cannot start solver: {error}")),
    };
    if let Some(mut stdin) = child.stdin.take() {
        if let Err(error) = stdin.write_all(script.as_bytes()) {
            let _ = child.kill();
            let _ = child.wait();
            return SmtVerdict::Error(format!("cannot write script: {error}"));
        }
    }
    let mut stdout = child.stdout.take().expect("piped stdout");
    let reader = std::thread::spawn(move || {
        let mut output = String::new();
        let _ = stdout.read_to_string(&mut output);
        output
    });
    let deadline = Instant::now() + solver.time_limit;
    loop {
        match child.try_wait() {
            Ok(Some(_)) => break,
            Ok(None) if Instant::now() >= deadline => {
                let _ = child.kill();
                let _ = child.wait();
                let _ = reader.join();
                return SmtVerdict::TimedOut;
            }
            Ok(None) => std::thread::sleep(Duration::from_millis(5)),
            Err(error) => return SmtVerdict::Error(format!("cannot wait for solver: {error}")),
        }
    }
    let output = reader.join().unwrap_or_default();
    parse_output(&output)
}

/// Parse `sat`/`unsat`/`unknown` and a `(get-model)` response.
pub fn parse_output(output: &str) -> SmtVerdict {
    let mut lines = output.lines().map(str::trim).filter(|l| !l.is_empty());
    let Some(first) = lines.next() else {
        return SmtVerdict::Error("empty solver output".into());
    };
    match first {
        "unsat" => SmtVerdict::Unsatisfiable,
        "unknown" => SmtVerdict::Unknown(first.into()),
        "sat" => {
            let rest = &output[output.find("sat").expect("first line") + 3..];
            match parse_model(rest) {
                Ok(model) => SmtVerdict::Satisfiable(model),
                Err(error) => SmtVerdict::Error(format!("cannot parse model: {error}")),
            }
        }
        other => SmtVerdict::Error(format!("unexpected solver output: {other}")),
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum Expression {
    Atom(String),
    List(Vec<Expression>),
}

impl Expression {
    fn render(&self) -> String {
        match self {
            Self::Atom(a) => a.clone(),
            Self::List(items) => format!(
                "({})",
                items.iter().map(Self::render).collect::<Vec<_>>().join(" ")
            ),
        }
    }
}

fn tokenize(text: &str) -> Vec<String> {
    let mut tokens = Vec::new();
    let mut current = String::new();
    for c in text.chars() {
        match c {
            '(' | ')' => {
                if !current.is_empty() {
                    tokens.push(std::mem::take(&mut current));
                }
                tokens.push(c.to_string());
            }
            c if c.is_whitespace() => {
                if !current.is_empty() {
                    tokens.push(std::mem::take(&mut current));
                }
            }
            c => current.push(c),
        }
    }
    if !current.is_empty() {
        tokens.push(current);
    }
    tokens
}

fn parse_expression(tokens: &[String], position: &mut usize) -> Result<Expression, String> {
    let token = tokens.get(*position).ok_or("unexpected end")?;
    *position += 1;
    if token == "(" {
        let mut items = Vec::new();
        while tokens.get(*position).map(String::as_str) != Some(")") {
            if *position >= tokens.len() {
                return Err("unbalanced parentheses".into());
            }
            items.push(parse_expression(tokens, position)?);
        }
        *position += 1;
        Ok(Expression::List(items))
    } else if token == ")" {
        Err("unexpected )".into())
    } else {
        Ok(Expression::Atom(token.clone()))
    }
}

fn parse_decimal(text: &str) -> Option<Q> {
    let (whole, fraction) = text.split_once('.').unwrap_or((text, ""));
    if whole.is_empty() && fraction.is_empty() {
        return None;
    }
    let digits = format!("{whole}{fraction}");
    let numerator: BigInt = digits.parse().ok()?;
    let denominator = num_traits::pow(BigInt::from(10), fraction.len());
    Some(Q::new(numerator, denominator))
}

fn rational_value(expression: &Expression) -> Option<Q> {
    match expression {
        Expression::Atom(a) => parse_decimal(a),
        Expression::List(items) => match items.as_slice() {
            [Expression::Atom(op), x] if op == "-" => Some(-rational_value(x)?),
            [Expression::Atom(op), x, y] if op == "/" => {
                let denominator = rational_value(y)?;
                (!denominator.is_zero()).then(|| rational_value(x).map(|n| n / denominator))?
            }
            [Expression::Atom(op), x, y] if op == "-" => {
                Some(rational_value(x)? - rational_value(y)?)
            }
            _ => None,
        },
    }
}

fn parse_model(text: &str) -> Result<Vec<(String, SmtValue)>, String> {
    let tokens = tokenize(text);
    if tokens.is_empty() {
        return Ok(Vec::new());
    }
    let mut position = 0;
    let Expression::List(items) = parse_expression(&tokens, &mut position)? else {
        return Err("model is not a list".into());
    };
    let mut model = Vec::new();
    for item in items {
        // (define-fun name () Real value)
        let Expression::List(parts) = item else {
            continue;
        };
        if let [Expression::Atom(keyword), Expression::Atom(name), _, _, value] = parts.as_slice() {
            if keyword != "define-fun" {
                continue;
            }
            let value = match rational_value(value) {
                Some(q) => SmtValue::Rational(q),
                None => SmtValue::Algebraic(value.render()),
            };
            model.push((name.clone(), value));
        }
    }
    Ok(model)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_exact_rational_and_algebraic_models() {
        let output = "sat\n(\n  (define-fun a () Real\n    (/ (- 1.0) 2.0))\n  (define-fun y () Real\n    (root-obj (+ (^ y 2) (- 2)) 2))\n  (define-fun R () Real\n    1.0)\n)\n";
        let SmtVerdict::Satisfiable(model) = parse_output(output) else {
            panic!("sat expected");
        };
        assert_eq!(
            model[0],
            (
                "a".into(),
                SmtValue::Rational(Q::new((-1).into(), 2.into()))
            )
        );
        assert!(matches!(&model[1].1, SmtValue::Algebraic(text) if text.starts_with("(root-obj")));
        assert_eq!(model[2].1, SmtValue::Rational(Q::from_integer(1.into())));
        assert_eq!(
            parse_output("unsat\n(error \"no model\")\n"),
            SmtVerdict::Unsatisfiable
        );
        assert!(matches!(parse_output("unknown\n"), SmtVerdict::Unknown(_)));
        assert!(matches!(
            parse_output("(error \"x\")"),
            SmtVerdict::Error(_)
        ));
        assert_eq!(parse_decimal("12.50"), Some(Q::new(25.into(), 2.into())));
    }

    #[test]
    fn missing_solver_is_an_error_not_a_verdict() {
        let solver = SmtSolverCommand::z3("/nonexistent/solver", Duration::from_secs(1));
        let query = super::super::FormulaBuilder::new()
            .finish(["a", "y", "R", "eps"], super::super::RealFormula::True);
        assert!(matches!(
            solve_real_query(&query, &solver).verdict,
            SmtVerdict::Error(_)
        ));
    }
}
