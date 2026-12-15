//! Lean polynomial definitions and an independent read-back evaluator.
//!
//! Only the emitted expression grammar is accepted. Evaluation distinguishes
//! naturals, reals and polynomials; real division by zero is zero and natural
//! subtraction truncates.
//!
//! A left-hand factor `f(n)` is divided out inside `C`. A left-hand factor
//! that depends on `t` is written as `f(n) q(n, t)` with `f` its content in
//! `Q[n]`, and the recursive case is a quotient `(...) / q` in `ℝ[X]`. Mathlib's
//! quotient is Euclidean division, so the defining identity needs `q` to divide
//! the numerator at every index; the read-back checks that on the supplied rows.

use super::*;
use crate::vec_poly;
use num_traits::{One, Signed, ToPrimitive, Zero};

mod readback;
pub use readback::verify_lean_recurrence_output;

fn invalid(message: impl Into<String>) -> RecurrenceError {
    RecurrenceError::InvalidInput(message.into())
}

/// Check a simple Lean identifier accepted by the recurrence renderer.
/// Names are ASCII identifiers with optional trailing apostrophes, at most 60
/// characters, excluding syntax keywords and names used by the emitted subset.
/// Namespaces and quoted identifiers are not part of this output subset.
pub fn validate_lean_recurrence_name(name: &str) -> Result<(), RecurrenceError> {
    if name.is_empty()
        || name.len() > 60
        || !name.as_bytes()[0].is_ascii_alphabetic()
        || !name
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'\'')
    {
        return Err(invalid(
            "invalid Lean recurrence name: use a simple ASCII identifier of at most 60 characters",
        ));
    }
    if [
        "n",
        "X",
        "C",
        "derivative",
        "degree",
        "natDegree",
        "eval",
        "coeff",
        "Polynomial",
        "Nat",
        "Real",
    ]
    .contains(&name)
    {
        return Err(invalid(format!(
            "Lean recurrence name '{name}' clashes with a binder or an open Polynomial name"
        )));
    }
    if [
        "def",
        "example",
        "by",
        "rfl",
        "sorry",
        "open",
        "import",
        "namespace",
        "end",
        "match",
        "with",
        "let",
        "in",
        "where",
        "if",
        "then",
        "else",
        "fun",
        "theorem",
        "abbrev",
        "noncomputable",
        "termination_by",
        "decreasing_by",
        "have",
        "show",
        "at",
        "from",
        "do",
        "calc",
        "Type",
        "Prop",
        "Sort",
        "this",
        "forall",
        "exists",
        "instance",
        "structure",
        "inductive",
        "class",
        "axiom",
        "constant",
        "constants",
        "opaque",
        "private",
        "protected",
        "public",
        "export",
        "attribute",
        "deriving",
        "variable",
        "variables",
        "universe",
        "universes",
        "section",
        "set_option",
        "syntax",
        "macro",
        "macro_rules",
        "elab",
        "elab_rules",
        "notation",
        "infix",
        "infixl",
        "infixr",
        "prefix",
        "postfix",
        "scoped",
        "local",
        "mutual",
        "return",
        "for",
        "while",
        "repeat",
        "unless",
        "try",
        "catch",
        "finally",
        "break",
        "continue",
        "partial",
        "unsafe",
        "initialize",
        "builtin_initialize",
        "as",
        "renaming",
        "hiding",
        "include",
        "omit",
        "extends",
        "using",
        "and",
        "or",
        "of",
        "nomatch",
        "sorryAx",
        "admit",
    ]
    .contains(&name)
    {
        return Err(invalid(format!(
            "Lean recurrence name '{name}' is a keyword or reserved word"
        )));
    }
    Ok(())
}

fn integer(value: &BigInt) -> String {
    let text = value.to_string();
    if text.len() <= 60 {
        return text;
    }
    let base = BigInt::from(10u8).pow(30);
    format!(
        "({} * 10 ^ 30 + {})",
        integer(&(value / &base)),
        integer(&(value % base))
    )
}

fn real_rational(value: &BigRational) -> String {
    if value.denom().is_one() {
        integer(value.numer())
    } else {
        format!("{} / {}", integer(value.numer()), integer(value.denom()))
    }
}

#[derive(Clone)]
struct SignedProduct {
    negative: bool,
    factors: Vec<String>,
}

fn product_text(product: &SignedProduct) -> String {
    product.factors.join(" * ")
}

fn sum_text(terms: &[SignedProduct]) -> String {
    let mut text = String::new();
    for term in terms {
        text.push_str(match (text.is_empty(), term.negative) {
            (true, false) => "",
            (true, true) => "-",
            (false, false) => " + ",
            (false, true) => " - ",
        });
        text.push_str(&product_text(term));
    }
    if text.is_empty() {
        "0".into()
    } else {
        text
    }
}

fn index_polynomial(coefficients: &[BigRational]) -> String {
    let terms: Vec<_> = coefficients
        .iter()
        .enumerate()
        .filter(|(_, c)| !c.is_zero())
        .map(|(i, c)| {
            let magnitude = c.abs();
            let mut factors = Vec::new();
            if i == 0 || !magnitude.is_one() {
                factors.push(real_rational(&magnitude));
            }
            if i > 0 {
                factors.push(if i == 1 {
                    "(n : ℝ)".into()
                } else {
                    format!("(n : ℝ) ^ {i}")
                });
            }
            SignedProduct {
                negative: c.is_negative(),
                factors,
            }
        })
        .collect();
    sum_text(&terms)
}

fn row_products(row: &[BigRational]) -> Vec<SignedProduct> {
    row.iter()
        .enumerate()
        .filter(|(_, c)| !c.is_zero())
        .map(|(j, c)| {
            let magnitude = c.abs();
            let mut factors = Vec::new();
            if j == 0 || !magnitude.is_one() {
                factors.push(if magnitude.denom().is_one() {
                    integer(magnitude.numer())
                } else {
                    format!("C ({})", real_rational(&magnitude))
                });
            }
            if j > 0 {
                factors.push(if j == 1 {
                    "X".into()
                } else {
                    format!("X ^ {j}")
                });
            }
            SignedProduct {
                negative: c.is_negative(),
                factors,
            }
        })
        .collect()
}

fn grouped_sum(text: String) -> String {
    if text.contains(" + ") || text.contains(" - ") {
        format!("({text})")
    } else {
        text
    }
}

fn coefficient_products(coefficient: &BivarPoly, leader: &[BigRational]) -> Vec<SignedProduct> {
    let mut terms = Vec::new();
    for j in 0..coefficient.variable_width() {
        let column: Vec<_> = coefficient
            .coeffs
            .iter()
            .map(|r| r.get(j).cloned().unwrap_or_else(BigRational::zero))
            .collect();
        if column.iter().all(Zero::is_zero) {
            continue;
        }
        let numerator = crate::Polynomial::new(column);
        let denominator = crate::Polynomial::new(leader.to_vec());
        let common = numerator.gcd(&denominator);
        let numerator = numerator.div_rem(&common).0;
        let denominator = denominator.div_rem(&common).0;
        let mut column = numerator.coeffs().to_vec();
        let leader = denominator.coeffs();
        let constant_leader = leader.iter().skip(1).all(Zero::is_zero);
        if constant_leader {
            for c in &mut column {
                *c /= &leader[0];
            }
        }
        let negative = column
            .iter()
            .find(|c| !c.is_zero())
            .is_some_and(Signed::is_negative);
        if negative {
            for c in &mut column {
                *c = -c.clone();
            }
        }
        let constant = column.iter().skip(1).all(Zero::is_zero);
        let scalar = if constant_leader && constant {
            if column[0].denom().is_one() {
                integer(column[0].numer())
            } else {
                format!("C ({})", real_rational(&column[0]))
            }
        } else if constant_leader {
            format!("C ({})", index_polynomial(&column))
        } else {
            format!(
                "C ({} / {})",
                grouped_sum(index_polynomial(&column)),
                grouped_sum(index_polynomial(leader))
            )
        };
        let mut factors = Vec::new();
        if j == 0 || scalar != "1" {
            factors.push(scalar);
        }
        if j > 0 {
            factors.push(if j == 1 {
                "X".into()
            } else {
                format!("X ^ {j}")
            });
        }
        terms.push(SignedProduct { negative, factors });
    }
    terms
}

fn append_recurrence_products(
    output: &mut Vec<SignedProduct>,
    mut coefficients: Vec<SignedProduct>,
    sign: Option<String>,
    reference: String,
) {
    if coefficients.is_empty() {
        return;
    }
    // Keep a short polynomial coefficient together; distribute a longer one
    // before wrapping any long parenthesized factors below.
    let negative = coefficients[0].negative;
    let mut positive = coefficients.clone();
    if negative {
        for term in &mut positive {
            term.negative = !term.negative;
        }
    }
    let grouped = sum_text(&positive);
    if coefficients.len() > 1 && grouped.chars().count() <= 78 {
        coefficients = vec![SignedProduct {
            negative,
            factors: vec![format!("({grouped})")],
        }];
    }
    for mut coefficient in coefficients {
        if coefficient.factors == ["1"] {
            coefficient.factors.clear();
        }
        if let Some(sign) = &sign {
            coefficient.factors.insert(0, sign.clone());
        }
        coefficient.factors.push(reference.clone());
        output.push(coefficient);
    }
}

/// The factors `f(n)` and `q(n, t)` of a nonzero left-hand factor: `f` is its
/// content in `Q[n]`, and `q` is the remaining factor, monic in `t` when it is
/// free of `n`. `q` is `None` when the left-hand factor is free of `t`.
fn split_left_hand_factor(leader: &BivarPoly) -> (Vec<BigRational>, Option<BivarPoly>) {
    let columns: Vec<_> = (0..leader.variable_width())
        .map(|j| {
            crate::Polynomial::new(
                leader
                    .coeffs
                    .iter()
                    .map(|row| row.get(j).cloned().unwrap_or_else(BigRational::zero))
                    .collect(),
            )
        })
        .collect();
    if columns.iter().skip(1).all(|column| column.is_zero()) {
        return (columns[0].coeffs().to_vec(), None);
    }
    let content = columns
        .iter()
        .fold(crate::Polynomial::zero(), |gcd, column| gcd.gcd(column));
    let mut content = content.coeffs().to_vec();
    let mut quotients: Vec<Vec<BigRational>> = columns
        .iter()
        .map(|column| {
            column
                .div_rem(&crate::Polynomial::new(content.clone()))
                .0
                .coeffs()
                .to_vec()
        })
        .collect();
    if quotients.iter().all(|quotient| quotient.len() <= 1) {
        let leading = quotients
            .iter()
            .rev()
            .find_map(|quotient| quotient.first())
            .expect("nonzero left-hand factor")
            .clone();
        for c in quotients.iter_mut().flatten() {
            *c /= &leading;
        }
        for c in &mut content {
            *c *= &leading;
        }
    }
    let rows = quotients.iter().map(Vec::len).max().unwrap_or(0);
    let factor = BivarPoly::from_coefficients_normalized(
        (0..rows)
            .map(|i| {
                quotients
                    .iter()
                    .map(|quotient| quotient.get(i).cloned().unwrap_or_else(BigRational::zero))
                    .collect()
            })
            .collect(),
    );
    (content, Some(factor))
}

// Keep casts and powers intact; break only at infix operators inside a factor.
fn wrap_factor(text: &str, reserve: usize) -> Result<Vec<String>, RecurrenceError> {
    let mut lines = Vec::new();
    let mut remaining = text.to_string();
    let mut inherited_depth = 0usize;
    while remaining.chars().count() + reserve > 100 {
        let mut depth = inherited_depth;
        let mut split = None;
        for (index, character) in remaining.char_indices() {
            match character {
                '(' => depth += 1,
                ')' => depth = depth.saturating_sub(1),
                '+' | '-' | '/'
                    if depth > 0
                        && index > 0
                        && remaining[..index].chars().count() <= 100
                        && remaining.as_bytes()[index - 1] == b' '
                        && remaining.as_bytes().get(index + 1) == Some(&b' ') =>
                {
                    split = Some((index, depth));
                }
                _ => {}
            }
        }
        let Some((index, depth)) = split else {
            return Err(invalid("Lean atom exceeds the 100-column output subset"));
        };
        inherited_depth = depth;
        lines.push(remaining[..index].trim_end().to_string());
        remaining = format!("          {}", &remaining[index..]);
    }
    lines.push(remaining);
    Ok(lines)
}

fn render_line(
    prefix: &str,
    terms: &[SignedProduct],
    suffix: &str,
) -> Result<String, RecurrenceError> {
    let zero = [SignedProduct {
        negative: false,
        factors: vec!["0".into()],
    }];
    let terms = if terms.is_empty() { &zero[..] } else { terms };
    let mut lines = Vec::new();
    let mut current = prefix.to_string();
    for (term_index, term) in terms.iter().enumerate() {
        let sign = match (term_index == 0, term.negative) {
            (true, false) => "",
            (true, true) => "-",
            (false, false) => " + ",
            (false, true) => " - ",
        };
        let final_term = term_index + 1 == terms.len();
        let whole_length = current.chars().count()
            + sign.len()
            + product_text(term).chars().count()
            + if final_term {
                suffix.chars().count()
            } else {
                0
            };
        if term_index > 0 && whole_length > 100 {
            lines.push(current);
            current = format!("      {} ", if term.negative { "-" } else { "+" });
        } else {
            current.push_str(sign);
        }
        for (factor_index, factor) in term.factors.iter().enumerate() {
            let separator = if factor_index == 0 { "" } else { " * " };
            let final_factor = final_term && factor_index + 1 == term.factors.len();
            let reserve = if final_factor {
                suffix.chars().count()
            } else {
                0
            };
            if current.chars().count() + separator.len() + factor.chars().count() + reserve > 100 {
                if factor_index == 0 {
                    current.push_str(factor);
                } else {
                    lines.push(current);
                    current = format!("      * {factor}");
                }
            } else {
                current.push_str(separator);
                current.push_str(factor);
            }
            let mut wrapped = wrap_factor(&current, reserve)?;
            current = wrapped.pop().expect("wrapped factor has a final line");
            lines.extend(wrapped);
        }
    }
    current.push_str(suffix);
    lines.push(current);
    Ok(lines.join("\n"))
}

/// Original input and indexing for exporting one fitted recurrence or a menu.
/// The optional exact theorem observations are computed once for the whole input.
pub struct LeanRecurrenceExport<'a> {
    rows: &'a [Vec<BigRational>],
    first_index: usize,
    skip_prefix: usize,
    theorems: Option<LeanRowTheorems>,
}

impl<'a> LeanRecurrenceExport<'a> {
    /// Label the input starting at `first_index`, restoring `skip_prefix` skipped rows.
    pub fn new(
        rows: &'a [Vec<BigRational>],
        first_index: usize,
        skip_prefix: usize,
        include_theorems: bool,
    ) -> Self {
        Self {
            rows,
            first_index,
            skip_prefix,
            theorems: include_theorems.then(|| LeanRowTheorems::from_rows(rows)),
        }
    }

    /// The observed start of the real-rooted suffix in the exported coordinates.
    pub fn real_rooted_from_index(&self) -> Option<usize> {
        self.theorems
            .and_then(|t| self.first_index.checked_add(t.splits_from))
    }
}

#[derive(Clone, Copy)]
struct LeanRowTheorems {
    splits_from: usize,
    last_zero: Option<usize>,
}

impl LeanRowTheorems {
    /// Inspect all input rows, including any prefix skipped during fitting.
    fn from_rows(rows: &[Vec<BigRational>]) -> Self {
        let splits_from = rows
            .iter()
            .rposition(|row| {
                !crate::is_real_rooted_bigint_coeffs(&vec_poly::clear_denominators(row))
            })
            .map_or(0, |i| i + 1);
        Self {
            splits_from,
            last_zero: rows.iter().rposition(|row| vec_poly::is_zero(row)),
        }
    }

    fn statements(&self, name: &str, first: usize) -> Result<String, RecurrenceError> {
        let from = first
            .checked_add(self.splits_from)
            .ok_or_else(|| invalid("Lean theorem index overflow"))?;
        let statement = |suffix: &str, bounded: bool, conclusion: String| {
            let binder = if name == "h" { "h₁" } else { "h" };
            let bound = if bounded {
                format!(" ({binder} : {from} ≤ n)")
            } else {
                String::new()
            };
            let head = format!("theorem {name}_{suffix}");
            let binders = format!("(n : ℕ){bound} :");
            let header = if head.chars().count() + binders.chars().count() < 100 {
                format!("{head} {binders}")
            } else {
                format!("{head}\n    {binders}")
            };
            let body = format!("{conclusion} := by");
            let separator = if header.chars().count() + body.chars().count() < 100 {
                " "
            } else {
                "\n    "
            };
            format!("{header}{separator}{body}\n  sorry")
        };
        let mut text = statement("splits", self.splits_from > 0, format!("({name} n).Splits"));
        if self.last_zero.is_none_or(|i| i < self.splits_from) {
            text.push('\n');
            text.push_str(&statement(
                "ne_zero",
                self.last_zero.is_some(),
                format!("{name} n ≠ 0"),
            ));
        }
        Ok(text)
    }
}

impl RecurrenceJson {
    /// Emit a Lean `ℕ → ℝ[X]` definition and `B + 2` expanded examples.
    ///
    /// `rows` contains every supplied row, starting at this record's
    /// `first_index`; Lean renumbers these from zero. Seed count B must already
    /// have been selected with [`Self::with_checked_presentation`]. The rule is
    /// shifted in every coefficient and alternating sign. A leader `f(n)`
    /// divides reals inside `C`. A leader `f(n) q(n, t)` also divides the
    /// recursive case by `q` in `ℝ[X]` (Euclidean division, exact on every
    /// supplied row). Leaders that vanish identically in `t` at or beyond the
    /// recursive boundary are rejected. The emitted text is parsed
    /// back and all supplied rows and examples are checked exactly, with Lean's
    /// totalized real division and natural arithmetic. This safeguard is finite
    /// evaluation, not Lean elaboration or a proof of an all-index identity.
    pub fn to_lean(
        &self,
        name: &str,
        rows: &[Vec<BigRational>],
    ) -> Result<String, RecurrenceError> {
        self.render_lean(name, &LeanRecurrenceExport::new(rows, 0, 0, false))
    }

    fn render_lean(
        &self,
        name: &str,
        export: &LeanRecurrenceExport<'_>,
    ) -> Result<String, RecurrenceError> {
        let LeanRecurrenceExport {
            rows,
            first_index,
            skip_prefix,
            theorems,
        } = *export;
        validate_lean_recurrence_name(name)?;
        let prefix = rows
            .get(..skip_prefix)
            .ok_or_else(|| invalid("missing skipped Lean rows"))?;
        let retained_start = first_index
            .checked_add(skip_prefix)
            .ok_or_else(|| invalid("Lean index overflow"))?;
        let (rule, first, seeds) = self.to_recurrence_parts()?;
        if let Some(reason) = self.presentation.as_ref().and_then(|p| p.reason.as_ref()) {
            return Err(invalid(reason.clone()));
        }
        let shift = i64::try_from(first).map_err(|_| invalid("Lean index shift exceeds i64"))?;
        let retained_shift =
            i64::try_from(retained_start).map_err(|_| invalid("Lean index exceeds i64"))?;
        let rule = rule
            .shift_index(shift - retained_shift)
            .normalized_presentation()?;
        let base = retained_start
            .checked_add(seeds.len())
            .ok_or_else(|| invalid("Lean base index overflow"))?;
        if seeds.len() < rule.max_offset() {
            return Err(invalid("not enough Lean base cases"));
        }
        let one = BivarPoly {
            coeffs: vec![vec![BigRational::one()]],
        };
        let leader = rule.denominator.as_ref().unwrap_or(&one);
        if rule
            .left_hand_nonnegative_integer_zeros()?
            .iter()
            .any(|n| n >= &BigInt::from(base))
        {
            return Err(invalid(
                "Lean output unavailable: left-hand factor vanishes at or beyond B",
            ));
        }
        if rule.terms.iter().any(|term| term.offset == 0) {
            return Err(invalid(
                "Lean output requires strictly earlier recursive references",
            ));
        }
        let examples_count = seeds
            .len()
            .checked_add(2)
            .ok_or_else(|| invalid("Lean base count overflow"))?;
        let examples = rule
            .generate_rows_rational(&seeds, retained_start, examples_count)
            .map_err(|e| invalid(e.to_string()))?;
        let base_shift = i64::try_from(base).map_err(|_| invalid("Lean base count exceeds i64"))?;
        // Do not shift alternating signs here; they are emitted explicitly at n+B.
        let (denominator, divisor) = split_left_hand_factor(&leader.shift_index(base_shift));
        let mut summands = Vec::new();
        for term in &rule.terms {
            let offset = base - term.offset;
            let mut reference = if offset == 0 {
                format!("{name} n")
            } else {
                format!("{name} (n + {offset})")
            };
            for _ in 0..term.deriv_order {
                reference = format!("({reference}).derivative");
            }
            let coefficients =
                coefficient_products(&term.coeff.shift_index(base_shift), &denominator);
            let sign = (term.sign == RecurrenceSign::AlternatingN)
                .then(|| format!("C ((-1 : ℝ) ^ (n + {base}))"));
            append_recurrence_products(&mut summands, coefficients, sign, reference);
        }
        if let Some(forcing) = &rule.inhomogeneous {
            summands.extend(coefficient_products(
                &forcing.shift_index(base_shift),
                &denominator,
            ));
        }
        let mut lines = vec![
            "-- Requires Mathlib.".into(),
            "noncomputable section".into(),
            "open Polynomial".into(),
            "-- Finite fit: validity for all indices is unproved.".into(),
        ];
        if divisor.is_some() {
            lines.push(
                "-- `/` is division in ℝ[X], checked to be exact on the input rows only.".into(),
            );
        }
        lines.push(format!("def {name} : ℕ → ℝ[X]"));
        for (offset, row) in prefix.iter().chain(&seeds).enumerate() {
            let k = first_index + offset;
            lines.push(render_line(
                &format!("  | {k} => "),
                &row_products(row),
                "",
            )?);
        }
        let case = format!("  | n + {base} => ");
        if let Some(divisor) = divisor {
            let divisor = coefficient_products(&divisor, &[BigRational::one()]);
            lines.push(render_line(&format!("{case}("), &summands, ")")?);
            lines.push(render_line("      / (", &divisor, ")")?);
        } else {
            lines.push(render_line(&case, &summands, "")?);
        }
        if first_index > 0 {
            lines.push("  | _ => 1".into());
        }
        lines.push(String::new());
        for (offset, row) in prefix.iter().chain(&examples).enumerate() {
            let k = first_index
                .checked_add(offset)
                .ok_or_else(|| invalid("Lean example index overflow"))?;
            lines.push(render_line(
                &format!("example : {name} {k} = "),
                &row_products(row),
                " := by",
            )?);
            lines.push(if k < base { "  rfl" } else { "  sorry" }.into());
        }
        lines.push(String::new());
        if let Some(theorems) = theorems {
            lines.push(theorems.statements(name, first_index)?);
            lines.push(String::new());
        }
        lines.push("end".into());
        let text = lines.join("\n");
        readback::verify_indexed(&text, name, rows, first_index, theorems)?;
        Ok(text)
    }

    /// Attach checked Lean output, or a reason for refusing it. The original
    /// fitted recurrence and every other presentation remain available.
    pub fn with_lean(self, name: &str, rows: &[Vec<BigRational>]) -> Self {
        self.with_indexed_lean(name, &LeanRecurrenceExport::new(rows, 0, 0, false))
    }

    /// Export the full input, labelling its first row `first_index` and restoring
    /// the `skip_prefix` rows preceding this fitted record. Below a positive
    /// first index the Lean function takes the constant value one.
    pub fn with_indexed_lean(mut self, name: &str, export: &LeanRecurrenceExport<'_>) -> Self {
        self.real_rooted_from_index = export.real_rooted_from_index();
        match self.render_lean(name, export) {
            Ok(text) => {
                self.lean = Some(text);
                self.lean_reason = None;
            }
            Err(error) => {
                self.lean = None;
                self.lean_reason = Some(error.to_string());
            }
        }
        self
    }
}

#[cfg(test)]
mod wrapping_tests {
    use super::*;

    #[test]
    fn readback_checks_labelled_prefix_and_theorem_bounds() {
        let q = |n: i64| BigRational::from_integer(n.into());
        let rows = vec![vec![q(1), q(0), q(1)], vec![q(3)], vec![q(6)], vec![q(12)]];
        let record: RecurrenceJson = serde_json::from_value(serde_json::json!({
            "schema": "polytool.recurrence.v1", "first_index": 1, "initial_polynomials": [["3"]],
            "recurrence": {"terms": [{"offset": 1, "deriv_order": 0, "sign": "none",
                                      "coeff": {"coeffs": [["2"]]}}]}
        }))
        .unwrap();
        let export = LeanRecurrenceExport::new(&rows, 7, 1, true);
        let lean = record.with_indexed_lean("F", &export).lean.unwrap();
        verify_lean_recurrence_output(&lean, "F", &rows).unwrap();
        for (original, changed) in [
            ("| 7 => 1 + X ^ 2", "| 7 => 1 + X"),
            ("8 ≤ n", "7 ≤ n"),
            ("| _ => 1", "| _ => 0"),
            ("F (n + 8)", "F (n + 7)"),
        ] {
            let altered = lean.replace(original, changed);
            assert_ne!(altered, lean);
            assert!(verify_lean_recurrence_output(&altered, "F", &rows).is_err());
        }
    }

    #[test]
    fn long_parenthesized_factors_wrap_at_internal_operators() {
        let factor = "C ((150 + 110 * (n : ℝ) + 26 * (n : ℝ) ^ 2 + 2 * (n : ℝ) ^ 3) / (54 + 27 * (n : ℝ) + 3 * (n : ℝ) ^ 2))";
        let terms = [SignedProduct {
            negative: false,
            factors: vec![factor.into(), "Rows n".into()],
        }];
        let wrapped = render_line("  | n + 1 => ", &terms, "").unwrap();
        assert!(wrapped.lines().all(|line| line.chars().count() <= 100));
        assert!(wrapped
            .lines()
            .any(|line| line.starts_with("          +") || line.starts_with("          /")));
        assert!(wrap_factor(&"9".repeat(101), 0).is_err());
        // Multiple continuations retain the enclosing parenthesis depth.
        let text = format!("C ({} - 1)", vec!["123456789 * (n : ℝ)"; 20].join(" + "));
        assert!(wrap_factor(&text, 0).unwrap().len() > 3);
    }
}
