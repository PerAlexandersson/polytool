//! Plain-text and LaTeX formatting of bivariate coefficients and recurrences,
//! plus exact rational coefficient formatting and parsing.

use super::*;
use num_traits::One;
use num_traits::Zero;
use std::fmt;

/// Format an exact rational coefficient as an integer or `num/den` string.
pub fn format_rational_coeff(r: &BigRational) -> String {
    if r.denom().is_one() {
        r.numer().to_string()
    } else {
        format!("{}/{}", r.numer(), r.denom())
    }
}

/// Encode ascending coefficients without trailing zeros. Zero is `[]`.
pub fn encode_rational_polynomial_empty_zero(p: &[BigRational]) -> Vec<String> {
    crate::vec_poly::stripped_coefficients(p)
        .iter()
        .map(format_rational_coeff)
        .collect()
}

/// Encode ascending coefficients without trailing zeros. Zero is `["0"]`.
pub fn encode_rational_polynomial_explicit_zero(p: &[BigRational]) -> Vec<String> {
    let mut encoded = encode_rational_polynomial_empty_zero(p);
    if encoded.is_empty() {
        encoded.push("0".into());
    }
    encoded
}

/// Decode rational coefficients, preserving the input length, including empty rows.
pub fn decode_rational_polynomial(p: &[String]) -> Result<Vec<BigRational>, RecurrenceError> {
    p.iter()
        .map(|value| parse_rational_coeff(value).map_err(Into::into))
        .collect()
}

/// Parse an exact rational coefficient from an integer or `num/den` string.
pub fn parse_rational_coeff(input: &str) -> Result<BigRational, ParseRationalError> {
    let token = input.trim();
    if token.is_empty() {
        return Err(ParseRationalError::Empty);
    }
    if let Some((num, den)) = token.split_once('/') {
        let numerator =
            num.trim()
                .parse::<BigInt>()
                .map_err(|e| ParseRationalError::InvalidNumerator {
                    text: num.trim().to_string(),
                    message: e.to_string(),
                })?;
        let denominator =
            den.trim()
                .parse::<BigInt>()
                .map_err(|e| ParseRationalError::InvalidDenominator {
                    text: den.trim().to_string(),
                    message: e.to_string(),
                })?;
        if denominator.is_zero() {
            return Err(ParseRationalError::ZeroDenominator {
                token: token.to_string(),
            });
        }
        Ok(BigRational::new(numerator, denominator))
    } else {
        let integer = token
            .parse::<BigInt>()
            .map_err(|e| ParseRationalError::InvalidInteger {
                token: token.to_string(),
                message: e.to_string(),
            })?;
        Ok(BigRational::from_integer(integer))
    }
}

fn fmt_monomial(c: &BigRational, n_pow: usize, t_pow: usize) -> String {
    let var = match (n_pow, t_pow) {
        (0, 0) => return format_rational_coeff(c),
        (1, 0) => "n".into(),
        (i, 0) => format!("n^{i}"),
        (0, 1) => "t".into(),
        (0, j) => format!("t^{j}"),
        (1, 1) => "nt".into(),
        (i, 1) => format!("n^{i}t"),
        (1, j) => format!("nt^{j}"),
        (i, j) => format!("n^{i}t^{j}"),
    };

    if c.is_one() {
        var
    } else if *c == BigRational::from(BigInt::from(-1)) {
        format!("-{var}")
    } else {
        format!("{}{var}", format_rational_coeff(c))
    }
}

impl fmt::Display for BivarPoly {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut terms: Vec<String> = Vec::new();
        // Iterate j (t-power) first, then i (n-power), for natural ordering.
        let width = self.variable_width();
        if width == 0 {
            return write!(f, "0");
        }
        let max_j = width - 1;
        let max_i = self.coeffs.len().saturating_sub(1);
        for j in 0..=max_j {
            for i in 0..=max_i {
                let Some(c) = self.coefficient(i, j) else {
                    continue;
                };
                if c.is_zero() {
                    continue;
                }
                terms.push(fmt_monomial(c, i, j));
            }
        }

        if terms.is_empty() {
            return write!(f, "0");
        }

        let mut result = terms[0].clone();
        for t in &terms[1..] {
            if let Some(rest) = t.strip_prefix('-') {
                result.push_str(" - ");
                result.push_str(rest);
            } else {
                result.push_str(" + ");
                result.push_str(t);
            }
        }
        write!(f, "{result}")
    }
}

fn fmt_rational_latex(r: &BigRational) -> String {
    if r.denom() == &BigInt::one() {
        format!("{}", r.numer())
    } else if r < &BigRational::zero() {
        format!("-\\frac{{{}}}{{{}}}", -r.numer(), r.denom())
    } else {
        format!("\\frac{{{}}}{{{}}}", r.numer(), r.denom())
    }
}

fn fmt_monomial_latex(c: &BigRational, n_pow: usize, t_pow: usize) -> String {
    let var = match (n_pow, t_pow) {
        (0, 0) => return fmt_rational_latex(c),
        (1, 0) => "n".into(),
        (i, 0) => format!("n^{{{i}}}"),
        (0, 1) => "t".into(),
        (0, j) => format!("t^{{{j}}}"),
        (1, 1) => "nt".into(),
        (i, 1) => format!("n^{{{i}}}t"),
        (1, j) => format!("nt^{{{j}}}"),
        (i, j) => format!("n^{{{i}}}t^{{{j}}}"),
    };

    if c.is_one() {
        var
    } else if *c == BigRational::from(BigInt::from(-1)) {
        format!("-{var}")
    } else {
        format!("{}{var}", fmt_rational_latex(c))
    }
}

impl BivarPoly {
    /// Format as an expanded LaTeX expression, in ascending powers of `t`
    /// and descending powers of `n` within each coefficient.
    pub fn to_latex(&self) -> String {
        let mut terms: Vec<String> = Vec::new();
        let width = self.variable_width();
        if width == 0 {
            return "0".into();
        }
        let max_j = width - 1;
        let max_i = self.coeffs.len().saturating_sub(1);
        for j in 0..=max_j {
            for i in (0..=max_i).rev() {
                let Some(c) = self.coefficient(i, j) else {
                    continue;
                };
                if c.is_zero() {
                    continue;
                }
                terms.push(fmt_monomial_latex(c, i, j));
            }
        }
        if terms.is_empty() {
            return "0".into();
        }
        let mut result = terms[0].clone();
        for t in &terms[1..] {
            if let Some(rest) = t.strip_prefix('-') {
                result.push_str(" - ");
                result.push_str(rest);
            } else {
                result.push_str(" + ");
                result.push_str(t);
            }
        }
        result
    }
}

fn fmt_poly_ref_latex(offset: usize, deriv_order: usize) -> String {
    let sub = if offset == 0 {
        "n".into()
    } else {
        format!("n-{offset}")
    };
    match deriv_order {
        0 => format!("P_{{{sub}}}"),
        1 => format!("P_{{{sub}}}'"),
        2 => format!("P_{{{sub}}}''"),
        d => format!("P_{{{sub}}}^{{({d})}}"),
    }
}

pub(super) fn fmt_poly_ref_latex_with_sign(
    sign: RecurrenceSign,
    offset: usize,
    deriv_order: usize,
) -> String {
    let pref = fmt_poly_ref_latex(offset, deriv_order);
    match sign {
        RecurrenceSign::None => pref,
        RecurrenceSign::AlternatingN => format!("(-1)^n {pref}"),
    }
}

fn fmt_poly_ref(offset: usize, deriv_order: usize) -> String {
    let sub = if offset == 0 {
        "n".into()
    } else {
        format!("n-{offset}")
    };
    match deriv_order {
        0 => format!("P({sub})"),
        1 => format!("P'({sub})"),
        d => format!("P^({d})({sub})"),
    }
}

fn fmt_poly_ref_with_sign(sign: RecurrenceSign, offset: usize, deriv_order: usize) -> String {
    let pref = fmt_poly_ref(offset, deriv_order);
    match sign {
        RecurrenceSign::None => pref,
        RecurrenceSign::AlternatingN => format!("(-1)^n {pref}"),
    }
}

impl fmt::Display for Recurrence {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        // LHS
        if let Some(ref denom) = self.denominator {
            let scalar = denom.coeffs.iter().enumerate().all(|(i, row)| {
                row.iter()
                    .enumerate()
                    .all(|(j, coefficient)| (i == 0 && j == 0) || coefficient.is_zero())
            });
            if scalar {
                write!(f, "{denom} ")?;
            } else {
                write!(f, "({denom}) ")?;
            }
        }
        write!(f, "P(n) = ")?;

        let mut first = true;
        for term in &self.terms {
            let cs = format!("{}", term.coeff);
            let pref = fmt_poly_ref_with_sign(term.sign, term.offset, term.deriv_order);

            if first {
                first = false;
                if cs == "1" {
                    write!(f, "{pref}")?;
                } else if cs == "-1" {
                    write!(f, "-{pref}")?;
                } else if term.coeff.num_terms() > 1 {
                    write!(f, "({cs}) {pref}")?;
                } else {
                    write!(f, "{cs} {pref}")?;
                }
            } else {
                // Determine sign for nice formatting.
                if cs.starts_with('-') && term.coeff.is_monomial() {
                    // Single negative term: pull out the minus sign.
                    let pos = &cs[1..];
                    if pos == "1" {
                        write!(f, " - {pref}")?;
                    } else {
                        write!(f, " - {pos} {pref}")?;
                    }
                } else if term.coeff.num_terms() > 1 {
                    write!(f, " + ({cs}) {pref}")?;
                } else if cs == "1" {
                    write!(f, " + {pref}")?;
                } else {
                    write!(f, " + {cs} {pref}")?;
                }
            }
        }

        if let Some(ref inh) = self.inhomogeneous {
            if !first {
                write!(f, " + ")?;
            }
            write!(f, "{inh}")?;
        }

        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::recurrence::test_support::*;

    #[test]
    fn ragged_bivariate_polynomials_format_without_loss_or_panics() {
        let wider_later_row = BivarPoly {
            coeffs: vec![vec![br(1, 1)], vec![br(0, 1), br(1, 1)]],
        };
        assert_eq!(wider_later_row.to_string(), "1 + nt");
        assert_eq!(wider_later_row.to_latex(), "1 + nt");
        assert_eq!(wider_later_row.to_mathematica_code(), "1 + n*t");

        let shorter_later_row = BivarPoly {
            coeffs: vec![vec![br(1, 1), br(2, 1)], vec![br(3, 1)]],
        };
        assert_eq!(shorter_later_row.to_string(), "1 + 3n + 2t");

        let empty = BivarPoly { coeffs: vec![] };
        assert!(empty.is_zero());
        assert!(!empty.is_one());
        assert_eq!(empty.to_string(), "0");
        assert_eq!(empty.to_mathematica_code(), "0");
    }
}

#[cfg(test)]
mod polynomial_codec_tests {
    use super::*;

    #[test]
    fn coefficient_text_and_zero_encodings() {
        let large = BigInt::from(1u8) << 100;
        let values = [
            BigRational::zero(),
            BigRational::from_integer((-1).into()),
            BigRational::new((-7).into(), 3.into()),
            BigRational::new(large, 3.into()),
        ];
        for value in &values {
            assert_eq!(format_rational_coeff(value), value.to_string());
        }
        let mut padded = values.to_vec();
        padded.push(BigRational::zero());
        let encoded = encode_rational_polynomial_empty_zero(&padded);
        assert_eq!(encoded, encode_rational_polynomial_explicit_zero(&values));
        assert_eq!(decode_rational_polynomial(&encoded).unwrap(), values);
        assert!(encode_rational_polynomial_empty_zero(&[BigRational::zero()]).is_empty());
        assert_eq!(encode_rational_polynomial_explicit_zero(&[]), ["0"]);
        assert_eq!(
            decode_rational_polynomial(&["0".into(), "0".into()])
                .unwrap()
                .len(),
            2
        );
    }
}
