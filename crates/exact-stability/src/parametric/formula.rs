//! Quantifier-free real formulas over shared integer polynomials.
//!
//! A [`RealQuery`] is an existential question: do real values of its variables
//! satisfy its formula? Atoms compare one polynomial from a shared table with
//! zero. The builder normalizes atoms (positive content removed, leading
//! coefficient made positive with the comparison flipped) and folds constant
//! atoms, so equal conditions share one table entry.

use super::polynomial::{SparseIntegerPolynomial as P, MAXIMUM_VARIABLES};
use crate::BigRational as Q;
use num_traits::Signed;
use std::collections::HashMap;
use std::fmt::Write as _;

/// Comparison of a polynomial with zero.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum SignCondition {
    /// `p > 0`.
    Positive,
    /// `p < 0`.
    Negative,
    /// `p = 0`.
    Zero,
    /// `p ≠ 0`.
    NonZero,
    /// `p ≥ 0`.
    NonNegative,
    /// `p ≤ 0`.
    NonPositive,
}

impl SignCondition {
    /// Whether a sign (`-1`, `0`, `1`) satisfies the condition.
    pub fn holds_for(self, sign: i8) -> bool {
        match self {
            Self::Positive => sign > 0,
            Self::Negative => sign < 0,
            Self::Zero => sign == 0,
            Self::NonZero => sign != 0,
            Self::NonNegative => sign >= 0,
            Self::NonPositive => sign <= 0,
        }
    }

    /// The condition on `-p` equivalent to this condition on `p`.
    pub fn for_negated(self) -> Self {
        match self {
            Self::Positive => Self::Negative,
            Self::Negative => Self::Positive,
            Self::NonNegative => Self::NonPositive,
            Self::NonPositive => Self::NonNegative,
            other => other,
        }
    }

    fn smtlib(self, term: &str) -> String {
        match self {
            Self::Positive => format!("(> {term} 0)"),
            Self::Negative => format!("(< {term} 0)"),
            Self::Zero => format!("(= {term} 0)"),
            Self::NonZero => format!("(not (= {term} 0))"),
            Self::NonNegative => format!("(>= {term} 0)"),
            Self::NonPositive => format!("(<= {term} 0)"),
        }
    }
}

/// A quantifier-free formula; atoms index the query's polynomial table.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum RealFormula {
    /// Always true.
    True,
    /// Always false.
    False,
    /// `polynomials[polynomial] ⋈ 0`.
    Atom {
        /// Index into [`RealQuery::polynomials`].
        polynomial: usize,
        /// Comparison with zero.
        condition: SignCondition,
    },
    /// Conjunction (never empty after building).
    And(Vec<RealFormula>),
    /// Disjunction (never empty after building).
    Or(Vec<RealFormula>),
}

impl RealFormula {
    /// Number of nodes, counting shared subtrees once per occurrence.
    pub fn node_count(&self) -> usize {
        match self {
            Self::And(children) | Self::Or(children) => {
                1 + children.iter().map(Self::node_count).sum::<usize>()
            }
            _ => 1,
        }
    }

    /// Number of atom occurrences.
    pub fn atom_count(&self) -> usize {
        match self {
            Self::And(children) | Self::Or(children) => children.iter().map(Self::atom_count).sum(),
            Self::Atom { .. } => 1,
            _ => 0,
        }
    }

    fn evaluate(
        &self,
        signs: &mut HashMap<usize, i8>,
        table: &[P],
        point: &[Q; MAXIMUM_VARIABLES],
    ) -> bool {
        match self {
            Self::True => true,
            Self::False => false,
            Self::Atom {
                polynomial,
                condition,
            } => {
                let sign = *signs
                    .entry(*polynomial)
                    .or_insert_with(|| table[*polynomial].sign_at(point));
                condition.holds_for(sign)
            }
            Self::And(children) => children.iter().all(|c| c.evaluate(signs, table, point)),
            Self::Or(children) => children.iter().any(|c| c.evaluate(signs, table, point)),
        }
    }

    fn smtlib(&self, output: &mut String) {
        match self {
            Self::True => output.push_str("true"),
            Self::False => output.push_str("false"),
            Self::Atom {
                polynomial,
                condition,
            } => output.push_str(&condition.smtlib(&format!("p{polynomial}"))),
            Self::And(children) | Self::Or(children) => {
                output.push_str(if matches!(self, Self::And(_)) {
                    "(and"
                } else {
                    "(or"
                });
                for child in children {
                    output.push(' ');
                    child.smtlib(output);
                }
                output.push(')');
            }
        }
    }
}

/// Builds formulas over a shared, normalized polynomial table.
#[derive(Clone, Debug, Default)]
pub struct FormulaBuilder {
    polynomials: Vec<P>,
    index: HashMap<P, usize>,
}

impl FormulaBuilder {
    /// Empty builder.
    pub fn new() -> Self {
        Self::default()
    }

    /// The atom `p ⋈ 0`, normalized; constants fold to `True`/`False`.
    pub fn atom(&mut self, p: &P, condition: SignCondition) -> RealFormula {
        if let Some(value) = p.as_constant() {
            let sign = if value.is_positive() {
                1
            } else if value.is_negative() {
                -1
            } else {
                0
            };
            return if condition.holds_for(sign) {
                RealFormula::True
            } else {
                RealFormula::False
            };
        }
        let mut normalized = p.primitive_part();
        let mut condition = condition;
        let leading_negative = normalized
            .terms()
            .last()
            .is_some_and(|(_, c)| c.is_negative());
        if leading_negative {
            normalized = normalized.negate();
            condition = condition.for_negated();
        }
        let next = self.polynomials.len();
        let polynomial = *self.index.entry(normalized.clone()).or_insert(next);
        if polynomial == next {
            self.polynomials.push(normalized);
        }
        RealFormula::Atom {
            polynomial,
            condition,
        }
    }

    /// Conjunction with constant folding and flattening.
    pub fn and(&self, children: impl IntoIterator<Item = RealFormula>) -> RealFormula {
        let mut flat = Vec::new();
        for child in children {
            match child {
                RealFormula::True => {}
                RealFormula::False => return RealFormula::False,
                RealFormula::And(inner) => flat.extend(inner),
                other => flat.push(other),
            }
        }
        match flat.len() {
            0 => RealFormula::True,
            1 => flat.pop().expect("one child"),
            _ => RealFormula::And(flat),
        }
    }

    /// Disjunction with constant folding and flattening.
    pub fn or(&self, children: impl IntoIterator<Item = RealFormula>) -> RealFormula {
        let mut flat = Vec::new();
        for child in children {
            match child {
                RealFormula::False => {}
                RealFormula::True => return RealFormula::True,
                RealFormula::Or(inner) => flat.extend(inner),
                other => flat.push(other),
            }
        }
        match flat.len() {
            0 => RealFormula::False,
            1 => flat.pop().expect("one child"),
            _ => RealFormula::Or(flat),
        }
    }

    /// `p(v + h) > 0` for all sufficiently small `h > 0`, given the Taylor
    /// coefficients `T_0, T_1, …` of `p` at the point: the first nonzero
    /// coefficient is positive. Compiled as the nested chain
    /// `T_0 > 0 ∨ (T_0 = 0 ∧ (T_1 > 0 ∨ (T_1 = 0 ∧ …)))`, linear in size.
    /// An all-zero chain is false.
    pub fn first_nonzero_positive(&mut self, coefficients: &[P]) -> RealFormula {
        let mut formula = RealFormula::False;
        for coefficient in coefficients.iter().rev() {
            formula = if formula == RealFormula::True {
                self.atom(coefficient, SignCondition::NonNegative)
            } else {
                let positive = self.atom(coefficient, SignCondition::Positive);
                let zero = self.atom(coefficient, SignCondition::Zero);
                let continued = self.and([zero, formula]);
                self.or([positive, continued])
            };
        }
        formula
    }

    /// Finish a query with named variable slots.
    pub fn finish(
        self,
        variable_names: [&str; MAXIMUM_VARIABLES],
        formula: RealFormula,
    ) -> RealQuery {
        let mut query = RealQuery {
            variable_names: variable_names.map(str::to_string),
            polynomials: self.polynomials,
            formula,
        };
        query.prune();
        query
    }
}

/// An existential, quantifier-free question over the reals.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RealQuery {
    /// Names of the variable slots (unused slots keep their names).
    pub variable_names: [String; MAXIMUM_VARIABLES],
    /// Shared normalized polynomials referenced by the atoms.
    pub polynomials: Vec<P>,
    /// The formula to satisfy.
    pub formula: RealFormula,
}

/// Size measures of a [`RealQuery`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RealQueryStatistics {
    /// Variables occurring in some polynomial.
    pub variables: Vec<String>,
    /// Distinct polynomials.
    pub polynomial_count: usize,
    /// Terms summed over the distinct polynomials.
    pub total_terms: usize,
    /// Largest total degree.
    pub maximum_total_degree: u32,
    /// Largest degree in each used variable, aligned with `variables`.
    pub maximum_degrees: Vec<u32>,
    /// Largest coefficient size in bits.
    pub maximum_coefficient_bits: u64,
    /// Atom occurrences.
    pub atom_count: usize,
    /// Boolean nodes, atoms included.
    pub node_count: usize,
    /// Length of the SMT-LIB rendering in bytes.
    pub smtlib_bytes: usize,
}

impl RealQuery {
    fn prune(&mut self) {
        let mut used = vec![false; self.polynomials.len()];
        fn mark(formula: &RealFormula, used: &mut [bool]) {
            match formula {
                RealFormula::Atom { polynomial, .. } => used[*polynomial] = true,
                RealFormula::And(c) | RealFormula::Or(c) => c.iter().for_each(|f| mark(f, used)),
                _ => {}
            }
        }
        mark(&self.formula, &mut used);
        if used.iter().all(|&u| u) {
            return;
        }
        let mut remap = vec![usize::MAX; used.len()];
        let mut kept = Vec::new();
        for (old, polynomial) in std::mem::take(&mut self.polynomials)
            .into_iter()
            .enumerate()
        {
            if used[old] {
                remap[old] = kept.len();
                kept.push(polynomial);
            }
        }
        fn rewrite(formula: &mut RealFormula, remap: &[usize]) {
            match formula {
                RealFormula::Atom { polynomial, .. } => *polynomial = remap[*polynomial],
                RealFormula::And(c) | RealFormula::Or(c) => {
                    c.iter_mut().for_each(|f| rewrite(f, remap))
                }
                _ => {}
            }
        }
        rewrite(&mut self.formula, &remap);
        self.polynomials = kept;
    }

    /// Slots used by some polynomial.
    pub fn used_variables(&self) -> Vec<usize> {
        (0..MAXIMUM_VARIABLES)
            .filter(|&v| self.polynomials.iter().any(|p| p.involves(v)))
            .collect()
    }

    /// Exact truth value at a rational point (one value per slot).
    pub fn evaluate(&self, point: &[Q; MAXIMUM_VARIABLES]) -> bool {
        self.formula
            .evaluate(&mut HashMap::new(), &self.polynomials, point)
    }

    /// SMT-LIB 2 script in `QF_NRA`: declarations, one `define-fun` per
    /// shared polynomial, the assertion, `(check-sat)` and `(get-model)`.
    pub fn to_smtlib(&self) -> String {
        let names: Vec<&str> = self.variable_names.iter().map(String::as_str).collect();
        let mut output = String::from("(set-logic QF_NRA)\n");
        for v in self.used_variables() {
            let _ = writeln!(output, "(declare-fun {} () Real)", names[v]);
        }
        for (index, polynomial) in self.polynomials.iter().enumerate() {
            let _ = writeln!(
                output,
                "(define-fun p{index} () Real {})",
                polynomial.to_smtlib(&names)
            );
        }
        output.push_str("(assert ");
        self.formula.smtlib(&mut output);
        output.push_str(")\n(check-sat)\n(get-model)\n");
        output
    }

    /// Size measures, including the SMT-LIB length.
    pub fn statistics(&self) -> RealQueryStatistics {
        let used = self.used_variables();
        RealQueryStatistics {
            variables: used
                .iter()
                .map(|&v| self.variable_names[v].clone())
                .collect(),
            polynomial_count: self.polynomials.len(),
            total_terms: self.polynomials.iter().map(P::term_count).sum(),
            maximum_total_degree: self
                .polynomials
                .iter()
                .map(P::total_degree)
                .max()
                .unwrap_or(0),
            maximum_degrees: used
                .iter()
                .map(|&v| {
                    self.polynomials
                        .iter()
                        .map(|p| p.degree_in(v))
                        .max()
                        .unwrap_or(0)
                })
                .collect(),
            maximum_coefficient_bits: self
                .polynomials
                .iter()
                .map(P::maximum_coefficient_bits)
                .max()
                .unwrap_or(0),
            atom_count: self.formula.atom_count(),
            node_count: self.formula.node_count(),
            smtlib_bytes: self.to_smtlib().len(),
        }
    }
}
