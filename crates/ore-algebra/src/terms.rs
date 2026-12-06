//! Coefficientwise operations on the normal-ordered term maps.

use crate::{univariate as poly, BivariatePolynomial, Rational};
use exact_algebra::{integer_polynomial, rational::clear_big_rational_denominators_with_scale};
use num_traits::{One, Signed, Zero};
use std::borrow::Cow;
use std::collections::{btree_map::Entry, BTreeMap};

type Terms<K> = BTreeMap<K, BivariatePolynomial>;

fn combine_term<K: Ord>(
    terms: &mut Terms<K>,
    key: K,
    coefficient: Cow<'_, BivariatePolynomial>,
    subtract: bool,
) {
    if coefficient.is_zero() {
        return;
    }
    match terms.entry(key) {
        Entry::Vacant(entry) => {
            entry.insert(if subtract {
                coefficient.scale(&-Rational::one())
            } else {
                coefficient.into_owned()
            });
        }
        Entry::Occupied(mut entry) => {
            if subtract {
                entry.get_mut().subtract_assign(&coefficient);
            } else {
                entry.get_mut().add_assign(&coefficient);
            }
            if entry.get().is_zero() {
                entry.remove();
            }
        }
    }
}

pub(crate) fn add_term<K: Ord>(terms: &mut Terms<K>, key: K, coefficient: BivariatePolynomial) {
    combine_term(terms, key, Cow::Owned(coefficient), false);
}

pub(crate) fn combine_assign<K: Ord + Copy>(
    terms: &mut Terms<K>,
    other: &Terms<K>,
    subtract: bool,
) {
    for (&key, c) in other {
        combine_term(terms, key, Cow::Borrowed(c), subtract);
    }
}

pub(crate) fn map_coefficients<K: Ord + Copy>(
    terms: &Terms<K>,
    mut f: impl FnMut(&BivariatePolynomial) -> BivariatePolynomial,
) -> Terms<K> {
    terms
        .iter()
        .filter_map(|(&key, coefficient)| {
            let c = f(coefficient);
            (!c.is_zero()).then_some((key, c))
        })
        .collect()
}

pub(crate) fn scale<K: Ord + Copy>(terms: &Terms<K>, c: &Rational) -> Terms<K> {
    if c.is_one() {
        terms.clone()
    } else {
        map_coefficients(terms, |p| p.scale(c))
    }
}

pub(crate) fn left_multiply<K: Ord + Copy>(
    terms: &Terms<K>,
    factor: &BivariatePolynomial,
) -> Terms<K> {
    if factor.as_constant().is_some_and(|c| c.is_one()) {
        terms.clone()
    } else {
        map_coefficients(terms, |p| factor.multiply(p))
    }
}

pub(crate) fn variable_valuation<K>(terms: &Terms<K>) -> usize {
    terms
        .values()
        .filter_map(BivariatePolynomial::variable_valuation)
        .min()
        .unwrap_or(0)
}

pub(crate) fn leading<K>(terms: &Terms<K>) -> Option<&Rational> {
    terms
        .values()
        .next_back()
        .and_then(BivariatePolynomial::leading)
}

pub(crate) fn normalize_coefficients<K: Ord + Copy>(terms: &Terms<K>) -> Terms<K> {
    if terms.is_empty() {
        return Terms::new();
    }
    let valuation = variable_valuation(terms);
    let stripped = map_coefficients(terms, |c| c.divide_by_variable_power(valuation));
    // Content in n: the gcd of every x-column of every coefficient.
    let mut content = vec![Rational::zero()];
    for c in stripped.values() {
        for j in 0..=c.variable_degree().unwrap_or(0) {
            content = poly::gcd(&content, &c.variable_coefficient(j));
        }
    }
    let out = map_coefficients(&stripped, |c| {
        let width = c.variable_degree().map_or(0, |d| d + 1);
        let columns: Vec<Vec<Rational>> = (0..width)
            .map(|j| poly::exact_quotient(&c.variable_coefficient(j), &content))
            .collect();
        let height = columns.iter().map(Vec::len).max().unwrap_or(0);
        let rows = (0..height)
            .map(|i| {
                columns
                    .iter()
                    .map(|column| column.get(i).cloned().unwrap_or_else(Rational::zero))
                    .collect()
            })
            .collect();
        BivariatePolynomial::new(rows)
    });
    // Coprime integer coefficients, positive leading coefficient.
    let values = out.values().flat_map(|c| c.rows().iter().flatten());
    let (denominator, integers) = clear_big_rational_denominators_with_scale(values);
    let mut factor = Rational::new(denominator, integer_polynomial::content(&integers));
    if leading(&out).is_some_and(|lead| lead.is_negative()) {
        factor = -factor;
    }
    scale(&out, &factor)
}
