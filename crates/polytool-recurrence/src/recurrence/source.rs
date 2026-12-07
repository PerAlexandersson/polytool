//! Source decoding and validation shared by recurrence search and transport requests.

use super::{Recurrence, RecurrenceError, RecurrenceJson};
use num_rational::BigRational as Q;

pub(super) type DefiningSource = (&'static str, Recurrence, usize, Vec<Vec<Q>>);

pub(super) fn resolve_defining_source(
    source_recurrence: Option<&RecurrenceJson>,
    oeis_id: Option<&str>,
    conflict_error: &str,
) -> Result<Option<DefiningSource>, RecurrenceError> {
    Ok(match (source_recurrence, oeis_id) {
        (Some(_), Some(_)) => return Err(RecurrenceError::InvalidInput(conflict_error.into())),
        (Some(json), None) => {
            let (rule, first, seeds) = json.to_recurrence_parts()?;
            Some(("defining_rule", rule, first, seeds))
        }
        (None, Some(id)) => {
            let family = crate::families::by_id(id)
                .map_err(|e| RecurrenceError::InvalidInput(e.to_string()))?;
            let (rule, first, seeds) = family
                .displayed_recurrence_parts()
                .map_err(|e| RecurrenceError::InvalidInput(e.to_string()))?;
            Some((
                if family.oeis_generator().is_some() {
                    "oeis"
                } else {
                    "family"
                },
                rule,
                first,
                seeds,
            ))
        }
        (None, None) => None,
    })
}

pub(super) struct ResolvedSource {
    pub(super) rule: Recurrence,
    pub(super) first_index: usize,
    pub(super) seeds: Vec<Vec<Q>>,
    pub(super) json: RecurrenceJson,
}

pub(super) fn validate_source_seeds(
    rule: &Recurrence,
    seeds: &[Vec<Q>],
) -> Result<(), RecurrenceError> {
    if rule.terms.iter().any(|t| t.offset == 0) {
        return Err(RecurrenceError::InvalidInput(
            "source rule terms need positive offsets".into(),
        ));
    }
    if seeds.is_empty() || rule.max_offset() > seeds.len() {
        return Err(RecurrenceError::InvalidInput(
            "source rule needs at least max-offset seeds".into(),
        ));
    }
    Ok(())
}

pub(super) fn checked_transform_source(
    (_, rule, first_index, seeds): DefiningSource,
    max_derivative_order: usize,
) -> Result<ResolvedSource, RecurrenceError> {
    validate_source_seeds(&rule, &seeds)?;
    if rule
        .terms
        .iter()
        .any(|t| t.deriv_order > max_derivative_order)
    {
        return Err(RecurrenceError::request_limit(
            "derivative_order",
            max_derivative_order as u64,
            "source rule derivative order exceeds max_rule_derivative_order",
        ));
    }
    let json = RecurrenceJson::from_recurrence_rational(&rule, first_index, &seeds, None);
    Ok(ResolvedSource {
        rule,
        first_index,
        seeds,
        json,
    })
}
