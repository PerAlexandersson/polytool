//! Conversion of library reports (properties, interlacing, coefficient tests,
//! h* inequalities, cyclic sieving, OEIS entries) into response items.

use crate::parsing::{
    bigint_strings, normalize_bigint_polynomial, BigIntParsedBatch, NormalizedBigIntPolynomial,
};
use crate::responses::RejectedOrderItem;
use crate::responses::{
    BigIntParsePolynomialItem, CoefficientTestsItem, CyclicSievingReportItem,
    CyclicSievingSequenceItemResponse, DisplayedPolynomial, HStarInequalities,
    HStarInequalitiesItem, InterlacingPairItem, InterlacingPairResult, ItemOutcome,
    OeisSequenceSummary, OrbitDecompositionItem, OrbitSizesCheckItem, ParsePolynomialItem,
    PolynomialPropertiesItem,
};
use num_bigint::BigInt;
use polytool::wire::{CoefficientTests, PolynomialProperties};
use polytool::*;

pub(crate) fn parse_items(batch: &BigIntParsedBatch) -> Vec<ParsePolynomialItem> {
    batch
        .iter()
        .enumerate()
        .map(|(index, item)| match item {
            Ok(polynomial) => ParsePolynomialItem {
                index,
                ok: true,
                polynomial: Some(polynomial.display.polynomial.clone()),
                coefficients: Some(polynomial.display.coefficients.clone()),
                degree: polynomial.display.degree,
                error: None,
            },
            Err(error) => ParsePolynomialItem {
                index,
                ok: false,
                polynomial: None,
                coefficients: None,
                degree: None,
                error: Some(error.clone()),
            },
        })
        .collect()
}

pub(crate) fn parse_bigint_items(batch: &BigIntParsedBatch) -> Vec<BigIntParsePolynomialItem> {
    batch
        .iter()
        .enumerate()
        .map(|(index, item)| {
            ItemOutcome::from_result(
                index,
                item.as_ref()
                    .map(|polynomial| polynomial.display.clone())
                    .map_err(Clone::clone),
            )
        })
        .collect()
}

pub(crate) fn hstar_inequalities_item(
    index: usize,
    item: Result<NormalizedBigIntPolynomial, String>,
    dimension: Option<usize>,
) -> HStarInequalitiesItem {
    ItemOutcome::from_result(
        index,
        item.map(|polynomial| {
            HStarInequalities::from(&hstar_inequality_report_bigint(
                &polynomial.coefficients,
                dimension,
            ))
        }),
    )
}

pub(crate) fn coefficient_tests_item(
    index: usize,
    item: Result<NormalizedBigIntPolynomial, String>,
) -> CoefficientTestsItem {
    ItemOutcome::from_result(
        index,
        item.map(|polynomial| CoefficientTests::check_bigint_coeffs(&polynomial.coefficients)),
    )
}

pub(crate) fn orbit_decomposition_item(dec: &OrbitDecomposition) -> OrbitDecompositionItem {
    OrbitDecompositionItem::from(dec)
}

pub(crate) fn orbit_sizes_check_item(check: &OrbitSizesCheck) -> OrbitSizesCheckItem {
    OrbitSizesCheckItem::from(check)
}

pub(crate) fn bigint_matrix_strings(matrix: &[Vec<BigInt>]) -> Vec<Vec<String>> {
    matrix.iter().map(|row| bigint_strings(row)).collect()
}

pub(crate) fn cyclic_sieving_report_item(report: &CyclicSievingReport) -> CyclicSievingReportItem {
    CyclicSievingReportItem::from(report)
}

pub(crate) fn cyclic_sequence_item_response(
    item: &CyclicSievingSequenceItem,
) -> CyclicSievingSequenceItemResponse {
    CyclicSievingSequenceItemResponse {
        row: item.row,
        index: item.index,
        polynomial: normalize_bigint_polynomial(item.coefficients.clone()).display,
        candidate_orders: item
            .candidate_orders
            .iter()
            .map(cyclic_sieving_report_item)
            .collect(),
        rejected_orders: item
            .rejected_orders
            .iter()
            .map(|rejected| RejectedOrderItem {
                order: rejected.order,
                reason: rejected.reason.clone(),
            })
            .collect(),
    }
}

pub(crate) fn interlacing_result(
    p: NormalizedBigIntPolynomial,
    q: NormalizedBigIntPolynomial,
) -> InterlacingPairResult {
    InterlacingPairResult::check_bigint_coeffs(&p.coefficients, &q.coefficients)
}

pub(crate) fn interlacing_pair_item(
    pair_index: usize,
    left_index: usize,
    right_index: usize,
    left: &Result<NormalizedBigIntPolynomial, String>,
    right: &Result<NormalizedBigIntPolynomial, String>,
) -> InterlacingPairItem {
    match (left, right) {
        (Ok(p), Ok(q)) => InterlacingPairItem {
            pair_index,
            left_index,
            right_index,
            ok: true,
            error: None,
            verdict: Some(interlacing_result(p.clone(), q.clone())),
        },
        _ => {
            let mut messages = Vec::new();
            if let Err(error) = left {
                messages.push(format!("polynomial {left_index}: {error}"));
            }
            if let Err(error) = right {
                messages.push(format!("polynomial {right_index}: {error}"));
            }
            InterlacingPairItem {
                pair_index,
                left_index,
                right_index,
                ok: false,
                error: Some(messages.join("; ")),
                verdict: None,
            }
        }
    }
}

pub(crate) fn polynomial_properties_item_bigint(
    index: usize,
    polynomial: NormalizedBigIntPolynomial,
) -> PolynomialPropertiesItem {
    ItemOutcome::from_result(
        index,
        Ok(PolynomialProperties::check_bigint_coeffs(
            &polynomial.coefficients,
        )),
    )
}

pub(crate) fn oeis_sequence_summary(
    entry: &polytool::oeis::OeisSequenceDefinition,
) -> OeisSequenceSummary {
    OeisSequenceSummary {
        id: entry.id.to_string(),
        name: entry.name.to_string(),
        status: entry.status.as_str().to_string(),
        layout: entry.layout.as_str().to_string(),
        first_row: entry.first_row,
        first_index: entry.first_row,
        flattened_offset: entry.flattened_offset,
        bfile_available: entry.bfile_prefix_verified,
        source_rows: entry.source_rows,
        verification_rows: entry.verification_rows,
    }
}

pub(crate) fn displayed(coefficients: &[BigInt]) -> DisplayedPolynomial {
    DisplayedPolynomial {
        polynomial: format_poly_bigint_coeffs(coefficients),
        coefficients: bigint_strings(coefficients),
    }
}

pub(crate) fn format_rational<T: ToString>(rational: T) -> String {
    rational.to_string()
}
