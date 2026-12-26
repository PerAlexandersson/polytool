//! Recover a four-state recurrence by adding vertices to a graph with
//! two distinguished terminals. A state records the unmatched terminals.
//! See doc/matching-system.md for the polynomial identity and root proof.

use super::*;
use crate::vec_poly::{add, coeff, mul};

const STATES: usize = 4;
const MAX_SEEDS: usize = 32;

// Return the seeds followed by four rows computed with the stationary
// multipliers. Only common factors of the entire rule may depend on n.
fn comparison_rows(shape: &RecurrenceShape, seeds: &[Vec<Q>]) -> Option<Vec<Vec<Q>>> {
    let scale = seeds.first()?.first()?;
    if scale.is_zero()
        || seeds.len() > MAX_SEEDS
        || seeds
            .iter()
            .enumerate()
            .any(|(i, p)| p.len() > i + 2 || p.first() != Some(scale))
        || seeds[0].len() != 1
        || shape.terms.is_empty()
        || shape.denominator.len() > 9
    {
        return None;
    }
    let mut lags = Vec::new();
    for (&(h, d), term) in &shape.terms {
        if d != 0
            || h == 0
            || h > 8
            || h > seeds.len()
            || term.len() != shape.denominator.len()
            || x_width(term) > 9
        {
            return None;
        }
        let mut multiplier = Vec::new();
        for j in 0..x_width(term) {
            let column = x_column(term, j);
            let value = coeff(&column, term.len() - 1) / shape.denominator.last()?;
            if !shape
                .denominator
                .iter()
                .enumerate()
                .all(|(i, a)| a * &value == coeff(&column, i))
            {
                return None;
            }
            multiplier.push(value);
        }
        lags.push((h, multiplier));
    }
    let mut rows = seeds.to_vec();
    for _ in 0..STATES {
        let row = lags.iter().fold(vec![Q::zero()], |sum, (h, p)| {
            add(&sum, &mul(p, &rows[rows.len() - h]))
        });
        if row.first() != Some(scale) {
            return None;
        }
        rows.push(row);
    }
    Some(rows)
}

// The two low bits are the old terminals. Bits 2 and 3 are new vertices.
// In each cell, keep (output state, number of added edges) with multiplicity.
type Transitions = [Vec<(usize, usize)>; STATES];

fn transitions(new_vertices: usize, edge_mask: usize, [i, j]: [usize; 2]) -> Transitions {
    const EDGES: [usize; 5] = [0b0101, 0b0110, 0b1001, 0b1010, 0b1100];
    std::array::from_fn(|state| {
        let mut out = Vec::new();
        'choices: for subset in 0..=edge_mask {
            if subset & !edge_mask != 0 {
                continue;
            }
            let mut free = state | (((1 << new_vertices) - 1) << 2);
            for (bit, endpoints) in EDGES.iter().enumerate() {
                if subset & (1 << bit) != 0 {
                    if free & endpoints != *endpoints {
                        continue 'choices;
                    }
                    free ^= endpoints;
                }
            }
            out.push((
                ((free >> i) & 1) | (((free >> j) & 1) << 1),
                subset.count_ones() as usize,
            ));
        }
        out
    })
}

// In the first graph with an edge, [x]M is the edge weight times the
// number of single edges. The empty choice is always transition zero.
fn edge_weight(moves: &Transitions, mut state: usize, rows: &[Vec<Q>]) -> Option<Q> {
    for row in rows.iter().skip(1).take(3) {
        let count = moves[state].iter().filter(|(_, k)| *k == 1).count();
        if count > 0 {
            let weight = row.get(1)? / &rows[0][0] / int(count);
            return weight.is_positive().then_some(weight);
        }
        state = moves[state][0].0;
    }
    None
}

fn matches_rows(moves: &Transitions, initial: usize, weight: &Q, rows: &[Vec<Q>]) -> bool {
    let powers = [Q::one(), weight.clone(), weight * weight];
    let mut states: [Vec<Q>; STATES] = Default::default();
    states[initial] = rows[0].clone();
    for expected in rows.iter().skip(1) {
        let mut next: [Vec<Q>; STATES] = Default::default();
        for (row, choices) in states.iter().zip(moves) {
            if row.is_empty() {
                continue;
            }
            for &(target, shift) in choices {
                let output = &mut next[target];
                if output.len() < row.len() + shift {
                    output.resize(row.len() + shift, Q::zero());
                }
                for (j, c) in row.iter().enumerate() {
                    output[j + shift] += c * &powers[shift];
                }
            }
        }
        let total = next.iter().fold(vec![Q::zero()], |sum, p| add(&sum, p));
        if &total != expected {
            return false;
        }
        states = next;
    }
    true
}

struct Model {
    initial_mask: usize,
    new_vertices: usize,
    edge_mask: usize,
    terminals: [usize; 2],
    weight: Q,
}

fn recover(rows: &[Vec<Q>]) -> Option<Model> {
    for (new_vertices, terminals, edge_count) in [(1, [0, 2], 2), (1, [1, 2], 2), (2, [2, 3], 5)] {
        for edge_mask in 1..1 << edge_count {
            let moves = transitions(new_vertices, edge_mask, terminals);
            for initial_mask in 0..STATES {
                let Some(weight) = edge_weight(&moves, initial_mask, rows) else {
                    continue;
                };
                if matches_rows(&moves, initial_mask, &weight, rows) {
                    return Some(Model {
                        initial_mask,
                        new_vertices,
                        edge_mask,
                        terminals,
                        weight,
                    });
                }
            }
        }
    }
    None
}

pub(super) fn recognize(
    shape: &RecurrenceShape,
    _rule: &Recurrence,
    first: usize,
    seeds: &[Vec<Q>],
) -> Option<Proof> {
    let rows = comparison_rows(shape, seeds)?;
    let start = first.checked_add(seeds.len())?;
    let Model {
        initial_mask,
        new_vertices,
        edge_mask,
        terminals,
        weight,
    } = recover(&rows)?;
    // A spanning path ends at the newest vertex, or at either
    // of the two newest vertices when a rung and a perfect
    // matching between successive pairs are available.
    let path = if new_vertices == 1 {
        edge_mask & 2 != 0
            && (initial_mask == 0 || initial_mask == 2 || (initial_mask == 1 && edge_mask & 1 != 0))
    } else {
        initial_mask == 0 && edge_mask & 16 != 0 && (edge_mask & 9 == 9 || edge_mask & 6 == 6)
    };
    let interlace = path && new_vertices == 1;
    let mut hypotheses: Vec<_> = denominator_hypothesis(&shape.denominator, start)
        .into_iter()
        .collect();
    hypotheses.push(exact_hypothesis(
        "matching_transfer",
        "the four-state transfer satisfies the given recurrence and every seed",
        Ok(format!(
            "verified {} seed rows and four consecutive zero residuals \
             for stationary multipliers (Cayley-Hamilton)",
            seeds.len()
        )),
    ));
    hypotheses.push(exact_hypothesis(
        "matching_roots",
        "the matching polynomial has positive edge weights and constant term one before scaling",
        Ok(format!(
            "every edge has weight {weight} > 0, and the empty matching is unique"
        )),
    ));
    if path {
        hypotheses.push(exact_hypothesis(
            "spanning_path",
            "each extension has a spanning path ending at a new vertex",
            Ok(if interlace {
                "each step extends the path by the newest vertex".into()
            } else {
                "a rung joins each new pair and disjoint edges link successive pairs".into()
            }),
        ));
    }
    let scale = &rows[0][0];
    let region = RealInterval {
        lower: None,
        lower_closed: false,
        upper: Some(Q::zero()),
        upper_closed: false,
    };
    let mut statement = format!(
        "Every P_n from index {first} has only {}negative real roots.",
        if path { "simple " } else { "" }
    );
    if interlace {
        statement.push_str(
            " Consecutive rows alternate strictly whenever the later row is nonconstant.",
        );
    }
    let interlacing_from = if interlace {
        Some(first.checked_add(if initial_mask == 0 { 2 } else { 1 })?)
    } else {
        None
    };
    let step = if new_vertices == 1 {
        "one new vertex"
    } else {
        "two new vertices"
    };
    Some(Proof {
        certificate: AuxiliaryInterlacingCertificate::Matchings {
            initial_mask,
            new_vertices,
            edge_mask,
            terminals,
            weight: weight.to_string(),
            scale: scale.to_string(),
        },
        hypotheses,
        normal_form: format!(
            "P_({first}+n) = {scale} times the matching enumerator after n steps \
             with {step} per step (doc/matching-system.md)"
        ),
        conclusion: RealRootednessTheoremConclusion {
            first_index: first,
            zero_residue_classes: None,
            interlacing_from,
            // The schema reserves Strict for increasing degrees.
            interlacing: interlace.then_some(RowInterlacing::Weak),
            simple_roots: path,
            root_region: Some(RootInterval::from_real(&region)),
            statement,
        },
    })
}
