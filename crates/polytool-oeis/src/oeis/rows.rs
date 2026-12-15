//! Infer coefficient rows from an OEIS internal-format record.

use super::{parse_bfile, parse_oeis_internal_format, OeisSourceError, OeisTermsSource};
use num_bigint::BigInt;

/// A regular rule for successive row lengths.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum OeisRowLengthRule {
    /// Each successive length increases by this amount.
    ConstantIncrease(usize),
    /// Length increases by one every `period` rows, at the given zero-based phase.
    PeriodicIncrease {
        /// Number of transitions per increase.
        period: usize,
        /// Transition index modulo `period` where increases occur, counting
        /// from the first regular row after any `prefix_lengths`.
        phase: usize,
    },
    /// The increases repeat with the given period, for example `1, 2, 1, 2, ...`.
    RepeatingIncreases(Vec<usize>),
    /// The increases themselves grow: the first increase is `first_increase`,
    /// and `growth` repeats as the amount added to each following increase.
    QuadraticGrowth {
        /// Increase from the first regular row to the next.
        first_increase: usize,
        /// Repeating second differences of the row lengths.
        growth: Vec<usize>,
    },
    /// `next - offset = ratio * (length - offset)`, for example `2^n + 1`.
    GeometricGrowth {
        /// Factor between successive shifted lengths, at least two.
        ratio: usize,
        /// Constant difference between a row length and the pure power.
        offset: i64,
    },
}

impl OeisRowLengthRule {
    /// Length of the row after a row of the given length, where `transition`
    /// counts from zero at the first regular row. `None` means overflow.
    #[must_use]
    pub fn next_length(&self, transition: usize, length: usize) -> Option<usize> {
        let increase = match self {
            Self::ConstantIncrease(step) => *step,
            Self::PeriodicIncrease { period, phase } => usize::from(transition % period == *phase),
            Self::RepeatingIncreases(increases) => increases[transition % increases.len()],
            Self::QuadraticGrowth {
                first_increase,
                growth,
            } => {
                let cycle = growth.iter().sum::<usize>();
                let partial = growth[..transition % growth.len()].iter().sum::<usize>();
                (transition / growth.len())
                    .checked_mul(cycle)?
                    .checked_add(partial)?
                    .checked_add(*first_increase)?
            }
            Self::GeometricGrowth { ratio, offset } => {
                let shifted = i64::try_from(length).ok()?.checked_sub(*offset)?;
                let next = shifted
                    .checked_mul(i64::try_from(*ratio).ok()?)?
                    .checked_add(*offset)?;
                return usize::try_from(next).ok();
            }
        };
        length.checked_add(increase)
    }

    fn holds_for(&self, lengths: &[usize]) -> bool {
        lengths
            .windows(2)
            .enumerate()
            .all(|(transition, pair)| self.next_length(transition, pair[0]) == Some(pair[1]))
    }
}

/// Whether complete rows were inferred or inference was refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OeisRowsStatus {
    /// At least one complete row was inferred.
    Ok,
    /// The record did not support a row inference.
    Refused,
}

/// Reason that row inference was refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum OeisRowsRefusalReason {
    /// Neither triangle keyword was present.
    NotTriangleKeyword,
    /// No numeric example table was found.
    NoExampleTable,
    /// An example table starts after the beginning of the terms.
    TableDoesNotStartAtFirstTerm,
    /// There is not enough evidence to establish a rule.
    TooFewExampleRows,
    /// The example row lengths do not follow a supported regular rule.
    IrregularLengths,
    /// An example table disagrees with the terms.
    TermsDisagreeWithTable,
    /// No complete row is available.
    NoCompleteRows,
}

impl OeisRowsRefusalReason {
    /// Stable machine-readable identifier.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::NotTriangleKeyword => "not_triangle_keyword",
            Self::NoExampleTable => "no_example_table",
            Self::TableDoesNotStartAtFirstTerm => "table_does_not_start_at_first_term",
            Self::TooFewExampleRows => "too_few_example_rows",
            Self::IrregularLengths => "irregular_lengths",
            Self::TermsDisagreeWithTable => "terms_disagree_with_table",
            Self::NoCompleteRows => "no_complete_rows",
        }
    }
    /// Human-readable explanation.
    #[must_use]
    pub fn message(self) -> &'static str {
        match self {
            Self::NotTriangleKeyword => "not tabl or tabf",
            Self::NoExampleTable => "no table in %e",
            Self::TableDoesNotStartAtFirstTerm => "table in %e does not start at the first term",
            Self::TooFewExampleRows => "too few example rows to establish a rule",
            Self::IrregularLengths => "irregular lengths",
            Self::TermsDisagreeWithTable => "terms disagree with the table",
            Self::NoCompleteRows => "no complete rows",
        }
    }
}

impl std::fmt::Display for OeisRowsRefusalReason {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.message())
    }
}

/// Why an available b-file could not be used.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum OeisBFileRejection {
    /// The file could not be read as UTF-8.
    Unreadable,
    /// The file does not have valid b-file syntax.
    InvalidBFile,
    /// Indices are not consecutive.
    NonConsecutiveIndices,
    /// The values do not begin with the internal-format terms.
    PrefixMismatch,
}
impl OeisBFileRejection {
    /// Stable machine-readable identifier.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Unreadable => "unreadable",
            Self::InvalidBFile => "invalid_bfile",
            Self::NonConsecutiveIndices => "non_consecutive_indices",
            Self::PrefixMismatch => "prefix_mismatch",
        }
    }
    /// Human-readable explanation.
    #[must_use]
    pub fn message(self) -> &'static str {
        match self {
            Self::Unreadable => "b-file is unreadable or not UTF-8",
            Self::InvalidBFile => "not a valid b-file",
            Self::NonConsecutiveIndices => "b-file indices are not consecutive",
            Self::PrefixMismatch => "b-file values do not match the term prefix",
        }
    }
}

/// Outcome of inferring complete rows from a local OEIS record.
#[derive(Debug, Clone)]
pub struct OeisInferredRows {
    /// Sequence title.
    pub name: String,
    /// Keywords from the record.
    pub keywords: Vec<String>,
    /// Accepted source of the terms.
    pub term_source: OeisTermsSource,
    /// Inferred rule, absent when inference was refused.
    pub row_length_rule: Option<OeisRowLengthRule>,
    /// Complete coefficient rows in their given order.
    pub rows: Vec<Vec<BigInt>>,
    /// Refusal reason, or `None` when rows were inferred.
    pub reason: Option<OeisRowsRefusalReason>,
    /// Why a supplied b-file was not used, if any.
    pub bfile_rejection: Option<OeisBFileRejection>,
    /// Lengths of initial rows preceding the regular rule. Its phase starts after these rows.
    pub prefix_lengths: Vec<usize>,
}

impl OeisInferredRows {
    /// Status of the inference.
    #[must_use]
    pub fn status(&self) -> OeisRowsStatus {
        if self.reason.is_some() {
            OeisRowsStatus::Refused
        } else {
            OeisRowsStatus::Ok
        }
    }
}

/// Contents of a line that is one row in braces, brackets or parentheses.
fn delimited_row(text: &str) -> Option<&str> {
    let text = text.trim_end_matches(['.', ';', ',', ' ']);
    [('{', '}'), ('[', ']'), ('(', ')')]
        .iter()
        .find_map(|&(open, close)| text.strip_prefix(open)?.strip_suffix(close))
        .filter(|row| !row.contains(['{', '}', '[', ']', '(', ')']))
}

fn table_row(line: &str) -> Option<Vec<BigInt>> {
    let mut parts = line.splitn(3, ' ');
    if parts.next()? != "%e" {
        return None;
    }
    parts.next()?;
    let mut text = parts.next()?.trim();
    if let Some(row) = delimited_row(text) {
        text = row;
    } else if let Some(rest) = text.strip_prefix('[') {
        let (label, rest) = rest.split_once(']')?;
        label.trim().parse::<i64>().ok()?;
        text = rest.trim_start();
    } else if let Some((label, rest)) = text.split_once([':', '|']) {
        let label = label.trim();
        let label = ["n=", "Row", "row"]
            .iter()
            .find_map(|prefix| label.strip_prefix(prefix))
            .unwrap_or(label);
        label.trim().parse::<i64>().ok()?;
        text = rest.trim_start();
    } else if let Some(rest) = text.strip_prefix("n=") {
        let (label, rest) = rest.split_once(char::is_whitespace)?;
        label.trim().parse::<i64>().ok()?;
        text = rest.trim_start();
    } else if let Some((label, rest)) = text.split_once('=') {
        label.trim().parse::<i64>().ok()?;
        text = rest.trim_start();
    }
    let text = text.trim_end_matches(['.', '…', ';', ',', ' ']);
    let tokens: Vec<_> = text
        .split(|c: char| c == ',' || c.is_ascii_whitespace())
        .filter(|s| !s.is_empty())
        .collect();
    if tokens.is_empty() {
        return None;
    }
    tokens
        .into_iter()
        .map(|s| s.parse::<BigInt>().ok())
        .collect()
}

fn regular_rule(lengths: &[usize]) -> Option<OeisRowLengthRule> {
    if lengths.len() < 3 {
        return None;
    }
    let differences: Vec<_> = lengths.windows(2).map(|w| w[1].checked_sub(w[0])).collect();
    if let Some(Some(step)) = differences.first() {
        if *step > 0 && differences.iter().all(|d| *d == Some(*step)) {
            return Some(OeisRowLengthRule::ConstantIncrease(*step));
        }
    }
    if differences.iter().any(|d| !matches!(d, Some(0 | 1))) {
        return None;
    }
    // Require two observed increases to identify a period and its phase.
    let ones: Vec<_> = differences
        .iter()
        .enumerate()
        .filter_map(|(i, d)| (*d == Some(1)).then_some(i))
        .collect();
    if ones.len() < 2 {
        return None;
    }
    let period = ones[1] - ones[0];
    if period < 2
        || differences
            .iter()
            .enumerate()
            .any(|(i, d)| (*d == Some(1)) != (i % period == ones[0] % period))
    {
        return None;
    }
    Some(OeisRowLengthRule::PeriodicIncrease {
        period,
        phase: ones[0] % period,
    })
}

/// Longest period tried for repeating increases.
const MAX_REPEATING_PERIOD: usize = 4;
/// Longest period tried for repeating second differences.
const MAX_GROWTH_PERIOD: usize = 2;
/// Rows needed for a geometric rule: three determine it and two confirm it.
const MIN_GEOMETRIC_ROWS: usize = 5;

/// Shortest period of `values`, seen twice and confirmed by one more value.
fn repeating_part(values: &[usize], max_period: usize) -> Option<Vec<usize>> {
    (1..=max_period)
        .take_while(|period| values.len() > 2 * period)
        .find(|&period| (period..values.len()).all(|i| values[i] == values[i - period]))
        .map(|period| values[..period].to_vec())
        .filter(|part| part.iter().any(|&value| value > 0))
}

/// Rules for nondecreasing lengths beyond [`regular_rule`], simplest first.
fn growing_rule(lengths: &[usize]) -> Option<OeisRowLengthRule> {
    let differences = |values: &[usize]| -> Option<Vec<usize>> {
        values.windows(2).map(|w| w[1].checked_sub(w[0])).collect()
    };
    let increases = differences(lengths)?;
    if let Some(part) = repeating_part(&increases, MAX_REPEATING_PERIOD) {
        return Some(OeisRowLengthRule::RepeatingIncreases(part));
    }
    if let Some(growth) =
        differences(&increases).and_then(|second| repeating_part(&second, MAX_GROWTH_PERIOD))
    {
        return Some(OeisRowLengthRule::QuadraticGrowth {
            first_increase: increases[0],
            growth,
        });
    }
    if lengths.len() < MIN_GEOMETRIC_ROWS || increases[0] == 0 || increases[1] % increases[0] != 0 {
        return None;
    }
    let ratio = increases[1] / increases[0];
    if ratio < 2 {
        return None;
    }
    // next - ratio * length = offset * (1 - ratio)
    let defect =
        i64::try_from(ratio.checked_mul(lengths[0])?).ok()? - i64::try_from(lengths[1]).ok()?;
    let denominator = i64::try_from(ratio - 1).ok()?;
    if defect % denominator != 0 {
        return None;
    }
    let rule = OeisRowLengthRule::GeometricGrowth {
        ratio,
        offset: defect / denominator,
    };
    rule.holds_for(lengths).then_some(rule)
}

/// The earliest suffix with a [`growing_rule`], longer than what precedes it.
fn growing_rule_with_prefix(lengths: &[usize]) -> Option<(usize, OeisRowLengthRule)> {
    (0..lengths.len())
        .take_while(|prefix| lengths.len() - prefix > *prefix)
        .find_map(|prefix| growing_rule(&lengths[prefix..]).map(|rule| (prefix, rule)))
}

fn rule_with_prefix(lengths: &[usize]) -> Option<(usize, OeisRowLengthRule)> {
    if let Some(rule) = regular_rule(lengths) {
        return Some((0, rule));
    }
    // Prefer the earliest regular suffix. Every later example row must obey it.
    for prefix in 1..lengths.len() {
        let suffix = &lengths[prefix..];
        if suffix.len() <= prefix {
            break;
        }
        if let Some(rule) = regular_rule(suffix) {
            let period = match rule {
                OeisRowLengthRule::PeriodicIncrease { period, .. } => period,
                _ => 1,
            };
            if suffix.len().saturating_sub(1) / period >= 2 {
                return Some((prefix, rule));
            }
        }
    }
    None
}

fn terminal_truncated_row(lines: &[&str], index: usize) -> bool {
    let text = lines[index].trim_end().trim_end_matches([';', ',', ' ']);
    (text.ends_with("...") || text.ends_with('…'))
        && lines
            .get(index + 1)
            .and_then(|line| table_row(line))
            .is_none()
}

/// How row labels are told apart from row entries in an example table.
#[derive(Clone, Copy, PartialEq, Eq)]
enum RowLabels {
    /// Only labels marked by punctuation, as read by [`table_row`].
    Marked,
    /// The first number of each line is a label, and labels are consecutive.
    FirstColumn,
}

/// Lengths of the initial irregular rows, first regular length and rule shown
/// by an example table that starts at the first term.
fn row_lengths_from_table(
    lines: &[&str],
    terms: &[BigInt],
    labels: RowLabels,
) -> Result<(Vec<usize>, usize, OeisRowLengthRule), OeisRowsRefusalReason> {
    let read = |line: &str| -> Option<(Option<BigInt>, Vec<BigInt>)> {
        let mut row = table_row(line)?;
        match labels {
            RowLabels::Marked => Some((None, row)),
            RowLabels::FirstColumn if row.len() > 1 => {
                let label = row.remove(0);
                Some((Some(label), row))
            }
            RowLabels::FirstColumn => None,
        }
    };
    let mut best: Vec<Vec<BigInt>> = Vec::new();
    let mut saw_table = false;
    let mut starts_later = false;
    let mut disagreement = false;
    let mut best_mismatch = false;
    let mut best_table_lengths = Vec::new();
    for start in 0..lines.len() {
        if terminal_truncated_row(lines, start) {
            continue;
        }
        let Some((first_label, first_row)) = read(lines[start]) else {
            continue;
        };
        saw_table = true;
        if !terms.starts_with(&first_row) {
            if terms
                .windows(first_row.len())
                .skip(1)
                .any(|window| window == first_row)
            {
                starts_later = true;
            }
            continue;
        }
        let mut candidate = Vec::new();
        let mut offset = 0;
        let mut label = first_label;
        let mut mismatch = false;
        for (index, line) in lines.iter().enumerate().skip(start) {
            if terminal_truncated_row(lines, index) {
                break;
            }
            let Some((row_label, row)) = read(line) else {
                break;
            };
            // Labels in the first column must count the rows.
            if index > start && row_label != label.as_ref().map(|label| label + 1) {
                break;
            }
            label = row_label;
            let tail = &terms[offset..];
            if !tail.starts_with(&row) {
                if !row.starts_with(tail) {
                    mismatch = true;
                }
                break;
            }
            offset += row.len();
            candidate.push(row);
            if offset == terms.len() {
                break;
            }
        }
        if mismatch {
            disagreement = true;
        }
        if candidate.len() > best.len()
            || (candidate.len() == best.len() && best_mismatch && !mismatch)
        {
            best = candidate;
            best_mismatch = mismatch;
            best_table_lengths = lines
                .iter()
                .enumerate()
                .skip(start)
                .take_while(|(index, _)| !terminal_truncated_row(lines, *index))
                .map_while(|(_, line)| read(line).map(|(_, row)| row.len()))
                .collect();
        }
    }
    if best_mismatch {
        return Err(OeisRowsRefusalReason::TermsDisagreeWithTable);
    }
    if best.is_empty() {
        return Err(if disagreement {
            OeisRowsRefusalReason::TermsDisagreeWithTable
        } else if starts_later {
            OeisRowsRefusalReason::TableDoesNotStartAtFirstTerm
        } else if saw_table {
            OeisRowsRefusalReason::TermsDisagreeWithTable
        } else {
            OeisRowsRefusalReason::NoExampleTable
        });
    }
    let lengths: Vec<_> = best.iter().map(Vec::len).collect();
    if lengths.len() < 3 {
        return Err(OeisRowsRefusalReason::TooFewExampleRows);
    }
    let Some((prefix, rule)) =
        rule_with_prefix(&lengths).or_else(|| growing_rule_with_prefix(&lengths))
    else {
        let differences: Vec<_> = lengths.windows(2).map(|w| w[1].checked_sub(w[0])).collect();
        let periodic_candidate = differences.iter().all(|d| matches!(d, Some(0 | 1)))
            && differences.iter().filter(|d| **d == Some(1)).count() < 2;
        return Err(if periodic_candidate {
            OeisRowsRefusalReason::TooFewExampleRows
        } else {
            OeisRowsRefusalReason::IrregularLengths
        });
    };
    // Even examples beyond the available terms must obey the rule. They
    // cannot supply missing terms or justify a longer inferred prefix.
    if !rule.holds_for(&best_table_lengths[prefix..]) {
        return Err(OeisRowsRefusalReason::IrregularLengths);
    }
    Ok((lengths[..prefix].to_vec(), lengths[prefix], rule))
}

/// Infer complete rows from internal-format text and an optional b-file.
///
/// For `tabf`, only a run of consecutive example lines matching the beginning
/// of the terms is used; at least three rows and two periodic increases are
/// required to infer a rule. A nonregular prefix is accepted when the regular
/// suffix spans at least two periods and has more rows than the prefix. The
/// rule phase is relative to the first regular row. When no such rule fits,
/// repeating increases (period at most four), increases that themselves grow
/// (growth period at most two) and geometric growth are tried. The first two
/// must be seen for two full periods and one more row, the last on five rows. When a table is refused, its first column is tried as consecutive
/// row labels, as under an `n\\k` header. A terminal example row
/// ending in an ellipsis is excluded from the evidence. Incomplete term rows
/// are discarded.
///
/// # Errors
/// Returns the internal-format parser error if the record is invalid.
pub fn infer_oeis_rows(
    text: &str,
    id: &str,
    bfile_text: Option<&str>,
) -> Result<OeisInferredRows, OeisSourceError> {
    let mut record = parse_oeis_internal_format(text, id)?;
    let mut bfile_rejection = None;
    if let Some(text) = bfile_text {
        let valid_shape = text.lines().all(|line| {
            let line = line.trim();
            line.is_empty() || line.starts_with('#') || line.split_whitespace().count() == 2
        });
        let parsed = if valid_shape {
            parse_bfile(text)
        } else {
            Err(OeisSourceError::EmptyBFile)
        };
        match parsed {
            Ok(bfile) if bfile.terms.starts_with(&record.terms) => {
                record.terms = bfile.terms;
                record.terms_source = OeisTermsSource::BFile;
            }
            Ok(_) => bfile_rejection = Some(OeisBFileRejection::PrefixMismatch),
            Err(OeisSourceError::NonConsecutiveBFileIndex { .. }) => {
                bfile_rejection = Some(OeisBFileRejection::NonConsecutiveIndices)
            }
            Err(_) => bfile_rejection = Some(OeisBFileRejection::InvalidBFile),
        }
    }
    let mut result = OeisInferredRows {
        name: record.name.clone(),
        keywords: record.keywords.clone(),
        term_source: record.terms_source,
        row_length_rule: None,
        rows: Vec::new(),
        reason: None,
        bfile_rejection,
        prefix_lengths: Vec::new(),
    };
    let (first, rule) = if record.has_keyword("tabl") {
        (1, OeisRowLengthRule::ConstantIncrease(1))
    } else if record.has_keyword("tabf") {
        let lines: Vec<_> = text.lines().collect();
        let evidence =
            row_lengths_from_table(&lines, &record.terms, RowLabels::Marked).or_else(|reason| {
                row_lengths_from_table(&lines, &record.terms, RowLabels::FirstColumn)
                    .map_err(|_| reason)
            });
        match evidence {
            Ok((prefix_lengths, first, rule)) => {
                result.prefix_lengths = prefix_lengths;
                (first, rule)
            }
            Err(reason) => {
                result.reason = Some(reason);
                return Ok(result);
            }
        }
    } else {
        result.reason = Some(OeisRowsRefusalReason::NotTriangleKeyword);
        return Ok(result);
    };
    let mut width = first;
    let mut offset = 0usize;
    for &length in &result.prefix_lengths {
        result
            .rows
            .push(record.terms[offset..offset + length].to_vec());
        offset += length;
    }
    let mut transition = 0usize;
    while width > 0 && width <= record.terms.len().saturating_sub(offset) {
        result
            .rows
            .push(record.terms[offset..offset + width].to_vec());
        offset += width;
        let Some(next) = rule.next_length(transition, width) else {
            break;
        };
        width = next;
        transition += 1;
    }
    result.row_length_rule = Some(rule);
    if result.rows.is_empty() {
        result.reason = Some(OeisRowsRefusalReason::NoCompleteRows);
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn record(keyword: &str, terms: &str, examples: &str) -> String {
        format!("%N A000001 Example\n%O A000001 0,1\n%K A000001 {keyword}\n%S A000001 {terms}\n{examples}")
    }
    fn lengths_record(lengths: &[usize], ending: &str) -> String {
        let terms = vec!["1"; lengths.iter().sum()].join(",");
        let mut examples = lengths
            .iter()
            .map(|&length| format!("%e A000001 {}", vec!["1"; length].join(",")))
            .collect::<Vec<_>>();
        if let Some(last) = examples.last_mut() {
            last.push_str(ending);
        }
        record("tabf", &terms, &examples.join("\n"))
    }

    #[test]
    fn prefixes_require_a_longer_regular_suffix_and_two_periods() {
        for (lengths, prefix, rule) in [
            (
                vec![1, 1, 2, 3, 4],
                vec![1],
                OeisRowLengthRule::ConstantIncrease(1),
            ),
            (
                vec![1, 1, 1, 2, 2, 3, 3, 4],
                vec![1],
                OeisRowLengthRule::PeriodicIncrease {
                    period: 2,
                    phase: 1,
                },
            ),
            (
                vec![3, 1, 2, 3],
                vec![3],
                OeisRowLengthRule::ConstantIncrease(1),
            ),
        ] {
            let inferred = infer_oeis_rows(&lengths_record(&lengths, ""), "A000001", None).unwrap();
            assert_eq!(inferred.reason, None);
            assert_eq!(inferred.prefix_lengths, prefix);
            assert_eq!(inferred.row_length_rule, Some(rule));
            assert_eq!(
                inferred.rows.iter().map(Vec::len).collect::<Vec<_>>(),
                lengths
            );
        }
        for lengths in [
            vec![9, 8, 7, 1, 2, 3],
            vec![9, 1, 1, 1, 2],
            vec![9, 1, 2, 2, 3],
            vec![1, 2, 3, 9, 2],
        ] {
            assert!(rule_with_prefix(&lengths).is_none(), "{lengths:?}");
        }
        let text = record("tabf", "1,1,1,1,1,1,1,1,1,1,1",
            "%e A000001 1\n%e A000001 1\n%e A000001 1,1\n%e A000001 1,1,1\n%e A000001 1,1,1,1\n%e A000001 1,1,1,1,1,1,1\n");
        assert_eq!(
            infer_oeis_rows(&text, "A000001", None).unwrap().reason,
            Some(OeisRowsRefusalReason::IrregularLengths)
        );
        // A period inferred near the beginning must also hold at the end.
        assert!(rule_with_prefix(&[9, 1, 2, 2, 3, 3, 4, 9]).is_none());
    }

    #[test]
    fn growing_lengths_need_confirmed_rules() {
        let repeating =
            |increases: &[usize]| Some(OeisRowLengthRule::RepeatingIncreases(increases.to_vec()));
        let quadratic = |first_increase, growth: &[usize]| {
            Some(OeisRowLengthRule::QuadraticGrowth {
                first_increase,
                growth: growth.to_vec(),
            })
        };
        let geometric = |ratio, offset| Some(OeisRowLengthRule::GeometricGrowth { ratio, offset });
        for (lengths, rule) in [
            (vec![1, 2, 4, 5, 7, 8], repeating(&[1, 2])),
            (vec![1, 2, 4, 7, 11], quadratic(1, &[1])),
            (vec![1, 2, 3, 5, 7, 10, 13], quadratic(1, &[0, 1])),
            (vec![2, 3, 5, 9, 17], geometric(2, 1)),
            (vec![1, 3, 7, 15, 31], geometric(2, -1)),
            (vec![1, 2, 4, 5, 7], None),
            (vec![1, 2, 4, 7], None),
            (vec![2, 3, 5, 9], None),
            (vec![1, 2, 4, 8, 15], None),
            (vec![1, 2, 2, 3, 2, 4], None),
        ] {
            assert_eq!(growing_rule(&lengths), rule, "{lengths:?}");
            let inferred = infer_oeis_rows(&lengths_record(&lengths, ""), "A000001", None).unwrap();
            assert_eq!(inferred.row_length_rule, rule, "{lengths:?}");
        }
        // The rule continues through the terms beyond the example table.
        let text = lengths_record(&[1, 2, 4, 7, 11], "").replace(
            "%S A000001 ",
            &format!("%S A000001 {}", "1,".repeat(16 + 22 + 3)),
        );
        let inferred = infer_oeis_rows(&text, "A000001", None).unwrap();
        assert_eq!(
            inferred.rows.iter().map(Vec::len).collect::<Vec<_>>(),
            [1, 2, 4, 7, 11, 16, 22]
        );
        assert_eq!(
            OeisRowLengthRule::ConstantIncrease(1).next_length(0, usize::MAX),
            None
        );
    }

    #[test]
    fn delimited_rows_and_first_column_labels_are_read() {
        for row in ["{4, 5, 6},", "[4, 5, 6]", "(4, 5, 6);", "Row 1: 4, 5, 6"] {
            assert_eq!(
                table_row(&format!("%e A000001 {row}")),
                Some(vec![4.into(), 5.into(), 6.into()]),
                "{row}"
            );
        }
        assert_eq!(table_row("%e A000001 {4},"), Some(vec![4.into()]));
        assert!(table_row("%e A000001 {{4}, {5, 6}}").is_none());
        let run = |labels: [i64; 4]| {
            let rows = ["1", "2 3 4", "5 6 7 8 9", "1 1 1 1 1 1 1"];
            let examples: String = labels
                .iter()
                .zip(rows)
                .map(|(label, row)| format!("%e A000001 {label}   {row}\n"))
                .collect();
            infer_oeis_rows(
                &record(
                    "tabf",
                    "1,2,3,4,5,6,7,8,9,1,1,1,1,1,1,1",
                    &format!("%e A000001 n\\k  0 1 2\n{examples}"),
                ),
                "A000001",
                None,
            )
            .unwrap()
        };
        assert_eq!(
            run([0, 1, 2, 3])
                .rows
                .iter()
                .map(Vec::len)
                .collect::<Vec<_>>(),
            [1, 3, 5, 7]
        );
        assert!(run([0, 1, 3, 5]).reason.is_some());
    }

    #[test]
    fn terminal_ellipsis_is_not_a_complete_example_row() {
        for ending in [" ...", "…", "...,;"] {
            let inferred =
                infer_oeis_rows(&lengths_record(&[1, 2, 3, 4, 1], ending), "A000001", None)
                    .unwrap();
            assert_eq!(
                inferred.row_length_rule,
                Some(OeisRowLengthRule::ConstantIncrease(1))
            );
            assert_eq!(inferred.rows.len(), 4);
        }
        let text = lengths_record(&[1, 2, 3], " ...") + "\n%e A000001 1,1,1,1\n";
        assert!(!terminal_truncated_row(
            &text.lines().collect::<Vec<_>>(),
            6
        ));
        assert_eq!(
            infer_oeis_rows(&lengths_record(&[1, 2, 3], "."), "A000001", None)
                .unwrap()
                .rows
                .len(),
            3
        );
        assert!(
            infer_oeis_rows(&lengths_record(&[1, 2, 3], " ..."), "A000001", None)
                .unwrap()
                .reason
                .is_some()
        );
    }

    #[test]
    fn sources_and_triangle() {
        let text = record("tabl", "1,2,3,4,5,6", "");
        let run = |b| infer_oeis_rows(&text, "A000001", b).unwrap();
        assert_eq!(run(None).rows.len(), 3);
        assert_eq!(
            run(Some("0 1\n1 2\n2 3\n3 4\n4 5\n5 6\n6 7\n")).term_source,
            OeisTermsSource::BFile
        );
        assert_eq!(
            run(Some("0 1\n2 2\n")).term_source,
            OeisTermsSource::InternalFormat
        );
        assert_eq!(
            run(Some("0 9\n1 2\n")).term_source,
            OeisTermsSource::InternalFormat
        );
        assert_eq!(
            run(Some("0 1 extra\n")).term_source,
            OeisTermsSource::InternalFormat
        );
        assert_eq!(
            infer_oeis_rows(&record("nonn", "1,2", ""), "A000001", None)
                .unwrap()
                .reason,
            Some(OeisRowsRefusalReason::NotTriangleKeyword)
        );
    }
    #[test]
    fn table_growth_and_refusals() {
        let constant = record(
            "tabf",
            "1,2,3,4,5,6,7,8,9",
            "%e A000001 1\n%e A000001 2,3,4\n%e A000001 5,6,7,8,9\n",
        );
        assert_eq!(
            infer_oeis_rows(&constant, "A000001", None)
                .unwrap()
                .row_length_rule,
            Some(OeisRowLengthRule::ConstantIncrease(2))
        );
        let periodic = record(
            "tabf",
            "1,2,3,4,5,6,7,8,9",
            "%e A000001 1\n%e A000001 2\n%e A000001 3,4\n%e A000001 5,6\n%e A000001 7,8,9\n",
        );
        assert_eq!(
            infer_oeis_rows(&periodic, "A000001", None)
                .unwrap()
                .row_length_rule,
            Some(OeisRowLengthRule::PeriodicIncrease {
                period: 2,
                phase: 1
            })
        );
        let irregular = record(
            "tabf",
            "1,2,3,4,5,6,7",
            "%e A000001 1\n%e A000001 2,3\n%e A000001 4,5,6,7\n",
        );
        assert_eq!(
            infer_oeis_rows(&irregular, "A000001", None).unwrap().reason,
            Some(OeisRowsRefusalReason::IrregularLengths)
        );
        assert_eq!(
            infer_oeis_rows(&record("tabf", "1,2", ""), "A000001", None)
                .unwrap()
                .reason,
            Some(OeisRowsRefusalReason::NoExampleTable)
        );
    }
    #[test]
    fn examples_accept_labels_and_terminal_punctuation_only() {
        for row in [
            "1: 4, 5, 6.",
            "n=1: 4, 5, 6;,.",
            "n=1 4, 5, 6.",
            "1= 4, 5, 6.",
            "1 | 4, 5, 6;",
            "[1] 4, 5, 6,",
        ] {
            assert_eq!(
                table_row(&format!("%e A000001 {row}")),
                Some(vec![4.into(), 5.into(), 6.into()])
            );
        }
        assert!(table_row("%e A000001 [1] 4, 5, 6. trailing text").is_none());
        assert!(table_row("%e A000001 4, 5x, 6.").is_none());
    }

    #[test]
    fn refusals_are_distinct_and_periods_need_evidence() {
        assert_eq!(
            serde_json::to_string(&OeisRowsRefusalReason::TooFewExampleRows).unwrap(),
            "\"too_few_example_rows\""
        );
        let run = |terms, examples| {
            infer_oeis_rows(&record("tabf", terms, examples), "A000001", None)
                .unwrap()
                .reason
        };
        assert_eq!(
            run("1,2,3", ""),
            Some(OeisRowsRefusalReason::NoExampleTable)
        );
        assert_eq!(
            run("1,2,3", "%e A000001 2,3\n"),
            Some(OeisRowsRefusalReason::TableDoesNotStartAtFirstTerm)
        );
        assert_eq!(
            run("1,2,3", "%e A000001 1\n%e A000001 2,3\n"),
            Some(OeisRowsRefusalReason::TooFewExampleRows)
        );
        assert_eq!(
            run(
                "1,2,3,4,5,6",
                "%e A000001 1\n%e A000001 2\n%e A000001 3,4\n%e A000001 5,6\n"
            ),
            Some(OeisRowsRefusalReason::TooFewExampleRows)
        );
        assert_eq!(
            run(
                "1,2,3,4,5,6",
                "%e A000001 1\n%e A000001 2,3\n%e A000001 4,9,6\n"
            ),
            Some(OeisRowsRefusalReason::TermsDisagreeWithTable)
        );
    }

    #[test]
    fn bfile_diagnostics_and_blank_crlf_lines() {
        let text = record("tabl", "1,2,3", "");
        let run = |b| infer_oeis_rows(&text, "A000001", Some(b)).unwrap();
        assert_eq!(
            run("# comment\r\n \r\n0 1\r\n1 2\r\n2 3\r\n3 4\r\n").term_source,
            OeisTermsSource::BFile
        );
        assert_eq!(
            run("version https://git-lfs.github.com/spec/v1\n").bfile_rejection,
            Some(OeisBFileRejection::InvalidBFile)
        );
        assert_eq!(
            run("0 1\n2 2\n").bfile_rejection,
            Some(OeisBFileRejection::NonConsecutiveIndices)
        );
        assert_eq!(
            run("0 9\n1 2\n2 3\n").bfile_rejection,
            Some(OeisBFileRejection::PrefixMismatch)
        );
        assert_eq!(
            run("0 1 extra\n").bfile_rejection,
            Some(OeisBFileRejection::InvalidBFile)
        );
    }
}
