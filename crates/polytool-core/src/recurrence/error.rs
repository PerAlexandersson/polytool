//! Typed errors of the recurrence reports, searches, certificates and replays.
//!
//! The core types of this module keep their finer-grained errors
//! ([`RecurrenceEvaluationError`], [`VectorRecurrenceFitError`],
//! [`TransformError`], ...).  [`RecurrenceError`] covers the report, search and
//! verification layers, whose failures are descriptive messages naming the
//! offending field, index or row; [`ParseRationalError`] covers the exact
//! coefficient parser they share.

use super::RecurrenceEvaluationError;
use crate::LimitExceededError;
use std::fmt;

/// Why an exact rational coefficient string could not be parsed
/// ([`parse_rational_coeff`](crate::recurrence::parse_rational_coeff)).
///
/// The [`Display`](fmt::Display) text of each variant is the message of the
/// former `String` error.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ParseRationalError {
    /// The string is empty or only whitespace.
    Empty,
    /// The numerator of `num/den` is not an integer.
    InvalidNumerator {
        /// The trimmed numerator text.
        text: String,
        /// The integer parser's message.
        message: String,
    },
    /// The denominator of `num/den` is not an integer.
    InvalidDenominator {
        /// The trimmed denominator text.
        text: String,
        /// The integer parser's message.
        message: String,
    },
    /// The denominator of `num/den` is zero.
    ZeroDenominator {
        /// The trimmed coefficient text.
        token: String,
    },
    /// A coefficient without `/` is not an integer.
    InvalidInteger {
        /// The trimmed coefficient text.
        token: String,
        /// The integer parser's message.
        message: String,
    },
}

impl fmt::Display for ParseRationalError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => write!(f, "empty rational coefficient"),
            Self::InvalidNumerator { text, message } => {
                write!(f, "invalid numerator `{text}`: {message}")
            }
            Self::InvalidDenominator { text, message } => {
                write!(f, "invalid denominator `{text}`: {message}")
            }
            Self::ZeroDenominator { token } => {
                write!(f, "zero denominator in coefficient `{token}`")
            }
            Self::InvalidInteger { token, message } => {
                write!(f, "invalid integer `{token}`: {message}")
            }
        }
    }
}

impl std::error::Error for ParseRationalError {}

/// A request exceeded a numeric ceiling or fell outside a representable range.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RecurrenceLimitError {
    /// The exceeded ceiling, when the failure identifies an upper bound.
    pub ceiling: Option<LimitExceededError>,
    /// Diagnostic shown by the CLI and MCP, including the offending value when available.
    pub message: String,
}

impl fmt::Display for RecurrenceLimitError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for RecurrenceLimitError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        self.ceiling.as_ref().map(|limit| limit as _)
    }
}

impl From<String> for RecurrenceLimitError {
    fn from(message: String) -> Self {
        Self {
            ceiling: None,
            message,
        }
    }
}

impl From<&str> for RecurrenceLimitError {
    fn from(message: &str) -> Self {
        message.to_owned().into()
    }
}

/// Why a recurrence report, search, transport or replay failed.
///
/// Each message variant carries the human-readable explanation (it names the
/// offending field, index or row), and its [`Display`](fmt::Display) text is
/// that explanation alone, as in the former `String` errors.  Failures of an
/// exact recomputation (`verify_*`, replay) are [`VerificationFailed`]; a
/// malformed or inconsistent request, option or JSON record is
/// [`InvalidInput`]; a documented ceiling on the request that was exceeded is
/// [`LimitExceeded`]; an exhausted computation budget is [`BudgetExhausted`];
/// and a construction that does not apply to the supplied recurrence is
/// [`Unsupported`].  A typed source error that also has a position
/// to report ("map 2: ...") is a [`Context`](RecurrenceError::Context), whose
/// [`source`](std::error::Error::source) is the typed error.
///
/// [`VerificationFailed`]: RecurrenceError::VerificationFailed
/// [`InvalidInput`]: RecurrenceError::InvalidInput
/// [`LimitExceeded`]: RecurrenceError::LimitExceeded
/// [`BudgetExhausted`]: RecurrenceError::BudgetExhausted
/// [`Unsupported`]: RecurrenceError::Unsupported
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum RecurrenceError {
    /// A request, option, report or JSON record is malformed, inconsistent or
    /// out of range.
    InvalidInput(String),
    /// The construction does not apply to the supplied recurrence or data.
    Unsupported(String),
    /// A documented limit or service ceiling on the request was exceeded.
    LimitExceeded(RecurrenceLimitError),
    /// A resource budget of the exact computation (entries, degrees, coefficient
    /// bits, rows) ran out, so the result is incomplete rather than invalid.
    BudgetExhausted(String),
    /// A certificate, report or replay disagrees with the exact recomputation.
    VerificationFailed(String),
    /// An exact rational coefficient string could not be parsed.
    Rational(ParseRationalError),
    /// A coordinate transformation, inverse or transport was rejected.
    Transform(TransformError),
    /// A bundled OEIS family could not supply its recurrence.
    Oeis(OeisSequenceError),
    /// A typed error ([`Rational`](Self::Rational), [`Transform`](Self::Transform)
    /// or [`Oeis`](Self::Oeis)) with the field, row or step it arose in
    /// prefixed.  The [`Display`](fmt::Display) text is `"{context}: {source}"`
    /// and [`source`](std::error::Error::source) returns the wrapped error.
    Context {
        /// What the error arose in, for example `"map 2"` or `"transformations[1]"`.
        context: String,
        /// The wrapped typed error.
        source: Box<RecurrenceError>,
    },
}

impl RecurrenceError {
    /// Report a numeric request ceiling with its domain-specific diagnostic.
    pub fn request_limit(what: impl Into<String>, limit: u64, message: impl Into<String>) -> Self {
        Self::LimitExceeded(RecurrenceLimitError {
            ceiling: Some(LimitExceededError {
                what: what.into(),
                limit,
            }),
            message: message.into(),
        })
    }

    /// Validate a size option, exposing its numeric ceiling only for values above the range.
    pub fn check_request_range(
        what: &str,
        value: usize,
        range: std::ops::RangeInclusive<usize>,
        message: impl FnOnce() -> String,
    ) -> Result<(), Self> {
        if value > *range.end() {
            Err(Self::request_limit(what, *range.end() as u64, message()))
        } else if value < *range.start() {
            Err(Self::LimitExceeded(message().into()))
        } else {
            Ok(())
        }
    }

    /// Prefix the message with `context` (`"{context}: {message}"`), keeping the
    /// variant, so a caller that distinguishes an exhausted budget from invalid
    /// input still can.  The wrapping variants ([`Transform`](Self::Transform),
    /// [`Oeis`](Self::Oeis), [`Rational`](Self::Rational)) become
    /// [`Context`](Self::Context), which keeps them as the
    /// [`source`](std::error::Error::source).
    #[doc(hidden)]
    pub fn with_context(self, context: impl fmt::Display) -> Self {
        match self {
            Self::InvalidInput(message) => Self::InvalidInput(format!("{context}: {message}")),
            Self::Unsupported(message) => Self::Unsupported(format!("{context}: {message}")),
            Self::LimitExceeded(mut error) => {
                error.message = format!("{context}: {}", error.message);
                Self::LimitExceeded(error)
            }
            Self::BudgetExhausted(message) => {
                Self::BudgetExhausted(format!("{context}: {message}"))
            }
            Self::VerificationFailed(message) => {
                Self::VerificationFailed(format!("{context}: {message}"))
            }
            Self::Context {
                context: inner,
                source,
            } => Self::Context {
                context: format!("{context}: {inner}"),
                source,
            },
            other => Self::Context {
                context: context.to_string(),
                source: Box::new(other),
            },
        }
    }
}

impl fmt::Display for RecurrenceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidInput(message)
            | Self::Unsupported(message)
            | Self::BudgetExhausted(message)
            | Self::VerificationFailed(message) => f.write_str(message),
            Self::LimitExceeded(error) => error.fmt(f),
            Self::Rational(error) => error.fmt(f),
            Self::Transform(error) => error.fmt(f),
            Self::Oeis(error) => error.fmt(f),
            Self::Context { context, source } => write!(f, "{context}: {source}"),
        }
    }
}

impl std::error::Error for RecurrenceError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::LimitExceeded(error) => error.source(),
            Self::Rational(error) => Some(error),
            Self::Transform(error) => Some(error),
            Self::Oeis(error) => Some(error),
            // The wrapped typed error itself, not its `RecurrenceError` wrapper.
            Self::Context { source, .. } => match source.as_ref() {
                Self::Rational(error) => Some(error),
                Self::Transform(error) => Some(error),
                Self::Oeis(error) => Some(error),
                other => Some(other),
            },
            _ => None,
        }
    }
}

impl From<ParseRationalError> for RecurrenceError {
    fn from(error: ParseRationalError) -> Self {
        Self::Rational(error)
    }
}

impl From<OeisSequenceError> for RecurrenceError {
    fn from(error: OeisSequenceError) -> Self {
        Self::Oeis(error)
    }
}

impl From<TransformError> for RecurrenceError {
    fn from(error: TransformError) -> Self {
        Self::Transform(error)
    }
}

/// Why a transformation, inverse or transport was rejected.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum TransformError {
    /// A map parameter is malformed (for example an unparsable rational).
    InvalidParameter(String),
    /// The Möbius or affine map is singular (`a e - b c = 0`, or `a = 0`).
    SingularMobius,
    /// The degree schedule is empty, negative somewhere, or unbounded while decreasing.
    InvalidSchedule(String),
    /// A row index lies outside the schedule's domain.
    IndexOutsideDomain {
        /// The offending original index.
        index: usize,
    },
    /// A row has larger degree than the declared bound.
    DegreeExceedsBound {
        /// Original index of the row.
        index: usize,
        /// Actual degree of the row.
        degree: usize,
        /// Declared bound `d_index`.
        bound: usize,
    },
    /// Removal of `x^power` was requested but `x^power` does not divide the row.
    NotDivisible {
        /// Original index of the row.
        index: usize,
        /// Requested power of `x`.
        power: usize,
    },
    /// A row is not symmetric at the declared symmetry index.
    NotSymmetric {
        /// Original index of the row.
        index: usize,
        /// Declared symmetry index `d_index`.
        symmetry_index: usize,
    },
    /// An inverse was applied to data outside the image of the map.
    ImageCondition {
        /// Original index of the row.
        index: usize,
        /// The violated condition.
        reason: String,
    },
    /// A transformed state has the wrong number of components.
    ComponentCount {
        /// Number of components of the map's image.
        expected: usize,
        /// Number supplied.
        found: usize,
    },
    /// The additive term would acquire an index-dependent power of `ell`.
    InhomogeneousNotTransportable,
    /// This transformation has no transport for the given rule.
    TransportUnsupported(String),
    /// A resource limit was exceeded.
    Limit(String),
}

impl fmt::Display for TransformError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidParameter(message) => write!(f, "invalid map parameter: {message}"),
            Self::SingularMobius => write!(f, "singular map: a e - b c (or a) is zero"),
            Self::InvalidSchedule(message) => write!(f, "invalid degree schedule: {message}"),
            Self::IndexOutsideDomain { index } => {
                write!(f, "index {index} lies outside the declared index domain")
            }
            Self::DegreeExceedsBound {
                index,
                degree,
                bound,
            } => write!(
                f,
                "row {index} has degree {degree} above the declared bound {bound}"
            ),
            Self::NotDivisible { index, power } => {
                write!(f, "x^{power} does not divide row {index}")
            }
            Self::NotSymmetric {
                index,
                symmetry_index,
            } => write!(
                f,
                "row {index} is not symmetric at symmetry index {symmetry_index}"
            ),
            Self::ImageCondition { index, reason } => {
                write!(f, "row {index} is outside the image of the map: {reason}")
            }
            Self::ComponentCount { expected, found } => {
                write!(f, "expected {expected} components, found {found}")
            }
            Self::InhomogeneousNotTransportable => write!(
                f,
                "the additive term would acquire an index-dependent power of ell; \
                 only h = 0 or a constant ell with ell^h = 1 is supported"
            ),
            Self::TransportUnsupported(message) => write!(f, "transport unsupported: {message}"),
            Self::Limit(message) => write!(f, "limit exceeded: {message}"),
        }
    }
}

impl std::error::Error for TransformError {}

/// Failure while decoding or evaluating a bundled sequence.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum OeisSequenceError {
    /// A catalog entry could not be decoded (bad rational string, duplicate
    /// monomial, index overflow); indicates a corrupt catalog entry.
    InvalidDefinition {
        /// A-number of the entry.
        id: &'static str,
        /// What went wrong.
        message: String,
    },
    /// The recurrence evaluator failed.
    Evaluation(RecurrenceEvaluationError),
    /// A generated coefficient was not an integer.
    NonIntegralCoefficient {
        /// A-number of the entry.
        id: &'static str,
        /// Displayed row index where it occurred.
        row: i64,
    },
    /// The requested displayed row precedes the first bundled row.
    RowBeforeStart {
        /// Requested displayed row index.
        requested: i64,
        /// First available displayed row index.
        first: i64,
    },
    /// Flattened (b-file) offsets are unavailable because the bundled prefix
    /// does not align with the OEIS data.
    BFilePrefixNotVerified {
        /// A-number of the entry.
        id: &'static str,
    },
}

impl fmt::Display for OeisSequenceError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidDefinition { id, message } => {
                write!(formatter, "invalid OEIS catalog entry {id}: {message}")
            }
            Self::Evaluation(error) => error.fmt(formatter),
            Self::NonIntegralCoefficient { id, row } => {
                write!(formatter, "{id} generated a nonintegral coefficient in row {row}")
            }
            Self::RowBeforeStart { requested, first } => {
                write!(formatter, "requested row {requested} is before first row {first}")
            }
            Self::BFilePrefixNotVerified { id } => write!(
                formatter,
                "strict b-file output for {id} is disabled because its OEIS prefix mapping is not verified"
            ),
        }
    }
}

impl std::error::Error for OeisSequenceError {}

impl From<RecurrenceEvaluationError> for OeisSequenceError {
    fn from(error: RecurrenceEvaluationError) -> Self {
        Self::Evaluation(error)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::recurrence::parse_rational_coeff;
    use std::error::Error;

    #[test]
    fn rational_parse_errors_keep_their_messages() {
        assert_eq!(
            parse_rational_coeff("  ").unwrap_err(),
            ParseRationalError::Empty
        );
        assert_eq!(
            parse_rational_coeff("1/0").unwrap_err().to_string(),
            "zero denominator in coefficient `1/0`"
        );
        assert!(matches!(
            parse_rational_coeff("x/2").unwrap_err(),
            ParseRationalError::InvalidNumerator { .. }
        ));
        assert!(parse_rational_coeff("1/y")
            .unwrap_err()
            .to_string()
            .starts_with("invalid denominator `y`: "));
        assert!(parse_rational_coeff("q")
            .unwrap_err()
            .to_string()
            .starts_with("invalid integer `q`: "));
    }

    #[test]
    fn display_is_the_bare_message_and_sources_are_exposed() {
        let message = RecurrenceError::InvalidInput("row 3 is malformed".into());
        assert_eq!(message.to_string(), "row 3 is malformed");
        assert!(message.source().is_none());
        let wrapped = RecurrenceError::from(ParseRationalError::Empty);
        assert_eq!(wrapped.to_string(), "empty rational coefficient");
        assert!(wrapped.source().is_some());
        let transform = RecurrenceError::from(TransformError::SingularMobius);
        assert_eq!(
            transform.to_string(),
            TransformError::SingularMobius.to_string()
        );
        assert!(transform.source().is_some());
    }

    #[test]
    fn request_range_identifies_only_an_exceeded_ceiling() {
        let check = |value| {
            RecurrenceError::check_request_range("rows", value, 2..=4, || {
                "expected 2 to 4 rows".into()
            })
        };
        assert!(check(2).is_ok());
        assert!(check(4).is_ok());
        let below = check(1).unwrap_err();
        let above = check(5).unwrap_err();
        assert_eq!(below.to_string(), above.to_string());
        assert!(matches!(below, RecurrenceError::LimitExceeded(_)));
        assert!(below.source().is_none());
        assert_eq!(
            above
                .source()
                .and_then(|e| e.downcast_ref::<LimitExceededError>()),
            Some(&LimitExceededError::new("rows", 4))
        );
    }

    #[test]
    fn context_keeps_the_variant_or_the_typed_source() {
        // Message variants keep their variant.
        let budget = RecurrenceError::BudgetExhausted("rows".into()).with_context("space 1");
        assert_eq!(
            budget,
            RecurrenceError::BudgetExhausted("space 1: rows".into())
        );
        // Typed errors are wrapped, not flattened: the text is as before, and
        // `source()` still reaches the original.
        let wrapped = RecurrenceError::from(TransformError::SingularMobius).with_context("map 3");
        assert_eq!(
            wrapped.to_string(),
            format!("map 3: {}", TransformError::SingularMobius)
        );
        let source = wrapped.source().expect("typed source");
        assert_eq!(
            source.downcast_ref::<TransformError>(),
            Some(&TransformError::SingularMobius)
        );
        let again = wrapped.with_context("outer");
        assert!(again.to_string().starts_with("outer: map 3: "));
        assert!(again.source().is_some());
        let rational = RecurrenceError::from(ParseRationalError::Empty).with_context("a");
        assert_eq!(rational.to_string(), "a: empty rational coefficient");
        assert_eq!(
            rational
                .source()
                .and_then(|source| source.downcast_ref::<ParseRationalError>()),
            Some(&ParseRationalError::Empty)
        );
    }
}
