//! Resource limits for bounded exact computations.

use std::fmt;

/// A budgeted computation stopped because a caller-supplied or built-in resource limit was
/// exceeded.
///
/// Increase the budget or reduce the input size to retry.
///
/// ```
/// use exact_algebra::LimitExceededError;
///
/// let error = LimitExceededError::new("Kohnert diagrams", 100);
/// assert_eq!(error.limit, 100);
/// assert_eq!(error.to_string(), "Kohnert diagrams exceeded the limit of 100");
/// ```
#[derive(Clone, Debug, Eq, PartialEq, Hash)]
pub struct LimitExceededError {
    /// What was limited, for example `"Kohnert diagrams"` or `"path packings: number of vertices"`.
    pub what: String,
    /// The limit that was exceeded, in the unit named by [`what`](Self::what).
    pub limit: u64,
}

impl LimitExceededError {
    /// Create the error for the resource `what` whose limit `limit` was exceeded.
    pub fn new(what: impl Into<String>, limit: usize) -> Self {
        Self {
            what: what.into(),
            limit: limit as u64,
        }
    }
}

impl fmt::Display for LimitExceededError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} exceeded the limit of {}", self.what, self.limit)
    }
}

impl std::error::Error for LimitExceededError {}
