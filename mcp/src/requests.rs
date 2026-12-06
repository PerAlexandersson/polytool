//! Tool request types and their JSON schemas.
//!
//! Coefficient inputs accept JSON integers or decimal strings; hand-written
//! `JsonSchema` impls document the accepted forms.

use schemars::{JsonSchema, Schema, SchemaGenerator};
use serde::{de, Deserialize, Deserializer, Serialize};
use serde_json::json;
use std::borrow::Cow;

#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ToolHelpRequest {
    /// Tool name for extended help.
    pub tool: String,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BkwCertificationToolRequest {
    /// polytool.recurrence.v1 record with all seed rows.
    pub recurrence_json: RecurrenceJsonInput,
    /// Inclusive sequence-index bound of the row search (default 200, at most 200).
    #[serde(
        rename = "max_index",
        alias = "max_row_index",
        alias = "maximum_row_index"
    )]
    pub maximum_row_index: Option<usize>,
    /// Optional positive exact rational circle radius.
    #[serde(rename = "radius", alias = "circle_radius")]
    pub circle_radius: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BkwDominanceToolRequest {
    /// t-coefficients of P(x,t) ascending, ';'-separated polynomials in x; P monic in t.
    pub characteristic: Option<String>,
    /// z-coefficients of D(x,z) ascending; P(x,t) = t^r D(x,1/t).
    pub symbol: Option<String>,
    /// automatic (default), radial or first-order.
    pub compiler: Option<String>,
    /// Intermediate term limit (default and maximum 200000).
    pub max_terms: Option<usize>,
    /// Include the SMT-LIB text of a formula.
    pub include_smtlib: Option<bool>,
}

#[derive(Debug, Clone, Serialize)]
#[serde(untagged)]
pub enum BigIntCoefficientInput {
    Integer(i64),
    Text(String),
}

impl<'de> Deserialize<'de> for BigIntCoefficientInput {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: Deserializer<'de>,
    {
        struct BigIntCoefficientVisitor;

        impl de::Visitor<'_> for BigIntCoefficientVisitor {
            type Value = BigIntCoefficientInput;

            fn expecting(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                formatter.write_str("an integer or an exact integer encoded as a decimal string")
            }

            fn visit_i64<E>(self, value: i64) -> Result<Self::Value, E> {
                Ok(BigIntCoefficientInput::Integer(value))
            }

            fn visit_u64<E>(self, value: u64) -> Result<Self::Value, E> {
                Ok(i64::try_from(value).map_or_else(
                    |_| BigIntCoefficientInput::Text(value.to_string()),
                    BigIntCoefficientInput::Integer,
                ))
            }

            fn visit_f64<E>(self, value: f64) -> Result<Self::Value, E>
            where
                E: de::Error,
            {
                Err(E::custom(format!(
                    "integer coefficient was received as the floating-point JSON number {value}; \
                     send exact coefficients as quoted decimal strings, especially outside the \
                     JavaScript safe-integer range [-9007199254740991, 9007199254740991]"
                )))
            }

            fn visit_str<E>(self, value: &str) -> Result<Self::Value, E>
            where
                E: de::Error,
            {
                Ok(BigIntCoefficientInput::Text(value.to_string()))
            }

            fn visit_string<E>(self, value: String) -> Result<Self::Value, E> {
                Ok(BigIntCoefficientInput::Text(value))
            }
        }

        deserializer.deserialize_any(BigIntCoefficientVisitor)
    }
}

impl From<i64> for BigIntCoefficientInput {
    fn from(value: i64) -> Self {
        Self::Integer(value)
    }
}

impl JsonSchema for BigIntCoefficientInput {
    fn schema_name() -> Cow<'static, str> {
        "BigIntCoefficientInput".into()
    }

    fn json_schema(_generator: &mut SchemaGenerator) -> Schema {
        Schema::try_from(json!({
            "anyOf": [
                { "type": "integer" },
                {
                    "type": "string",
                    "description": "Exact integer coefficient. Use decimal strings for values outside a client's safe integer range, e.g. \"42\" or \"1267650600228229401496703205376\"."
                }
            ]
        }))
        .expect("valid BigIntCoefficientInput schema")
    }
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct BigIntPolynomialInput {
    pub coefficients: Option<Vec<BigIntCoefficientInput>>,
    pub expression: Option<String>,
}

impl JsonSchema for BigIntPolynomialInput {
    fn schema_name() -> Cow<'static, str> {
        "BigIntPolynomialInput".into()
    }

    fn json_schema(generator: &mut SchemaGenerator) -> Schema {
        Schema::try_from(json!({
            "type": "object",
            "additionalProperties": false,
            "properties": {
                "coefficients": <Vec<BigIntCoefficientInput>>::json_schema(generator),
                "expression": String::json_schema(generator)
            },
            "oneOf": [
                { "required": ["coefficients"] },
                { "required": ["expression"] }
            ]
        }))
        .expect("valid BigIntPolynomialInput schema")
    }
}

/// A `polytool.recurrence.v1` record given to a tool: the JSON object (as
/// `find_recurrence`, `find_recurrence_representations` and
/// `get_oeis_sequence` return it) or its JSON text.
#[derive(Debug, Clone, Default, PartialEq, Deserialize, Serialize)]
#[serde(transparent)]
pub struct RecurrenceJsonInput(pub serde_json::Value);

impl RecurrenceJsonInput {
    /// The record; text is size-checked before it is parsed.
    pub(crate) fn record(&self) -> Result<polytool::recurrence::RecurrenceJson, rmcp::ErrorData> {
        use polytool_json::FromJson;
        let parsed = match &self.0 {
            serde_json::Value::String(text) => {
                crate::parsing::validate_mcp_text(text, "recurrence JSON")
                    .map_err(crate::parsing::invalid_params)?;
                polytool::recurrence::RecurrenceJson::from_json_str(text)
            }
            object => polytool::recurrence::RecurrenceJson::from_json_value(object.clone()),
        };
        parsed.map_err(|error| {
            crate::parsing::invalid_params(format!("failed to parse recurrence JSON: {error}"))
        })
    }
}

impl From<serde_json::Value> for RecurrenceJsonInput {
    fn from(value: serde_json::Value) -> Self {
        Self(value)
    }
}

impl From<String> for RecurrenceJsonInput {
    fn from(text: String) -> Self {
        Self(serde_json::Value::String(text))
    }
}

impl From<&str> for RecurrenceJsonInput {
    fn from(text: &str) -> Self {
        Self(serde_json::Value::String(text.to_string()))
    }
}

impl JsonSchema for RecurrenceJsonInput {
    fn schema_name() -> Cow<'static, str> {
        "RecurrenceJsonInput".into()
    }

    fn inline_schema() -> bool {
        true
    }

    fn json_schema(_generator: &mut SchemaGenerator) -> Schema {
        Schema::try_from(json!({"type": ["object", "string"]}))
            .expect("valid RecurrenceJsonInput schema")
    }
}

#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BigIntPolynomialBatchInput {
    pub polynomials: Option<Vec<BigIntPolynomialInput>>,
    pub text: Option<String>,
}

#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FamilyCheckOptions {
    pub require_real_rooted: Option<bool>,
    pub require_simple_roots: Option<bool>,
    pub require_palindromic: Option<bool>,
    pub require_gamma_positive: Option<bool>,
    pub require_unimodal: Option<bool>,
    pub require_log_concave: Option<bool>,
    pub require_ultra_log_concave: Option<bool>,
    pub check_consecutive_interlacing: Option<bool>,
    #[serde(
        rename = "require_weak_interlacing",
        alias = "require_consecutive_weak_interlacing"
    )]
    pub require_consecutive_weak_interlacing: Option<bool>,
    pub find_recurrence: Option<bool>,
}

#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct LaceCheckRequest {
    /// Number of block rows (default: one per polynomial); the matrix may have at most 16384 rows (polynomial count times `block_rows`), whatever `block_columns` is.
    pub block_rows: Option<usize>,
    /// Number of block columns (default: `block_rows + max_degree + 1`); at most 16384.
    #[serde(rename = "block_columns", alias = "block_cols")]
    pub block_cols: Option<usize>,
    pub max_minor_size: Option<usize>,
    pub include_matrix: Option<bool>,
}

#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CheckPolynomialFamilyRequest {
    pub polynomials: Option<Vec<BigIntPolynomialInput>>,
    pub text: Option<String>,
    pub sequence: Option<SequenceKind>,
    pub max_n: Option<usize>,
    pub options: Option<FamilyCheckOptions>,
    pub recurrence_options: Option<RecurrenceSearchOptionsInput>,
    pub lace: Option<LaceCheckRequest>,
}

#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BigIntPolynomialPairRequest {
    pub p: BigIntPolynomialInput,
    pub q: BigIntPolynomialInput,
}

#[derive(Debug, Clone, Default, Deserialize, Serialize, JsonSchema, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct RecurrenceSearchOptionsInput {
    /// Ignore this many leading polynomial rows before searching.
    pub skip_prefix: Option<usize>,
    /// Minimum recurrence length (largest lag).
    #[serde(rename = "min_recurrence_length", alias = "min_rec_len")]
    pub min_rec_len: Option<usize>,
    /// Maximum recurrence length (largest lag).
    #[serde(rename = "max_recurrence_length", alias = "max_rec_len")]
    pub max_rec_len: Option<usize>,
    /// Minimum degree in the polynomial variable.
    #[serde(rename = "min_variable_degree", alias = "min_var_deg")]
    pub min_var_deg: Option<usize>,
    /// Maximum degree in the polynomial variable.
    #[serde(rename = "max_variable_degree", alias = "max_var_deg")]
    pub max_var_deg: Option<usize>,
    /// Minimum degree in the recurrence index.
    #[serde(rename = "min_index_degree", alias = "min_idx_deg")]
    pub min_idx_deg: Option<usize>,
    /// Maximum degree in the recurrence index.
    #[serde(rename = "max_index_degree", alias = "max_idx_deg")]
    pub max_idx_deg: Option<usize>,
    /// Minimum derivative order allowed in recurrence terms.
    #[serde(rename = "min_derivative_order", alias = "min_diff_deg")]
    pub min_diff_deg: Option<usize>,
    /// Maximum derivative order allowed in recurrence terms.
    #[serde(rename = "max_derivative_order", alias = "max_diff_deg")]
    pub max_diff_deg: Option<usize>,
    /// Search for an additive inhomogeneous term.
    pub try_inhomogeneous: Option<bool>,
    /// Minimum polynomial-variable degree of the inhomogeneous term.
    #[serde(
        rename = "min_inhomogeneous_variable_degree",
        alias = "min_inhomo_var_deg"
    )]
    pub min_inhomo_var_deg: Option<usize>,
    /// Maximum polynomial-variable degree of the inhomogeneous term.
    #[serde(
        rename = "max_inhomogeneous_variable_degree",
        alias = "max_inhomo_var_deg"
    )]
    pub max_inhomo_var_deg: Option<usize>,
    /// Minimum recurrence-index degree of the inhomogeneous term.
    #[serde(
        rename = "min_inhomogeneous_index_degree",
        alias = "min_inhomo_idx_deg"
    )]
    pub min_inhomo_idx_deg: Option<usize>,
    /// Maximum recurrence-index degree of the inhomogeneous term.
    #[serde(
        rename = "max_inhomogeneous_index_degree",
        alias = "max_inhomo_idx_deg"
    )]
    pub max_inhomo_idx_deg: Option<usize>,
    /// Search for a nonconstant denominator on the left-hand side.
    pub try_denominator: Option<bool>,
    /// Search recurrence terms multiplied by `(-1)^n`.
    pub try_alternating_sign: Option<bool>,
    /// Vary the left-hand side after the historical passes: a leading power
    /// `x^e`, `n`-dependent factors and normalization charts (default true).
    pub try_laurent: Option<bool>,
    /// Largest power `e` of the left-hand monomial `x^e` (default 2).
    #[serde(rename = "max_laurent_power", alias = "max_laurent_x_power")]
    pub max_laurent_x_power: Option<usize>,
    /// Maximum polynomial-variable degree of the denominator.
    #[serde(
        rename = "max_denominator_variable_degree",
        alias = "max_denom_var_deg"
    )]
    pub max_denom_var_deg: Option<usize>,
    /// Maximum recurrence-index degree of the denominator.
    #[serde(rename = "max_denominator_index_degree", alias = "max_denom_idx_deg")]
    pub max_denom_idx_deg: Option<usize>,
    /// Minimum excess of equations over unknowns.
    #[serde(rename = "min_equation_margin", alias = "min_margin")]
    pub min_margin: Option<usize>,
    /// Disable holdout verification of fitted recurrences.
    #[serde(rename = "no_held_out_rows", alias = "no_verify")]
    pub no_verify: Option<bool>,
    /// Add this many rows to the fit before holdout verification.
    pub fit_extra_rows: Option<usize>,
    /// Use the modular inconsistency prefilter (default `true`).
    pub modular_prefilter: Option<bool>,
    /// Inspect at most this many adaptive candidate configurations. Zero
    /// returns budget exhaustion before the first candidate.
    pub max_candidates: Option<usize>,
}

#[derive(Debug, Clone, Serialize)]
#[serde(untagged)]
pub enum RationalCoefficientInput {
    Integer(i64),
    Text(String),
}

impl<'de> Deserialize<'de> for RationalCoefficientInput {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: Deserializer<'de>,
    {
        struct RationalCoefficientVisitor;

        impl de::Visitor<'_> for RationalCoefficientVisitor {
            type Value = RationalCoefficientInput;

            fn expecting(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                formatter.write_str("an integer or an exact rational encoded as a string")
            }

            fn visit_i64<E>(self, value: i64) -> Result<Self::Value, E> {
                Ok(RationalCoefficientInput::Integer(value))
            }

            // JSON integers above `i64::MAX` are kept exactly, as text.
            fn visit_u64<E>(self, value: u64) -> Result<Self::Value, E> {
                Ok(i64::try_from(value).map_or_else(
                    |_| RationalCoefficientInput::Text(value.to_string()),
                    RationalCoefficientInput::Integer,
                ))
            }

            fn visit_f64<E>(self, value: f64) -> Result<Self::Value, E>
            where
                E: de::Error,
            {
                Err(E::custom(format!(
                    "rational coefficient was received as the floating-point JSON number {value}; \
                     send exact coefficients as quoted strings, especially outside the \
                     JavaScript safe-integer range [-9007199254740991, 9007199254740991]"
                )))
            }

            fn visit_str<E>(self, value: &str) -> Result<Self::Value, E> {
                Ok(RationalCoefficientInput::Text(value.to_string()))
            }

            fn visit_string<E>(self, value: String) -> Result<Self::Value, E> {
                Ok(RationalCoefficientInput::Text(value))
            }
        }

        deserializer.deserialize_any(RationalCoefficientVisitor)
    }
}

impl From<i64> for RationalCoefficientInput {
    fn from(value: i64) -> Self {
        Self::Integer(value)
    }
}

impl JsonSchema for RationalCoefficientInput {
    fn schema_name() -> Cow<'static, str> {
        "RationalCoefficientInput".into()
    }

    fn json_schema(_generator: &mut SchemaGenerator) -> Schema {
        Schema::try_from(json!({
            "anyOf": [
                { "type": "integer" },
                {
                    "type": "string",
                    "description": "Exact rational coefficient, e.g. \"42\", \"-17\", or \"3/7\"."
                }
            ]
        }))
        .expect("valid RationalCoefficientInput schema")
    }
}

#[derive(Debug, Clone, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FindRecurrenceRequest {
    /// False runs this request on one thread; results never depend on it.
    pub parallel: Option<bool>,
    /// Request checked Lean metadata with this simple ASCII definition name.
    /// Without a name, both `lean` and `lean_reason` are omitted.
    pub lean_name: Option<String>,
    /// Polynomial objects (integer coefficients, as numbers or exact decimal
    /// strings, or an expression); provide exactly one polynomial input form.
    pub polynomials: Option<Vec<BigIntPolynomialInput>>,
    /// Dense exact rational coefficient rows; integers or rational strings.
    pub coefficients: Option<Vec<Vec<RationalCoefficientInput>>>,
    /// Polynomial expressions, one expression per sequence row.
    pub expressions: Option<Vec<String>>,
    /// Newline-separated polynomial expressions or coefficient rows.
    pub text: Option<String>,
    /// Legacy nested search controls. Top-level controls take precedence.
    pub options: Option<RecurrenceSearchOptionsInput>,
    /// Omit generated Mathematica, Python, Sage, and recurrence JSON when false.
    /// Defaults to false; set true to restore generated exports.
    pub include_code: Option<bool>,
    /// Ignore this many leading polynomial rows before searching.
    pub skip_prefix: Option<usize>,
    /// Minimum recurrence length (largest lag).
    #[serde(rename = "min_recurrence_length", alias = "min_rec_len")]
    pub min_rec_len: Option<usize>,
    /// Maximum recurrence length (largest lag).
    #[serde(rename = "max_recurrence_length", alias = "max_rec_len")]
    pub max_rec_len: Option<usize>,
    /// Minimum degree in the polynomial variable.
    #[serde(rename = "min_variable_degree", alias = "min_var_deg")]
    pub min_var_deg: Option<usize>,
    /// Maximum degree in the polynomial variable.
    #[serde(rename = "max_variable_degree", alias = "max_var_deg")]
    pub max_var_deg: Option<usize>,
    /// Minimum degree in the recurrence index.
    #[serde(rename = "min_index_degree", alias = "min_idx_deg")]
    pub min_idx_deg: Option<usize>,
    /// Maximum degree in the recurrence index.
    #[serde(rename = "max_index_degree", alias = "max_idx_deg")]
    pub max_idx_deg: Option<usize>,
    /// Minimum derivative order allowed in recurrence terms.
    #[serde(rename = "min_derivative_order", alias = "min_diff_deg")]
    pub min_diff_deg: Option<usize>,
    /// Maximum derivative order allowed in recurrence terms.
    #[serde(rename = "max_derivative_order", alias = "max_diff_deg")]
    pub max_diff_deg: Option<usize>,
    /// Search for an additive inhomogeneous term.
    pub try_inhomogeneous: Option<bool>,
    /// Minimum polynomial-variable degree of the inhomogeneous term.
    #[serde(
        rename = "min_inhomogeneous_variable_degree",
        alias = "min_inhomo_var_deg"
    )]
    pub min_inhomo_var_deg: Option<usize>,
    /// Maximum polynomial-variable degree of the inhomogeneous term.
    #[serde(
        rename = "max_inhomogeneous_variable_degree",
        alias = "max_inhomo_var_deg"
    )]
    pub max_inhomo_var_deg: Option<usize>,
    /// Minimum recurrence-index degree of the inhomogeneous term.
    #[serde(
        rename = "min_inhomogeneous_index_degree",
        alias = "min_inhomo_idx_deg"
    )]
    pub min_inhomo_idx_deg: Option<usize>,
    /// Maximum recurrence-index degree of the inhomogeneous term.
    #[serde(
        rename = "max_inhomogeneous_index_degree",
        alias = "max_inhomo_idx_deg"
    )]
    pub max_inhomo_idx_deg: Option<usize>,
    /// Search for a nonconstant denominator on the left-hand side.
    pub try_denominator: Option<bool>,
    /// Search recurrence terms multiplied by `(-1)^n`.
    pub try_alternating_sign: Option<bool>,
    /// Vary the left-hand side after the historical passes: a leading power
    /// `x^e`, `n`-dependent factors and normalization charts (default true).
    pub try_laurent: Option<bool>,
    /// Largest power `e` of the left-hand monomial `x^e` (default 2).
    #[serde(rename = "max_laurent_power", alias = "max_laurent_x_power")]
    pub max_laurent_x_power: Option<usize>,
    /// Maximum polynomial-variable degree of the denominator.
    #[serde(
        rename = "max_denominator_variable_degree",
        alias = "max_denom_var_deg"
    )]
    pub max_denom_var_deg: Option<usize>,
    /// Maximum recurrence-index degree of the denominator.
    #[serde(rename = "max_denominator_index_degree", alias = "max_denom_idx_deg")]
    pub max_denom_idx_deg: Option<usize>,
    /// Minimum excess of equations over unknowns.
    #[serde(rename = "min_equation_margin", alias = "min_margin")]
    pub min_margin: Option<usize>,
    /// Disable holdout verification of fitted recurrences.
    #[serde(rename = "no_held_out_rows", alias = "no_verify")]
    pub no_verify: Option<bool>,
    /// Add this many rows to the fit before holdout verification.
    pub fit_extra_rows: Option<usize>,
    /// Use the modular inconsistency prefilter (default `true`).
    pub modular_prefilter: Option<bool>,
    /// Inspect at most this many adaptive candidate configurations.
    pub max_candidates: Option<usize>,
}

impl FindRecurrenceRequest {
    pub(crate) fn effective_options(&self) -> Option<RecurrenceSearchOptionsInput> {
        let mut options = self.options.clone().unwrap_or_default();
        let mut present = self.options.is_some();
        macro_rules! prefer_top_level {
            ($field:ident) => {
                if let Some(value) = self.$field {
                    options.$field = Some(value);
                    present = true;
                }
            };
        }
        prefer_top_level!(skip_prefix);
        prefer_top_level!(min_rec_len);
        prefer_top_level!(max_rec_len);
        prefer_top_level!(min_var_deg);
        prefer_top_level!(max_var_deg);
        prefer_top_level!(min_idx_deg);
        prefer_top_level!(max_idx_deg);
        prefer_top_level!(min_diff_deg);
        prefer_top_level!(max_diff_deg);
        prefer_top_level!(try_inhomogeneous);
        prefer_top_level!(min_inhomo_var_deg);
        prefer_top_level!(max_inhomo_var_deg);
        prefer_top_level!(min_inhomo_idx_deg);
        prefer_top_level!(max_inhomo_idx_deg);
        prefer_top_level!(try_denominator);
        prefer_top_level!(try_alternating_sign);
        prefer_top_level!(try_laurent);
        prefer_top_level!(max_laurent_x_power);
        prefer_top_level!(max_denom_var_deg);
        prefer_top_level!(max_denom_idx_deg);
        prefer_top_level!(min_margin);
        prefer_top_level!(no_verify);
        prefer_top_level!(fit_extra_rows);
        prefer_top_level!(modular_prefilter);
        prefer_top_level!(max_candidates);
        present.then_some(options)
    }
}

#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct EhrhartHstarRequest {
    pub mode: EhrhartHstarMode,
    pub hstar: Option<Vec<BigIntCoefficientInput>>,
    pub ehrhart_coefficients: Option<Vec<String>>,
    pub numerator_coefficients: Option<Vec<BigIntCoefficientInput>>,
    pub denominator: Option<BigIntCoefficientInput>,
}

#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct HStarInequalitiesRequest {
    pub polynomials: Option<Vec<BigIntPolynomialInput>>,
    pub text: Option<String>,
    /// Polytope dimension `d` (default: length of each h*-vector minus one); at most 4096.
    pub dimension: Option<usize>,
}

#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CyclicSievingRequest {
    pub polynomial: BigIntPolynomialInput,
    pub order: usize,
    /// Fixed-point counts `fix(g^d)` for `d = 0..order-1`.
    pub fixed_counts: Option<Vec<BigIntCoefficientInput>>,
    /// Alternative to `fixed_counts`: the multiset of orbit sizes (each a
    /// divisor of `order`) of a concrete cyclic action.
    pub orbit_sizes: Option<Vec<usize>>,
}

#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BicyclicSievingRequest {
    /// Coefficient matrix: `matrix[i][j]` is the coefficient of `q^i t^j`.
    pub matrix: Vec<Vec<BigIntCoefficientInput>>,
    /// Order `n1` of the cyclic group acting through `q`.
    #[serde(alias = "order1")]
    pub q_group_order: usize,
    /// Order `n2` of the cyclic group acting through `t`.
    #[serde(alias = "order2")]
    pub t_group_order: usize,
    /// Optional `n1 x n2` table of fixed-point counts `fix(g1^d1 g2^d2)`.
    pub fixed_table: Option<Vec<Vec<BigIntCoefficientInput>>>,
}

#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CyclicSievingFixedCountsInput {
    pub index: isize,
    pub order: usize,
    pub counts: Vec<BigIntCoefficientInput>,
}

#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CyclicSievingSequenceRequest {
    pub polynomials: Option<Vec<BigIntPolynomialInput>>,
    pub text: Option<String>,
    pub first_index: Option<isize>,
    /// Candidate order offsets (default `[-2, -1, 0, 1, 2, 3]`); every positive candidate order `first_index + position + offset` must be at most 10000, non-positive ones are skipped.
    #[serde(rename = "order_offsets", alias = "offsets")]
    pub offsets: Option<Vec<isize>>,
    pub fixed_counts: Option<Vec<CyclicSievingFixedCountsInput>>,
}

#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum EhrhartHstarMode {
    HstarToEhrhart,
    EhrhartToHstar,
}

#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct GenerateSequenceRequest {
    pub sequence: SequenceKind,
    pub max_n: usize,
}

#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct ListOeisSequencesRequest {
    pub include_experimental: Option<bool>,
    /// Case-insensitive substring of the catalog id or name.
    pub query: Option<String>,
    pub status: Option<String>,
    pub layout: Option<String>,
    /// Page size: default 50, at most 1000.
    pub limit: Option<usize>,
    pub offset: Option<usize>,
    /// Fields to return; default id, name, status. Use ["*"] for all metadata.
    pub fields: Option<Vec<String>>,
}

#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct GetOeisSequenceRequest {
    pub id: String,
    /// Include Mathematica, Python and Sage exports (default false).
    pub include_code: Option<bool>,
}

#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct GenerateOeisRowsRequest {
    pub id: String,
    #[serde(alias = "rows")]
    pub count: usize,
    #[serde(alias = "first_row")]
    pub from_index: Option<i64>,
    pub include_experimental: Option<bool>,
}

#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum SequenceKind {
    Eulerian,
    Narayana,
    TypeBEulerian,
    ChebyshevT,
    ChebyshevU,
    Hermite,
}

#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct GenerateRecurrenceRowsRequest {
    pub recurrence_json: RecurrenceJsonInput,
    #[serde(alias = "rows")]
    pub count: Option<usize>,
    #[serde(alias = "additional")]
    pub additional_count: Option<usize>,
}

/// A supplied `polytool.recurrence.v1` record to check against the
/// interlacing theorems.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RecurrenceTheoremsRequest {
    pub recurrence_json: RecurrenceJsonInput,
}

/// General proof search for a recurrence-defined sequence; only one
/// stage (catalog lifts) consults the bundled OEIS catalog. Final structural
/// closures compute preimages and prove them without lookup or attestations.
#[derive(Debug, Clone, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct DiscoverRecurrenceProofsRequest {
    /// False runs this request on one thread; results never depend on it.
    pub parallel: Option<bool>,
    /// A polytool.recurrence.v1 record, including seeds; exactly one source.
    pub recurrence_json: Option<RecurrenceJsonInput>,
    /// Bundled catalog id, using its recurrence indices and seeds.
    pub oeis_id: Option<String>,
    /// Summary by default; full restores the complete report unchanged.
    #[serde(default)]
    pub detail: Detail,
    /// RFC 6901 pointers into the full report, with one optional * segment.
    pub select: Option<Vec<String>>,
    /// Run the separate exact BKW refutation stage (default false).
    pub refute: Option<bool>,
    /// Induction-start retries, default 3; at most 16.
    #[serde(rename = "max_start_delay", alias = "maximum_start_delay")]
    pub maximum_start_delay: Option<usize>,
    /// Recurrence-finder configurations per pass of the
    /// alternative-representation stage, default 300; 0 disables it; at
    /// most 2000.
    #[serde(default)]
    pub max_representation_candidates: Option<usize>,
    /// Catalog families certified by the catalog-lift stage, default 6; 0
    /// disables it; at most 100. Also bounds each final structural closure
    /// stage, where the bound is capped at six.
    #[serde(default)]
    pub max_lift_candidates: Option<usize>,
    /// Coordinates x = a u + b tried by the affine-coordinate stage,
    /// default 8; 0 disables it; at most 64.
    #[serde(default)]
    pub max_affine_coordinates: Option<usize>,
}

/// Replay a complete general recurrence proof-discovery report.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct VerifyRecurrenceProofsRequest {
    /// A polytool.recurrence-proof-discovery.v1 report as JSON text.
    pub report_json: Option<String>,
    /// Stored report id; exactly one of report_json and report_id is required.
    pub report_id: Option<String>,
}

/// Report detail level; the full report's serialized fields remain unchanged.
#[derive(Debug, Clone, Copy, Default, Deserialize, Serialize, JsonSchema, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum Detail {
    #[default]
    Summary,
    Full,
}

#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ReadReportRequest {
    pub report_id: String,
    /// RFC 6901 pointers; one * segment expands array elements or object values.
    pub select: Option<Vec<String>>,
    /// Selected output budget, default 8192 bytes; between 128 and 65536.
    pub max_bytes: Option<usize>,
}

/// A supplied `polytool.recurrence.v1` record for the sequence `Q_n(y)` and
/// the bounds of the Veronese-section lift search.
#[derive(Debug, Clone, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct VeroneseSectionLiftsRequest {
    /// The sequence as a `polytool.recurrence.v1` record (for example
    /// `recurrence_json` from `find_recurrence`): constant coefficients in `n`,
    /// no derivative, alternating or inhomogeneous terms, a constant or no
    /// denominator, order at most 12.
    pub recurrence_json: RecurrenceJsonInput,
    /// Largest modulus `r` tried, 2 to 6 (default 4).
    pub max_modulus: Option<usize>,
    /// Number of parent rows checked exactly for real roots and one
    /// coefficient sign (default 12, at most 64).
    pub parent_rows: Option<usize>,
    /// Candidate parent characteristic polynomials tried per modulus
    /// (default 256, at most 4096).
    pub max_candidates: Option<usize>,
}

/// Certify one candidate Veronese-section lift of a sequence `Q_n(y)`.
#[derive(Debug, Clone, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CertifyVeroneseSectionLiftRequest {
    /// The sequence as a `polytool.recurrence.v1` record: homogeneous, no
    /// `(-1)^n` factors; index-dependent coefficients, derivatives on earlier
    /// rows and a denominator `f(n, y)` are allowed; order at most 12.
    pub recurrence_json: RecurrenceJsonInput,
    /// The candidate object: `{"modulus": r, "residue": j, "parent": <a
    /// polytool.recurrence.v1 record whose denominator is free of x>,
    /// "index_shift": s, "gauge": {"kind": "none"} | {"kind": "ratio",
    /// "numerator": [..], "denominator": [..], "initial_value": ".."} |
    /// {"kind": "closed", "numerator": [..], "denominator": [..]}}` with
    /// `2 <= r <= 4`, `|s| <= 4` and ascending exact rational strings in `n`.
    pub candidate: serde_json::Value,
    /// Rows compared exactly (default 16, at most 64).
    pub checked_rows: Option<usize>,
    /// Parent attestations `{"label", "recurrence", "first_index",
    /// "statement", "source"}` (at most 8); applied only to an identical
    /// parent record and reported as a conditional verdict.
    pub attestations: Option<Vec<serde_json::Value>>,
    /// Try the root-domain parent route (default true).
    pub try_root_domain: Option<bool>,
}

/// Structured recurrence-space request; the library validates the strict schema.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RecurrenceSpacesToolRequest {
    pub request: serde_json::Value,
}

#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct VerifyRecurrenceSpacesToolRequest {
    pub report: serde_json::Value,
    /// Optional independently supplied assumptions. Otherwise replay checks
    /// consistency with the assumptions embedded in the report.
    pub expected_request: Option<serde_json::Value>,
}

/// Structured coordinate-transformation request
/// (`polytool::recurrence::RecurrenceTransformRequest`); the library validates
/// the strict schema.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RecurrenceTransformToolRequest {
    pub request: serde_json::Value,
}

/// A `polytool.recurrence-transform.v1` report to replay exactly.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct VerifyRecurrenceTransformToolRequest {
    pub report: serde_json::Value,
}

/// Exact root-enclosure request
/// (`polytool::recurrence::RootEnclosureRequest`); the library validates the
/// strict schema.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RootEnclosuresToolRequest {
    pub request: serde_json::Value,
}

/// A matrix-orbit request or, with verify=true, a saved matrix-orbit report.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct MatrixOrbitToolRequest {
    pub request: serde_json::Value,
    #[serde(default)]
    pub verify: bool,
}

/// Structured implicit-transport request
/// (`polytool::recurrence::ImplicitTransformRequest`); the library validates
/// the strict schema.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RecurrenceImplicitToolRequest {
    pub request: serde_json::Value,
}

/// A `polytool.recurrence-implicit.v1` report to replay exactly.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct VerifyRecurrenceImplicitToolRequest {
    pub report: serde_json::Value,
}

/// A generating description (`polytool::recurrence::GeneratingDescription`)
/// to assess.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AssessGeneratingDescriptionToolRequest {
    pub description: serde_json::Value,
}

/// Input of `check_tnn_network`.  Give exactly one of `polynomials`, `text`
/// or `matrix`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TotallyNonnegativeNetworkRequest {
    /// Monic polynomial rows `P_0, P_1, ...` with `deg P_n = n` (ascending
    /// coefficients); `P_0 = 1` is prepended when the first row has degree 1.
    pub polynomials: Option<Vec<BigIntPolynomialInput>>,
    /// The same rows as newline-separated coefficient lists or expressions.
    pub text: Option<String>,
    /// Matrix rows instead of polynomials: a square lower-triangular matrix
    /// (every row as long as the number of rows) or triangular rows (row `n`
    /// has `n + 1` entries).  Shape errors then name the offending entry.
    pub matrix: Option<Vec<Vec<BigIntCoefficientInput>>>,
    /// Also compute and check the chain polynomials `p_0 = 1`,
    /// `p_n = t * sum_{k<n} r_{n,k} p_k` (default `false`).
    pub chain: Option<bool>,
}

/// Edge-weight domain of `recognize_brenti_strip_digraph`.
#[derive(Debug, Clone, Copy, Default, Deserialize, Serialize, JsonSchema, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum BrentiWeightsInput {
    /// Nonnegative rational weights (default).
    #[default]
    Rational,
    /// Nonnegative integer weights.
    Integer,
}

/// Input of `recognize_brenti_strip_digraph`.  Give exactly one of
/// `polynomials` or `text`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BrentiRecognitionRequest {
    /// Rows `P_1, P_2, ...` (or `P_0, P_1, ...` with `first_index = 0`),
    /// ascending coefficients.
    pub polynomials: Option<Vec<BigIntPolynomialInput>>,
    /// The same rows as newline-separated coefficient lists or expressions.
    pub text: Option<String>,
    /// Digraph row of the first polynomial: 1 (default, `P_0 = 1` implicit)
    /// or 0 (the first row must be `1`).
    #[serde(rename = "first_index", alias = "first_row_index")]
    pub first_row_index: Option<usize>,
    /// At most this many consecutive target heights per height (bounds the
    /// out-degree; default: no bound).
    pub max_target_span: Option<usize>,
    /// Rational (default) or integer edge weights.
    pub weights: Option<BrentiWeightsInput>,
    /// Budget on the partial supports visited (default and maximum
    /// 1000000).
    pub max_search_nodes: Option<usize>,
    /// Budget on the integer search for one column (default 10000, maximum
    /// 100000).
    pub max_integer_search_nodes: Option<usize>,
}

/// Input of `recognize_pf_network`.  Give exactly one of `polynomials` or
/// `text`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PfNetworkRequest {
    /// Rows `P_1, P_2, ...` (or `P_0, P_1, ...` with `first_index = 0`),
    /// ascending coefficients.
    pub polynomials: Option<Vec<BigIntPolynomialInput>>,
    /// The same rows as newline-separated coefficient lists or expressions.
    pub text: Option<String>,
    /// Network row of the first polynomial: 1 (default, `P_0 = 1` implicit)
    /// or 0 (the first row must be `1`).
    #[serde(rename = "first_index", alias = "first_row_index")]
    pub first_row_index: Option<usize>,
    /// Largest step length (default 3, maximum 8).
    pub max_step_length: Option<usize>,
    /// Largest rise (default 3, maximum 8).
    pub max_rise: Option<usize>,
    /// Rational (default) or integer edge weights.
    pub weights: Option<BrentiWeightsInput>,
    /// Budget on the column supports visited (default and maximum 1000000).
    pub max_search_nodes: Option<usize>,
    /// Budget on the integer search for one row (default 10000, maximum
    /// 100000).
    pub max_integer_search_nodes: Option<usize>,
}

/// Input of `check_left_production_matrix`.  Give exactly one of
/// `polynomials` or `text`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct LeftProductionRequest {
    /// Rows `P_1, P_2, ...` with `deg P_n = n` (or `P_0, P_1, ...` with
    /// `first_index = 0`), ascending coefficients.
    pub polynomials: Option<Vec<BigIntPolynomialInput>>,
    /// The same rows as newline-separated coefficient lists or expressions.
    pub text: Option<String>,
    /// Index of the first row: 1 (default, `P_0 = 1` is prepended) or 0.
    #[serde(rename = "first_index", alias = "first_row_index")]
    pub first_row_index: Option<usize>,
}

/// Structured representation-search request
/// (`polytool::recurrence::RepresentationSearchRequest`); the library
/// validates the strict schema.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RecurrenceRepresentationSearchToolRequest {
    pub request: serde_json::Value,
}

/// A `polytool.recurrence-representation-search.v1` report to replay exactly.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct VerifyRecurrenceRepresentationSearchToolRequest {
    pub report: serde_json::Value,
}

/// Input of `enumerate_real_rooted`: all real-rooted integer polynomials of
/// one degree with prescribed leading coefficients.  The fields mirror the
/// options of `polytool enumerate-real-rooted`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct EnumerateRealRootedRequest {
    /// Degree `n` of the polynomials, from 2 to 32.
    pub degree: usize,
    /// The first `t` leading coefficients `a_0, a_1, ..., a_(t-1)` in
    /// **descending** order (`3 <= t <= n + 1`, `a_0 != 0`; JSON integers or
    /// exact decimal strings of at most 256 bits).
    #[serde(alias = "leading_desc")]
    pub leading_coefficients_descending: Vec<BigIntCoefficientInput>,
    /// Stop after this many polynomials (default 500, maximum 2000).
    pub max_results: Option<usize>,
    /// Stop after this many search nodes (default 5000, maximum 25000).
    #[serde(alias = "max_nodes")]
    pub max_search_nodes: Option<u64>,
    /// Stop when a derivative-tower coefficient needs more than this many
    /// bits (default 1024, maximum 2048).
    pub max_coefficient_bits: Option<u64>,
}

/// Direct implicit-relation search request
/// (`polytool::recurrence::ImplicitRelationSearchRequest`); the library
/// validates the strict schema.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ImplicitRelationSearchToolRequest {
    pub request: serde_json::Value,
}

/// A `polytool.recurrence-implicit-search.v1` report to replay exactly.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct VerifyImplicitRelationSearchToolRequest {
    pub report: serde_json::Value,
}

/// Discovery request, or a saved report when verify=true.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct InterlacingRefinementToolRequest {
    pub request: serde_json::Value,
    #[serde(default)]
    pub verify: bool,
}
