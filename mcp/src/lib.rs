//! Model Context Protocol server exposing the exact polytool library.
//!
//! [`PolynomialToolsServer`] implements the MCP tools; the request and
//! response types below are their JSON schemas.  Exact integers and rationals
//! are serialized as strings.

pub mod command_line;
mod enumeration;
mod exponential_rows;
pub use exponential_rows::ExponentialRowsToolRequest;
mod families;
mod family;
pub use families::{GenerateFamilyRowsRequest, GetFamilyRequest, ListFamiliesRequest};
mod limits;
pub mod parallel_setting;
mod parsing;
mod planar_network;
mod recurrence_options;
mod report_cache;
mod report_items;
mod report_store;
mod requests;
mod responses;
mod server;
mod stability;
pub use stability::StabilityUnivariateRequest;
#[cfg(test)]
mod tests;
#[cfg(test)]
mod tests_budgets;
#[cfg(test)]
mod tests_cli_parity;
#[cfg(test)]
mod tests_report_cache;
#[cfg(test)]
mod tests_validation;
mod theorems;

pub use report_store::ReportStoreConfig;
pub use requests::EnumerateRealRootedRequest;
pub use requests::RecurrenceTheoremsRequest;
pub use requests::{
    AssessGeneratingDescriptionToolRequest, RecurrenceImplicitToolRequest,
    VerifyRecurrenceImplicitToolRequest,
};
pub use requests::{
    BicyclicSievingRequest, BigIntCoefficientInput, BigIntPolynomialBatchInput,
    BigIntPolynomialInput, BigIntPolynomialPairRequest, BrentiRecognitionRequest,
    BrentiWeightsInput, CheckPolynomialFamilyRequest, CyclicSievingFixedCountsInput,
    CyclicSievingRequest, CyclicSievingSequenceRequest, EhrhartHstarMode, EhrhartHstarRequest,
    FamilyCheckOptions, FindRecurrenceRequest, GenerateOeisRowsRequest,
    GenerateRecurrenceRowsRequest, GenerateSequenceRequest, GetOeisSequenceRequest,
    HStarInequalitiesRequest, LaceCheckRequest, ListOeisSequencesRequest, RationalCoefficientInput,
    RecurrenceSearchOptionsInput, RecurrenceSpacesToolRequest, SequenceKind,
    TotallyNonnegativeNetworkRequest, VerifyRecurrenceSpacesToolRequest,
};
pub use requests::{
    Detail, DiscoverRecurrenceProofsRequest, ReadReportRequest, VerifyRecurrenceProofsRequest,
};
pub use requests::{LeftProductionRequest, PfNetworkRequest};
pub use requests::{
    RecurrenceRepresentationSearchToolRequest, VerifyRecurrenceRepresentationSearchToolRequest,
};
pub use requests::{
    RecurrenceTransformToolRequest, RootEnclosuresToolRequest, VerifyRecurrenceTransformToolRequest,
};
pub use responses::{
    BicyclicSievingResponse, BigIntNormalizedPolynomial, BigIntParsePolynomialItem,
    BrentiRecognitionOptionsItem, BrentiRecognitionResponse, ChainInterlacingItem,
    ChainPolynomialItem, ChainPolynomialsItem, CheckPolynomialFamilyResponse,
    CoefficientCriterionItem, CoefficientInequalityCheckItem, CoefficientTestsItem,
    CoefficientTestsResponse, CyclicSievingPowerCheckItem, CyclicSievingReportItem,
    CyclicSievingResponse, CyclicSievingSequenceItemResponse, CyclicSievingSequenceResponse,
    DecompositionItem, DecompositionReport, DecompositionResponse, DiscriminantItem,
    DiscriminantResponse, DisplayedPolynomial, EhrhartHstarResponse, FamilyPolynomialReport,
    FindRecurrenceResponse, GenerateOeisRowsResponse, GenerateRecurrenceRowsResponse,
    GenerateSequenceResponse, GetOeisSequenceResponse, HStarInequalitiesItem,
    HStarInequalitiesResponse, HStarInequalityCheckItem, InterlacingPairItem,
    InterlacingPairResult, InterlacingProfileItem, InterlacingProfileResponse,
    InterlacingSequenceResponse, LaceCheckResponse, ListOeisSequencesResponse, MagicBasisReport,
    NegativeMinorItem, OeisPolynomialRow, OeisSequenceSummary, OrbitDecompositionItem,
    OrbitSizeEntryItem, OrbitSizesCheckItem, ParsePolynomialItem, ParsePolynomialsResponse,
    PolynomialPropertiesItem, PolynomialPropertiesResponse, RealRootsItem, RealRootsResponse,
    RecurrenceSearchStatus, ResidueClassItem, ResultantResponse, RootOfUnityEvaluationItem,
    StripDigraphEdgeItem, StripDigraphItem, TotallyNonnegativeFailureItem,
    TotallyNonnegativeNetworkResponse,
};
pub use responses::{
    EnumerateRealRootedLimits, EnumerateRealRootedResponse, EnumerateRealRootedStats,
};
pub use responses::{
    LeftProductionResponse, PfNetworkItem, PfNetworkOptionsItem, PfNetworkResponse,
    PfNetworkStepItem, ProductionNetworkItem, RationalNegativeMinorItem,
};
pub use server::PolynomialToolsServer;

/// Deprecated name of [`TotallyNonnegativeNetworkRequest`].
#[deprecated(
    since = "0.6.0",
    note = "renamed to `TotallyNonnegativeNetworkRequest`"
)]
pub type TnnNetworkRequest = TotallyNonnegativeNetworkRequest;

/// Deprecated name of [`TotallyNonnegativeNetworkResponse`].
#[deprecated(
    since = "0.6.0",
    note = "renamed to `TotallyNonnegativeNetworkResponse`"
)]
pub type TnnNetworkResponse = TotallyNonnegativeNetworkResponse;

/// Deprecated name of [`TotallyNonnegativeFailureItem`].
#[deprecated(since = "0.6.0", note = "renamed to `TotallyNonnegativeFailureItem`")]
pub type TnnFailureItem = TotallyNonnegativeFailureItem;

/// MCP package version and the library's build-time source revision.
///
/// Source archives without Git metadata report `unknown`.
pub fn build_version() -> String {
    format!(
        "{} (git {})",
        env!("CARGO_PKG_VERSION"),
        polytool::version::build_git_commit().unwrap_or("unknown")
    )
}
