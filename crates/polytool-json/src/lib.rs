//! JSON conversions of the Polytool reports and requests that the front ends read and write.
//!
//! `Serialize::serialize` and `Deserialize::deserialize` are generic over the serializer and
//! the deserializer, so their code is generated in every crate that converts a value with
//! `serde_json`. The command-line program, the MCP server and the web application convert the
//! same large reports (proof discovery, certificates, recurrence searches), which made serde
//! code about four fifths of their compile time and memory. This crate generates that code
//! once: the front ends call the non-generic methods of [`ToJson`] and [`FromJson`]
//! implemented here instead of `serde_json::to_value::<T>` or `serde_json::from_str::<T>`.
//! It is a separate crate rather than part of the layer crates so that each type, and every
//! type nested in it, is compiled once instead of once per layer, and so that the code is
//! compiled next to the front ends instead of on the serial path through the layers.
//!
//! Every method returns exactly what the `serde_json` function it names returns. A type
//! implements only the conversions that a front end uses with dedicated code; the remaining
//! methods are the generic defaults, which are correct but compiled where they are called.
//!
//! [`replay`] is the one replay entry point of the front ends: the registry of the report
//! schemas and a verifier that dispatches on a report's `schema` key.
//!
//! ```
//! use polytool::recurrence::RecurrenceJson;
//! use polytool_json::{FromJson, ToJson};
//!
//! let text = r#"{"schema":"polytool.recurrence.v1","first_index":0,
//!     "initial_polynomials":[["1"]],"recurrence":{"terms":[{"offset":1,"deriv_order":0,
//!     "sign":"none","coeff":{"coeffs":[["0","1"]]}}]}}"#;
//! let record = RecurrenceJson::from_json_str(text).unwrap();
//! assert_eq!(record.to_json_string().unwrap(), serde_json::to_string(&record).unwrap());
//! assert_eq!(
//!     record.to_json_string_pretty().unwrap(),
//!     serde_json::to_string_pretty(&record).unwrap()
//! );
//! let value = record.to_json_value().unwrap();
//! assert_eq!(value, serde_json::to_value(&record).unwrap());
//! assert_eq!(RecurrenceJson::from_json_value(value).unwrap(), record);
//! ```

pub mod combinatorics_wire;
pub mod replay;

use combinatorics_wire::{CyclicSieving, CyclicSievingProfile, HStarInequalities};
use polytool_proofs::bkw::certified::CertificationReport;
use polytool_proofs::bkw::effective::{EffectiveBkwReport, EffectiveBkwRequest};
use polytool_proofs::exponential_rows::{
    BlockWeightSpec, ExponentialRowsReport, ExponentialRowsRequest,
};
use polytool_proofs::families::{FamilyOeisExport, FamilyProofStatus};
use polytool_proofs::oeis::OeisText;
use polytool_proofs::recurrence::{
    DescriptionAssessment, GeneratingDescription, ImplicitRelationSearchReport,
    ImplicitRelationSearchRequest, ImplicitTransformReport, InterlacingRefinementReport,
    InterlacingRefinementRequest, LeadingCoefficientCertificate, MatrixOrbitReport,
    MatrixOrbitRequest, RecurrenceJson, RecurrenceProofDiscoveryReport, RecurrenceProofSummary,
    RecurrenceRepresentations, RecurrenceSpaceRequest, RecurrenceSpaces, RecurrenceTransformReport,
    RecurrenceTransformRequest, RepresentationSearchReport, RepresentationSearchRequest,
    RootEnclosureReport, RootEnclosureRequest, VeroneseParentAttestation, VeroneseSectionCandidate,
    VeroneseSectionCertification, VeroneseSectionLiftReport,
};
use polytool_proofs::renewal::{RecurrenceTheoremMatch, RecurrenceTheoremReport};
use polytool_proofs::wire::{
    CoefficientTests, Indexed, InterlacingDocument, InterlacingPair, InterlacingProfile,
    ItemsDocument, PolynomialProperties,
};
use serde::de::DeserializeOwned;
use serde::Serialize;
use serde_json::ser::{CompactFormatter, Formatter, PrettyFormatter};
use serde_json::{Error, Value};
use std::io;

/// Serialization to JSON.
pub trait ToJson: Serialize {
    /// The value of `serde_json::to_value(self)`.
    fn to_json_value(&self) -> Result<Value, Error> {
        serde_json::to_value(self)
    }

    /// The text of `serde_json::to_string(self)`.
    fn to_json_string(&self) -> Result<String, Error> {
        self.to_json_text(false)
    }

    /// The text of `serde_json::to_string_pretty(self)`.
    fn to_json_string_pretty(&self) -> Result<String, Error> {
        self.to_json_text(true)
    }

    /// Compact (`pretty == false`) or pretty JSON text, through one serializer.
    #[doc(hidden)]
    fn to_json_text(&self, pretty: bool) -> Result<String, Error> {
        write_json_text(self, pretty)
    }
}

/// Deserialization from JSON.
pub trait FromJson: DeserializeOwned {
    /// The value of `serde_json::from_str(text)`.
    fn from_json_str(text: &str) -> Result<Self, Error> {
        serde_json::from_str(text)
    }

    /// The value of `serde_json::from_value(value)`.
    fn from_json_value(value: Value) -> Result<Self, Error> {
        serde_json::from_value(value)
    }
}

/// The compact or the pretty formatter of `serde_json`, chosen at run time, so that one
/// serializer instantiation writes both forms. Only the methods that `PrettyFormatter`
/// overrides are delegated; the others are the shared trait defaults.
enum TextFormatter {
    Compact(CompactFormatter),
    Pretty(PrettyFormatter<'static>),
}

macro_rules! delegate_formatter_method {
    ($($method:ident($($argument:ident: $type:ty),*);)*) => {$(
        #[inline]
        fn $method<W>(&mut self, writer: &mut W $(, $argument: $type)*) -> io::Result<()>
        where
            W: ?Sized + io::Write,
        {
            match self {
                TextFormatter::Compact(formatter) => formatter.$method(writer $(, $argument)*),
                TextFormatter::Pretty(formatter) => formatter.$method(writer $(, $argument)*),
            }
        }
    )*};
}

impl Formatter for TextFormatter {
    delegate_formatter_method! {
        begin_array();
        end_array();
        begin_array_value(first: bool);
        end_array_value();
        begin_object();
        end_object();
        begin_object_key(first: bool);
        begin_object_value();
        end_object_value();
    }
}

/// `serde_json::to_string` or `serde_json::to_string_pretty`, with one serializer type.
fn write_json_text<T: Serialize + ?Sized>(value: &T, pretty: bool) -> Result<String, Error> {
    // The initial capacity of `serde_json::to_vec`.
    let mut writer = Vec::with_capacity(128);
    let formatter = if pretty {
        TextFormatter::Pretty(PrettyFormatter::new())
    } else {
        TextFormatter::Compact(CompactFormatter)
    };
    value.serialize(&mut serde_json::Serializer::with_formatter(
        &mut writer,
        formatter,
    ))?;
    Ok(String::from_utf8(writer).expect("serde_json writes UTF-8"))
}

/// The `ToJson` method that a conversion name stands for.
macro_rules! to_json_method {
    (value) => {
        #[inline(never)]
        fn to_json_value(&self) -> Result<Value, Error> {
            serde_json::to_value(self)
        }
    };
    (text) => {
        #[inline(never)]
        fn to_json_text(&self, pretty: bool) -> Result<String, Error> {
            write_json_text(self, pretty)
        }
    };
}

/// The `FromJson` method that a conversion name stands for.
macro_rules! from_json_method {
    (str) => {
        #[inline(never)]
        fn from_json_str(text: &str) -> Result<Self, Error> {
            serde_json::from_str(text)
        }
    };
    (value) => {
        #[inline(never)]
        fn from_json_value(value: Value) -> Result<Self, Error> {
            serde_json::from_value(value)
        }
    };
}

/// `Type: to(conversions...), from(conversions...);` implements the listed conversions as
/// non-generic (`#[inline(never)]`) methods, so their serde code is generated here.
macro_rules! json_conversions {
    ($($type:ty: to($($to:ident),*), from($($from:ident),*);)*) => {$(
        impl ToJson for $type {
            $(to_json_method!($to);)*
        }
        impl FromJson for $type {
            $(from_json_method!($from);)*
        }
    )*};
}

/// `Type: to(conversions...);` for types that are only written.
macro_rules! to_json_conversions {
    ($($type:ty: to($($to:ident),*);)*) => {$(
        impl ToJson for $type {
            $(to_json_method!($to);)*
        }
    )*};
}

/// `Type: from(conversions...);` for types that are only read.
macro_rules! from_json_conversions {
    ($($type:ty: from($($from:ident),*);)*) => {$(
        impl FromJson for $type {
            $(from_json_method!($from);)*
        }
    )*};
}

// The conversions each front end uses (`text` covers compact and pretty text).
json_conversions! {
    RecurrenceJson: to(value, text), from(str, value);
    ExponentialRowsReport: to(value, text), from(str, value);
    ImplicitRelationSearchReport: to(value), from(str, value);
    ImplicitTransformReport: to(value), from(str, value);
    InterlacingRefinementReport: to(value), from(str, value);
    LeadingCoefficientCertificate: to(text), from(str, value);
    RecurrenceSpaces: to(value), from(str, value);
    RecurrenceTransformReport: to(value), from(str, value);
    RepresentationSearchReport: to(value), from(str, value);
    RootEnclosureReport: to(value, text), from(str, value);
    CertificationReport: to(value, text), from(str, value);
    EffectiveBkwReport: to(text), from(str, value);
    MatrixOrbitReport: to(value), from(str, value);
    RecurrenceProofDiscoveryReport: to(value, text), from(str, value);
    RecurrenceTheoremReport: to(value, text), from(str, value);
}

to_json_conversions! {
    Value: to(value, text);
    FamilyOeisExport: to(value);
    OeisText: to(text);
    DescriptionAssessment: to(value);
    RecurrenceRepresentations: to(value, text);
    RecurrenceProofSummary: to(value);
    RecurrenceTheoremMatch: to(value);
    VeroneseSectionCertification: to(value);
    VeroneseSectionLiftReport: to(value, text);
    ItemsDocument<Indexed<PolynomialProperties>>: to(value, text);
    ItemsDocument<Indexed<CoefficientTests>>: to(value, text);
    ItemsDocument<Indexed<InterlacingProfile>>: to(value, text);
    InterlacingDocument: to(value, text);
    Indexed<PolynomialProperties>: to(value, text);
    InterlacingPair: to(value, text);
    ItemsDocument<Indexed<HStarInequalities>>: to(value, text);
    ItemsDocument<Indexed<CyclicSieving>>: to(value, text);
    CyclicSievingProfile: to(value, text);
}

from_json_conversions! {
    ExponentialRowsRequest: from(str, value);
    BlockWeightSpec: from(str);
    FamilyProofStatus: from(value);
    GeneratingDescription: from(str, value);
    ImplicitRelationSearchRequest: from(str, value);
    InterlacingRefinementRequest: from(str, value);
    RecurrenceSpaceRequest: from(str, value);
    RecurrenceTransformRequest: from(str, value);
    RepresentationSearchRequest: from(str, value);
    RootEnclosureRequest: from(str, value);
    EffectiveBkwRequest: from(str);
    MatrixOrbitRequest: from(str, value);
    VeroneseParentAttestation: from(value);
    VeroneseSectionCandidate: from(value);
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    /// Nested arrays and objects, empty ones, escapes and numbers of every kind.
    fn document() -> Value {
        json!({
            "schema": "polytool.test.v1",
            "empty_array": [],
            "empty_object": {},
            "rows": [[1, -2, 3.5], [], [{"a": null, "b": [true, false]}]],
            "text": "quote \" backslash \\ newline \n tab \t unicode \u{2603}",
            "nested": {"z": {"y": {"x": [0, {"w": []}]}}},
            "large": 18446744073709551615u64,
            "negative": -9223372036854775808i64,
        })
    }

    #[test]
    fn text_matches_serde_json_byte_for_byte() {
        let value = document();
        assert_eq!(
            value.to_json_string().unwrap(),
            serde_json::to_string(&value).unwrap()
        );
        assert_eq!(
            value.to_json_string_pretty().unwrap(),
            serde_json::to_string_pretty(&value).unwrap()
        );
        for item in value.as_object().unwrap().values() {
            assert_eq!(
                item.to_json_string_pretty().unwrap(),
                serde_json::to_string_pretty(item).unwrap()
            );
        }
    }

    #[test]
    fn a_report_matches_serde_json() {
        let text = r#"{"schema":"polytool.recurrence.v1","first_index":0,
            "initial_polynomials":[["1"]],"recurrence":{"terms":[{"offset":1,"deriv_order":0,
            "sign":"none","coeff":{"coeffs":[["0","1"]]}}]}}"#;
        let record = RecurrenceJson::from_json_str(text).unwrap();
        let report = RecurrenceTheoremReport::for_supplied(&record).unwrap();
        assert_eq!(
            report.to_json_string_pretty().unwrap(),
            serde_json::to_string_pretty(&report).unwrap()
        );
        assert_eq!(
            report.to_json_string().unwrap(),
            serde_json::to_string(&report).unwrap()
        );
        assert_eq!(
            report.to_json_value().unwrap(),
            serde_json::to_value(&report).unwrap()
        );
        let parsed = RecurrenceTheoremReport::from_json_str(&report.to_json_string().unwrap());
        assert_eq!(parsed.unwrap(), report);
    }

    #[test]
    fn errors_match_serde_json() {
        let text = r#"{"schema":"polytool.recurrence.v1","first_index":"zero"}"#;
        assert_eq!(
            RecurrenceJson::from_json_str(text).unwrap_err().to_string(),
            serde_json::from_str::<RecurrenceJson>(text)
                .unwrap_err()
                .to_string()
        );
        let value: Value = serde_json::from_str(text).unwrap();
        assert_eq!(
            RecurrenceJson::from_json_value(value.clone())
                .unwrap_err()
                .to_string(),
            serde_json::from_value::<RecurrenceJson>(value)
                .unwrap_err()
                .to_string()
        );
    }
}
