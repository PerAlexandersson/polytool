//! The OEIS layer of Polytool: the bundled catalog of polynomial triangles.
//!
//! [`oeis`] holds the catalog generated from `data/oeis-catalog.jsonl` (one accessor per
//! A-number, recurrences, evidence and b-file offsets), [`families`] the bundled family
//! sidecars, [`rows_document`] the exact row documents, [`row_checks`] the row checks
//! shared by the CLI and the MCP server, and [`wire`] the JSON documents both front ends
//! write for those checks. Most users depend on the `polytool` facade, which
//! re-exports every layer at the same paths.

// The layer below, re-exported at the same paths.
pub use polytool_core::*;

pub mod families;
pub mod oeis;
pub mod row_checks;
pub mod rows_document;
pub mod wire;
