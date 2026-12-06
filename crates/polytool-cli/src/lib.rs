//! CLI for polytool: real-rootedness, interlacing, recurrence search.
//!
//! Reads polynomials from stdin as comma-separated integer coefficients
//! in ascending degree order, one polynomial per line.
//!
//! Each subcommand (or closely related group) lives in its own module;
//! `input`, `json_out` and `help` hold the shared input parsing, JSON
//! fragments and help text.
//!
//! The `polytool` binary (`src/main.rs`) only calls [`main`]. The command
//! code is this library so that its unit tests build once, as library tests,
//! and a new Git commit (which changes the version stamp) rebuilds only this
//! package, not the `polytool` library. The library is not a stable API: use
//! the `polytool` crate for computations and the binary for the command line.

mod bench;
mod bench_jobs;
mod bench_kernels;
mod bench_real_rootedness;
mod bicyclic_sieving;
mod bkw_certify;
mod bkw_dominance;
mod bkw_effective;
mod bkw_scout;
mod brenti_recognize;
mod cli;
mod coefficient_tests;
mod commands;
mod convert;
mod cyclic_sieving;
mod cyclic_sieving_sequence;
mod ehrhart;
mod enumerate_real_rooted;
mod exp_rows;
mod expansion;
mod families;
mod family_check;
mod input;
mod interlacing;
mod interlacing_refine;
mod json_out;
mod left_production;
mod matrix_orbit;
mod oeis;
mod pf_network;
mod pf_pencil;
mod properties;
mod recurrence;
mod recurrence_degree;
mod recurrence_implicit;
mod recurrence_input;
mod recurrence_prove;
mod recurrence_search_representations;
mod recurrence_theorems;
mod recurrence_transform;
mod recurrence_veronese_lifts;
mod resultant;
mod root_enclosures;
mod row_output;
mod search_arguments;
mod sequence;
mod stability;
mod stapledon;
mod tnn_network;
mod verify;

use crate::bench::cmd_bench;
use crate::bicyclic_sieving::cmd_bicyclic_sieving;
use crate::bkw_scout::cmd_bkw_scout;
use crate::brenti_recognize::cmd_brenti_recognize;
use crate::coefficient_tests::cmd_coefficient_tests;
use crate::cyclic_sieving::cmd_cyclic_sieving;
use crate::cyclic_sieving_sequence::cmd_cyclic_sieving_sequence;
use crate::ehrhart::{cmd_ehrhart_to_hstar, cmd_hstar_inequalities, cmd_hstar_to_ehrhart};
use crate::enumerate_real_rooted::cmd_enumerate_real_rooted;
use crate::expansion::{cmd_bernstein_expansion, cmd_gamma_expansion};
use crate::family_check::cmd_family_check;
use crate::input::usage_error;
use crate::interlacing::{cmd_interlacing, cmd_interlacing_profile};
use crate::left_production::cmd_left_production;
use crate::oeis::cmd_oeis;
use crate::pf_network::cmd_pf_network;
use crate::pf_pencil::cmd_pf_pencil;
use crate::properties::{cmd_properties, cmd_real_rooted};
use crate::recurrence::{cmd_recurrence, cmd_recurrence_generate, cmd_recurrence_tree};
use crate::recurrence_implicit::cmd_recurrence_implicit;
use crate::recurrence_search_representations::cmd_recurrence_search_representations;
use crate::recurrence_theorems::cmd_recurrence_theorems;
use crate::recurrence_transform::cmd_recurrence_transform;
use crate::recurrence_veronese_lifts::cmd_recurrence_veronese_lifts;
use crate::resultant::{cmd_discriminant, cmd_resultant};
use crate::root_enclosures::cmd_root_enclosures;
use crate::sequence::cmd_sequence;
use crate::stapledon::cmd_stapledon;
use crate::tnn_network::cmd_tnn_network;

/// Exit quietly when stdout is closed early (e.g. `polytool ... | head`).
///
/// Rust ignores `SIGPIPE`, so `println!` panics with "failed printing to
/// stdout: Broken pipe". Treat exactly that panic as the conventional
/// SIGPIPE exit status 141 and keep the default report for every other panic.
fn exit_quietly_on_broken_pipe() {
    let default_hook = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |info| {
        let message = info
            .payload()
            .downcast_ref::<String>()
            .map(String::as_str)
            .or_else(|| info.payload().downcast_ref::<&str>().copied())
            .unwrap_or("");
        if message.contains("failed printing to stdout") && message.contains("Broken pipe") {
            std::process::exit(141);
        }
        default_hook(info);
    }));
}

/// The version line of `polytool --version` and of the top-level help:
/// this package's version and the Git commit stamped by `polytool-version`.
pub(crate) fn build_version() -> String {
    polytool_version::format_version(
        env!("CARGO_PKG_VERSION"),
        polytool_version::build_git_commit(),
    )
}

/// Run the `polytool` command line on the process arguments and exit.
pub fn main() {
    exit_quietly_on_broken_pipe();
    let args: Vec<String> = std::env::args().skip(1).collect();
    let Some((first, rest)) = args.split_first() else {
        crate::cli::print_top_level_help(&mut std::io::stderr());
        std::process::exit(1);
    };
    match first.as_str() {
        "-V" | "--version" => {
            if !rest.is_empty() {
                usage_error("", "--version does not accept additional arguments");
            }
            println!("{}", crate::build_version());
        }
        "-h" | "--help" => {
            if !rest.is_empty() {
                usage_error(
                    "",
                    "--help does not accept additional arguments; use `polytool help <command>`",
                );
            }
            crate::cli::print_top_level_help(&mut std::io::stdout());
        }
        "help" => crate::cli::run_help(rest),
        _ => crate::cli::run(&args),
    }
}
