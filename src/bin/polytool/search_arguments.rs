//! The recurrence-search options read from a command's arguments: the
//! `commands::search::RECURRENCE_SEARCH` group and the budget, verbosity,
//! prefilter and Laurent flags of `recurrence find`, `oeis add` and
//! `bench recurrence-fixtures` (each command declares the subset it offers;
//! options a command does not declare are never present).

use crate::cli::arguments::Arguments;
use crate::commands::search::RECURRENCE_SEARCH;
use polytool::recurrence::{AdaptiveSearchBudget, AdaptiveSearchOptions};

/// Options outside the `RECURRENCE_SEARCH` group that also shape a search.
const OTHER_SEARCH_OPTIONS: [&str; 7] = [
    "max-candidates",
    "max-work",
    "verbose",
    "modular-prefilter",
    "no-modular-prefilter",
    "no-laurent",
    "max-laurent-power",
];

/// Apply the search options given in `arguments` on top of `search` and
/// `budget` (the command's defaults); returns whether any was given.
///
/// An inhomogeneous or denominator bound also switches that search on; of
/// `--modular-prefilter` and `--no-modular-prefilter` the last one given wins.
pub(crate) fn apply_search_arguments(
    arguments: &Arguments<'_>,
    search: &mut AdaptiveSearchOptions,
    budget: &mut AdaptiveSearchBudget,
) -> bool {
    let set = |target: &mut usize, name: &str| arguments.set(name, target);
    set(&mut search.skip_prefix, "skip-prefix");
    set(&mut search.min_rec_len, "min-recurrence-length");
    set(&mut search.max_rec_len, "max-recurrence-length");
    set(&mut search.min_var_deg, "min-variable-degree");
    set(&mut search.max_var_deg, "max-variable-degree");
    set(&mut search.min_idx_deg, "min-index-degree");
    set(&mut search.max_idx_deg, "max-index-degree");
    set(&mut search.min_diff_deg, "min-derivative-order");
    set(&mut search.max_diff_deg, "max-derivative-order");
    set(&mut search.min_margin, "min-equation-margin");
    set(&mut search.fit_extra_rows, "fit-extra-rows");
    set(&mut search.max_laurent_x_power, "max-laurent-power");

    const INHOMOGENEOUS_BOUNDS: [&str; 4] = [
        "min-inhomogeneous-variable-degree",
        "max-inhomogeneous-variable-degree",
        "min-inhomogeneous-index-degree",
        "max-inhomogeneous-index-degree",
    ];
    set(&mut search.min_inhomo_var_deg, INHOMOGENEOUS_BOUNDS[0]);
    set(&mut search.max_inhomo_var_deg, INHOMOGENEOUS_BOUNDS[1]);
    set(&mut search.min_inhomo_idx_deg, INHOMOGENEOUS_BOUNDS[2]);
    set(&mut search.max_inhomo_idx_deg, INHOMOGENEOUS_BOUNDS[3]);
    if arguments.switch("try-inhomogeneous")
        || INHOMOGENEOUS_BOUNDS
            .iter()
            .any(|name| arguments.switch(name))
    {
        search.try_inhomogeneous = true;
    }

    const DENOMINATOR_BOUNDS: [&str; 2] = [
        "max-denominator-variable-degree",
        "max-denominator-index-degree",
    ];
    set(&mut search.max_denom_var_deg, DENOMINATOR_BOUNDS[0]);
    set(&mut search.max_denom_idx_deg, DENOMINATOR_BOUNDS[1]);
    if arguments.switch("try-denominator")
        || DENOMINATOR_BOUNDS.iter().any(|name| arguments.switch(name))
    {
        search.try_denominator = true;
    }

    if arguments.switch("try-alternating-sign") {
        search.try_alternating_sign = true;
    }
    if arguments.switch("no-held-out-rows") {
        search.no_verify = true;
    }
    if arguments.switch("no-laurent") {
        search.try_laurent = false;
    }
    if arguments.switch("verbose") {
        search.verbose = true;
    }
    match arguments.last_of(&["modular-prefilter", "no-modular-prefilter"]) {
        Some("modular-prefilter") => search.modular_prefilter = true,
        Some(_) => search.modular_prefilter = false,
        None => {}
    }
    if let Some(limit) = arguments.value("max-candidates") {
        budget.max_candidates = Some(limit);
    }
    if let Some(limit) = arguments.value("max-work") {
        budget.max_work = Some(limit);
    }
    RECURRENCE_SEARCH
        .flags
        .iter()
        .map(|flag| flag.name)
        .chain(OTHER_SEARCH_OPTIONS)
        .any(|name| arguments.switch(name))
}

/// Apply search options written as command-line text (a fixture manifest's
/// `suggested_args`, which may use the deprecated spellings) on top of
/// `search`.
pub(crate) fn search_options_from_text(
    text: &str,
    search: &mut AdaptiveSearchOptions,
) -> Result<(), String> {
    let mut tokens = Vec::new();
    let mut words = text.split_whitespace();
    while let Some(word) = words.next() {
        let given = word
            .strip_prefix("--")
            .ok_or_else(|| format!("unsupported fixture search option `{word}`"))?;
        let flag = RECURRENCE_SEARCH
            .flags
            .iter()
            .find(|flag| flag.name == given || flag.deprecated.contains(&given))
            .ok_or_else(|| format!("unsupported fixture search option `{word}`"))?;
        tokens.push(format!("--{}", flag.name));
        if flag.value.is_some() {
            let value = words
                .next()
                .ok_or_else(|| format!("{word} expects a value"))?;
            flag.kind
                .check(value)
                .map_err(|error| format!("{word}: {error}, got '{value}'"))?;
            tokens.push(value.to_string());
        }
    }
    let arguments = Arguments::parse("recurrence find", &tokens);
    apply_search_arguments(&arguments, search, &mut AdaptiveSearchBudget::unbounded());
    Ok(())
}
