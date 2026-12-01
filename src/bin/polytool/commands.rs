//! The command registry: every command's specification, in overview order.
//!
//! Each group of commands has a child module with its `CommandSpec`s (flags,
//! help text, examples, exit statuses); `search` holds the recurrence-search
//! flags shared by several commands. The types are in `cli::spec`.

mod convert;
mod developer;
mod exp_rows;
mod expansions;
mod families;
mod inspect;
mod networks;
mod oeis;
mod recurrence;
pub(crate) mod search;
mod sieving;
mod stability;

use crate::cli::spec::{option, positional, CommandSpec, FlagSpec, OutputKind, COMMAND};

/// Options accepted by every command, before or after the command name. They are
/// applied before the handler runs and are not passed to it.
pub(crate) const GLOBAL_FLAGS: &[FlagSpec] = &[
    option(
        "threads",
        "N|auto",
        "Threads for parallel work (auto: one per core; default: POLYTOOL_THREADS, else 1); \
results do not depend on it",
    )
    .heading("Global options"),
    option(
        "integer-encoding",
        "decimal|hex",
        "Text encoding of exact integers in JSON output and in coefficient-list and \
JSON input: decimal, or canonical hex (0x1f, -0xff, rationals 0x1/0x2); with hex the JSON \
schema identifier gains +hex",
    )
    .default("decimal")
    .choices(&["decimal", "hex"])
    .heading("Global options"),
];

/// `polytool completions <shell>`.
const COMPLETIONS: CommandSpec = CommandSpec {
    name: "completions",
    group: "Shell support",
    summary: "Generate shell completion (commands, subcommands, flags, topics)",
    description: "Print a completion script for bash, zsh or fish. It completes command \
names, nested subcommands, every flag, flag values with a fixed set of choices, and \
`polytool help <command|topic>`.",
    output: OutputKind::None,
    positionals: &[positional("SHELL", "Shell to generate for").choices(&["bash", "zsh", "fish"])],
    examples: &[
        "polytool completions bash > ~/.local/share/bash-completion/completions/polytool",
        "polytool completions zsh > \"${fpath[1]}/_polytool\"",
        "polytool completions fish > ~/.config/fish/completions/polytool.fish",
    ],
    exit_codes: &[(0, "script printed"), (2, "unknown shell")],
    run: Some(crate::cli::print_completions),
    ..COMMAND
};

pub(crate) const COMMANDS: &[CommandSpec] = &[
    inspect::REAL_ROOTED,
    stability::STABILITY,
    inspect::INTERLACING,
    inspect::INTERLACING_PROFILE,
    inspect::PROPERTIES,
    inspect::FAMILY_CHECK,
    inspect::COEFFICIENT_TESTS,
    inspect::ENUMERATE_REAL_ROOTED,
    inspect::ROOT_ENCLOSURES,
    inspect::RESULTANT,
    inspect::DISCRIMINANT,
    recurrence::SEQUENCE,
    exp_rows::EXP_ROWS,
    recurrence::RECURRENCE,
    recurrence::MATRIX_ORBIT,
    recurrence::INTERLACING_REFINE,
    recurrence::LEGACY_RECURRENCE_GENERATE,
    recurrence::LEGACY_RECURRENCE_TRANSFORM,
    recurrence::LEGACY_RECURRENCE_DEGREE,
    recurrence::LEGACY_RECURRENCE_PROVE,
    recurrence::LEGACY_RECURRENCE_THEOREMS,
    recurrence::LEGACY_RECURRENCE_VERONESE_LIFTS,
    recurrence::LEGACY_RECURRENCE_IMPLICIT,
    recurrence::LEGACY_RECURRENCE_SEARCH_REPRESENTATIONS,
    oeis::OEIS,
    families::FAMILIES,
    convert::CONVERT,
    expansions::GAMMA_EXPANSION,
    expansions::BERNSTEIN_EXPANSION,
    expansions::HSTAR_TO_EHRHART,
    expansions::EHRHART_TO_HSTAR,
    expansions::HSTAR_INEQUALITIES,
    expansions::STAPLEDON,
    sieving::CYCLIC_SIEVING,
    sieving::CYCLIC_SIEVING_SEQUENCE,
    sieving::BICYCLIC_SIEVING,
    networks::TNN_NETWORK,
    networks::BRENTI_RECOGNIZE,
    networks::PF_NETWORK,
    networks::LEFT_PRODUCTION,
    developer::BENCH,
    developer::BKW_SCOUT,
    developer::BKW,
    developer::PF_PENCIL,
    COMPLETIONS,
];

pub(crate) fn find(name: &str) -> Option<&'static CommandSpec> {
    COMMANDS.iter().find(|cmd| {
        cmd.name == name || cmd.aliases.contains(&name) || cmd.deprecated_aliases.contains(&name)
    })
}
