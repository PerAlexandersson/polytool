//! Typed access to a command's normalized arguments.
//!
//! The clap front end (`cli::run`) validates every option against the
//! command's [`CommandSpec`] and hands the handler canonical tokens: `--name`
//! followed by the option's values, switches as `--name`, positional values on
//! their own, in command-line order, and a subcommand's name followed by its
//! own tokens.  [`Arguments`] reads those tokens back with the same
//! specification, so handlers ask for values by name instead of walking the
//! token list:
//!
//! - [`Arguments::switch`]: whether a switch was given;
//! - [`Arguments::text`] and [`Arguments::value`]: the last occurrence of an
//!   option (as text or parsed), the rule every command follows;
//! - [`Arguments::texts`] and [`Arguments::occurrences`]: every occurrence of
//!   a repeatable option, in order;
//! - [`Arguments::positionals`] and [`Arguments::subcommand`].
//!
//! A positional value that itself starts with `--` (`polytool stability --
//! --t`) is preceded by the token [`POSITIONAL_ESCAPE`], so it is never read
//! as an option.
//!
//! Values whose [`ValueKind`](crate::cli::spec::ValueKind) is numeric were
//! checked by the parser, so [`Arguments::value`] only fails for a value that
//! does not fit the handler's type; it then exits with a usage error, like the
//! parser does.

use crate::cli::spec::{CommandSpec, OutputKind};
use crate::input::{usage_error, OutputFormat};
use std::str::FromStr;

/// The token that `cli::normalize` puts before a positional value starting
/// with `--`: the next token is a positional value, not an option.
pub(crate) const POSITIONAL_ESCAPE: &str = "--";

/// One argument, in command-line order.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Item<'a> {
    /// An option or switch: canonical name (without dashes) and its values.
    Option { name: &'a str, values: &'a [String] },
    /// A positional value.
    Positional(&'a str),
}

/// The normalized arguments of one command (see the module documentation).
pub(crate) struct Arguments<'a> {
    path: String,
    items: Vec<Item<'a>>,
    positionals: Vec<&'a str>,
    subcommand: Option<(&'static CommandSpec, &'a [String])>,
}

impl<'a> Arguments<'a> {
    /// Read the tokens of the command `path` (`"properties"`, `"oeis add"`;
    /// a retired top-level name such as `recurrence-generate` has the same
    /// options as its replacement).
    ///
    /// # Panics
    ///
    /// When `path` does not name a declared command (a programming error).
    pub(crate) fn parse(path: &str, tokens: &'a [String]) -> Self {
        let mut words = path.split_whitespace();
        let first = words.next().unwrap_or_default();
        let mut spec = crate::commands::find(first)
            .unwrap_or_else(|| panic!("`{path}` is not a declared command"));
        for word in words {
            spec = spec
                .find_subcommand(word)
                .unwrap_or_else(|| panic!("`{path}` is not a declared command"));
        }
        Self::with_spec(spec, path.to_string(), tokens)
    }

    fn with_spec(spec: &'static CommandSpec, path: String, tokens: &'a [String]) -> Self {
        let mut arguments = Self {
            path,
            items: Vec::new(),
            positionals: Vec::new(),
            subcommand: None,
        };
        let mut index = 0;
        while index < tokens.len() {
            let token = tokens[index].as_str();
            if token == POSITIONAL_ESCAPE {
                if let Some(value) = tokens.get(index + 1) {
                    arguments.items.push(Item::Positional(value));
                    arguments.positionals.push(value);
                }
                index += 2;
            } else if let Some(name) = token.strip_prefix("--") {
                let arity = arity(spec, name).unwrap_or_else(|| {
                    panic!("`{token}` is not an option of `{}`", arguments.path)
                });
                let end = (index + 1 + arity).min(tokens.len());
                arguments.items.push(Item::Option {
                    name,
                    values: &tokens[index + 1..end],
                });
                index = end;
            } else if let Some(sub) = spec.find_subcommand(token) {
                arguments.subcommand = Some((sub, &tokens[index + 1..]));
                break;
            } else {
                arguments.items.push(Item::Positional(token));
                arguments.positionals.push(token);
                index += 1;
            }
        }
        arguments
    }

    /// Exit with a usage error pointing at this command's help page.
    pub(crate) fn fail(&self, message: &str) -> ! {
        usage_error(&self.path, message)
    }

    /// Unwrap `result` or exit with its error as a usage error.
    pub(crate) fn or_fail<T, E: std::fmt::Display>(&self, result: Result<T, E>) -> T {
        result.unwrap_or_else(|error| self.fail(&error.to_string()))
    }

    /// Every argument in command-line order (for options whose effect
    /// depends on their position relative to positional values).
    pub(crate) fn items(&self) -> &[Item<'a>] {
        &self.items
    }

    /// The option occurrences `(name, values)` in order.
    fn options(&self) -> impl DoubleEndedIterator<Item = (&'a str, &'a [String])> + '_ {
        self.items.iter().filter_map(|item| match *item {
            Item::Option { name, values } => Some((name, values)),
            Item::Positional(_) => None,
        })
    }

    /// Whether the switch (or option) `name` was given at least once.
    pub(crate) fn switch(&self, name: &str) -> bool {
        self.options().any(|(given, _)| given == name)
    }

    /// The value of the last occurrence of the option `name`.
    pub(crate) fn text(&self, name: &str) -> Option<&'a str> {
        self.options()
            .rev()
            .find(|(given, _)| *given == name)
            .and_then(|(_, values)| values.first())
            .map(String::as_str)
    }

    /// The values of every occurrence of the one-value option `name`, in order.
    pub(crate) fn texts(&self, name: &str) -> Vec<&'a str> {
        self.occurrences(name)
            .filter_map(|values| values.first().map(String::as_str))
            .collect()
    }

    /// The values of every occurrence of the option `name`, in order (for
    /// options taking several values per occurrence).
    pub(crate) fn occurrences<'s>(
        &'s self,
        name: &'s str,
    ) -> impl Iterator<Item = &'a [String]> + 's {
        self.options()
            .filter(move |(given, _)| *given == name)
            .map(|(_, values)| values)
    }

    /// The last value of the option `name` parsed as `T`, or a usage error
    /// naming the option and the value.
    pub(crate) fn value<T: FromStr>(&self, name: &str) -> Option<T> {
        let text = self.text(name)?;
        Some(text.parse().unwrap_or_else(|_| {
            self.fail(&format!(
                "--{name} expects {}, got '{text}'",
                expected::<T>()
            ))
        }))
    }

    /// Overwrite `target` with the last value of the option `name`, if given.
    pub(crate) fn set<T: FromStr>(&self, name: &str, target: &mut T) {
        if let Some(value) = self.value(name) {
            *target = value;
        }
    }

    /// [`Self::value`] with a default.
    pub(crate) fn value_or<T: FromStr>(&self, name: &str, default: T) -> T {
        self.value(name).unwrap_or(default)
    }

    /// The canonical name of the last given option among `names` (for
    /// options where the later one overrides the earlier, such as a mode
    /// switch followed by the opposite one).
    pub(crate) fn last_of(&self, names: &[&str]) -> Option<&'a str> {
        self.options()
            .rev()
            .find(|(given, _)| names.contains(given))
            .map(|(given, _)| given)
    }

    /// The positional values, in order.
    pub(crate) fn positionals(&self) -> &[&'a str] {
        &self.positionals
    }

    /// The subcommand, if one was given, with its own arguments.
    pub(crate) fn subcommand(&self) -> Option<(&'static str, Arguments<'a>)> {
        let (spec, tokens) = self.subcommand?;
        Some((
            spec.name,
            Self::with_spec(spec, format!("{} {}", self.path, spec.name), tokens),
        ))
    }

    /// Text or JSON output of a command whose output kind is a JSON switch
    /// (the front end has turned `--format json` into `--json`).
    pub(crate) fn output_format(&self) -> OutputFormat {
        if self.switch("json") {
            OutputFormat::Json
        } else {
            OutputFormat::Text
        }
    }
}

/// What a value of type `T` looks like, for error messages.
fn expected<T>() -> &'static str {
    match std::any::type_name::<T>() {
        "usize" | "u8" | "u16" | "u32" | "u64" | "u128" => "a nonnegative integer",
        "isize" | "i8" | "i16" | "i32" | "i64" | "i128" => "an integer",
        "f32" | "f64" => "a finite decimal number",
        _ => "a valid value",
    }
}

/// Number of values the option `name` takes, or `None` if the command does
/// not accept it.  The universal `--json` and `--format` are passed through
/// by the front end when the command offers structured output.
fn arity(spec: &CommandSpec, name: &str) -> Option<usize> {
    if let Some((flag, _)) = spec.all_flags().find(|(flag, _)| flag.name == name) {
        return Some(if flag.value.is_some() {
            flag.arity.max(1)
        } else {
            0
        });
    }
    match (name, spec.output) {
        (_, OutputKind::None) => None,
        ("json", _) => Some(0),
        ("format", OutputKind::Formats { .. }) => Some(1),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tokens(words: &[&str]) -> Vec<String> {
        words.iter().map(ToString::to_string).collect()
    }

    #[test]
    fn every_command_parses_its_own_flags() {
        fn visit(spec: &'static CommandSpec, path: String) {
            let mut words = Vec::new();
            for (flag, _) in spec.all_flags() {
                words.push(format!("--{}", flag.name));
                for _ in 0..flag.arity {
                    words.push("1".to_string());
                }
            }
            let arguments = Arguments::with_spec(spec, path.clone(), &words);
            for (flag, _) in spec.all_flags() {
                assert!(arguments.switch(flag.name), "{path}: --{}", flag.name);
                if flag.arity == 1 {
                    assert_eq!(
                        arguments.text(flag.name),
                        Some("1"),
                        "{path}: --{}",
                        flag.name
                    );
                }
            }
            assert!(arguments.positionals().is_empty(), "{path}");
            for sub in spec.subcommands {
                visit(sub, format!("{path} {}", sub.name));
            }
        }
        for spec in crate::commands::COMMANDS {
            visit(spec, spec.name.to_string());
        }
    }

    #[test]
    fn last_occurrence_wins_and_repeats_accumulate() {
        let words = tokens(&["generate", "A008292", "--count", "3", "--count", "5"]);
        let arguments = Arguments::parse("oeis", &words);
        let (name, generate) = arguments.subcommand().expect("subcommand");
        assert_eq!(name, "generate");
        assert_eq!(generate.path, "oeis generate");
        assert_eq!(generate.value::<usize>("count"), Some(5));
        assert_eq!(generate.texts("count"), ["3", "5"]);
        assert_eq!(generate.positionals(), ["A008292"]);
    }

    #[test]
    fn values_may_start_with_a_dash() {
        let words = tokens(&["--q-group-order", "-3"]);
        let arguments = Arguments::parse("bicyclic-sieving", &words);
        assert_eq!(arguments.text("q-group-order"), Some("-3"));
    }
}
