//! `polytool oeis`: list, describe and generate bundled OEIS families; add new
//! families to the catalog data file and re-check entries against OEIS data.

mod add;
mod catalog_file;
mod check;
mod entries;
mod evidence;
mod rows;
mod sha256;
mod source;
mod supplied;

pub(crate) fn cmd_oeis(args: &[String]) {
    let Some((subcommand, rest)) = args.split_first() else {
        crate::input::usage_error("oeis", "expected an OEIS subcommand");
    };
    match subcommand.as_str() {
        "rows" => rows::run(rest),
        "entries" => entries::run(rest),
        "list" | "generate" => crate::families::cmd_families(args),
        "info" => {
            let mut args = args.to_vec();
            args[0] = "show".into();
            crate::families::cmd_families(&args)
        }
        "add" => add::cmd_oeis_add(rest),
        "check" => check::cmd_oeis_check(rest),
        "evidence" => evidence::cmd_oeis_evidence(rest),
        other => {
            crate::input::usage_error("oeis", &format!("unknown oeis subcommand: {other}"));
        }
    }
}
