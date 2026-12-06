//! Thin CLI adapter over the family catalog library.
mod generate;
use crate::cli::arguments::Arguments;
use crate::input::usage_error;
use polytool::families::*;
use polytool_json::ToJson;
use serde_json::json;
use std::io::Write;

pub(crate) fn cmd_families(args: &[String]) {
    let fail = |e: &str| -> ! { usage_error("families", e) };
    let parent = Arguments::parse("families", args);
    let Some((action, arguments)) = parent.subcommand() else {
        fail("expected list, show, generate, export-oeis or validate")
    };
    let fail = |e: &str| -> ! { arguments.fail(e) };
    let family = || {
        let id = arguments
            .positionals()
            .first()
            .copied()
            .unwrap_or_else(|| fail("missing family ID"));
        arguments.or_fail(by_id(id))
    };
    if action == "generate" {
        generate::run(&arguments);
        return;
    }
    let bfile = arguments.text("bfile");
    let lean_export = arguments.text("lean-export");
    let output = match action {
        "validate" => {
            let records = arguments.or_fail(catalog());
            validate_catalog(&records).unwrap_or_else(|e| fail(&e.to_string()));
            if let Some(path) = lean_export {
                let text = std::fs::read_to_string(path).unwrap_or_else(|e| fail(&e.to_string()));
                let declarations = serde_json::from_str::<Vec<FamilyLeanDeclaration>>(&text)
                    .unwrap_or_else(|e| fail(&e.to_string()));
                validate_lean_declarations(&records, &declarations)
                    .unwrap_or_else(|e| fail(&e.to_string()));
            }
            json!({"schema":"polytool.families-validation.v1","valid":true,"count":records.len()})
        }
        "list" => {
            let fields = arguments
                .text("fields")
                .map(|s| s.split(',').map(str::to_owned).collect::<Vec<_>>());
            let page = arguments.or_fail(list_families(FamilyListOptions {
                query: arguments.text("query").unwrap_or(""),
                generator_status: arguments.text("generator-status"),
                proof_status: arguments.text("proof-status"),
                layout: arguments.text("layout"),
                fields: fields.as_deref(),
                offset: arguments.value("offset").unwrap_or(0),
                limit: arguments.value("limit"),
            }));
            if !arguments.switch("json") {
                for row in &page.items {
                    if fields.is_some() {
                        println!("{}", serde_json::to_string(row).unwrap());
                    } else {
                        println!(
                            "{}\t{}",
                            row["id"].as_str().unwrap(),
                            row["title"].as_str().unwrap()
                        );
                    }
                }
                return;
            }
            serde_json::to_value(page).unwrap()
        }
        "show" => arguments.or_fail(family().detail(arguments.switch("include-code"))),
        "export-oeis" => {
            let count = arguments.value("count").unwrap_or(12);
            if !(1..=512).contains(&count) {
                fail("count must be 1..512");
            }
            let export = export_oeis(family(), count).unwrap_or_else(|e| fail(&e.to_string()));
            if let Some(path) = bfile {
                let mut file = std::fs::OpenOptions::new()
                    .write(true)
                    .create_new(true)
                    .open(path)
                    .unwrap_or_else(|e| fail(&e.to_string()));
                file.write_all(export.bfile.as_bytes())
                    .unwrap_or_else(|e| fail(&e.to_string()));
            }
            if !arguments.switch("json") {
                println!(
                    "{}\n# oeis-contributions TOML skeleton\n{}",
                    export.blocks, export.proposal_toml
                );
                return;
            }
            export.to_json_value().unwrap()
        }
        _ => fail("unknown families command"),
    };
    println!("{}", serde_json::to_string(&output).unwrap());
}
