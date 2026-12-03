//! Thin CLI adapter over the family catalog library.
use crate::cli::arguments::Arguments;
use crate::input::usage_error;
use polytool::families::*;
use polytool_json::{FromJson, ToJson};
use serde_json::json;
use std::io::Write;

pub(crate) fn cmd_families(args: &[String]) {
    let fail = |e: &str| -> ! { usage_error("families", e) };
    let parent = Arguments::parse("families", args);
    let Some((action, arguments)) = parent.subcommand() else {
        fail("expected list, show, generate, export-oeis or validate")
    };
    let fail = |e: &str| -> ! { arguments.fail(e) };
    let id = arguments.positionals().first().map(|id| id.to_uppercase());
    let count = match arguments.value::<usize>("count") {
        Some(n) if (1..=512).contains(&n) => n,
        Some(_) => fail("count must be 1..512"),
        None if action == "export-oeis" => 12,
        None => 8,
    };
    let format = match arguments.last_of(&["json", "format"]) {
        Some("json") => "json",
        Some(_) => arguments.text("format").unwrap_or_default(),
        None if action == "show" => "json",
        None => "rows",
    };
    let query = arguments.text("query").unwrap_or_default().to_lowercase();
    let status = arguments.text("status");
    let bfile = arguments.text("bfile");
    let lean_export = arguments.text("lean-export");
    if let Some(status) = status {
        FamilyProofStatus::from_json_value(json!(status))
            .unwrap_or_else(|_| fail("unknown proof status"));
    }
    let records = catalog().unwrap_or_else(|e| fail(&e.to_string()));
    let output = match action {
        "validate" => {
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
            let entries:Vec<_>=records.iter().filter(|r|query.is_empty() || r.id.to_lowercase().contains(&query) || r.title.to_lowercase().contains(&query))
                .filter(|r|status.is_none_or(|s|serde_json::to_value(r.real_rootedness.status).unwrap()==s))
                .map(|r|json!({"id":r.id,"title":r.title,"status":r.real_rootedness.status,"interlacing":r.interlacing.status,"degree_pattern":r.degree_pattern,"lean":r.real_rootedness.lean,"models":r.models})).collect();
            if format != "json" {
                for r in &entries {
                    println!(
                        "{}\t{}\t{}",
                        r["id"].as_str().unwrap(),
                        r["status"].as_str().unwrap(),
                        r["title"].as_str().unwrap()
                    );
                }
                return;
            }
            json!({"schema":"polytool.families.v1","count":entries.len(),"families":entries})
        }
        "show" | "generate" | "export-oeis" => {
            let id = id.unwrap_or_else(|| fail("missing family ID"));
            let r = records
                .iter()
                .find(|r| r.id == id)
                .unwrap_or_else(|| fail("unknown family ID"));
            match action {
                "show" => json!({"schema":"polytool.family.v1","family":r}),
                "generate" => {
                    let rows = r
                        .generate_rows(count)
                        .unwrap_or_else(|e| fail(&e.to_string()));
                    if format != "json" {
                        if format == "terms" {
                            println!(
                                "{}",
                                rows.into_iter().flatten().collect::<Vec<_>>().join(", ")
                            );
                        } else {
                            for row in rows {
                                println!("{}", row.join(", "));
                            }
                        }
                        return;
                    }
                    json!({"schema":"polytool.family-rows.v1","id":r.id,"first_row":r.first_row,"rows":rows})
                }
                _ => {
                    let export = export_oeis(r, count).unwrap_or_else(|e| fail(&e.to_string()));
                    if let Some(path) = bfile {
                        let mut file = std::fs::OpenOptions::new()
                            .write(true)
                            .create_new(true)
                            .open(path)
                            .unwrap_or_else(|e| fail(&e.to_string()));
                        file.write_all(export.bfile.as_bytes())
                            .unwrap_or_else(|e| fail(&e.to_string()));
                    }
                    if format != "json" {
                        println!(
                            "{}\n# oeis-contributions TOML skeleton\n{}",
                            export.blocks, export.proposal_toml
                        );
                        return;
                    }
                    export.to_json_value().unwrap()
                }
            }
        }
        _ => fail("unknown families command"),
    };
    println!("{}", serde_json::to_string(&output).unwrap());
}
