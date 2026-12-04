//! List local OEIS records with the shared keyword reader.

use polytool::oeis::list_local_oeis_entries;
use std::path::Path;

pub(super) fn run(args: &[String]) {
    let arguments = crate::cli::arguments::Arguments::parse("oeis entries", args);
    let data = arguments.text("data");
    let json = arguments.switch("json");
    let mut keywords = Vec::new();
    for value in arguments.texts("keyword") {
        for keyword in value.split(',').map(str::trim) {
            if keyword.is_empty() || keyword.starts_with('-') {
                arguments.fail("keywords must be nonempty");
            }
            keywords.push(keyword.to_string());
        }
    }
    let Some(data) = data else {
        crate::input::usage_error("oeis entries", "--data DIR is required");
    };
    let entries = list_local_oeis_entries(Path::new(data), &keywords).unwrap_or_else(|error| {
        eprintln!("cannot list local OEIS entries: {error}");
        std::process::exit(2);
    });
    if json {
        println!("{}", serde_json::to_string_pretty(&entries).unwrap());
    } else {
        for id in entries {
            println!("{id}");
        }
    }
}
