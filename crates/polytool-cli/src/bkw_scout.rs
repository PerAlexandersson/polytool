//! `polytool bkw-scout`: numerical BKW equal-modulus scouting.

use crate::cli::arguments::Arguments;
use crate::json_out::json_string;
use polytool::*;

pub(crate) fn cmd_bkw_scout(args: &[String]) {
    let arguments = Arguments::parse("bkw-scout", args);
    let mut options = BkwScoutOptions::default();
    let symbol_input = arguments.text("symbol").map(str::to_string);
    if let Some(values) = arguments.occurrences("box").last() {
        let corner = |index: usize, name: &str| parse_f64_arg(name, &values[index]);
        options.re_min = corner(0, "--box re_min");
        options.re_max = corner(1, "--box re_max");
        options.im_min = corner(2, "--box im_min");
        options.im_max = corner(3, "--box im_max");
    }
    // `--grid N` sets both directions; a later per-direction option wins.
    if let Some(name) = arguments.last_of(&["grid", "real-grid-points"]) {
        arguments.set(name, &mut options.grid_re);
    }
    if let Some(name) = arguments.last_of(&["grid", "imaginary-grid-points"]) {
        arguments.set(name, &mut options.grid_im);
    }
    arguments.set("top", &mut options.max_results);
    if arguments.switch("include-real-axis") {
        options.include_real_axis = true;
    }
    arguments.set("min-imaginary-part", &mut options.min_imaginary_abs);
    match arguments.last_of(&["refine-steps", "no-refine"]) {
        Some("no-refine") => options.refine_steps = 0,
        Some(_) => arguments.set("refine-steps", &mut options.refine_steps),
        None => {}
    }
    arguments.set("tolerance", &mut options.root_options.tolerance);
    arguments.set("max-iterations", &mut options.root_options.max_iterations);
    let format = match arguments.last_of(&["json", "format"]) {
        Some("json") => "json".to_string(),
        Some(_) => arguments.text("format").unwrap_or("text").to_string(),
        None => "text".to_string(),
    };
    let print_mathematica = arguments.switch("mathematica");
    if print_mathematica {
        crate::cli::warn_deprecated("bkw-scout", "--mathematica", "--format mathematica");
    }

    if !matches!(format.as_str(), "text" | "json" | "mathematica") {
        eprintln!("Unknown output format: {format}; expected text, json or mathematica.");
        std::process::exit(2);
    }
    if options.re_min > options.re_max || options.im_min > options.im_max {
        eprintln!("Invalid box: lower bounds must be <= upper bounds.");
        std::process::exit(2);
    }
    if options.grid_re == 0 || options.grid_im == 0 || options.max_results == 0 {
        eprintln!("Grid sizes and --top must be positive.");
        std::process::exit(2);
    }
    if !(options.re_max - options.re_min).is_finite()
        || !(options.im_max - options.im_min).is_finite()
        || !(options.re_max + options.re_min).is_finite()
        || !(options.im_max + options.im_min).is_finite()
    {
        eprintln!("Box endpoints overflow grid arithmetic; choose a smaller box.");
        std::process::exit(2);
    }
    if options.min_imaginary_abs < 0.0 {
        eprintln!("--min-imaginary-part must be nonnegative.");
        std::process::exit(2);
    }
    if options.root_options.tolerance <= 0.0 || options.root_options.max_iterations == 0 {
        eprintln!("--tolerance and --max-iterations must be positive.");
        std::process::exit(2);
    }

    let input = match symbol_input {
        Some(s) => s,
        None => match crate::input::read_command_input("BKW symbol from stdin") {
            Ok(input) => input,
            Err(error) => {
                eprintln!("{error}");
                std::process::exit(2);
            }
        },
    };
    let symbol = match BkwSymbol::parse_z_coefficient_symbol(&input) {
        Ok(symbol) => symbol,
        Err(e) => {
            eprintln!("{}", e);
            std::process::exit(2);
        }
    };
    if format == "mathematica" {
        println!("{}", symbol.mathematica_equal_modulus_query());
        return;
    }

    let scout = symbol.scout_equal_modulus_locus_with_failures(&options);
    if let Some((x, error)) = &scout.failures.first {
        eprintln!(
            "bkw-scout: the root computation failed at {} point(s), which were skipped; \
             first at x = {x}: {error}",
            scout.failures.count
        );
    }
    let candidates = scout.candidates;
    match format.as_str() {
        "text" => print_bkw_text(&symbol, &options, &candidates),
        "json" => {
            if !candidates.iter().all(candidate_has_finite_json_fields) {
                eprintln!("Numerical scout produced non-finite results; cannot emit JSON. Try a smaller box or a different symbol.");
                std::process::exit(2);
            }
            print_bkw_json(&symbol, &options, &candidates, print_mathematica);
        }
        other => {
            eprintln!("Unknown output format: {}", other);
            std::process::exit(2);
        }
    }

    if print_mathematica && format == "text" {
        println!();
        println!("Mathematica exact equal-modulus skeleton:");
        println!("{}", symbol.mathematica_equal_modulus_query());
    }
}

fn parse_f64_arg(name: &str, value: &str) -> f64 {
    value
        .parse::<f64>()
        .ok()
        .filter(|value| value.is_finite())
        .unwrap_or_else(|| {
            eprintln!(
                "{} expects a finite floating-point number, got '{}'.",
                name, value
            );
            std::process::exit(2);
        })
}

fn candidate_has_finite_json_fields(candidate: &BkwScoutCandidate) -> bool {
    [
        candidate.x.re,
        candidate.x.im,
        candidate.relative_modulus_gap,
        candidate.log_modulus_gap,
        candidate.root_residual,
    ]
    .iter()
    .all(|value| value.is_finite())
        && candidate
            .dominance_ratio
            .is_none_or(|value| value.is_finite() || value == f64::INFINITY)
        && candidate.roots_by_modulus.iter().all(|root| {
            [root.root.re, root.root.im, root.modulus]
                .iter()
                .all(|value| value.is_finite())
        })
}

fn print_bkw_text(symbol: &BkwSymbol, options: &BkwScoutOptions, candidates: &[BkwScoutCandidate]) {
    println!("BKW equal-modulus scout");
    println!("Symbol: F(x,z) = {}", symbol.format_symbol());
    println!(
        "Box: Re(x) in [{:.6}, {:.6}], Im(x) in [{:.6}, {:.6}], grid {} x {}",
        options.re_min,
        options.re_max,
        options.im_min,
        options.im_max,
        options.grid_re,
        options.grid_im
    );
    println!(
        "Candidates: {} (ranked by dominant-root relative modulus gap)",
        candidates.len()
    );
    if candidates.is_empty() {
        println!("No candidate points found.  Try a larger box or finer grid.");
        return;
    }
    for (rank, candidate) in candidates.iter().enumerate() {
        let dominance = candidate
            .dominance_ratio
            .map(|r| format!("{:.6e}", r))
            .unwrap_or_else(|| "n/a".to_string());
        println!(
            "{}. x = {}   gap = {:.6e}   log_gap = {:.6e}   dominance(second/third) = {}",
            rank + 1,
            candidate.x,
            candidate.relative_modulus_gap,
            candidate.log_modulus_gap,
            dominance
        );
        println!(
            "   degree_at_x = {}, converged = {}, iterations = {}, residual = {:.3e}",
            candidate.z_degree_at_x,
            candidate.converged,
            candidate.iterations,
            candidate.root_residual
        );
        if let Some((left, right)) = candidate.tied_roots() {
            println!(
                "   tied roots: z{} = {} (|z|={:.12}), z{} = {} (|z|={:.12})",
                left.index, left.root, left.modulus, right.index, right.root, right.modulus
            );
        }
        let root_line = candidate
            .roots_by_modulus
            .iter()
            .map(|root| format!("z{}:{} |.|={:.6}", root.index, root.root, root.modulus))
            .collect::<Vec<_>>()
            .join("; ");
        println!("   roots by modulus: {}", root_line);
    }
    println!();
    println!(
        "{}",
        concat!(
            "Scout warning: this ranks numerical equal-modulus candidates only; ",
            "it does not prove BKW dominance, amplitude nonvanishing, ",
            "or eventual non-real-rootedness."
        )
    );
}

fn print_bkw_json(
    symbol: &BkwSymbol,
    options: &BkwScoutOptions,
    candidates: &[BkwScoutCandidate],
    mathematica: bool,
) {
    println!("{{");
    println!("  \"symbol\": {:?},", symbol.format_symbol());
    println!(
        "  \"box\": {{\"re_min\": {}, \"re_max\": {}, \"im_min\": {}, \"im_max\": {}}},",
        options.re_min, options.re_max, options.im_min, options.im_max
    );
    println!(
        "  \"grid\": {{\"re\": {}, \"im\": {}}},",
        options.grid_re, options.grid_im
    );
    println!("  \"candidates\": [");
    for (i, candidate) in candidates.iter().enumerate() {
        let comma = if i + 1 == candidates.len() { "" } else { "," };
        println!("    {{");
        println!(
            "      \"x\": {{\"re\": {}, \"im\": {}}},",
            candidate.x.re, candidate.x.im
        );
        println!("      \"z_degree_at_x\": {},", candidate.z_degree_at_x);
        println!(
            "      \"relative_modulus_gap\": {},",
            candidate.relative_modulus_gap
        );
        println!("      \"log_modulus_gap\": {},", candidate.log_modulus_gap);
        match candidate.dominance_ratio {
            Some(ratio) if ratio.is_finite() => println!("      \"dominance_ratio\": {},", ratio),
            Some(_) => println!("      \"dominance_ratio\": \"Infinity\","),
            None => println!("      \"dominance_ratio\": null,"),
        }
        println!("      \"root_residual\": {},", candidate.root_residual);
        println!("      \"converged\": {},", candidate.converged);
        println!("      \"iterations\": {},", candidate.iterations);
        println!("      \"roots_by_modulus\": [");
        for (j, root) in candidate.roots_by_modulus.iter().enumerate() {
            let root_comma = if j + 1 == candidate.roots_by_modulus.len() {
                ""
            } else {
                ","
            };
            println!(
                "        {{\"index\": {}, \"re\": {}, \"im\": {}, \"modulus\": {}}}{}",
                root.index, root.root.re, root.root.im, root.modulus, root_comma
            );
        }
        println!("      ]");
        println!("    }}{}", comma);
    }
    println!("  ],");
    if mathematica {
        println!(
            "  \"mathematica\": {},",
            json_string(&symbol.mathematica_equal_modulus_query())
        );
    }
    println!(
        "{}",
        concat!(
            "  \"warning\": \"numerical scout only; dominance and BKW ",
            "amplitude conditions are not certified\""
        )
    );
    println!("}}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn non_finite_results_cannot_reach_json_numeric_fields() {
        let symbol = BkwSymbol::from_z_coefficients(vec![vec![1], vec![0], vec![1]])
            .expect("quadratic symbol");
        let options = BkwScoutOptions {
            grid_re: 1,
            grid_im: 1,
            include_real_axis: true,
            refine_steps: 0,
            ..BkwScoutOptions::default()
        };
        let candidate = symbol.scout_equal_modulus_locus(&options).remove(0);
        assert!(candidate_has_finite_json_fields(&candidate));
        let mut altered = candidate.clone();
        altered.root_residual = f64::NAN;
        assert!(!candidate_has_finite_json_fields(&altered));
        let mut altered = candidate.clone();
        altered.roots_by_modulus[0].root.re = f64::INFINITY;
        assert!(!candidate_has_finite_json_fields(&altered));
        let mut altered = candidate;
        // The existing JSON convention represents this case as "Infinity".
        altered.dominance_ratio = Some(f64::INFINITY);
        assert!(candidate_has_finite_json_fields(&altered));
        for value in [f64::NAN, f64::NEG_INFINITY] {
            altered.dominance_ratio = Some(value);
            assert!(!candidate_has_finite_json_fields(&altered));
        }
    }
}
