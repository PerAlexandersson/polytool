//! Generate exponential-family rows and run exact checks in process.
use crate::cli::arguments::Arguments;
use crate::input::usage_error;
use polytool::exponential_rows::*;
use polytool_json::{FromJson, ToJson};

fn spec(value: &str) -> Result<BlockWeightSpec, String> {
    if value.starts_with('{') {
        return BlockWeightSpec::from_json_str(value).map_err(|e| e.to_string());
    }
    if value == "none" {
        return Ok(BlockWeightSpec::Sizes { sizes: vec![] });
    }
    if let Some(s) = value.strip_prefix("sizes:") {
        return Ok(BlockWeightSpec::Sizes {
            sizes: if s.is_empty() {
                vec![]
            } else {
                s.split(',')
                    .map(|r| r.parse().map_err(|_| "invalid size".to_string()))
                    .collect::<Result<_, _>>()?
            },
        });
    }
    if let Some(s) = value.strip_prefix("tail:") {
        return Ok(BlockWeightSpec::Tail {
            minimum: s.parse().map_err(|_| "invalid tail minimum")?,
        });
    }
    if let Some(s) = value.strip_prefix("weights:") {
        return Ok(BlockWeightSpec::Finite {
            weights: s.split(',').map(str::to_string).collect(),
        });
    }
    polytool::power_series::SeriesExpression::parse(value).map_err(|e| e.to_string())?;
    Ok(BlockWeightSpec::SeriesExpression {
        expression: value.into(),
    })
}
fn rows(value: &str) -> Result<Vec<usize>, String> {
    let parse = |s: &str| {
        s.parse::<usize>()
            .map_err(|_| "invalid row index".to_string())
    };
    if let Some((lo, hi)) = value.split_once("..=") {
        let (lo, hi) = (parse(lo)?, parse(hi)?);
        if lo > hi || hi == usize::MAX || hi - lo > 1_000_000 {
            return Err("invalid or excessive row range".into());
        }
        return Ok((lo..=hi).collect());
    }
    value.split(',').map(parse).collect()
}
pub(crate) fn cmd_exp_rows(args: &[String]) {
    let fail = |e: &str| -> ! { usage_error("exp-rows", e) };
    let arguments = Arguments::parse("exp-rows", args);
    let request = arguments.text("input").map(|path| {
        if path == "-" {
            std::io::read_to_string(std::io::stdin()).unwrap_or_else(|e| fail(&e.to_string()))
        } else {
            std::fs::read_to_string(path).unwrap_or_else(|e| fail(&e.to_string()))
        }
    });
    let unmarked = arguments
        .text("unmarked")
        .map(|value| spec(value).unwrap_or_else(|e| fail(&e)));
    let marked = arguments
        .text("marked")
        .map(|value| spec(value).unwrap_or_else(|e| fail(&e)));
    let indices = arguments
        .text("rows")
        .map(|value| rows(value).unwrap_or_else(|e| fail(&e)));
    let check = match arguments.text("check") {
        Some("real-rooted") => ExponentialRowCheck::RealRooted,
        Some("interlacing") => ExponentialRowCheck::Interlacing,
        Some("first-failure") => ExponentialRowCheck::FirstFailure,
        _ => ExponentialRowCheck::None,
    };
    let summary = arguments.switch("summary");
    let json = arguments.switch("json");
    let verify = arguments.switch("verify");
    if verify {
        let saved = ExponentialRowsReport::from_json_str(
            request
                .as_deref()
                .unwrap_or_else(|| fail("--verify requires --input")),
        )
        .unwrap_or_else(|e| fail(&e.to_string()));
        let replay =
            check_exponential_rows(&saved.request).unwrap_or_else(|e| fail(&e.to_string()));
        if replay != saved {
            fail("report does not replay");
        }
        println!(
            "{}",
            if json {
                "{\"verified\":true}"
            } else {
                "Exact report replay verified"
            }
        );
        return;
    }
    let request = if let Some(text) = request {
        if unmarked.is_some()
            || marked.is_some()
            || indices.is_some()
            || check != ExponentialRowCheck::None
            || summary
        {
            fail("--input is exclusive with family, rows, check and summary options");
        }
        ExponentialRowsRequest::from_json_str(&text).unwrap_or_else(|e| fail(&e.to_string()))
    } else {
        ExponentialRowsRequest {
            family: ExponentialFamily {
                unmarked: unmarked.unwrap_or(BlockWeightSpec::Sizes { sizes: vec![] }),
                marked: marked.unwrap_or_else(|| fail("--marked is required")),
            },
            rows: indices.unwrap_or_else(|| fail("--rows is required")),
            check,
            summary,
            finite_rank: vec![],
        }
    };
    let report = check_exponential_rows(&request).unwrap_or_else(|e| fail(&e.to_string()));
    if json {
        println!("{}", report.to_json_string().expect("serializable report"));
    } else {
        for row in &report.rows {
            println!(
                "n={}: {} degree={} real_rooted={}",
                row.index,
                row.coefficients
                    .as_ref()
                    .map(|r| r.join(", "))
                    .unwrap_or_default(),
                degree_label(row.degree),
                verdict_label(row.real_rooted, "not checked")
            );
        }
        for pair in &report.interlacing {
            println!(
                "{} -> {}: forward={}, reverse={}",
                pair.left_index,
                pair.right_index,
                verdict_label(pair.forward, "not applicable"),
                verdict_label(pair.reverse, "not applicable")
            );
        }
        for route in &report.routes {
            println!(
                "route {} ({}): {}",
                route.route,
                evidence_label(route.evidence),
                route.statement
            );
        }
        for signs in &report.coefficient_signs {
            let witness = match (
                signs.first_negative_degree,
                &signs.first_negative_coefficient,
            ) {
                (Some(degree), Some(coefficient)) => {
                    format!("first negative coefficient at degree {degree}: {coefficient}")
                }
                _ => "no negative coefficient".into(),
            };
            println!(
                "{} coefficient signs: {} through rank {}, {witness}",
                signs.series, signs.status, signs.checked_through
            );
        }
        if let Some(f) = &report.first_failure {
            let property = match f.property.as_str() {
                "real_rooted" => "not real-rooted",
                "interlacing_either_orientation" => {
                    "does not interlace the previous row in either orientation"
                }
                other => other,
            };
            let degree = f
                .degree
                .map_or_else(|| "zero polynomial".into(), |d| format!("degree {d}"));
            let roots = if f.distinct_real_roots == 1 {
                "root"
            } else {
                "roots"
            };
            println!(
                "First failure n={}: {property} ({degree}, {} distinct real {roots}, square-free degree {})",
                f.index,
                f.distinct_real_roots,
                f.squarefree_degree
            );
        }
        for cert in &report.finite_rank {
            println!(
                "rank {}: {} certified={}",
                cert.request.index, cert.route, cert.certified
            );
        }
    }
    if report.first_failure.is_some() {
        std::process::exit(1);
    }
}

fn degree_label(degree: Option<usize>) -> String {
    degree.map_or_else(|| "zero polynomial".into(), |d| d.to_string())
}
fn verdict_label(verdict: Option<bool>, absent: &'static str) -> &'static str {
    match verdict {
        Some(true) => "yes",
        Some(false) => "no",
        None => absent,
    }
}
fn evidence_label(level: ExponentialEvidenceLevel) -> &'static str {
    match level {
        ExponentialEvidenceLevel::TheoremBacked => "theorem backed",
        ExponentialEvidenceLevel::PaperProof => "paper proof",
        ExponentialEvidenceLevel::UnderReview => "under review",
        ExponentialEvidenceLevel::FiniteRank => "finite rank",
    }
}
