//! Discover and replay general recurrence proofs through the library registry.

use crate::cli::arguments::Arguments;
use crate::input::{error_text, read_stdin_or_exit};
use crate::recurrence_input::read_recurrence_json;
use crate::verify::{replay_command_report, SummaryFormat};
use polytool::recurrence::{
    discover_recurrence_proofs_with_stage_options, AffineCoordinateOptions,
    AlternativeRepresentationOptions, CatalogLiftOptions, CatalogLiftRoute, CatalogLiftSearch,
    DiscoveryClosureSearch, LiftHypothesis, RealRootednessTheoremOptions,
    RealRootednessTheoremReport, RecurrenceProofDiscoveryReport, RecurrenceProofStageOptions,
    StructuralClosureParentProof, RECURRENCE_PROOF_DISCOVERY_SCHEMA,
};
use polytool_json::ToJson;

pub(crate) fn cmd_recurrence_prove(args: &[String]) {
    match run(args) {
        Ok(proved) => {
            if !proved {
                std::process::exit(1);
            }
        }
        Err(error) => {
            eprintln!("{error}");
            std::process::exit(2);
        }
    }
}

fn run(args: &[String]) -> Result<bool, String> {
    let arguments = Arguments::parse("recurrence prove", args);
    let path = arguments.text("recurrence");
    let candidate: Option<usize> = arguments.value("candidate");
    let delay: Option<usize> = arguments.value("max-start-delay");
    let representations: Option<usize> = arguments.value("max-representation-candidates");
    let lifts: Option<usize> = arguments.value("max-lift-candidates");
    let affine: Option<usize> = arguments.value("max-affine-coordinates");
    let refutation_index: Option<usize> = arguments.value("max-refutation-row-index");
    let json = arguments.switch("json");
    let verify = arguments.switch("verify");
    let explain = arguments.switch("explain");
    if explain && (json || verify) {
        return Err("--explain cannot be combined with --json or --verify".into());
    }
    if verify {
        if path.is_some()
            || candidate.is_some()
            || delay.is_some()
            || representations.is_some()
            || lifts.is_some()
            || affine.is_some()
            || refutation_index.is_some()
        {
            return Err("--verify cannot be combined with search flags".into());
        }
        replay_command_report(
            &read_stdin_or_exit(),
            &[RECURRENCE_PROOF_DISCOVERY_SCHEMA],
            if json {
                SummaryFormat::Json
            } else {
                SummaryFormat::Text
            },
        );
    }
    let maximum_start_delay = delay.unwrap_or(3);
    if maximum_start_delay > 16 {
        return Err("--max-start-delay must be at most 16".into());
    }
    // Without --recurrence the record is the command input (stdin or
    // --input FILE).
    let record = read_recurrence_json(path.unwrap_or("-"), candidate)?;
    let alternative_options = AlternativeRepresentationOptions {
        max_candidates: representations
            .unwrap_or(AlternativeRepresentationOptions::default().max_candidates),
        ..Default::default()
    };
    if alternative_options.max_candidates > 100_000 {
        return Err("--max-representation-candidates must be at most 100000".into());
    }
    let lift_options = CatalogLiftOptions {
        max_candidates: lifts.unwrap_or(CatalogLiftOptions::default().max_candidates),
        ..Default::default()
    };
    if lift_options.max_candidates > 1000 {
        return Err("--max-lift-candidates must be at most 1000".into());
    }
    let affine_options = AffineCoordinateOptions {
        max_coordinates: affine.unwrap_or(AffineCoordinateOptions::default().max_coordinates),
    };
    if affine_options.max_coordinates > 64 {
        return Err("--max-affine-coordinates must be at most 64".into());
    }
    let mut report = discover_recurrence_proofs_with_stage_options(
        &record,
        &RealRootednessTheoremOptions {
            maximum_start_delay,
            ..Default::default()
        },
        &RecurrenceProofStageOptions {
            alternative_representations: alternative_options,
            catalog_lifts: lift_options,
            affine_coordinates: affine_options,
        },
    )
    .map_err(error_text)?;
    match refutation_index {
        Some(index) => report.refute_if_possible_through(index),
        None => report.refute_if_possible(),
    }
    .map_err(error_text)?;
    if json {
        println!("{}", report.to_json_string_pretty().map_err(error_text)?);
    } else {
        print_report_text(&report, explain);
    }
    Ok(report.status == "proved")
}

fn print_checks(hypotheses: &[LiftHypothesis], proved: bool, lean: &[String], indent: &str) {
    for h in hypotheses {
        let detail = if proved { &h.statement } else { &h.evidence };
        println!("{indent}  {} [{:?}]: {detail}", h.name, h.status);
        if proved {
            println!("{indent}    Evidence: {}", h.evidence);
        }
    }
    if !lean.is_empty() {
        println!(
            "{indent}  Related Lean: {} (replay not attempted)",
            lean.join(", ")
        );
    }
}

// Some normal forms name parameters stored separately in the certificate.
// Keep these small witnesses alongside the formula that uses them.
fn recovered_parameters(attempt: &RealRootednessTheoremReport) -> Option<String> {
    use polytool::recurrence::{
        AuxiliaryInterlacingCertificate as Aux, ResidueConeCertificate as Cone,
    };
    let affine = |[a, b]: &[String; 2]| match (a.as_str(), b.as_str()) {
        (_, "0") => a.clone(),
        ("0", "1") => "x".to_string(),
        ("0", _) => format!("{b} x"),
        (_, "1") => format!("{a} + x"),
        _ => format!("{a} + ({b}) x"),
    };
    if let Some(cert) = attempt.auxiliary_interlacing_certificate() {
        return Some(match cert {
            Aux::ParityEuler { first_order, parameter, scale, argument_scale, row_ratio } => format!(
                "a = {parameter}, first order {first_order}, scale {scale}, argument scale {argument_scale}, ratio {row_ratio}"
            ),
            Aux::SchroederNarayana { family, first_order, alpha, scale, argument_scale, row_ratio } => format!(
                "family {family}, alpha = {alpha}, first order {first_order}, scale {scale}, argument scale {argument_scale}, ratio {row_ratio}"
            ),
            Aux::BinomialCube { first_degree, beta, endpoints, scale, argument_scale, row_ratio } => format!(
                "beta = {beta}, endpoint correction = {endpoints}, first degree {first_degree}, scale {scale}, argument scale {argument_scale}, ratio {row_ratio}"
            ),
            Aux::PeriodicChebyshev { first_degree, scale, origin, beta, correction, row_ratio } => format!(
                "first degree {first_degree}, scales {scale:?}, origin {origin}, beta = {beta}, corrections {correction:?}, two-step ratio {row_ratio}"
            ),
            Aux::Rna { first_order, scale, argument_scale, row_ratio } => format!(
                "first order {first_order}, scale {scale}, argument scale {argument_scale}, ratio {row_ratio}"
            ),
            Aux::FiniteSymbol { first_order, scalar, coefficients, row_ratio } => format!(
                "first order {first_order}, scalar = {scalar}, u = {coefficients:?}, ratio {row_ratio}"
            ),
            Aux::NarayanaDifference { first_degree, multiplier, scale, argument_scale, row_ratio } => format!(
                "a = {multiplier}, first degree {first_degree}, scale {scale}, argument scale {argument_scale}, ratio {row_ratio}"
            ),
            Aux::PerturbedCosine { first_degree, intercept, slope, scale, argument_scale, row_ratio } => format!(
                "intercept {intercept}, slope {slope}, first degree {first_degree}, scale {scale}, argument scale {argument_scale}, ratio {row_ratio}"
            ),
            Aux::DiagonalStirling { first_degree, parameter, scale, argument_scale, row_ratio } => format!(
                "b = {parameter}, first degree {first_degree}, scale {scale}, argument scale {argument_scale}, ratio {row_ratio}"
            ),
            Aux::Matchings { initial_mask, new_vertices, edge_mask, terminals, weight, scale } => format!(
                "initial mask {initial_mask}, add {new_vertices}, edge mask {edge_mask}, retain {terminals:?}, edge weight {weight}, scale {scale}"
            ),
            Aux::SignedBinomial { argument_scale, scale, first_degree, weight } => format!(
                "signed binomial sum with d = {weight}, argument scale {argument_scale}, first degree {first_degree}, row scale {scale}"
            ),
            Aux::GammaIdentity { argument_scale, scale, first_degree, shift } => format!(
                "binomial shift {shift}, argument scale {argument_scale}, first degree {first_degree}, row scale {scale}"
            ),
            Aux::Quadratic { a, b, c, scale, .. } => format!(
                "A = {}, B = {}, c = {c}, scale = {scale}",
                affine(a),
                affine(b)
            ),
            Aux::Primitive { initial } => format!(
                "initial primitive (ascending coefficients) [{}]",
                initial.join(", ")
            ),
            Aux::EulerianGamma { linear, ratio } => {
                format!("L = {}, ratio = {ratio}", affine(linear))
            }
            Aux::ConjugatePowers {
                origin,
                square,
                ratio,
            } => format!("origin = {origin}, squared imaginary part = {square}, ratio = {ratio}"),
            Aux::EvenBinomialTail { c, scale } => format!("c = {c}, scale = {scale}"),
            Aux::ChebyshevLevel { c, level, scale } => {
                format!("c = {c}, level = {level}, scale = {scale}")
            }
            Aux::PerturbedEvenSection { c, lambda, scale }
            | Aux::PerturbedLegendre { c, lambda, scale } => {
                format!("c = {c}, lambda = {lambda}, scale = {scale}")
            }
            Aux::HermiteSquare {
                origin,
                slope,
                parameter,
            } => format!("origin = {origin}, slope = {slope}, parameter = {parameter}"),
        });
    }
    Some(match attempt.residue_cone_certificate()? {
        Cone::AuxiliarySystem { prefix, d, c, s, matrix, weights } => {
            let rows = matrix.iter().map(|r| format!("[{}]",r.join(", "))).collect::<Vec<_>>().join(", ");
            format!("{} auxiliary polynomials, prefix {prefix}, d = {d}, c = {c}, s = {s}, A = [{rows}], w = [{}]", matrix.len(),weights.join(", "))
        }
        Cone::AuxiliaryHankel { prefix, d, c, s, numerator, denominator } => format!(
            "two Hankel matrices of the reduced transfer N/D, prefix {prefix}, d = {d}, c = {c}, s = {s}, N = [{}], D = [{}] (ascending in z), reduced dimension {}",
            numerator.join(", "),
            denominator.join(", "),
            denominator.len().saturating_sub(1).max(numerator.len()).max(1)
        ),
        Cone::EulerianGeometric { first_degree, scale, row_ratio, argument_scale, multiplier }
        | Cone::EulerianLevel { first_degree, scale, row_ratio, argument_scale, multiplier } => format!(
            "m = {multiplier}, first degree {first_degree}, row scale {scale}, ratio {row_ratio}, argument scale {argument_scale}"
        ),
        Cone::EulerianResidual { prefix, first_degree, scale, row_ratio, argument_scale } => format!(
            "zero prefix {prefix}, first exponent {first_degree}, row scale {scale}, ratio {row_ratio}, argument scale {argument_scale}"
        ),
        Cone::SignedResidues { prefix, lambda, h, d, c, s, mass_product } => format!(
            "prefix {prefix}, lambda = {lambda}, h = {h}, d = {d}, c = {c}, s = {s}, u = {mass_product}"
        ),
        Cone::Growing {slope_bound,polynomial,positive_roots} => format!(
            "slope bound {slope_bound}, feasibility polynomial [{}] (ascending), {positive_roots} positive root(s)",
            polynomial.join(", ")
        ),
        Cone::Split {constant,linear,admissible_roots} => format!(
            "constant [{}], linear [{}] (ascending), {admissible_roots} admissible root(s)",
            constant.join(", "), linear.join(", ")
        ),
        Cone::Alternating {common_power,zero_seed} =>
            format!("common power x^{common_power}, zero seed = {zero_seed}"),
    })
}

fn print_attempts_text(attempts: &[RealRootednessTheoremReport], indent: &str) {
    for attempt in attempts {
        println!("\n{indent}{:?}: {:?}", attempt.theorem, attempt.status);
        if let Some(conclusion) = &attempt.conclusion {
            println!("{indent}  Normal form: {}", attempt.normal_form);
            if let Some(parameters) = recovered_parameters(attempt) {
                println!("{indent}  Parameters: {parameters}");
            }
            if attempt.start_delay > 0 {
                println!(
                    "{indent}  Induction start delayed by {} row(s).",
                    attempt.start_delay
                );
            }
            println!("{indent}  Conclusion: {}", conclusion.statement);
        } else {
            println!("{indent}  {}", attempt.normal_form);
        }
        print_checks(
            &attempt.hypotheses,
            attempt.is_proved(),
            &attempt.lean_declarations,
            indent,
        );
        println!("{indent}  Reference: {}", attempt.reference);
        if let Some(certificate) = attempt.parity_product_certificate() {
            if certificate.independent_sections.is_some() {
                println!("{indent}  Closure: independent parity-section products; four certified factors; no consecutive interlacing transfer");
            } else {
                println!(
                    "{indent}  Closure: parity product; monic gcd divisor {:?}",
                    certificate.initial_common_divisor
                );
            }
            print_attempts_text(&certificate.factor_proofs, &format!("{indent}    "));
        }
        if let Some(certificate) = attempt.degree_law_reversal_certificate() {
            println!(
                "{indent}  Closure: polynomial reversal, {:?}",
                certificate.transform
            );
            print_attempts_text(
                std::slice::from_ref(certificate.transformed_proof.as_ref()),
                &format!("{indent}    "),
            );
        }
        if let Some(certificate) = attempt.product_representation_certificate() {
            println!(
                "{indent}  Closure: product representation, residue classes mod {}, lag {}, \
                 ratio relations from n = {}",
                certificate.modulus, certificate.lag, certificate.ratio_start
            );
            print_attempts_text(&certificate.product_proofs, &format!("{indent}    "));
        }
        if let Some(certificate) = attempt.index_section_certificate() {
            if let Some(proof) = certificate
                .selected
                .and_then(|i| certificate.parent_attempts.get(i))
            {
                println!(
                    "{indent}  Closure: Cayley--Hamilton index section, period {}; {:?}",
                    certificate.period, certificate.transform
                );
                print_attempts_text(std::slice::from_ref(proof), &format!("{indent}    "));
            }
        }
        if let Some(certificate) = attempt.residue_class_certificate() {
            for class in &certificate.classes {
                if let Some(proof) = class.selected.and_then(|i| class.attempts.get(i)) {
                    println!(
                        "{indent}  Class P_({} + {} + {} m)",
                        attempt.recurrence.first_index, class.residue, certificate.period
                    );
                    print_attempts_text(std::slice::from_ref(proof), &format!("{indent}    "));
                }
            }
        }
    }
}

// Follow the same selection as the compact summary, including its preference
// for all-row conclusions over proofs that leave zero residue classes.
fn print_selected_proof(report: &RecurrenceProofDiscoveryReport, indent: &str) {
    let summary = report.summary();
    if report.status != "proved" {
        if let Some(refutation) = &report.bkw_refutation {
            if let Some(row) = &refutation.first_failing_row {
                println!(
                    "P_{} coefficients in ascending order: [{}]",
                    row.index,
                    row.coefficients.join(", ")
                );
            }
        } else {
            for (status, count) in &summary.attempt_counts {
                println!("Theorem attempts ({status}): {count}");
            }
            for miss in &summary.near_misses {
                println!(
                    "Failed or unresolved: {} / {}: {}",
                    miss.theorem, miss.hypothesis, miss.evidence
                );
            }
            println!("Omit --explain to see all attempts.");
        }
        return;
    }

    let (Some(stage), Some(route)) = (summary.stage.as_deref(), summary.route.as_deref()) else {
        return;
    };
    let show = |attempts: &[RealRootednessTheoremReport], name: &str| {
        if let Some(proof) = attempts
            .iter()
            .find(|a| a.is_proved() && a.theorem.as_str() == name)
        {
            print_attempts_text(std::slice::from_ref(proof), indent);
        }
    };
    match stage {
        "direct" => show(&report.attempts, route),
        "tail" => {
            if let Some(tail) = &report.tail {
                println!(
                    "{indent}Tail from index {}: {}",
                    tail.first_index, tail.reason
                );
                show(&tail.attempts, route);
            }
        }
        "alternative_representation" => {
            if let Some(alternative) = report
                .alternative_representations
                .as_ref()
                .and_then(|s| s.alternatives.iter().find(|a| a.proved))
            {
                let equality = &alternative.equality;
                if let Ok((rule, _, _)) = equality.alternative.to_recurrence_parts() {
                    println!("{indent}Alternative rule: {rule}");
                }
                println!(
                    "{indent}Equality with the family: {} {}",
                    equality.status,
                    equality.method.as_deref().unwrap_or("")
                );
                println!("{indent}{}", equality.statement);
                show(&alternative.attempts, route);
            }
        }
        "affine_coordinate" => {
            if let Some(search) = &report.affine_coordinates {
                if let Some(conclusion) = &search.conclusion {
                    let coord = &conclusion.coordinate;
                    println!(
                        "{indent}Transformed variable: x = ({}) u + ({})",
                        coord.slope, coord.intercept
                    );
                    if let Some(candidate) =
                        search.coordinates.iter().find(|c| &c.coordinate == coord)
                    {
                        let attempts = if conclusion.on_tail {
                            candidate
                                .tail
                                .as_ref()
                                .map(|t| t.attempts.as_slice())
                                .unwrap_or_default()
                        } else {
                            &candidate.attempts
                        };
                        show(attempts, conclusion.theorem.as_str());
                    }
                    println!("{indent}In the original variable: {}", conclusion.statement);
                }
            }
        }
        "catalog_lift" => {
            if let Some(search) = &report.catalog_lifts {
                print_selected_catalog_lift(search, indent);
            }
        }
        "closure" => {
            if let Some(search) = &report.closure_lifts {
                print_closures(search, indent, true);
            }
        }
        _ => println!("{indent}Route: {route}"),
    }
}

fn print_selected_catalog_lift(search: &CatalogLiftSearch, indent: &str) {
    let Some(conclusion) = &search.conclusion else {
        return;
    };
    println!("{indent}Catalog lift: {}", conclusion.statement);
    if let Some(stage) = &search.basis_maps {
        if let Some(lift) = stage.search.as_ref().and_then(|s| {
            s.lifts.iter().find(|l| {
                Some(l.candidate.basis.name()) == conclusion.basis_map.as_deref()
                    && l.map_theorem.is_proved()
            })
        }) {
            let map = &lift.map_theorem;
            println!("{indent}Basis map: {}", map.basis_name);
            print_checks(&map.hypotheses, true, &map.lean_declarations, indent);
        }
    }
    let identification = match conclusion.route {
        CatalogLiftRoute::NormalizedIdentification => {
            search.identifications.iter().find(|i| i.is_proved())
        }
        CatalogLiftRoute::BasisMapWithIdentifiedCoefficients => search
            .basis_maps
            .as_ref()
            .and_then(|s| {
                s.coefficient_identifications
                    .iter()
                    .find(|i| i.map_conclusion.is_some() && i.identification.is_proved())
            })
            .map(|i| &i.identification),
        CatalogLiftRoute::BasisMap => None,
    };
    if let Some(i) = identification {
        println!(
            "{indent}Parent {}: equality {}",
            i.catalog_id, i.equality.status
        );
        if let Some(transfer) = &i.transfer {
            println!("{indent}{}", transfer.statement);
            // A transfer can require a narrower region than the first
            // successful parent theorem supplies.
            if let Some(parent) = &i.parent {
                let summary = parent.summary();
                let region = &transfer.premise_region;
                if summary.real_rooted_from_index == Some(transfer.premise_from_index)
                    && (summary.root_region.as_ref() == Some(region)
                        || (region.lower.is_none() && region.upper.is_none()))
                {
                    print_selected_proof(parent, &format!("{indent}  "));
                }
            }
        }
    }
}

fn print_report_text(report: &RecurrenceProofDiscoveryReport, explain: bool) {
    println!("Proof discovery: {}", report.status);
    if let Some(index) = report.real_rooted_from_index {
        println!("Every row P_n with n >= {index} is nonzero and real-rooted.");
    }
    if let Some(rows) = &report.real_rooted_outside_zero_residue_classes {
        let zero = &rows.zero_residue_classes;
        println!(
            "Zero residue classes: every row P_n with n >= {} and n mod {} in {:?} is zero; \
             every other row P_n with n >= {} is nonzero and real-rooted.",
            rows.from_index, zero.period, zero.residues, rows.from_index
        );
    }
    if let Some(reason) = &report.not_applicable_reason {
        println!("Not applicable: {reason}");
    }
    if explain {
        if let Some(search) = &report.recurrence.search {
            println!(
                "Reported finite fit: {} fitted rows, {} held-out rows.",
                search.fit_polynomials, search.verification_polynomials
            );
        }
        if report.status == "proved" {
            println!(
                "Scope: the recurrence-defined sequence. A separate definition requires an \
                all-index recurrence identity and matching seeds. No Lean replay was attempted."
            );
        } else {
            println!("{}", report.statement);
        }
        print_selected_proof(report, "");
        return;
    }
    println!("{}", report.statement);
    if report.trivially_real_rooted {
        println!("Trivially real-rooted: product seed class, proved by product induction.");
    }
    if let Some(conditional) = report.trivially_real_rooted_if_rule_holds {
        if conditional != report.trivially_real_rooted {
            println!(
                "Trivially real-rooted if the rule holds: {}.",
                if conditional { "yes" } else { "no" }
            );
        }
    }
    print_attempts_text(&report.attempts, "");
    if let Some(tail) = &report.tail {
        println!("\nTail from index {}: {}", tail.first_index, tail.reason);
        print_attempts_text(&tail.attempts, "  ");
    }
    if let Some(search) = &report.alternative_representations {
        println!(
            "\nAlternative representations: {} fitted rule(s), {} finder configuration(s); {} \
             examined",
            search.fitted_rules,
            search.configurations_considered,
            search.alternatives.len()
        );
        for alternative in &search.alternatives {
            let equality = &alternative.equality;
            let rule = equality
                .alternative
                .to_recurrence_parts()
                .map(|(rule, _, _)| rule.to_string())
                .unwrap_or_default();
            println!("\n  Alternative rule: {rule}");
            println!(
                "  Equality with the family: {} {}",
                equality.status,
                equality.method.as_deref().unwrap_or("")
            );
            println!("  {}", equality.statement);
            for reason in &equality.reasons {
                println!("  - {reason}");
            }
            print_attempts_text(&alternative.attempts, "  ");
        }
    }
    if let Some(search) = &report.catalog_lifts {
        print_catalog_lifts_text(search);
    }
    if let Some(search) = &report.affine_coordinates {
        println!(
            "\nAffine coordinates: {} of {} candidate coordinate(s) tried",
            search.coordinates.len(),
            search.candidates_available
        );
        for candidate in &search.coordinates {
            let coordinate = &candidate.coordinate;
            println!(
                "\n  x = ({}) u + ({}) [{}]: {}",
                coordinate.slope,
                coordinate.intercept,
                coordinate.reason,
                if candidate.proved {
                    "proved"
                } else {
                    "not proved"
                }
            );
            if candidate.proved {
                print_attempts_text(&candidate.attempts, "  ");
                if let Some(tail) = &candidate.tail {
                    print_attempts_text(&tail.attempts, "    ");
                }
            }
        }
        match &search.conclusion {
            Some(conclusion) => println!("  Conclusion: {}", conclusion.statement),
            None => println!("  No coordinate proves the record."),
        }
    }
    if let Some(search) = &report.closure_lifts {
        println!(
            "\nGeneral closures: {} candidate(s) certified",
            search.candidates_tried
        );
        print_closures(search, "  ", false);
    }
}

fn print_closures(search: &DiscoveryClosureSearch, indent: &str, explain: bool) {
    for attempt in &search.attempts {
        println!(
            "{indent}{} from {}",
            attempt.stage,
            attempt.parents.join(", ")
        );
        for (i, step) in attempt.steps.iter().enumerate() {
            println!("{indent}{}. {}: {}", i + 1, step.name, step.statement);
            println!("{indent}   Certificate: {}", step.certificate);
        }
        println!("{indent}{}", attempt.conclusion.statement);
        if explain {
            let nested = format!("{indent}  ");
            println!("{indent}Parent proof:");
            match &attempt.parent_proof {
                StructuralClosureParentProof::Discovery { proof } => {
                    print_selected_proof(proof, &nested)
                }
                StructuralClosureParentProof::Registry { proof } => {
                    println!("{nested}{}", proof.statement)
                }
                StructuralClosureParentProof::Closure { search } => {
                    print_closures(search, &nested, true)
                }
            }
        }
    }
}

fn print_catalog_lifts_text(search: &CatalogLiftSearch) {
    println!(
        "\nCatalog lifts: {} catalog famil{} certified",
        search.candidates_tried(),
        if search.candidates_tried() == 1 {
            "y"
        } else {
            "ies"
        }
    );
    for identification in &search.identifications {
        println!(
            "  {}: equality {}; {}",
            identification.catalog_id,
            identification.equality.status,
            identification
                .reason
                .as_deref()
                .unwrap_or(match identification.parent_proof {
                    Some(polytool::recurrence::CatalogParentProofKind::Polytool) => {
                        "parent proved by polytool"
                    }
                    _ => "parent attested by the catalog flag",
                })
        );
    }
    if let Some(stage) = &search.basis_maps {
        match (&stage.search, &stage.error) {
            (Some(lifts), _) => println!(
                "  Basis maps: {} tried, {} certified candidate(s), proved: {}",
                lifts.maps_tried,
                lifts.lifts.len(),
                lifts
                    .proved()
                    .map_or("none", |lift| lift.candidate.basis.name())
            ),
            (None, Some(error)) => println!("  Basis maps: not run ({error})"),
            (None, None) => {}
        }
        for coefficient in &stage.coefficient_identifications {
            println!(
                "  Coefficient family of lift {}: {} (equality {})",
                coefficient.lift,
                coefficient.identification.catalog_id,
                coefficient.identification.equality.status
            );
        }
    }
    match &search.conclusion {
        Some(conclusion) => println!("  Conclusion: {}", conclusion.statement),
        None => println!("  No lift concludes."),
    }
}
