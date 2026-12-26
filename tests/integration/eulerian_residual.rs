//! Signed residues of the gamma expansion after removing a binomial row.

use crate::common::{catalog, q, tampered};
use polytool::recurrence::*;

fn check(
    rule: &Recurrence,
    first: usize,
    seeds: &[Vec<BigRational>],
) -> RealRootednessTheoremReport {
    check_residue_cone_theorem(rule, first, seeds, &Default::default()).unwrap()
}

#[test]
fn the_two_zero_rows_are_excluded() {
    let (rec, first, seeds) = catalog("A290448");
    let report = check(&rec, first, &seeds);
    assert!(report.is_proved(), "{report:?}");
    assert!(matches!(report.residue_cone_certificate(),
        Some(ResidueConeCertificate::EulerianResidual {
            prefix: 2, first_degree: 2, scale, row_ratio, argument_scale,
        }) if scale == "1/2" && row_ratio == "1" && argument_scale == "1"
    ));
    let conclusion = report.conclusion.as_ref().unwrap();
    assert_eq!(conclusion.first_index, first + 2);
    assert_eq!(conclusion.interlacing_from, Some(first + 3));
    assert_eq!(conclusion.interlacing, Some(RowInterlacing::Weak));
    assert!(conclusion.simple_roots);
    assert!(
        conclusion
            .root_region
            .as_ref()
            .unwrap()
            .at(first + 2)
            .unwrap()
            .upper_closed
    );
    report.verify().unwrap();
    assert!(tampered(&report, |value| {
        value["certificate"]["residue_cone"]["prefix"] = 0.into()
    }));
    let rows = rec.generate_rows_rational(&seeds, first, 8).unwrap();
    let mut altered = rec;
    // The operator perturbation vanishes at the first two computed rows.
    let a = (first + 3) as i64;
    let b = a + 1;
    altered.terms.push(RecurrenceTerm::new(
        1,
        0,
        BivarPoly::from_integer_rows(&[&[a * b], &[-a - b], &[1]]),
    ));
    let wrong = altered.generate_rows_rational(&seeds, first, 8).unwrap();
    assert_eq!(wrong[..5], rows[..5]);
    assert_ne!(wrong[5], rows[5]);
    assert!(!check(&altered, first, &seeds).is_proved());
}

#[test]
fn scaled_and_shifted_tail_checks_every_seed() {
    let (mut rec, first, seeds) = catalog("A290448");
    let mut rows = rec.generate_rows_rational(&seeds, first, 9).unwrap();
    let c = q(4) / q(3);
    let r = -q(2);
    for term in &mut rec.terms {
        let mut coeff = term.coeff.normalized_coefficients();
        for p in &mut coeff {
            for (j, t) in p.iter_mut().enumerate() {
                *t *= r.clone().pow(term.offset as i32)
                    * c.clone().pow(j as i32 - term.deriv_order as i32);
            }
        }
        term.coeff = BivarPoly::from_coefficients_normalized(coeff);
    }
    for (i, p) in rows.iter_mut().enumerate() {
        for (j, t) in p.iter_mut().enumerate() {
            *t *= q(-7) * r.clone().pow(i as i32) * c.clone().pow(j as i32);
        }
    }
    let rec = rec.shift_index(-3);
    let report = check(&rec, first + 7, &rows[4..]);
    assert!(report.is_proved(), "{report:?}");
    assert!(matches!(report.residue_cone_certificate(),
        Some(ResidueConeCertificate::EulerianResidual {
            prefix: 0, first_degree: 4, scale, row_ratio, argument_scale,
        }) if scale == "-56" && row_ratio == "-2" && argument_scale == "4/3"
    ));
    report.verify().unwrap();
    rows[8][1] += q(1);
    assert!(!check(&rec, first + 7, &rows[4..]).is_proved());
}

#[test]
fn levels_of_binomial_eulerian_rows() {
    for (id, m) in [
        ("A046802", "1"),
        ("A168287", "2"),
        ("A168288", "3"),
        ("A168289", "4"),
        ("A168290", "5"),
    ] {
        let (rule, first, seeds) = catalog(id);
        let report = check(&rule, first, &seeds);
        assert!(report.is_proved(), "{report:?}");
        assert!(matches!(report.residue_cone_certificate(),
            Some(ResidueConeCertificate::EulerianLevel{first_degree:0,multiplier,..}) if multiplier==m));
        let conclusion = report.conclusion.as_ref().unwrap();
        assert_eq!(conclusion.first_index, first);
        assert!(conclusion.simple_roots);
        assert_eq!(conclusion.interlacing, Some(RowInterlacing::Strict));
        assert_eq!(conclusion.interlacing_from, Some(first + 1));
        report.verify().unwrap();
        assert!(tampered(&report, |value| value["certificate"]
            ["residue_cone"]["multiplier"] =
            "8".into()));
    }
}

#[test]
fn a_rational_level_and_an_unsupported_one() {
    let (rec, first, mut seeds) = catalog("A168287");
    seeds[2][1] = q(7) / q(2);
    let mut rows = rec.generate_rows_rational(&seeds, first, 9).unwrap();
    let report = check(&rec, first + 3, &rows[3..]);
    assert!(report.is_proved());
    assert!(matches!(report.residue_cone_certificate(),
        Some(ResidueConeCertificate::EulerianLevel {first_degree:3,multiplier,..}) if multiplier=="3/2"));
    report.verify().unwrap();
    rows[8][1] += q(1);
    assert!(!check(&rec, first + 3, &rows[3..]).is_proved());
    seeds[2][1] = q(5) / q(2);
    assert!(!check(&rec, first, &seeds).is_proved());
}

#[test]
fn derivative_bounds_at_every_level_in_the_starting_rows() {
    // All endpoints are expressed in thousandths. Each interval [l,u]
    // brackets one root of G_n(-a)=theta for every 0 <= theta < 1.
    let intervals: [&[(i64, i64, i64)]; 6] = [
        &[(2000, 2300, 9)],
        &[(550, 610, 20)],
        &[(240, 270, 40)],
        &[(120, 140, 64)],
        &[(70, 80, 130), (5220, 5240, 10_000)],
        &[(43, 47, 290), (1420, 1430, 10_000)],
    ];
    let (mut older, mut current) = (vec![1i64], vec![1i64]);
    for n in 1..=8i64 {
        // G_(n+1) = (1+2ny)G_n + y(1-4y)G'_n - ny G_(n-1).
        let mut next = vec![0; ((n + 1) / 2 + 1) as usize];
        for (i, &v) in current.iter().enumerate() {
            let j = i as i64;
            next[i] += (j + 1) * v;
            if n > 2 * j {
                next[i + 1] += (2 * n - 4 * j) * v;
            }
        }
        for (i, v) in older.iter().enumerate() {
            next[i + 1] -= n * v;
        }
        (older, current) = (current, next);
        if n < 3 {
            continue;
        }
        let data = intervals[(n - 3) as usize];
        assert_eq!(data.len(), (current.len() - 1) / 2);
        let eval = |x: &BigRational| current.iter().rev().fold(q(0), |p, &a| q(a) - x * p);
        let mut upper = q(0);
        for &(left, right, lower) in data {
            let l = q(left) / q(1000);
            let u = q(right) / q(1000);
            assert!(eval(&l) < q(0) && eval(&u) > q(1));
            let bound: BigRational = current
                .iter()
                .enumerate()
                .skip(1)
                .map(|(i, &a)| {
                    let b = if i % 2 == 0 { &l } else { &u };
                    -q(i as i64 * a) * (-b).pow(i as i32 - 1)
                })
                .sum();
            assert!(bound >= q(lower));
            upper += q(n + 1) / q(lower);
        }
        assert!(upper < q(1) / q(if n == 8 { 25 } else { 2 }));
    }
}

#[test]
fn geometric_sum_with_a_variable_multiplier() {
    for (id, m) in [("A176200", "2"), ("A176204", "4")] {
        let (rec, first, seeds) = catalog(id);
        let report = check(&rec, first, &seeds);
        assert!(report.is_proved(), "{:?}", report.open_hypotheses());
        assert!(matches!(report.residue_cone_certificate(),
            Some(ResidueConeCertificate::EulerianGeometric{multiplier,..}) if multiplier==m));
        let result = report.conclusion.as_ref().unwrap();
        assert_eq!(result.interlacing, None);
        assert!(result.simple_roots);
        report.verify().unwrap();
        assert!(tampered(&report, |v| v["certificate"]["residue_cone"]
            ["multiplier"] = "1".into()));
    }
    let (rec, first, mut seeds) = catalog("A176200");
    seeds[2][1] = q(11) / q(2);
    let rows = rec.generate_rows_rational(&seeds, first, 8).unwrap();
    let report = check(&rec, first + 2, &rows[2..]);
    assert!(matches!(report.residue_cone_certificate(),
        Some(ResidueConeCertificate::EulerianGeometric{multiplier,..}) if multiplier=="3/2"));
    assert!(report.is_proved());
    report.verify().unwrap();
    seeds[2][1] = q(2);
    assert!(!check(&rec, first, &seeds).is_proved());
}

#[test]
fn compact_interval_initial_residue_bound() {
    // 256 P_8 in the compact coordinate. Enclose all three positive
    // zeros and bound the derivative and the sum over both signs.
    let p = |x: &BigRational| {
        let y = x * x;
        ((q(362871) * &y - q(483933)) * &y + q(161061)) * y - q(7935)
    };
    let mut total = q(0);
    for (left, right, sign, bound) in [(243, 244, 1, 203), (665, 666, -1, 274), (911, 912, 1, 753)]
    {
        let l = q(left) / q(1000);
        let u = q(right) / q(1000);
        assert!(p(&l) * q(sign) < q(0) && p(&u) * q(sign) > q(0));
        let (a, b) = if sign > 0 { (&l, &u) } else { (&u, &l) };
        let d = q(1088613) * a.pow(4) - q(967866) * b.pow(2) + q(161061);
        assert!(q(sign) * d * l >= q(128 * bound));
        total += q(2) / (q(bound) * (q(1) - u.pow(2)));
    }
    assert!(total < q(1) / q(25));
}
