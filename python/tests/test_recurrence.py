"""Recurrence search, row generation, JSON round trips, proofs and degree laws."""

import json
import pickle
from fractions import Fraction

import pytest

import polytool
from polytool import Polynomial, Recurrence


def test_find_recurrence_reproduces_the_rows(eulerian_rows):
    recurrence = polytool.find_recurrence(eulerian_rows)
    assert isinstance(recurrence, Recurrence)
    assert recurrence.is_fitted
    assert recurrence.first_index == 1
    assert recurrence.order == 1
    assert recurrence.search["source_rows"] == len(eulerian_rows)
    rows = recurrence.generate(len(eulerian_rows))
    assert [row.coefficients for row in rows] == eulerian_rows
    tail = recurrence.generate(2, from_index=4)
    assert [row.coefficients for row in tail] == eulerian_rows[3:5]
    with pytest.raises(ValueError):
        recurrence.generate(1, from_index=0)


def test_first_index_and_skip_prefix_follow_the_cli(eulerian_rows):
    recurrence = polytool.find_recurrence(eulerian_rows, first_index=0, skip_prefix=1)
    assert recurrence.first_index == 1  # the skipped row keeps index 0
    assert recurrence.search["skip_prefix"] == 1
    shifted = recurrence.reindexed(10)
    assert shifted.first_index == 10
    assert shifted.generate(3) == recurrence.generate(3)


def test_search_options_and_outcomes(eulerian_rows):
    assert polytool.find_recurrence([[1], [2], [5], [1, 7]], max_recurrence_length=1,
                                    max_variable_degree=0, max_index_degree=0,
                                    max_derivative_order=0) is None
    with pytest.raises(polytool.BudgetExhaustedError) as caught:
        polytool.find_recurrence(eulerian_rows, max_candidates=0)
    assert caught.value.candidates_considered == 0
    assert caught.value.work_units == 0
    assert isinstance(caught.value, polytool.PolytoolError)
    limited = polytool.find_recurrence(eulerian_rows, max_work=10**9)
    assert limited.search["work_units"] > 0
    with pytest.raises(TypeError):
        polytool.find_recurrence(eulerian_rows, max_rec_len=2)


def test_rational_rows_are_supported():
    # P_n = (t + 1/2) P_(n-1): rows (t + 1/2)^n.
    base = Polynomial([Fraction(1, 2), 1])
    rows = [base**n for n in range(8)]
    recurrence = polytool.find_recurrence(rows, first_index=0)
    assert recurrence.generate(8) == rows
    assert recurrence.generate(1, from_index=9)[0] == base**9


def test_lazy_iteration(eulerian_rows):
    recurrence = polytool.find_recurrence(eulerian_rows)
    rows = recurrence.iterate(from_index=2)
    assert next(rows).coefficients == eulerian_rows[1]
    assert next(rows).coefficients == eulerian_rows[2]
    for _ in range(20):
        last = next(rows)
    assert last.degree == 22


def test_json_round_trips(legendre_record):
    recurrence = Recurrence.from_json(legendre_record)
    assert Recurrence.from_json(json.dumps(legendre_record)) == recurrence
    assert Recurrence.from_json(recurrence.to_json()) == recurrence
    assert Recurrence.from_json(recurrence.to_dict()) == recurrence
    assert json.loads(recurrence.to_json(indent=2)) == recurrence.to_dict()
    assert pickle.loads(pickle.dumps(recurrence)) == recurrence
    assert hash(recurrence) == hash(Recurrence.from_json(legendre_record))
    assert not recurrence.is_fitted and recurrence.search is None
    # Legendre: P_2 = (3x^2 - 1)/2.
    assert recurrence.generate(3)[2].coefficients == [Fraction(-1, 2), 0, Fraction(3, 2)]
    with pytest.raises(polytool.PolytoolError):
        Recurrence.from_json({"schema": "polytool.recurrence.v0"})
    with pytest.raises(polytool.PolytoolError):
        Recurrence.from_json("not json")


@pytest.mark.parametrize("name", ["", "Bad Name", "have", "n", "Polynomial"])
def test_lean_names_are_validated(eulerian_rows, name):
    with pytest.raises(ValueError, match="Lean recurrence name"):
        polytool.find_recurrence(eulerian_rows, lean_name=name)


def test_requested_lean_metadata_round_trips_and_reindexing_clears_it(eulerian_rows):
    recurrence = polytool.find_recurrence(eulerian_rows, lean_name="Rows")
    record = recurrence.to_dict()
    assert "def Rows : ℕ → ℝ[X]" in record["lean"]
    assert "lean_reason" not in record
    assert Recurrence.from_json(record).to_dict() == record
    assert pickle.loads(pickle.dumps(recurrence)).to_dict() == record
    shifted = recurrence.reindexed(7).to_dict()
    assert "lean" not in shifted and "lean_reason" not in shifted


def test_latex_presentation(eulerian_rows, legendre_record):
    fitted = polytool.find_recurrence(eulerian_rows)
    assert fitted.latex().startswith("% Candidate fitted to finite rows")
    assert fitted.to_dict()["latex"] == fitted.latex()
    supplied = Recurrence.from_json(legendre_record)
    latex = supplied.latex()
    assert latex.splitlines()[0] == "$P_{0} = 1$"
    assert "n \\geq 2" in latex
    assert supplied.latex(expanded=True).count("$") == latex.count("$")
    display = supplied._repr_latex_()
    assert display.startswith("$$\\begin{gathered}") and "%" not in display
    assert "P(n)" in str(supplied) and "Recurrence" in repr(supplied)


def test_prove_real_rooted_and_replay(legendre_record):
    report = polytool.prove_real_rooted(legendre_record, root_region=(-1, 1))
    assert report.status == "proved" and report.is_proved
    assert report.route == "three_term_recurrence"
    certificate = report.certificate
    assert certificate["status"] == "proved"
    assert certificate["conclusion"]["interlacing"] == "strict"
    assert len(report.attempts) == 8
    assert report.real_rooted_from_index == 0
    assert report.verify() is True
    assert report.recurrence == Recurrence.from_json(legendre_record)
    assert polytool.ProofReport.from_json(report.to_json()).verify()
    data = report.to_dict()
    data["status"] = "not_proved"
    with pytest.raises(polytool.VerificationError):
        polytool.ProofReport.from_json(data).verify()
    assert "three_term_recurrence" in repr(report)


def test_zero_residue_classes_are_reported():
    # P_n = t^2 P_(n-2), P_0 = 1, P_1 = 0: every odd row is zero, so no
    # index N has every later row nonzero and real-rooted.
    record = {
        "schema": "polytool.recurrence.v1",
        "first_index": 0,
        "initial_polynomials": [["1"], ["0"]],
        "recurrence": {"terms": [{"offset": 2, "deriv_order": 0, "sign": "none",
                                  "coeff": {"coeffs": [["0", "0", "1"]]}}]},
    }
    report = polytool.prove_real_rooted(record)
    assert report.status == "proved" and report.is_proved
    assert report.route == "residue_class_subsequences"
    assert report.real_rooted_from_index is None
    zero = {"period": 2, "residues": [1]}
    assert report.real_rooted_outside_zero_residue_classes == {
        "from_index": 0, "zero_residue_classes": zero}
    assert report.certificate["conclusion"]["zero_residue_classes"] == zero
    assert report.verify()
    data = report.to_dict()
    attempt = next(a for a in data["attempts"] if a["theorem"] == "residue_class_subsequences")
    del attempt["conclusion"]["zero_residue_classes"]
    with pytest.raises(polytool.VerificationError):
        polytool.ProofReport.from_json(data).verify()


def test_not_proved_is_not_a_disproof():
    # P_n = (1 + t^2) P_(n-1): never real-rooted, so no theorem applies.
    record = {
        "schema": "polytool.recurrence.v1",
        "first_index": 0,
        "initial_polynomials": [["1"]],
        "recurrence": {"terms": [{"offset": 1, "deriv_order": 0, "sign": "none",
                                  "coeff": {"coeffs": [["1", "0", "1"]]}}]},
    }
    report = Recurrence.from_json(record).prove_real_rooted(maximum_start_delay=0)
    assert report.status == "not_proved"
    assert report.route is None and report.certificate is None
    assert report.verify()


def test_alternative_representation_proof():
    # A030524: a constant-coefficient lag-three rule; the finder proposes
    # n P_n = (6 + 3n + 2t) P_(n-1) + t (t + 9) P'_(n-1), certified equal for
    # every n and proved by the Ma--Wang interval criterion.
    record = {
        "schema": "polytool.recurrence.v1",
        "first_index": 1,
        "initial_polynomials": [["1"], ["6", "1"], ["30", "12", "1"],
                                ["135", "96", "18", "1"],
                                ["567", "630", "198", "24", "1"]],
        "recurrence": {"terms": [
            {"offset": 1, "deriv_order": 0, "sign": "none", "coeff": {"coeffs": [["9", "1"]]}},
            {"offset": 2, "deriv_order": 0, "sign": "none",
             "coeff": {"coeffs": [["-27", "-3"]]}},
            {"offset": 3, "deriv_order": 0, "sign": "none",
             "coeff": {"coeffs": [["27", "3"]]}}]},
    }
    report = polytool.prove_real_rooted(record)
    assert report.status == "proved" and report.is_proved
    assert report.route == "ma_wang_interval"
    assert report.real_rooted_from_index == 1
    data = report.to_dict()
    alternative = data["alternative_representations"]["alternatives"][-1]
    assert alternative["equality"]["status"] == "certified"
    assert report.verify()


def test_inhomogeneous_rule_is_not_applicable():
    record = {
        "schema": "polytool.recurrence.v1",
        "first_index": 0,
        "initial_polynomials": [["1"]],
        "recurrence": {"terms": [{"offset": 1, "deriv_order": 0, "sign": "none",
                                  "coeff": {"coeffs": [["1", "1"]]}}],
                       "inhomogeneous": {"coeffs": [["1"]]}},
    }
    report = polytool.prove_real_rooted(record)
    assert report.status == "not_applicable" and not report.is_proved
    assert "inhomogeneous" in report.to_dict()["not_applicable_reason"]
    assert report.verify()


def test_leading_coefficient_certificate(floor_third_record):
    certificate = polytool.certify_leading_coefficient(floor_third_record)
    assert certificate.is_proved and certificate.status == "proved"
    assert certificate.degree_at(31) == 10
    assert certificate.sign_at(31) == "positive"
    assert certificate.route in {"cone", "recurrence", "subseq", "twoStep", "cancel",
                                 "coefficients"}
    assert certificate.degree_law["period"] == 3
    assert certificate.verify()
    replayed = polytool.LeadingCoefficientCertificate.from_json(certificate.to_dict())
    assert replayed.verify()
    tampered = certificate.to_dict()
    tampered["degree_law"]["growth_per_period"] += 1
    with pytest.raises(polytool.VerificationError):
        polytool.LeadingCoefficientCertificate.from_json(tampered).verify()
    with pytest.raises(ValueError):
        polytool.certify_leading_coefficient(floor_third_record, maximum_period=0)


def test_theorem_matches(eulerian_rows):
    report = polytool.find_recurrence(eulerian_rows).match_theorems()
    assert report["schema"] == "polytool.recurrence-theorems.v1"
    assert "theorem_matches" in report


def test_catalog_lift_proof():
    # A123125 is the Eulerian triangle A008292 times t (with a first row 1):
    # a normalized identification with the catalog family, proved by Liu--Wang.
    report = polytool.oeis.recurrence("A123125").prove_real_rooted()
    assert report.status == "proved" and report.is_proved
    assert report.route == "catalog_lift:normalized_identification"
    lift = report.catalog_lift
    assert lift["catalog_family"] == "A008292"
    assert lift["parent_proof"] == "polytool"
    assert report.certificate == lift
    assert report.verify()
    # The stage can be switched off (with the affine-coordinate stage, which
    # proves A123125 on its own in u = x - 1). Then the final degree-pattern
    # route proves it.
    off = polytool.oeis.recurrence("A123125").prove_real_rooted(
        max_lift_candidates=0, max_affine_coordinates=0
    )
    assert off.route == "degree_pattern" and off.catalog_lift is None
    assert off.verify()
    assert "catalog_lifts" not in off.to_dict()
    affine = polytool.oeis.recurrence("A123125").prove_real_rooted(max_lift_candidates=0)
    assert affine.route == "affine_coordinate:iterated_preserver"


def test_affine_coordinate_proof():
    # A118884: P_n = 2 P_(n-1) + (x - 1) P_(n-4); in u = x - 1 the fixed-delay
    # window proves it, and the region (-inf, 0) of u maps to (-inf, 1).
    # (A118424, the delay-3 sibling, is now proved directly by effective BKW.)
    report = polytool.oeis.recurrence("A118884").prove_real_rooted()
    assert report.status == "proved" and report.is_proved
    assert report.route == "affine_coordinate:variable_delay"
    affine = report.affine_coordinate
    assert affine["coordinate"]["slope"] == "1"
    assert affine["coordinate"]["intercept"] == "1"
    assert affine["root_region"] == {"upper": {"value": "1", "closed": False}}
    assert report.certificate == affine
    assert report.verify()
    off = polytool.oeis.recurrence("A118884").prove_real_rooted(max_affine_coordinates=0)
    assert off.status != "proved" and off.affine_coordinate is None
    assert "affine_coordinates" not in off.to_dict()
