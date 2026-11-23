"""
test_validation_f_pilot_consistency.py

Regression test ensuring strict automated consistency across the Validation F
Stage 1 Pilot artifacts:
  manifest entries -> report entries -> stratum counts -> summary totals

Guarantees that no manually transcribed names or out-of-sync counts can exist.
"""

from pathlib import Path
import yaml
import pytest

_REPO_ROOT = Path(__file__).resolve().parents[2]
MANIFEST_PATH = _REPO_ROOT / "validation/data/manifests/validation_f_stage1_pilot.yaml"
REPORT_PATH = _REPO_ROOT / "validation/data/reports/validation_f_stage1_pilot_report.yaml"


def test_pilot_manifest_exists_and_valid():
    assert MANIFEST_PATH.exists(), f"Missing manifest: {MANIFEST_PATH}"
    with open(MANIFEST_PATH) as f:
        data = yaml.safe_load(f)
    assert len(data["entries"]) == 20
    assert data["stratum_achieved"]["sample_size"] == 20


def test_pilot_report_exists_and_matches_manifest():
    assert REPORT_PATH.exists(), f"Missing report: {REPORT_PATH}"
    with open(MANIFEST_PATH) as f:
        manifest = yaml.safe_load(f)
    with open(REPORT_PATH) as f:
        report = yaml.safe_load(f)

    manifest_pairs = {(e["pdb_id"], e["ccd_id"]) for e in manifest["entries"]}
    report_pairs = {(r["pdb_id"], r["ccd_id"]) for r in report["results"]}

    assert manifest_pairs == report_pairs, (
        f"Manifest and report entries diverge! "
        f"Only in manifest: {manifest_pairs - report_pairs}; "
        f"Only in report: {report_pairs - manifest_pairs}"
    )


def test_manifest_strata_derived_consistently_from_properties():
    with open(MANIFEST_PATH) as f:
        manifest = yaml.safe_load(f)

    charged_count = 0
    multi_stereo_count = 0
    symmetric_count = 0
    macrocycle_count = 0
    metal_proximal_count = 0

    for e in manifest["entries"]:
        p = e["properties"]
        s = e["strata"]

        # Check stratum perception rules
        expected_charged = (p["formal_charge"] != 0)
        expected_multi_stereo = (p["stereocentre_count"] >= 2)
        expected_symmetric = (p["automorphism_count"] > 1)
        expected_macrocycle = (p["max_ring_size"] >= 12)
        expected_metal_prox = (p["min_metal_dist_a"] is not None and p["min_metal_dist_a"] <= 3.5)

        assert s["charged"] == expected_charged, f"{e['pdb_id']}_{e['ccd_id']} charged flag inconsistent"
        assert s["multi_stereo"] == expected_multi_stereo, f"{e['pdb_id']}_{e['ccd_id']} multi_stereo flag inconsistent"
        assert s["symmetric"] == expected_symmetric, f"{e['pdb_id']}_{e['ccd_id']} symmetric flag inconsistent"
        assert s["macrocycle"] == expected_macrocycle, f"{e['pdb_id']}_{e['ccd_id']} macrocycle flag inconsistent"
        assert s["metal_proximal"] == expected_metal_prox, f"{e['pdb_id']}_{e['ccd_id']} metal_proximal flag inconsistent"

        if s["charged"]:
            charged_count += 1
        if s["multi_stereo"]:
            multi_stereo_count += 1
        if s["symmetric"]:
            symmetric_count += 1
        if s["macrocycle"]:
            macrocycle_count += 1
        if s["metal_proximal"]:
            metal_proximal_count += 1

    achieved = manifest["stratum_achieved"]
    assert achieved["charged_count"] == charged_count == 3
    assert achieved["multi_stereo_count"] == multi_stereo_count == 9
    assert achieved["symmetric_count"] == symmetric_count == 14
    assert achieved["macrocycle_count"] == macrocycle_count == 2
    assert achieved["metal_proximal_count"] == metal_proximal_count == 6


def test_report_arm_summaries_equal_cohort_size():
    with open(REPORT_PATH) as f:
        report = yaml.safe_load(f)

    n_results = len(report["results"])
    assert n_results == 20

    summary = report["summary"]
    for arm, counts in summary.items():
        total_arm_outcomes = sum(counts.values())
        assert total_arm_outcomes == n_results, (
            f"Arm {arm} summary total ({total_arm_outcomes}) does not equal cohort size ({n_results})"
        )


def test_reference_conflict_classification_consistency():
    """Verify that unresolvable Tier 1 vs Tier 2 conflicts are classified as EXCL across qualified arms."""
    with open(REPORT_PATH) as f:
        report = yaml.safe_load(f)

    conflict_ids = {"1OF6_DTY", "6YJA_2BA", "7AA0_R6B"}
    for r in report["results"]:
        sid = f"{r['pdb_id']}_{r['ccd_id']}"
        status_tmpl = r["arms"]["p_tmpl_f0"]["evaluation"]["status"]
        status_f0 = r["arms"]["p_xtal_f0"]["evaluation"]["status"]

        if sid in conflict_ids:
            assert status_tmpl == "EXCL", f"Expected {sid} to be EXCL in p_tmpl_f0, got {status_tmpl}"
            assert status_f0 == "EXCL", f"Expected {sid} to be EXCL in p_xtal_f0, got {status_f0}"
        else:
            assert status_tmpl == "CFS", f"Expected {sid} to be CFS in p_tmpl_f0, got {status_tmpl}"
            assert status_f0 == "CFS", f"Expected {sid} to be CFS in p_xtal_f0, got {status_f0}"
