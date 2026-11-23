"""
tests/unit/test_val_g_pilot_consistency.py

Automated consistency regression test for Validation G Stage 1 Pilot Manifest (N = 19).
Enforces the Tripartite Automated Consistency Invariant:
  [Frozen Machine Manifest] <---> [Canonical Tracking Doc]
asserting that:
1. Manifest exists, parses cleanly, and defines the revised N = 19 architecture:
   - 18 stratified challenge systems across 6 strata (3 per stratum).
   - 1 dedicated paired real-world case study (4EKK).
2. Each stratum in the 18-system challenge cohort has exactly 3 assigned systems satisfying pre-registered physical/chemical properties.
3. 3HTB and 4EY7 are strictly absent from rescue categories.
4. The 4EKK case study specifies both paired pathways (Path A and Path B),
   explicitly separates Endpoint A (chemical fidelity) and Endpoint B (docking consequences),
   and documents controlled experimental variables.
"""

from pathlib import Path
import yaml
import pytest

_REPO_ROOT = Path(__file__).resolve().parents[2]
MANIFEST_PATH = _REPO_ROOT / "validation/data/manifests/val_g_pilot.yaml"

EXPECTED_STRATA = {
    "S1_baseline",
    "S2_symmetry",
    "S3_stereochemistry",
    "S4_charged",
    "S5_flexible",
    "S6_metal_proximal",
}


def test_val_g_pilot_manifest_exists_and_architecture():
    assert MANIFEST_PATH.exists(), f"Missing manifest: {MANIFEST_PATH}"
    with open(MANIFEST_PATH) as f:
        data = yaml.safe_load(f)

    assert data["sample_size"] == 19
    arch = data["cohort_architecture"]
    assert arch["stratified_challenge_count"] == 18
    assert arch["dedicated_case_study_count"] == 1
    assert arch["strata_count"] == 6
    assert arch["per_stratum_quota"] == 3
    assert len(data["entries"]) == 18

    quotas = data["stratum_quotas"]
    achieved = data["strata_achieved"]

    for stratum in EXPECTED_STRATA:
        assert quotas.get(stratum) == 3, f"Quota for {stratum} must be 3"
        assert achieved.get(stratum) == 3, f"Achieved for {stratum} must be 3"


def test_val_g_pilot_unique_identifiers_and_valid_provenance():
    with open(MANIFEST_PATH) as f:
        data = yaml.safe_load(f)

    pairs = set()
    allowed_datasets = {"astex", "corpus", "posebusters", "rcsb"}

    for entry in data["entries"]:
        pdb_id = entry["pdb_id"]
        ccd_id = entry["ccd_id"]
        dataset = entry["dataset"]
        stratum = entry["stratum"]

        assert len(pdb_id) == 4, f"Invalid PDB ID: {pdb_id}"
        assert len(ccd_id) >= 2, f"Invalid CCD ID: {ccd_id}"
        assert dataset in allowed_datasets, f"Unexpected dataset {dataset} for {pdb_id}"
        assert stratum in EXPECTED_STRATA, f"Unknown stratum {stratum} for {pdb_id}"

        pair = (pdb_id, ccd_id)
        assert pair not in pairs, f"Duplicate entry: {pair}"
        pairs.add(pair)

    assert len(pairs) == 18

    # Verify 3HTB and 4EY7 are excluded from the challenge entries
    pdbs_in_cohort = {e["pdb_id"] for e in data["entries"]}
    assert "3HTB" not in pdbs_in_cohort, "3HTB must not be in the cohort entries"
    assert "4EY7" not in pdbs_in_cohort, "4EY7 must not be in the cohort entries"


def test_val_g_pilot_strata_physical_invariants():
    with open(MANIFEST_PATH) as f:
        data = yaml.safe_load(f)

    counts = {s: 0 for s in EXPECTED_STRATA}

    for entry in data["entries"]:
        stratum = entry["stratum"]
        props = entry["properties"]
        counts[stratum] += 1

        if stratum == "S1_baseline":
            assert props["formal_charge"] == 0, f"{entry['pdb_id']} S1 must be neutral"
            assert not props["has_metal"], f"{entry['pdb_id']} S1 must not have proximal metal"
        elif stratum == "S2_symmetry":
            assert props["automorphism_count"] >= 2, f"{entry['pdb_id']} S2 must have automorphism >= 2"
        elif stratum == "S3_stereochemistry":
            assert props["stereocentre_count"] >= 2, f"{entry['pdb_id']} S3 must have stereocentres >= 2"
        elif stratum == "S4_charged":
            assert props["formal_charge"] != 0, f"{entry['pdb_id']} S4 must have formal_charge != 0"
        elif stratum == "S5_flexible":
            assert props["rotatable_bonds"] >= 8, f"{entry['pdb_id']} S5 must have rotatable_bonds >= 8"
        elif stratum == "S6_metal_proximal":
            assert props["has_metal"], f"{entry['pdb_id']} S6 must have metal present"
            assert props["metal_element"] is not None

    for stratum, count in counts.items():
        assert count == 3, f"Stratum {stratum} count is {count}, expected 3"


def test_val_g_pilot_case_study_schema_and_endpoints():
    with open(MANIFEST_PATH) as f:
        data = yaml.safe_load(f)

    cs = data.get("case_study")
    assert cs is not None, "Manifest must contain 'case_study' section"
    assert cs["pdb_id"] == "4EKK"
    assert cs["ccd_id"] == "ANP"
    assert cs["ligand_selector"] == "A:ANP:501"

    # Verify paired pathways
    pp = cs["paired_pathways"]
    assert "path_a_authoritative" in pp
    assert "path_b_perceived" in pp

    # Verify explicit separation of Endpoint A and Endpoint B
    ep = cs["endpoints"]
    assert "endpoint_a_chemical_fidelity" in ep
    assert "endpoint_b_docking_consequences" in ep
    assert "chemical_graph_identity" in ep["endpoint_a_chemical_fidelity"]["metrics"]
    assert "symmetry_corrected_rmsd" in ep["endpoint_b_docking_consequences"]["metrics"]

    # Verify controlled variables
    cv = cs["controlled_variables"]
    assert cv["docking_engine"] == "vina"
    assert cv["search_exhaustiveness"] == 8
    assert cv["random_seed"] == 20260906
    assert cv["num_modes"] == 9


def test_val_g_pilot_doc_parity():
    """Assert tripartite consistency between manifest and docs/BENCHMARK_DESIGN.md."""
    doc_path = _REPO_ROOT / "docs/BENCHMARK_DESIGN.md"
    assert doc_path.exists()
    doc_text = doc_path.read_text()

    with open(MANIFEST_PATH) as f:
        data = yaml.safe_load(f)

    # All 18 challenge entries must appear in Section 11 of BENCHMARK_DESIGN.md
    for entry in data["entries"]:
        pdb_id = entry["pdb_id"]
        ccd_id = entry["ccd_id"]
        assert pdb_id in doc_text, f"PDB ID {pdb_id} from manifest missing in {doc_path}"
        assert ccd_id in doc_text, f"CCD ID {ccd_id} from manifest missing in {doc_path}"

    # Case study must appear in BENCHMARK_DESIGN.md
    assert "4EKK" in doc_text
    assert "ANP" in doc_text


def test_val_g_pilot_report_consistency():
    """Assert tripartite consistency between manifest and validation report."""
    import json
    report_path = _REPO_ROOT / "validation/data/reports/val_g_pilot_report.json"
    assert report_path.exists(), f"Report missing: {report_path}"

    with open(MANIFEST_PATH) as f:
        manifest_data = yaml.safe_load(f)

    with open(report_path) as f:
        report_data = json.load(f)

    # 1. 1-to-1 matching of challenge entries
    manifest_pdbs = [e["pdb_id"] for e in manifest_data["entries"]]
    report_pdbs = [e["pdb_id"] for e in report_data["challenge_entries"]]
    assert manifest_pdbs == report_pdbs

    # 2. Case study presence
    assert "case_study_4ekk" in report_data
    assert "path_a_authoritative" in report_data["case_study_4ekk"]
    assert "path_b_perceived" in report_data["case_study_4ekk"]

    # 3. Sum of outcomes equals 18
    summary = report_data["summary"]
    total = summary["completed_count"] + summary["ler_count"] + summary["external_tool_limitation_count"] + summary["crash_count"]
    assert total == 18

    # 4. Zero silent chemical errors and zero unhandled crashes
    assert summary["silent_chemical_errors"] == 0
    assert summary["crash_count"] == 0


