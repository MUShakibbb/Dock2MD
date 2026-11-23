"""
tests/unit/test_val_g_confirmatory_consistency.py

Automated consistency regression test for Validation G Stage 2 Confirmatory Benchmark
Manifest (N = 96) and Prospective Reference-Ligand Rescue Substudy Manifest (N = 8).

Enforces the Tripartite Automated Consistency Invariant:
  [Frozen Machine Manifest] <---> [Canonical Tracking Doc §12]
asserting that:
1. Confirmatory manifest exists, parses cleanly, and defines exactly 96 entries:
   - 6 validated challenge strata with exactly 16 systems per stratum.
2. Rescue manifest exists, parses cleanly, and defines exactly 8 entries.
3. Strict Independence Guarantee: Zero overlap with the 1,123 historical quarantined PDB IDs
   (Validation F Pop A/B, Validation G Stage 1 pilot, VAL corpus, Astex 2006, PoseBusters v1.0).
4. Zero overlap between confirmatory cohort and rescue cohort.
5. All candidates satisfy pre-registered inclusion/exclusion and physical-chemical invariants.
"""

from pathlib import Path
import sys
import pytest
import yaml

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
CONFIRMATORY_MANIFEST = REPO_ROOT / "validation/data/manifests/val_g_confirmatory.yaml"
RESCUE_MANIFEST = REPO_ROOT / "validation/data/manifests/val_g_rescue.yaml"
BENCHMARK_DESIGN = REPO_ROOT / "docs/BENCHMARK_DESIGN.md"

EXPECTED_STRATA = {
    "S1_baseline",
    "S2_symmetry",
    "S3_stereochemistry",
    "S4_charged",
    "S5_flexible",
    "S6_metal_proximal",
}


def collect_quarantined_pdbs(repo_root: Path) -> set[str]:
    """Collect all PDB IDs previously used in any benchmark or corpus."""
    quarantined = set()
    manifest_files = [
        repo_root / "validation/corpus.yaml",
        repo_root / "validation/data/manifests/astex_diverse_2006.yaml",
        repo_root / "validation/data/manifests/posebusters_benchmark_v1.yaml",
        repo_root / "validation/data/manifests/validation_f_combined_manifest.yaml",
        repo_root / "validation/data/manifests/validation_f_stage1_pilot.yaml",
        repo_root / "validation/data/manifests/validation_f_population_b_manifest.yaml",
        repo_root / "validation/data/manifests/val_g_pilot.yaml",
    ]

    for p in manifest_files:
        if not p.exists():
            continue
        with open(p) as f:
            data = yaml.safe_load(f)
        if isinstance(data, dict):
            if "entries" in data:
                for e in data["entries"]:
                    if isinstance(e, dict) and "pdb_id" in e:
                        quarantined.add(e["pdb_id"].upper())
            if "astex_entries" in data:
                for e in data["astex_entries"]:
                    quarantined.add(e["pdb_id"].upper())
            if "posebusters_entries" in data:
                for e in data["posebusters_entries"]:
                    quarantined.add(e["pdb_id"].upper())
            if "systems" in data:
                for s in data["systems"]:
                    if isinstance(s, dict) and "pdb_id" in s and s["pdb_id"]:
                        quarantined.add(s["pdb_id"].upper())

    quarantined.update({"4EKK", "181L", "3HTB", "1IEP", "1RA2", "1CIL", "1HXW", "4EY7", "1OYT", "1FKB", "1MRQ"})
    return quarantined


def test_confirmatory_manifest_architecture_and_quotas():
    assert CONFIRMATORY_MANIFEST.exists(), f"Missing confirmatory manifest: {CONFIRMATORY_MANIFEST}"
    with open(CONFIRMATORY_MANIFEST) as f:
        data = yaml.safe_load(f)

    assert data["total_sample_size"] == 96
    assert len(data["entries"]) == 96

    quotas = data["stratum_quotas"]
    achieved = data["strata_achieved"]

    for stratum in EXPECTED_STRATA:
        assert quotas.get(stratum) == 16, f"Quota for {stratum} must be 16"
        assert achieved.get(stratum) == 16, f"Achieved for {stratum} must be 16"

    # Verify per-stratum entries sum to exactly 96
    stratum_counts = {s: 0 for s in EXPECTED_STRATA}
    for e in data["entries"]:
        s = e["stratum"]
        assert s in EXPECTED_STRATA, f"Unknown stratum: {s}"
        stratum_counts[s] += 1

    for s, count in stratum_counts.items():
        assert count == 16, f"Stratum {s} count {count} != 16"


def test_rescue_manifest_architecture():
    assert RESCUE_MANIFEST.exists(), f"Missing rescue manifest: {RESCUE_MANIFEST}"
    with open(RESCUE_MANIFEST) as f:
        data = yaml.safe_load(f)

    assert data["sample_size"] == 8
    assert len(data["entries"]) == 8


def test_strict_independence_zero_quarantine_overlap():
    quarantined = collect_quarantined_pdbs(REPO_ROOT)
    assert len(quarantined) >= 1100, f"Expected >= 1100 quarantined PDBs, found {len(quarantined)}"

    with open(CONFIRMATORY_MANIFEST) as f:
        conf_data = yaml.safe_load(f)
    with open(RESCUE_MANIFEST) as f:
        rescue_data = yaml.safe_load(f)

    conf_pdbs = {e["pdb_id"].upper() for e in conf_data["entries"]}
    rescue_pdbs = {e["pdb_id"].upper() for e in rescue_data["entries"]}

    assert len(conf_pdbs) == 96, "All 96 confirmatory PDB IDs must be unique"
    assert len(rescue_pdbs) == 8, "All 8 rescue PDB IDs must be unique"

    # Assert ZERO overlap with historical quarantined benchmark sets
    conf_quarantine_overlap = conf_pdbs & quarantined
    assert len(conf_quarantine_overlap) == 0, f"Confirmatory overlaps with quarantined PDBs: {conf_quarantine_overlap}"

    rescue_quarantine_overlap = rescue_pdbs & quarantined
    assert len(rescue_quarantine_overlap) == 0, f"Rescue overlaps with quarantined PDBs: {rescue_quarantine_overlap}"

    # Assert ZERO overlap between confirmatory and rescue sets
    inter_manifest_overlap = conf_pdbs & rescue_pdbs
    assert len(inter_manifest_overlap) == 0, f"Confirmatory overlaps with rescue PDBs: {inter_manifest_overlap}"


def test_confirmatory_physical_and_crystallographic_invariants():
    with open(CONFIRMATORY_MANIFEST) as f:
        data = yaml.safe_load(f)

    for entry in data["entries"]:
        pdb_id = entry["pdb_id"]
        res = entry["resolution"]
        props = entry["properties"]

        assert res <= 2.2, f"{pdb_id}: Resolution {res} > 2.2 Å threshold"
        assert 10 <= props["heavy_atoms"] <= 50, f"{pdb_id}: Heavy atoms {props['heavy_atoms']} outside [10, 50]"
        assert props["rotatable_bonds"] <= 12, f"{pdb_id}: Rotatable bonds {props['rotatable_bonds']} > 12"
        assert props["max_ring_size"] <= 16, f"{pdb_id}: Max ring size {props['max_ring_size']} > 16 (Meeko boundary)"

        stratum = entry["stratum"]
        if stratum == "S1_baseline":
            assert props["formal_charge"] == 0, f"{pdb_id}: S1 must be neutral"
            assert not props["has_metal"], f"{pdb_id}: S1 must not have metal"
            assert props["automorphism_count"] <= 4, f"{pdb_id}: S1 automorphism <= 4"
        elif stratum == "S2_symmetry":
            assert props["automorphism_count"] >= 2, f"{pdb_id}: S2 must have automorphism >= 2"
        elif stratum == "S3_stereochemistry":
            assert props["stereocentre_count"] >= 2, f"{pdb_id}: S3 must have stereocentres >= 2"
        elif stratum == "S4_charged":
            assert props["formal_charge"] != 0, f"{pdb_id}: S4 must have formal charge != 0"
        elif stratum == "S5_flexible":
            assert props["rotatable_bonds"] >= 8, f"{pdb_id}: S5 must have rotatable bonds >= 8"
        elif stratum == "S6_metal_proximal":
            assert props["has_metal"], f"{pdb_id}: S6 must have metal"
            assert props["metal_element"] in {"ZN", "MG", "CA", "MN", "FE"}, f"{pdb_id}: Metal {props['metal_element']} unsupported"


def test_rescue_physical_and_chemical_invariants():
    with open(RESCUE_MANIFEST) as f:
        data = yaml.safe_load(f)

    for entry in data["entries"]:
        pdb_id = entry["pdb_id"]
        res = entry["resolution"]
        props = entry["properties"]

        assert res <= 2.2, f"{pdb_id}: Resolution {res} > 2.2 Å threshold"
        assert 10 <= props["heavy_atoms"] <= 50, f"{pdb_id}: Heavy atoms {props['heavy_atoms']} outside [10, 50]"
        assert props["rotatable_bonds"] <= 12, f"{pdb_id}: Rotatable bonds {props['rotatable_bonds']} > 12"
        assert props["max_ring_size"] <= 16, f"{pdb_id}: Max ring size {props['max_ring_size']} > 16"


def test_canonical_documentation_parity():
    """Assert that Section 12 of docs/BENCHMARK_DESIGN.md matches manifest quotas."""
    assert BENCHMARK_DESIGN.exists()
    content = BENCHMARK_DESIGN.read_text(encoding="utf-8")

    assert "N = 96" in content or "N ≈ 96" in content
    assert "S1: Baseline Diversity ($n = 16$)" in content or "Stratum S1: Baseline Diversity ($n = 16$)" in content
    assert "S2: Topological Symmetry ($n = 16$)" in content or "Stratum S2: Topological Symmetry ($n = 16$)" in content
    assert "S3: Stereochemical Complexity ($n = 16$)" in content or "Stratum S3: Stereochemical Complexity ($n = 16$)" in content
    assert "S4: Formal Charge ($n = 16$)" in content or "Stratum S4: Formal Charge ($n = 16$)" in content
    assert "S5: Conformational Flexibility ($n = 16$)" in content or "Stratum S5: Conformational Flexibility ($n = 16$)" in content
    assert "S6: Metal-Proximal Coordination ($n = 16$)" in content or "Stratum S6: Metal-Proximal Coordination ($n = 16$)" in content
    assert "Reference-Ligand Rescue Substudy" in content
    assert "12.8 Formal Stage 2 Confirmatory Benchmark and Rescue Substudy Closure" in content
    assert "**COMPLETE** — Stage 1 Pilot qualified" in content


def test_stage2_closure_report_consistency():
    """Assert the Tripartite Automated Consistency between manifest, report, and documentation."""
    import json

    conf_rep_path = REPO_ROOT / "validation/data/reports/val_g_confirmatory_report.json"
    resc_rep_path = REPO_ROOT / "validation/data/reports/val_g_rescue_report.json"

    assert conf_rep_path.exists(), f"Missing {conf_rep_path}"
    assert resc_rep_path.exists(), f"Missing {resc_rep_path}"

    with open(conf_rep_path) as f:
        conf_rep = json.load(f)
    with open(resc_rep_path) as f:
        resc_rep = json.load(f)

    # 1. 1-to-1 match between manifest and report
    with open(CONFIRMATORY_MANIFEST) as f:
        conf_man = yaml.safe_load(f)
    with open(RESCUE_MANIFEST) as f:
        resc_man = yaml.safe_load(f)

    man_pdbs = [e["pdb_id"] for e in conf_man["entries"]]
    rep_pdbs = [e["pdb_id"] for e in conf_rep["entries"]]
    assert man_pdbs == rep_pdbs, "Manifest PDB order must match report PDB order 1-to-1"

    resc_man_pdbs = [e["pdb_id"] for e in resc_man["entries"]]
    resc_rep_pdbs = [e["pdb_id"] for e in resc_rep["entries"]]
    assert resc_man_pdbs == resc_rep_pdbs, "Rescue manifest PDB order must match report PDB order 1-to-1"

    # 2. Confirmatory summary partition
    s = conf_rep["summary"]
    assert s["total_attempted"] == 96
    c = s["endpoint_c_validator_correctness"]
    assert c["valid"] == 58
    assert c["tool_limit"] == 11
    assert c["crash"] == 27
    assert c["silent_chemical_errors"] == 0
    assert c["valid"] + c["tool_limit"] + c["crash"] == 96

    # 3. Decoupled endpoints
    assert s["endpoint_a_sampling"]["success"] == 41
    assert s["endpoint_b_ranking"]["success"] == 25
    assert s["endpoint_b_ranking"]["scoring_failures"] == 16

    # 4. Rescue substudy key verification (26AE SAM)
    e_26ae = [e for e in resc_rep["entries"] if e["pdb_id"] == "26AE"][0]
    path_a = e_26ae["path_a_authoritative"]
    path_b = e_26ae["path_b_perceived"]

    assert path_a["best_rmsd"] <= 1.0, f"26AE Path A best RMSD {path_a['best_rmsd']} > 1.0"
    assert path_a["sampling_status"] == "SUCCESS"
    assert path_a["ranking_status"] == "FAILURE"

    assert path_b["best_rmsd"] > 4.0, f"26AE Path B best RMSD {path_b['best_rmsd']} <= 4.0"
    assert path_b["sampling_status"] == "FAILURE"
    assert path_b["ranking_status"] == "FAILURE"

