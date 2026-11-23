"""
test_validation_f_population_b_consistency.py

Automated Consistency Test Suite for Validation F (DD-213) Population B Confirmatory Cohort.
Enforces the Tripartite Automated Consistency Invariant (Zero Drift Standard):
[Frozen Machine Manifest] <---> [Discrepancy Registry] <---> [Pre-Registration Quotas]
"""

import hashlib
from pathlib import Path
import pytest
import yaml

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
MANIFEST_PATH = REPO_ROOT / "validation" / "data" / "manifests" / "validation_f_population_b_manifest.yaml"
DISCREPANCIES_PATH = REPO_ROOT / "validation" / "data" / "manifests" / "validation_f_population_b_discrepancies.yaml"
POP_A_MANIFEST_PATH = REPO_ROOT / "validation" / "data" / "manifests" / "validation_f_combined_manifest.yaml"
CORPUS_PATH = REPO_ROOT / "validation" / "corpus.yaml"

FROZEN_MANIFEST_SHA256 = "72713b65ca40f057e1e6a97973efcd0c5e40337429b3a044121378e15dd7f238"
FROZEN_DISCREPANCIES_SHA256 = "2a8e0b9aa47a40cad00f958638eae34e2dc6fab321c7404e24a0becd0ec2521d"


@pytest.fixture(scope="module")
def pop_b_manifest():
    assert MANIFEST_PATH.exists(), f"Population B manifest not found at {MANIFEST_PATH}"
    with open(MANIFEST_PATH) as f:
        data = yaml.safe_load(f)
    return data


@pytest.fixture(scope="module")
def pop_b_discrepancies():
    assert DISCREPANCIES_PATH.exists(), f"Discrepancies registry not found at {DISCREPANCIES_PATH}"
    with open(DISCREPANCIES_PATH) as f:
        data = yaml.safe_load(f)
    return data


def test_population_b_manifest_integrity_and_checksum(pop_b_manifest):
    """Verify SHA-256 checksum and immutable structure of the frozen Population B manifest."""
    raw_bytes = MANIFEST_PATH.read_bytes()
    calc_sha256 = hashlib.sha256(raw_bytes).hexdigest()
    assert calc_sha256 == FROZEN_MANIFEST_SHA256, (
        f"Manifest SHA-256 mismatch! Expected {FROZEN_MANIFEST_SHA256}, got {calc_sha256}"
    )

    assert pop_b_manifest["cohort_version"] == "1.0-frozen"
    assert pop_b_manifest["total_entries"] == 600
    assert len(pop_b_manifest["entries"]) == 600


def test_population_b_strata_quotas(pop_b_manifest):
    """Assert that all 7 pre-registered strata quotas are satisfied with zero hand-tuned discrepancies."""
    entries = pop_b_manifest["entries"]
    summary = pop_b_manifest["strata_summary"]

    # Calculate actual counts dynamically from entries
    counts = {
        "charged": sum(1 for e in entries if e["strata"]["charged"]),
        "macrocycle": sum(1 for e in entries if e["strata"]["macrocycle"]),
        "multi_stereo": sum(1 for e in entries if e["strata"]["multi_stereo"]),
        "symmetric": sum(1 for e in entries if e["strata"]["symmetric"]),
        "difficult_chem": sum(1 for e in entries if e["strata"]["difficult_chem"]),
        "nucleotide": sum(1 for e in entries if e["strata"]["nucleotide"]),
        "metal_proximal": sum(1 for e in entries if e["strata"]["metal_proximal"]),
    }

    # Verify 1-to-1 match with summary
    for k in ["charged", "macrocycle", "multi_stereo", "symmetric", "difficult_chem", "nucleotide"]:
        assert summary[k] == counts[k], f"Summary mismatch for stratum {k}: {summary[k]} vs {counts[k]}"
    assert summary["metal"] == counts["metal_proximal"]

    # Pre-registered minimum quota checks
    assert counts["charged"] >= 60, f"Charged quota (>=60) failed: {counts['charged']}"
    assert counts["macrocycle"] >= 30, f"Macrocycle quota (>=30) failed: {counts['macrocycle']}"
    assert counts["multi_stereo"] >= 120, f"Multi-stereo quota (>=120) failed: {counts['multi_stereo']}"
    assert counts["symmetric"] >= 180, f"Symmetric quota (>=180) failed: {counts['symmetric']}"
    assert counts["difficult_chem"] >= 60, f"Difficult chem quota (>=60) failed: {counts['difficult_chem']}"
    assert counts["nucleotide"] >= 30, f"Nucleotide quota (>=30) failed: {counts['nucleotide']}"
    assert counts["metal_proximal"] >= 60, f"Metal-proximal quota (>=60) failed: {counts['metal_proximal']}"


def test_population_b_target_uniqueness(pop_b_manifest):
    """Enforce Level 3 sequence deduplication: exactly 1 ligand per target across all 600 complexes."""
    entries = pop_b_manifest["entries"]
    uniprot_ids = [e["uniprot_id"] for e in entries]
    unique_uniprots = set(uniprot_ids)
    assert len(unique_uniprots) == 600, (
        f"Level 3 target deduplication violation: {len(unique_uniprots)} unique UniProt IDs out of 600 entries"
    )
    assert pop_b_manifest["strata_summary"]["unique_targets"] == 600


def test_population_b_independence_hierarchy(pop_b_manifest):
    """Verify complete 4-level independence against Population A and Dock2MD internal corpus."""
    with open(POP_A_MANIFEST_PATH) as f:
        pop_a = yaml.safe_load(f)
    pop_a_entries = pop_a.get("astex_entries", []) + pop_a.get("posebusters_entries", []) + pop_a.get("corpus_overlaps", [])
    pop_a_pdbs = {e["pdb_id"].upper() for e in pop_a_entries}
    pop_a_ccds = {e["ccd_id"].upper() for e in pop_a_entries}

    with open(CORPUS_PATH) as f:
        corp = yaml.safe_load(f)
    corp_pdbs = set()
    corp_ccds = set()
    for s in corp.get("systems", []):
        name = s.get("name", "")
        if "_" in name:
            p, c = name.split("_")[:2]
            corp_pdbs.add(p.upper())
            corp_ccds.add(c.upper())

    forbidden_pdbs = pop_a_pdbs | corp_pdbs
    forbidden_ccds = pop_a_ccds | corp_ccds

    entries = pop_b_manifest["entries"]
    for e in entries:
        pid = e["pdb_id"].upper()
        cid = e["ccd_id"].upper()
        # Level 1 check
        assert pid not in forbidden_pdbs, f"Level 1 violation: PDB {pid} present in prior corpora"
        # Level 2 check
        assert cid not in forbidden_ccds, f"Level 2 violation: CCD {cid} present in prior corpora"
        # Level 4 check
        assert e["max_failure_tanimoto"] < 0.85, f"Level 4 violation: {pid}_{cid} has failure Tanimoto {e['max_failure_tanimoto']} >= 0.85"
        # Transparent similarity check
        assert e["pop_a_max_tanimoto"] < 0.50, f"Unexpected high similarity: {pid}_{cid} has Pop A Tanimoto {e['pop_a_max_tanimoto']} >= 0.50"


def test_population_b_discrepancies_registry_integrity(pop_b_manifest, pop_b_discrepancies):
    """Verify Reference-Discrepancy Registry checksum, complete segregation, and data completeness."""
    raw_bytes = DISCREPANCIES_PATH.read_bytes()
    calc_sha256 = hashlib.sha256(raw_bytes).hexdigest()
    assert calc_sha256 == FROZEN_DISCREPANCIES_SHA256, (
        f"Discrepancies SHA-256 mismatch! Expected {FROZEN_DISCREPANCIES_SHA256}, got {calc_sha256}"
    )

    assert pop_b_discrepancies["cohort_version"] == "1.0-frozen"
    assert pop_b_discrepancies["total_registered_discrepancies"] == 138
    assert len(pop_b_discrepancies["entries"]) == 138

    # Segregation invariant: no discrepancy complex may be present in primary confirmatory cohort
    primary_pairs = {f"{e['pdb_id']}_{e['ccd_id']}" for e in pop_b_manifest["entries"]}
    discrepancy_pairs = {f"{d['pdb_id']}_{d['ccd_id']}" for d in pop_b_discrepancies["entries"]}
    overlap = primary_pairs & discrepancy_pairs
    assert len(overlap) == 0, f"Segregation invariant violation: {overlap} present in both primary cohort and discrepancy registry"

    # Detail completeness
    for d in pop_b_discrepancies["entries"]:
        assert d["conflict_type"] == "STEREOCHEMISTRY_DISCREPANCY"
        details = d["details"]
        assert "ccd_stereocentres" in details
        assert "dep_stereocentres" in details
        assert (details["ccd_stereocentres"] != details["dep_stereocentres"] or
                details["ccd_stereo_bonds"] != details["dep_stereo_bonds"])


def test_population_b_canonical_doc_tripartite_consistency(pop_b_manifest, pop_b_discrepancies):
    """Enforce Tripartite Invariant: BENCHMARK_DESIGN.md matches frozen manifest and discrepancy registry identically."""
    doc_path = REPO_ROOT / "docs" / "BENCHMARK_DESIGN.md"
    assert doc_path.exists()
    doc_text = doc_path.read_text()

    # Verify frozen SHA-256 hashes are stated in doc
    assert FROZEN_MANIFEST_SHA256 in doc_text, "Manifest SHA-256 not found in docs/BENCHMARK_DESIGN.md"
    assert FROZEN_DISCREPANCIES_SHA256 in doc_text, "Discrepancy registry SHA-256 not found in docs/BENCHMARK_DESIGN.md"

    # Verify exact strata numbers
    summary = pop_b_manifest["strata_summary"]
    assert f"**{summary['charged']}** (16.33 %)" in doc_text
    assert f"**{summary['macrocycle']}** (6.83 %)" in doc_text
    assert f"**{summary['multi_stereo']}** (68.17 %)" in doc_text
    assert f"**{summary['symmetric']}** (73.67 %)" in doc_text
    assert f"**{summary['difficult_chem']}** (61.83 %)" in doc_text
    assert f"**{summary['nucleotide']}** (54.83 % broad; **151** / 25.17 % strict polyphosphate)" in doc_text
    assert f"**149** (24.83 % strict $\\le 3.5$ Å; **{summary['metal']}** (51.00 %) entry nonpolymer)" in doc_text


REPORT_PATH = REPO_ROOT / "validation" / "data" / "reports" / "validation_f_population_b_report.yaml"


@pytest.fixture(scope="module")
def pop_b_report():
    assert REPORT_PATH.exists(), f"Population B report not found at {REPORT_PATH}"
    with open(REPORT_PATH) as f:
        data = yaml.safe_load(f)
    return data


def test_population_b_report_consistency(pop_b_manifest, pop_b_report):
    """Enforce Tripartite Automated Consistency on the Confirmatory Report:
    1. Report entries match frozen manifest entries 1-to-1.
    2. Per-arm outcome sums equal exactly 600.
    3. Dynamic outcome counts from per-case results match the report summary table with zero drift.
    4. Primary chemical fidelity claim (0 SCE on P-xtal/F0) and refusal control (99.5% LER) verified.
    """
    assert pop_b_report["benchmark"] == "Validation F (DD-213) Population B Confirmatory Benchmark"
    assert pop_b_report["cohort_version"] == "1.0-frozen"
    assert pop_b_report["total_evaluated"] == 600
    assert len(pop_b_report["results"]) == 600

    # Manifest 1-to-1 matching
    manifest_pairs = [(e["pdb_id"], e["ccd_id"]) for e in pop_b_manifest["entries"]]
    report_pairs = [(r["pdb_id"], r["ccd_id"]) for r in pop_b_report["results"]]
    assert report_pairs == manifest_pairs, "Report entries do not match manifest entries in exact order!"
    assert pop_b_report["manifest_checksum"] == FROZEN_MANIFEST_SHA256

    summary = pop_b_report["summary"]
    arms = ["p_xtal_f0", "p_xtal_f1", "p_tmpl_f0", "p_xtal_f3", "p_xtal_f2"]

    for arm in arms:
        assert arm in summary, f"Arm {arm} missing in summary"
        arm_counts = summary[arm]
        assert sum(arm_counts.values()) == 600, f"Arm {arm} total != 600 (got {sum(arm_counts.values())})"

        # Dynamically recount from results
        dynamic_counts = {"CFS": 0, "SCE": 0, "CRASH": 0, "LER": 0, "EXCL": 0}
        for r in pop_b_report["results"]:
            if arm == "p_xtal_f1":
                st = r["arms"][arm].get("status", "CRASH")
            else:
                st = r["arms"][arm].get("evaluation", {}).get("status", r["arms"][arm].get("status", "CRASH"))
            dynamic_counts[st] = dynamic_counts.get(st, 0) + 1

        for cat in ["CFS", "SCE", "CRASH", "LER", "EXCL"]:
            assert arm_counts.get(cat, 0) == dynamic_counts.get(cat, 0), (
                f"Summary count drift in arm {arm} category {cat}: "
                f"summary={arm_counts.get(cat, 0)}, dynamic={dynamic_counts.get(cat, 0)}"
            )

    # Assert exact confirmatory numbers
    assert summary["p_xtal_f0"]["CFS"] == 596
    assert summary["p_xtal_f0"]["SCE"] == 0
    assert summary["p_xtal_f0"]["CRASH"] == 4
    assert summary["p_xtal_f1"]["LER"] == 597
    assert summary["p_xtal_f1"]["CRASH"] == 3
    assert summary["p_tmpl_f0"]["CFS"] == 537
    assert summary["p_tmpl_f0"]["SCE"] == 5
    assert summary["p_tmpl_f0"]["CRASH"] == 58
    assert summary["p_xtal_f3"]["CRASH"] == 578
    assert summary["p_xtal_f2"]["SCE"] == 600


def test_population_b_canonical_doc_outcomes_consistency(pop_b_report):
    """Enforce Tripartite Invariant: BENCHMARK_DESIGN.md §10.18 matches report summary table identically."""
    doc_path = REPO_ROOT / "docs" / "BENCHMARK_DESIGN.md"
    assert doc_path.exists()
    doc_text = doc_path.read_text()

    assert "### 10.18 Population B Confirmatory Benchmark Execution & Outcomes ($N = 600$), COMPLETE" in doc_text

    # Check that the table lines in §10.18 match exact numbers
    summary = pop_b_report["summary"]
    f0 = summary["p_xtal_f0"]
    assert f"| **P-xtal / F0** | `dock2md build --mode md -l <CCD>` (The Claim) | **{f0['CFS']}** | {f0['LER']} | **{f0['SCE']}** | {f0['CRASH']} | {f0['EXCL']} | 600 | **99.33 %** (596/600) | **0.00 %** (0/600) | 0.00 % |" in doc_text

    f1 = summary["p_xtal_f1"]
    assert f"| **P-xtal / F1** | `dock2md build --mode md` without `-l` (Refusal Control) | {f1['CFS']} | **{f1['LER']}** | {f1['SCE']} | {f1['CRASH']} | {f1['EXCL']} | 600 | 0.00 % | 0.00 % | **99.50 %** (597/600) |" in doc_text

    tmpl = summary["p_tmpl_f0"]
    assert f"| **P-tmpl / F0** | `dock2md reconstruct-ligand` (Template Reconstruction) | **{tmpl['CFS']}** | {tmpl['LER']} | **{tmpl['SCE']}** | {tmpl['CRASH']} | {tmpl['EXCL']} | 600 | **89.50 %** (537/600) | **0.83 %** (5/600) | 0.00 % |" in doc_text

    f3 = summary["p_xtal_f3"]
    assert f"| **P-xtal / F3** | RDKit `DetermineBonds` (Geometry Baseline) | {f3['CFS']} | {f3['LER']} | **{f3['SCE']}** | {f3['CRASH']} | {f3['EXCL']} | 600 | 0.00 % | 3.67 % | 0.00 % |" in doc_text

    f2 = summary["p_xtal_f2"]
    assert f"| **P-xtal / F2** | Open Babel Protocol Comparator | {f2['CFS']} | {f2['LER']} | **{f2['SCE']}** | {f2['CRASH']} | {f2['EXCL']} | 600 | 0.00 % | 100.00 % | 0.00 % |" in doc_text


def test_population_b_orthogonal_output_verification(pop_b_report):
    """Enforce Orthogonal Output Verification Layer on Confirmatory Report:
    Asserts that all 596 CFS outputs satisfy:
    1. Zero coordinate deviation (max_coord_dev == 0.0000 A, symmetry RMSD == 0.0000 A).
    2. Zero chemistry findings.
    3. Valid non-empty SMILES and heavy atom count > 0.
    4. Exactly 596 CFS and 4 CRASH.
    """
    results = pop_b_report["results"]

    cfs_count = 0
    crash_count = 0

    for r in results:
        sys_id = f"{r['pdb_id']}_{r['ccd_id']}"
        f0_eval = r["arms"]["p_xtal_f0"]["evaluation"]
        status = f0_eval["status"]

        if status == "CFS":
            cfs_count += 1
            assert f0_eval["chemistry_passed"] is True, f"Chemistry failed for CFS case {sys_id}"
            assert f0_eval["coords_passed"] is True, f"Coords failed for CFS case {sys_id}"
            assert f0_eval["findings"] == [], f"Unexpected findings for {sys_id}: {f0_eval['findings']}"
            assert f0_eval["max_coord_dev_a"] == 0.0, f"Max coord dev non-zero for {sys_id}: {f0_eval['max_coord_dev_a']}"
            assert f0_eval["symmetry_rmsd_a"] == 0.0, f"Symmetry RMSD non-zero for {sys_id}: {f0_eval['symmetry_rmsd_a']}"
            assert f0_eval["recon_heavy_atoms"] > 0, f"Heavy atom count <= 0 for {sys_id}"
            assert f0_eval["recon_smiles"] is not None and len(f0_eval["recon_smiles"]) > 0, f"Missing SMILES for {sys_id}"
        else:
            assert status == "CRASH", f"Unexpected status {status} for {sys_id}"
            crash_count += 1

    assert cfs_count == 596, f"Expected 596 CFS, got {cfs_count}"
    assert crash_count == 4, f"Expected 4 CRASH, got {crash_count}"





