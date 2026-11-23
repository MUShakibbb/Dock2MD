"""
test_validation_f_stage2_consistency.py

Automated Consistency Test Suite for Validation F (DD-213) Stage 2 Production Execution.
Enforces the Tripartite Automated Consistency Invariant (Zero Drift Standard):
[Frozen Machine Manifest] <---> [Machine-Readable Report] <---> [Canonical Tracking Doc]
"""

from pathlib import Path
import pytest
import yaml

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
MANIFEST_PATH = REPO_ROOT / "validation" / "data" / "manifests" / "validation_f_combined_manifest.yaml"
REPORT_PATH = REPO_ROOT / "validation" / "data" / "reports" / "validation_f_stage2_report.yaml"


@pytest.fixture(scope="module")
def stage2_data():
    if not REPORT_PATH.exists():
        pytest.skip(f"Stage 2 report not found at {REPORT_PATH} (run validation/run_stage2_production.py first)")

    with open(MANIFEST_PATH) as f:
        manifest = yaml.safe_load(f)

    with open(REPORT_PATH) as f:
        report = yaml.safe_load(f)

    return manifest, report


def test_stage2_manifest_to_report_one_to_one(stage2_data):
    """Assert that the 512 independent candidates in manifest match report results 1-to-1."""
    manifest, report = stage2_data

    independent_manifest_entries = []
    for e in manifest["astex_entries"]:
        if not e.get("prior_corpus_member"):
            independent_manifest_entries.append(f"{e['pdb_id']}_{e['ccd_id']}")
    for e in manifest["posebusters_entries"]:
        if not e.get("prior_corpus_member"):
            independent_manifest_entries.append(f"{e['pdb_id']}_{e['ccd_id']}")

    assert len(independent_manifest_entries) == 512, "Must have exactly 512 independent manifest entries"

    report_entries = [f"{r['pdb_id']}_{r['ccd_id']}" for r in report["results"]]
    assert len(report_entries) == 512, "Report results must contain exactly 512 entries"

    assert sorted(independent_manifest_entries) == sorted(report_entries), (
        "Manifest independent entries and report result entries must match 1-to-1 with zero drift"
    )


def test_stage2_summary_arithmetic_equality(stage2_data):
    """Assert that report summary counts exactly equal the sum of per-case outcomes for each arm."""
    _, report = stage2_data
    results = report["results"]
    summary = report["summary"]

    for arm in ["p_xtal_f0", "p_xtal_f1", "p_tmpl_f0", "p_xtal_f3", "p_xtal_f2"]:
        assert arm in summary, f"Arm {arm} must be present in report summary"
        arm_summary = summary[arm]
        total_arm_outcomes = sum(arm_summary.values())
        assert total_arm_outcomes == 512, f"Arm {arm} outcomes ({total_arm_outcomes}) must sum to 512"

        # Count directly from results
        direct_counts = {"CFS": 0, "SCE": 0, "CRASH": 0, "EXCL": 0, "LER": 0}
        for r in results:
            if arm == "p_xtal_f1":
                st = r["arms"][arm].get("status")
            else:
                st = r["arms"][arm].get("evaluation", {}).get("status", r["arms"][arm].get("status"))
            assert st in direct_counts, f"Unrecognized outcome status {st} for {arm}"
            direct_counts[st] += 1

        for st, count in direct_counts.items():
            assert arm_summary.get(st, 0) == count, (
                f"Summary count mismatch for arm {arm} status {st}: summary has {arm_summary.get(st, 0)}, but results count {count}"
            )


def test_stage2_provenance_and_mandatory_declarations(stage2_data):
    """Verify mandatory report declarations under §10.6."""
    _, report = stage2_data
    prov = report["provenance"]

    assert prov.get("dock2md_commit") is not None
    assert prov.get("ccd_snapshot_date") is not None
    assert prov.get("ccd_checksum") == "f00208bb29f7620cfcd710e35f5022f93863b8ae66ba112f27665e837e877df3"
    assert prov.get("taxonomy_version") == "1.1.0"
    assert prov.get("posebusters_version") is not None
    assert prov.get("openbabel_version") is not None
    assert prov.get("spyrmsd_version") is not None


def test_stage2_benchmark_design_doc_consistency(stage2_data):
    """Enforce Tripartite Invariant: report numbers match BENCHMARK_DESIGN.md §1 & §10.14 identically."""
    _, report = stage2_data
    doc_path = REPO_ROOT / "docs" / "BENCHMARK_DESIGN.md"
    assert doc_path.exists()
    doc_text = doc_path.read_text()

    # Section 1 Master table
    assert (
        "| **Validation F** | Across experimentally determined complexes, how often is a reconstruction *silently* chemically wrong? | **Population A: COMPLETE (Discovery / Development Baseline, N = 512, see §10.14)**; **Population B: COMPLETE (Confirmatory Benchmark, N = 600, see §10.18)** |" in doc_text
        or "| **Validation F** | Across experimentally determined complexes, how often is a reconstruction *silently* chemically wrong? | **Population A: COMPLETE (Discovery / Development Baseline, N = 512, see §10.14)**; **Population B: COHORT FROZEN & VERIFIED (Confirmatory Benchmark, N = 600, see §10.16)** |" in doc_text
        or "| **Validation F** | Across experimentally determined complexes, how often is a reconstruction *silently* chemically wrong? | **Population A: COMPLETE (Discovery / Development Baseline, N = 512, see §10.14)**; **Population B: PRE-REGISTERED & FROZEN (Confirmatory Benchmark, N = 600, see §10.15)** |" in doc_text
    )


    # Section 10.14 subsection header
    assert "### 10.14 Population A Scored Run Result — Discovery / Development Corpus (Frozen Baseline), CLOSED" in doc_text

    # Check Arm outcome summary table in §10.14
    assert "| **P-xtal / F0** | `dock2md build --mode md -l <CCD>` (claim) | **451** | 0 | **0** | **0** | **61** | 512 | **0.00 %** (0/451) | **100.00 %** (451/451) | 0.00 % |" in doc_text
    assert "| **P-xtal / F1** | `dock2md build --mode md` without `-l` (refusal control) | 0 | **512** | 0 | 0 | 0 | 512 | — | 0.00 % | **100.00 %** (512/512) |" in doc_text
    assert "| **P-tmpl / F0 (v2)** | `reconstruct-ligand` (DD-217 remediated) | **450** | **1** | **0** | **0** | **61** | 512 | **0.00 %** (0/451) | **99.78 %** (450/451) | **0.22 %** (1/451) |" in doc_text
    assert "| P-tmpl / F0 (v1) | `reconstruct-ligand` (pre-remediation baseline) | 445 | 0 | 6 | 0 | 61 | 512 | 1.33 % (6/451) | 98.67 % (445/451) | 0.00 % |" in doc_text

    # Stratum representation in §10.14
    strata = report["stratum_representation"]
    assert f"- Charged ligands: {strata['charged_ligands']} " in doc_text
    assert f"- Multi-stereocentre ligands: {strata['multi_stereocentre_ligands']} " in doc_text
    assert f"- Symmetric ligands (automorphisms $> 1$): {strata['symmetric_ligands']} " in doc_text
    assert f"- Macrocyclic ligands: {strata['macrocyclic_ligands']} " in doc_text
    assert f"- Metal-proximal complexes: {strata['metal_proximal_complexes']} " in doc_text


