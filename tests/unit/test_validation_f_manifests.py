"""Unit tests for Validation F (DD-213) Gate 1 and Gate 2 manifests."""

from pathlib import Path
import sys
import yaml
import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))


def test_ccd_snapshot_manifest_valid():
    manifest_path = REPO_ROOT / "validation" / "data" / "ccd" / "ccd_snapshot.yaml"
    assert manifest_path.exists(), "ccd_snapshot.yaml must exist on disk"
    
    with open(manifest_path) as f:
        data = yaml.safe_load(f)
    
    snapshot = data.get("snapshot", {})
    assert snapshot.get("status") == "VERIFIED_ON_DISK"
    assert snapshot.get("sha256") == "f00208bb29f7620cfcd710e35f5022f93863b8ae66ba112f27665e837e877df3"
    assert snapshot.get("component_count") == 51106
    assert snapshot.get("size_bytes") == 118696509
    assert snapshot.get("file_name") == "components.cif.gz"


def test_astex_manifest_structure_and_counts():
    manifest_path = REPO_ROOT / "validation" / "data" / "manifests" / "astex_diverse_2006.yaml"
    assert manifest_path.exists(), "astex_diverse_2006.yaml must exist on disk"
    
    with open(manifest_path) as f:
        data = yaml.safe_load(f)
    
    entries = data.get("entries", [])
    assert len(entries) == 85, f"Expected 85 Astex entries, got {len(entries)}"
    assert data.get("total_entries") == 85
    
    # Check overlap tagging
    prior_members = [e for e in entries if e.get("prior_corpus_member")]
    assert len(prior_members) == 1, f"Expected exactly 1 prior corpus member in Astex, got {len(prior_members)}"
    assert prior_members[0]["pdb_id"] == "1OYT"
    assert prior_members[0]["ccd_id"] == "FSN"
    assert prior_members[0]["corpus_id"] == "VAL-011"


def test_posebusters_manifest_structure_and_counts():
    manifest_path = REPO_ROOT / "validation" / "data" / "manifests" / "posebusters_benchmark_v1.yaml"
    assert manifest_path.exists(), "posebusters_benchmark_v1.yaml must exist on disk"
    
    with open(manifest_path) as f:
        data = yaml.safe_load(f)
    
    entries = data.get("entries", [])
    assert len(entries) == 428, f"Expected 428 PoseBusters entries, got {len(entries)}"
    assert data.get("total_entries") == 428
    
    prior_members = [e for e in entries if e.get("prior_corpus_member")]
    assert len(prior_members) == 0, f"Expected 0 prior corpus members in PoseBusters set, got {len(prior_members)}"


def test_combined_manifest_disjoint_and_consistent():
    manifest_path = REPO_ROOT / "validation" / "data" / "manifests" / "validation_f_combined_manifest.yaml"
    assert manifest_path.exists(), "validation_f_combined_manifest.yaml must exist on disk"
    
    with open(manifest_path) as f:
        data = yaml.safe_load(f)
    
    assert data.get("total_unique_entries") == 513
    assert data.get("astex_count") == 85
    assert data.get("posebusters_count") == 428
    assert data.get("dataset_overlap_count") == 0
    assert data.get("corpus_overlap_count") == 1
    
    corpus_overlaps = data.get("corpus_overlaps", [])
    assert len(corpus_overlaps) == 1
    assert corpus_overlaps[0]["pdb_id"] == "1OYT"
    assert corpus_overlaps[0]["corpus_id"] == "VAL-011"


def test_manifest_overlap_against_corpus_yaml():
    corpus_path = REPO_ROOT / "validation" / "corpus.yaml"
    with open(corpus_path) as f:
        corpus = yaml.safe_load(f)
    
    corpus_pdbs = set()
    for s in corpus.get("systems", []):
        prov = s.get("provenance", {})
        if prov and prov.get("identifier"):
            corpus_pdbs.add(prov["identifier"].upper())
    
    combined_path = REPO_ROOT / "validation" / "data" / "manifests" / "validation_f_combined_manifest.yaml"
    with open(combined_path) as f:
        combined = yaml.safe_load(f)
    
    all_entries = combined.get("astex_entries", []) + combined.get("posebusters_entries", [])
    for entry in all_entries:
        pdb = entry["pdb_id"].upper()
        is_prior = entry["prior_corpus_member"]
        if pdb in corpus_pdbs:
            assert is_prior, f"{pdb} is in corpus.yaml but prior_corpus_member is False"
        else:
            assert not is_prior, f"{pdb} is NOT in corpus.yaml but prior_corpus_member is True"


def test_stage1_pilot_manifest_valid():
    pilot_path = REPO_ROOT / "validation" / "data" / "manifests" / "validation_f_stage1_pilot.yaml"
    assert pilot_path.exists(), "validation_f_stage1_pilot.yaml must exist on disk"

    with open(pilot_path) as f:
        pilot = yaml.safe_load(f)

    entries = pilot.get("entries", [])
    assert len(entries) == 20, f"Expected 20 pilot entries, got {len(entries)}"
    assert pilot.get("source_candidate_count") == 512
    assert pilot.get("prng_seed") == 20260905

    # Check corpus exclusion
    corpus_path = REPO_ROOT / "validation" / "corpus.yaml"
    with open(corpus_path) as f:
        corpus = yaml.safe_load(f)
    corpus_pdbs = {s["provenance"]["identifier"].upper() for s in corpus.get("systems", []) if s.get("provenance", {}).get("identifier")}

    for e in entries:
        assert e["pdb_id"].upper() not in corpus_pdbs, f"Prior corpus member {e['pdb_id']} leaked into pilot!"

    # Verify quotas
    achieved = pilot.get("stratum_achieved", {})
    assert achieved.get("charged_count", 0) >= 3
    assert achieved.get("multi_stereo_count", 0) >= 3
    assert achieved.get("symmetric_count", 0) >= 3
    assert achieved.get("metal_proximal_count", 0) >= 3
    assert achieved.get("macrocycle_count", 0) >= 2

    # Check sum of entry flags matches stratum_achieved
    assert sum(1 for e in entries if e["strata"]["charged"]) == achieved["charged_count"]
    assert sum(1 for e in entries if e["strata"]["multi_stereo"]) == achieved["multi_stereo_count"]
    assert sum(1 for e in entries if e["strata"]["symmetric"]) == achieved["symmetric_count"]
    assert sum(1 for e in entries if e["strata"]["macrocycle"]) == achieved["macrocycle_count"]
    assert sum(1 for e in entries if e["strata"]["metal_proximal"]) == achieved["metal_proximal_count"]


def test_stage1_pilot_reproducibility():
    zip_path = Path("/mnt/d/Research_works/Dock2MD/benchmark_data/validation_f/datasets/posebusters_paper_data.zip")
    if not zip_path.exists():
        pytest.skip("PoseBusters raw zip not available on this host")

    from validation.sample_stage1_pilot import sample_stage1_pilot
    import tempfile

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_output = Path(tmpdir) / "test_pilot.yaml"
        manifest_data = sample_stage1_pilot(output_path=tmp_output)

        with open(REPO_ROOT / "validation" / "data" / "manifests" / "validation_f_stage1_pilot.yaml") as f:
            canonical_data = yaml.safe_load(f)

        assert len(manifest_data["entries"]) == 20
        assert manifest_data["rejection_sampling_trials"] > 0

        # Verify entry-for-entry identity
        for gen_entry, can_entry in zip(manifest_data["entries"], canonical_data["entries"]):
            assert gen_entry["pdb_id"] == can_entry["pdb_id"]
            assert gen_entry["ccd_id"] == can_entry["ccd_id"]
            assert gen_entry["strata"] == can_entry["strata"]
            assert gen_entry["properties"] == can_entry["properties"]


def test_stage1_pilot_report_and_provenance():
    report_path = REPO_ROOT / "validation" / "data" / "reports" / "validation_f_stage1_pilot_report.yaml"
    assert report_path.exists(), "validation_f_stage1_pilot_report.yaml must exist on disk"

    with open(report_path) as f:
        report = yaml.safe_load(f)

    assert report["pilot_size"] == 20
    assert len(report["results"]) == 20

    prov = report["provenance"]
    assert prov["ccd_checksum"] == "f00208bb29f7620cfcd710e35f5022f93863b8ae66ba112f27665e837e877df3"
    assert prov["taxonomy_version"] == "1.1.0"
    assert prov["docking_engine"]["name"] == "smina"
    assert "OPEN" in prov["docking_engine"]["status"]

    summary = report["summary"]
    # P-xtal/F1 must be 100% loud refusal (LER)
    assert summary["p_xtal_f1"]["LER"] == 20
    assert summary["p_xtal_f1"]["SCE"] == 0
    assert summary["p_xtal_f1"]["CRASH"] == 0

    # Post DD-215: 0 CRASH across all arms. 3 unresolvable Tier 1 vs Tier 2 stereochemistry
    # conflicts (1OF6_DTY, 6YJA_2BA, 7AA0_R6B) move to adjudication set (EXCL under §10.5/§10.6).
    assert summary["p_xtal_f0"]["CFS"] == 17
    assert summary["p_xtal_f0"]["EXCL"] == 3
    assert summary["p_xtal_f0"]["CRASH"] == 0
    assert summary["p_xtal_f0"]["SCE"] == 0

    # P-tmpl/F0: 17 CFS, 3 EXCL (reference conflict), 0 SCE, 0 CRASH
    assert summary["p_tmpl_f0"]["CFS"] == 17
    assert summary["p_tmpl_f0"]["EXCL"] == 3
    assert summary["p_tmpl_f0"]["SCE"] == 0
    assert summary["p_tmpl_f0"]["CRASH"] == 0

    # P-xtal/F2 (Open Babel): 17 SCE, 3 EXCL
    assert summary["p_xtal_f2"]["SCE"] == 17
    assert summary["p_xtal_f2"]["EXCL"] == 3

    # P-xtal/F3 (RDKit DetermineBonds): 18 CRASH, 2 SCE, 0 CFS
    assert summary["p_xtal_f3"]["CRASH"] == 18

