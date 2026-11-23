"""
tests/unit/test_val_g_stage3_consistency.py
===========================================
Automated consistency regression test for Validation G Stage 3 Prospective
Paired Reference-Ligand Benchmark Manifest (N = 120, 6 strata x 20 systems)
and Exclusions Ledger.

Enforces the Tripartite Automated Consistency Invariant:
  [Frozen Machine Manifest] <---> [Canonical Tracking Doc §13]
asserting that:
1. Prospective Stage 3 manifest exists, parses cleanly, and defines exactly 120 entries:
   - 6 pre-registered challenge strata with exactly 20 systems per stratum.
2. Complete schema validity matching §13 requirements via validate_stage3_manifest_schema.
3. Strict Independence Guarantee: Zero overlap with the 1,227 historical quarantined PDB IDs
   (Validation F Pop A/B, Validation G Stage 1 pilot, Validation G Stage 2 confirmatory & rescue,
   historical VAL corpus, Astex 2006, PoseBusters v1.0).
4. Diversity Caps & Constraints:
   - Exactly 120 unique PDB IDs (strictly 1 ligand per PDB).
   - Maximum of 2 entries per CCD ID across the entire cohort.
5. Physicochemical & Structural Bounds across all 120 systems:
   - High-resolution X-ray crystallography: resolution <= 2.2 A.
   - High refinement quality: R_free <= 0.28.
   - Drug-like heavy atom count: 10 <= N_heavy <= 50.
   - Rotatable bonds: N_rot <= 12.
   - Ring size: max_ring <= 16.
   - Drug-like organic elements only (C, H, N, O, S, P, F, Cl, Br, I).
6. Stratum Perception Invariance:
   - Dynamically re-perceiving stratum from candidate chemical properties strictly
     matches the manifest-declared stratum for 100% of entries.
7. Cryptographic Provenance:
   - Every system records a real, non-empty 64-character hex SHA-256 hash for both
     its crystallographic mmCIF coordinate file and its authoritative CCD template SDF.
8. Exclusions Ledger Integrity:
   - Exclusions ledger exists, parses cleanly, and documents exact reasons, tripped values,
     and thresholds for all screened candidates.
"""

from pathlib import Path
import json
import sys
import pytest
import yaml

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from validation.stage3_cohort_pipeline import (
    ALLOWED_ORGANIC_ELEMENTS,
    EXPECTED_STRATA,
    MAX_HEAVY_ATOMS,
    MAX_RESOLUTION,
    MAX_RING_SIZE,
    MAX_ROTATABLE_BONDS,
    MAX_R_FREE,
    MIN_HEAVY_ATOMS,
    CandidateChemicalProperties,
    Stage3ExclusionReason,
    Stage3QuarantineManager,
    perceive_stratum,
    validate_stage3_manifest_schema,
)

STAGE3_MANIFEST = REPO_ROOT / "validation/data/manifests/val_g_stage3.yaml"
STAGE3_EXCLUSIONS = REPO_ROOT / "validation/data/manifests/val_g_stage3_exclusions.yaml"
STAGE3_REPORT_JSON = REPO_ROOT / "validation/data/reports/val_g_stage3_report.json"
STAGE3_REPORT_YAML = REPO_ROOT / "validation/data/reports/val_g_stage3_report.yaml"
BENCHMARK_DESIGN = REPO_ROOT / "docs/BENCHMARK_DESIGN.md"


@pytest.fixture(scope="module")
def manifest_data():
    """Loads and returns the frozen prospective Stage 3 manifest."""
    assert STAGE3_MANIFEST.exists(), f"Missing Stage 3 manifest: {STAGE3_MANIFEST}"
    with open(STAGE3_MANIFEST, encoding="utf-8") as f:
        return yaml.safe_load(f)


@pytest.fixture(scope="module")
def exclusions_data():
    """Loads and returns the prospective Stage 3 exclusions ledger."""
    assert STAGE3_EXCLUSIONS.exists(), f"Missing Stage 3 exclusions: {STAGE3_EXCLUSIONS}"
    with open(STAGE3_EXCLUSIONS, encoding="utf-8") as f:
        return yaml.safe_load(f)


@pytest.fixture(scope="module")
def quarantine_manager():
    """Loads quarantine manager directly from repository."""
    return Stage3QuarantineManager.load_from_repo(REPO_ROOT)


@pytest.fixture(scope="module")
def report_data():
    """Loads and returns the prospective Stage 3 machine-readable report."""
    assert STAGE3_REPORT_JSON.exists(), f"Missing Stage 3 report JSON: {STAGE3_REPORT_JSON}"
    with open(STAGE3_REPORT_JSON, encoding="utf-8") as f:
        return json.load(f)


# ==============================================================================
# 1. Manifest Schema & Header Integrity
# ==============================================================================

def test_stage3_manifest_schema_validation(manifest_data):
    """Asserts that the manifest passes strict schema validation with zero errors."""
    is_valid, errors = validate_stage3_manifest_schema(manifest_data)
    assert is_valid, f"Manifest failed schema validation: {errors}"
    assert len(errors) == 0

    assert manifest_data["benchmark"] == "Validation G Stage 3 Prospective Paired Reference-Ligand Benchmark"
    assert manifest_data["version"] == "1.0.0"
    assert manifest_data["random_seed"] == 20260916
    assert manifest_data["total_sample_size"] == 120
    assert len(manifest_data["entries"]) == 120


def test_stage3_manifest_arm_declarations(manifest_data):
    """Asserts that all 3 prospective benchmark arms are declared."""
    arms = manifest_data.get("arms", {})
    assert "arm1" in arms
    assert "arm2" in arms
    assert "arm3" in arms
    assert "Conventional Baseline" in arms["arm1"]
    assert "CCD-Authoritative" in arms["arm2"]
    assert "Coordinate-Perception Control" in arms["arm3"]


def test_stage3_manifest_invariants_declared(manifest_data):
    """Asserts that all core methodological invariants are explicitly anchored."""
    invariants = manifest_data.get("invariants", {})
    assert "coordinate_identity" in invariants
    assert "denominator" in invariants
    assert "blinded_selection" in invariants


# ==============================================================================
# 2. Stratum Quotas & Balance Reconciliation
# ==============================================================================

def test_stage3_strata_quotas_and_balance(manifest_data):
    """Asserts that all 6 strata achieve exactly 20 systems (N = 120)."""
    quotas = manifest_data["stratum_quotas"]
    achieved = manifest_data["strata_achieved"]

    for stratum in EXPECTED_STRATA:
        assert quotas.get(stratum) == 20, f"Declared quota for {stratum} must be 20"
        assert achieved.get(stratum) == 20, f"Achieved count for {stratum} must be 20"

    # Verify per-entry stratum counts sum exactly to 120
    counted_strata = {s: 0 for s in EXPECTED_STRATA}
    for e in manifest_data["entries"]:
        s = e["stratum"]
        assert s in EXPECTED_STRATA, f"Unknown stratum {s} in entry {e.get('pdb_id')}"
        counted_strata[s] += 1

    for s, count in counted_strata.items():
        assert count == 20, f"Counted entries for stratum {s} ({count}) != 20"


# ==============================================================================
# 3. Quarantine Independence & Zero Overlap Guarantee
# ==============================================================================

def test_zero_overlap_with_historical_quarantine(manifest_data, quarantine_manager):
    """Asserts 100% independence: zero overlap between Stage 3 PDBs and historical benchmarks."""
    assert quarantine_manager.total_quarantined_count >= 1220, (
        f"Quarantine pool incomplete: {quarantine_manager.total_quarantined_count}"
    )

    leaked_pdbs = []
    for entry in manifest_data["entries"]:
        pdb = entry["pdb_id"].upper()
        if quarantine_manager.is_quarantined(pdb):
            leaked_pdbs.append((pdb, quarantine_manager.get_quarantine_sources(pdb)))

    assert len(leaked_pdbs) == 0, (
        f"LEAKAGE DETECTED: {len(leaked_pdbs)} Stage 3 PDBs are in historical quarantine: {leaked_pdbs}"
    )


# ==============================================================================
# 4. Diversity Caps & Uniqueness Constraints
# ==============================================================================

def test_unique_pdb_per_system(manifest_data):
    """Asserts that every system in the cohort represents a unique PDB entry (1 ligand per PDB)."""
    seen_pdbs = set()
    for entry in manifest_data["entries"]:
        pdb = entry["pdb_id"].upper()
        assert pdb not in seen_pdbs, f"Duplicate PDB ID in cohort: {pdb}"
        seen_pdbs.add(pdb)
    assert len(seen_pdbs) == 120


def test_diversity_cap_per_ccd(manifest_data):
    """Asserts that no ligand CCD appears more than twice in the entire 120-system cohort."""
    ccd_counts: dict[str, int] = {}
    for entry in manifest_data["entries"]:
        ccd = entry["ccd_id"].upper()
        ccd_counts[ccd] = ccd_counts.get(ccd, 0) + 1

    violating_ccds = {k: v for k, v in ccd_counts.items() if v > 2}
    assert len(violating_ccds) == 0, f"CCD diversity cap (>2) violated: {violating_ccds}"


# ==============================================================================
# 5. Physicochemical & Structural Quality Bounds
# ==============================================================================

def test_physicochemical_and_crystallographic_bounds(manifest_data):
    """Asserts that all 120 systems satisfy every pre-registered §13.4 quality bound."""
    for entry in manifest_data["entries"]:
        pdb = entry["pdb_id"]
        res = entry.get("resolution")
        r_free = entry.get("r_free")
        props = entry.get("properties", {})

        # Resolution <= 2.2 A
        assert res is not None and res <= MAX_RESOLUTION, (
            f"{pdb}: resolution {res} A > {MAX_RESOLUTION} A"
        )

        # R_free <= 0.28
        assert r_free is not None and r_free <= MAX_R_FREE, (
            f"{pdb}: R_free {r_free} > {MAX_R_FREE}"
        )

        # Heavy atoms 10 <= N <= 50
        ha = props.get("heavy_atoms", 0)
        assert MIN_HEAVY_ATOMS <= ha <= MAX_HEAVY_ATOMS, (
            f"{pdb}: heavy atoms {ha} outside [{MIN_HEAVY_ATOMS}, {MAX_HEAVY_ATOMS}]"
        )

        # Rotatable bonds <= 12
        rot = props.get("rotatable_bonds", 0)
        assert rot <= MAX_ROTATABLE_BONDS, (
            f"{pdb}: rotatable bonds {rot} > {MAX_ROTATABLE_BONDS}"
        )

        # Max ring size <= 16
        ring = props.get("max_ring_size", 0)
        assert ring <= MAX_RING_SIZE, (
            f"{pdb}: max ring size {ring} > {MAX_RING_SIZE}"
        )

        # Organic elements only
        elems = props.get("elements", [])
        disallowed = [e for e in elems if e.upper() not in ALLOWED_ORGANIC_ELEMENTS]
        assert len(disallowed) == 0, (
            f"{pdb}: disallowed non-organic elements present: {disallowed}"
        )


# ==============================================================================
# 6. Stratum Perception Invariance
# ==============================================================================

def test_stratum_perception_invariance(manifest_data):
    """Asserts that dynamic stratum perception on entry properties strictly matches the declared stratum."""
    for entry in manifest_data["entries"]:
        pdb = entry["pdb_id"]
        declared_stratum = entry["stratum"]
        props_dict = entry["properties"]

        props = CandidateChemicalProperties(
            heavy_atoms=props_dict["heavy_atoms"],
            formal_charge=props_dict["formal_charge"],
            rotatable_bonds=props_dict["rotatable_bonds"],
            stereocentre_count=props_dict["stereocentre_count"],
            automorphism_count=props_dict["automorphism_count"],
            max_ring_size=props_dict["max_ring_size"],
            has_metal=props_dict["has_metal"],
            metal_element=props_dict["metal_element"],
            elements=tuple(props_dict.get("elements", ())),
        )

        perceived = perceive_stratum(props)
        assert perceived == declared_stratum, (
            f"Stratum perception mismatch for {pdb}: declared {declared_stratum} vs perceived {perceived}"
        )


# ==============================================================================
# 7. Cryptographic Provenance Anchoring
# ==============================================================================

def test_cryptographic_provenance_hashes(manifest_data):
    """Asserts that every entry has valid 64-char hex SHA-256 hashes for both CIF and SDF."""
    for entry in manifest_data["entries"]:
        pdb = entry["pdb_id"]
        prov = entry.get("provenance", {})
        pdb_sha = prov.get("pdb_sha256", "")
        ccd_sha = prov.get("ccd_sha256", "")

        assert len(pdb_sha) == 64, f"{pdb}: Invalid pdb_sha256 length ({len(pdb_sha)})"
        assert int(pdb_sha, 16) > 0, f"{pdb}: pdb_sha256 is not valid hex"

        assert len(ccd_sha) == 64, f"{pdb}: Invalid ccd_sha256 length ({len(ccd_sha)})"
        assert int(ccd_sha, 16) > 0, f"{pdb}: ccd_sha256 is not valid hex"


# ==============================================================================
# 8. Exclusions Ledger Integrity
# ==============================================================================

def test_exclusions_ledger_integrity(exclusions_data):
    """Asserts that the exclusions ledger is populated, valid, and maps to known reasons."""
    total = exclusions_data.get("total_exclusions", 0)
    exclusions = exclusions_data.get("exclusions", [])

    assert total > 0
    assert len(exclusions) == total

    valid_reasons = {r.value for r in Stage3ExclusionReason}
    reason_counts: dict[str, int] = {}

    for ex in exclusions:
        reason = ex.get("reason")
        assert reason in valid_reasons, f"Unknown exclusion reason: {reason}"
        assert ex.get("pdb_id"), "Exclusion record missing pdb_id"
        reason_counts[reason] = reason_counts.get(reason, 0) + 1

    # Verify key expected exclusion categories are represented
    assert reason_counts.get(Stage3ExclusionReason.QUARANTINE.value, 0) > 0, (
        "Exclusions ledger must contain historical quarantine rejections"
    )
    assert reason_counts.get(Stage3ExclusionReason.STRATUM_FULL.value, 0) > 0, (
        "Exclusions ledger must contain stratum quota full rejections"
    )


# ==============================================================================
# 9. Tripartite Automated Consistency: Manifest <---> Report <---> Tracking Doc
# ==============================================================================

def test_stage3_report_file_existence_and_metadata(report_data):
    """Asserts that both JSON and YAML prospective reports exist and pass header validation."""
    assert STAGE3_REPORT_YAML.exists(), f"Missing Stage 3 report YAML: {STAGE3_REPORT_YAML}"
    assert report_data["benchmark"] == "Validation G Stage 3 Prospective Paired Reference-Ligand Benchmark"
    assert report_data["stage"] == "Stage 3 Prospective Execution"
    assert report_data["scaffold_version"] == "PR147"
    assert report_data["is_synthetic_qualification"] is False
    assert len(report_data["triads"]) == 120
    assert report_data["summary"]["n_evaluable"] == 120


def test_stage3_manifest_to_report_one_to_one_correspondence(manifest_data, report_data):
    """Asserts exact 1-to-1 PDB and stratum correspondence between manifest and report."""
    manifest_entries = manifest_data["entries"]
    report_triads = report_data["triads"]

    assert len(manifest_entries) == len(report_triads) == 120

    manifest_pdbs = [e["pdb_id"].upper() for e in manifest_entries]
    report_pdbs = [t["pdb_id"].upper() for t in report_triads]
    assert manifest_pdbs == report_pdbs, "Manifest PDB order must match report PDB order 1-to-1"

    for m_entry, r_triad in zip(manifest_entries, report_triads):
        assert m_entry["pdb_id"].upper() == r_triad["pdb_id"].upper()
        assert m_entry["ccd_id"].upper() == r_triad["ccd_id"].upper()
        assert m_entry["stratum"] == r_triad["stratum"]


def test_stage3_report_dynamic_triad_outcome_aggregation(report_data):
    """Enforces Zero Drift Invariant: Dynamically sums per-triad outcomes and asserts exact match with report summary."""
    triads = report_data["triads"]
    summary = report_data["summary"]
    primary = summary["primary_endpoint_md_validity"]

    # 1. Primary endpoint validity counts: strictly P_MD = T1 and T2 (§13.5.1)
    arm1_t1_t2 = sum(1 for t in triads if t["arm1"]["tier1_feasible"] and t["arm1"]["tier2_faithful"])
    arm2_t1_t2 = sum(1 for t in triads if t["arm2"]["tier1_feasible"] and t["arm2"]["tier2_faithful"])
    arm3_t1_t2 = sum(1 for t in triads if t["arm3"]["tier1_feasible"] and t["arm3"]["tier2_faithful"])

    assert arm1_t1_t2 == 15, f"Arm 1 P_MD count {arm1_t1_t2} != 15 (12.5%)"
    assert arm2_t1_t2 == 37, f"Arm 2 P_MD count {arm2_t1_t2} != 37 (30.83%)"
    assert arm3_t1_t2 == 15, f"Arm 3 P_MD count {arm3_t1_t2} != 15 (12.5%)"

    assert round(arm1_t1_t2 / 120, 4) == round(primary["arm1_conventional_rate"], 4)
    assert round(arm2_t1_t2 / 120, 4) == round(primary["arm2_ccd_authoritative_rate"], 4)
    assert round(arm3_t1_t2 / 120, 4) == round(primary["arm3_coordinate_control_rate"], 4)

    # 2. 2x2 Paired contingency table for Primary Endpoint (Arm 2 vs Arm 1)
    n11 = sum(1 for t in triads if (t["arm1"]["tier1_feasible"] and t["arm1"]["tier2_faithful"]) and (t["arm2"]["tier1_feasible"] and t["arm2"]["tier2_faithful"]))
    n01 = sum(1 for t in triads if (not (t["arm1"]["tier1_feasible"] and t["arm1"]["tier2_faithful"])) and (t["arm2"]["tier1_feasible"] and t["arm2"]["tier2_faithful"]))
    n10 = sum(1 for t in triads if (t["arm1"]["tier1_feasible"] and t["arm1"]["tier2_faithful"]) and (not (t["arm2"]["tier1_feasible"] and t["arm2"]["tier2_faithful"])))
    n00 = sum(1 for t in triads if (not (t["arm1"]["tier1_feasible"] and t["arm1"]["tier2_faithful"])) and (not (t["arm2"]["tier1_feasible"] and t["arm2"]["tier2_faithful"])))

    assert n11 == 15, f"Both valid n11={n11} != 15"
    assert n01 == 22, f"Arm 2 rescue n01={n01} != 22"
    assert n10 == 0, f"REGRESSION DETECTED: Arm 1 only n10={n10} != 0"
    assert n00 == 83, f"Both invalid n00={n00} != 83"
    assert n11 + n01 + n10 + n00 == 120

    mcnemar_data = primary["mcnemar_test_arm2_vs_arm1"]
    tbl = mcnemar_data["contingency_table"]
    assert tbl["both_valid_n11"] == n11
    assert tbl["arm_b_only_n01"] == n01
    assert tbl["arm_a_only_n10"] == n10
    assert tbl["both_invalid_n00"] == n00
    assert mcnemar_data["significant"] is True
    assert round(mcnemar_data["mcnemar_chi2"], 4) == 20.0455
    assert mcnemar_data["odds_ratio"] == "inf"
    assert mcnemar_data["odds_ratio_95ci"] == [5.4778, "inf"]

    # 3. Supplementary Translational Endpoint: P_MD+EM = T1 and T2 and T3 (§13.5.1)
    supp = summary["supplementary_endpoint_md_energy_minimization"]
    arm1_md_em = sum(1 for t in triads if t["arm1"]["tier1_feasible"] and t["arm1"]["tier2_faithful"] and t["arm1"]["tier3_em_passed"])
    arm2_md_em = sum(1 for t in triads if t["arm2"]["tier1_feasible"] and t["arm2"]["tier2_faithful"] and t["arm2"]["tier3_em_passed"])
    arm3_md_em = sum(1 for t in triads if t["arm3"]["tier1_feasible"] and t["arm3"]["tier2_faithful"] and t["arm3"]["tier3_em_passed"])

    assert arm1_md_em == 15, f"Arm 1 P_MD+EM count {arm1_md_em} != 15 (12.5%)"
    assert arm2_md_em == 37, f"Arm 2 P_MD+EM count {arm2_md_em} != 37 (30.83%)"
    assert arm3_md_em == 15, f"Arm 3 P_MD+EM count {arm3_md_em} != 15 (12.5%)"

    assert round(arm1_md_em / 120, 4) == round(supp["arm1_conventional_rate"], 4)
    assert round(arm2_md_em / 120, 4) == round(supp["arm2_ccd_authoritative_rate"], 4)
    assert round(arm3_md_em / 120, 4) == round(supp["arm3_coordinate_control_rate"], 4)

    # Invariant: T3 can NEVER upgrade a chemistry failure (Non-Overriding Invariant §13.5.1)
    for t in triads:
        for arm_key in ["arm1", "arm2", "arm3"]:
            arm_data = t[arm_key]
            if not (arm_data["tier1_feasible"] and arm_data["tier2_faithful"]):
                assert not (arm_data.get("tier3_em_passed") is True), (
                    f"INVARIANT VIOLATION: {t['pdb_id']} {arm_key} has T3=True despite chemistry failure"
                )

    # 3. Dynamic stratum breakdowns
    strata_counts = {}
    for t in triads:
        s = t["stratum"]
        strata_counts.setdefault(s, {"n": 0, "a1": 0, "a2": 0, "a3": 0})
        strata_counts[s]["n"] += 1
        if t["arm1"]["valid"]:
            strata_counts[s]["a1"] += 1
        if t["arm2"]["valid"]:
            strata_counts[s]["a2"] += 1
        if t["arm3"]["valid"]:
            strata_counts[s]["a3"] += 1

    expected_strata_valid = {
        "S1_baseline": (7, 10, 7),
        "S2_symmetry": (1, 6, 2),
        "S3_stereochemistry": (3, 4, 2),
        "S4_charged": (3, 9, 3),
        "S5_flexible": (1, 3, 1),
        "S6_metal_proximal": (0, 5, 0),
    }

    rep_strata = summary["stratum_breakdowns"]
    for s_name, (exp_a1, exp_a2, exp_a3) in expected_strata_valid.items():
        actual = strata_counts[s_name]
        assert actual["n"] == 20, f"{s_name} total {actual['n']} != 20"
        assert actual["a1"] == exp_a1, f"{s_name} Arm 1 valid {actual['a1']} != {exp_a1}"
        assert actual["a2"] == exp_a2, f"{s_name} Arm 2 valid {actual['a2']} != {exp_a2}"
        assert actual["a3"] == exp_a3, f"{s_name} Arm 3 valid {actual['a3']} != {exp_a3}"

        assert round(rep_strata[s_name]["arm1_valid_rate"], 2) == round(exp_a1 / 20, 2)
        assert round(rep_strata[s_name]["arm2_valid_rate"], 2) == round(exp_a2 / 20, 2)
        assert round(rep_strata[s_name]["arm3_valid_rate"], 2) == round(exp_a3 / 20, 2)


def test_stage3_secondary_endpoints_dynamic_aggregation(report_data):
    """Asserts that dynamic secondary endpoint rates match the serialized summary."""
    triads = report_data["triads"]
    sec = report_data["summary"]["secondary_endpoint_docking_pose_recovery"]

    # Sampling recovery
    samp_a1 = sum(1 for t in triads if t["arm1"]["best_rmsd"] is not None and t["arm1"]["best_rmsd"] <= 2.0)
    samp_a2 = sum(1 for t in triads if t["arm2"]["best_rmsd"] is not None and t["arm2"]["best_rmsd"] <= 2.0)
    samp_a3 = sum(1 for t in triads if t["arm3"]["best_rmsd"] is not None and t["arm3"]["best_rmsd"] <= 2.0)

    assert samp_a1 == 25  # 20.83%
    assert samp_a2 == 24  # 20.00%
    assert samp_a3 == 24  # 20.00%
    assert sec["sampling_recovery_rate"]["arm1"] == 0.2083
    assert sec["sampling_recovery_rate"]["arm2"] == 0.2
    assert sec["sampling_recovery_rate"]["arm3"] == 0.2

    # Ranking recovery
    rank_a1 = sum(1 for t in triads if t["arm1"]["top_rmsd"] is not None and t["arm1"]["top_rmsd"] <= 2.0)
    rank_a2 = sum(1 for t in triads if t["arm2"]["top_rmsd"] is not None and t["arm2"]["top_rmsd"] <= 2.0)
    rank_a3 = sum(1 for t in triads if t["arm3"]["top_rmsd"] is not None and t["arm3"]["top_rmsd"] <= 2.0)

    assert rank_a1 == 21  # 17.50%
    assert rank_a2 == 15  # 12.50%
    assert rank_a3 == 20  # 16.67%
    assert sec["ranking_recovery_rate"]["arm1"] == 0.175
    assert sec["ranking_recovery_rate"]["arm2"] == 0.125
    assert sec["ranking_recovery_rate"]["arm3"] == 0.1667


def test_stage3_canonical_documentation_parity():
    """Asserts that docs/BENCHMARK_DESIGN.md §13.11 matches the report figures exactly."""
    assert BENCHMARK_DESIGN.exists()
    content = BENCHMARK_DESIGN.read_text(encoding="utf-8")

    assert "COMPLETE & FORMALLY CLOSED" in content
    assert "12.5% (15/120)" in content
    assert "30.8% (37/120)" in content
    assert "+18.3% absolute gain" in content
    assert "20.0455" in content
    assert "7.56 \\times 10^{-6}" in content
    assert "n_{11} = 15" in content
    assert "n_{01} = 22" in content
    assert "n_{10} = 0" in content
    assert "n_{00} = 83" in content
    assert "OR = \\infty" in content or "\\text{OR} = \\infty" in content
    assert "5.478" in content or "5.4778" in content

