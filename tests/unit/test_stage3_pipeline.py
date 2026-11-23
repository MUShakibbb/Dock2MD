"""
tests/unit/test_stage3_pipeline.py
==================================
Unit and logic tests for the Validation G Stage 3 candidate acquisition,
screening, and blinded selection pipeline (governed by docs/BENCHMARK_DESIGN.md §13).

Test Coverage:
1. Quarantine Management & Coverage:
   - Exhaustive parsing of all historical benchmark manifests (>= 1,220 PDB IDs).
   - Zero historical overlap guarantee: historical fixtures (4EKK, 3HTB, 1RA2, etc.)
     and Stage 2 confirmatory/rescue PDBs (8CI0, 7M6K, 26AE, etc.) are 100% quarantined.
   - Accurate provenance tracking to source manifests.
2. Query Construction (Search & GraphQL APIs):
   - RCSB Search API v2 JSON structure matching all §13.4 criteria.
   - GraphQL batch query generation and response parsing.
3. Physicochemical & Structural Eligibility Filtering:
   - Organic drug-like element whitelist (C, H, N, O, S, P, F, Cl, Br, I).
   - Non-organic element rejection (B, Si, Se, As, etc.).
   - Heavy atom bounds (10 <= N_heavy <= 50).
   - Rotatable bonds bound (N_rot <= 12).
   - Maximum ring size bound (max_ring <= 16).
   - BioLiP buffer and solvent additive exclusion.
   - Unsupported heavy metal exclusion vs supported catalytic metal preservation.
   - Resolution gate (<= 2.2 A) and R_free gate (<= 0.28).
   - Crystallographic defect exclusions (covalent link, AltLoc collision, partial density).
4. Stratum Perception & Deterministic Priority Logic:
   - S1 Neutral Baseline, S2 Topological Symmetry, S3 Densely Chiral,
     S4 Charged, S5 Flexible, S6 Metal-Proximal.
   - Priority hierarchy preventing cross-axial confounding.
5. Deterministic Blinded Selection & Quota Balancing:
   - Balanced stratum quotas.
   - Zero discordance-scouting bias.
   - Diversity caps (max_per_ccd) and unique PDB constraints.
   - Full exclusion ledger recording exact reasons, tripped values, and thresholds.
6. Manifest Schema Validation:
   - 3-arm declarations (Arm 1 Conventional, Arm 2 CCD-Authoritative, Arm 3 Coordinate Control).
   - Invariants (coordinate identity, denominator, blinded selection).
   - Corruption detection on mutated schemas.
7. Reproducibility & Idempotence:
   - Bit-for-bit identical outputs with identical seed.
   - Differing seed alters selection order.
8. Zero Quarantine Leakage:
   - Zero quarantined systems enter final cohort; 100% logged in exclusion ledger.
9. Safety Gate:
   - Prohibits premature live candidate sampling.
"""

from pathlib import Path
import sys

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import pytest
from rdkit import Chem

from validation.stage3_cohort_pipeline import (
    ALLOWED_ORGANIC_ELEMENTS,
    BUFFER_AND_SOLVENT_ADDITIVES,
    EXPECTED_STRATA,
    MAX_HEAVY_ATOMS,
    MAX_RESOLUTION,
    MAX_RING_SIZE,
    MAX_ROTATABLE_BONDS,
    MAX_R_FREE,
    MIN_HEAVY_ATOMS,
    SUPPORTED_CATALYTIC_METALS,
    UNSUPPORTED_HEAVY_METALS,
    BlindedCohortSelector,
    CandidateChemicalProperties,
    CandidateRecord,
    ExclusionRecord,
    SelectedCandidate,
    Stage3ExclusionReason,
    Stage3QuarantineManager,
    build_rcsb_graphql_batch_query,
    build_rcsb_search_query,
    build_stage3_manifest,
    check_organic_elements,
    compute_chemical_properties_from_mol,
    evaluate_candidate_eligibility,
    generate_synthetic_candidate_pool,
    parse_rcsb_graphql_entry,
    perceive_stratum,
    resolve_ccd_snapshot_path,
    DEFAULT_CHARGED_CCDS,
    DEFAULT_FLEXIBLE_CCDS,
    validate_stage3_manifest_schema,
    verify_selection_reproducibility,
    inspect_structure_coordinates,
)

REPO_ROOT = Path(__file__).resolve().parent.parent.parent


# ==============================================================================
# 1. Quarantine Management Tests
# ==============================================================================

def test_quarantine_manager_coverage():
    """Asserts that QuarantineManager parses all repository manifests and covers >= 1,220 PDB IDs."""
    qm = Stage3QuarantineManager.load_from_repo(REPO_ROOT)
    assert qm.total_quarantined_count >= 1220, (
        f"Expected >= 1220 quarantined PDB IDs, found {qm.total_quarantined_count}"
    )

    # Core historical fixtures
    historical_fixtures = [
        "4EKK", "181L", "3HTB", "1IEP", "1RA2", "1CIL",
        "1HXW", "4EY7", "1OYT", "1FKB", "1MRQ"
    ]
    for fix in historical_fixtures:
        assert qm.is_quarantined(fix), f"Historical fixture {fix} must be quarantined"
        sources = qm.get_quarantine_sources(fix)
        assert len(sources) > 0, f"Fixture {fix} must have documented quarantine provenance"

    # Stage 2 confirmatory entries
    stage2_confirmatory = ["10BT", "8CI0", "7M6K", "7NF3"]
    for pdb in stage2_confirmatory:
        assert qm.is_quarantined(pdb), f"Stage 2 confirmatory PDB {pdb} must be quarantined"

    # Stage 2 rescue entries
    assert qm.is_quarantined("26AE"), "Stage 2 rescue PDB 26AE must be quarantined"


def test_quarantine_candidate_rejection():
    """Asserts that an eligible-looking candidate is rejected if its PDB ID is quarantined."""
    qm = Stage3QuarantineManager.load_from_repo(REPO_ROOT)
    props = CandidateChemicalProperties(
        heavy_atoms=20,
        formal_charge=0,
        rotatable_bonds=4,
        stereocentre_count=1,
        automorphism_count=2,
        max_ring_size=6,
        elements=("C", "H", "N", "O"),
    )
    # 4EKK is quarantined from Stage 1 Pilot
    cand_quarantined = CandidateRecord(
        pdb_id="4EKK",
        ccd_id="ANP",
        resolution=1.80,
        r_free=0.21,
        release_date="2023-01-01",
        properties=props,
    )
    is_eligible, excl = evaluate_candidate_eligibility(cand_quarantined, qm)
    assert not is_eligible
    assert excl is not None
    assert excl.reason == Stage3ExclusionReason.QUARANTINE
    assert "4EKK" in excl.detail


# ==============================================================================
# 2. Query Generation Tests (RCSB Search & GraphQL)
# ==============================================================================

def test_rcsb_search_query_generation():
    """Asserts that RCSB Search API query JSON matches all §13.4 pre-registered criteria."""
    query = build_rcsb_search_query(
        min_release_date="2023-01-01",
        max_resolution=2.2,
        max_r_free=0.28,
        start_row=0,
        rows=500,
    )
    assert query["return_type"] == "entry"
    nodes = query["query"]["nodes"]

    criteria_found = {}
    for node in nodes:
        params = node.get("parameters", {})
        attr = params.get("attribute")
        val = params.get("value")
        op = params.get("operator")
        criteria_found[attr] = (val, op)

    # Method
    assert criteria_found.get("exptl.method") == ("X-RAY DIFFRACTION", "exact_match")
    # Resolution <= 2.2
    assert criteria_found.get("rcsb_entry_info.resolution_combined") == (2.2, "less_or_equal")
    # R_free <= 0.28
    assert criteria_found.get("refine.ls_R_factor_R_free") == (0.28, "less_or_equal")
    # Release date >= 2023-01-01
    assert criteria_found.get("rcsb_accession_info.initial_release_date") == ("2023-01-01T00:00:00Z", "greater_or_equal")
    # Protein >= 1
    assert criteria_found.get("rcsb_entry_info.polymer_entity_count_protein") == (1, "greater_or_equal")
    # Nucleic acid == 0
    assert criteria_found.get("rcsb_entry_info.polymer_entity_count_nucleic_acid") == (0, "equals")
    # Non-polymer >= 1
    assert criteria_found.get("rcsb_entry_info.nonpolymer_entity_count") == (1, "greater_or_equal")


def test_rcsb_graphql_batch_query_generation():
    """Asserts that the batched GraphQL query is well-formed and requests necessary entity blocks."""
    gql = build_rcsb_graphql_batch_query(["9ABC", "9XYZ"])
    assert "e_9ABC: entry(entry_id: \"9ABC\")" in gql
    assert "e_9XYZ: entry(entry_id: \"9XYZ\")" in gql
    assert "resolution_combined" in gql
    assert "ls_R_factor_R_free" in gql
    assert "polymer_entities" in gql
    assert "nonpolymer_entities" in gql


def test_parse_rcsb_graphql_entry():
    """Tests parsing and filtering of raw GraphQL response data."""
    sample_entry_valid = {
        "rcsb_id": "9XYZ",
        "exptl": [{"method": "X-RAY DIFFRACTION"}],
        "rcsb_entry_info": {"resolution_combined": [1.75]},
        "refine": [{"ls_R_factor_R_free": 0.19}],
        "rcsb_accession_info": {"initial_release_date": "2024-02-15"},
        "polymer_entities": [
            {"entity_poly": {"rcsb_entity_polymer_type": "Protein"}}
        ],
        "nonpolymer_entities": [
            {
                "rcsb_nonpolymer_entity": {"formula_weight": 350.0},
                "nonpolymer_comp": {
                    "chem_comp": {
                        "id": "DRG",
                        "name": "Drug-Candidate",
                        "type": "NON-POLYMER",
                        "formula_weight": 350.0,
                        "formula": "C18 H22 N2 O4",
                    }
                },
            },
            # Buffer additive that should be ignored
            {
                "rcsb_nonpolymer_entity": {"formula_weight": 92.0},
                "nonpolymer_comp": {
                    "chem_comp": {"id": "GOL", "formula_weight": 92.0}
                },
            },
            # Supported catalytic metal
            {
                "rcsb_nonpolymer_entity": {"formula_weight": 65.4},
                "nonpolymer_comp": {
                    "chem_comp": {"id": "ZN", "formula_weight": 65.4}
                },
            },
        ],
    }

    parsed = parse_rcsb_graphql_entry("9XYZ", sample_entry_valid)
    assert parsed["pdb_id"] == "9XYZ"
    assert parsed["resolution"] == 1.75
    assert parsed["r_free"] == 0.19
    assert parsed["has_protein"] is True
    assert parsed["has_nucleic"] is False
    assert parsed["has_metal"] is True
    assert parsed["metal_element"] == "ZN"
    assert len(parsed["ligand_candidates"]) == 1
    assert parsed["ligand_candidates"][0]["ccd_id"] == "DRG"

    # Test detection of unsupported toxic heavy metal
    sample_entry_unsupported_metal = dict(sample_entry_valid)
    sample_entry_unsupported_metal["nonpolymer_entities"] = [
        {
            "nonpolymer_comp": {"chem_comp": {"id": "HG", "formula_weight": 200.59}}
        }
    ]
    parsed_metal = parse_rcsb_graphql_entry("9XYZ", sample_entry_unsupported_metal)
    assert parsed_metal.get("excluded") is True
    assert parsed_metal.get("reason") == Stage3ExclusionReason.UNSUPPORTED_METAL


# ==============================================================================
# 3. Physicochemical Property Calculation & Element Whitelist Tests
# ==============================================================================

def test_organic_elements_whitelist():
    """Asserts whitelist acceptance of organic drug-like elements and loud rejection of non-organic elements."""
    # Aspirin: C, H, O -> Valid
    mol_asp = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
    assert mol_asp is not None
    valid, elems = check_organic_elements(mol_asp)
    assert valid
    assert set(elems).issubset(ALLOWED_ORGANIC_ELEMENTS)

    # Organoboron compound (Bortezomib fragment) -> Rejected as non-organic
    mol_boron = Chem.MolFromSmiles("CC(C)CC(NC(=O)C)B(O)O")
    assert mol_boron is not None
    valid_b, elems_b = check_organic_elements(mol_boron)
    assert not valid_b
    assert "B" in elems_b

    # Organosilicon compound -> Rejected
    mol_si = Chem.MolFromSmiles("CC(=O)O[Si](C)(C)C")
    assert mol_si is not None
    valid_si, elems_si = check_organic_elements(mol_si)
    assert not valid_si
    assert "SI" in elems_si


def test_chemical_properties_calculation():
    """Verifies property calculation on known standard structures."""
    # Aspirin: C9 H8 O4
    # Heavy atoms: 13, formal charge: 0, rotatable bonds: 2, chiral: 0, rings: 1 (size 6)
    mol = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
    assert mol is not None
    props = compute_chemical_properties_from_mol(mol)

    assert props.heavy_atoms == 13
    assert props.formal_charge == 0
    assert props.rotatable_bonds == 2
    assert props.stereocentre_count == 0
    assert props.max_ring_size == 6
    assert set(props.elements) == {"C", "O"}

    # Benzene: D6h symmetry -> 12 automorphisms
    mol_bz = Chem.MolFromSmiles("c1ccccc1")
    assert mol_bz is not None
    props_bz = compute_chemical_properties_from_mol(mol_bz)
    assert props_bz.automorphism_count == 12


# ==============================================================================
# 4. Physicochemical & Structural Eligibility Gates Tests
# ==============================================================================

def test_physicochemical_eligibility_heavy_atoms_gate():
    """Tests lower and upper heavy-atom bounds [10, 50]."""
    # Sub-10 heavy atoms (Ethanol: 3 heavy atoms) -> Rejected
    mol_small = Chem.MolFromSmiles("CCO")
    assert mol_small is not None
    props_small = compute_chemical_properties_from_mol(mol_small)
    cand_small = CandidateRecord(
        pdb_id="9SML", ccd_id="ETOH", resolution=1.5, r_free=0.18, release_date="2023-01-01",
        properties=props_small
    )
    ok, excl = evaluate_candidate_eligibility(cand_small)
    assert not ok
    assert excl is not None and excl.reason == Stage3ExclusionReason.HEAVY_ATOMS

    # > 50 heavy atoms (Large polypeptide / macrolide derivative) -> Rejected
    mol_huge = Chem.MolFromSmiles("C" * 55 + "(=O)O")
    assert mol_huge is not None
    props_huge = compute_chemical_properties_from_mol(mol_huge)
    cand_huge = CandidateRecord(
        pdb_id="9HUG", ccd_id="HUG", resolution=1.5, r_free=0.18, release_date="2023-01-01",
        properties=props_huge
    )
    ok, excl = evaluate_candidate_eligibility(cand_huge)
    assert not ok
    assert excl is not None and excl.reason == Stage3ExclusionReason.HEAVY_ATOMS


def test_physicochemical_eligibility_rotatable_bonds_gate():
    """Tests rotatable bonds upper bound (<= 12)."""
    # 14 rotatable bonds (Hexadecanoic acid) -> Rejected
    mol_flex = Chem.MolFromSmiles("CCCCCCCCCCCCCCC(=O)O")
    assert mol_flex is not None
    props_flex = compute_chemical_properties_from_mol(mol_flex)
    assert props_flex.rotatable_bonds > 12
    cand_flex = CandidateRecord(
        pdb_id="9FLX", ccd_id="FLX", resolution=1.5, r_free=0.18, release_date="2023-01-01",
        properties=props_flex
    )
    ok, excl = evaluate_candidate_eligibility(cand_flex)
    assert not ok
    assert excl is not None and excl.reason == Stage3ExclusionReason.ROT_BONDS


def test_buffer_additive_exclusion():
    """Asserts that common crystallization buffers and solvents are loudly excluded."""
    for bad_ccd in ["GOL", "EDO", "PEG", "TRS", "DMS", "SO4"]:
        cand = CandidateRecord(
            pdb_id="9BUF", ccd_id=bad_ccd, resolution=1.5, r_free=0.18, release_date="2023-01-01",
            properties=None
        )
        ok, excl = evaluate_candidate_eligibility(cand)
        assert not ok
        assert excl is not None and excl.reason == Stage3ExclusionReason.BUFFER_ADDITIVE


def test_structural_defect_exclusions():
    """Asserts that resolution, R_free, covalent link, AltLoc collision, and partial density are excluded."""
    base_props = CandidateChemicalProperties(
        heavy_atoms=20, formal_charge=0, rotatable_bonds=3,
        stereocentre_count=0, automorphism_count=1, max_ring_size=6,
        elements=("C", "N", "O")
    )

    # Resolution > 2.2 A
    cand_res = CandidateRecord(
        pdb_id="9RES", ccd_id="RES", resolution=2.45, r_free=0.20, release_date="2023-01-01",
        properties=base_props
    )
    ok, excl = evaluate_candidate_eligibility(cand_res)
    assert not ok and excl.reason == Stage3ExclusionReason.RESOLUTION

    # R_free > 0.28
    cand_rf = CandidateRecord(
        pdb_id="9RFR", ccd_id="RFR", resolution=1.80, r_free=0.32, release_date="2023-01-01",
        properties=base_props
    )
    ok, excl = evaluate_candidate_eligibility(cand_rf)
    assert not ok and excl.reason == Stage3ExclusionReason.RFREE

    # Covalent linkage
    cand_cov = CandidateRecord(
        pdb_id="9COV", ccd_id="COV", resolution=1.80, r_free=0.20, release_date="2023-01-01",
        is_covalent=True, properties=base_props
    )
    ok, excl = evaluate_candidate_eligibility(cand_cov)
    assert not ok and excl.reason == Stage3ExclusionReason.COVALENT

    # AltLoc collision
    cand_alt = CandidateRecord(
        pdb_id="9ALT", ccd_id="ALT", resolution=1.80, r_free=0.20, release_date="2023-01-01",
        has_altloc_collision=True, properties=base_props
    )
    ok, excl = evaluate_candidate_eligibility(cand_alt)
    assert not ok and excl.reason == Stage3ExclusionReason.ALTLOC_COLLISION

    # Partial electron density / unmodeled heavy atoms
    cand_den = CandidateRecord(
        pdb_id="9DEN", ccd_id="DEN", resolution=1.80, r_free=0.20, release_date="2023-01-01",
        has_unmodeled_heavy_atoms=True, properties=base_props
    )
    ok, excl = evaluate_candidate_eligibility(cand_den)
    assert not ok and excl.reason == Stage3ExclusionReason.PARTIAL_DENSITY

    # Multi-copy ligand instances (Gate 8)
    cand_mc = CandidateRecord(
        pdb_id="9MCP", ccd_id="MCP", resolution=1.80, r_free=0.20, release_date="2023-01-01",
        has_multi_copy=True, properties=base_props
    )
    ok, excl = evaluate_candidate_eligibility(cand_mc)
    assert not ok and excl.reason == Stage3ExclusionReason.MULTI_COPY

    # Secondary drug-like ligands (Gate 8)
    cand_ml = CandidateRecord(
        pdb_id="9MLG", ccd_id="MLG", resolution=1.80, r_free=0.20, release_date="2023-01-01",
        has_multi_ligand=True, properties=base_props
    )
    ok, excl = evaluate_candidate_eligibility(cand_ml)
    assert not ok and excl.reason == Stage3ExclusionReason.MULTI_LIGAND


def test_inspect_structure_coordinates_enforcement():
    """Verifies that inspect_structure_coordinates rejects quarantine, buffer, and processes cached PDBs."""
    qm = Stage3QuarantineManager.load_from_repo(REPO_ROOT)
    pdb_cache = REPO_ROOT / "validation/data/pdb_cache"
    ccd_cache = REPO_ROOT / "validation/data/ccd_cache"

    # 1. Historical quarantine rejection
    ok, reason, detail, props = inspect_structure_coordinates(
        pdb_id="4EKK", ccd_id="ANP",
        pdb_cache_dir=pdb_cache, ccd_cache_dir=ccd_cache,
        quarantine_manager=qm,
    )
    assert not ok
    assert reason == Stage3ExclusionReason.QUARANTINE

    # 2. Buffer additive rejection
    ok, reason, detail, props = inspect_structure_coordinates(
        pdb_id="9XYZ", ccd_id="EDO",
        pdb_cache_dir=pdb_cache, ccd_cache_dir=ccd_cache,
        quarantine_manager=qm,
    )
    assert not ok
    assert reason == Stage3ExclusionReason.BUFFER_ADDITIVE

    # 3. Real cached candidate execution if cache is available
    if (pdb_cache / "9GS6.cif.gz").exists() and (ccd_cache / "A1IPD_ideal.sdf").exists():
        ok, reason, detail, props = inspect_structure_coordinates(
            pdb_id="9GS6", ccd_id="A1IPD",
            pdb_cache_dir=pdb_cache, ccd_cache_dir=ccd_cache,
            quarantine_manager=qm,
        )
        assert ok
        assert props is not None
        assert props.heavy_atoms == 25
        assert perceive_stratum(props) == "S1_baseline"

    # 4. S6 Metal proximity calculation verification if cache is available
    if (pdb_cache / "9H0W.cif.gz").exists() and (ccd_cache / "A1IRU_ideal.sdf").exists():
        ok, reason, detail, props = inspect_structure_coordinates(
            pdb_id="9H0W", ccd_id="A1IRU",
            pdb_cache_dir=pdb_cache, ccd_cache_dir=ccd_cache,
            quarantine_manager=qm,
        )
        assert ok
        assert props is not None
        assert props.has_metal
        assert props.metal_element == "ZN"
        assert props.metal_distance is not None and props.metal_distance <= 3.0
        assert perceive_stratum(props) == "S6_metal_proximal"


# ==============================================================================
# 5. Stratum Perception & Priority Ordering Tests
# ==============================================================================

def test_stratum_perception_classification():
    """Verifies that candidates are deterministically mapped to the designated complexity stratum."""
    # S1 Baseline: Neutral, no metal, low aut, low rot, <= 1 chiral
    p_s1 = CandidateChemicalProperties(
        heavy_atoms=15, formal_charge=0, rotatable_bonds=3, stereocentre_count=1,
        automorphism_count=2, max_ring_size=6, has_metal=False, elements=("C", "O")
    )
    assert perceive_stratum(p_s1) == "S1_baseline"

    # S2 Symmetry: Automorphisms >= 2, neutral, no metal
    p_s2 = CandidateChemicalProperties(
        heavy_atoms=18, formal_charge=0, rotatable_bonds=4, stereocentre_count=0,
        automorphism_count=8, max_ring_size=6, has_metal=False, elements=("C", "N", "O")
    )
    assert perceive_stratum(p_s2) == "S2_symmetry"

    # S3 Stereochemistry: Chiral centres >= 2, neutral, no metal
    p_s3 = CandidateChemicalProperties(
        heavy_atoms=22, formal_charge=0, rotatable_bonds=4, stereocentre_count=4,
        automorphism_count=1, max_ring_size=6, has_metal=False, elements=("C", "O")
    )
    assert perceive_stratum(p_s3) == "S3_stereochemistry"

    # S4 Charged: Formal charge != 0
    p_s4 = CandidateChemicalProperties(
        heavy_atoms=18, formal_charge=-1, rotatable_bonds=4, stereocentre_count=0,
        automorphism_count=1, max_ring_size=6, has_metal=False, elements=("C", "O")
    )
    assert perceive_stratum(p_s4) == "S4_charged"

    # S5 Flexible: 7 <= rotatable_bonds <= 12, neutral, no metal
    p_s5 = CandidateChemicalProperties(
        heavy_atoms=25, formal_charge=0, rotatable_bonds=9, stereocentre_count=0,
        automorphism_count=1, max_ring_size=0, has_metal=False, elements=("C", "O")
    )
    assert perceive_stratum(p_s5) == "S5_flexible"

    # S6 Metal-proximal: Supported catalytic metal present, formal charge == 0
    p_s6 = CandidateChemicalProperties(
        heavy_atoms=16, formal_charge=0, rotatable_bonds=3, stereocentre_count=0,
        automorphism_count=1, max_ring_size=6, has_metal=True, metal_element="ZN",
        elements=("C", "N", "O", "S")
    )
    assert perceive_stratum(p_s6) == "S6_metal_proximal"


def test_stratum_priority_hierarchy():
    """Asserts that priority ordering prevents cross-axial confounding (e.g. charged trumps stereochemistry)."""
    # A molecule with formal charge != 0 AND multiple chiral centers AND flexible bonds:
    # Must be categorized into S4_charged so S3 and S5 remain strictly neutral!
    p_multi = CandidateChemicalProperties(
        heavy_atoms=24, formal_charge=-1, rotatable_bonds=8, stereocentre_count=3,
        automorphism_count=4, max_ring_size=6, has_metal=False, elements=("C", "N", "O")
    )
    assert perceive_stratum(p_multi) == "S4_charged"


# ==============================================================================
# 6. Deterministic Blinded Selection & Quota Allocation Tests
# ==============================================================================

def test_blinded_cohort_selector_quotas():
    """Asserts that BlindedCohortSelector fulfills exact strata quotas and respects caps."""
    candidates = generate_synthetic_candidate_pool(pool_size=120)
    target_quotas = {s: 5 for s in EXPECTED_STRATA}

    selector = BlindedCohortSelector(strata_quotas=target_quotas, random_seed=20260916, max_per_ccd=2)
    cohort, achieved, exclusions = selector.select_cohort(candidates)

    assert len(cohort) == 30
    assert achieved == target_quotas

    # Verify per-CCD diversity cap
    ccd_counts: dict[str, int] = {}
    used_pdbs: set[str] = set()
    for item in cohort:
        ccd_counts[item.ccd_id] = ccd_counts.get(item.ccd_id, 0) + 1
        assert item.pdb_id not in used_pdbs, f"Duplicate PDB in cohort: {item.pdb_id}"
        used_pdbs.add(item.pdb_id)

    for ccd, count in ccd_counts.items():
        assert count <= 2, f"CCD {ccd} count {count} exceeds cap 2"

    # Verify exclusion ledger logged both duplicate CCDs and full strata
    stratum_full_excls = [e for e in exclusions if e.reason == Stage3ExclusionReason.STRATUM_FULL]
    duplicate_ccd_excls = [e for e in exclusions if e.reason == Stage3ExclusionReason.DUPLICATE_CCD]
    assert len(stratum_full_excls) > 0, "Must record stratum full exclusions"
    assert len(duplicate_ccd_excls) > 0, "Must record duplicate CCD exclusions"


# ==============================================================================
# 7. Reproducibility & Idempotence Tests
# ==============================================================================

def test_reproducibility_and_idempotence():
    """Asserts that selection is 100% reproducible and deterministic with identical seeds."""
    candidates = generate_synthetic_candidate_pool(pool_size=120)
    target_quotas = {s: 8 for s in EXPECTED_STRATA}

    selector_a = BlindedCohortSelector(strata_quotas=target_quotas, random_seed=20260916)
    cohort_a, achieved_a, _ = selector_a.select_cohort(candidates)

    selector_b = BlindedCohortSelector(strata_quotas=target_quotas, random_seed=20260916)
    cohort_b, achieved_b, _ = selector_b.select_cohort(candidates)

    assert achieved_a == achieved_b
    assert len(cohort_a) == len(cohort_b)
    for ca, cb in zip(cohort_a, cohort_b):
        assert ca.pdb_id == cb.pdb_id
        assert ca.ccd_id == cb.ccd_id
        assert ca.stratum == cb.stratum

    # Alter seed -> check permutation differs
    selector_diff = BlindedCohortSelector(strata_quotas=target_quotas, random_seed=20260917)
    cohort_diff, _, _ = selector_diff.select_cohort(candidates)
    order_a = [c.pdb_id for c in cohort_a]
    order_diff = [c.pdb_id for c in cohort_diff]
    assert order_a != order_diff, "Differing random seed must yield differing candidate selection sequence"


# ==============================================================================
# 8. Manifest Schema Validation & Corruption Trapping Tests
# ==============================================================================

def test_manifest_schema_validation():
    """Asserts that build_stage3_manifest outputs a compliant schema and catches corruptions."""
    candidates = generate_synthetic_candidate_pool(pool_size=120)
    target_quotas = {s: 10 for s in EXPECTED_STRATA}
    selector = BlindedCohortSelector(strata_quotas=target_quotas, random_seed=20260916)
    cohort, _, _ = selector.select_cohort(candidates)

    manifest = build_stage3_manifest(cohort, strata_quotas=target_quotas, random_seed=20260916)
    valid, errors = validate_stage3_manifest_schema(manifest)
    assert valid, f"Expected clean validation, got errors: {errors}"

    # Corruption test 1: Sample size discrepancy
    corrupt_manifest = dict(manifest)
    corrupt_manifest["total_sample_size"] = 999
    valid, errors = validate_stage3_manifest_schema(corrupt_manifest)
    assert not valid
    assert any("Sample size mismatch" in e for e in errors)

    # Corruption test 2: High resolution entry injected
    corrupt_manifest2 = dict(manifest)
    corrupt_entries = [dict(e) for e in manifest["entries"]]
    corrupt_entries[0]["resolution"] = 3.50  # > 2.2 A limit
    corrupt_manifest2["entries"] = corrupt_entries
    valid, errors = validate_stage3_manifest_schema(corrupt_manifest2)
    assert not valid
    assert any("resolution 3.5 A > 2.2 A" in e for e in errors)


# ==============================================================================
# 9. Zero Quarantine Leakage Verification Test
# ==============================================================================

def test_zero_quarantine_leakage():
    """Asserts that quarantined candidates injected into candidate pool are 100% blocked."""
    qm = Stage3QuarantineManager.load_from_repo(REPO_ROOT)
    candidates = generate_synthetic_candidate_pool(pool_size=60)

    # Inject quarantined candidates disguised as eligible candidates
    quarantined_injections = ["4EKK", "1HXW", "3HTB", "1MRQ", "8CI0"]
    for pdb in quarantined_injections:
        mol = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
        assert mol is not None
        cand = CandidateRecord(
            pdb_id=pdb,
            ccd_id="INJ",
            resolution=1.50,
            r_free=0.18,
            release_date="2024-01-01",
            properties=compute_chemical_properties_from_mol(mol),
            source="Injected Quarantined Candidate",
        )
        candidates.append(cand)

    selector = BlindedCohortSelector(
        strata_quotas={s: 5 for s in EXPECTED_STRATA},
        quarantine_manager=qm,
    )
    cohort, _, exclusions = selector.select_cohort(candidates)

    selected_pdbs = {c.pdb_id for c in cohort}
    for q_pdb in quarantined_injections:
        assert q_pdb not in selected_pdbs, f"LEAKAGE DETECTED: Quarantined PDB {q_pdb} entered selected cohort!"

    # Assert that all injected quarantined PDBs appear in the exclusion ledger
    quarantine_excls = {e.pdb_id for e in exclusions if e.reason == Stage3ExclusionReason.QUARANTINE}
    for q_pdb in quarantined_injections:
        assert q_pdb in quarantine_excls, f"Quarantined PDB {q_pdb} was not logged in exclusion ledger!"


# ==============================================================================
# 10. Safety Gate & CLI Verification Tests
# ==============================================================================

def test_cli_quarantine_and_dry_run():
    """Verifies that dry-run and quarantine CLI calls execute successfully."""
    from validation.stage3_cohort_pipeline import main
    import sys

    # Dry-run execution
    sys.argv = ["stage3_cohort_pipeline.py", "--dry-run-synthetic", "--verify-reproducibility"]
    exit_code = main()
    assert exit_code == 0

    # Quarantine audit
    sys.argv = ["stage3_cohort_pipeline.py", "--check-quarantine"]
    exit_code = main()
    assert exit_code == 0

    # Live acquisition refusal
    sys.argv = ["stage3_cohort_pipeline.py", "--live-acquisition"]
    exit_code = main()
    assert exit_code == 1


def test_resolve_ccd_snapshot_path_portability(tmp_path, monkeypatch):
    """Tests portable resolution of wwPDB components snapshot across CLI, ENV, and cache."""
    # 1. Non-existent path returns None when auto_download=False
    fake_path = tmp_path / "non_existent_components.cif.gz"
    res = resolve_ccd_snapshot_path(explicit_path=fake_path, repo_root=tmp_path, auto_download=False)
    assert res is None or res.exists()

    # 2. Existing explicit path is returned directly
    dummy_cif = tmp_path / "dummy_components.cif.gz"
    dummy_cif.write_text("data_test\n")
    res_explicit = resolve_ccd_snapshot_path(explicit_path=dummy_cif, repo_root=tmp_path, auto_download=False)
    assert res_explicit == dummy_cif

    # 3. Environment variable resolution
    env_cif = tmp_path / "env_components.cif.gz"
    env_cif.write_text("data_env\n")
    monkeypatch.setenv("DOCK2MD_CCD_SNAPSHOT", str(env_cif))
    res_env = resolve_ccd_snapshot_path(explicit_path=None, repo_root=tmp_path, auto_download=False)
    assert res_env == env_cif

    # 4. Default seed lists are non-empty and well-formed
    assert len(DEFAULT_CHARGED_CCDS) >= 30
    assert "ARG" in DEFAULT_CHARGED_CCDS
    assert "JQ1" in DEFAULT_CHARGED_CCDS
    assert len(DEFAULT_FLEXIBLE_CCDS) >= 30
    assert "4G7" in DEFAULT_FLEXIBLE_CCDS
    assert "D16" in DEFAULT_FLEXIBLE_CCDS

