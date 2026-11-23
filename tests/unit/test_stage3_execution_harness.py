"""
tests/unit/test_stage3_execution_harness.py
===========================================
Unit and scientific qualification verification tests for the Validation G Stage 3
Prospective Paired 3-Arm Execution Harness Scaffold and Statistical Engine
(governed by docs/BENCHMARK_DESIGN.md §13, PR #146A).

Test Coverage:
1. Confounder Control: Coordinate Identity Invariant (§13.3):
   - Element-preserving Hungarian spatial assignment on permuted atom orders.
   - PDB atom name consistency and element preservation.
   - Conformer drift detection (> 1e-4 A).
   - Element composition mismatch detection.
   - Unit scaling disjunction detection (nm vs Angstrom).
2. Chemical Ground-Truth Fidelity Evaluator (Tier 2, §13.5.1):
   - 5-stage hierarchical verification:
     Step 1: Heavy-atom elemental composition.
     Step 2: Connectivity / topological isomorphism.
     Step 3: Bond-order equivalence (amide vs imidate).
     Step 4: Formal charge distribution (spurious carboxylate neutralization).
     Step 5: Stereochemical parity (CIP tetrahedral R/S, double bond E/Z, 3D chiral volume).
3. Statistical Engine & Hypothesis Testing Framework (§13.5.3):
   - Paired McNemar's test with Edwards continuity correction.
   - Exact conditional Clopper-Pearson 95% confidence intervals for matched-pair odds ratios.
   - Zero discordant cell boundary handling (c = 0 -> OR = inf, finite lower bound).
   - Zero total discordance handling (b = c = 0 -> OR = 1.0, CI = [1.0, 1.0]).
   - Wilcoxon signed-rank test and Hodges-Lehmann median estimator.
   - 95% BCa (bias-corrected and accelerated) bootstrap confidence interval for Hodges-Lehmann estimator.
4. Triad Assembly & Summary Synthesis:
   - Stratum reconciliation across all 6 strata.
   - Balanced denominator handling (N = 120).
5. Safety Gate & Neutral Scaffold Dry-Run CLI (§13.7):
   - Neutral qualification scaffold execution without manufactured scientific outcomes.
   - Explicit epistemic warning and is_synthetic_qualification metadata verification.
   - Loud refusal gate for live scientific execution in scaffold PR.
"""

from pathlib import Path
import sys
import pytest
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from validation.stage3_execution_harness import (
    ArmOutcome,
    CoordinateIdentityResult,
    ParameterizationStatus,
    SystemTriadResult,
    compute_mcnemar_paired_test,
    compute_wilcoxon_paired_deltas,
    evaluate_tier2_fidelity,
    generate_benchmark_summary,
    main,
    verify_coordinate_identity,
)


# ==============================================================================
# 1. Confounder Control: Coordinate Identity Invariant Tests (§13.3)
# ==============================================================================

def test_coordinate_identity_identical_molecules():
    """Asserts that identical heavy-atom coordinates yield max_delta = 0.0 and True."""
    mol1 = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
    mol1 = Chem.AddHs(mol1)
    AllChem.EmbedMolecule(mol1, randomSeed=42)

    mol2 = Chem.Mol(mol1)  # Exact copy

    res = verify_coordinate_identity(mol1, mol2, tolerance=1e-4)
    assert res.ok
    assert res.max_delta < 1e-6
    # Verify backward-compatible tuple unpacking
    ok, max_delta = res
    assert ok
    assert max_delta < 1e-6


def test_coordinate_identity_permuted_atom_order():
    """Asserts that element-preserving Hungarian assignment matches identical coordinates despite atom permutation."""
    mol1 = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
    mol1 = Chem.AddHs(mol1)
    AllChem.EmbedMolecule(mol1, randomSeed=42)

    # Permute atom ordering
    order = list(range(mol1.GetNumAtoms()))
    order[0], order[6] = order[6], order[0]
    mol2 = Chem.RenumberAtoms(mol1, order)

    res = verify_coordinate_identity(mol1, mol2, tolerance=1e-4)
    assert res.ok
    assert res.max_delta < 1e-6
    assert len(res.mapping_a_to_b) > 0


def test_coordinate_identity_detects_conformer_drift():
    """Asserts that conformer perturbations exceeding 1e-4 A are detected and rejected."""
    mol1 = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
    mol1 = Chem.AddHs(mol1)
    AllChem.EmbedMolecule(mol1, randomSeed=42)

    mol2 = Chem.Mol(mol1)
    conf2 = mol2.GetConformer()
    # Perturb first heavy atom by 0.005 A (exceeds 1e-4 A)
    pos = conf2.GetAtomPosition(0)
    conf2.SetAtomPosition(0, (pos.x + 0.005, pos.y, pos.z))

    res = verify_coordinate_identity(mol1, mol2, tolerance=1e-4)
    assert not res.ok
    assert res.max_delta >= 0.0049
    assert "Physical coordinate divergence" in res.message


def test_coordinate_identity_detects_element_mismatch():
    """Asserts that molecules with different elemental compositions are loudly rejected."""
    mol1 = Chem.MolFromSmiles("c1ccccc1C(=O)O")  # Benzoic acid (C7 H6 O2)
    mol1 = Chem.AddHs(mol1)
    AllChem.EmbedMolecule(mol1, randomSeed=42)

    mol2 = Chem.MolFromSmiles("c1ccncc1C(=O)O")  # Nicotinic acid (C6 H5 N O2)
    mol2 = Chem.AddHs(mol2)
    AllChem.EmbedMolecule(mol2, randomSeed=42)

    res = verify_coordinate_identity(mol1, mol2, tolerance=1e-4)
    assert not res.ok
    assert "Heavy-atom element composition mismatch" in res.message


def test_coordinate_identity_detects_unit_scale_disjunction():
    """Asserts that scaling disjunctions (e.g. nanometers vs Angstroms) are loudly flagged."""
    mol1 = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
    mol1 = Chem.AddHs(mol1)
    AllChem.EmbedMolecule(mol1, randomSeed=42)

    mol2 = Chem.Mol(mol1)
    conf2 = mol2.GetConformer()
    # Scale coordinates by 0.1 (nm instead of Angstrom)
    for i in range(mol2.GetNumAtoms()):
        pos = conf2.GetAtomPosition(i)
        conf2.SetAtomPosition(i, (pos.x * 0.1, pos.y * 0.1, pos.z * 0.1))

    res = verify_coordinate_identity(mol1, mol2, tolerance=1e-4)
    assert not res.ok
    assert "unit scaling disjunction" in res.message


# ==============================================================================
# 2. Chemical Ground-Truth Fidelity (Tier 2) Tests (§13.5.1)
# ==============================================================================

def test_tier2_fidelity_faithful_preservation():
    """Asserts that an exact matching graph passes Tier 2 chemical fidelity across all 5 stages."""
    ref_mol = Chem.MolFromSmiles("N[C@@H](C)C(=O)[O-]")  # L-alanine carboxylate
    ref_mol = Chem.AddHs(ref_mol)
    AllChem.EmbedMolecule(ref_mol, randomSeed=42)

    param_mol = Chem.Mol(ref_mol)

    ok, msg, metrics = evaluate_tier2_fidelity(param_mol, ref_mol)
    assert ok
    assert "100% chemical graph fidelity" in msg
    assert metrics["heavy_atom_match"]
    assert metrics["isomorphic"]
    assert metrics["bond_orders_match"]
    assert metrics["charges_match"]
    assert metrics["stereocenters_match"]


def test_tier2_fidelity_detects_composition_mismatch():
    """Asserts that elemental composition mismatch fails Step 1."""
    ref_mol = Chem.MolFromSmiles("N[C@@H](C)C(=O)[O-]")
    param_mol = Chem.MolFromSmiles("N[C@@H](CC)C(=O)[O-]")  # Added extra carbon

    ok, msg, metrics = evaluate_tier2_fidelity(param_mol, ref_mol)
    assert not ok
    assert not metrics["heavy_atom_match"]
    assert "composition mismatch" in msg


def test_tier2_fidelity_detects_connectivity_mismatch():
    """Asserts that connectivity divergence fails Step 2."""
    ref_mol = Chem.MolFromSmiles("CCCC(=O)O")  # Butanoic acid
    param_mol = Chem.MolFromSmiles("CC(C)C(=O)O")  # Isobutyric acid (branched)

    ok, msg, metrics = evaluate_tier2_fidelity(param_mol, ref_mol)
    assert not ok
    assert metrics["heavy_atom_match"]
    assert not metrics["isomorphic"]
    assert "Topological graph mismatch" in msg


def test_tier2_fidelity_detects_bond_order_scrambling():
    """Asserts that scrambled bond orders (amide vs imidate) fail Step 3 (Silent Chemical Error)."""
    ref_mol = Chem.MolFromSmiles("CC(=O)NC")
    ref_mol = Chem.AddHs(ref_mol)

    # Imidate tautomer: single C-O and double C=N
    corrupt_mol = Chem.MolFromSmiles("CC(=NC)O")
    corrupt_mol = Chem.AddHs(corrupt_mol)

    ok, msg, metrics = evaluate_tier2_fidelity(corrupt_mol, ref_mol)
    assert not ok
    assert metrics["heavy_atom_match"]
    assert metrics["isomorphic"]
    assert not metrics["bond_orders_match"]
    assert "Bond orders diverge" in msg


def test_tier2_fidelity_detects_spurious_neutralization():
    """Asserts that spurious neutralization of a carboxylate fails Step 4 (Silent Chemical Error)."""
    ref_mol = Chem.MolFromSmiles("c1ccccc1C(=O)[O-]")
    ref_mol = Chem.AddHs(ref_mol)

    corrupt_mol = Chem.MolFromSmiles("c1ccccc1C(=O)O")
    corrupt_mol = Chem.AddHs(corrupt_mol)

    ok, msg, metrics = evaluate_tier2_fidelity(corrupt_mol, ref_mol)
    assert not ok
    assert metrics["heavy_atom_match"]
    assert metrics["isomorphic"]
    assert metrics["bond_orders_match"]
    assert not metrics["charges_match"]
    assert "Formal charges diverge" in msg


def test_tier2_fidelity_detects_chiral_inversion():
    """Asserts that tetrahedral stereocenter inversion (L-ala vs D-ala) fails Step 5."""
    ref_mol = Chem.MolFromSmiles("N[C@@H](C)C(=O)O")  # L-alanine (S)
    ref_mol = Chem.AddHs(ref_mol)
    AllChem.EmbedMolecule(ref_mol, randomSeed=42)

    corrupt_mol = Chem.MolFromSmiles("N[C@H](C)C(=O)O")  # D-alanine (R)
    corrupt_mol = Chem.AddHs(corrupt_mol)
    AllChem.EmbedMolecule(corrupt_mol, randomSeed=42)

    ok, msg, metrics = evaluate_tier2_fidelity(corrupt_mol, ref_mol)
    assert not ok
    assert metrics["heavy_atom_match"]
    assert metrics["isomorphic"]
    assert metrics["bond_orders_match"]
    assert metrics["charges_match"]
    assert not metrics["stereocenters_match"]
    assert "Stereochemical configuration inverted" in msg


def test_tier2_fidelity_detects_double_bond_stereo_inversion():
    """Asserts that geometric double bond inversion (cis vs trans) fails Step 5."""
    ref_mol = Chem.MolFromSmiles("C/C=C\\C")  # cis-but-2-ene (Z)
    corrupt_mol = Chem.MolFromSmiles("C/C=C/C")  # trans-but-2-ene (E)

    ok, msg, metrics = evaluate_tier2_fidelity(corrupt_mol, ref_mol)
    assert not ok
    assert not metrics["stereocenters_match"]
    assert "Stereochemical configuration inverted" in msg


# ==============================================================================
# 3. Statistical Engine & Hypothesis Testing Tests (§13.5.3)
# ==============================================================================

def test_mcnemar_paired_test_calculation():
    """Verifies Paired McNemar's test and exact Clopper-Pearson OR CI calculation."""
    # Synthetic paired outcomes: 100 pairs
    # 70 both valid (n11=70), 5 Arm A only (n10=5), 20 Arm B only (n01=20), 5 neither (n00=5)
    arm_a = [True] * 70 + [True] * 5 + [False] * 20 + [False] * 5
    arm_b = [True] * 70 + [False] * 5 + [True] * 20 + [False] * 5

    res = compute_mcnemar_paired_test(arm_a, arm_b)
    table = res["contingency_table"]
    assert table["both_valid_n11"] == 70
    assert table["arm_a_only_n10"] == 5
    assert table["arm_b_only_n01"] == 20
    assert table["both_invalid_n00"] == 5

    # Edwards chi2 = (|20 - 5| - 1)^2 / (20 + 5) = 14^2 / 25 = 196 / 25 = 7.84
    assert abs(res["mcnemar_chi2"] - 7.84) < 0.01
    assert res["significant"]  # p < 0.05
    assert res["p_value"] < 0.01
    assert res["odds_ratio"] == 4.0
    # Exact Clopper-Pearson 95% CI
    assert res["odds_ratio_method"] == "exact_conditional_clopper_pearson"
    ci = res["odds_ratio_95ci"]
    assert 1.40 < ci[0] < 1.50
    assert 13.0 < ci[1] < 14.0


def test_mcnemar_paired_test_zero_cell_infinite_odds_ratio():
    """Asserts that a zero discordant cell (c=0, b=20) produces OR=inf with exact finite lower CI."""
    arm_a = [True] * 80 + [False] * 20  # n10 = 0
    arm_b = [True] * 80 + [True] * 20   # n01 = 20

    res = compute_mcnemar_paired_test(arm_a, arm_b)
    assert res["odds_ratio"] == "inf"
    assert res["odds_ratio_95ci"][1] == "inf"
    # Exact Clopper-Pearson lower bound > 4.0 for b=20, c=0
    assert res["odds_ratio_95ci"][0] > 4.5


def test_mcnemar_paired_test_zero_discordance():
    """Asserts that identical outcomes produce chi2 = 0.0, p = 1.0, and OR = 1.0."""
    arm_a = [True] * 50 + [False] * 50
    arm_b = list(arm_a)

    res = compute_mcnemar_paired_test(arm_a, arm_b)
    assert res["mcnemar_chi2"] == 0.0
    assert res["p_value"] == 1.0
    assert not res["significant"]
    assert res["odds_ratio"] == 1.0
    assert res["odds_ratio_95ci"] == [1.0, 1.0]


def test_wilcoxon_paired_deltas_bca_confidence_interval():
    """Verifies Wilcoxon signed-rank test, Hodges-Lehmann estimator, and 95% BCa bootstrap CI."""
    # Positive shift: Arm 1 RMSD > Arm 2 RMSD by ~0.5 A
    deltas = [0.45, 0.55, 0.60, 0.40, 0.50, 0.70, 0.35, 0.52, 0.48, 0.58]
    res = compute_wilcoxon_paired_deltas(deltas, n_resamples=1000, random_state=42)
    assert res["n_pairwise_complete"] == 10
    assert res["significant"]
    assert abs(res["hodges_lehmann_median"] - 0.515) < 0.05
    assert res["hodges_lehmann_95ci"] is not None
    ci = res["hodges_lehmann_95ci"]
    assert ci[0] <= res["hodges_lehmann_median"] <= ci[1]
    assert 0.35 <= ci[0] <= 0.50
    assert 0.52 <= ci[1] <= 0.70


# ==============================================================================
# 4. Summary Synthesis & Stratum Reconciliation Tests
# ==============================================================================

def test_generate_benchmark_summary_strata_breakdowns():
    """Asserts that summary synthesis calculates per-stratum metrics correctly."""
    mock_triads = []
    for i, s in enumerate(["S1_baseline", "S2_symmetry", "S3_stereochemistry", "S4_charged", "S5_flexible", "S6_metal_proximal"] * 2):
        triad = SystemTriadResult(
            pdb_id=f"9P{i:02d}",
            ccd_id=f"C{i:02d}",
            stratum=s,
            resolution=1.8,
            r_free=0.20,
            arm1=ArmOutcome("arm1", f"9P{i:02d}", f"C{i:02d}", valid=i % 2 == 0, ranking_success=i % 2 == 0),
            arm2=ArmOutcome("arm2", f"9P{i:02d}", f"C{i:02d}", valid=True, ranking_success=True),
            arm3=ArmOutcome("arm3", f"9P{i:02d}", f"C{i:02d}", valid=False, ranking_success=False),
        )
        mock_triads.append(triad)

    summary = generate_benchmark_summary(mock_triads, {"entries": mock_triads})
    assert summary["n_evaluable"] == 12
    p_md = summary["primary_endpoint_md_validity"]
    assert p_md["arm2_ccd_authoritative_rate"] == 1.0
    assert p_md["arm1_conventional_rate"] == 0.5
    assert len(summary["stratum_breakdowns"]) == 6


# ==============================================================================
# 5. Safety Gate & Scaffold Dry-Run CLI Tests (§13.7)
# ==============================================================================

def test_cli_dry_run_synthetic_execution_neutral(tmp_path):
    """Verifies that neutral synthetic scaffold executes cleanly and writes report with epistemic warning."""
    import yaml
    sys.argv = ["stage3_execution_harness.py", "--dry-run-synthetic", "--output-dir", str(tmp_path)]
    exit_code = main()
    assert exit_code == 0

    yaml_path = tmp_path / "val_g_stage3_report.yaml"
    assert yaml_path.exists()
    assert (tmp_path / "val_g_stage3_report.json").exists()

    with open(yaml_path, encoding="utf-8") as f:
        data = yaml.safe_load(f)

    assert data["is_synthetic_qualification"] is True
    assert "SCAFFOLD_QUALIFICATION" in data["epistemic_status"]
    assert "ZERO empirical benchmark evidence" in data["epistemic_status"]
    assert data["total_evaluable_cohort"] == 120
    assert len(data["triads"]) == 120


def test_cli_live_execution_refusal_in_scaffold_pr():
    """Asserts that live execution is intentionally refused in this scaffold specification PR."""
    sys.argv = ["stage3_execution_harness.py", "--live-execution"]
    exit_code = main()
    assert exit_code == 1


# ==============================================================================
# 6. Crystallographic Ligand Extraction & Permuted Ordering Invariance
# ==============================================================================

def test_extract_crystal_ligand_permuted_atom_order(tmp_path):
    """
    Asserts that extract_crystal_ligand_and_receptor assigns coordinates via chemical
    correspondence (AtomMapper + CoordinateTransfer) rather than positional enumeration,
    guaranteeing identical coordinates even under arbitrary crystallographic atom permutation.
    """
    import gemmi
    from dock2md.symmetry_rmsd import symmetry_corrected_rmsd
    from validation.stage3_execution_harness import extract_crystal_ligand_and_receptor

    # Completely asymmetric molecule with zero automorphisms
    mol = Chem.MolFromSmiles("Clc1nc(Br)c(F)c(I)c1C")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    ref_ccd_mol = mol

    def make_cif(atom_order, out_path):
        st = gemmi.Structure()
        m = gemmi.Model("1")
        # Add receptor chain with an amino acid so receptor extraction passes
        ch_p = gemmi.Chain("P")
        ala = gemmi.Residue()
        ala.name = "ALA"
        ala.seqid = gemmi.SeqId("1")
        ca = gemmi.Atom()
        ca.name = "CA"
        ca.element = gemmi.Element("C")
        ca.pos = gemmi.Position(10.0, 10.0, 10.0)
        ala.add_atom(ca)
        ch_p.add_residue(ala)
        m.add_chain(ch_p)

        # Add ligand residue
        ch_l = gemmi.Chain("L")
        res = gemmi.Residue()
        res.name = "LIG"
        res.seqid = gemmi.SeqId("1")

        conf = ref_ccd_mol.GetConformer()
        for idx in atom_order:
            rd_atom = ref_ccd_mol.GetAtomWithIdx(idx)
            pos = conf.GetAtomPosition(idx)
            ga = gemmi.Atom()
            ga.name = f"{rd_atom.GetSymbol()}{idx+1}"
            ga.element = gemmi.Element(rd_atom.GetSymbol())
            ga.pos = gemmi.Position(pos.x, pos.y, pos.z)
            res.add_atom(ga)
        ch_l.add_residue(res)
        m.add_chain(ch_l)
        st.add_model(m)
        st.make_mmcif_document().write_file(str(out_path))

    cif_normal = tmp_path / "normal.cif"
    cif_perm = tmp_path / "permuted.cif"
    rec_out = tmp_path / "receptor.pdb"

    heavy_indices = [a.GetIdx() for a in ref_ccd_mol.GetAtoms() if a.GetAtomicNum() > 1]
    permuted_indices = list(reversed(heavy_indices))

    make_cif(heavy_indices, cif_normal)
    make_cif(permuted_indices, cif_perm)

    mol_normal, rec_normal = extract_crystal_ligand_and_receptor(cif_normal, "LIG", ref_ccd_mol, rec_out)
    mol_perm, rec_perm = extract_crystal_ligand_and_receptor(cif_perm, "LIG", ref_ccd_mol, rec_out)

    assert mol_normal is not None, "Normal CIF extraction failed"
    assert mol_perm is not None, "Permuted CIF extraction failed"
    assert rec_normal is not None and rec_normal.exists()

    conf_n = mol_normal.GetConformer()
    conf_p = mol_perm.GetConformer()
    max_d = max(
        (conf_n.GetAtomPosition(i) - conf_p.GetAtomPosition(i)).Length()
        for i in range(mol_normal.GetNumAtoms())
    )
    assert max_d < 1e-5, f"Coordinate mismatch under permuted ordering: {max_d} A"

    rmsd_res = symmetry_corrected_rmsd(mol_normal, mol_perm)
    assert rmsd_res.rmsd < 1e-5, f"Symmetry-corrected RMSD non-zero: {rmsd_res.rmsd}"



@pytest.mark.parametrize("smiles", [
    "Nc1nc2[nH]cnc2c(=O)[nH]1",  # guanine: the base of GDP/5GP/DGP
    "O=c1cc[nH]c(=O)[nH]1",  # uracil: the base of U5P
])
def test_extract_crystal_ligand_needing_an_nh_is_not_refused(tmp_path, smiles):
    """
    Issue #208: once hydrogens are stripped, an aromatic ring needing an [nH]
    cannot be re-kekulized when the transferred ligand is sanitized, so
    extraction failed for 27 of the 120 Stage 3 systems. The reference's bonds
    must be passed kekulized, and the extracted ligand must keep its chemistry.
    """
    import gemmi
    from validation.stage3_execution_harness import extract_crystal_ligand_and_receptor

    ref_ccd_mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(ref_ccd_mol, randomSeed=7)

    st = gemmi.Structure()
    m = gemmi.Model("1")
    ch_p = gemmi.Chain("P")
    ala = gemmi.Residue()
    ala.name = "ALA"
    ala.seqid = gemmi.SeqId("1")
    ca = gemmi.Atom()
    ca.name = "CA"
    ca.element = gemmi.Element("C")
    ca.pos = gemmi.Position(10.0, 10.0, 10.0)
    ala.add_atom(ca)
    ch_p.add_residue(ala)
    m.add_chain(ch_p)
    ch_l = gemmi.Chain("L")
    res = gemmi.Residue()
    res.name = "LIG"
    res.seqid = gemmi.SeqId("1")
    conf = ref_ccd_mol.GetConformer()
    for a in ref_ccd_mol.GetAtoms():
        if a.GetAtomicNum() == 1:
            continue
        p = conf.GetAtomPosition(a.GetIdx())
        ga = gemmi.Atom()
        ga.name = f"{a.GetSymbol()}{a.GetIdx() + 1}"
        ga.element = gemmi.Element(a.GetSymbol())
        ga.pos = gemmi.Position(p.x, p.y, p.z)
        res.add_atom(ga)
    ch_l.add_residue(res)
    m.add_chain(ch_l)
    st.add_model(m)
    cif = tmp_path / "nh.cif"
    st.make_mmcif_document().write_file(str(cif))

    mol, rec = extract_crystal_ligand_and_receptor(cif, "LIG", ref_ccd_mol, tmp_path / "receptor.pdb")

    assert mol is not None, "extraction refused a ligand whose ring needs an [nH] (#208)"
    assert rec is not None and rec.exists()
    assert Chem.MolToSmiles(Chem.RemoveHs(mol)) == Chem.MolToSmiles(Chem.MolFromSmiles(smiles))
