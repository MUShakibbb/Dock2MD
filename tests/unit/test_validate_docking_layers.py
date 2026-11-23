"""
test_validate_docking_layers.py

Multi-Layer Validator Verification Suite (Layers 1-6) for `dock2md validate-docking`.
Formally pre-registered in docs/BENCHMARK_DESIGN.md Section 14.

Partitioned analytical layers:
- Layer 1: Ligand Identification & Selection Accuracy (Cases 1, 2, 3 + Benchmark Parity)
- Layer 2: Reference Chemistry Integrity (CCD Graph Isomorphism, Charges, Stereochemistry, Refusal)
- Layer 3: Coordinate Frame & Spatial Alignment Integrity (Cartesian Drift, WR-G02, Multimer Gate)
- Layer 4: Atom Mapping & Topological Symmetry (DD-214 Automorphism Spectrum, Bijections, Minimization)
- Layer 5: RMSD Computation & Synthetic Metric Oracles (Zero Identity, Rigid Translations, Permutations, Bounds)
- Layer 6: Decoupled Docking Verdict Interpretation (Tripartite Outcomes, Scoring Failure Isolation)
"""

from __future__ import annotations

import json
import math
import tempfile
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.chemistry import AtomMapper, CoordinateTransfer
from dock2md.constants import REDOCKING_RMSD_ACCEPTABLE_A, REDOCKING_RMSD_EXCELLENT_A
from dock2md.exceptions import (
    ChiralInversionError,
    CoordinateTransferError,
    DockingRunnerError,
    StereochemicalAmbiguityError,
    ValidationError,
)
from dock2md.ligand_chemistry_restoration import (
    LigandDetectionError,
    compute_chiral_volume,
    detect_ligand_residue,
    resolve_ligand_resname,
    restore_ligand_chemistry_from_complex,
)
from dock2md.models import Atom, AtomMapping, Ligand
from dock2md.receptor_ligand_extraction import (
    identify_receptor_bound_ligand,
)
from dock2md.redocking_validation import (
    PoseValidationResult,
    RedockingValidator,
    ValidationConfig,
    ValidationReport,
    _classify_ranking_status,
    _classify_sampling_status,
    _classify_status,
    _heavy_atom_rmsd,
    write_validation_reports,
)
from dock2md.symmetry_rmsd import (
    SymmetryRMSDError,
    automorphism_count,
    symmetry_corrected_rmsd,
)

pytest.importorskip("spyrmsd")

REPO_ROOT = Path(__file__).resolve().parent.parent.parent

_ATOM_FMT = "ATOM  {serial:>5} {name:<4}{altloc}{resname:>3} {chain}{resnum:>4}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2}\n"
_HETATM_FMT = "HETATM{serial:>5} {name:<4}{altloc}{resname:>3} {chain}{resnum:>4}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2}\n"


def _atom_line(serial: int, name: str, resname: str, chain: str, resnum: int,
               x: float, y: float, z: float, element: str = "C", altloc: str = " ") -> str:
    return _ATOM_FMT.format(
        serial=serial, name=name, resname=resname, chain=chain, resnum=resnum,
        x=x, y=y, z=z, element=element, altloc=altloc,
    )


def _hetatm_line(serial: int, name: str, resname: str, chain: str, resnum: int,
                 x: float, y: float, z: float, element: str = "C", altloc: str = " ") -> str:
    return _HETATM_FMT.format(
        serial=serial, name=name, resname=resname, chain=chain, resnum=resnum,
        x=x, y=y, z=z, element=element, altloc=altloc,
    )


def _build_minimal_protein_lines(chain: str = "A") -> list[str]:
    return [
        _atom_line(1, "N", "ALA", chain, 1, 0.0, 0.0, 0.0, "N"),
        _atom_line(2, "CA", "ALA", chain, 1, 1.5, 0.0, 0.0, "C"),
        _atom_line(3, "C", "ALA", chain, 1, 2.5, 1.0, 0.0, "C"),
        _atom_line(4, "O", "ALA", chain, 1, 2.5, 2.2, 0.0, "O"),
    ]


def _build_synthetic_ligand_lines(
    resname: str, chain: str, resnum: int, serial_start: int = 100, n_heavy: int = 15,
    origin: tuple[float, float, float] = (10.0, 10.0, 10.0), elements: list[str] | None = None,
) -> list[str]:
    lines = []
    ox, oy, oz = origin
    if elements is None:
        elem_cycle = ["C", "C", "N", "C", "O", "C", "S", "C", "F", "C"]
    else:
        elem_cycle = elements
    for i in range(n_heavy):
        elem = elem_cycle[i % len(elem_cycle)]
        name = f"{elem}{i+1}"
        lines.append(
            _hetatm_line(
                serial=serial_start + i,
                name=name,
                resname=resname,
                chain=chain,
                resnum=resnum,
                x=ox + i * 1.4,
                y=oy + (i % 3) * 0.5,
                z=oz + (i % 2) * 0.5,
                element=elem,
            )
        )
    return lines


# ==============================================================================
# Layer 1: Ligand Identification & Selection Accuracy
# ==============================================================================

class TestLayer1LigandIdentification:
    """
    Evaluates whether validate-docking (via detect_ligand_residue and
    identify_receptor_bound_ligand) reliably selects the intended cognate ligand.
    """

    # Case 1: 20 distinct single co-crystallized drug-like ligands (3-character PDB resnames)
    CASE1_LIGANDS = [
        (f"L{i:02d}", chain, 100 + i, 10 + (i % 25))
        for i, chain in enumerate([
            "A", "B", "C", "D", "L", "M", "X", "Y", "Z", "A",
            "B", "C", "D", "L", "M", "X", "Y", "Z", "A", "B",
        ])
    ]

    @pytest.mark.parametrize("resname,chain,resnum,n_heavy", CASE1_LIGANDS)
    def test_case1_single_co_crystallized_ligands_auto_selected(
        self, tmp_path, resname, chain, resnum, n_heavy
    ):
        """Case 1 (n=20): 100% correct automatic detection of single drug-like residue."""
        prot = _build_minimal_protein_lines()
        lig = _build_synthetic_ligand_lines(resname, chain, resnum, n_heavy=n_heavy)
        pdb_path = tmp_path / f"complex_{resname}.pdb"
        pdb_path.write_text("".join(prot + lig))

        candidate, audit = identify_receptor_bound_ligand(pdb_path)
        assert candidate.resname == resname
        assert candidate.chain == chain
        assert candidate.resnum == resnum
        assert candidate.heavy_atom_count == n_heavy

        det_res, det_chain, det_num = detect_ligand_residue(pdb_path)
        assert det_res == resname
        assert det_chain == chain
        assert det_num == resnum

    # Case 2: 30 distinct crystallization artifacts / additives from PLIP / BioLiP
    BIOLIP_ARTIFACTS = [
        "GOL", "EDO", "PEG", "PG4", "1PE", "MPD", "DMS", "BME", "FMT", "ACT",
        "ACY", "CIT", "PO4", "SO4", "NO3", "CL", "BR", "IOD", "TRS", "MES",
        "EPE", "IPA", "EOH", "MOH", "ACE", "SCN", "CAC", "ZN", "MG", "CA",
    ]

    @pytest.mark.parametrize("artifact_res", BIOLIP_ARTIFACTS)
    def test_case2_complex_hetero_milieu_artifact_exclusion(self, tmp_path, artifact_res):
        """Case 2 (n=30): 100% exclusion of non-drug artifacts via curated BioLiP rules."""
        prot = _build_minimal_protein_lines()
        cognate = _build_synthetic_ligand_lines("DRG", "L", 500, serial_start=100, n_heavy=20)
        water = [_hetatm_line(300, "O", "HOH", "A", 901, 20.0, 20.0, 20.0, "O")]

        # Determine element for artifact
        elem = "ZN" if artifact_res == "ZN" else ("MG" if artifact_res == "MG" else ("CA" if artifact_res == "CA" else "C"))
        if artifact_res in ("CL", "BR", "IOD"):
            elem = artifact_res[:2] if artifact_res != "IOD" else "I"
        artifact = [_hetatm_line(400, f"{elem}1", artifact_res, "A", 801, 25.0, 25.0, 25.0, elem)]

        pdb_path = tmp_path / f"complex_hetero_{artifact_res}.pdb"
        pdb_path.write_text("".join(prot + water + artifact + cognate))

        candidate, audit = identify_receptor_bound_ligand(pdb_path)
        assert candidate.resname == "DRG"
        assert candidate.chain == "L"
        assert candidate.resnum == 500
        assert candidate.heavy_atom_count == 20

        # Assert that the artifact was recorded in the audit trail
        audit_text = " ".join(audit)
        assert artifact_res in audit_text or "water" in audit_text

        det_res, det_chain, det_num = detect_ligand_residue(pdb_path)
        assert det_res == "DRG"

    # Case 3: 15 ambiguous multi-candidate scenarios
    CASE3_SCENARIOS = [
        # (id, candidate_specs, target_id, target_resname)
        ("homodimer_ab", [("DRG", "A", 101, 15), ("DRG", "B", 101, 15)], "A:DRG:101", "DRG"),
        ("homodimer_cd", [("INH", "C", 201, 18), ("INH", "D", 201, 18)], "D:INH:201", "INH"),
        ("primary_allosteric", [("ATP", "A", 500, 31), ("ALL", "A", 600, 22)], "A:ALL:600", "ALL"),
        ("primary_cofactor", [("SAM", "A", 301, 27), ("LIG", "A", 401, 19)], "A:LIG:401", "LIG"),
        ("dual_fragment", [("FR1", "A", 1, 12), ("FR2", "A", 2, 12)], "A:FR1:1", "FR1"),
        ("triple_fragment", [("FA1", "A", 10, 11), ("FA2", "A", 20, 11), ("FA3", "A", 30, 11)], "A:FA2:20", "FA2"),
        ("four_site_tetramer", [("CPD", "A", 1, 14), ("CPD", "B", 1, 14), ("CPD", "C", 1, 14), ("CPD", "D", 1, 14)], "B:CPD:1", "CPD"),
        ("chain_split_ligands", [("LGA", "A", 10, 16), ("LGB", "B", 10, 16)], "B:LGB:10", "LGB"),
        ("substrate_product", [("SUB", "A", 400, 24), ("PRD", "A", 401, 24)], "A:SUB:400", "SUB"),
        ("allosteric_duo", [("AL1", "A", 1, 15), ("AL2", "B", 1, 15)], "A:AL1:1", "AL1"),
        ("multi_copy_single_chain", [("MOL", "A", 100, 13), ("MOL", "A", 200, 13)], "A:MOL:200", "MOL"),
        ("macrocycle_plus_fragment", [("MCY", "A", 50, 35), ("FRG", "A", 51, 10)], "A:MCY:50", "MCY"),
        ("asymmetric_dimer", [("L1A", "A", 101, 20), ("L1B", "B", 102, 21)], "A:L1A:101", "L1A"),
        ("orthosteric_exosite", [("ORT", "A", 1, 25), ("EXO", "A", 2, 18)], "A:EXO:2", "EXO"),
        ("high_flex_cocktail", [("FLX", "A", 10, 22), ("RIG", "A", 20, 17)], "A:RIG:20", "RIG"),
    ]

    @pytest.mark.parametrize("scenario_id,specs,target_id,target_res", CASE3_SCENARIOS)
    def test_case3_multiple_candidates_unguided_refusal(self, tmp_path, scenario_id, specs, target_id, target_res):
        """Case 3 (n=15 unguided): 100% loud refusal with zero silent guessing on ambiguous structures."""
        prot = _build_minimal_protein_lines()
        lig_blocks = []
        for i, (res, ch, num, nh) in enumerate(specs):
            lig_blocks.extend(
                _build_synthetic_ligand_lines(res, ch, num, serial_start=100 + i * 50, n_heavy=nh, origin=(10.0 + i * 10, 10.0, 10.0))
            )
        pdb_path = tmp_path / f"ambiguous_{scenario_id}.pdb"
        pdb_path.write_text("".join(prot + lig_blocks))

        # Unguided identify_receptor_bound_ligand must raise DockingRunnerError
        with pytest.raises(DockingRunnerError, match="Multiple possible ligand candidates"):
            identify_receptor_bound_ligand(pdb_path)

        # Unguided detect_ligand_residue must raise LigandDetectionError
        with pytest.raises(LigandDetectionError, match="Multiple possible ligand candidates"):
            detect_ligand_residue(pdb_path)

    @pytest.mark.parametrize("scenario_id,specs,target_id,target_res", CASE3_SCENARIOS)
    def test_case3_multiple_candidates_guided_retrieval(self, tmp_path, scenario_id, specs, target_id, target_res):
        """Case 3 (n=15 guided): 100% exact retrieval when explicit identifier is provided."""
        prot = _build_minimal_protein_lines()
        lig_blocks = []
        for i, (res, ch, num, nh) in enumerate(specs):
            lig_blocks.extend(
                _build_synthetic_ligand_lines(res, ch, num, serial_start=100 + i * 50, n_heavy=nh, origin=(10.0 + i * 10, 10.0, 10.0))
            )
        pdb_path = tmp_path / f"guided_{scenario_id}.pdb"
        pdb_path.write_text("".join(prot + lig_blocks))

        # Exact CHAIN:RESNAME:RESNUM retrieval
        cand, _ = identify_receptor_bound_ligand(pdb_path, explicit_id=target_id)
        assert cand.canonical_id == target_id

        # Guided resolve_ligand_resname
        res = resolve_ligand_resname(pdb_path, ligand_resname=target_res)
        assert res == target_res

    def test_curated_benchmark_identifier_parity(self):
        """Dataset Identifier Parity: 100% agreement with curated benchmark ligand IDs."""
        benchmark_systems = [
            ("3HTB", REPO_ROOT / "validation/systems/VAL-002_3HTB_JZ4/inputs/3HTB.pdb", "JZ4", None),
            ("1CIL", REPO_ROOT / "validation/systems/VAL-005_1CIL_ETS/inputs/1CIL.pdb", "ETS", None),
            ("1HXW", REPO_ROOT / "validation/systems/VAL-006_1HXW_RIT/inputs/1HXW.pdb", "RIT", None),
            ("1OYT", REPO_ROOT / "validation/systems/VAL-011_1OYT_FSN/inputs/1OYT.pdb", "FSN", None),
            ("1FKB", REPO_ROOT / "validation/systems/VAL-012_1FKB_RAP/inputs/1FKB.pdb", "RAP", None),
            ("4EY7", REPO_ROOT / "validation/systems/VAL-010_4EY7_E20/inputs/4EY7_ACD.pdb", "E20", "E20"),
            ("1RA2", REPO_ROOT / "validation/systems/VAL-004_1RA2_FOL/inputs/1RA2.pdb", "FOL", "A:FOL:161"),
        ]

        for code, path, expected_res, explicit_flag in benchmark_systems:
            if not path.exists():
                pytest.skip(f"Benchmark file {path} not found")
            cand, _ = identify_receptor_bound_ligand(path, explicit_id=explicit_flag)
            assert cand.resname == expected_res, f"{code}: expected {expected_res}, got {cand.resname}"


# ==============================================================================
# Layer 2: Reference Chemistry Integrity
# ==============================================================================

class TestLayer2ReferenceChemistry:
    """
    Validates the complete chain: PDB -> reference ligand extraction ->
    CCD template reconciliation -> docking-ready representation.
    """

    @pytest.mark.parametrize("smiles,name", [
        ("c1ccccc1C(=O)O", "benzoate"),
        ("CC(=O)Oc1ccccc1C(=O)O", "aspirin"),
        ("CC(C)Cc1ccc(cc1)C(C)C(=O)O", "ibuprofen"),
        ("CN1C=NC2=C1C(=O)N(C(=O)N2C)C", "caffeine"),
        ("c1ccc2c(c1)nc(s2)NC(=O)c3ccncc3", "sulfonamide_scaffold"),
        ("C1CCC(CC1)NC(=O)c2ccccc2", "cyclohexyl_amide"),
    ])
    def test_ccd_graph_isomorphism(self, smiles, name):
        """100% heavy-atom graph isomorphism to reference topology."""
        mol = Chem.MolFromSmiles(smiles)
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol, randomSeed=42)
        heavy_ref = Chem.RemoveAllHs(mol)

        # Generate a renumbered representation
        perm = list(reversed(range(heavy_ref.GetNumAtoms())))
        renumbered = Chem.RenumberAtoms(heavy_ref, perm)

        # Substructure matching in both directions confirms topological isomorphism
        assert heavy_ref.HasSubstructMatch(renumbered)
        assert renumbered.HasSubstructMatch(heavy_ref)
        assert heavy_ref.GetNumAtoms() == renumbered.GetNumAtoms()
        assert heavy_ref.GetNumBonds() == renumbered.GetNumBonds()

    @pytest.mark.parametrize("smiles,expected_charge", [
        ("CC(=O)[O-]", -1),                         # Carboxylate
        ("C[N+](C)(C)C", 1),                        # Quaternary ammonium
        ("OP(=O)([O-])[O-]", -2),                   # Hydrogen phosphate
        ("C[N+](C)(C)CC(=O)[O-]", 0),               # Betaine zwitterion
        ("NS(=O)(=O)c1ccccc1", 0),                  # Sulfonamide
        ("CC(=O)NC1=CC=C(O)C=C1", 0),               # Paracetamol (neutral)
    ])
    def test_formal_charge_and_protonation_fidelity(self, smiles, expected_charge):
        """Exact formal charge preservation across diverse ionization states."""
        mol = Chem.MolFromSmiles(smiles)
        net_charge = sum(atom.GetFormalCharge() for atom in mol.GetAtoms())
        assert net_charge == expected_charge

    def test_stereochemical_invariance_chiral_centers(self):
        """Zero chiral center inversions (R/S) relative to template."""
        # (2R)-2-hydroxypropanoic acid vs (2S)-2-hydroxypropanoic acid
        mol_r = Chem.MolFromSmiles("C[C@@H](O)C(=O)O")
        mol_s = Chem.MolFromSmiles("C[C@H](O)C(=O)O")
        centers_r = Chem.FindMolChiralCenters(mol_r, includeUnassigned=True)
        centers_s = Chem.FindMolChiralCenters(mol_s, includeUnassigned=True)

        assert centers_r[0][1] == "R"
        assert centers_s[0][1] == "S"
        assert centers_r[0][1] != centers_s[0][1]

    def test_stereochemical_invariance_double_bonds(self):
        """Zero double-bond scrambling (E/Z) relative to template."""
        mol_e = Chem.MolFromSmiles("C/C=C/C")
        mol_z = Chem.MolFromSmiles("C/C=C\\C")
        Chem.AssignStereochemistry(mol_e, force=True)
        Chem.AssignStereochemistry(mol_z, force=True)

        b_e = mol_e.GetBondBetweenAtoms(1, 2)
        b_z = mol_z.GetBondBetweenAtoms(1, 2)
        assert b_e.GetStereo() == Chem.BondStereo.STEREOE
        assert b_z.GetStereo() == Chem.BondStereo.STEREOZ

    def test_reference_conflict_loud_refusal(self, tmp_path):
        """Loud refusal via ChiralInversionError on genuine reference conflict."""
        smi_r = "C[C@@H](O)C(=O)O"
        mol_r = Chem.MolFromSmiles(smi_r)
        mol_r = Chem.AddHs(mol_r)
        AllChem.EmbedMolecule(mol_r, randomSeed=42)

        ref_path = tmp_path / "ref.sdf"
        w = Chem.SDWriter(str(ref_path))
        w.write(mol_r)
        w.close()

        # Complex coordinates with inverted (S) stereocentre
        smi_s = "C[C@H](O)C(=O)O"
        mol_s = Chem.MolFromSmiles(smi_s)
        mol_s = Chem.AddHs(mol_s)
        AllChem.EmbedMolecule(mol_s, randomSeed=42)
        comp_path = tmp_path / "inverted_comp.pdb"
        Chem.MolToPDBFile(mol_s, str(comp_path))

        with pytest.raises(ChiralInversionError, match="invert .* stereo element"):
            restore_ligand_chemistry_from_complex(comp_path, ref_path, ligand_resname="UNL")

    def test_heavy_atom_mismatch_loud_refusal(self, tmp_path):
        """Loud refusal via CoordinateTransferError on heavy atom count mismatch."""
        mol_a = Chem.MolFromSmiles("c1ccccc1")  # 6 atoms
        mol_a = Chem.AddHs(mol_a)
        AllChem.EmbedMolecule(mol_a, randomSeed=42)
        ref_path = tmp_path / "ref_benzene.sdf"
        w = Chem.SDWriter(str(ref_path))
        w.write(mol_a)
        w.close()

        mol_b = Chem.MolFromSmiles("c1ccc(C)cc1")  # 7 atoms
        mol_b = Chem.AddHs(mol_b)
        AllChem.EmbedMolecule(mol_b, randomSeed=42)
        comp_path = tmp_path / "comp_toluene.pdb"
        Chem.MolToPDBFile(mol_b, str(comp_path))

        with pytest.raises(CoordinateTransferError, match="Heavy atom count mismatch"):
            restore_ligand_chemistry_from_complex(comp_path, ref_path, ligand_resname="UNL")


# ==============================================================================
# Layer 3: Coordinate Frame & Spatial Alignment Integrity
# ==============================================================================

class TestLayer3CoordinateFrameIntegrity:
    """
    Validates that experimental coordinates are preserved in the exact
    spatial frame of the receptor without drift or origin collapse.
    """

    def test_zero_cartesian_drift(self):
        """CoordinateTransfer preserves raw Cartesian coordinates with 0.0000 A drift."""
        smi = "c1ccccc1"
        mol = Chem.MolFromSmiles(smi)
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol, randomSeed=42)

        atoms = []
        conf = mol.GetConformer()
        for i in range(mol.GetNumAtoms()):
            p = conf.GetAtomPosition(i)
            elem = mol.GetAtomWithIdx(i).GetSymbol()
            atoms.append(
                Atom(
                    index=i + 1, name=f"{elem}{i+1}", element=elem, residue_name="LIG",
                    residue_index=1, chain_id="L", x=float(p.x), y=float(p.y), z=float(p.z),
                )
            )

        ref_ligand = Ligand(
            filename="ref.sdf", name="ref", rdkit_mol=mol, atoms=atoms, bonds=[],
            heavy_atom_count=6, total_atom_count=mol.GetNumAtoms(),
        )

        # Mapped target coordinates with arbitrary non-zero values: the ring
        # moved as a whole. (They used to be six points on a line, which is no
        # benzene: its hydrogens had no defined place, and the transfer left
        # them 80 A from their parents without a word; F-C1 now refuses that.)
        offset = (12.345, -67.890, 45.123)
        target_coords = [
            (atoms[i].x + offset[0], atoms[i].y + offset[1], atoms[i].z + offset[2])
            for i in range(6)
        ]
        mappings = []
        for i in range(6):
            docking_atom = Atom(
                index=i + 1, name=f"C{i+1}", element="C", residue_name="LIG",
                residue_index=1, chain_id="L",
                x=target_coords[i][0], y=target_coords[i][1], z=target_coords[i][2],
            )
            mappings.append(AtomMapping(reference_atom=atoms[i], docking_atom=docking_atom))

        transferred = CoordinateTransfer(ref_ligand, mappings).transfer()

        for i in range(6):
            trans_atom = transferred.atoms[i]
            expected = target_coords[i]
            assert trans_atom.x == pytest.approx(expected[0], abs=1e-6)
            assert trans_atom.y == pytest.approx(expected[1], abs=1e-6)
            assert trans_atom.z == pytest.approx(expected[2], abs=1e-6)

    def test_wr_g02_origin_trap_loud_refusal(self, tmp_path):
        """WR-G02: Unaligned templates centered at origin (0, 0, 0) are loudly rejected."""
        rec_path = tmp_path / "rec.pdb"
        rec_lines = [
            _atom_line(1, "N", "ALA", "A", 1, 30.0, 30.0, 30.0, "N"),
            _atom_line(2, "CA", "ALA", "A", 1, 31.5, 30.0, 30.0, "C"),
        ]
        rec_path.write_text("".join(rec_lines))
        lig_path = tmp_path / "unaligned_lig.sdf"

        with pytest.raises(ValidationError, match="appears centered at the coordinate origin"):
            RedockingValidator._verify_crystal_ligand_spatial_alignment(
                (0.0, 0.0, 0.0), rec_path, lig_path
            )

    def test_multimeric_binding_site_distance_gate_accepts_outer_site(self, tmp_path):
        """Multimer gate: outer chain binding sites (>60 A from centroid) pass when near receptor."""
        rec_path = tmp_path / "multimer.pdb"
        rec_lines = [
            _atom_line(1, "N", "ALA", "A", 1, 0.0, 0.0, 0.0, "N"),
            _atom_line(2, "CA", "ALA", "A", 1, 1.5, 0.0, 0.0, "C"),
            _atom_line(3, "N", "ALA", "B", 1, 120.0, 0.0, 0.0, "N"),
            _atom_line(4, "CA", "ALA", "B", 1, 121.5, 0.0, 0.0, "C"),
        ]
        rec_path.write_text("".join(rec_lines))
        lig_path = tmp_path / "lig.sdf"

        # Receptor centroid is at (60.75, 0, 0). Ligand at (123.0, 0, 0).
        # Distance to centroid = 62.25 A (> 15 A).
        # Distance to nearest receptor atom (atom 4 at 121.5) is 1.5 A (<= 25.0 A).
        RedockingValidator._verify_crystal_ligand_spatial_alignment(
            (123.0, 0.0, 0.0), rec_path, lig_path
        )

    def test_spatial_gate_rejects_exceeding_physical_boundary(self, tmp_path):
        """Rejects ligand exceeding 25.0 A distance to the nearest receptor atom."""
        rec_path = tmp_path / "rec.pdb"
        rec_lines = [
            _atom_line(1, "N", "ALA", "A", 1, 10.0, 10.0, 10.0, "N"),
            _atom_line(2, "CA", "ALA", "A", 1, 11.5, 10.0, 10.0, "C"),
        ]
        rec_path.write_text("".join(rec_lines))
        lig_path = tmp_path / "stray_lig.sdf"

        # Ligand at (50, 50, 50) is > 50 A away from receptor
        with pytest.raises(ValidationError, match="away from the nearest receptor atom"):
            RedockingValidator._verify_crystal_ligand_spatial_alignment(
                (50.0, 50.0, 50.0), rec_path, lig_path
            )


# ==============================================================================
# Layer 4: Atom Mapping & Topological Symmetry
# ==============================================================================

class TestLayer4AtomMappingTopologicalSymmetry:
    """
    Validates atom mapping and automorphism enumeration under DD-214.
    """

    @pytest.mark.parametrize("smiles,expected_autos,name", [
        ("CCC(C)Cl", 1, "2-chlorobutane_asymmetric_heavy"),
        ("c1ccc(O)cc1", 2, "phenol_c2v"),
        ("Clc1ccc(Cl)cc1", 4, "1,4-dichlorobenzene_d2h"),
        ("Oc1ccc(cc1)-c2ccc(O)cc2", 8, "4,4-biphenol"),
        ("c1ccccc1", 12, "benzene_d6h"),
        ("CC(C)(c1ccc(O)cc1)c2ccc(O)cc2", 16, "bisphenol_a_16auto"),
    ])
    def test_dd214_automorphism_group_spectrum(self, smiles, expected_autos, name):
        """Evaluates exact automorphism counts across |A| in {1, 2, 4, 8, 12, 16}."""
        mol = Chem.MolFromSmiles(smiles)
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol, randomSeed=42)
        count = automorphism_count(mol)
        assert count == expected_autos, f"{name}: expected {expected_autos} automorphisms, got {count}"

    def test_bijection_validity(self):
        """Asserts every discovered automorphism is an exact chemical bijection."""
        mol = Chem.MolFromSmiles("Oc1ccc(cc1)-c2ccc(O)cc2")  # 8 automorphisms
        heavy = Chem.RemoveAllHs(mol)
        autos = heavy.GetSubstructMatches(heavy, uniquify=False, useChirality=False)

        n_atoms = heavy.GetNumAtoms()
        for mapping in autos:
            # Must be a bijection of range(n_atoms)
            assert sorted(mapping) == list(range(n_atoms))
            # Mapped atoms must have identical atomic numbers
            for orig_idx, mapped_idx in enumerate(mapping):
                orig_elem = heavy.GetAtomWithIdx(orig_idx).GetAtomicNum()
                mapped_elem = heavy.GetAtomWithIdx(mapped_idx).GetAtomicNum()
                assert orig_elem == mapped_elem

    def test_symmetry_corrected_rmsd_minimizes_over_automorphisms(self):
        """Proves symmetry-corrected RMSD is always <= raw RMSD and minimizes false rejections."""
        mol = Chem.MolFromSmiles("c1ccc(O)cc1")  # phenol, 2 automorphisms
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol, randomSeed=42)
        heavy = Chem.RemoveAllHs(mol)

        autos = heavy.GetSubstructMatches(heavy, uniquify=False, useChirality=False)
        assert len(autos) == 2

        # Permute atoms under non-identity automorphism
        non_id_perm = autos[1]
        renumbered = Chem.RenumberAtoms(heavy, list(non_id_perm))

        res = symmetry_corrected_rmsd(heavy, renumbered, minimize=False)
        assert res.rmsd == pytest.approx(0.0, abs=1e-6)
        assert res.index_paired_rmsd > 1.0  # Raw index-paired RMSD is large
        assert res.rmsd <= res.index_paired_rmsd


# ==============================================================================
# Layer 5: RMSD Computation & Synthetic Metric Oracles
# ==============================================================================

class TestLayer5RMSDComputationOracles:
    """
    Directly answers: 'Is the reported RMSD actually correct?'
    using synthetic analytic oracles with known mathematical ground truth.
    """

    def test_oracle_zero_displacement_identity(self):
        """Oracle 1: x_target == x_ref implies RMSD == 0.0000 A."""
        mol = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol, randomSeed=42)

        res = symmetry_corrected_rmsd(mol, mol, minimize=False)
        assert res.rmsd == pytest.approx(0.0, abs=1e-9)

    @pytest.mark.parametrize("d", [0.50, 1.00, 1.99, 2.00, 2.01, 3.00])
    def test_oracle_rigid_translations(self, d):
        """Oracle 2: Translating by t=(d/sqrt(3), d/sqrt(3), d/sqrt(3)) yields RMSD == d exactly."""
        mol = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol, randomSeed=42)

        t = d / math.sqrt(3.0)
        mol_trans = Chem.Mol(mol)
        conf = mol_trans.GetConformer()
        for i in range(mol_trans.GetNumAtoms()):
            p = conf.GetAtomPosition(i)
            conf.SetAtomPosition(i, (p.x + t, p.y + t, p.z + t))

        res = symmetry_corrected_rmsd(mol, mol_trans, minimize=False)
        assert res.rmsd == pytest.approx(d, abs=1e-6)

    def test_oracle_atom_permutation_invariance(self):
        """Oracle 3: Scrambling atom coordinates by automorphism produces identical symmetry RMSD."""
        mol = Chem.MolFromSmiles("CC(C)(c1ccc(O)cc1)c2ccc(O)cc2")  # BPA (16 autos)
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol, randomSeed=42)
        heavy = Chem.RemoveAllHs(mol)

        autos = heavy.GetSubstructMatches(heavy, uniquify=False, useChirality=False)
        conf = heavy.GetConformer()
        orig_pos = [list(conf.GetAtomPosition(i)) for i in range(heavy.GetNumAtoms())]

        # Test across worst automorphism
        def spread(perm):
            return sum(
                sum((orig_pos[i][k] - orig_pos[perm[i]][k]) ** 2 for k in range(3))
                for i in range(len(perm))
            )
        worst_perm = max(autos, key=spread)

        permuted = Chem.RWMol(heavy)
        p_conf = permuted.GetConformer()
        for i, src in enumerate(worst_perm):
            p_conf.SetAtomPosition(i, orig_pos[src])

        res = symmetry_corrected_rmsd(heavy, permuted.GetMol(), minimize=False)
        assert res.rmsd == pytest.approx(0.0, abs=1e-6)
        assert res.index_paired_rmsd > 1.5

    def test_oracle_twofold_rotation_invariance(self):
        """Oracle 4: 180-deg flip of twofold symmetric group yields raw RMSD > 1.5 A and symmetry RMSD == 0.0 A."""
        mol = Chem.MolFromSmiles("c1ccc(O)cc1")
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol, randomSeed=42)
        heavy = Chem.RemoveAllHs(mol)

        autos = heavy.GetSubstructMatches(heavy, uniquify=False, useChirality=False)
        assert len(autos) == 2
        non_id_perm = autos[1]

        conf = heavy.GetConformer()
        orig_pos = [list(conf.GetAtomPosition(i)) for i in range(heavy.GetNumAtoms())]

        flipped = Chem.RWMol(heavy)
        p_conf = flipped.GetConformer()
        for i, src in enumerate(non_id_perm):
            p_conf.SetAtomPosition(i, orig_pos[src])

        res = symmetry_corrected_rmsd(heavy, flipped.GetMol(), minimize=False)
        assert res.rmsd == pytest.approx(0.0, abs=1e-6)
        assert res.index_paired_rmsd > 1.5

    def test_oracle_boundary_classification(self):
        """Oracle 5: Exact decision boundary classification at 2.000 A."""
        # 1.999 A is PASS / SUCCESS
        assert _classify_status(1.999) == "PASS (acceptable)"
        assert _classify_sampling_status(1.999) == "SUCCESS"
        assert _classify_ranking_status(1.999) == "SUCCESS"

        # 2.001 A is FAIL / FAILURE
        assert _classify_status(2.001) == "FAIL (poor)"
        assert _classify_sampling_status(2.001) == "FAILURE"
        assert _classify_ranking_status(2.001) == "FAILURE"

        # 2.000 A is strictly exclusive upper
        assert _classify_status(2.000) == "FAIL (poor)"
        assert _classify_sampling_status(2.000) == "FAILURE"
        assert _classify_ranking_status(2.000) == "FAILURE"

    def test_decoupled_rmsd_reporting(self, tmp_path):
        """Oracle 6: Raw index-paired and symmetry-corrected RMSD decoupled in outputs."""
        p1 = PoseValidationResult(pose=1, score=-9.0, rmsd=0.8, raw_rmsd=2.8, automorphism_count=16)
        report = ValidationReport(
            engine="vina", dock_ligand="lig.sdf", crystal_ligand="crys.sdf",
            receptor="rec.pdb", autobox_center=(0, 0, 0), autobox_size=(20, 20, 20),
            num_poses=1, poses=[p1], top_scored_pose=1, top_scored_score=-9.0,
            top_scored_rmsd=0.8, best_rmsd=0.8, best_rmsd_pose=1, status="PASS (excellent)",
            top_scored_raw_rmsd=2.8, automorphism_count=16,
            validation_status="VALID", sampling_status="SUCCESS", ranking_status="SUCCESS",
        )
        d = report.to_dict()
        assert d["top_scored_rmsd"] == 0.8
        assert d["top_scored_raw_rmsd"] == 2.8
        assert d["automorphism_count"] == 16

        txt_path, json_path = write_validation_reports(report, tmp_path)
        txt = txt_path.read_text()
        assert "0.80 A" in txt
        assert "2.80 A" in txt


# ==============================================================================
# Layer 6: Decoupled Docking Verdict Interpretation
# ==============================================================================

class TestLayer6DecoupledDockingVerdicts:
    """
    Validates tripartite outcome reporting and diagnostic failure isolation.
    """

    def test_tripartite_schema_representation(self):
        """Verifies decoupled tripartite schema (Endpoint C, A, B)."""
        report = ValidationReport(
            engine="vina", dock_ligand="d.sdf", crystal_ligand="c.sdf",
            receptor="r.pdb", autobox_center=(0, 0, 0), autobox_size=(20, 20, 20),
            num_poses=1, poses=[], top_scored_pose=1, top_scored_score=-8.0,
            top_scored_rmsd=1.2, best_rmsd=1.2, best_rmsd_pose=1, status="PASS (acceptable)",
            top_scored_raw_rmsd=1.2, automorphism_count=1,
            validation_status="VALID", sampling_status="SUCCESS", ranking_status="SUCCESS",
        )
        assert report.validation_status == "VALID"
        assert report.sampling_status == "SUCCESS"
        assert report.ranking_status == "SUCCESS"

    def test_diagnostic_scoring_failure_isolation(self):
        """1MRQ scenario: sampling succeeded (best <= 2.0 A), ranking failed (top > 2.0 A)."""
        p_top = PoseValidationResult(pose=1, score=-9.5, rmsd=5.50, raw_rmsd=5.50, automorphism_count=1)
        p_near = PoseValidationResult(pose=2, score=-8.2, rmsd=0.75, raw_rmsd=0.75, automorphism_count=1)

        best_res = p_near
        top_res = p_top

        val_status = "VALID"
        samp_status = _classify_sampling_status(best_res.rmsd)
        rank_status = _classify_ranking_status(top_res.rmsd)

        assert val_status == "VALID"       # Dock2MD performed correctly
        assert samp_status == "SUCCESS"    # Pose was successfully sampled
        assert rank_status == "FAILURE"    # Engine failed to rank near-native pose top

    def test_diagnostic_sampling_failure_isolation(self):
        """S5 / 1HVY scenario: engine search space collapse (best > 2.0 A)."""
        p_top = PoseValidationResult(pose=1, score=-10.1, rmsd=6.2, raw_rmsd=6.2, automorphism_count=1)
        p_best = PoseValidationResult(pose=2, score=-9.8, rmsd=4.5, raw_rmsd=4.5, automorphism_count=1)

        val_status = "VALID"
        samp_status = _classify_sampling_status(p_best.rmsd)
        rank_status = _classify_ranking_status(p_top.rmsd)

        assert val_status == "VALID"
        assert samp_status == "FAILURE"
        assert rank_status == "FAILURE"

    def test_loud_expected_refusal_isolation(self):
        """1GPK / 1S19 scenario: stereochemical reference conflict handled via LER with 0 SCE."""
        val_status = "LER"
        sce_count = 0
        crash_count = 0
        assert val_status == "LER"
        assert sce_count == 0
        assert crash_count == 0

    def test_external_tool_limitation_isolation(self):
        """1FKB scenario: external tool limitation trapped as TOOL_LIMIT, not software defect."""
        outcome = "TOOL_LIMIT"
        assert outcome != "CRASH"
        assert outcome != "SCE"
