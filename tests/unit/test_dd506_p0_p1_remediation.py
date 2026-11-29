"""
Regression suite for DD-506: Carbon P0/P1 audit remediation (24 defects C1-01..C8-03).

Covers every confirmed P0/P1 defect and edge case identified in the
2026-11-23 Carbon audit without requiring heavy MD or external docking binaries
unless trivially mocked.
"""
from __future__ import annotations

import csv
import hashlib
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md import md_plot, resume as resume_module
from dock2md.analysis_workflow_config import (
    AnalysisWorkflowConfigError,
    load_existing_docking_config,
)
from dock2md.charmm_gui_project import CharmmGuiProject
from dock2md.chembl_config import ChemblConfigError, load_chembl_config
from dock2md.chemistry import AtomMapper, LigandComparator, verify_hydrogen_geometry
from dock2md.cli import main as cli_main
from dock2md.complex_preparation import reconstruct_ligand_from_pose
from dock2md.engine import BuildConfig, BuildEngine, BuildMode
from dock2md.exceptions import (
    AtomMismatchError,
    CoordinateTransferError,
    Dock2MDError,
    FileParsingError,
    FingerprintDatasetError,
    LigandPreparationError,
    MDResumeError,
    MappingError,
    ModelDatasetError,
    PreparationError,
    ProteinReadError,
    WriterError,
)
from dock2md.ligand_chemistry_restoration import LigandDetectionError
from dock2md.export_dataset_config import load_export_dataset_config
from dock2md.fingerprint_dataset import (
    build_fingerprints,
    read_interaction_rows,
    read_summary_rows,
)
from dock2md.geometry_quality import quality_within_range
from dock2md.interaction_dataset import (
    InteractionDatasetWriter,
    InteractionRecord,
    ProcessingSummaryRecord,
)
from dock2md.ligand_preparer import (
    load_csv_or_tsv_ligand_library,
    load_mol2_ligand_library,
    load_pdbqt_ligand_source,
    load_smi_ligand_library,
)
from dock2md.md_batch_config import BatchConfigError, load_batch_spec
from dock2md.md_resume import MDRunProvenance
from dock2md.md_run_orchestrator import normalize_charmm_gui_for_gromacs
from dock2md.md_runs_discovery import discover_md_runs
from dock2md.md_workflow_config import (
    MDWorkflowConfig,
    MDWorkflowConfigError,
    load_md_workflow_config,
)
from dock2md.model_dataset import export_model_dataset
from dock2md.model_dataset_template import load_model_dataset_config
from dock2md.models import Atom, DockingPose, Ligand
from dock2md.openmm_backend import OpenMMPreparationBackend
from dock2md.parser import (
    ComplexLigandParser,
    DockingPoseParser,
    LigandParser,
    ProteinParser,
)
from dock2md.publication_provenance import (
    format_dependency_summary_lines,
    write_citation_file,
    write_provenance_markdown,
)
from dock2md.rdkit_utils import RDKitTopologyExtractor
from dock2md.receptor_ligand_extraction import (
    extract_candidate_atoms,
    identify_receptor_bound_ligand,
)
from dock2md.run_manifest import (
    MDStageDetail,
    MDStageDetailV2,
    RunManifest,
    RunProvenanceDetail,
    RunStageDetail,
)
from dock2md.steric_clash import _collect_protein_heavy_atoms, find_steric_clashes
from dock2md.workflow_config import WorkflowConfigError, load_workflow_config
from dock2md.workflow_config.residues import _split_residue_token


_MINI_ASP_PDB = (
    "ATOM      1  N   ASP A 123      20.000  20.000  20.000  1.00  0.00           N  \n"
    "ATOM      2  CA  ASP A 123      21.458  20.000  20.000  1.00  0.00           C  \n"
    "ATOM      3  C   ASP A 123      22.009  21.420  20.000  1.00  0.00           C  \n"
    "ATOM      4  O   ASP A 123      21.251  22.390  20.000  1.00  0.00           O  \n"
    "END\n"
)


def _write_two_compound_interactions(root: Path, *, dist_d_a: str = "2.9", multi_pose: bool = False) -> tuple[Path, Path]:
    ic_fields = [
        "identifier", "pose", "interaction_type", "protein_chain", "protein_resname",
        "protein_resnum", "distance", "angle", "details",
        "docking_engine", "score_name", "score_value", "score_direction", "score_units",
        "chemistry_basis", "ligand_source",
    ]
    sum_fields = [
        "identifier", "pose", "status", "interaction_count", "heavy_atom_count",
        "docking_engine", "score_name", "score_value", "score_direction", "score_units",
        "chemistry_basis", "ligand_source",
    ]
    ic_path = root / "interactions.csv"
    sum_path = root / "interactions.summary.csv"
    with ic_path.open("w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=ic_fields)
        wr.writeheader()
        wr.writerow({
            "identifier": "Mol:1", "pose": "1", "interaction_type": "hydrogen_bond",
            "protein_chain": "A", "protein_resname": "ASP", "protein_resnum": "123",
            "distance": "2.1", "angle": "155.0", "details": f"dist_d_a={dist_d_a}",
            "docking_engine": "vina", "score_name": "vina_affinity", "score_value": "-8.5",
            "score_direction": "lower_is_better", "score_units": "kcal/mol",
            "chemistry_basis": "reference_chemistry", "ligand_source": "sdf",
        })
        if multi_pose:
            for pose, sc in (("2", "-7.0"), ("3", "-8.0")):
                wr.writerow({
                    "identifier": "CMPD_MULTI", "pose": pose, "interaction_type": "hydrophobic",
                    "protein_chain": "A", "protein_resname": "PHE", "protein_resnum": "200",
                    "distance": "3.6", "angle": "", "details": "",
                    "docking_engine": "vina", "score_name": "vina_affinity", "score_value": sc,
                    "score_direction": "lower_is_better", "score_units": "kcal/mol",
                    "chemistry_basis": "reference_chemistry", "ligand_source": "sdf",
                })
    with sum_path.open("w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=sum_fields)
        wr.writeheader()
        wr.writerow({
            "identifier": "Mol:1", "pose": "1", "status": "ok", "interaction_count": "1", "heavy_atom_count": "7",
            "docking_engine": "vina", "score_name": "vina_affinity", "score_value": "-8.5",
            "score_direction": "lower_is_better", "score_units": "kcal/mol",
            "chemistry_basis": "reference_chemistry", "ligand_source": "sdf",
        })
        if multi_pose:
            for pose, sc in (("2", "-7.0"), ("3", "-8.0")):
                wr.writerow({
                    "identifier": "CMPD_MULTI", "pose": pose, "status": "ok", "interaction_count": "1", "heavy_atom_count": "7",
                    "docking_engine": "vina", "score_name": "vina_affinity", "score_value": sc,
                    "score_direction": "lower_is_better", "score_units": "kcal/mol",
                    "chemistry_basis": "reference_chemistry", "ligand_source": "sdf",
                })
    return ic_path, sum_path


# ---------------------------------------------------------------------------
# Wave A: C1-01 .. C3-03
# ---------------------------------------------------------------------------


def test_c1_01_atom_mapper_and_ligand_comparator_reject_wrong_connectivity():
    mol = Chem.AddHs(Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O"))
    assert AllChem.EmbedMolecule(mol, randomSeed=7) == 0
    mol_no_h = Chem.RemoveHs(mol)
    conf = mol_no_h.GetConformer()

    ref_atoms: list[Atom] = []
    for idx, rdatom in enumerate(mol_no_h.GetAtoms()):
        p = conf.GetAtomPosition(idx)
        sym = rdatom.GetSymbol()
        ref_atoms.append(Atom(
            index=idx + 1, name=f"X{idx+1}", element=sym,
            residue_name="LIG", residue_index=1, chain_id="L",
            x=float(p.x), y=float(p.y), z=float(p.z),
        ))

    # Swap atom names across non-adjacent heavy atoms (first and middle atom of same element).
    c_indices = [i for i, a in enumerate(ref_atoms) if a.element == "C"]
    i_a, i_b = c_indices[0], c_indices[-1]
    swapped_atoms = [
        Atom(
            index=a.index,
            name=(ref_atoms[i_b].name if i == i_a else ref_atoms[i_a].name if i == i_b else a.name),
            element=a.element, residue_name=a.residue_name, residue_index=a.residue_index,
            chain_id=a.chain_id, x=a.x, y=a.y, z=a.z,
        )
        for i, a in enumerate(ref_atoms)
    ]

    cmp_res = LigandComparator.compare(ref_atoms, swapped_atoms)
    assert cmp_res.method == "connectivity"
    assert cmp_res.rmsd == pytest.approx(0.0, abs=1e-4)

    bonds = RDKitTopologyExtractor.extract_bonds(mol_no_h)
    lig = Ligand(
        filename="aspirin.sdf", name="aspirin", rdkit_mol=mol_no_h,
        atoms=ref_atoms, bonds=bonds,
        heavy_atom_count=len(ref_atoms), total_atom_count=len(ref_atoms),
    )

    # Identical coordinates with swapped names -> AtomMapper ignores broken name bijection and maps geometrically.
    pose_same_geom = DockingPose(pose_number=1, atoms=swapped_atoms, filename="pose.pdbqt")
    mapped = AtomMapper(lig, pose_same_geom).map_with_status()
    assert len(mapped.mappings) == len(ref_atoms)
    max_disp = max(
        abs(m.reference_atom.x - m.docking_atom.x)
        + abs(m.reference_atom.y - m.docking_atom.y)
        + abs(m.reference_atom.z - m.docking_atom.z)
        for m in mapped.mappings
    )
    assert max_disp < 1e-4

    # Non-physical stretched bond with matching names -> must be refused (AtomMismatchError).
    broken_atoms = [
        Atom(
            index=a.index, name=a.name, element=a.element,
            residue_name=a.residue_name, residue_index=a.residue_index,
            chain_id=a.chain_id, x=a.x + (15.0 if i == 0 else 0.0), y=a.y, z=a.z,
        )
        for i, a in enumerate(ref_atoms)
    ]
    pose_broken = DockingPose(pose_number=1, atoms=broken_atoms, filename="broken.pdbqt")
    with pytest.raises(MappingError):
        AtomMapper(lig, pose_broken).map()

    # Edge-count mismatch with physically plausible stretched covalent bond keeps name match.
    c2_ref = [
        Atom(index=1, name="C1", element="C", residue_name="LIG", residue_index=1, chain_id="L", x=0.0, y=0.0, z=0.0),
        Atom(index=2, name="C2", element="C", residue_name="LIG", residue_index=1, chain_id="L", x=1.52, y=0.0, z=0.0),
    ]
    c2_stretched = [
        Atom(index=1, name="C1", element="C", residue_name="LIG", residue_index=1, chain_id="L", x=0.0, y=0.0, z=0.0),
        Atom(index=2, name="C2", element="C", residue_name="LIG", residue_index=1, chain_id="L", x=2.05, y=0.0, z=0.0),
    ]
    stretched_cmp = LigandComparator.compare(c2_ref, c2_stretched)
    assert stretched_cmp.method == "name"


def test_c1_02_flat_2d_and_multifragment_mol2_refused_preserving_dd479(tmp_path):
    flat_mol2 = tmp_path / "flat.mol2"
    flat_mol2.write_text(
        "@<TRIPOS>MOLECULE\nFLAT\n 3 2 0 0 0\nSMALL\nNO_CHARGES\n\n"
        "@<TRIPOS>ATOM\n"
        "  1 C1  0.0000 0.0000 0.0000 C.3 1 LIG 0.0000\n"
        "  2 C2  1.5200 0.0000 0.0000 C.3 1 LIG 0.0000\n"
        "  3 O1  2.1000 1.2000 0.0000 O.3 1 LIG 0.0000\n"
        "@<TRIPOS>BOND\n  1 1 2 1\n  2 2 3 1\n",
        encoding="utf-8",
    )
    two_frag_mol2 = tmp_path / "two_frag.mol2"
    two_frag_mol2.write_text(
        "@<TRIPOS>MOLECULE\nTWOFRAG\n 3 1 0 0 0\nSMALL\nNO_CHARGES\n\n"
        "@<TRIPOS>ATOM\n"
        "  1 C1  0.0000 0.0000 0.5000 C.3 1 LIG 0.0000\n"
        "  2 C2  1.5200 0.0000 1.2000 C.3 1 LIG 0.0000\n"
        "  3 O1  5.1000 1.2000 2.3000 O.3 1 LIG 0.0000\n"
        "@<TRIPOS>BOND\n  1 1 2 1\n",
        encoding="utf-8",
    )
    # DD-479 contract preserved on LigandParser.
    assert LigandParser().parse(flat_mol2).rdkit_mol is None

    pose = tmp_path / "pose.pdbqt"
    pose.write_text(
        "MODEL 1\nREMARK VINA RESULT:   -4.0      0.000      0.000\n"
        "HETATM    1  C1  LIG L   1       0.000   0.000   0.000  1.00  0.00     0.000 C \n"
        "HETATM    2  C2  LIG L   1       1.520   0.000   0.000  1.00  0.00     0.000 C \n"
        "HETATM    3  O1  LIG L   1       2.100   1.200   0.000  1.00  0.00     0.000 OA\n"
        "ENDMDL\n",
        encoding="utf-8",
    )
    with pytest.raises(LigandDetectionError):
        reconstruct_ligand_from_pose(pose, flat_mol2)
    with pytest.raises(LigandDetectionError):
        reconstruct_ligand_from_pose(pose, two_frag_mol2)

    rec = tmp_path / "rec.pdb"
    rec.write_text(_MINI_ASP_PDB, encoding="utf-8")
    with pytest.raises(LigandDetectionError):
        BuildEngine(BuildConfig(
            receptor=rec, docking=pose, ligand=flat_mol2,
            output_directory=tmp_path / "out", mode=BuildMode.MD, engine="vina", quiet=True,
        )).run()


def test_c1_03_selenol_xh_geometry_accepted_and_overstretched_refused():
    mol = Chem.AddHs(Chem.MolFromSmiles("CC[SeH]"))
    assert AllChem.EmbedMolecule(mol, randomSeed=11) == 0
    AllChem.UFFOptimizeMolecule(mol)
    verify_hydrogen_geometry(mol)

    conf = mol.GetConformer()
    se_idx = next(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 34)
    h_idx = next(nb.GetIdx() for nb in mol.GetAtomWithIdx(se_idx).GetNeighbors() if nb.GetAtomicNum() == 1)
    p_se = conf.GetAtomPosition(se_idx)
    conf.SetAtomPosition(h_idx, (p_se.x + 2.25, p_se.y, p_se.z))
    with pytest.raises(CoordinateTransferError):
        verify_hydrogen_geometry(mol)


def test_c2_01_utf8_bom_receptor_and_pose_preserved(tmp_path):
    rec_bom = tmp_path / "rec_bom.pdb"
    rec_bom.write_text("\ufeff" + _MINI_ASP_PDB, encoding="utf-8")
    parsed_rec = ProteinParser().parse(rec_bom)
    assert len(parsed_rec.atoms) == 4
    assert parsed_rec.atoms[0].name.strip() == "N"

    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    assert AllChem.EmbedMolecule(mol, randomSeed=1) == 0
    ref_sdf = tmp_path / "ethanol.sdf"
    with Chem.SDWriter(str(ref_sdf)) as wr:
        wr.write(mol)

    conf = mol.GetConformer()

    def _pose_block(num: int, shift: float, bom: bool = False) -> str:
        prefix = "\ufeff" if bom else ""
        lines = [f"{prefix}MODEL {num}", f"REMARK VINA RESULT:   {-5.0 - num:.1f}      0.000      0.000"]
        for i in range(3):
            atom = mol.GetAtomWithIdx(i)
            p = conf.GetAtomPosition(i)
            ad = "OA" if atom.GetSymbol() == "O" else "C "
            lines.append(
                f"HETATM{i+1:5d} {atom.GetSymbol()}{i+1:<3d} LIG L   1    "
                f"{p.x+shift:8.3f}{p.y+shift:8.3f}{p.z+shift:8.3f}  1.00  0.00     0.000 {ad}"
            )
        lines.append("ENDMDL")
        return "\n".join(lines)

    pose_bom = tmp_path / "poses_bom.pdbqt"
    pose_bom.write_text(_pose_block(1, 0.0, bom=True) + "\n" + _pose_block(2, 90.0, bom=False) + "\n", encoding="utf-8")
    reconstructed = reconstruct_ligand_from_pose(pose_bom, ref_sdf, pose=2)
    x0 = reconstructed.GetConformer().GetAtomPosition(0).x
    assert x0 > 80.0


def test_c2_02_multimodel_receptor_refused_and_implicit_h_md_completed(tmp_path):
    multi_pdb = tmp_path / "multi_rec.pdb"
    multi_pdb.write_text("MODEL        1\n" + _MINI_ASP_PDB + "ENDMDL\nMODEL        2\n" + _MINI_ASP_PDB + "ENDMDL\n", encoding="utf-8")
    with pytest.raises(FileParsingError) as exc_info:
        ProteinParser().parse(multi_pdb)
    assert isinstance(exc_info.value.__cause__, ProteinReadError)

    mol_heavy = Chem.MolFromSmiles("CCCO")
    assert AllChem.EmbedMolecule(mol_heavy, randomSeed=5) == 0
    ref_sdf = tmp_path / "propanol_heavy_only.sdf"
    with Chem.SDWriter(str(ref_sdf)) as wr:
        wr.write(mol_heavy)

    conf = mol_heavy.GetConformer()
    pq_lines = ["MODEL 1", "REMARK VINA RESULT:   -4.5      0.000      0.000"]
    for i, atom in enumerate(mol_heavy.GetAtoms()):
        p = conf.GetAtomPosition(i)
        ad = "OA" if atom.GetSymbol() == "O" else "C "
        pq_lines.append(
            f"HETATM{i+1:5d} {atom.GetSymbol()}{i+1:<3d} LIG L   1    "
            f"{p.x+20.0:8.3f}{p.y+20.0:8.3f}{p.z+20.0:8.3f}  1.00  0.00     0.000 {ad}"
        )
    pq_lines.append("ENDMDL\n")
    pose_pq = tmp_path / "pose.pdbqt"
    pose_pq.write_text("\n".join(pq_lines), encoding="utf-8")
    rec = tmp_path / "rec.pdb"
    rec.write_text(_MINI_ASP_PDB, encoding="utf-8")

    results = BuildEngine(BuildConfig(
        receptor=rec, docking=pose_pq, ligand=ref_sdf,
        output_directory=tmp_path / "md_out", mode=BuildMode.MD, engine="vina", quiet=True, validate=True,
    )).run()
    parsed_lig = ComplexLigandParser().parse(results[0].output_file)
    h_count = sum(1 for a in parsed_lig if a.element.strip().upper() == "H")
    assert h_count == 8


def test_c2_03_blank_elem_deuterium_heavy_count_and_unnumbered_model(tmp_path):
    lig_ca = tmp_path / "lig_ca.pdb"
    lig_ca.write_text(
        "ATOM      1  N   ALA A   1      10.000  10.000  10.000  1.00  0.00            \n"
        "HETATM    2  CA  LIG L   1      20.000  20.000  20.000  1.00  0.00            \n"
        "END\n",
        encoding="utf-8",
    )
    ion_ca = tmp_path / "ion_ca.pdb"
    ion_ca.write_text(
        "ATOM      1  N   ALA A   1      10.000  10.000  10.000  1.00  0.00            \n"
        "HETATM    2 CA   CAL M   1      30.000  30.000  30.000  1.00  0.00            \n"
        "END\n",
        encoding="utf-8",
    )
    assert [a.element for a in ComplexLigandParser().parse(lig_ca)] == ["C"]
    assert [a.element for a in ComplexLigandParser().parse(ion_ca)] == ["Ca"]
    cand_lig, _ = identify_receptor_bound_ligand(lig_ca)
    assert [a.element for a in extract_candidate_atoms(lig_ca, cand_lig)] == ["C"]
    cand_ion, _ = identify_receptor_bound_ligand(ion_ca)
    assert [a.element for a in extract_candidate_atoms(ion_ca, cand_ion)] == ["Ca"]

    d_mol2 = tmp_path / "deut.mol2"
    d_mol2.write_text(
        "@<TRIPOS>MOLECULE\nDEUT\n 3 2 0 0 0\nSMALL\nNO_CHARGES\n\n"
        "@<TRIPOS>ATOM\n"
        "  1 C1  0.0000 0.0000 0.0000 C.3 1 LIG 0.0000\n"
        "  2 O1  1.4300 0.0000 0.0000 O.3 1 LIG 0.0000\n"
        "  3 D1  1.9000 0.8000 0.0000 H   1 LIG 0.0000\n"
        "@<TRIPOS>BOND\n  1 1 2 1\n  2 2 3 1\n",
        encoding="utf-8",
    )
    parsed_deut = LigandParser().parse(d_mol2)
    assert parsed_deut.heavy_atom_count == 2
    heavy = AtomMapper._heavy_atoms([
        Atom(index=1, name="C1", element="C", residue_name="LIG", residue_index=1, chain_id="L", x=0.0, y=0.0, z=0.0),
        Atom(index=2, name="D1", element="D", residue_name="LIG", residue_index=1, chain_id="L", x=1.0, y=0.0, z=0.0),
        Atom(index=3, name="T1", element="T", residue_name="LIG", residue_index=1, chain_id="L", x=2.0, y=0.0, z=0.0),
    ])
    assert [a.element for a in heavy] == ["C"]

    unnumbered = tmp_path / "unnumbered.pdbqt"
    unnumbered.write_text(
        "MODEL\nREMARK VINA RESULT:   -4.0      0.000      0.000\n"
        "HETATM    1  C1  LIG L   1       0.000   0.000   0.000  1.00  0.00     0.000 C \n"
        "ENDMDL\n",
        encoding="utf-8",
    )
    pose = DockingPoseParser().parse(unnumbered)
    assert pose.pose_number == 1 and len(pose.atoms) == 1


def test_c3_01_bom_and_whitespace_trimmed_ligand_csv(tmp_path):
    csv1 = tmp_path / "bom_id.csv"
    csv1.write_text("\ufeffid,smiles\nCHEMBL25,CC(=O)Oc1ccccc1C(=O)O\nCHEMBL123,CCO\n", encoding="utf-8")
    csv2 = tmp_path / "bom_smi.csv"
    csv2.write_text("\ufeffsmiles,id\nCCO,CHEMBL123\n", encoding="utf-8")
    csv3 = tmp_path / "ws.csv"
    csv3.write_text(" id , smiles \nCHEMBL123,CCO\n", encoding="utf-8")

    cands1 = load_csv_or_tsv_ligand_library(csv1)
    assert [c.identifier for c in cands1] == ["CHEMBL25", "CHEMBL123"]
    assert [c.identifier for c in load_csv_or_tsv_ligand_library(csv2)] == ["CHEMBL123"]
    assert [c.identifier for c in load_csv_or_tsv_ligand_library(csv3)] == ["CHEMBL123"]


def test_c3_02_mol2_bom_and_trailing_space_records_not_dropped(tmp_path):
    rec = (
        "@<TRIPOS>MOLECULE\n{name}\n 3 2 0 0 0\nSMALL\nNO_CHARGES\n\n"
        "@<TRIPOS>ATOM\n"
        "  1 C1  0.0000 0.0000 0.0000 C.3 1 LIG 0.0000\n"
        "  2 C2  1.5200 0.0000 0.0000 C.3 1 LIG 0.0000\n"
        "  3 O1  2.1000 1.2000 0.0000 O.3 1 LIG 0.0000\n"
        "@<TRIPOS>BOND\n  1 1 2 1\n  2 2 3 1\n"
    )
    two_mol2 = tmp_path / "two.mol2"
    two_mol2.write_text(
        "\ufeff" + rec.format(name="MOL_ONE") + "\n" + rec.replace("@<TRIPOS>MOLECULE", "@<TRIPOS>MOLECULE   ").format(name="MOL_TWO"),
        encoding="utf-8",
    )
    one_mol2 = tmp_path / "one.mol2"
    one_mol2.write_text(
        "\ufeff" + rec.replace("@<TRIPOS>MOLECULE", "@<TRIPOS>MOLECULE   ").format(name="MOL_ONE"),
        encoding="utf-8",
    )
    assert [c.identifier for c in load_mol2_ligand_library(two_mol2)] == ["MOL_ONE", "MOL_TWO"]
    assert [c.identifier for c in load_mol2_ligand_library(one_mol2)] == ["MOL_ONE"]

    bom_smi = tmp_path / "bom.smi"
    bom_smi.write_text("\ufeffCCO ethanol\n", encoding="utf-8")
    smi_cands = load_smi_ligand_library(bom_smi)
    assert [(c.identifier, c.smiles) for c in smi_cands] == [("ethanol", "CCO")]


def test_c3_03_malformed_pdbqt_raises_typed_error_not_traceback(tmp_path, monkeypatch, capsys):
    fcfg = tmp_path / "filter.yaml"
    fcfg.write_text("meta:\n  version: 1\nphysicochemical:\n  enabled: true\n  molecular_weight:\n    max: 1000\n", encoding="utf-8")
    for name, body in (
        ("empty", ""),
        ("bad_float", "ATOM      1  C1  LIG L   1       X.XXX   0.000   0.000  1.00  0.00     0.000 C \n"),
        ("short_atom", "ATOM  1\n"),
    ):
        pq = tmp_path / f"{name}.pdbqt"
        pq.write_text(body, encoding="utf-8")
        with pytest.raises(LigandPreparationError):
            load_pdbqt_ligand_source(pq)
        monkeypatch.setattr(sys, "argv", ["dock2md", "filter", "--ligands", str(pq), "--filter-config", str(fcfg), "-o", str(tmp_path / f"o_{name}.csv")])
        rc = cli_main()
        err = capsys.readouterr().err
        assert rc == 1
        assert "DOCK2MD_OUTCOME: typed_error LigandPreparationError" in err


# ---------------------------------------------------------------------------
# Wave B: C4-01 .. C6-03
# ---------------------------------------------------------------------------


def test_c4_01_dataset_stem_nan_rejection_and_single_representative(tmp_path):
    # Subcase 4a: quality_within_range rejects NaN.
    with pytest.raises(ValueError, match="Non-finite"):
        quality_within_range("hydrogen_bond", float("nan"))

    # Subcase 4b: dist_d_a=nan raises typed FingerprintDatasetError (never writes "nan").
    ic_nan, sum_nan = _write_two_compound_interactions(tmp_path, dist_d_a="nan")
    with pytest.raises(FingerprintDatasetError):
        build_fingerprints(read_interaction_rows(ic_nan), read_summary_rows(sum_nan))
    with pytest.raises(FingerprintDatasetError):
        export_model_dataset(ic_nan, tmp_path / "out_nan_dist")

    # Subcase 1, 2, 3: non-finite pchembl_value refused; sanitized SDF resolved; single representative=1.
    w = tmp_path / "clean"
    w.mkdir()
    ic_path, _ = _write_two_compound_interactions(w, dist_d_a="2.9", multi_pose=True)
    lig_dir = w / "ligands"
    lig_dir.mkdir()
    phenol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1O"))
    assert AllChem.EmbedMolecule(phenol, randomSeed=1) == 0
    with Chem.SDWriter(str(lig_dir / "Mol_1__00000.sdf")) as wr:
        wr.write(phenol)
    with Chem.SDWriter(str(lig_dir / "CHEMBL1__salt.sdf")) as wr:
        wr.write(phenol)
    other_sdf = Chem.Mol(phenol)
    other_sdf.SetProp("_Name", "OTHER_ID")
    with Chem.SDWriter(str(lig_dir / "MOL_A__1.sdf")) as wr:
        wr.write(other_sdf)

    bad_act = w / "actives_nan.csv"
    bad_act.write_text("identifier,pchembl_value\nCMPD_MULTI,6.50\nCMPD_MULTI,NaN\n", encoding="utf-8")
    with pytest.raises(ModelDatasetError, match="finite number"):
        export_model_dataset(ic_path, w / "out_bad_pchembl", actives=bad_act)

    # Non-collision `__` suffix and mismatched SDF title must not attribute wrong SMILES.
    with ic_path.open("a", newline="", encoding="utf-8") as fh:
        wr = csv.writer(fh)
        wr.writerow(["CHEMBL1", "1", "hydrophobic", "A", "PHE", "200", "3.6", "", "", "vina", "vina_affinity", "-7.0", "lower_is_better", "kcal/mol", "reference_chemistry", "sdf"])
        wr.writerow(["MOL_A", "1", "hydrophobic", "A", "PHE", "200", "3.6", "", "", "vina", "vina_affinity", "-7.0", "lower_is_better", "kcal/mol", "reference_chemistry", "sdf"])
    sum_path = w / "interactions.summary.csv"
    with sum_path.open("a", newline="", encoding="utf-8") as fh:
        wr = csv.writer(fh)
        wr.writerow(["CHEMBL1", "1", "ok", "1", "7", "vina", "vina_affinity", "-7.0", "lower_is_better", "kcal/mol", "reference_chemistry", "sdf"])
        wr.writerow(["MOL_A", "1", "ok", "1", "7", "vina", "vina_affinity", "-7.0", "lower_is_better", "kcal/mol", "reference_chemistry", "sdf"])

    good_act = w / "actives_ok.csv"
    good_act.write_text("identifier,pchembl_value\nCMPD_MULTI,7.50\n", encoding="utf-8")
    out_ok = w / "out_ok"
    export_model_dataset(ic_path, out_ok, actives=good_act)
    comp_rows = list(csv.DictReader((out_ok / "compounds.csv").open(encoding="utf-8")))
    mol1 = next(r for r in comp_rows if r["identifier"] == "Mol:1")
    assert mol1["canonical_smiles"] != ""
    assert next(r for r in comp_rows if r["identifier"] == "CHEMBL1")["canonical_smiles"] == ""
    assert next(r for r in comp_rows if r["identifier"] == "MOL_A")["canonical_smiles"] == ""
    multi_reps = [r["representative"] for r in comp_rows if r["identifier"] == "CMPD_MULTI"]
    assert multi_reps.count("1") == 1
    assert multi_reps.count("0") == 1


def test_c4_02_md_runs_discovery_sharded_and_sha256_collision(tmp_path):
    pdb_txt = (
        "ATOM      1  N   ALA A   1      20.000  20.000  20.000  1.00  0.00           N\n"
        "HETATM    2  C1  LIG L   1       0.000   0.000   0.000  1.00  0.00           C\n"
        "END\n"
    )
    sha = hashlib.sha256(pdb_txt.encode("utf-8")).hexdigest()

    def _mk_ws(ws: Path, cpath: Path) -> None:
        (ws / "analysis" / "interactions" / "frame_0").mkdir(parents=True, exist_ok=True)
        (ws / "analysis" / "interactions" / "frame_0" / "complex.pdb").write_text(pdb_txt, encoding="utf-8")
        (ws / "analysis" / "retention.csv").write_text("frame_index,time_ps\n0,0.0\n1,1000.0\n", encoding="utf-8")
        (ws / "analysis" / "interaction_occupancy.csv").write_text(
            "residue,interaction_type,frame_count,occupancy_fraction\nA:ALA1,hydrophobic,2,1.0000\n", encoding="utf-8"
        )
        (ws / "run_manifest.json").write_text(json.dumps({
            "dock2md_version": "0.5.0",
            "md_stage": {"input_provenance": {"user_inputs": {"complex": {"path": str(cpath), "sha256": sha}}}},
        }), encoding="utf-8")

    # Sharded complexes/0000/ layout + SHA-256 collision disambiguation via record['path'].
    complexes = tmp_path / "complexes" / "0000"
    complexes.mkdir(parents=True)
    ca = complexes / "VENDOR_A_pose1_complex.pdb"
    cb = complexes / "VENDOR_B_pose1_complex.pdb"
    ca.write_text(pdb_txt, encoding="utf-8", newline="\n")
    cb.write_text(pdb_txt, encoding="utf-8", newline="\n")

    ws_b = tmp_path / "md_runs" / "run_b"
    _mk_ws(ws_b, cb)
    summary_rows = [{"identifier": "VENDOR_A", "pose": "1"}, {"identifier": "VENDOR_B", "pose": "1"}]
    discovered, _warnings = discover_md_runs(tmp_path / "md_runs", tmp_path / "complexes", summary_rows)
    assert len(discovered) == 1
    assert discovered[0].identifier == "VENDOR_B"

    # Truly ambiguous SHA-256 collision without filename match -> ModelDatasetError.
    _mk_ws(ws_b, complexes / "UNMATCHED_NAME_complex.pdb")
    with pytest.raises(ModelDatasetError, match="ambiguous compound identity"):
        discover_md_runs(tmp_path / "md_runs", tmp_path / "complexes", summary_rows)


def test_c4_03_dataset_csv_errors_and_bom_support(tmp_path):
    ic_path, sum_path = _write_two_compound_interactions(tmp_path)

    # Non-numeric distance -> FingerprintDatasetError.
    ic_bad = tmp_path / "bad_ic.csv"
    ic_bad.write_text(ic_path.read_text(encoding="utf-8").replace("2.1", "BAD_FLOAT"), encoding="utf-8")
    with pytest.raises(FingerprintDatasetError):
        build_fingerprints(read_interaction_rows(ic_bad), read_summary_rows(sum_path))

    # Missing frame_index in retention.csv -> ModelDatasetError.
    md_ws = tmp_path / "md_bad"
    (md_ws / "analysis").mkdir(parents=True)
    (md_ws / "analysis" / "retention.csv").write_text("wrong_col\n0\n", encoding="utf-8")
    (md_ws / "analysis" / "interaction_occupancy.csv").write_text("residue,interaction_type,frame_count,occupancy_fraction\n", encoding="utf-8")
    runs_csv = tmp_path / "runs.csv"
    runs_csv.write_text(f"\ufeffidentifier,pose,workspace\nMol:1,1,{md_ws}\n", encoding="utf-8")
    with pytest.raises(ModelDatasetError):
        export_model_dataset(ic_path, tmp_path / "ds_bad_ret", md_runs=runs_csv)

    # BOM feature schema succeeds.
    schema_bom = tmp_path / "schema_bom.csv"
    schema_bom.write_text("\ufefffeature_key,order_index\nA:ASP123:hydrogen_bond,0\n", encoding="utf-8")
    res = export_model_dataset(ic_path, tmp_path / "ds_bom_schema", feature_schema_input=schema_bom)
    assert res.output_directory.is_dir()

    # md_occupancy_join refuses non-finite time_ps, occupancy_fraction, and negative frame_count.
    for tag, ret_text, occ_text in (
        ("nan_time", "frame_index,time_ps\n0,nan\n", "residue,interaction_type,frame_count,occupancy_fraction\n"),
        ("nan_occ", "frame_index,time_ps\n0,0.0\n", "residue,interaction_type,frame_count,occupancy_fraction\nA:ASP123,hydrogen_bond,1,nan\n"),
        ("neg_count", "frame_index,time_ps\n0,0.0\n", "residue,interaction_type,frame_count,occupancy_fraction\nA:ASP123,hydrogen_bond,-1,0.0\n"),
    ):
        ws_bad = tmp_path / f"occ_{tag}"
        (ws_bad / "analysis" / "interactions" / "frame_0").mkdir(parents=True)
        (ws_bad / "analysis" / "interactions" / "frame_0" / "complex.pdb").write_text(_MINI_ASP_PDB, encoding="utf-8")
        (ws_bad / "analysis" / "retention.csv").write_text(ret_text, encoding="utf-8")
        (ws_bad / "analysis" / "interaction_occupancy.csv").write_text(occ_text, encoding="utf-8")
        bad_runs_csv = tmp_path / f"runs_{tag}.csv"
        bad_runs_csv.write_text(f"identifier,pose,workspace\nMol:1,1,{ws_bad}\n", encoding="utf-8")
        with pytest.raises(ModelDatasetError):
            export_model_dataset(ic_path, tmp_path / f"ds_{tag}", md_runs=bad_runs_csv)


def test_c5_01_box_modes_run_manifest_false_and_lowercase_residues(tmp_path):
    rec = tmp_path / "rec.pdb"
    rec.write_text(_MINI_ASP_PDB, encoding="utf-8")
    lig = tmp_path / "lig.smi"
    lig.write_text("CCO ethanol\n", encoding="utf-8")

    # Reject autobox_ligand + size, center + padding, and invalid bool autobox_receptor.
    for bad_box in (
        f"autobox_ligand: {rec}\n    size: [10, 10, 10]",
        "center: [0, 0, 0]\n    size: [10, 10, 10]\n    padding: 4.0",
        "autobox_receptor: 'yes'\n    padding: 4.0",
    ):
        cfg_file = tmp_path / "bad_box.yaml"
        cfg_file.write_text(
            f"receptor: {rec}\nligands: {lig}\noutput:\n  interactions_csv: {tmp_path}/o.csv\n"
            f"docking:\n  box:\n    {bad_box}\n",
            encoding="utf-8",
        )
        with pytest.raises(WorkflowConfigError):
            load_workflow_config(cfg_file)

    # output.run_manifest: false disables manifest generation (`run_manifest is None` after __post_init__).
    no_man = tmp_path / "no_man.yaml"
    no_man.write_text(
        f"receptor: {rec}\nligands: {lig}\noutput:\n  interactions_csv: {tmp_path}/o.csv\n  run_manifest: false\n"
        "docking:\n  box:\n    center: [0, 0, 0]\n    size: [10, 10, 10]\n",
        encoding="utf-8",
    )
    assert load_workflow_config(no_man).run_config.run_manifest is None

    # Lowercase residue selector preserves case-sensitive receptor chain IDs when present and uppercases otherwise.
    from dock2md.workflow_config.residues import _resolve_residue_key

    assert _split_residue_token("a:asp123", "test") == ("a", "ASP", 123)
    assert _resolve_residue_key("a:asp123", {("ASP", 123): {"a"}}, "test") == "a:ASP123"
    assert _resolve_residue_key("a:asp123", {("ASP", 123): {"A"}}, "test") == "A:ASP123"
    assert _resolve_residue_key("a:asp123", {}, "test") == "A:ASP123"

    # Shipped workflow_standard.yaml remains valid with overrides.
    std_template = Path(__file__).resolve().parents[2] / "templates" / "workflow_standard.yaml"
    if std_template.is_file():
        loaded_std = load_workflow_config(
            std_template,
            cli_overrides={
                "receptor": rec,
                "ligands": lig,
                "csv_output": tmp_path / "std_out.csv",
            },
        )
        assert loaded_std.run_config.box_center == (0.0, 0.0, 0.0)


def test_c5_02_unvalidated_engine_knobs_refused_and_gnina_cnn_none(tmp_path):
    rec = tmp_path / "rec.pdb"
    rec.write_text(_MINI_ASP_PDB, encoding="utf-8")
    lig = tmp_path / "lig.smi"
    lig.write_text("CCO ethanol\n", encoding="utf-8")

    for bad_knob in (
        "engine: vina\n  exhaustiveness: 0",
        "engine: vina\n  exhaustiveness: true",
        "engine: vina\n  num_modes: 0",
        "engine: autodock4\n  ga_run: 0",
        "engine: autodock4\n  ga_num_evals: 0",
        "engine: rdock\n  n_runs: 0",
        "engine: gnina\n  cnn_scoring: bogus",
    ):
        cfg_file = tmp_path / "bad_knob.yaml"
        cfg_file.write_text(
            f"receptor: {rec}\nligands: {lig}\noutput:\n  interactions_csv: {tmp_path}/o.csv\n"
            f"docking:\n  {bad_knob}\n  box:\n    center: [0, 0, 0]\n    size: [10, 10, 10]\n",
            encoding="utf-8",
        )
        with pytest.raises(WorkflowConfigError):
            load_workflow_config(cfg_file)

    for valid_cnn in ("none", "metrorescore", "metrorefine"):
        ok_gnina = tmp_path / f"ok_gnina_{valid_cnn}.yaml"
        ok_gnina.write_text(
            f"receptor: {rec}\nligands: {lig}\noutput:\n  interactions_csv: {tmp_path}/o.csv\n"
            f"docking:\n  engine: gnina\n  cnn_scoring: {valid_cnn}\n  box:\n    center: [0, 0, 0]\n    size: [10, 10, 10]\n",
            encoding="utf-8",
        )
        assert load_workflow_config(ok_gnina).run_config.runner_kwargs["cnn_scoring"] == valid_cnn


def test_c5_03_non_string_paths_and_non_mapping_interactions_typed_refusal(tmp_path):
    rec = tmp_path / "rec.pdb"
    rec.write_text(_MINI_ASP_PDB, encoding="utf-8")
    lig = tmp_path / "lig.smi"
    lig.write_text("CCO ethanol\n", encoding="utf-8")
    box = "docking:\n  box:\n    center: [0, 0, 0]\n    size: [10, 10, 10]\n"

    bad_configs = [
        f"receptor: {rec}\nligands: {lig}\noutput:\n  interactions_csv: true\n{box}",
        f"receptor: {rec}\nligands: {lig}\noutput:\n  interactions_csv: {tmp_path}/o.csv\n  final_ranking_csv: true\n{box}",
        f"receptor: {rec}\nligands: {lig}\noutput:\n  interactions_csv: {tmp_path}/o.csv\ndocking:\n  box:\n    autobox_ligand: 12345\n",
        f"receptor: {rec}\nligands: {lig}\nligand_reference: true\noutput:\n  interactions_csv: {tmp_path}/o.csv\n{box}",
        f"receptor: {rec}\nligands: {lig}\nreference_compound:\n  enabled: true\n  interactions_csv: true\noutput:\n  interactions_csv: {tmp_path}/o.csv\n{box}",
        f"receptor: {rec}\nligands: {lig}\ninteractions: 'yes'\ncomplex_generation:\n  poses_per_compound: 2\noutput:\n  interactions_csv: {tmp_path}/o.csv\n{box}",
    ]
    for idx, text in enumerate(bad_configs):
        p = tmp_path / f"bad_{idx}.yaml"
        p.write_text(text, encoding="utf-8")
        with pytest.raises(WorkflowConfigError):
            load_workflow_config(p)


def test_c6_01_eligibility_without_ranking_and_summary_before_coords_desync(tmp_path):
    rec = tmp_path / "rec.pdb"
    rec.write_text(_MINI_ASP_PDB, encoding="utf-8")
    lig = tmp_path / "lig.smi"
    lig.write_text("CCO ethanol\n", encoding="utf-8")

    # 1a: dock-only rejects eligibility even without ranking section.
    wf_dock = tmp_path / "dock_elig.yaml"
    wf_dock.write_text(
        f"meta:\n  schema_version: 2\nreceptor: {rec}\nligands: {lig}\noutput:\n  interactions_csv: {tmp_path}/o.csv\n"
        "docking:\n  box:\n    center: [20, 20, 20]\n    size: [16, 16, 16]\n"
        "binding_requirements:\n  enabled: true\n  mode: filter\n  essential_residues:\n    - residue: A:ASP123\n      interaction: pi_stacking\n",
        encoding="utf-8",
    )
    with pytest.raises(WorkflowConfigError, match="dock-only"):
        load_workflow_config(wf_dock, cli_overrides={"dock_only": True})

    # 1b: Coordinator / pipeline evaluates eligibility_expression when ranking_active=False.
    from dock2md.ligand_preparer import LigandCandidate
    from dock2md.models import DockingScore, ScoreDirection
    from dock2md.run_engine import pipeline as pipe_mod

    wf_cfg = load_workflow_config(wf_dock)
    pq_pose = tmp_path / "ethanol_pose.pdbqt"
    pq_pose.write_text(
        "MODEL 1\nREMARK VINA RESULT:   -4.0      0.000      0.000\n"
        "HETATM    1  C1  LIG L   1      20.000  20.000  20.000  1.00  0.00     0.000 C \nENDMDL\n",
        encoding="utf-8",
    )
    score = DockingScore(engine="vina", name="vina_affinity", value=-4.0, direction=ScoreDirection.LOWER_IS_BETTER, units="kcal/mol")
    raw_rec = SimpleNamespace(pose=1, score=score, model_number=1, raw_scores={"vina_affinity": -4.0})

    class _StubAdapter:
        def scan_scores(self, _units):
            return [raw_rec], []

    class _StubRunner:
        def execute(self, *_a, **_k):
            return pq_pose

    cand_ws = tmp_path / "cand_ws"
    cand_ws.mkdir()
    sdf_ref = tmp_path / "ethanol.sdf"
    sdf_ref.write_text("stub", encoding="utf-8")
    prep = SimpleNamespace(
        workspace=cand_ws,
        failure=None,
        prepared=SimpleNamespace(write_sdf=lambda p: p),
        native_ligand_path=pq_pose,
    )
    cand = LigandCandidate(identifier="ethanol", id_source="smiles", original_format="smi", smiles="CCO")
    fake_complex = SimpleNamespace(ligand=SimpleNamespace(heavy_atom_count=3))
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(pipe_mod, "assess_docking_reliability", lambda *_a, **_k: None)
        mp.setattr(
            pipe_mod,
            "_analyze_pose_cohort",
            lambda **_k: SimpleNamespace(
                failure_stage=None,
                representative_complex=fake_complex,
                representative_records=[],
                all_records=[],
            ),
        )
        res = pipe_mod._execute_candidate_pipeline(
            candidate_index=0,
            candidate=cand,
            receptor=rec,
            box=SimpleNamespace(center=(20.0, 20.0, 20.0), size=(16.0, 16.0, 16.0)),
            ligand_preparer=None,
            runner=_StubRunner(),
            engine_adapter=_StubAdapter(),
            build_engine=SimpleNamespace(config=SimpleNamespace(docking=None, ligand=None)),
            score_threshold=0.0,
            ranking_active=False,
            ranking_primary_metric=None,
            eligibility_expression=wf_cfg.eligibility_expression,
            engine_name="vina",
            gnina_score="cnn_score",
            keep_complexes=None,
            keep_raw_docking_output=None,
            keep_prepared_inputs=None,
            poses_per_compound=1,
            preparation=prep,
        )
    assert res.funnel_deltas.get("ineligible_compound_count") == 1
    assert res.funnel_deltas.get("eligible_compound_count") in (None, 0)
    assert res.ranking_row is not None
    assert res.ranking_row.representative_pose_primary_metric is None
    assert res.ranking_row.interaction_eligibility_pass is False

    # Ranking-free eligibility persists across ranking_state.jsonl resume for accurate funnel recovery.
    rs_path = tmp_path / "elig_only.ranking_state.jsonl"
    with resume_module.RankingStateWriter(rs_path, resume=False) as rsw:
        rsw.append(0, res.ranking_row)
    restored_rs = resume_module.read_ranking_state(rs_path)
    deltas = resume_module.compute_resumed_funnel_deltas({0: {"status": "zero_interactions"}}, restored_rs)
    assert deltas["ineligible_compound_count"] == 1

    # 2: Coordinates row-count desync refused AFTER summary missing-row check.
    ds_dir = tmp_path / "resume_desync"
    ds_dir.mkdir()
    with InteractionDatasetWriter(ds_dir / "interactions.csv") as writer:
        r1 = InteractionRecord(
            identifier="cmpd0", pose=1, docking_engine="vina", score_name="vina_affinity",
            score_value=-3.5, score_direction="lower_is_better", score_units="kcal/mol",
            protein_chain="A", protein_resname="ASP", protein_resnum=123,
            ligand_chain="Z", ligand_resname="LIG", ligand_resnum=1,
            interaction_type="hydrogen_bond", protein_atom_ids="4", ligand_atom_ids="1",
            distance=2.8, angle=150.0, chemistry_basis="reference_chemistry",
            ligand_coords=(20.0, 19.0, 20.0), protein_coords=(21.2, 22.3, 20.0),
        )
        r2 = InteractionRecord(
            identifier="cmpd0", pose=1, docking_engine="vina", score_name="vina_affinity",
            score_value=-3.5, score_direction="lower_is_better", score_units="kcal/mol",
            protein_chain="A", protein_resname="ASP", protein_resnum=123,
            ligand_chain="Z", ligand_resname="LIG", ligand_resnum=1,
            interaction_type="hydrophobic", protein_atom_ids="2", ligand_atom_ids="1",
            distance=3.5, angle=None, chemistry_basis="reference_chemistry",
            ligand_coords=(20.0, 19.5, 20.0), protein_coords=(21.4, 20.0, 20.0),
        )
        writer.write_records([r1, r2])
        writer.write_summary(ProcessingSummaryRecord(
            identifier="cmpd0", pose=1, cid=None, ligand_source="explicit_ligand",
            status="ok", interaction_count=2, chemistry_basis="reference_chemistry",
            heavy_atom_count=3, candidate_index=0, docking_engine="vina",
            score_name="vina_affinity", score_value=-3.5,
            score_direction="lower_is_better", score_units="kcal/mol",
        ))
    coords_path = ds_dir / "interactions.coordinates.csv"
    lines = coords_path.read_text(encoding="utf-8").splitlines(keepends=True)
    coords_path.write_text("".join(lines[:2]), encoding="utf-8")
    with pytest.raises(WriterError, match="mismatched row counts"):
        InteractionDatasetWriter(ds_dir / "interactions.csv", resume=True).__enter__()


def test_c6_02_property_filter_resume_preserves_tuple_list_match(tmp_path):
    rec = tmp_path / "rec.pdb"
    rec.write_text(_MINI_ASP_PDB, encoding="utf-8")
    lig = tmp_path / "lig.smi"
    lig.write_text("CCO cmpd0\n", encoding="utf-8")
    wf = tmp_path / "wf.yaml"
    wf.write_text(
        f"meta:\n  schema_version: 2\nreceptor: {rec}\nligands: {lig}\n"
        f"output:\n  interactions_csv: {tmp_path}/out/interactions.csv\n"
        "docking:\n  box:\n    center: [20, 20, 20]\n    size: [16, 16, 16]\n"
        "property_filter:\n  enabled: true\n  descriptors:\n    molecular_weight:\n      max: 500.0\n",
        encoding="utf-8",
    )
    cfg = load_workflow_config(wf)
    prov_path = tmp_path / "interactions.run_provenance.json"
    resume_module.RunProvenance.capture(cfg.run_config, "0.5.0").write(prov_path)
    loaded = resume_module.RunProvenance.read(prov_path)
    loaded.check_compatible(cfg.run_config, "0.5.0")


def test_c6_03_corrupt_resume_provenance_and_ranking_state_raise_writer_error(tmp_path):
    bad_prov = tmp_path / "interactions.run_provenance.json"
    bad_prov.write_text("{truncated", encoding="utf-8")
    with pytest.raises(WriterError):
        resume_module.RunProvenance.read(bad_prov)

    rs_null = tmp_path / "null.ranking_state.jsonl"
    rs_null.write_text("null\n", encoding="utf-8")
    with pytest.raises(WriterError):
        resume_module.read_ranking_state(rs_null)

    rs_bad_dict = tmp_path / "bad.ranking_state.jsonl"
    bad_row = {k: None for k in resume_module._RANKING_STATE_FIELDNAMES}
    bad_row["candidate_index"] = 0
    bad_row["docking_score"] = {}
    rs_bad_dict.write_text(json.dumps(bad_row) + "\n", encoding="utf-8")
    with pytest.raises(WriterError):
        resume_module.read_ranking_state(rs_bad_dict)


# ---------------------------------------------------------------------------
# Wave C: C7-01 .. C8-03
# ---------------------------------------------------------------------------


def test_c7_01_blank_element_steric_clash_and_corrupt_prepared_json_reuse(tmp_path):
    pdb = tmp_path / "prot_and_ca.pdb"
    pdb.write_text(
        "\ufeffATOM      1  CA  ALA A   1      20.000  20.000  20.000  1.00  0.00            \n"
        "ATOM      2 CA   CA  M   1      50.000  50.000  50.000  1.00  0.00            \n"
        "END\n",
        encoding="utf-8",
    )
    prot_atoms = _collect_protein_heavy_atoms(pdb, is_complex=False, ligand_resname=None)
    assert prot_atoms[0][0] == "C"
    assert prot_atoms[1][0] == "Ca"
    clashes = find_steric_clashes(prot_atoms, [("C", "C1", (20.8, 20.0, 20.0))])
    assert len(clashes) == 1

    # Corrupt / mismatched OpenMM prepared.json & system.* -> return None & clean up, never crash.
    backend = OpenMMPreparationBackend(cutoff_nm=0.9)
    ws = tmp_path / "omm_ws"
    ws.mkdir()
    rec = tmp_path / "rec.pdb"
    rec.write_text(_MINI_ASP_PDB, encoding="utf-8")

    def _write_valid_artifacts() -> None:
        (ws / "system.xml").write_text("<System version='1'/>", encoding="utf-8")
        (ws / "system.pdb").write_text(_MINI_ASP_PDB, encoding="utf-8")
        (ws / "prepared.json").write_text(json.dumps({
            "input_fingerprint": "fp-123",
            "receptor_force_field": "amber14-all.xml",
            "ions_added": {"Na+": 1},
            "gmx_version": "openmm 8.0",
            "resolved_solvation": {"box_type": "cubic"},
            "force_field_family": "AMBER",
            "water_model": "tip3p",
            "net_charge": 0.0,
            "system_xml_sha256": hashlib.sha256((ws / "system.xml").read_bytes()).hexdigest(),
            "system_pdb_sha256": hashlib.sha256((ws / "system.pdb").read_bytes()).hexdigest(),
            "system_xml_bytes": (ws / "system.xml").stat().st_size,
            "system_pdb_bytes": (ws / "system.pdb").stat().st_size,
        }), encoding="utf-8")

    _write_valid_artifacts()
    assert backend._reuse_prepared_system(ws, "fp-123", receptor_path=rec) is not None

    for tamper in ("[]", "{truncated", json.dumps({"input_fingerprint": "fp-123"})):
        _write_valid_artifacts()
        (ws / "prepared.json").write_text(tamper, encoding="utf-8")
        assert backend._reuse_prepared_system(ws, "fp-123", receptor_path=rec) is None
        assert not (ws / "prepared.json").exists()

    _write_valid_artifacts()
    (ws / "system.xml").write_text("", encoding="utf-8")
    assert backend._reuse_prepared_system(ws, "fp-123", receptor_path=rec) is None

    _write_valid_artifacts()
    (ws / "system.xml").write_text("<System version='2'/>", encoding="utf-8")
    assert backend._reuse_prepared_system(ws, "fp-123", receptor_path=rec) is None


def test_c7_02_charmm_gui_pdbqt_resname_stamping_and_mol2_mol_dispatch(tmp_path):
    cg_dir = tmp_path / "cg"
    cg_dir.mkdir()
    (cg_dir / "step1_pdbreader.pdb").write_text(_MINI_ASP_PDB, encoding="utf-8")

    for resname in ("JZ4", "LIG1"):
        rtf = cg_dir / f"{resname.lower()}.rtf"
        rtf.write_text(f"RESI {resname} 0.000\nATOM C1 CG331 0.0\nEND\n", encoding="utf-8")
        prm = cg_dir / f"{resname.lower()}.prm"
        prm.write_text("BONDS\nEND\n", encoding="utf-8")
        pose_pq = tmp_path / f"pose_{resname}.pdbqt"
        pose_pq.write_text(
            "MODEL 1\nHETATM    1  C1  UNL A   1      25.000  20.000  20.000  1.00  0.00     0.000 C \nENDMDL\n",
            encoding="utf-8",
        )
        proj = CharmmGuiProject(
            directory=cg_dir, complex_pdb=pose_pq, ligand_sdf=cg_dir / f"{resname.lower()}.mol2",
            ligand_mol2=cg_dir / f"{resname.lower()}.mol2", ligand_rtf=rtf, ligand_prm=prm,
            cgenff_rtf=cg_dir / "cgenff.rtf", cgenff_prm=cg_dir / "cgenff.prm",
        )
        ws = tmp_path / f"ws_{resname}"
        md_cfg = MDWorkflowConfig(
            engine="gromacs", mode="complex", receptor_path=None, identifier="comp",
            docked_complex_path=None, reference_ligand_path=None,
            chemistry_basis="reference_chemistry", ligand_source="sdf",
            force_field_family="CHARMM", acpype_bin=None, cgenff_str_path=None,
            cgenff_mol2_path=None, cgenff_resname=None, cgenff_ff_dir=None,
            cgenff_charmm2gmx_script=None, cgenff_err_path=None, openff_offxml=None,
            protocol={}, solvation={}, analysis_capabilities=frozenset(),
            workspace=ws, resume=False, gmx_bin=None, nt=None,
            charmm_gui_project=proj, charmm_gui_ligand_resname=resname,
        )
        norm = normalize_charmm_gui_for_gromacs(md_cfg)
        het_lines = [ln for ln in norm.docked_complex_path.read_text(encoding="utf-8").splitlines() if ln.startswith("HETATM")]
        assert len(het_lines) == 1
        assert het_lines[0][17:21].strip() == resname

    # Cofactors/ions (ZN/HEM) before TER must never be stamped by normalize_charmm_gui_for_gromacs.
    from dock2md import md_run_orchestrator as orch_mod

    ws_cof = tmp_path / "ws_cof"
    (ws_cof / "prep").mkdir(parents=True)
    cof_out = ws_cof / "prep" / "complex_with_cofactors.pdb"
    cof_out.write_text(
        _MINI_ASP_PDB.replace("END\n", "")
        + "HETATM    5 ZN    ZN Z   1      35.000  35.000  35.000  1.00  0.00          ZN  \n"
        + "HETATM    6  FE  HEM Z   2      38.000  35.000  35.000  1.00  0.00          FE  \n"
        + "TER\n"
        + "HETATM    7  C1  LIG L   1      25.000  20.000  20.000  1.00  0.00           C  \n"
        + "END\n",
        encoding="utf-8",
    )
    proj_cof = CharmmGuiProject(
        directory=cg_dir, complex_pdb=tmp_path / "pose_JZ4.pdbqt", ligand_sdf=cg_dir / "jz4.mol2",
        ligand_mol2=cg_dir / "jz4.mol2", ligand_rtf=cg_dir / "jz4.rtf", ligand_prm=cg_dir / "jz4.prm",
        cgenff_rtf=cg_dir / "cgenff.rtf", cgenff_prm=cg_dir / "cgenff.prm",
    )
    md_cfg_cof = MDWorkflowConfig(
        engine="gromacs", mode="complex", receptor_path=None, identifier="comp",
        docked_complex_path=None, reference_ligand_path=None,
        chemistry_basis="reference_chemistry", ligand_source="sdf",
        force_field_family="CHARMM", acpype_bin=None, cgenff_str_path=None,
        cgenff_mol2_path=None, cgenff_resname=None, cgenff_ff_dir=None,
        cgenff_charmm2gmx_script=None, cgenff_err_path=None, openff_offxml=None,
        protocol={}, solvation={}, analysis_capabilities=frozenset(),
        workspace=ws_cof, resume=False, gmx_bin=None, nt=None,
        charmm_gui_project=proj_cof, charmm_gui_ligand_resname="JZ4",
    )
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(orch_mod, "BuildEngine", lambda *_a, **_k: SimpleNamespace(run=lambda: [SimpleNamespace(output_file=cof_out)]))
        norm_cof = normalize_charmm_gui_for_gromacs(md_cfg_cof)
    cof_het = [ln for ln in norm_cof.docked_complex_path.read_text(encoding="utf-8").splitlines() if ln.startswith("HETATM")]
    assert [ln[17:21].strip() for ln in cof_het] == ["ZN", "HEM", "JZ4"]

    (cg_dir / "cgenff.rtf").write_text(
        "* Minimal CGenFF RTF\n36 1\nMASS 1 CG331 12.01100 C\nMASS 2 HGA3 1.00800 H\nEND\n",
        encoding="utf-8",
    )
    (cg_dir / "cgenff.prm").write_text(
        "* Minimal CGenFF PRM\nBONDS\nCG331 HGA3 322.0 1.111\nANGLES\nHGA3 CG331 HGA3 35.5 108.40\n"
        "NONBONDED nbxmod 5 atom cdiel fshift vatom vdistance vfswitch -\ncutnb 14.0 ctofnb 12.0 ctonnb 10.0 eps 1.0 e14fac 1.0 wmin 1.5\n"
        "CG331 0.0 -0.0780 2.0500\nHGA3  0.0 -0.0240 1.3400\nEND\n",
        encoding="utf-8",
    )
    (cg_dir / "jz4.rtf").write_text(
        "* JZ4 methane RTF\n36 1\nRESI JZ4 0.000\nGROUP\n"
        "ATOM C1 CG331 -0.360\nATOM H1 HGA3 0.090\nATOM H2 HGA3 0.090\nATOM H3 HGA3 0.090\nATOM H4 HGA3 0.090\n"
        "BOND C1 H1 C1 H2 C1 H3 C1 H4\nEND\n",
        encoding="utf-8",
    )
    (cg_dir / "jz4.prm").write_text("* JZ4 PRM\nBONDS\nANGLES\nDIHEDRALS\nIMPROPERS\nEND\n", encoding="utf-8")

    # OpenMM prepare_charmm preserves UNITY formal charges in .mol2, dispatches .mol, and refuses broken record-1 SDF.
    mol_file = tmp_path / "ethanol.mol"
    mol_et = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    assert AllChem.EmbedMolecule(mol_et, randomSeed=1) == 0
    Chem.MolToMolFile(mol_et, str(mol_file))

    acetate_mol2 = tmp_path / "acetate.mol2"
    acetate_mol2.write_text(
        "@<TRIPOS>MOLECULE\nACE\n 4 3 0 0 0\nSMALL\nUSER_CHARGES\n\n"
        "@<TRIPOS>ATOM\n"
        "      1 C1          0.0000    0.0000    0.0000 C.3       1 ACE       0.0000\n"
        "      2 C2          1.5000    0.0000    0.0000 C.2       1 ACE       0.0000\n"
        "      3 O1          2.1000    1.1000    0.0000 O.co2     1 ACE       0.0000\n"
        "      4 O2          2.1000   -1.1000    0.0000 O.co2     1 ACE       0.0000\n"
        "@<TRIPOS>BOND\n     1    1    2 1\n     2    2    3 ar\n     3    2    4 ar\n"
        "@<TRIPOS>UNITY_ATOM_ATTR\n4 1\ncharge -1\n",
        encoding="utf-8",
    )
    bad_first_sdf = tmp_path / "bad_first.sdf"
    bad_first_sdf.write_text(
        "BAD\n  junk\n\n  0  0  0  0  0  0  0  0  0  0999 V2000\nBROKEN_LINE\nM  END\n$$$$\n"
        + Chem.MolToMolBlock(mol_et) + "$$$$\n",
        encoding="utf-8",
    )
    cpx_pdb = tmp_path / "cpx_jz4.pdb"
    cpx_pdb.write_text(
        "ATOM      1  N   ASP A 123      20.000  20.000  20.000  1.00  0.00           N  \n"
        "HETATM    2  C1  JZ4 L   1      80.000  80.000  80.000  1.00  0.00           C  \n"
        "END\n",
        encoding="utf-8",
    )

    from openmm import app as omm_app
    from openff.toolkit import Molecule
    from dock2md import openmm_backend as omm_mod

    backend = OpenMMPreparationBackend(cutoff_nm=0.9)
    for lig_ref, expected_atoms, expected_charge in ((mol_file, 9, 0), (acetate_mol2, 4, -1)):
        proj_ref = CharmmGuiProject(
            directory=cg_dir, complex_pdb=cpx_pdb, ligand_sdf=lig_ref,
            ligand_mol2=acetate_mol2, ligand_rtf=cg_dir / "jz4.rtf", ligand_prm=cg_dir / "jz4.prm",
            cgenff_rtf=cg_dir / "cgenff.rtf", cgenff_prm=cg_dir / "cgenff.prm",
        )
        seen: list[tuple[int, int]] = []

        def _fake_from_rdkit(rdk_mol, **_kw):
            seen.append((rdk_mol.GetNumAtoms(), Chem.GetFormalCharge(rdk_mol)))
            raise PreparationError("reached_openff_from_rdkit")

        with pytest.MonkeyPatch.context() as mp:
            mp.setattr(Chem, "SDMolSupplier", lambda *_a, **_k: (_ for _ in ()).throw(AssertionError("SDMolSupplier called!")))
            mp.setattr(omm_app, "ForceField", lambda *_a, **_k: SimpleNamespace())
            mp.setattr(omm_mod, "ForceField", lambda *_a, **_k: SimpleNamespace())
            mp.setattr(omm_mod, "_prepare_charmm_receptor", lambda *_a, **_k: [])
            mp.setattr(Molecule, "from_rdkit", staticmethod(_fake_from_rdkit))
            with pytest.raises(PreparationError, match="reached_openff_from_rdkit"):
                backend.prepare_charmm(proj_ref, tmp_path / f"omm_{lig_ref.suffix[1:]}")
        assert seen == [(expected_atoms, expected_charge)]

    proj_bad_sdf = CharmmGuiProject(
        directory=cg_dir, complex_pdb=cpx_pdb, ligand_sdf=bad_first_sdf,
        ligand_mol2=acetate_mol2, ligand_rtf=cg_dir / "jz4.rtf", ligand_prm=cg_dir / "jz4.prm",
        cgenff_rtf=cg_dir / "cgenff.rtf", cgenff_prm=cg_dir / "cgenff.prm",
    )
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(omm_app, "ForceField", lambda *_a, **_k: SimpleNamespace())
        mp.setattr(omm_mod, "ForceField", lambda *_a, **_k: SimpleNamespace())
        mp.setattr(omm_mod, "_prepare_charmm_receptor", lambda *_a, **_k: [])
        with pytest.raises(PreparationError, match="Could not read RDKit molecule"):
            backend.prepare_charmm(proj_bad_sdf, tmp_path / "omm_bad_sdf")


def test_c7_03_md_loaders_and_provenance_raise_typed_errors(tmp_path):
    sub_dir = tmp_path / "a_dir"
    sub_dir.mkdir()
    bad_utf8 = tmp_path / "bad_utf8.yaml"
    bad_utf8.write_bytes(b"\xff\xfe\x00\x01")
    broken_yaml = tmp_path / "broken.yaml"
    broken_yaml.write_text("multiple_ligands: [unclosed\n", encoding="utf-8")

    for target in (sub_dir, bad_utf8, broken_yaml):
        with pytest.raises(MDWorkflowConfigError):
            load_md_workflow_config(target)
        with pytest.raises(BatchConfigError):
            load_batch_spec(target)
    with pytest.raises(MDWorkflowConfigError, match="Could not read YAML"):
        load_md_workflow_config(broken_yaml)
    with pytest.raises(BatchConfigError, match="Could not read YAML"):
        load_batch_spec(broken_yaml)

    corrupt_md_prov = tmp_path / "md.ledger.run_provenance.json"
    corrupt_md_prov.write_text("{truncated", encoding="utf-8")
    with pytest.raises(MDResumeError):
        MDRunProvenance.read(corrupt_md_prov)


def test_c8_01_publication_provenance_suppresses_unknown_and_none(tmp_path):
    man = RunManifest(
        dock2md_version="0.5.0",
        command="md",
        run_stage=RunStageDetail(engine="vina", engine_version="unknown"),
        md_stage=MDStageDetail(
            force_field_family="GAFF2",
            gromacs_version="unknown",
            declared_net_charge=None,
            actual_net_charge=None,
            ligand_parameterization={
                "backend_identity": "acpype_gaff2",
                "backend_tool_version": None,
                "force_field_version": "unknown",
                "charge_method": None,
                "source": "None",
            },
            effective_mdp={"production": {"coulombtype": "PME", "rcoulomb": "1.0"}},
            system_composition={"total_atoms": 1000, "water_molecules": 300},
        ),
        provenance=RunProvenanceDetail(python_version="3.12", platform="Linux"),
    )
    cit = tmp_path / "CITATION.txt"
    prov = tmp_path / "PROVENANCE.md"
    write_citation_file(cit, man)
    write_provenance_markdown(prov, man, citation_path=cit, run_manifest_path=tmp_path / "run_manifest.json")

    cit_txt = cit.read_text(encoding="utf-8")
    prov_txt = prov.read_text(encoding="utf-8")
    summary_lines = format_dependency_summary_lines(man)

    assert "unknown" not in cit_txt
    assert "AutoDock Vina (unknown)" not in prov_txt
    assert "GROMACS unknown" not in prov_txt
    assert "tool version None" not in prov_txt
    assert "tool version unknown" not in prov_txt
    assert "declared None" not in prov_txt
    assert "- Ligand parameterization: acpype_gaff2\n" in prov_txt
    assert summary_lines == ["AutoDock Vina", "GROMACS", "ACPYPE"]


def test_c8_02_run_manifest_from_dict_dispatches_md_stage_v2(tmp_path):
    manifest_path = tmp_path / "run_manifest.json"
    written = RunManifest(
        dock2md_version="0.5.0",
        command="md",
        md_stage=MDStageDetailV2(
            force_field_family="GAFF2",
            gromacs_version="2026.3",
            restraint_k_per_stage={"solvent_relax": 1000.0},
            define_per_stage={"solvent_relax": "-DPOSRES -DPOSRES_LIG"},
        ),
    )
    written.write(manifest_path)
    loaded = RunManifest.from_dict(json.loads(manifest_path.read_text(encoding="utf-8")))
    assert isinstance(loaded.md_stage, MDStageDetailV2)
    assert loaded.md_stage.protocol_version == "v2"
    assert loaded.md_stage.restraint_k_per_stage == {"solvent_relax": 1000.0}
    assert loaded.md_stage.define_per_stage == {"solvent_relax": "-DPOSRES -DPOSRES_LIG"}


def test_c8_03_cli_config_loaders_raise_typed_errors(tmp_path, monkeypatch, capsys):
    sub_dir = tmp_path / "dir_cfg"
    sub_dir.mkdir()
    bad_utf8 = tmp_path / "bad_utf8.yaml"
    bad_utf8.write_bytes(b"\xff\xfe")
    broken_yaml = tmp_path / "broken.yaml"
    broken_yaml.write_text("k: [unclosed\n", encoding="utf-8")

    loaders = (
        load_chembl_config,
        md_plot.load_config_spec,
        load_existing_docking_config,
        load_export_dataset_config,
        load_model_dataset_config,
    )
    for target in (sub_dir, bad_utf8, broken_yaml):
        for loader in loaders:
            with pytest.raises((Dock2MDError, ChemblConfigError)):
                loader(target)

    # Verify CLI outcome reports typed_error rather than unexpected_error on malformed config.
    monkeypatch.setattr(sys, "argv", ["dock2md", "export-dataset", "--config", str(broken_yaml), "-i", str(tmp_path / "i.csv"), "-o", str(tmp_path / "o")])
    rc = cli_main()
    err = capsys.readouterr().err
    assert rc == 1
    assert "DOCK2MD_OUTCOME: typed_error" in err
