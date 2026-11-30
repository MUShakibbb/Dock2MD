"""
Fast unit regression suite covering all 10 C2 failure-injection fault classes
(Block 1: NEG-001, NEG-003, NEG-004, NEG-005, NEG-006, NEG-007, NEG-008;
Block 2: X1, X2, X3) using small synthetic fixtures with zero external binaries.
"""

from __future__ import annotations

import stat
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
from rdkit import Chem
from rdkit.Geometry import Point3D

from dock2md.engine import BuildEngine
from dock2md.exceptions import (
    CoordinateTransferError,
    FileParsingError,
    MissingHeavyAtomError,
    PreparationError,
    StericClashError,
    UnsupportedResidueError,
)
from dock2md.force_field_policy import get_receptor_policy
from dock2md.gromacs_backend import GROMACSPreparationBackend
from dock2md.ligand_chemistry_restoration import LigandDetectionError, restore_ligand_chemistry_from_complex
from dock2md.md_receptor_extraction import derive_protein_only_receptor, scan_metal_ions
from dock2md.md_workflow_config import MDWorkflowConfigError, load_md_workflow_config
from dock2md.metal_coordination import MetalCoordinationError, gate_structure
from dock2md.preparation_engine import PreparationEngine
from dock2md.receptor_gaps import refuse_chain_gaps
from dock2md.receptor_ligand_extraction import LigandAdmissibilityError, assert_selected_ligand_admissible
from dock2md.steric_clash import gate_steric_clash
from dock2md.utils import BuildConfig, BuildMode

_ETHANOL_SDF = """\
ethanol
     RDKit          3D

  3  2  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5200    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.0400    1.2200    0.5500 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  1  0
M  END
$$$$
"""


def _write_minimal_receptor(path: Path) -> Path:
    path.write_text(
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 20.00           N  \n"
        "ATOM      2  CA  ALA A   1       1.450   0.000   0.000  1.00 20.00           C  \n"
        "ATOM      3  C   ALA A   1       2.000   1.400   0.000  1.00 20.00           C  \n"
        "TER\nEND\n",
        encoding="utf-8",
    )
    return path


def test_c2_neg001_bare_pdb_reference_refused_naming_missing_bond_orders(tmp_path: Path):
    cpath = _write_minimal_receptor(tmp_path / "complex.pdb")
    bare_lig = tmp_path / "lig_bare.pdb"
    bare_lig.write_text(
        "HETATM    1  C1  LIG Z   1      10.000   0.000   0.000  1.00 20.00           C  \nEND\n",
        encoding="utf-8",
    )
    yml = tmp_path / "md.yaml"
    yml.write_text(
        f"complex: {cpath}\nligand:\n  identifier: LIG\n  reference: {bare_lig}\n"
        f"force_field:\n  family: GAFF2\noutput:\n  workspace: {tmp_path / 'ws'}\n",
        encoding="utf-8",
    )
    with pytest.raises(MDWorkflowConfigError) as caught:
        load_md_workflow_config(yml)
    full = " ".join(
        part for part in (str(caught.value), caught.value.fix_suggestion or "") if part
    ).lower()
    assert "bond order" in full


def test_c2_neg003_chain_gap_refused_before_pdb2gmx(tmp_path: Path):
    gapped = tmp_path / "gapped.pdb"
    gapped.write_text(
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 20.00           N  \n"
        "ATOM      2  C   ALA A   1       2.000   0.000   0.000  1.00 20.00           C  \n"
        "ATOM      3  N   GLY A   5      12.000   0.000   0.000  1.00 20.00           N  \n"
        "ATOM      4  C   GLY A   5      14.000   0.000   0.000  1.00 20.00           C  \n"
        "END\n",
        encoding="utf-8",
    )
    with pytest.raises(PreparationError, match=r"(?i)gap|REMARK 465"):
        refuse_chain_gaps(gapped)


def test_c2_neg004_covalent_link_and_distance_refused(tmp_path: Path):
    cpath = tmp_path / "cov.pdb"
    cpath.write_text(
        "LINK         SG  CYS A  10                  C1   LIG Z   1     1555   1555  1.82\n"
        "ATOM      1  SG  CYS A  10       0.000   0.000   0.000  1.00 20.00           S  \n"
        "HETATM    2  C1  LIG Z   1       1.820   0.000   0.000  1.00 20.00           C  \n"
        "END\n",
        encoding="utf-8",
    )
    with pytest.raises(LigandAdmissibilityError, match=r"(?i)covalent|LINK"):
        assert_selected_ligand_admissible(cpath, "LIG")


def test_c2_neg005_mse_preserved_in_receptor_and_refused_by_name(tmp_path: Path):
    cpath = tmp_path / "mse_complex.pdb"
    cpath.write_text(
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 20.00           N  \n"
        "ATOM      2  C   ALA A   1       1.400   0.000   0.000  1.00 20.00           C  \n"
        "HETATM    3  N   MSE A   2       2.700   0.000   0.000  1.00 20.00           N  \n"
        "HETATM    4  CA  MSE A   2       4.100   0.000   0.000  1.00 20.00           C  \n"
        "HETATM    5  SE  MSE A   2       5.000   1.200   0.000  1.00 20.00          SE  \n"
        "HETATM    6  C   MSE A   2       5.200   0.000   0.000  1.00 20.00           C  \n"
        "ATOM      7  N   GLY A   3       6.500   0.000   0.000  1.00 20.00           N  \n"
        "HETATM    8  C1  LIG Z   1      20.000   0.000   0.000  1.00 20.00           C  \n"
        "END\n",
        encoding="utf-8",
    )
    derived = derive_protein_only_receptor(cpath, tmp_path / "derived.pdb", ligand_resname="LIG")
    assert "MSE" in derived.read_text(encoding="utf-8")

    prefix = tmp_path / "gmx_prefix"
    (prefix / "bin").mkdir(parents=True)
    gmx = prefix / "bin" / ("gmx.cmd" if sys.platform == "win32" else "gmx")
    gmx.write_text("@echo off\r\nexit /b 0\r\n" if sys.platform == "win32" else "#!/bin/sh\nexit 0\n", encoding="utf-8")
    if sys.platform != "win32":
        gmx.chmod(gmx.stat().st_mode | stat.S_IXUSR)
    top = prefix / "share" / "gromacs" / "top"
    top.mkdir(parents=True)
    (top / "residuetypes.dat").write_text("ALA\tProtein\nGLY\tProtein\nMSE\tProtein\n", encoding="utf-8")
    ff = tmp_path / "toy.ff"
    ff.mkdir()
    (ff / "aminoacids.rtp").write_text("[ ALA ]\n [ atoms ]\n[ GLY ]\n [ atoms ]\n", encoding="utf-8")

    backend = GROMACSPreparationBackend(gmx_bin=str(gmx), ff_dir_overrides={"CGenFF": ff})
    with pytest.raises(UnsupportedResidueError, match="MSE"):
        backend.prepare_apo(derived, "CGenFF", tmp_path / "prep")


def test_c2_neg006_unsupported_metal_logged_and_coordinating_metal_refused(tmp_path: Path):
    lines = [
        "ATOM      1  SG  CYS A  10       0.000   0.000   0.000  1.00 20.00           S  \n",
        "HETATM    2 MO    MO Y   1       2.400   0.000   0.000  1.00 20.00          MO  \n",
        "HETATM    3  ZN   ZN Y   2      10.000   0.000   0.000  1.00 20.00          ZN  \n",
        "HETATM    4  O1  LIG Z   1      12.000   0.000   0.000  1.00 20.00           O  \n",
        "END\n",
    ]
    preserved, unsupported = scan_metal_ions(lines)
    assert any(m["residue"] == "MO" for m in unsupported)
    assert any(m["residue"] == "ZN" for m in preserved)

    cpath_mo = tmp_path / "unsupported_mo.pdb"
    cpath_mo.write_text("".join(lines), encoding="utf-8")
    with pytest.raises(MetalCoordinationError, match="MO"):
        gate_structure(cpath_mo, ligand_resname="LIG", policy="refuse")

    cpath_zn = tmp_path / "coord_zn.pdb"
    cpath_zn.write_text("".join([lines[0], lines[2], lines[3], lines[4]]), encoding="utf-8")
    with pytest.raises(MetalCoordinationError, match="ZN"):
        gate_structure(cpath_zn, ligand_resname="LIG", policy="refuse")


def test_c2_neg007_truncated_pose_file_named(tmp_path: Path):
    lines = _ETHANOL_SDF.splitlines(keepends=True)
    trunc = tmp_path / "trunc.sdf"
    trunc.write_text("".join(lines[:5]) + lines[5][:18], encoding="utf-8")
    rec = _write_minimal_receptor(tmp_path / "rec.pdb")
    ref = tmp_path / "ref.sdf"
    ref.write_text(_ETHANOL_SDF, encoding="utf-8")

    cfg = BuildConfig(
        receptor=rec, docking=trunc, ligand=ref, output_directory=tmp_path / "out",
        poses="1", mode=BuildMode.MD, engine="generic", overwrite=True,
    )
    with pytest.raises(FileParsingError, match=r"(?i)truncat"):
        BuildEngine(cfg).run()


def test_c2_neg008_zero_atom_pose_refused_with_atom_count_message(tmp_path: Path):
    zero = tmp_path / "zero.sdf"
    zero.write_text(
        "zero\n     RDKit          3D\n\n  0  0  0  0  0  0  0  0  0  0999 V2000\nM  END\n$$$$\n",
        encoding="utf-8",
    )
    rec = _write_minimal_receptor(tmp_path / "rec.pdb")
    ref = tmp_path / "ref.sdf"
    ref.write_text(_ETHANOL_SDF, encoding="utf-8")

    cfg = BuildConfig(
        receptor=rec, docking=zero, ligand=ref, output_directory=tmp_path / "out",
        poses="1", mode=BuildMode.MD, engine="generic", overwrite=True,
    )
    with pytest.raises(MissingHeavyAtomError, match=r"(?i)no heavy atoms"):
        BuildEngine(cfg).run()


def test_c2_x1_steric_overlap_refused_naming_clash_atoms(tmp_path: Path):
    cpath = tmp_path / "x1.pdb"
    cpath.write_text(
        "ATOM      1  OH  TYR A 215       0.000   0.000   0.000  1.00 20.00           O  \n"
        "HETATM    2  O1  LIG Z   1       2.000   0.000   0.000  1.00 20.00           O  \n"
        "END\n",
        encoding="utf-8",
    )
    rw = Chem.RWMol()
    rw.AddAtom(Chem.Atom("O"))
    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    conf = Chem.Conformer(1)
    conf.SetAtomPosition(0, Point3D(2.0, 0.0, 0.0))
    mol.AddConformer(conf, assignId=True)

    with pytest.raises(StericClashError, match=r"(?i)steric clash.*atomic overlap.*TYR A:215 OH"):
        gate_steric_clash(cpath, mol, is_complex=True, ligand_resname="LIG")


def test_c2_x2_distorted_ligand_geometry_refused_as_disconnected_or_isomorphism(tmp_path: Path):
    ref = tmp_path / "ref.sdf"
    ref.write_text(_ETHANOL_SDF, encoding="utf-8")
    # Stretch terminal O1 out by +1.5 A so bond perception disconnects it -> CoordinateTransferError / LigandDetectionError
    cpath = tmp_path / "x2.pdb"
    cpath.write_text(
        "ATOM      1  N   ALA A   1      20.000   0.000   0.000  1.00 20.00           N  \n"
        "HETATM    2  C1  LIG Z   1       0.000   0.000   0.000  1.00 20.00           C  \n"
        "HETATM    3  C2  LIG Z   1       1.520   0.000   0.000  1.00 20.00           C  \n"
        "HETATM    4  O1  LIG Z   1       4.200   1.220   0.550  1.00 20.00           O  \n"
        "END\n",
        encoding="utf-8",
    )
    with pytest.raises((CoordinateTransferError, LigandDetectionError), match=r"(?i)isomorphism|disconnected"):
        restore_ligand_chemistry_from_complex(cpath, ref, "LIG")


def test_c2_x3_missing_receptor_atom_fatal_error_surfaced_on_line_one(monkeypatch, tmp_path: Path):
    rec = _write_minimal_receptor(tmp_path / "rec.pdb")
    ws = tmp_path / "prep"
    ws.mkdir()
    stderr = (
        "Fatal error:\n"
        "Residue 32 named MET of a molecule in the input file was mapped\n"
        "to an entry in the topology database, but the atom CG used in\n"
        "that entry is not found in the input file.\n\n"
        "For more information...\n"
    )
    monkeypatch.setattr(
        subprocess,
        "run",
        lambda *a, **kw: subprocess.CompletedProcess(a[0], 1, stdout="Reading pdb...\n", stderr=stderr),
    )
    with pytest.raises(PreparationError) as caught:
        PreparationEngine(gmx_bin="gmx")._prepare_receptor(
            "/usr/bin/gmx", rec, ws, get_receptor_policy("GAFF2"), "GAFF2",
        )
    line1 = str(caught.value).splitlines()[0]
    assert "Residue 32 named MET" in line1 and "atom CG" in line1
