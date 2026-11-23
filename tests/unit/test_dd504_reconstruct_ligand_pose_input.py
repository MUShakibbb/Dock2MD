"""
DD-504: Standalone pose-file input (`-d`/`--docking`/`--pose-file`, `--pose`,
`--engine`) for `dock2md reconstruct-ligand`, `count_poses_in_file`, and
`reconstruct_ligand_from_pose`.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.cli import CLI
from dock2md.complex_preparation import (
    ComplexPreparationError,
    count_poses_in_file,
    reconstruct_ligand_from_pose,
    write_reconstructed_ligand,
)
from dock2md.exceptions import ChiralInversionError
from dock2md.ligand_chemistry_restoration import LigandDetectionError


def _embed_3d_sdf(tmp_path: Path, smiles: str, name: str, seed: int = 42) -> tuple[Path, Chem.Mol]:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=seed)
    AllChem.MMFFOptimizeMolecule(mol)
    out = tmp_path / f"{name}.sdf"
    Chem.MolToMolFile(mol, str(out))
    return out, mol


def _mol_to_pdbqt_block(mol: Chem.Mol, offset_xyz=(0.0, 0.0, 0.0), mirror_x: bool = False) -> list[str]:
    """Build heavy-atom PDBQT coordinate lines (intentionally stripped of bond orders)."""
    no_h = Chem.RemoveHs(mol)
    conf = no_h.GetConformer()
    lines = []
    dx, dy, dz = offset_xyz
    serial = 1
    for idx, atom in enumerate(no_h.GetAtoms()):
        p = conf.GetAtomPosition(idx)
        x = (-p.x if mirror_x else p.x) + dx
        y = p.y + dy
        z = p.z + dz
        sym = atom.GetSymbol()
        aname = f"{sym}{serial}"[:4]
        atype = "OA" if sym == "O" else ("NA" if sym == "N" else "C")
        lines.append(
            f"ATOM  {serial:5d} {aname:<4s} LIG A   1    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00     0.000 {atype:<2s}"
        )
        serial += 1
    return lines


def _write_single_pdbqt(tmp_path: Path, mol: Chem.Mol, framed: bool = False, offset=(2.0, 0.0, 0.0)) -> Path:
    lines = _mol_to_pdbqt_block(mol, offset_xyz=offset)
    if framed:
        content = ["MODEL        1", "REMARK VINA RESULT:   -7.5      0.000      0.000", *lines, "ENDMDL"]
    else:
        content = lines
    out = tmp_path / ("single_framed.pdbqt" if framed else "single_unframed.pdbqt")
    out.write_text("\n".join(content) + "\n", encoding="utf-8")
    return out


def _write_multi_pdbqt(tmp_path: Path, mol: Chem.Mol, n_poses: int = 3) -> Path:
    blocks = []
    for k in range(1, n_poses + 1):
        blocks.append(f"MODEL        {k}")
        blocks.append(f"REMARK VINA RESULT:   -{8.0 - 0.5 * k:.1f}      0.000      0.000")
        blocks.extend(_mol_to_pdbqt_block(mol, offset_xyz=(5.0 * k, 1.0 * k, -2.0)))
        blocks.append("ENDMDL")
    out = tmp_path / "multi_poses.pdbqt"
    out.write_text("\n".join(blocks) + "\n", encoding="utf-8")
    return out


def _shifted_mol(mol: Chem.Mol, dx: float, dy: float = 0.0, dz: float = 0.0) -> Chem.Mol:
    copy = Chem.Mol(mol)
    conf = copy.GetConformer()
    for i in range(copy.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, (p.x + dx, p.y + dy, p.z + dz))
    return copy


def test_count_poses_in_file_single_and_multi_formats(tmp_path: Path):
    ref_path, mol = _embed_3d_sdf(tmp_path, "[O-]c1ccc(cc1)[N+](=O)[O-]", "ref")

    assert count_poses_in_file(_write_single_pdbqt(tmp_path, mol, framed=False)) == 1
    assert count_poses_in_file(_write_single_pdbqt(tmp_path, mol, framed=True)) == 1
    assert count_poses_in_file(_write_multi_pdbqt(tmp_path, mol, n_poses=3)) == 3
    assert count_poses_in_file(ref_path) == 1

    multi_sdf = tmp_path / "multi.sdf"
    w = Chem.SDWriter(str(multi_sdf))
    for k in range(1, 5):
        w.write(Chem.RemoveHs(_shifted_mol(mol, dx=3.0 * k)))
    w.close()
    assert count_poses_in_file(multi_sdf) == 4

    mol2 = tmp_path / "multi.mol2"
    mol2.write_text("@<TRIPOS>MOLECULE\na\n@<TRIPOS>MOLECULE\nb\n", encoding="utf-8")
    assert count_poses_in_file(mol2) == 2

    pdb = tmp_path / "poses.pdb"
    pdb.write_text("MODEL        1\nATOM      1  C1  LIG L   1       0.000   0.000   0.000\nENDMDL\n"
                   "MODEL        2\nATOM      1  C1  LIG L   1       5.000   0.000   0.000\nENDMDL\n")
    assert count_poses_in_file(pdb) == 2

    bad_ext = tmp_path / "pose.xyz"
    bad_ext.write_text("1\n\nC 0 0 0\n")
    with pytest.raises(ComplexPreparationError):
        count_poses_in_file(bad_ext)
    with pytest.raises(ComplexPreparationError):
        count_poses_in_file(tmp_path / "missing.pdbqt")
    with pytest.raises(ComplexPreparationError):
        count_poses_in_file(tmp_path)


def test_reconstruct_ligand_from_single_and_multi_pose_pdbqt_and_sdf(tmp_path: Path):
    # Anionic ligand with explicit charge (formal charge must survive!)
    ref_path, ref_mol = _embed_3d_sdf(tmp_path, "[O-]c1ccc(cc1)[N+](=O)[O-]", "anion")

    single_pq = _write_single_pdbqt(tmp_path, ref_mol, framed=False, offset=(4.0, 0.0, 0.0))
    got1 = reconstruct_ligand_from_pose(single_pq, ref_path, pose=1)
    assert Chem.GetFormalCharge(got1) == -1
    assert any(a.GetAtomicNum() == 1 for a in got1.GetAtoms())

    multi_pq = _write_multi_pdbqt(tmp_path, ref_mol, n_poses=3)
    got_p1 = reconstruct_ligand_from_pose(multi_pq, ref_path, pose=1)
    got_p2 = reconstruct_ligand_from_pose(multi_pq, ref_path, pose=2)
    c1 = got_p1.GetConformer().GetAtomPosition(0).x
    c2 = got_p2.GetConformer().GetAtomPosition(0).x
    # Offset shift between pose 1 (+5 A) and pose 2 (+10 A)
    assert pytest.approx(c2 - c1, abs=0.05) == 5.0

    with pytest.raises(ComplexPreparationError, match="Pose 4 requested"):
        reconstruct_ligand_from_pose(multi_pq, ref_path, pose=4)

    # Multi-pose SDF (heavy-atom stripped bonds would be rebuilt from ref)
    multi_sdf = tmp_path / "poses.sdf"
    w = Chem.SDWriter(str(multi_sdf))
    w.write(Chem.RemoveHs(_shifted_mol(ref_mol, dx=1.0)))
    w.write(Chem.RemoveHs(_shifted_mol(ref_mol, dx=9.0)))
    w.close()
    got_s2 = reconstruct_ligand_from_pose(multi_sdf, ref_path, pose=2)
    got_s1 = reconstruct_ligand_from_pose(multi_sdf, ref_path, pose=1)
    assert pytest.approx(
        got_s2.GetConformer().GetAtomPosition(0).x - got_s1.GetConformer().GetAtomPosition(0).x,
        abs=0.05,
    ) == 8.0


def test_reconstruct_ligand_from_pose_refuses_chiral_inversion_and_flat_ref(tmp_path: Path):
    # Chiral amino acid alanine in neutral zwitterion
    ref_path, chiral_mol = _embed_3d_sdf(tmp_path, "C[C@@H](N)C(=O)O", "L_ala")

    inv_pq = tmp_path / "inverted.pdbqt"
    inv_pq.write_text("\n".join(_mol_to_pdbqt_block(chiral_mol, mirror_x=True)) + "\n")
    with pytest.raises(ChiralInversionError):
        reconstruct_ligand_from_pose(inv_pq, ref_path, pose=1)

    flat = Chem.MolFromSmiles("c1ccccc1O")
    AllChem.Compute2DCoords(flat)
    flat_ref = tmp_path / "flat_2d.sdf"
    Chem.MolToMolFile(flat, str(flat_ref))
    ok_pq = _write_single_pdbqt(tmp_path, chiral_mol, framed=False)
    with pytest.raises(LigandDetectionError):
        reconstruct_ligand_from_pose(ok_pq, flat_ref, pose=1)


def test_reconstruct_ligand_cli_pose_file_end_to_end_and_flag_guards(tmp_path: Path):
    ref_path, ref_mol = _embed_3d_sdf(tmp_path, "[O-]c1ccc(cc1)[N+](=O)[O-]", "anion")
    multi_pq = _write_multi_pdbqt(tmp_path, ref_mol, n_poses=3)
    out_sdf = tmp_path / "out_pose2.sdf"

    proc = subprocess.run(
        [
            sys.executable, "-m", "dock2md", "reconstruct-ligand",
            "--pose-file", str(multi_pq),
            "--pose", "2",
            "--engine", "vina",
            "-l", str(ref_path),
            "-o", str(out_sdf),
        ],
        capture_output=True, text=True, check=False,
    )
    assert proc.returncode == 0, proc.stderr
    assert "pose: 2 of 3" in proc.stdout
    assert "net formal charge: -1" in proc.stdout
    reloaded = Chem.SDMolSupplier(str(out_sdf), removeHs=False)[0]
    assert reloaded is not None
    assert Chem.GetFormalCharge(reloaded) == -1
    assert any(a.GetAtomicNum() == 1 for a in reloaded.GetAtoms())

    # Parser rejects neither/both; handler rejects incompatible flag combos
    with pytest.raises(SystemExit):
        CLI().parser.parse_args(["reconstruct-ligand", "-l", str(ref_path), "-o", str(out_sdf)])
    with pytest.raises(SystemExit):
        CLI().parser.parse_args([
            "reconstruct-ligand", "-c", str(out_sdf), "-d", str(multi_pq),
            "-l", str(ref_path), "-o", str(out_sdf),
        ])

    proc_bad = subprocess.run(
        [
            sys.executable, "-m", "dock2md", "reconstruct-ligand",
            "-d", str(multi_pq), "--ligand-resname", "LIG",
            "-l", str(ref_path), "-o", str(out_sdf),
        ],
        capture_output=True, text=True, check=False,
    )
    assert proc_bad.returncode == 1
    assert "DOCK2MD_OUTCOME: typed_error ComplexPreparationError" in proc_bad.stderr
