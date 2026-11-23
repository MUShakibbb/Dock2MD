"""
DD-505: Regression tests for:
1. All three sibling raw-serial CONECT sites in `receptor_ligand_extraction.py`
   under restarted/colliding PDB serial numbers (`1..M` ligand after `1..N` protein),
   touching 5-digit CONECT fields (`CONECT1000010001`), genuine covalent bonds with
   colliding serials, and protein disulfide CONECT preservation.
2. Proper `.sdf` `$$$$` record terminator from `write_reconstructed_ligand`.
3. `reconstruct_ligand` typed error propagation (missing ref keeps `LigandDetectionError`,
   mismatched ref keeps `CoordinateTransferError`, unexpected error becomes
   `ComplexPreparationError`).
4. `DD-504` standalone pose-file edge cases (empty MODEL block count vs parse parity,
   `--engine autodock4` compatibility, and `" CA "` / `" C1A"` carbons without element col).
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.complex_preparation import (
    ComplexPreparationError,
    _docking_pose_from_pdb_lines,
    count_poses_in_file,
    reconstruct_ligand,
    reconstruct_ligand_from_pose,
    write_reconstructed_ligand,
)
from dock2md.exceptions import CoordinateTransferError, FileParsingError
from dock2md.ligand_chemistry_restoration import LigandDetectionError
from dock2md.receptor_ligand_extraction import (
    LigandAdmissibilityError,
    ReceptorLigandCandidate,
    _element_from_pdb_line,
    _parse_conect_serials,
    assert_selected_ligand_admissible,
    extract_and_clean_receptor,
    identify_receptor_bound_ligand,
)


def _pdb_atom(
    rec: str, serial: int, name: str, resname: str, chain: str, resnum: int,
    x: float, y: float, z: float, elem: str,
) -> str:
    return (
        f"{rec:<6}{serial:5d} {name:<4s} {resname:>3s} {chain:1s}{resnum:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {elem:>2s}  \n"
    )


def _write_restarted_serial_complex(tmp_path: Path, name: str = "restarted.pdb") -> Path:
    """
    Protein uses serials 1..4 (plus disulfide SG-SG 3-4) and an appended
    ligand Z:LIG:1 restarts serials at 1..3 with intra-ligand CONECT 1-2-3.
    """
    lines = [
        _pdb_atom("ATOM", 1, " N  ", "ALA", "A", 1, 0.0, 0.0, 0.0, "N"),
        _pdb_atom("ATOM", 2, " CA ", "ALA", "A", 1, 1.46, 0.0, 0.0, "C"),
        _pdb_atom("ATOM", 3, " SG ", "CYS", "A", 2, 5.0, 0.0, 0.0, "S"),
        _pdb_atom("ATOM", 4, " SG ", "CYS", "A", 10, 7.05, 0.0, 0.0, "S"),
        "CONECT    3    4\n",
        _pdb_atom("HETATM", 1, " C1 ", "LIG", "Z", 1, 25.0, 25.0, 25.0, "C"),
        _pdb_atom("HETATM", 2, " O1 ", "LIG", "Z", 1, 26.25, 25.0, 25.0, "O"),
        _pdb_atom("HETATM", 3, " C2 ", "LIG", "Z", 1, 23.70, 25.0, 25.0, "C"),
        "CONECT    1    2    3\n",
        "END\n",
    ]
    p = tmp_path / name
    p.write_text("".join(lines), encoding="utf-8")
    return p


def test_restarted_serial_intra_ligand_conect_is_admissible_across_all_3_sites(tmp_path: Path):
    pdb = _write_restarted_serial_complex(tmp_path)

    # Site 1: assert_selected_ligand_admissible + _find_links_between
    assert assert_selected_ligand_admissible(pdb, "Z:LIG:1") is None

    # Site 2: _scan_receptor + _find_covalently_linked_keys
    cand, audit = identify_receptor_bound_ligand(pdb)
    assert cand.canonical_id == "Z:LIG:1"
    assert not any("covalently" in a for a in audit)

    # Site 3: extract_and_clean_receptor preserves protein disulfide CONECT 3-4 while dropping ligand CONECT 1-2-3
    coords, cleaned = extract_and_clean_receptor(pdb, cand)
    assert len(coords) == 3
    assert "LIG" not in cleaned
    assert "CONECT    3    4" in cleaned
    assert "CONECT    1    2    3" not in cleaned


def test_extract_and_clean_preserves_eof_disulfide_when_ligand_serials_collide(tmp_path: Path):
    """When protein disulfide CONECT 3-4 sits at EOF after ligand HETATM 1..4, distance keeps 3-4 intact."""
    lines = [
        _pdb_atom("ATOM", 1, " N  ", "ALA", "A", 1, 0.0, 0.0, 0.0, "N"),
        _pdb_atom("ATOM", 3, " SG ", "CYS", "A", 2, 5.0, 0.0, 0.0, "S"),
        _pdb_atom("ATOM", 4, " SG ", "CYS", "A", 10, 7.05, 0.0, 0.0, "S"),
        _pdb_atom("HETATM", 1, " C1 ", "LIG", "Z", 1, 25.0, 25.0, 25.0, "C"),
        _pdb_atom("HETATM", 2, " O1 ", "LIG", "Z", 1, 26.25, 25.0, 25.0, "O"),
        _pdb_atom("HETATM", 3, " C2 ", "LIG", "Z", 1, 23.70, 25.0, 25.0, "C"),
        _pdb_atom("HETATM", 4, " C3 ", "LIG", "Z", 1, 29.50, 25.0, 25.0, "C"),  # 5.8 A from C2 (NOT bonded!)
        "CONECT    3    4\n",
        "CONECT    1    2    3\n",
        "END\n",
    ]
    pdb = tmp_path / "eof_disulfide.pdb"
    pdb.write_text("".join(lines), encoding="utf-8")
    cand = ReceptorLigandCandidate(chain="Z", resname="LIG", resnum=1, icode="", heavy_atom_count=4, canonical_id="Z:LIG:1")
    _, cleaned = extract_and_clean_receptor(pdb, cand)
    assert "CONECT    3    4" in cleaned
    assert "CONECT    1    2    3" not in cleaned


def test_real_covalent_conect_with_colliding_serial_is_still_refused(tmp_path: Path):
    """
    Colliding serials must NOT blind the covalent check: if Z:COV:1 atom 1 (at 1.80 A from
    protein SG serial 2) has CONECT 1 2, Site 1 and Site 2 must still refuse/exclude it.
    """
    lines = [
        _pdb_atom("ATOM", 1, " N  ", "ALA", "A", 1, 0.0, 0.0, 0.0, "N"),
        _pdb_atom("ATOM", 2, " SG ", "CYS", "A", 145, 10.0, 10.0, 10.0, "S"),
        _pdb_atom("HETATM", 1, " C1 ", "COV", "Z", 1, 11.80, 10.0, 10.0, "C"),
        _pdb_atom("HETATM", 2, " C2 ", "COV", "Z", 1, 13.30, 10.0, 10.0, "C"),
        "CONECT    1    2\n",
        "END\n",
    ]
    pdb = tmp_path / "true_cov_colliding.pdb"
    pdb.write_text("".join(lines), encoding="utf-8")

    with pytest.raises(LigandAdmissibilityError, match="covalently connected"):
        assert_selected_ligand_admissible(pdb, "Z:COV:1")

    with pytest.raises(Exception, match="covalently connected"):
        identify_receptor_bound_ligand(pdb, explicit_id="Z:COV:1")


def test_touching_five_digit_conect_is_parsed_correctly(tmp_path: Path):
    lines = [
        _pdb_atom("ATOM", 10000, " SG ", "CYS", "A", 1, 10.0, 10.0, 10.0, "S"),
        _pdb_atom("HETATM", 10001, " C1 ", "LIG", "Z", 1, 11.80, 10.0, 10.0, "C"),
        "CONECT1000010001\n",
        "END\n",
    ]
    pdb = tmp_path / "touching5.pdb"
    pdb.write_text("".join(lines), encoding="utf-8")
    with pytest.raises(LigandAdmissibilityError, match="covalently connected"):
        assert_selected_ligand_admissible(pdb, "Z:LIG:1")


def test_write_reconstructed_ligand_sdf_emits_dollar_delimiter_drops_tags_and_concats(tmp_path: Path):
    mol = Chem.AddHs(Chem.MolFromSmiles("Oc1ccccc1"))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    mol.SetProp("STALE_REF_SCORE", "-9.9")

    p1 = write_reconstructed_ligand(mol, tmp_path / "out1.sdf")
    p2 = write_reconstructed_ligand(mol, tmp_path / "out2.sdf")
    txt1 = p1.read_text(encoding="utf-8")
    assert txt1.rstrip().endswith("$$$$")
    assert "STALE_REF_SCORE" not in txt1

    combined = tmp_path / "combined.sdf"
    combined.write_text(txt1 + p2.read_text(encoding="utf-8"), encoding="utf-8")
    recs = [m for m in Chem.SDMolSupplier(str(combined), removeHs=False) if m is not None]
    assert len(recs) == 2

    pmol = write_reconstructed_ligand(mol, tmp_path / "single.mol")
    assert not pmol.read_text(encoding="utf-8").rstrip().endswith("$$$$")


def test_reconstruct_ligand_error_contract_and_unexpected_exception_wrapping(tmp_path: Path, monkeypatch):
    ref_mol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1O"))
    AllChem.EmbedMolecule(ref_mol, randomSeed=11)
    ref_sdf = tmp_path / "ref.sdf"
    w = Chem.SDWriter(str(ref_sdf))
    w.write(ref_mol)
    w.close()

    heavy = Chem.RemoveHs(ref_mol)
    conf = heavy.GetConformer()
    pdb_lines = [_pdb_atom("ATOM", 1, " CA ", "ALA", "A", 1, 30.0, 30.0, 30.0, "C")]
    for i, a in enumerate(heavy.GetAtoms()):
        p = conf.GetAtomPosition(i)
        pdb_lines.append(_pdb_atom("HETATM", i + 1, f" {a.GetSymbol()}{i+1:<2}", "LIG", "Z", 1, p.x, p.y, p.z, a.GetSymbol()))
    pdb_lines.append("END\n")
    cplx = tmp_path / "cplx.pdb"
    cplx.write_text("".join(pdb_lines), encoding="utf-8")

    # Missing reference preserves LigandDetectionError; mismatched chemistry preserves CoordinateTransferError
    with pytest.raises(LigandDetectionError):
        reconstruct_ligand(cplx, tmp_path / "missing.sdf")

    other_mol = Chem.AddHs(Chem.MolFromSmiles("CCCCCCCC"))
    AllChem.EmbedMolecule(other_mol, randomSeed=3)
    other_sdf = tmp_path / "other.sdf"
    w2 = Chem.SDWriter(str(other_sdf))
    w2.write(other_mol)
    w2.close()
    with pytest.raises(CoordinateTransferError):
        reconstruct_ligand(cplx, other_sdf)

    # Unexpected non-Dock2MDError failure is wrapped as ComplexPreparationError (never raw traceback)
    import dock2md.complex_preparation as cp

    def _boom(*args, **kwargs):
        raise RuntimeError("unexpected parser internal failure")

    monkeypatch.setattr(cp, "restore_ligand_chemistry_from_complex", _boom)
    with pytest.raises(ComplexPreparationError, match="Could not restore ligand chemistry"):
        cp.reconstruct_ligand(cplx, ref_sdf)


def test_dd504_empty_model_pdbqt_reconstruct_and_engine_mismatch(tmp_path: Path):
    # Empty MODEL 1 + valid MODEL 2 must count=1 AND reconstruct pose=1 from MODEL 2 while refusing pose=2
    ref = Chem.MolFromSmiles("CC")
    ref_h = Chem.AddHs(ref)
    AllChem.EmbedMolecule(ref_h, randomSeed=9)
    ref_sdf = tmp_path / "ethane.sdf"
    w = Chem.SDWriter(str(ref_sdf))
    w.write(ref_h)
    w.close()
    conf = Chem.RemoveHs(ref_h).GetConformer()
    p0, p1 = conf.GetAtomPosition(0), conf.GetAtomPosition(1)

    pq = tmp_path / "empty_then_valid.pdbqt"
    pq.write_text(
        "MODEL        1\nENDMDL\n"
        "MODEL        2\n"
        "REMARK VINA RESULT:   -6.5      0.000      0.000\n"
        f"ATOM      1  C1  LIG L   1    {p0.x:8.3f}{p0.y:8.3f}{p0.z:8.3f}  1.00  0.00     0.000 C \n"
        f"ATOM      2  C2  LIG L   1    {p1.x:8.3f}{p1.y:8.3f}{p1.z:8.3f}  1.00  0.00     0.000 C \n"
        "ENDMDL\n",
        encoding="utf-8",
    )
    assert count_poses_in_file(pq) == 1
    out_mol = reconstruct_ligand_from_pose(pq, ref_sdf, pose=1)
    assert [a.GetSymbol() for a in out_mol.GetAtoms() if a.GetAtomicNum() > 1] == ["C", "C"]
    with pytest.raises(ComplexPreparationError, match="contains 1 pose"):
        reconstruct_ligand_from_pose(pq, ref_sdf, pose=2)

    # Engine/extension mismatch fails loudly instead of returning 0 poses
    with pytest.raises(ComplexPreparationError, match="requires a .dlg"):
        count_poses_in_file(pq, engine="autodock4")

    dlg = tmp_path / "fake.dlg"
    dlg.write_text("empty\n", encoding="utf-8")
    with pytest.raises(ComplexPreparationError, match="cannot read AutoDock 4 .dlg"):
        count_poses_in_file(dlg, engine="vina")

    # Blank element column on right-shifted " CA " / " CO " must be Carbon, not Calcium/Cobalt
    pose_pdb = tmp_path / "ca_co.pdb"
    pose_pdb.write_text(
        f"HETATM    1  CA  LIG L   1    {p0.x:8.3f}{p0.y:8.3f}{p0.z:8.3f}  1.00  0.00\n"
        f"HETATM    2  CO  LIG L   1    {p1.x:8.3f}{p1.y:8.3f}{p1.z:8.3f}  1.00  0.00\n"
        "END\n",
        encoding="utf-8",
    )
    out_pdb_mol = reconstruct_ligand_from_pose(pose_pdb, ref_sdf, pose=1)
    assert [a.GetSymbol() for a in out_pdb_mol.GetAtoms() if a.GetAtomicNum() > 1] == ["C", "C"]


def test_parse_conect_serials_and_blank_element_edge_cases():
    assert _parse_conect_serials("CONECT1000010001\n") == ["10000", "10001"]
    assert _parse_conect_serials("CONECT 999910000\n") == ["9999", "10000"]
    assert _parse_conect_serials("CONECT 1234512346 12347\n") == ["12345", "12346", "12347"]
    assert _parse_conect_serials("CONECT    1 123456\n", {"1", "1234"}) == ["1", "123456"]
    assert _parse_conect_serials("CONECT100000100001\n") == ["100000100001"]

    for raw_name, expected in [("CA12", "C"), ("CAA1", "C"), ("CO12", "C"), ("NA12", "N"), ("NA  ", "Na")]:
        line = _pdb_atom("HETATM", 1, raw_name, "LIG", "L", 1, 0.0, 0.0, 0.0, "")
        assert _element_from_pdb_line(line) == expected
        pose = _docking_pose_from_pdb_lines([line], 1, "edge.pdb")
        assert pose.atoms[0].element == expected


def test_dd505_distance_cutoff_boundary_and_altloc_collision(tmp_path: Path):
    # C-S cutoff = 1.35 * (0.76 + 1.05) = 2.4435 A -> 2.44 A refused, 2.46 A allowed (both via colliding serials)
    for dist, should_refuse in [(2.44, True), (2.46, False)]:
        lines = [
            _pdb_atom("ATOM", 1, " CA ", "ALA", "A", 1, 0.0, 0.0, 0.0, "C"),
            _pdb_atom("ATOM", 2, " SG ", "CYS", "A", 1, 10.0, 10.0, 10.0, "S"),
            _pdb_atom("HETATM", 1, " C1 ", "LIG", "Z", 1, 10.0 + dist, 10.0, 10.0, "C"),
            _pdb_atom("HETATM", 2, " C2 ", "LIG", "Z", 1, 20.0, 20.0, 20.0, "C"),
            "CONECT    1    2\n",
            "END\n",
        ]
        p = tmp_path / f"bound_{dist}.pdb"
        p.write_text("".join(lines), encoding="utf-8")
        if should_refuse:
            with pytest.raises(LigandAdmissibilityError, match="covalently connected"):
                assert_selected_ligand_admissible(p, "Z:LIG:1")
        else:
            assert assert_selected_ligand_admissible(p, "Z:LIG:1") is None

    # AltLoc on protein serial 1 (conformer A near Z:LIG:1 serial 2 at >3 A, conformer B innocent): intra-ligand CONECT 1 2 safe
    alt_lines = [
        f"ATOM      1  N  AALA A   1      20.000  20.000  20.000  0.50  0.00           N  \n",
        f"ATOM      1  N  BALA A   1      25.000  25.000  25.000  0.50  0.00           N  \n",
        _pdb_atom("ATOM", 2, " CA ", "ALA", "A", 1, 21.45, 20.0, 20.0, "C"),
        _pdb_atom("HETATM", 1, " C1 ", "LIG", "Z", 1, 0.0, 0.0, 0.0, "C"),
        _pdb_atom("HETATM", 2, " O1 ", "LIG", "Z", 1, 1.25, 0.0, 0.0, "O"),
        "CONECT    1    2\n",
        "END\n",
    ]
    alt_pdb = tmp_path / "alt_collision.pdb"
    alt_pdb.write_text("".join(alt_lines), encoding="utf-8")
    assert assert_selected_ligand_admissible(alt_pdb, "Z:LIG:1") is None
