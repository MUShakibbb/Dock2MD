"""
Unit tests for A3: LigandParser preserves FileParsingError details and
diagnoses truncated/empty SDF and MOL2 inputs (C2 NEG-007 gap).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.exceptions import FileParsingError
from dock2md.generic_parser import parse_generic_pose
from dock2md.parser import LigandParser

_ETHANOL_SDF = """\
ethanol
     RDKit          3D

  3  2  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5200    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.0400    1.3400    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  1  0
M  END
$$$$
"""

_ETHANOL_MOL2 = """\
@<TRIPOS>MOLECULE
ethanol
 3 2 0 0 0
SMALL
NO_CHARGES

@<TRIPOS>ATOM
      1 C1          0.0000    0.0000    0.0000 C.3     1  LIG        0.0000
      2 C2          1.5200    0.0000    0.0000 C.3     1  LIG        0.0000
      3 O1          2.0400    1.3400    0.0000 O.3     1  LIG        0.0000
@<TRIPOS>BOND
     1     1     2    1
     2     2     3    1
"""


def test_valid_sdf_and_mol2_still_parse(tmp_path: Path):
    sdf = tmp_path / "ethanol.sdf"
    sdf.write_text(_ETHANOL_SDF, encoding="utf-8")
    lig_sdf = LigandParser().parse(sdf)
    assert lig_sdf.heavy_atom_count == 3

    mol2 = tmp_path / "ethanol.mol2"
    mol2.write_text(_ETHANOL_MOL2, encoding="utf-8")
    lig_mol2 = LigandParser().parse(mol2)
    assert lig_mol2.heavy_atom_count == 3


def test_truncated_sdf_atom_block_names_truncation(tmp_path: Path):
    lines = _ETHANOL_SDF.splitlines(keepends=True)
    # Truncate inside atom block (header 4 lines + 1 complete atom + half of atom 2, no M END)
    truncated = "".join(lines[:5]) + lines[5][:20]
    pose = tmp_path / "neg007_atom_trunc.sdf"
    pose.write_text(truncated, encoding="utf-8")

    with pytest.raises(FileParsingError, match=r"truncated.*atom block.*expected 3.*found 2.*M  END"):
        LigandParser().parse(pose)

    with pytest.raises(FileParsingError, match=r"truncated.*atom block"):
        parse_generic_pose(pose, 1)


def test_truncated_sdf_bond_block_names_truncation(tmp_path: Path):
    lines = _ETHANOL_SDF.splitlines(keepends=True)
    # All 3 atoms + 1 of 2 bonds, no M END
    truncated = "".join(lines[:8])
    pose = tmp_path / "neg007_bond_trunc.sdf"
    pose.write_text(truncated, encoding="utf-8")

    with pytest.raises(FileParsingError, match=r"truncated.*bond block.*expected 2.*found 1"):
        LigandParser().parse(pose)


def test_sdf_missing_m_end_names_missing_terminator(tmp_path: Path):
    lines = _ETHANOL_SDF.splitlines(keepends=True)
    no_m_end = "".join(lines[:9])
    pose = tmp_path / "no_m_end.sdf"
    pose.write_text(no_m_end, encoding="utf-8")

    with pytest.raises(FileParsingError, match=r"truncated.*M  END"):
        LigandParser().parse(pose)


def test_truncated_sdf_short_header_names_truncation(tmp_path: Path):
    pose = tmp_path / "short_header.sdf"
    pose.write_text("ethanol\nRDKit\n", encoding="utf-8")

    with pytest.raises(FileParsingError, match=r"truncated.*expected at least 4"):
        LigandParser().parse(pose)


def test_truncated_v3000_sdf_names_v3000_truncation(tmp_path: Path):
    v3000_trunc = (
        "mol\n"
        "     RDKit\n\n"
        "  0  0  0     0  0            999 V3000\n"
        "M  V30 BEGIN CTAB\n"
        "M  V30 COUNTS 2 1 0 0 0\n"
    )
    pose = tmp_path / "v3000_trunc.sdf"
    pose.write_text(v3000_trunc, encoding="utf-8")

    with pytest.raises(FileParsingError, match=r"truncated.*V3000"):
        LigandParser().parse(pose)


@pytest.mark.parametrize("content", ["", "   \n\t\n"])
def test_empty_sdf_reports_empty(tmp_path: Path, content: str):
    pose = tmp_path / "empty.sdf"
    pose.write_text(content, encoding="utf-8")

    with pytest.raises(FileParsingError, match=r"empty"):
        LigandParser().parse(pose)


def test_empty_and_truncated_mol2_are_diagnosed(tmp_path: Path):
    empty = tmp_path / "empty.mol2"
    empty.write_text("", encoding="utf-8")
    with pytest.raises(FileParsingError, match=r"empty.*@<TRIPOS>MOLECULE"):
        LigandParser().parse(empty)

    lines = _ETHANOL_MOL2.splitlines(keepends=True)
    trunc = tmp_path / "trunc.mol2"
    trunc.write_text("".join(lines[:9]), encoding="utf-8")
    with pytest.raises(FileParsingError, match=r"truncated.*expected 3 atom"):
        LigandParser().parse(trunc)

    with pytest.raises(FileParsingError, match=r"truncated.*expected 3 atom"):
        parse_generic_pose(trunc, 1)


def test_ligand_parser_preserves_pdbqt_specific_file_parsing_error(tmp_path: Path):
    bad_pdbqt = tmp_path / "no_smiles.pdbqt"
    bad_pdbqt.write_text(
        "ATOM      1  C   LIG L   1       0.000   0.000   0.000  1.00  0.00     0.000 C\n",
        encoding="utf-8",
    )
    with pytest.raises(FileParsingError, match="REMARK SMILES"):
        LigandParser().parse(bad_pdbqt)


def test_multi_molecule_mol2_parses_first_record_without_tripping_on_second(tmp_path: Path):
    multi = tmp_path / "multi.mol2"
    multi.write_text(_ETHANOL_MOL2 + "\n" + _ETHANOL_MOL2, encoding="utf-8")
    lig = LigandParser().parse(multi)
    assert lig.heavy_atom_count == 3


def test_sdf_with_broken_first_record_and_valid_second_record_loads_second(tmp_path: Path):
    broken_then_good = (
        "bad\n  RDKit\n\n"
        "  2  1  0  0  0  0  0  0  0  0999 V2000\n"
        "not_valid_atom_line\n"
        "$$$$\n"
        + _ETHANOL_SDF
    )
    sdf = tmp_path / "second_good.sdf"
    sdf.write_text(broken_then_good, encoding="utf-8")
    lig = LigandParser().parse(sdf)
    assert lig.heavy_atom_count == 3
