"""Unit tests for warning when ProteinParser drops in-chain modified polymer HETATM residues."""
from __future__ import annotations

import logging

from dock2md.parser import ProteinParser


def _pdb_with_mse() -> str:
    return (
        "ATOM      1  N   TYR A 234       0.000   0.000   0.000  1.00 20.00           N  \n"
        "ATOM      2  CA  TYR A 234       1.458   0.000   0.000  1.00 20.00           C  \n"
        "HETATM    3  N   MSE A 235       2.500   1.000   0.000  1.00 20.00           N  \n"
        "HETATM    4  SE  MSE A 235       3.800   1.500   0.000  1.00 20.00          SE  \n"
        "ATOM      5  N   GLU A 236       5.000   0.000   0.000  1.00 20.00           N  \n"
        "END\n"
    )


def test_protein_parser_warns_when_stripping_modified_polymer_hetatm(tmp_path, caplog):
    pdb = tmp_path / "rec_mse.pdb"
    pdb.write_text(_pdb_with_mse(), encoding="utf-8")

    with caplog.at_level(logging.WARNING, logger="dock2md.parser"):
        protein = ProteinParser(include_hetatm=False).parse(pdb)

    assert len(protein.atoms) == 3
    assert any(
        "skipped 1 modified polymer HETATM residue(s)" in r.message
        and "MSE A:235" in r.message
        and "--include-hetatm" in r.message
        for r in caplog.records
    )


def test_protein_parser_does_not_warn_when_include_hetatm_true(tmp_path, caplog):
    pdb = tmp_path / "rec_mse.pdb"
    pdb.write_text(_pdb_with_mse(), encoding="utf-8")

    with caplog.at_level(logging.WARNING, logger="dock2md.parser"):
        protein = ProteinParser(include_hetatm=True).parse(pdb)

    assert len(protein.atoms) == 5
    assert not any("modified polymer HETATM" in r.message for r in caplog.records)


def test_protein_parser_does_not_warn_for_ordinary_water_hetatm(tmp_path, caplog):
    pdb = tmp_path / "rec_hoh.pdb"
    pdb.write_text(
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 20.00           N  \n"
        "HETATM    2  O   HOH A 101       5.000   5.000   5.000  1.00 20.00           O  \n"
        "END\n",
        encoding="utf-8",
    )

    with caplog.at_level(logging.WARNING, logger="dock2md.parser"):
        protein = ProteinParser(include_hetatm=False).parse(pdb)

    assert len(protein.atoms) == 1
    assert not any("modified polymer HETATM" in r.message for r in caplog.records)


def test_protein_parser_handles_short_modified_hetatm_line_without_index_error(tmp_path, caplog):
    pdb = tmp_path / "rec_short_mse.pdb"
    pdb.write_text(
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 20.00           N  \n"
        "HETATM    2  N   MSE\n"
        "END\n",
        encoding="utf-8",
    )

    with caplog.at_level(logging.WARNING, logger="dock2md.parser"):
        protein = ProteinParser(include_hetatm=False).parse(pdb)

    assert len(protein.atoms) == 1
    assert any("MSE -:" in r.message for r in caplog.records)
