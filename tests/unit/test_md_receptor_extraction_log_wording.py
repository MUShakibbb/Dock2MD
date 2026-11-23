"""
Log wording of `derive_protein_only_receptor` (pre-0.5.0 fix list, T8
findings F5 and F11):

- the altloc reduction (DD-436) logs one line per residue, not one per
  altloc atom (64 lines for the ten altloc residues of the 3HTB control);
- the INFO line for a stripped heteroatom residue says that a residue
  covalently attached to the protein (an N-glycan on asparagine) leaves
  with its link and the side chain is not rebuilt.
"""

from __future__ import annotations

import logging

from dock2md.md_receptor_extraction import derive_protein_only_receptor

_LOGGER = "dock2md.md_receptor_extraction"


def _atom(serial, name, resname, chain, resnum, x, altloc=" ", record="ATOM  "):
    return (
        f"{record}{serial:>5d} {name:<4}{altloc}{resname:>3} {chain}{str(resnum):>4} "
        f"  {x:>8.3f}{0.0:>8.3f}{0.0:>8.3f}{1.0:>6.2f}{0.0:>6.2f}          \n"
    )


def _two_altloc_atoms_in_one_residue() -> str:
    return (
        _atom(1, "N", "SER", "A", 1, 5.0)
        + _atom(2, "CB", "SER", "A", 1, 3.0, altloc="A")
        + _atom(3, "CB", "SER", "A", 1, 13.0, altloc="B")
        + _atom(4, "OG", "SER", "A", 1, 4.0, altloc="A")
        + _atom(5, "OG", "SER", "A", 1, 14.0, altloc="B")
        + "TER       6      SER A   1                                                      \n"
        + "END\n"
    )


def test_altloc_reduction_logs_one_line_per_residue(tmp_path, caplog):
    complex_pdb = tmp_path / "complex.pdb"
    complex_pdb.write_text(_two_altloc_atoms_in_one_residue())

    with caplog.at_level(logging.INFO, logger=_LOGGER):
        derive_protein_only_receptor(complex_pdb, tmp_path / "receptor.pdb")

    altloc_lines = [r.getMessage() for r in caplog.records if "ltloc" in r.getMessage()]
    per_residue = [m for m in altloc_lines if m.startswith("Altloc codes")]
    assert len(per_residue) == 1, altloc_lines
    assert "SER A:1" in per_residue[0]
    assert "2 atom(s)" in per_residue[0]
    assert "CB" in per_residue[0] and "OG" in per_residue[0]

    summary = [m for m in altloc_lines if m.startswith("Reduced")]
    assert len(summary) == 1, altloc_lines
    assert "2 altloc atom(s) in 1 residue(s)" in summary[0]
    assert "DD-436" in summary[0]


def test_stripped_heteroatom_message_covers_covalently_attached_residues(tmp_path, caplog):
    complex_pdb = tmp_path / "complex.pdb"
    complex_pdb.write_text(
        _atom(1, "N", "ASN", "A", 5, 5.0)
        + _atom(2, "ND2", "ASN", "A", 5, 6.0)
        + "TER       3      ASN A   5                                                      \n"
        + _atom(4, "C1", "NAG", "A", 301, 7.0, record="HETATM")
        + "END\n"
    )

    with caplog.at_level(logging.INFO, logger=_LOGGER):
        derive_protein_only_receptor(complex_pdb, tmp_path / "receptor.pdb")

    messages = [r.getMessage() for r in caplog.records]
    stripped = [m for m in messages if m.startswith("Stripping heteroatom residue NAG")]
    assert len(stripped) == 1, messages
    assert "covalently attached" in stripped[0]
    assert "glycan" in stripped[0]
    # The original sentence is kept.
    assert "re-added from the pose" in stripped[0]
