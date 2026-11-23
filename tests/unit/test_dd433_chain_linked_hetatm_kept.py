"""
test_dd433_chain_linked_hetatm_kept.py

DD-433 (found by negative control NEG-005, DD-430): complex mode's receptor filter dropped every
non-metal HETATM residue, including modified residues bonded into the chain. A selenomethionine
vanished silently as residue 1, and mid-chain DD-311 then refused the receptor as a deposit gap. A
HETATM residue bonded into the chain is now kept for a system to simulate; a docking receptor
(validate-docking) still removes it, because Meeko cannot prepare selenium, and says so.
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path

import pytest

from dock2md.md_receptor_extraction import (
    chain_linked_hetatm_residues,
    derive_protein_only_receptor,
    filter_out_ligand_lines,
)

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "validation"))
from negative.cases import write_full_selenomethionine_complexes  # noqa: E402


def _lines(path):
    return path.read_text().splitlines(keepends=True)


def _residues(lines):
    return [
        (line[17:20], line[22:26].strip())
        for line in lines
        if line.startswith(("ATOM", "HETATM"))
    ]


def test_a_mid_chain_and_an_n_terminal_mse_are_recognised_as_chain_residues(tmp_path):
    mid, nterm = write_full_selenomethionine_complexes(tmp_path)
    assert chain_linked_hetatm_residues(_lines(mid)) == {("A", "MSE", "2")}
    assert chain_linked_hetatm_residues(_lines(nterm)) == {("A", "MSE", "2")}


def test_the_ligand_and_a_residue_after_ter_are_not_chain_residues(tmp_path):
    mid, _ = write_full_selenomethionine_complexes(tmp_path)
    lines = _lines(mid)
    # Put a TER between ALA 1 and MSE 2: the bond is no longer read across it.
    split = [l for l in lines if not l.startswith("TER")]
    index = next(i for i, l in enumerate(split) if l[17:20] == "MSE")
    broken = split[:index] + ["TER\n"] + split[index:]
    linked = chain_linked_hetatm_residues(broken)
    assert ("A", "LIG", "301") not in linked
    assert linked == {("A", "MSE", "2")}  # still bonded to ALA 3 on the other side

    isolated = [l for l in broken if not (l.startswith("ATOM") and l[22:26].strip() == "3")]
    assert chain_linked_hetatm_residues(isolated) == set()


def test_complex_mode_keeps_the_residue_and_names_it(tmp_path, caplog):
    mid, nterm = write_full_selenomethionine_complexes(tmp_path)
    for complex_path in (mid, nterm):
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger="dock2md.md_receptor_extraction"):
            receptor = derive_protein_only_receptor(
                complex_path, complex_path.with_suffix(".rec.pdb"), ligand_resname="LIG",
            )
        residues = _residues(_lines(receptor))
        assert ("MSE", "2") in residues and ("LIG", "301") not in residues
        assert "Keeping MSE A:2" in caplog.text


def test_a_docking_receptor_still_removes_it_with_a_warning(tmp_path, caplog):
    mid, _ = write_full_selenomethionine_complexes(tmp_path)
    with caplog.at_level(logging.WARNING, logger="dock2md.md_receptor_extraction"):
        kept = filter_out_ligand_lines(_lines(mid), "LIG", keep_chain_residues=False)
    assert ("MSE", "2") not in _residues(kept)
    assert "Removing MSE A:2 from the docking receptor" in caplog.text
    assert "MSE to MET" in caplog.text


_PEPTIDOMIMETIC = (
    "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\n"
    "ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00  0.00           C\n"
    "ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00  0.00           C\n"
    "TER\n"
    # Chain I: an ACE cap peptide-bonded (1.33 A) to the ligand residue.
    "HETATM   10  C   ACE I   1      20.000  10.000   0.000  1.00  0.00           C\n"
    "HETATM   11  O   ACE I   1      19.400  11.000   0.000  1.00  0.00           O\n"
    "HETATM   12  CH3 ACE I   1      18.500  10.000   0.000  1.00  0.00           C\n"
    "HETATM   13  N   LIG I   2      21.330  10.000   0.000  1.00  0.00           N\n"
    "HETATM   14  CA  LIG I   2      22.000  11.200   0.000  1.00  0.00           C\n"
    "HETATM   15  C1  LIG I   2      23.400  11.200   0.000  1.00  0.00           C\n"
    "TER\nEND\n"
)


def test_a_ligand_bonded_to_a_hetatm_cap_is_removed_not_kept(tmp_path, caplog):
    # DD-433 addendum: both residues are chain-linked. The selected ligand must still
    # be removed (and not announced as kept), or it is in the receptor AND extracted.
    path = tmp_path / "peptidomimetic.pdb"
    path.write_text(_PEPTIDOMIMETIC)
    assert chain_linked_hetatm_residues(_lines(path)) == {("I", "ACE", "1"), ("I", "LIG", "2")}
    with caplog.at_level(logging.WARNING, logger="dock2md.md_receptor_extraction"):
        receptor = derive_protein_only_receptor(path, tmp_path / "rec.pdb", ligand_resname="LIG")
    residues = {resname for resname, _ in _residues(_lines(receptor))}
    assert "LIG" not in residues and "ACE" in residues
    assert "Keeping LIG" not in caplog.text and "Keeping ACE I:1" in caplog.text


def test_a_ligand_bonded_to_a_hetatm_cap_is_refused_as_covalent(tmp_path):
    # The same file reaches DD-432 first in md run / md prepare / prepare-complex:
    # the cap is protein there too, so the bond refuses the extraction outright.
    from dock2md.receptor_ligand_extraction import (
        LigandAdmissibilityError,
        assert_selected_ligand_admissible,
    )

    path = tmp_path / "peptidomimetic.pdb"
    path.write_text(_PEPTIDOMIMETIC)
    with pytest.raises(LigandAdmissibilityError, match="from protein atom ACE I 1 C,"):
        assert_selected_ligand_admissible(path, "LIG")


def test_non_chain_heteroatoms_are_still_stripped(tmp_path):
    mid, _ = write_full_selenomethionine_complexes(tmp_path)
    lines = _lines(mid)
    water = "HETATM  950  O   HOH A 401      30.000  30.000  30.000  1.00  0.00           O\n"
    kept = filter_out_ligand_lines(lines[:-1] + [water, "END\n"], "LIG")
    names = {resname for resname, _ in _residues(kept)}
    assert "HOH" not in names and "LIG" not in names and "MSE" in names


# ==========================================================
# Issue #566: backbone coordinates that do not parse are reported
# ==========================================================


def _backbone_line(record, serial, name, resname, resseq, x):
    return (f"{record:<6}{serial:5d} {name:<4s} {resname:>3s} A{resseq:4d}    "
            f"{x:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00          {name[0]:>2s}\n")


def test_unparseable_backbone_coordinates_are_reported_not_silently_skipped(caplog):
    # ALA(1) - MSE(2, HETATM) - GLY(3), peptide bonds 1.3 A: MSE is a chain residue.
    good = [
        _backbone_line("ATOM", 1, "N", "ALA", 1, 0.0), _backbone_line("ATOM", 2, "C", "ALA", 1, 1.5),
        _backbone_line("HETATM", 3, "N", "MSE", 2, 2.8), _backbone_line("HETATM", 4, "C", "MSE", 2, 4.3),
        _backbone_line("ATOM", 5, "N", "GLY", 3, 5.6), _backbone_line("ATOM", 6, "C", "GLY", 3, 7.1),
    ]
    assert chain_linked_hetatm_residues(good) == {("A", "MSE", "2")}

    bad = list(good)
    for i in (2, 3):  # both MSE backbone atoms: the link cannot be tested on either side
        bad[i] = bad[i][:30] + "  xx.xxx" + bad[i][38:]
    with caplog.at_level(logging.WARNING, logger="dock2md.md_receptor_extraction"):
        linked = chain_linked_hetatm_residues(bad)
    assert linked == set()  # the residue is no longer recognised as a chain residue ...
    assert "peptide link cannot be tested" in caplog.text and "MSE" in caplog.text  # ... and that is no longer silent
