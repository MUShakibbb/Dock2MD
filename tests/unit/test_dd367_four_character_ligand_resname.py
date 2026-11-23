"""
test_dd367_four_character_ligand_resname.py

DD-367 (finding F-M1 of the 0142946 qualification): the OpenFF route names the ligand residue `MOL0`
(Interchange). The per-frame PDB handed to PLIP holds three characters of residue name, so PLIP
reported `MOL:X:164` and the ligand-site ownership check, which compared the full topology name,
refused the whole dataset: MD completed and analysis exited 1.
"""

from __future__ import annotations

import pytest

from dock2md.trajectory_interactions import _ligand_own_sites

SITES = {"MOL:X:164": "ligand", "HIE:A:57": "protein", "ZN:A:300": "zinc"}


def test_a_four_character_name_selects_the_site_plip_keyed_on_three():
    assert _ligand_own_sites(SITES, "MOL0") == {"MOL:X:164": "ligand"}


@pytest.mark.parametrize("name", ["JZ4", "MOL", "LIG"])
def test_names_of_three_characters_or_fewer_are_unchanged(name):
    sites = {f"{name}:A:1": "x", "HIE:A:57": "protein"}
    assert _ligand_own_sites(sites, name) == {f"{name}:A:1": "x"}


def test_a_name_that_matches_no_site_selects_nothing():
    assert _ligand_own_sites(SITES, "ABC0") == {}


def test_without_a_ligand_name_every_site_is_kept():
    assert _ligand_own_sites(SITES, None) == SITES


def test_open_babel_reads_a_four_character_residue_name_as_three(tmp_path):
    """
    The premise of the fix, measured where PLIP gets it: MDAnalysis writes all four characters of
    `MOL0` into the per-frame PDB (spilling into the chain column), and Open Babel, which PLIP reads
    the file with, reads the residue name as `MOL`. The truncation is the reader's.
    """
    ob = pytest.importorskip("openbabel.openbabel")
    line = "ATOM      1  C1  MOL0X 164       0.000   0.000   0.000  1.00  0.00           C\nEND\n"
    conversion = ob.OBConversion()
    conversion.SetInFormat("pdb")
    molecule = ob.OBMol()
    assert conversion.ReadString(molecule, line)
    assert [residue.GetName() for residue in ob.OBResidueIter(molecule)] == ["MOL"]
