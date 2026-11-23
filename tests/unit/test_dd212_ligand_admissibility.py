"""
test_dd212_ligand_admissibility.py

DD-212: DD-054D's structural exclusions applied to the SELECTED ligand
residue, independently of how it was selected.

Pure file I/O -- no GROMACS, no RDKit.
"""

from __future__ import annotations

import pytest

from dock2md.receptor_ligand_extraction import (
    LigandAdmissibilityError,
    assert_selected_ligand_admissible,
)

# A ligand written as HETATM, the ordinary Dock2MD convention.
_PROTEIN = (
    "ATOM      1  N   MET A   1       5.561 -15.963  -8.933  1.00 16.19           N  \n"
    "ATOM      2  CA  CYS A 145       7.044 -15.926  -8.982  1.00 15.51           C  \n"
    "ATOM      3  SG  CYS A 145       8.000 -15.000  -9.000  1.00 15.51           S  \n"
)
_HETATM_LIGAND = (
    "HETATM  100  C1  LIG A 401       1.000   1.000   1.000  1.00  0.00           C  \n"
    "HETATM  101  C2  LIG A 401       2.000   1.000   1.000  1.00  0.00           C  \n"
)

# CHARMM-GUI's convention: the ligand is a plain ATOM record, which the
# HETATM-based auto-detector cannot see at all. DD-110/DD-105 exist for
# this case and it must keep working.
_CHARMM_GUI = (
    "ATOM      1  N   MET P   1       5.561 -15.963  -8.933  1.00 16.19      PROA\n"
    "ATOM      2  CA  MET P   1       7.044 -15.926  -8.982  1.00 15.51      PROA\n"
    "ATOM      3  C1  LIG H   1       1.000   1.000   1.000  1.00  0.00      HETA\n"
    "ATOM      4  C2  LIG H   1       2.000   1.000   1.000  1.00  0.00      HETA\n"
)


def _write(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


def test_an_ordinary_non_covalent_ligand_is_admissible(tmp_path):
    path = _write(tmp_path, "complex.pdb", _PROTEIN + _HETATM_LIGAND + "END\n")
    assert assert_selected_ligand_admissible(path, "LIG") is None


def test_a_charmm_gui_atom_record_ligand_is_admissible(tmp_path):
    """
    The load-bearing case. The explicit-resname short-circuit exists
    because this ligand is invisible to HETATM-based auto-detection --
    so the admissibility check must NOT route through that detection.
    """

    path = _write(tmp_path, "step1_pdbreader.pdb", _CHARMM_GUI + "END\n")
    assert assert_selected_ligand_admissible(path, "LIG") is None


def test_a_covalent_ligand_is_refused_via_link(tmp_path):
    """
    The DD-212 defect itself: before this, naming a covalent ligand
    explicitly built an MD system by tearing the bond, silently.
    """

    link = "LINK         SG  CYS A 145                 C1  LIG A 401     1555   1555  1.80\n"
    path = _write(tmp_path, "covalent.pdb", _PROTEIN + link + _HETATM_LIGAND + "END\n")

    with pytest.raises(LigandAdmissibilityError, match="covalently connected"):
        assert_selected_ligand_admissible(path, "LIG")


def test_a_covalent_ligand_is_refused_via_conect(tmp_path):
    """Real depositions declare the same bond either way -- both must be seen."""

    conect = "CONECT    3  100\n"
    path = _write(tmp_path, "covalent2.pdb", _PROTEIN + _HETATM_LIGAND + conect + "END\n")

    with pytest.raises(LigandAdmissibilityError, match="covalently connected"):
        assert_selected_ligand_admissible(path, "LIG")


def test_a_covalent_atom_record_ligand_is_also_refused(tmp_path):
    """
    The generalization that mattered: `_find_covalently_linked_keys`
    keyed on a HETATM-vs-ATOM split, so a covalent bond on an
    ATOM-record ligand was invisible to it by construction.
    """

    charmm_protein = (
        "ATOM      1  N   MET P   1       5.561 -15.963  -8.933  1.00 16.19      PROA\n"
        "ATOM      2  SG  CYS P 145       8.000 -15.000  -9.000  1.00 15.51      PROA\n"
    )
    ligand = "ATOM      3  C1  LIG H   1       1.000   1.000   1.000  1.00  0.00      HETA\n"
    link = "LINK         SG  CYS P 145                 C1  LIG H   1     1555   1555  1.80\n"
    path = _write(tmp_path, "cg_covalent.pdb", charmm_protein + link + ligand + "END\n")

    with pytest.raises(LigandAdmissibilityError, match="covalently connected"):
        assert_selected_ligand_admissible(path, "LIG")


def test_multi_model_is_refused(tmp_path):
    text = (
        "MODEL        1\n" + _PROTEIN + _HETATM_LIGAND + "ENDMDL\n"
        "MODEL        2\n" + _PROTEIN + _HETATM_LIGAND + "ENDMDL\nEND\n"
    )
    path = _write(tmp_path, "multimodel.pdb", text)

    with pytest.raises(LigandAdmissibilityError, match="MODEL records"):
        assert_selected_ligand_admissible(path, "LIG")


def test_ligand_altloc_is_refused(tmp_path):
    """Which conformer to simulate is a scientific choice; picking one silently would hide it."""

    altloc = (
        "HETATM  100  C1 ALIG A 401       1.000   1.000   1.000  0.50  0.00           C  \n"
        "HETATM  101  C1 BLIG A 401       1.200   1.000   1.000  0.50  0.00           C  \n"
    )
    path = _write(tmp_path, "altloc.pdb", _PROTEIN + altloc + "END\n")

    with pytest.raises(LigandAdmissibilityError, match="alternate location"):
        assert_selected_ligand_admissible(path, "LIG")


def test_a_biolip_artifact_ligand_stays_admissible(tmp_path):
    """
    DD-110 exists because VAL-004/1RA2's folate is BioLiP-excluded and is
    nonetheless the deliberate validation ligand. DD-212 must not
    re-break that: the BioLiP list answers "is this the ligand you
    meant?", which an explicit selector has already answered.
    """

    fol = (
        "HETATM  100  C1  FOL A 401       1.000   1.000   1.000  1.00  0.00           C  \n"
    )
    path = _write(tmp_path, "fol.pdb", _PROTEIN + fol + "END\n")
    assert assert_selected_ligand_admissible(path, "FOL") is None


def test_a_missing_ligand_is_not_this_functions_error(tmp_path):
    """The caller's own 'ligand not found' message is clearer and already exists."""

    path = _write(tmp_path, "noligand.pdb", _PROTEIN + "END\n")
    assert assert_selected_ligand_admissible(path, "LIG") is None


def test_the_repos_own_real_derived_charmm_gui_fixture_stays_admissible(tmp_path):
    """
    Stronger than the synthetic case above: these are the exact records
    `test_md_receptor_extraction._CHARMM_GUI_STYLE_COMPLEX_TEXT` carries,
    whose comment records them as confirmed against a real CHARMM-GUI job
    (`charmm-gui/charmm-gui-8471736604/`) -- copied literally rather than
    imported, so this test does not depend on another test module being
    importable. If DD-212 had routed explicit resnames back through
    HETATM-based auto-detection, this would fail, which is precisely the
    regression the separation exists to avoid.
    """

    real_derived = (
        "ATOM      1  N   MET P   1       5.561 -15.963  -8.933  1.00 16.19      PROA\n"
        "ATOM      2  CA  MET P   1       7.044 -15.926  -8.982  0.50 15.51      PROA\n"
        "ATOM      3  C1  LIG H   1       1.000   1.000   1.000  1.00  0.00      HETA\n"
        "ATOM      4  O1  LIG H   1       2.000   2.000   2.000  1.00  0.00      HETA\n"
        "END\n"
    )

    path = _write(tmp_path, "step1_pdbreader.pdb", real_derived)
    assert assert_selected_ligand_admissible(path, "LIG") is None


def test_a_qualified_chain_resname_resnum_selector_is_honoured(tmp_path):
    """
    DD-109's qualified form. The admissibility check must use the same
    selector grammar as every other selection site -- two modules
    disagreeing about what identifies a residue is how the same ligand
    gets selected differently by two entry points.
    """

    link = "LINK         SG  CYS A 145                 C1  LIG A 401     1555   1555  1.80\n"
    path = _write(tmp_path, "qualified.pdb", _PROTEIN + link + _HETATM_LIGAND + "END\n")

    with pytest.raises(LigandAdmissibilityError, match="covalently connected"):
        assert_selected_ligand_admissible(path, "A:LIG:401")
