"""
test_extract_ligand_residue_name.py

DD-068: pure-Python validation of `topology_merge.extract_ligand_residue_name`
-- no GROMACS binary needed. Both real `.itp` `[ atoms ]` column
layouts this project has actually seen (ACPYPE's `nr type resi res
atom ...`; CGenFF/`cgenff_charmm2gmx`'s `nr type resnr residue atom
...`) are exercised verbatim, copied from real files this project
generated during DD-068's own manual verification -- not invented
minimal examples.
"""

from __future__ import annotations

import pytest

from dock2md.exceptions import PreparationError
from dock2md.topology_merge import extract_ligand_residue_name

_ACPYPE_ITP = """\
; ligand_GMX.itp -- real ACPYPE output shape
[ moleculetype ]
;name            nrexcl
 ligand           3

[ atoms ]
;   nr  type  resi  res  atom  cgnr     charge      mass       ; qtot   bond_type
     1    o     1   MOL    O1    1    -0.520100     16.00000 ; qtot -0.520
     2   os     1   MOL    O2    2    -0.318900     16.00000 ; qtot -0.839
"""

_CGENFF_ITP = """\
; dpz.itp -- real cgenff_charmm2gmx output shape
[ moleculetype ]
; Name            nrexcl
DPZ                 3

[ atoms ]
;	 nr		  type	resnr residue  atom   cgnr	   charge		mass  typeB    chargeB		massB
; residue	 1 DPZ rtp DPZ q	qsum
     1      OG2D3      1    DPZ     O1      1     -0.344     15.999   ;
     2      OG301      1    DPZ     O2      2     -0.366     15.999   ;
"""

_NO_ATOMS_SECTION_ITP = """\
[ moleculetype ]
;name            nrexcl
 ligand           3
"""

_EMPTY_ATOMS_SECTION_ITP = """\
[ atoms ]
;   nr  type  resi  res  atom  cgnr     charge      mass
"""

_SHORT_ROW_ITP = """\
[ atoms ]
;   nr  type  resi
     1    o     1
"""


def test_extract_ligand_residue_name_acpype_shape(tmp_path):
    itp_path = tmp_path / "ligand_GMX.itp"
    itp_path.write_text(_ACPYPE_ITP)
    assert extract_ligand_residue_name(itp_path) == "MOL"


def test_extract_ligand_residue_name_cgenff_shape(tmp_path):
    itp_path = tmp_path / "dpz.itp"
    itp_path.write_text(_CGENFF_ITP)
    assert extract_ligand_residue_name(itp_path) == "DPZ"


def test_extract_ligand_residue_name_differs_from_moleculetype_name(tmp_path):
    """
    Real, confirmed asymmetry (DD-068 manual verification): ACPYPE's
    moleculetype name ('ligand') and its per-atom residue name ('MOL')
    are genuinely different strings -- this function must read the
    residue name, never the moleculetype name.
    """

    from dock2md.topology_merge import extract_moleculetype_name

    itp_path = tmp_path / "ligand_GMX.itp"
    itp_path.write_text(_ACPYPE_ITP)
    assert extract_moleculetype_name(itp_path) == "ligand"
    assert extract_ligand_residue_name(itp_path) == "MOL"


def test_extract_ligand_residue_name_no_atoms_section_raises(tmp_path):
    itp_path = tmp_path / "no_atoms.itp"
    itp_path.write_text(_NO_ATOMS_SECTION_ITP)
    with pytest.raises(PreparationError, match="no '\\[ atoms \\]' section"):
        extract_ligand_residue_name(itp_path)


def test_extract_ligand_residue_name_empty_atoms_section_raises(tmp_path):
    itp_path = tmp_path / "empty_atoms.itp"
    itp_path.write_text(_EMPTY_ATOMS_SECTION_ITP)
    with pytest.raises(PreparationError, match="no real \\(non-comment\\) data row"):
        extract_ligand_residue_name(itp_path)


def test_extract_ligand_residue_name_short_row_raises(tmp_path):
    itp_path = tmp_path / "short_row.itp"
    itp_path.write_text(_SHORT_ROW_ITP)
    with pytest.raises(PreparationError, match="fewer than 4 columns"):
        extract_ligand_residue_name(itp_path)
