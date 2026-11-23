"""
test_restraint_generation.py

Pure-Python coverage for `restraint_generation.py`'s text-only
functions (`rewrite_posres_itp_force_constant`,
`insert_posres_lig_include`) -- no GROMACS binary needed, matching
this project's established split (unit tests never invoke real gmx;
`generate_posres_ligand`'s real `make_ndx`/`genrestr` subprocess
sequence needs a real system and belongs in
`tests/integration/`, not here).
"""

from __future__ import annotations

import pytest

from dock2md.exceptions import SimulationError
from dock2md.restraint_generation import (
    insert_posres_lig_include,
    rewrite_posres_itp_force_constant,
)

_POSRE_ITP = """; Position restraints
[ position_restraints ]
; atom  type      fx      fy      fz
     1     1    1000    1000    1000
     2     1    1000    1000    1000
     3     1    1000    1000    1000
"""

_SYSTEM_TOP = """#include "forcefield.itp"

; ligand parameters
#include "ligand.itp"

[ system ]
Test
"""


def test_rewrite_posres_itp_force_constant_updates_all_rows(tmp_path):
    itp = tmp_path / "posre.itp"
    itp.write_text(_POSRE_ITP)

    out = rewrite_posres_itp_force_constant(itp, 2000.0, tmp_path / "posre_w1.itp")
    text = out.read_text()

    assert "1000" not in text
    assert text.count("2000.0") == 9  # 3 rows x 3 columns
    # atom index / type columns must survive unchanged.
    assert "     1     1" in text
    assert "     3     1" in text


def test_rewrite_posres_itp_force_constant_zero_is_a_real_value(tmp_path):
    """DD-157 §5: k=0 is a real, valid window (restraint_release_w3) --
    never treated as 'no restraint file', only as fc=0 in the same file."""

    itp = tmp_path / "posre.itp"
    itp.write_text(_POSRE_ITP)

    out = rewrite_posres_itp_force_constant(itp, 0.0, tmp_path / "posre_w3.itp")
    text = out.read_text()

    assert "[ position_restraints ]" in text
    assert text.count("0.0") == 9


def test_rewrite_posres_itp_force_constant_never_edits_in_place(tmp_path):
    itp = tmp_path / "posre.itp"
    itp.write_text(_POSRE_ITP)

    rewrite_posres_itp_force_constant(itp, 2000.0, tmp_path / "posre_w1.itp")

    assert itp.read_text() == _POSRE_ITP


def test_rewrite_posres_itp_force_constant_refuses_missing_section(tmp_path):
    itp = tmp_path / "posre.itp"
    itp.write_text("; no position restraints section here\n")

    with pytest.raises(SimulationError, match="position_restraints"):
        rewrite_posres_itp_force_constant(itp, 2000.0, tmp_path / "out.itp")


def test_insert_posres_lig_include_anchors_after_ligand_include(tmp_path):
    top = tmp_path / "system.top"
    top.write_text(_SYSTEM_TOP)

    out = insert_posres_lig_include(top, "ligand.itp", "posre_Ligand.itp", tmp_path)
    text = out.read_text()

    assert '#include "ligand.itp"' in text
    ligand_pos = text.index('#include "ligand.itp"')
    posres_pos = text.index("#ifdef POSRES_LIG")
    assert posres_pos > ligand_pos
    assert '#include "posre_Ligand.itp"' in text
    assert text.index("#endif") > posres_pos


def test_insert_posres_lig_include_never_edits_in_place(tmp_path):
    top = tmp_path / "system.top"
    top.write_text(_SYSTEM_TOP)

    insert_posres_lig_include(top, "ligand.itp", "posre_Ligand.itp", tmp_path)

    assert top.read_text() == _SYSTEM_TOP


def test_insert_posres_lig_include_refuses_missing_anchor(tmp_path):
    top = tmp_path / "system.top"
    top.write_text('#include "forcefield.itp"\n[ system ]\nTest\n')

    with pytest.raises(SimulationError, match="ligand.itp"):
        insert_posres_lig_include(top, "ligand.itp", "posre_Ligand.itp", tmp_path)
