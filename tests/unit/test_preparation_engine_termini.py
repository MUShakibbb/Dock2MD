"""
test_preparation_engine_termini.py

DD-123: pure-Python validation of `_parse_terminus_menus`/
`_choose_terminus_index` -- no real `gmx pdb2gmx` needed, these only
parse/choose from already-captured text. The real end-to-end fix
(never trusting `pdb2gmx`'s own automatic terminus selection for
CHARMM/CGenFF-port force fields) was verified separately against a
real receptor (VAL-007's own CHARMM-GUI 3HTB/JZ4 job) -- see
`docs/DESIGN_DECISIONS.md` DD-123.
"""

from __future__ import annotations

import pytest

from dock2md.exceptions import PreparationError
from dock2md.preparation_engine import _choose_terminus_index, _parse_terminus_menus

# A real, verbatim excerpt of `gmx pdb2gmx -ter`'s own stdout, captured
# against VAL-007's real CHARMM-GUI receptor -- this is the exact
# collision DD-123 fixes: index 0 ("MET1") is an unrelated CGenFF
# ether-fragment terminal patch, not a real protein N-terminus.
_REAL_MET_START_MENU = """\
Identified residue MET1 as a starting terminus.

Identified residue ASN163 as a ending terminus.
Select start terminus type for MET-1
 0: MET1
 1: NH3+
 2: NH2
 3: HYD1
 4: 5TER
 5: 5MET
 6: 5PHO
 7: 5POM
 8: None
Start terminus MET-1: MET1
Select end terminus type for ASN-163
 0: COO-
 1: COOH
 2: CT2
 3: CT1
 4: HYD2
 5: MET2
 6: 3TER
 7: None
End terminus ASN-163: COO-
"""


def test_parse_terminus_menus_finds_both_real_menus():
    menus = _parse_terminus_menus(_REAL_MET_START_MENU)
    assert len(menus) == 2
    assert menus[0]["kind"] == "start"
    assert menus[0]["label"] == "MET-1"
    assert menus[0]["options"] == [
        (0, "MET1"), (1, "NH3+"), (2, "NH2"), (3, "HYD1"),
        (4, "5TER"), (5, "5MET"), (6, "5PHO"), (7, "5POM"), (8, "None"),
    ]
    assert menus[1]["kind"] == "end"
    assert menus[1]["label"] == "ASN-163"


def test_parse_terminus_menus_returns_empty_list_for_unrelated_text():
    assert _parse_terminus_menus("Total charge 6.000 e\n") == []


def test_choose_terminus_index_prefers_nh3_over_the_colliding_index_zero():
    """
    DD-123's own real regression case: index 0 ('MET1') is pdb2gmx's
    own automatic (wrong) choice, an unrelated CGenFF ether-fragment
    patch that happens to collide with residue name 'MET'. The
    standard, correct protein N-terminus ('NH3+') must be chosen
    instead, by name, never by index.
    """

    menus = _parse_terminus_menus(_REAL_MET_START_MENU)
    assert _choose_terminus_index(menus[0]) == 1  # NH3+, not 0 (MET1)


def test_choose_terminus_index_picks_coo_minus_for_the_c_terminus():
    menus = _parse_terminus_menus(_REAL_MET_START_MENU)
    assert _choose_terminus_index(menus[1]) == 0  # COO-, already the safe/correct choice


def test_choose_terminus_index_prefers_glycine_specific_patch_when_offered():
    menu = {"kind": "start", "label": "GLY-1", "options": [(0, "GLY-NH3+"), (1, "NH3+"), (2, "None")]}
    assert _choose_terminus_index(menu) == 0


def test_choose_terminus_index_prefers_proline_specific_patch_when_offered():
    """
    Proline's ring nitrogen cannot take a third hydrogen the way a
    plain primary amine can -- CHARMM36's dedicated 'PRO-NH2+' patch is
    chemically required here, not merely preferred for tidiness.
    """

    menu = {"kind": "start", "label": "PRO-1", "options": [(0, "NH3+"), (1, "PRO-NH2+"), (2, "None")]}
    assert _choose_terminus_index(menu) == 1


def test_choose_terminus_index_raises_when_no_standard_patch_is_offered():
    menu = {"kind": "start", "label": "WEIRD-1", "options": [(0, "5TER"), (1, "HYD1")]}
    with pytest.raises(PreparationError, match="standard terminus patches"):
        _choose_terminus_index(menu)
