"""DD-477: a CHARMM ion name with a blank element column is read like a symbol-named residue (DD-472).

DD-472 refuses a supported metal under an unrecognised residue name when the element column says which metal
it is (`ZN2` with element ZN) and when the residue is named like the element (`MO`). A CHARMM-style name with a
blank element column (`SOD`, `CAL`) fell between the two: dropped with only an INFO line, although the same ion
written with its element column is refused. The nine three-letter names the CHARMM36 port defines for a metal ion
now give their element when the column is blank, so the same record gets the same outcome either way.
"""
from __future__ import annotations

import logging

import pytest

from dock2md.md_receptor_extraction import filter_out_ligand_lines, scan_metal_ions, scan_stripped_heteroatoms
from dock2md.metal_coordination import POLICY_ACKNOWLEDGE, UnsupportedMetalError, gate_structure
from tests.unit.test_dd472_ion_name_gap import _CYS, _het, _write

# (residue, atom as CHARMM writes it, element)
CHARMM_IONS = [
    ("SOD", "SOD", "NA"), ("POT", "POT", "K"), ("CAL", "CAL", "CA"), ("CES", "CES", "CS"),
    ("LIT", "LIT", "LI"), ("RUB", "RUB", "RB"), ("BAR", "BAR", "BA"), ("ZN2", "ZN", "ZN"), ("CD2", "CD", "CD"),
]


@pytest.mark.parametrize("resname, atom, element", CHARMM_IONS)
def test_a_blank_element_is_read_from_the_charmm_ion_name(resname, atom, element):
    lines = (_CYS + _het(10, atom, resname, 201, 4.0, "")).splitlines(keepends=True)
    preserved, unsupported = scan_metal_ions(lines)
    assert preserved == []
    (found,) = unsupported
    assert (found["residue"], found["element"]) == (resname, element)
    assert found["element_inferred"] is True and found["element_from_name"] == resname


@pytest.mark.parametrize("resname, atom, element", CHARMM_IONS)
def test_the_same_record_gets_the_same_outcome_with_or_without_the_element_column(resname, atom, element):
    blank = scan_metal_ions((_CYS + _het(10, atom, resname, 201, 4.0, "")).splitlines(keepends=True))
    written = scan_metal_ions((_CYS + _het(10, atom, resname, 201, 4.0, element)).splitlines(keepends=True))
    assert [(m["residue"], m["element"]) for m in blank[1]] == [(m["residue"], m["element"]) for m in written[1]]
    assert blank[0] == written[0] == []


@pytest.mark.parametrize("resname, atom, element", [("SOD", "SOD", "NA"), ("CAL", "CAL", "CA"), ("ZN2", "ZN", "ZN")])
def test_the_gate_refuses_it_by_default_and_names_the_rename(tmp_path, resname, atom, element):
    path = _write(tmp_path, _het(10, atom, resname, 201, 4.0, ""))
    with pytest.raises(UnsupportedMetalError) as excinfo:
        gate_structure(path)
    message = str(excinfo.value)
    assert f"{resname} A:201" in message
    assert f"rename the residue to that name" in message and element in message
    assert "metal_site.policy: acknowledge" in message


def test_acknowledge_proceeds_and_the_warning_says_why(tmp_path, caplog):
    path = _write(tmp_path, _het(10, "SOD", "SOD", 201, 4.0, ""))
    with caplog.at_level(logging.WARNING):
        assert gate_structure(path, policy=POLICY_ACKNOWLEDGE) == []
        filter_out_ligand_lines(path.read_text().splitlines(keepends=True))
    text = " ".join(record.getMessage() for record in caplog.records)
    assert "no element column" in text and "CHARMM ion name" in text and "dropped" in text


def test_an_atom_named_neither_like_the_residue_nor_the_element_is_not_guessed():
    lines = (_CYS + _het(10, "XX", "SOD", 201, 4.0, "")).splitlines(keepends=True)
    _, unsupported = scan_metal_ions(lines)
    assert unsupported == []


def test_a_multi_atom_residue_with_a_charmm_name_is_not_an_ion():
    two = _het(10, "SOD", "SOD", 201, 4.0, "") + _het(11, "O1", "SOD", 201, 5.0, "")
    _, unsupported = scan_metal_ions((_CYS + two).splitlines(keepends=True))
    assert unsupported == []


def test_chloride_is_not_a_metal_and_is_still_only_stripped():
    lines = (_CYS + _het(10, "CLA", "CLA", 201, 4.0, "")).splitlines(keepends=True)
    _, unsupported = scan_metal_ions(lines)
    assert unsupported == []
    stripped = scan_stripped_heteroatoms(lines, None, unsupported=unsupported)
    assert [(s["residue"], s["classification"]) for s in stripped] == [("CLA", "other")]


def test_a_charmm_gui_style_ion_written_as_an_atom_record_is_not_seen_by_this_scanner():
    # CHARMM-GUI writes everything, ions included, as ATOM records (the repository's real fixtures
    # have no HETATM at all). This scanner reads HETATM only, so DD-477 does not touch them; the
    # filter keeps every ATOM line and DD-471's name check decides what pdb2gmx may build.
    atom_record = _het(10, "SOD", "SOD", 201, 4.0, "").replace("HETATM", "ATOM  ", 1)
    lines = (_CYS + atom_record).splitlines(keepends=True)
    assert scan_metal_ions(lines) == ([], [])
    assert any(line.startswith("ATOM") and " SOD " in line for line in filter_out_ligand_lines(lines))


@pytest.mark.parametrize("resname", ["MG", "ZN", "CA", "NA"])
def test_recognised_residue_names_are_unchanged(tmp_path, resname):
    path = _write(tmp_path, _het(10, resname, resname, 201, 4.0, ""))
    assert gate_structure(path) == []
    preserved, unsupported = scan_metal_ions(path.read_text().splitlines(keepends=True))
    assert [m["residue"] for m in preserved] == [resname] and unsupported == []


def test_the_shared_filter_still_only_drops_it():
    lines = (_CYS + _het(10, "SOD", "SOD", 201, 4.0, "")).splitlines(keepends=True)
    assert not any(line.startswith("HETATM") for line in filter_out_ligand_lines(lines))
