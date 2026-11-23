"""DD-472: a supported metal under a residue name the receptor filter does not recognise is refused, not dropped.

DD-456 left three silent drops open (its "Open, not introduced by this change" list): a supported element
under an unrecognised residue name (`ZN2` with element ZN, `CAL` with element CA), a metal with no element
column (`MO` with a blank column), and, for `md prepare`, a drop that is only logged. The first two are closed
here at the same gate and under the same `metal_site.policy`. The third is not changed.
"""
from __future__ import annotations

import logging

import pytest

from dock2md.md_receptor_extraction import filter_out_ligand_lines, scan_metal_ions
from dock2md.metal_coordination import (
    POLICY_ACKNOWLEDGE,
    UnsupportedMetalError,
    gate_structure,
)

_CYS = (
    "ATOM      1  N   CYS A  25       0.000   0.000   0.000  1.00  0.00           N\n"
    "ATOM      2  CA  CYS A  25       1.458   0.000   0.000  1.00  0.00           C\n"
    "ATOM      3  C   CYS A  25       2.009   1.420   0.000  1.00  0.00           C\n"
    "ATOM      4  O   CYS A  25       1.251   2.390   0.000  1.00  0.00           O\n"
    "ATOM      5  CB  CYS A  25       1.988  -0.773  -1.199  1.00  0.00           C\n"
    "ATOM      6  SG  CYS A  25       3.788  -0.773  -1.199  1.00  0.00           S\n"
    "TER       7      CYS A  25\n"
)


def _het(serial, atom, resname, resnum, x, element):
    return (
        f"HETATM{serial:5d} {atom:<4s} {resname:>3s} A{resnum:4d}    "
        f"{x:8.3f}{-0.773:8.3f}{-1.199:8.3f}  1.00  0.00          {element:>2s}\n"
    )


def _write(tmp_path, hetatm):
    path = tmp_path / "complex.pdb"
    path.write_text(_CYS + hetatm + "END\n")
    return path


@pytest.mark.parametrize("resname, atom, element", [("ZN2", "ZN", "ZN"), ("CAL", "CA", "CA"), ("MG2", "MG", "MG")])
def test_a_supported_element_under_an_unrecognised_name_is_flagged(resname, atom, element):
    lines = (_CYS + _het(10, atom, resname, 201, 4.0, element)).splitlines(keepends=True)
    preserved, unsupported = scan_metal_ions(lines)
    assert preserved == []
    assert [(m["residue"], m["element"]) for m in unsupported] == [(resname, element)]


@pytest.mark.parametrize("resname, atom, element", [("ZN2", "ZN", "ZN"), ("CAL", "CA", "CA")])
def test_the_gate_refuses_it_by_default_and_names_the_rename(tmp_path, resname, atom, element):
    path = _write(tmp_path, _het(10, atom, resname, 201, 4.0, element))
    with pytest.raises(UnsupportedMetalError) as excinfo:
        gate_structure(path)
    message = str(excinfo.value)
    assert f"{resname} A:201" in message
    assert "rename the residue to that name" in message
    assert "metal_site.policy: acknowledge" in message


def test_acknowledge_proceeds_for_it_and_says_the_ion_is_dropped(tmp_path, caplog):
    path = _write(tmp_path, _het(10, "ZN", "ZN2", 201, 4.0, "ZN"))
    with caplog.at_level(logging.WARNING):
        assert gate_structure(path, policy=POLICY_ACKNOWLEDGE) == []
    text = " ".join(record.getMessage() for record in caplog.records)
    assert "ZN2" in text and "dropped" in text


def test_a_blank_element_is_read_from_a_symbol_named_residue(tmp_path):
    lines = (_CYS + _het(10, "MO", "MO", 201, 4.0, "")).splitlines(keepends=True)
    preserved, unsupported = scan_metal_ions(lines)
    assert preserved == []
    assert [(m["residue"], m["element"], m.get("element_inferred")) for m in unsupported] == [("MO", "MO", True)]
    with pytest.raises(UnsupportedMetalError):
        gate_structure(_write(tmp_path, _het(10, "MO", "MO", 201, 4.0, "")))


def test_a_blank_element_is_not_guessed_from_an_ambiguous_atom_name():
    # An atom named CA in a residue called UNK may be a C-alpha: not read as calcium.
    lines = (_CYS + _het(10, "CA", "UNK", 201, 4.0, "")).splitlines(keepends=True)
    _, unsupported = scan_metal_ions(lines)
    assert unsupported == []


@pytest.mark.parametrize("resname, element", [("ZN", "ZN"), ("CA", "CA"), ("MG", "MG"), ("NA", "NA")])
def test_recognised_residue_names_are_still_kept_and_do_not_trigger(tmp_path, resname, element):
    path = _write(tmp_path, _het(10, element, resname, 201, 4.0, element))
    assert gate_structure(path) == []  # kept by name, no ligand to coordinate: nothing to refuse
    lines = path.read_text().splitlines(keepends=True)
    preserved, unsupported = scan_metal_ions(lines)
    assert [m["residue"] for m in preserved] == [resname]
    assert unsupported == []
    assert any(line.startswith("HETATM") for line in filter_out_ligand_lines(lines))


def test_the_shared_filter_still_only_drops_it(tmp_path):
    lines = (_CYS + _het(10, "ZN", "ZN2", 201, 4.0, "ZN")).splitlines(keepends=True)
    kept = filter_out_ligand_lines(lines)
    assert not any(line.startswith("HETATM") for line in kept)
