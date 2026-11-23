"""
DD-352, checked on a real receptor (EV-BENCH-252).

The DD-352 tests in `test_autobox_residues.py` use synthetic receptors. This
one uses the thrombin pocket fixture of DD-351, where residue 60 is a
leucine and Tyr60A, Pro60C, Trp60D and Lys60F share its number.
"""

from pathlib import Path

import pytest

from dock2md.exceptions import DockingRunnerError
from dock2md.reference_box import compute_residue_autobox

FIXTURE = Path(__file__).resolve().parents[1] / "fixtures" / "dd351_insertion_codes" / "thrombin_pocket_reflig.pdb"


def _heavy_atoms(resname: str, number: str) -> int:
    count = 0
    for line in FIXTURE.read_text().splitlines():
        if line.startswith("ATOM") and line[17:20] == resname and line[22:27].strip() == number:
            count += line[76:78].strip() != "H"
    return count


def test_a_bare_number_is_the_plain_residue_alone():
    plain = compute_residue_autobox(FIXTURE, ["H:60", "H:ASP189"], padding=4.0)
    named = compute_residue_autobox(FIXTURE, ["H:LEU60", "H:ASP189"], padding=4.0)
    assert plain.center == named.center and plain.size == named.size
    assert plain.provenance.atom_count == _heavy_atoms("LEU", "60") + _heavy_atoms("ASP", "189")


@pytest.mark.parametrize("selector,resname,number", [
    ("H:TRP60D", "TRP", "60D"), ("H:60D", "TRP", "60D"), ("H:TYR60A", "TYR", "60A"), ("H:ARG221A", "ARG", "221A"),
])
def test_an_inserted_residue_is_selected_by_its_own_atoms(selector, resname, number):
    box = compute_residue_autobox(FIXTURE, [selector, "H:ASP189"], padding=4.0)
    assert box.provenance.atom_count == _heavy_atoms(resname, number) + _heavy_atoms("ASP", "189")


def test_the_whole_loop_can_be_named_and_is_larger_than_residue_60():
    alone = compute_residue_autobox(FIXTURE, ["H:60", "H:ASP189"], padding=4.0)
    loop = compute_residue_autobox(FIXTURE, ["H:60", "H:60A", "H:60C", "H:60D", "H:60F", "H:ASP189"], padding=4.0)
    assert loop.provenance.atom_count > alone.provenance.atom_count
    assert loop.provenance.residues == ("H:60", "H:60A", "H:60C", "H:60D", "H:60F", "H:ASP189")


@pytest.mark.parametrize("selector,found", [("H:TRP60", "LEU"), ("H:TYR60D", "TRP")])
def test_a_name_that_belongs_to_a_neighbour_with_the_same_number_is_refused(selector, found):
    with pytest.raises(DockingRunnerError, match=rf"{selector} \(found {found}\)"):
        compute_residue_autobox(FIXTURE, [selector])
