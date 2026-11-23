"""
DD-109's qualified ligand selector, `CHAIN:RESNAME:RESNUM`, against
`select_ligand_lines`.

The interface accepted that grammar long before this function parsed
it. `select_ligand_lines` compared the whole selector string against
the three-character residue-name column, so a qualified token could
never match anything, and the two ways that failed were opposite:

  * One copy of the ligand (VAL-010, 4EY7/E20): zero lines selected, so
    `Chem.MolFromPDBBlock` returned None and RDKit raised a
    `Boost.Python.ArgumentError` from inside `Chem.RemoveHs` -- a crash
    several frames away from its cause.
  * Two copies (VAL-003, 1IEP/STI): the caller fell back to the bare
    residue name, both copies matched, and their records concatenated
    into one molecule of twice the atom count. No error at all.

A fix verified at a single arity would leave the other standing, which
is why every behaviour here is asserted at both. The fixtures are
written inline rather than read from the corpus: `validation/` belongs
to another session, and these tests must keep working when a corpus
asset is re-materialized.
"""

from __future__ import annotations

import pytest

from dock2md.ligand_chemistry_restoration import (
    LigandDetectionError,
    select_ligand_lines,
)
from dock2md.md_receptor_extraction import filter_out_ligand_lines


def _het(serial: int, name: str, resname: str, chain: str, resnum: int, x: float) -> str:
    return (
        f"HETATM{serial:>5d} {name:<4s} {resname:>3s} {chain}{resnum:>4d}    "
        f"{x:>8.3f}{0.0:>8.3f}{0.0:>8.3f}  1.00  0.00           C\n"
    )


ONE_COPY = (
    "ATOM      1  N   ALA A   1      10.000  10.000  10.000  1.00 0.00           N\n"
    + _het(2, "C1", "E20", "A", 604, 20.0)
    + _het(3, "C2", "E20", "A", 604, 21.0)
    + "END\n"
)

TWO_COPIES = (
    "ATOM      1  N   ALA A   1      10.000  10.000  10.000  1.00 0.00           N\n"
    + _het(2, "C1", "STI", "A", 201, 20.0)
    + _het(3, "C2", "STI", "A", 201, 21.0)
    + _het(4, "C1", "STI", "B", 202, 40.0)
    + _het(5, "C2", "STI", "B", 202, 41.0)
    + "END\n"
)


def test_qualified_selector_selects_the_single_copy():
    """The VAL-010 regression: this returned zero lines and crashed RDKit."""

    lines = select_ligand_lines(ONE_COPY, "A:E20:604")
    assert len(lines) == 2
    assert {line[21] for line in lines} == {"A"}


def test_qualified_selector_selects_exactly_one_of_two_copies():
    """
    The VAL-003 regression, and the reason arity matters. Each copy has
    to be reachable on its own; selecting both is the silent corruption.
    """

    for chain, resnum in (("A", 201), ("B", 202)):
        lines = select_ligand_lines(TWO_COPIES, f"{chain}:STI:{resnum}")
        assert len(lines) == 2
        assert {line[21] for line in lines} == {chain}


def test_bare_name_refuses_to_concatenate_two_copies():
    """
    A bare name matching more than one residue used to return every
    matching line, which the caller handed to RDKit as a single
    molecule of twice the atom count. The auto-detect path already
    refused this; the explicit-override path did not.
    """

    with pytest.raises(LigandDetectionError) as excinfo:
        select_ligand_lines(TWO_COPIES, "STI")
    message = str(excinfo.value)
    assert "A:STI:201" in message and "B:STI:202" in message
    assert "CHAIN:RESNAME:RESNUM" in message


def test_bare_name_still_works_for_a_single_copy():
    """
    The bare form is not deprecated -- CHARMM-GUI complexes rely on it,
    and refusing it wholesale would break them.
    """

    assert len(select_ligand_lines(ONE_COPY, "E20")) == 2


def test_bare_name_selects_charmm_gui_atom_records():
    """
    A CHARMM-GUI `step1_pdbreader.pdb` writes its ligand as plain
    `ATOM`, not `HETATM`. That branch is why the selector matches on
    residue name at all, so widening the function must not narrow it
    to HETATM.
    """

    charmm_gui = (
        "ATOM      1  N   ALA A   1      10.000  10.000  10.000  1.00 0.00           N\n"
        "ATOM      2  C1  JZ4 A 155      20.000   0.000   0.000  1.00 0.00           C\n"
        "ATOM      3  C2  JZ4 A 155      21.000   0.000   0.000  1.00 0.00           C\n"
        "END\n"
    )
    lines = select_ligand_lines(charmm_gui, "JZ4")
    assert len(lines) == 2
    assert all(line.startswith("ATOM") for line in lines)


def test_chainless_qualified_form_is_accepted():
    assert len(select_ligand_lines(ONE_COPY, "E20:604")) == 2


def test_chainless_qualified_form_refuses_when_ambiguous_across_chains():
    """
    `RESNAME:RESNUM` cannot disambiguate two chains that share a residue
    number -- it must refuse rather than pick one.
    """

    same_resnum = (
        _het(1, "C1", "STI", "A", 201, 20.0)
        + _het(2, "C1", "STI", "B", 201, 40.0)
    )
    with pytest.raises(LigandDetectionError, match="ambiguous"):
        select_ligand_lines(same_resnum, "STI:201")


def test_no_match_reports_what_the_complex_actually_contains():
    """A mistyped selector should name the alternatives, not only fail."""

    with pytest.raises(LigandDetectionError) as excinfo:
        select_ligand_lines(ONE_COPY, "A:E20:999")
    assert "A:E20:604" in str(excinfo.value)


def test_malformed_residue_number_is_refused_as_such():
    with pytest.raises(LigandDetectionError, match="not an integer"):
        select_ligand_lines(ONE_COPY, "A:E20:six-oh-four")


def test_default_none_still_selects_every_hetatm():
    """
    The default branch is Dock2MD's own convention and is untouched:
    every HETATM, no residue-name filtering.
    """

    assert len(select_ligand_lines(TWO_COPIES, None)) == 4


#
# The receptor side. Selecting the ligand and removing the ligand are
# two halves of one operation, and `filter_out_ligand_lines` did not
# speak the qualified grammar even after `select_ligand_lines` learned
# it -- which made the fix above briefly WORSE than the defect it
# repaired, converting a loud crash into a silently duplicated ligand.
# Both functions now read one predicate; these tests are what says so.
#

CHARMM_GUI_ATOM_LIGAND = [
    "ATOM      1  N   ALA A   1      10.000  10.000  10.000  1.00 0.00           N",
    "ATOM      2  C1  JZ4 A 155      20.000   0.000   0.000  1.00 0.00           C",
    "ATOM      3  C2  JZ4 A 155      21.000   0.000   0.000  1.00 0.00           C",
]


@pytest.mark.parametrize("selector", ["JZ4", "A:JZ4:155", "JZ4:155"])
def test_receptor_derivation_strips_an_atom_record_ligand_for_every_selector_form(selector):
    """
    The real silent-duplication case. A CHARMM-GUI `step1_pdbreader.pdb`
    writes its ligand as plain `ATOM`, so the residue-name match is the
    ONLY thing that removes it -- the blanket non-metal HETATM strip
    cannot help. With the qualified form unparsed here, the ligand was
    extracted as the ligand and kept in the receptor, and the prepared
    system carried it twice with no error raised anywhere.
    """

    kept = filter_out_ligand_lines(CHARMM_GUI_ATOM_LIGAND, selector)
    assert [line[17:20].strip() for line in kept] == ["ALA"]


@pytest.mark.parametrize("selector", ["E20", "A:E20:604", "E20:604"])
def test_selection_and_removal_partition_the_complex(selector):
    """
    The invariant that makes the two halves one operation: every atom
    record is in exactly one of the two outputs. Asserted across the
    selector forms because the forms are precisely where they diverged.
    """

    lines = ONE_COPY.splitlines()
    selected = {line.rstrip("\n") for line in select_ligand_lines(ONE_COPY, selector)}
    kept = set(filter_out_ligand_lines(lines, selector))

    assert not (selected & kept), "a line counted as both ligand and receptor"
    atom_records = {line for line in lines if line.startswith(("ATOM", "HETATM"))}
    assert selected | (kept & atom_records) == atom_records


def test_removal_takes_only_the_named_copy_when_two_are_present():
    """
    Arity again, on the receptor side. Stripping both copies would be as
    wrong as keeping both -- the un-named copy belongs to the receptor.
    Written with `ATOM` records because a `HETATM` copy is removed by the
    non-metal HETATM rule regardless, which would hide the behaviour
    under test.
    """

    lines = [
        "ATOM      1  N   ALA A   1      10.000  10.000  10.000  1.00 0.00           N",
        "ATOM      2  C1  STI A 201      20.000   0.000   0.000  1.00 0.00           C",
        "ATOM      3  C1  STI B 202      40.000   0.000   0.000  1.00 0.00           C",
    ]
    kept = filter_out_ligand_lines(lines, "A:STI:201")
    assert [line[21] for line in kept] == ["A", "B"]
    assert [line[17:20].strip() for line in kept] == ["ALA", "STI"]


def test_removal_reports_a_malformed_selector_rather_than_silently_keeping_everything():
    """
    A selector this function cannot parse must not degrade to "matches
    nothing" -- that is exactly the shape of the original defect, and it
    leaves the ligand in the receptor without a word.
    """

    with pytest.raises(LigandDetectionError, match="not an integer"):
        filter_out_ligand_lines(CHARMM_GUI_ATOM_LIGAND, "A:JZ4:one-five-five")
