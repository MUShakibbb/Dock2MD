"""
DD-297: one file name per compound, unique across a flat folder.

The per-compound directory that used to guarantee uniqueness (DD-058F2) is
gone, so the NAME must. Duplicate identifiers (DD-045) are only one way two
compounds can want the same name.
"""

from __future__ import annotations

import pytest

from dock2md.exceptions import WriterError
from dock2md.ligand_preparer import LigandCandidate
from dock2md.run_engine.file_stems import assign_file_stems, with_file_stems


def test_plain_identifiers_are_kept_case_preserved():
    assert assign_file_stems(["S0001", "Aspirin", "CHEMBL25"]) == ["S0001", "Aspirin", "CHEMBL25"]


def test_every_member_of_a_duplicate_group_gets_its_index_none_keeps_the_bare_name():
    assert assign_file_stems(["A", "B", "A"]) == ["A__0", "B", "A__2"]


def test_identifiers_that_differ_only_in_case_are_a_group():
    # `Abc` and `abc` are one file on a case-insensitive filesystem (a D: mount).
    assert assign_file_stems(["Abc", "abc"]) == ["Abc__0", "abc__1"]


def test_identifiers_that_sanitise_alike_are_a_group():
    assert assign_file_stems(["CHEMBL 25", "CHEMBL_25"]) == ["CHEMBL_25__0", "CHEMBL_25__1"]


def test_identifiers_cut_to_the_same_80_characters_are_a_group():
    long_a, long_b = "x" * 80 + "AAA", "x" * 80 + "BBB"
    stems = assign_file_stems([long_a, long_b])
    assert stems == ["x" * 80 + "__0", "x" * 80 + "__1"]


def test_a_real_identifier_that_looks_like_a_generated_suffix_is_refused_not_overwritten():
    with pytest.raises(WriterError, match="silently overwrite"):
        assign_file_stems(["foo__1", "foo", "foo"])


def test_the_refusal_names_the_colliding_compounds():
    with pytest.raises(WriterError) as info:
        assign_file_stems(["foo__1", "foo", "foo"])
    assert "foo__1" in str(info.value.found)


def test_the_same_library_gives_the_same_names_every_time():
    # Resume reads the same library again; names must not move.
    library = ["B", "A", "B", "c", "C"]
    assert assign_file_stems(library) == assign_file_stems(list(library))


def test_with_file_stems_sets_the_stem_on_each_candidate_in_order():
    candidates = [
        LigandCandidate(identifier=i, id_source="user_supplied", original_format="smiles", smiles="CCO")
        for i in ("A", "B", "A")
    ]
    assert [c.file_stem for c in with_file_stems(candidates)] == ["A__0", "B", "A__2"]
    assert all(c.file_stem is None for c in candidates)  # candidates are immutable; originals untouched
