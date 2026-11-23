"""
test_ligand_directory_input.py

Unit tests for DD-091: pointing `--ligands` (via
`discover_ligand_candidates`) at a DIRECTORY of per-molecule ligand
files and loading them as one combined library.

Uses `.smi` fixtures throughout -- `.smi` loading is RDKit-free and
fully deterministic, so these tests exercise the directory
orchestration (discovery, sorting, filename-aware identity, empty/
non-ligand handling) independently of any 3D toolchain.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.exceptions import LigandPreparationError
from dock2md.ligand_preparer import (
    discover_ligand_candidates,
    load_ligand_directory,
)


def _write(directory: Path, name: str, text: str) -> Path:
    path = directory / name
    path.write_text(text, encoding="utf-8")
    return path


# ==========================================================
# Directory dispatch + filename-aware identity
# ==========================================================


def test_directory_dispatches_through_discover(tmp_path):
    """A directory value is accepted by `discover_ligand_candidates`
    itself -- not only the standalone helper -- and yields the combined
    library."""
    _write(tmp_path, "a.smi", "CCO\n")
    _write(tmp_path, "b.smi", "CCC\n")

    candidates = discover_ligand_candidates(tmp_path)

    assert [c.smiles for c in candidates] == ["CCO", "CCC"]


def test_single_record_file_adopts_filename_stem(tmp_path):
    """A file with one unnamed record docks under the FILE's stem, not
    an anonymous row_1."""
    _write(tmp_path, "100003687_uff.smi", "CCO\n")

    (candidate,) = load_ligand_directory(tmp_path)

    assert candidate.identifier == "100003687_uff"
    assert candidate.id_source == "filename_stem"
    assert candidate.smiles == "CCO"


def test_embedded_name_wins_over_filename(tmp_path):
    """A record carrying its own name keeps it; the filename does not
    override a declared identity."""
    _write(tmp_path, "whatever.smi", "CCO aspirin\n")

    (candidate,) = load_ligand_directory(tmp_path)

    assert candidate.identifier == "aspirin"
    assert candidate.id_source == "user_supplied"


def test_multi_record_synthetic_ids_are_stem_prefixed(tmp_path):
    """Several unnamed records in one file stay unique across the
    directory via a `<stem>_row_<n>` prefix."""
    _write(tmp_path, "batch.smi", "CCO\nCCC\nCCCC\n")

    candidates = load_ligand_directory(tmp_path)

    assert [c.identifier for c in candidates] == [
        "batch_row_1", "batch_row_2", "batch_row_3",
    ]


def test_identifiers_unique_across_unnamed_single_files(tmp_path):
    """Two files that would each be `row_1` in isolation become distinct
    identities from their filenames -- no collision."""
    _write(tmp_path, "cid_1.smi", "CCO\n")
    _write(tmp_path, "cid_2.smi", "CCC\n")

    identifiers = [c.identifier for c in load_ligand_directory(tmp_path)]

    assert identifiers == ["cid_1", "cid_2"]
    assert len(set(identifiers)) == 2


# ==========================================================
# Ordering, filtering, and error handling
# ==========================================================


def test_files_loaded_in_sorted_order(tmp_path):
    """Discovery order is deterministic (filename-sorted), independent
    of filesystem enumeration order."""
    _write(tmp_path, "c.smi", "CCCC\n")
    _write(tmp_path, "a.smi", "CCO\n")
    _write(tmp_path, "b.smi", "CCC\n")

    identifiers = [c.identifier for c in load_ligand_directory(tmp_path)]

    assert identifiers == ["a", "b", "c"]


def test_non_ligand_files_are_ignored(tmp_path):
    """Stray non-ligand files in the folder are skipped, not parsed."""
    _write(tmp_path, "real.smi", "CCO\n")
    _write(tmp_path, "README.txt", "notes\n")
    _write(tmp_path, "notes.md", "# heading\n")

    candidates = load_ligand_directory(tmp_path)

    assert [c.identifier for c in candidates] == ["real"]


def test_empty_directory_is_a_hard_error(tmp_path):
    """An empty folder is a clear error, never a silent empty library."""
    with pytest.raises(LigandPreparationError) as excinfo:
        load_ligand_directory(tmp_path)
    assert "no ligand files" in str(excinfo.value)


def test_ligand_free_directory_is_a_hard_error(tmp_path):
    """A folder with only non-ligand files errors the same way."""
    _write(tmp_path, "README.txt", "notes\n")
    with pytest.raises(LigandPreparationError):
        load_ligand_directory(tmp_path)
