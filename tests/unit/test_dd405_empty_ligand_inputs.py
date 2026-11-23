"""
DD-405: a ligand file that holds no compound is refused with a Dock2MD
error, never a Python traceback or a run that "succeeds" with nothing
docked.

Before: a zero-byte SDF raised RDKit's bare OSError and an empty or
non-xlsx workbook a BadZipFile (both tracebacks); an empty `.smi`, or a
`.csv`/`.tsv`/`.xlsx` with a header and no rows, gave zero candidates, so
`dock2md run` exited 0 with a header-only interactions.csv. The directory
loader already refused a ligand-free folder (DD-108); the file loaders now
agree with it. RunEngine itself still accepts an empty candidate list, the
DD-054B/DD-055A behaviour its own tests rely on.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import pytest

from dock2md.exceptions import LigandPreparationError
from dock2md.ligand_preparer import discover_ligand_candidates


@pytest.mark.parametrize("name, content, match", [
    ("empty.sdf", b"", "holds no compound \\(the file is empty\\)"),
    ("empty.smi", b"", "holds no compound \\(no SMILES line\\)"),
    ("blank_lines.smiles", b"\n  \n", "holds no compound \\(no SMILES line\\)"),
    ("header_only.csv", b"smiles,id\n", "holds no compound \\(a header and no rows\\)"),
    ("header_only.tsv", b"smiles\tid\n", "holds no compound \\(a header and no rows\\)"),
    ("not_a_workbook.xlsx", b"", "could not be read as an .xlsx workbook"),
    ("blank.sdf", b"\n", "Malformed SDF record 1"),                 # unchanged
    ("empty.mol2", b"", "no '@<TRIPOS>MOLECULE' record"),           # unchanged
])
def test_a_ligand_file_with_no_compound_is_refused(tmp_path, name, content, match):
    path = tmp_path / name
    path.write_bytes(content)
    with pytest.raises(LigandPreparationError, match=match):
        discover_ligand_candidates(path)


def test_a_header_only_workbook_is_refused(tmp_path):
    openpyxl = pytest.importorskip("openpyxl")
    workbook = openpyxl.Workbook()
    workbook.active.append(["smiles", "id"])
    path = tmp_path / "header_only.xlsx"
    workbook.save(path)
    with pytest.raises(LigandPreparationError, match="has a header and no rows"):
        discover_ligand_candidates(path)


def test_files_with_compounds_still_load(tmp_path):
    (tmp_path / "one.smi").write_text("CCO ethanol\n")
    (tmp_path / "one.csv").write_text("smiles,id\nCCO,ethanol\n")
    assert [c.identifier for c in discover_ligand_candidates(tmp_path / "one.smi")] == ["ethanol"]
    assert [c.identifier for c in discover_ligand_candidates(tmp_path / "one.csv")] == ["ethanol"]


def test_the_refusal_carries_a_fix(tmp_path):
    (tmp_path / "empty.smi").write_bytes(b"")
    with pytest.raises(LigandPreparationError) as caught:
        discover_ligand_candidates(tmp_path / "empty.smi")
    assert caught.value.fix_suggestion and "ligands" in caught.value.fix_suggestion


def test_an_empty_file_in_a_ligand_folder_is_skipped_and_said(tmp_path, caplog):
    """DD-405 review: one stray empty file must not refuse a whole folder;
    it held no compound, so skipping it loses none."""
    folder = tmp_path / "ligands"
    folder.mkdir()
    (folder / "ethanol.smi").write_text("CCO\n")
    (folder / "stray.smi").write_bytes(b"")
    (folder / "stray.sdf").write_bytes(b"")              # .csv tables are not read from folders (DD-108)
    with caplog.at_level("WARNING"):
        candidates = discover_ligand_candidates(folder)
    assert [c.identifier for c in candidates] == ["ethanol"]
    assert sum("holds no compound" in record.getMessage() for record in caplog.records) == 2


def test_a_folder_of_only_empty_files_is_refused(tmp_path):
    folder = tmp_path / "ligands"
    folder.mkdir()
    (folder / "a.smi").write_bytes(b"")
    (folder / "b.sdf").write_bytes(b"")
    with pytest.raises(LigandPreparationError, match="all empty"):
        discover_ligand_candidates(folder)


def test_a_broken_file_in_a_folder_still_refuses_it(tmp_path):
    """Only 'no compound' is skipped; an unreadable file is still an error."""
    folder = tmp_path / "ligands"
    folder.mkdir()
    (folder / "ethanol.smi").write_text("CCO\n")
    (folder / "broken.sdf").write_text("\n")
    with pytest.raises(LigandPreparationError, match="Malformed SDF record"):
        discover_ligand_candidates(folder)


def test_the_no_compound_marker_does_not_change_the_class_name(tmp_path):
    """Run manifests record type(exc).__name__ (as with salt_rejection)."""
    (tmp_path / "empty.smi").write_bytes(b"")
    with pytest.raises(LigandPreparationError) as caught:
        discover_ligand_candidates(tmp_path / "empty.smi")
    assert type(caught.value).__name__ == "LigandPreparationError" and caught.value.no_compound
