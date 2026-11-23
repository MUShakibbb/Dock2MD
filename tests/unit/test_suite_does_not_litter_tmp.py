"""
The test suite keeps every temp directory out of the machine's real /tmp.

A single fast-suite run used to leave about 300 `dock2md_*` working
directories there (tests that bypass the code which deletes them, and one that
simulates a crash on purpose). See the note in `tests/conftest.py`.
"""

from __future__ import annotations

import os
import tempfile
from pathlib import Path

from dock2md.run_engine.preparation import _prepare_chunk
from dock2md.ligand_preparer import LigandCandidate


def test_the_temp_directory_is_the_per_session_folder():
    assert Path(tempfile.gettempdir()).name.startswith("dock2md_pytest_")
    assert Path(os.environ["TMPDIR"]) == Path(tempfile.gettempdir())


def test_working_directories_land_in_the_session_folder():
    # `_prepare_chunk` creates one `dock2md_run_ligand_*` workspace per
    # candidate and leaves deleting it to the pipeline -- exactly the shape of
    # the tests that leaked. (The real /tmp is not compared before and after:
    # CI and other runs on the same machine write there concurrently.)
    candidate = LigandCandidate(
        identifier="X", id_source="user_supplied", original_format="smiles", smiles="CCO",
    )
    session = Path(tempfile.gettempdir())
    before = len(list(session.glob("dock2md_run_ligand_*")))
    _prepare_chunk([(0, candidate)], _FailingPreparer(), None)
    created = list(session.glob("dock2md_run_ligand_*"))
    assert len(created) == before + 1
    assert all(path.parent == session for path in created)


class _FailingPreparer:
    def prepare(self, candidate):
        from dock2md.exceptions import LigandPreparationError

        raise LigandPreparationError("not needed: only the workspace matters here")
