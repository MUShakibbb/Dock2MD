"""
Dependency use recorded in worker processes reaches the run's provenance.

Finding F1 of the 2026-11-12 fresh-install review: with `--workers` above 1,
`run_manifest.json` and `CITATION.txt` listed fewer tools than a one-worker run
of the same inputs, because `dependency_tracking` keeps its records per process
and a worker's records never reached the parent that writes the files.

What is pinned: taking a process's records clears them; merging follows the
same rules as `record_use` (counts add, "failed" wins, first version/detail
kept); and a real two-worker run ends with the workers' use recorded in the
parent. Pattern: `test_run_engine_broken_pool.py` (real pool, module-level
stand-ins that can be pickled).
"""

from __future__ import annotations

from pathlib import Path
import sys

import pytest

import dock2md.run_engine as run_engine_module
from dock2md.dependency_tracking import (
    DependencyUseEvent,
    get_used_dependencies,
    merge_dependency_events,
    record_external_use,
    record_use,
    reset_dependency_tracking,
    take_dependency_events,
)
from dock2md.docking_runner import PreparedReceptor
from dock2md.interaction_dataset import ProcessingSummaryRecord
from dock2md.ligand_preparer import LigandCandidate
from dock2md.run_engine import CompoundResult, RunEngine
from dock2md.utils import RunConfig
from dock2md.vina_runner import VinaRunner


@pytest.fixture(autouse=True)
def _clean_tracking():
    reset_dependency_tracking()
    yield
    reset_dependency_tracking()


# ---- recorder: take and merge ------------------------------------------------


def test_taking_events_returns_copies_and_clears_the_process_record():
    record_use("rdkit")
    record_use("rdkit")
    record_external_use("acpype", version="1.2", detail="gaff2")

    taken = {e.key: e for e in take_dependency_events()}

    assert get_used_dependencies() == {}
    assert taken["rdkit"].count == 2
    assert taken["acpype"].version == "1.2"
    taken["rdkit"].count = 99  # a taken event is a copy, not the live record
    assert get_used_dependencies() == {}


def test_merge_adds_counts_keeps_failed_and_the_first_version_and_detail():
    record_external_use("plip", version="3.0.0", detail="parent")
    merge_dependency_events([
        DependencyUseEvent(key="plip", version="9.9", status="failed", detail="worker", count=4),
        DependencyUseEvent(key="rdkit", version="2025.9", status="executed", count=2),
    ])

    used = get_used_dependencies()
    assert used["plip"].count == 5
    assert used["plip"].status == "failed"
    assert used["plip"].version == "3.0.0"
    assert used["plip"].detail == "parent"
    assert used["rdkit"].count == 2 and used["rdkit"].status == "executed"


def test_merge_into_an_empty_record_copies_and_tolerates_none():
    merge_dependency_events(None)
    assert get_used_dependencies() == {}
    source = DependencyUseEvent(key="openbabel", version="3.1.1", count=3)
    merge_dependency_events([source])
    source.count = 0
    assert get_used_dependencies()["openbabel"].count == 3


# ---- a real two-worker run ---------------------------------------------------


@pytest.fixture(autouse=True)
def _skip_box_receptor_overlap_check(monkeypatch):
    monkeypatch.setattr(
        "dock2md.run_engine.coordinator.require_box_encloses_receptor",
        lambda *a, **k: 0,
    )


_CANDIDATES = [
    LigandCandidate(identifier=f"CMPD{i}", id_source="synthetic_row_index",
                    original_format="smiles", smiles="CCO")
    for i in range(5)
]


def _used_plip_and_rdkit(candidate_index, candidate, *_args, **_kwargs) -> CompoundResult:
    """Module-level, so it can be pickled to a real worker process."""
    record_use("plip")
    record_use("rdkit")
    return CompoundResult(
        candidate_index=candidate_index, identifier=candidate.identifier,
        summary_record=ProcessingSummaryRecord(
            identifier=candidate.identifier, pose=1, cid=None, ligand_source="explicit_ligand",
            status="ok", interaction_count=0, chemistry_basis="reference_chemistry",
        ),
        interaction_records=(), ranking_row=None, funnel_deltas={"selected_compound_count": 1},
    )


def _chunk_used_plip_and_rdkit(items) -> list[CompoundResult]:
    from dock2md.run_engine.workers import _worker_execute_chunk

    prev = run_engine_module._worker_execute_one
    run_engine_module._worker_execute_one = _used_plip_and_rdkit
    try:
        return _worker_execute_chunk(items)
    finally:
        run_engine_module._worker_execute_one = prev


def _config(tmp_path: Path, workers: int) -> RunConfig:
    return RunConfig(
        receptor=tmp_path / "receptor.pdb", ligands="unused.sdf",
        csv_output=tmp_path / "out.csv", score_threshold=-7.0,
        box_center=(0.0, 0.0, 0.0), engine="vina", overwrite=True,
        runner_kwargs={"vina_bin": sys.executable}, workers=workers,
    )


def test_what_two_worker_processes_used_is_recorded_in_the_parent(monkeypatch, tmp_path):
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: _CANDIDATES)
    monkeypatch.setattr(run_engine_module, "_worker_execute_chunk", _chunk_used_plip_and_rdkit)
    monkeypatch.setattr(
        VinaRunner, "prepare_receptor",
        lambda self, receptor_path, workspace, box, flexible_residues=(): PreparedReceptor(
            path=workspace / "receptor.pdbqt"),
    )

    RunEngine(_config(tmp_path, workers=2)).run()

    used = get_used_dependencies()
    # The parent never called `record_use` itself: both entries come from the
    # workers. PLIP once per compound; RDKit at least once per compound (the
    # workers' own real ligand-preparation step records it as well).
    assert used["plip"].count == 5 and used["plip"].status == "executed"
    assert used["rdkit"].count >= 5
