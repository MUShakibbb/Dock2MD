from __future__ import annotations

import shutil
import tempfile
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any, Iterator, Optional, Sequence

from ..docking_runner import LigandBatchRequest
from ..exceptions import DockingRunnerError, LigandPreparationError
from ..ligand_preparer import LigandCandidate, LigandPreparer, PreparedLigand
from ..writer import sanitize_identifier_for_filesystem

def _stage_docking_ready_pdbqt(source_pdbqt: Path, workspace: Path, identifier: str) -> Path:
    """
    DD-092: place an already-docking-ready ligand PDBQT into the
    per-compound workspace, unchanged, so the docking runner's
    `execute()` consumes it exactly like a freshly Meeko-prepared one --
    same workspace layout, so retention (`native_ligand_path.parent`)
    behaves identically. A copy (not a move/symlink) keeps the user's
    original file untouched. `sanitize_identifier_for_filesystem`
    guards the workspace path component, same as `prepare_ligand`.
    """

    import shutil

    if not source_pdbqt.is_file():
        raise DockingRunnerError(
            f"Docking-ready PDBQT '{source_pdbqt}' for '{identifier}' is not a readable file."
        )
    safe_identifier = sanitize_identifier_for_filesystem(identifier)
    staged = workspace / f"{safe_identifier}.pdbqt"
    shutil.copy2(source_pdbqt, staged)
    return staged


@dataclass(frozen=True, slots=True)
class CandidatePreparation:
    """
    DD-126: everything one candidate's preparation produced, ready to
    hand to `_execute_candidate_pipeline`.

    Exactly one of two states: prepared (`prepared` +
    `native_ligand_path` set, `failure` None) or failed (`failure` and
    `failure_stage` set). `workspace` is always set and always this
    candidate's OWN directory, never a shared one -- retention
    (`--keep-prepared-inputs`) preserves it verbatim, so it must
    contain this candidate's files and nothing else (invariant I-8).

    Preparation is passed explicitly, as data, rather than through
    worker-process state: the chunk is a scheduling detail, and hiding
    it in mutable process-local globals would make the most
    concurrency-sensitive path in the codebase depend on invisible
    ordering. Explicit data also composes -- a future cache, prefetch
    or distributed preparation produces this same object.
    """

    workspace: Path
    prepared: Optional[PreparedLigand] = None
    native_ligand_path: Optional[Path] = None
    failure_stage: Optional[str] = None
    failure: Optional[Exception] = None


def _prepare_chunk(
    items: Sequence[tuple[int, LigandCandidate]],
    ligand_preparer: LigandPreparer,
    runner,
) -> dict[int, CandidatePreparation]:
    """
    DD-126: prepare a whole chunk of candidates, amortizing the docking
    engine's per-process ligand-preparation startup across all of them
    (~1.55 s per ligand for the Meeko engines) instead of paying it
    once per ligand.

    Three stages, each preserving per-candidate failure isolation:

    1. every candidate gets its own workspace, exactly as the
       unbatched path does;
    2. RDKit-level preparation (`LigandPreparer`) runs per candidate --
       it is in-process, has no startup cost to amortize, and already
       isolates failures;
    3. the engine-native conversion runs ONCE for the whole chunk via
       `runner.prepare_ligands`, which returns a per-candidate result:
       a path, or that candidate's own error.

    A candidate that already carries a docking-ready PDBQT (DD-092)
    skips preparation entirely and is staged individually -- it never
    joins the batch, because there is nothing to prepare.

    Chunk membership carries no meaning beyond "these ligands shared
    one subprocess launch". Nothing here or downstream may read it as
    data (DD-126 invariant I-3/I-4).
    """

    preparations: dict[int, CandidatePreparation] = {}
    batch: list[LigandBatchRequest] = []
    #
    # Pre-0.5.0 P5: every directory this call creates, so one that raises
    # part-way cannot leak the ones already made. On success the returned
    # preparations own their workspaces (the pipeline removes each one in
    # its own `finally`); on an unexpected exception nothing was returned, so
    # nobody else knows these exist. `BaseException`, because a
    # KeyboardInterrupt in a long chunk leaked them the same way.
    #
    created_workspaces: list[Path] = []

    try:
        for candidate_index, candidate in items:
            workspace = Path(tempfile.mkdtemp(prefix="dock2md_run_ligand_"))
            created_workspaces.append(workspace)

            if candidate.docking_ready_pdbqt is not None:
                try:
                    staged = _stage_docking_ready_pdbqt(
                        candidate.docking_ready_pdbqt, workspace, candidate.identifier,
                    )
                except DockingRunnerError as exc:
                    preparations[candidate_index] = CandidatePreparation(
                        workspace=workspace,
                        failure_stage="engine_native_preparation", failure=exc,
                    )
                    continue
                preparations[candidate_index] = CandidatePreparation(
                    workspace=workspace, prepared=None, native_ligand_path=staged,
                )
                continue

            try:
                prepared = ligand_preparer.prepare(candidate)
            except LigandPreparationError as exc:
                preparations[candidate_index] = CandidatePreparation(
                    workspace=workspace, failure_stage="ligand_preparation", failure=exc,
                )
                continue

            preparations[candidate_index] = CandidatePreparation(
                workspace=workspace, prepared=prepared,
            )
            batch.append(LigandBatchRequest(
                candidate_index=candidate_index, ligand=prepared, workspace=workspace,
            ))

        if batch:
            for candidate_index, outcome in runner.prepare_ligands(batch).items():
                existing = preparations[candidate_index]
                if isinstance(outcome, Exception):
                    preparations[candidate_index] = replace(
                        existing, failure_stage="engine_native_preparation", failure=outcome,
                    )
                else:
                    preparations[candidate_index] = replace(
                        existing, native_ligand_path=outcome,
                    )
    except BaseException:
        for leaked in created_workspaces:
            shutil.rmtree(leaked, ignore_errors=True)
        raise

    return preparations


def _iter_chunks(
    items: Sequence[Any], chunk_size: int,
) -> "Iterator[Sequence[Any]]":
    """
    DD-126: split into consecutive runs of at most `chunk_size`,
    preserving order and never padding a short final chunk -- a
    5-ligand run does one call for 5 ligands, not one for 32.
    """

    if chunk_size < 1:
        raise ValueError(f"chunk_size must be >= 1, got {chunk_size!r}")
    for start in range(0, len(items), chunk_size):
        yield items[start:start + chunk_size]
