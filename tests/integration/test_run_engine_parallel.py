"""
test_run_engine_parallel.py

Real, end-to-end validation of DD-058D's parallel execution path
(`config.workers > 1`) against the real `~/E7/vina` binary and the
real, committed CID 3152 receptor fixture -- skipped when the binary
is unavailable, same convention as `test_run_engine.py`.

The central claim this file exists to verify empirically, not just by
code review: DD-058C's frozen determinism requirement -- "two
identical runs using 1 worker, 4 workers, ... must produce identical
final output, except runtime." A fixed `seed` (both RDKit's embedding
seed and Vina's own `--seed`) is required for this to be a meaningful
comparison at all: without a fixed Vina seed, even two SEQUENTIAL runs
of the same library would not produce identical scores, independent of
Dock2MD's own orchestration -- confirmed empirically (same seed,
`--cpu 1` vs `--cpu 4` vs `--cpu 0`) before writing this test, real
AutoDock Vina 1.2.7 IS bit-identical across different `--cpu` values
given the same `--seed`.
"""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from dock2md.exceptions import DockingRunnerError

import dock2md.run_engine as run_engine_module
from dock2md.run_engine import RunEngine
from dock2md.utils import RunConfig

# DD-086: real docking-execution (vina/smina/gnina/autodock4)
# tests -- real wall time, excluded from the fast, every-push CI job.
pytestmark = pytest.mark.slow

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"


def _require_vina(real_vina_bin):
    if real_vina_bin is None:
        pytest.skip("real vina binary not available")
    return real_vina_bin


@pytest.fixture
def cid3152_receptor() -> Path:
    return FIXTURES_DIR / "cid3152" / "receptor.pdbqt"


def _sliced_candidates(n):
    original = run_engine_module.discover_ligand_candidates

    def _sliced(*args, **kwargs):
        return original(*args, **kwargs)[:n]

    return _sliced


def test_real_parallel_execution_matches_sequential_output_exactly(
    tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor,
):
    """
    DD-058C's central determinism requirement, verified empirically:
    the SAME real library, docked with workers=1 vs workers=4, must
    produce byte-identical interactions.csv and interactions.summary.csv
    -- proving the parallel coordinator's reassemble-by-original-index
    write ordering (DD-058C's frozen per-artifact ordering table) and
    funnel/ranking accumulation genuinely don't depend on worker count
    or completion order, not just that they're intended to.
    """

    vina_bin = _require_vina(real_vina_bin)

    def _run(workers: int, out_name: str) -> tuple[str, str]:
        # One directory per run: a shared directory shares run_manifest.json,
        # which the second run must refuse to overwrite (#179).
        (tmp_path / out_name).mkdir()
        out_csv = tmp_path / out_name / f"{out_name}.csv"
        config = RunConfig(
            receptor=cid3152_receptor,
            ligands=str(FIXTURES_DIR / "ligand_library" / "smiles_library.csv"),
            csv_output=out_csv,
            score_threshold=0.0,  # lenient -- every real Vina score is negative and passes
            box_center=cid3152_docking_box.center,
            box_size=cid3152_docking_box.size,
            engine="vina",
            n_conformers=5,
            embedding_seed=42,
            runner_kwargs={"vina_bin": str(vina_bin), "exhaustiveness": 4, "seed": 42},
            overwrite=True,
            workers=workers,
        )
        original = run_engine_module.discover_ligand_candidates
        run_engine_module.discover_ligand_candidates = _sliced_candidates(4)
        try:
            RunEngine(config).run()
        finally:
            run_engine_module.discover_ligand_candidates = original
        summary_csv = out_csv.with_suffix(".summary.csv")
        return out_csv.read_text(), summary_csv.read_text()

    sequential_interactions, sequential_summary = _run(1, "sequential")
    parallel_interactions, parallel_summary = _run(4, "parallel")

    assert sequential_summary == parallel_summary
    assert sequential_interactions == parallel_interactions
    # Sanity: real work actually happened, this isn't two empty files.
    assert "CMPD1" in sequential_summary
    assert ",ok," in sequential_summary


def test_real_parallel_execution_all_compounds_processed(
    tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor,
):
    """Basic correctness: a workers>1 run doesn't silently drop or duplicate any compound."""

    vina_bin = _require_vina(real_vina_bin)
    config = RunConfig(
        receptor=cid3152_receptor,
        ligands=str(FIXTURES_DIR / "ligand_library" / "smiles_library.csv"),
        csv_output=tmp_path / "parallel_all.csv",
        score_threshold=0.0,
        box_center=cid3152_docking_box.center,
        box_size=cid3152_docking_box.size,
        engine="vina",
        n_conformers=5,
        runner_kwargs={"vina_bin": str(vina_bin), "exhaustiveness": 4, "seed": 42},
        overwrite=True,
        workers=3,
    )
    original = run_engine_module.discover_ligand_candidates
    run_engine_module.discover_ligand_candidates = _sliced_candidates(5)
    try:
        RunEngine(config).run()
    finally:
        run_engine_module.discover_ligand_candidates = original

    summary_text = (tmp_path / "parallel_all.summary.csv").read_text()
    for i in range(1, 6):
        assert f"CMPD{i}," in summary_text
    # Exactly 5 data rows (+1 header) -- no duplicate/dropped compound.
    assert len([line for line in summary_text.splitlines() if line.strip()]) == 6


def test_real_parallel_execution_with_two_workers_succeeds(
    tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor,
):
    """
    workers=2 exercises the real --cpu auto-throttle path
    (_apply_cpu_throttle, unit-tested in isolation below) end-to-end
    with a real Vina subprocess per worker -- a bad throttle value
    (e.g. --cpu 0 passed incorrectly) would make real Vina either
    error out or silently fall back, so a clean successful run here is
    real evidence the injected value is valid, not just unit-checked.
    """

    vina_bin = _require_vina(real_vina_bin)
    config = RunConfig(
        receptor=cid3152_receptor,
        ligands=str(FIXTURES_DIR / "ligand_library" / "smiles_library.csv"),
        csv_output=tmp_path / "cpu_throttle.csv",
        score_threshold=0.0,
        box_center=cid3152_docking_box.center,
        box_size=cid3152_docking_box.size,
        engine="vina",
        n_conformers=5,
        runner_kwargs={"vina_bin": str(vina_bin), "exhaustiveness": 4, "seed": 42},
        overwrite=True,
        workers=2,
    )
    original = run_engine_module.discover_ligand_candidates
    run_engine_module.discover_ligand_candidates = _sliced_candidates(2)
    try:
        RunEngine(config).run()
    finally:
        run_engine_module.discover_ligand_candidates = original

    summary_text = (tmp_path / "cpu_throttle.summary.csv").read_text()
    assert ",ok," in summary_text


def test_run_config_rejects_non_positive_workers():
    with pytest.raises(ValueError, match="workers must be a positive integer"):
        RunConfig(
            receptor=Path("unused.pdb"), ligands="unused",
            csv_output=Path("unused.csv"), score_threshold=0.0,
            workers=0,
        )


def test_real_docking_timeout_under_parallel_execution_isolates_failure_and_keeps_coordinator_healthy(
    tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor,
):
    """
    DD-058B's per-compound docking.timeout composes with DD-058D's
    parallel execution with no special-casing (both flow through the
    SAME _execute_candidate_pipeline) -- but that claim deserves real
    proof, not just code review. `docking.timeout=0.001` guarantees
    every real Vina subprocess launched by every worker exceeds it
    almost immediately (real docking always takes well over 1ms), so
    EVERY worker hits the real subprocess.TimeoutExpired ->
    DockingRunnerError path simultaneously under real parallelism.
    The run must still complete cleanly -- no hang, no crash, no
    BrokenProcessPool, no lost/duplicated compound -- with every
    compound recorded as an ordinary per-compound failure naming the
    configured timeout.

    Since #118/#188 the same `docking.timeout` also bounds the engine's
    helper steps (Meeko ligand preparation), so a 1 ms budget now expires
    there first and the recorded stage is `engine_native_preparation`
    rather than `docking_execution`. What this test protects -- isolation
    under real parallelism -- is unchanged, so it asserts the timeout
    failure itself, at whichever bounded step it occurred.
    """

    vina_bin = _require_vina(real_vina_bin)
    config = RunConfig(
        receptor=cid3152_receptor,
        ligands=str(FIXTURES_DIR / "ligand_library" / "smiles_library.csv"),
        csv_output=tmp_path / "timeout_parallel.csv",
        score_threshold=0.0,
        box_center=cid3152_docking_box.center,
        box_size=cid3152_docking_box.size,
        engine="vina",
        n_conformers=5,
        runner_kwargs={"vina_bin": str(vina_bin), "exhaustiveness": 4, "seed": 42, "timeout": 0.001},
        overwrite=True,
        workers=3,
    )
    original = run_engine_module.discover_ligand_candidates
    run_engine_module.discover_ligand_candidates = _sliced_candidates(4)
    try:
        # Every compound times out, so the run ends with an error (DD-372), after writing its outputs.
        with pytest.raises(DockingRunnerError, match="No compound was processed successfully"):
            RunEngine(config).run()
    finally:
        run_engine_module.discover_ligand_candidates = original

    summary_text = (tmp_path / "timeout_parallel.summary.csv").read_text()
    rows = [line for line in summary_text.splitlines() if line.strip()]
    assert len(rows) == 5  # header + 4, none lost, none duplicated
    for i in range(1, 5):
        assert f"CMPD{i}," in summary_text
    assert summary_text.count(",failed,") == 4
    assert summary_text.count("exceeded the configured timeout") == 4
    bounded_stages = ("docking_execution", "engine_native_preparation")
    for line in rows[1:]:
        assert any(f",{stage}," in line for stage in bounded_stages), line

