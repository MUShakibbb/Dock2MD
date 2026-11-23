"""
test_run_engine_resume.py

Real, end-to-end validation of DD-058E's checkpoint/resume path
against the real `~/E7/vina` binary and the real, committed CID 3152
receptor fixture -- skipped when the binary is unavailable, same
convention as `test_run_engine.py`/`test_run_engine_parallel.py`.

The central claim this file exists to verify empirically: a run split
into two invocations (an initial partial run over a subset of the
library, then a --resume invocation over the FULL library) must
produce byte-identical `interactions.csv`/`interactions.summary.csv`
to a single, uninterrupted run over the full library -- proving resume
doesn't just "continue," it reproduces the exact same final state.
"""

from __future__ import annotations

from pathlib import Path

import pytest

import dock2md.run_engine as run_engine_module
import dock2md.run_engine.coordinator as coordinator_module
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


def _make_config(tmp_path, vina_bin, box, receptor, out_name, *, workers=1, resume="never", overwrite=True):
    return RunConfig(
        receptor=receptor,
        ligands=str(FIXTURES_DIR / "ligand_library" / "smiles_library.csv"),
        csv_output=tmp_path / f"{out_name}.csv",
        score_threshold=0.0,  # lenient -- every real Vina score is negative and passes
        box_center=box.center,
        box_size=box.size,
        engine="vina",
        n_conformers=5,
        embedding_seed=42,
        runner_kwargs={"vina_bin": str(vina_bin), "exhaustiveness": 4, "seed": 42},
        overwrite=overwrite,
        resume=resume,
        workers=workers,
    )


def test_real_resume_after_partial_run_matches_uninterrupted_run_exactly(
    tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor,
):
    vina_bin = _require_vina(real_vina_bin)

    # Each run gets its own directory: run_manifest.json defaults to the
    # CSV's sibling, so two runs sharing a directory share a manifest, and
    # the legacy-manifest completion check (DD-135) then reads the other
    # run's manifest as this run having finished.
    baseline_dir = tmp_path / "baseline"; baseline_dir.mkdir()
    split_dir = tmp_path / "split"; split_dir.mkdir()

    # ---- baseline: one uninterrupted run over all 5 compounds ----
    baseline_config = _make_config(baseline_dir, vina_bin, cid3152_docking_box, cid3152_receptor, "baseline")
    original = run_engine_module.discover_ligand_candidates
    run_engine_module.discover_ligand_candidates = _sliced_candidates(5)
    try:
        RunEngine(baseline_config).run()
    finally:
        run_engine_module.discover_ligand_candidates = original
    baseline_summary = (baseline_dir / "baseline.summary.csv").read_text()
    baseline_interactions = (baseline_dir / "baseline.csv").read_text()

    # ---- split: session 1 is INTERRUPTED after 3 of the 5 compounds ----
    # DD-133/DD-135: a run that completes is not a checkpoint, so a
    # truncated library that finishes normally cannot be resumed. The
    # interruption must be a real crash, which leaves a resumable
    # checkpoint exactly as a killed process would.
    real_pipeline = coordinator_module._execute_candidate_pipeline
    calls = {"n": 0}

    def _crash_after_three(**kwargs):
        calls["n"] += 1
        if calls["n"] == 4:
            raise RuntimeError("simulated crash mid-run (test-only)")
        return real_pipeline(**kwargs)

    split_config = _make_config(split_dir, vina_bin, cid3152_docking_box, cid3152_receptor, "split")
    run_engine_module.discover_ligand_candidates = _sliced_candidates(5)
    coordinator_module._execute_candidate_pipeline = _crash_after_three
    try:
        with pytest.raises(RuntimeError, match="simulated crash mid-run"):
            RunEngine(split_config).run()
    finally:
        run_engine_module.discover_ligand_candidates = original
        coordinator_module._execute_candidate_pipeline = real_pipeline

    session1_summary = (split_dir / "split.summary.csv").read_text()
    assert session1_summary.count("CMPD") == 3  # confirms only 3 were actually processed

    # ---- session 2: resume over the FULL 5-compound library ----
    resume_config = _make_config(
        split_dir, vina_bin, cid3152_docking_box, cid3152_receptor, "split",
        resume="always", overwrite=False,
    )
    run_engine_module.discover_ligand_candidates = _sliced_candidates(5)
    try:
        RunEngine(resume_config).run()
    finally:
        run_engine_module.discover_ligand_candidates = original

    resumed_summary = (split_dir / "split.summary.csv").read_text()
    resumed_interactions = (split_dir / "split.csv").read_text()

    #
    # candidate_index is DD-058E-only provenance -- strip it before
    # comparing against the baseline run (real Vina search itself is
    # unaffected by resume, but the baseline run's rows also carry
    # candidate_index now, so this isn't actually a difference; kept
    # explicit for clarity in case the column ever becomes optional).
    #
    assert resumed_summary == baseline_summary
    assert resumed_interactions == baseline_interactions


def test_real_resume_with_ranking_active_reproduces_final_ranking_exactly(
    tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor,
):
    """
    DD-058E decision 8: ranking_state.jsonl must let a resumed run's
    final_ranking.csv come out identical to an uninterrupted run's --
    not just the interactions/summary CSVs.
    """

    from dock2md.workflow_config import load_workflow_config
    import yaml

    vina_bin = _require_vina(real_vina_bin)

    def _doc(out_name):
        # One directory per run name (see the note in the test above).
        run_dir = tmp_path / out_name
        run_dir.mkdir(exist_ok=True)
        return {
            "receptor": str(cid3152_receptor),
            "ligands": str(FIXTURES_DIR / "ligand_library" / "smiles_library.csv"),
            "output": {
                "interactions_csv": str(run_dir / f"{out_name}.csv"),
                "final_ranking_csv": str(run_dir / f"{out_name}_final_ranking.csv"),
            },
            "docking": {
                "engine": "vina",
                "box": {"center": list(cid3152_docking_box.center), "size": list(cid3152_docking_box.size)},
            },
            "score_gate": {"threshold": 0.0},
            "ranking": {"strategy": "single", "primary_metric": "docking_score", "metrics": ["docking_score"]},
        }

    def _load(out_name, resume=None):
        path = tmp_path / f"{out_name}_wf.yaml"
        doc = _doc(out_name)
        path.write_text(yaml.safe_dump(doc))
        # DD-133: `None` is "flag not given"; a resuming load asks for
        # `always` so a checkpoint that failed to survive the simulated
        # crash fails the test loudly instead of quietly redoing the run.
        overrides = {"overwrite": resume is None, "resume": resume}
        workflow = load_workflow_config(path, cli_overrides=overrides)
        workflow.run_config.runner_kwargs = {"vina_bin": str(vina_bin), "exhaustiveness": 4, "seed": 42}
        workflow.run_config.n_conformers = 5
        return workflow

    original = run_engine_module.discover_ligand_candidates

    # baseline: uninterrupted, all 4 compounds
    run_engine_module.discover_ligand_candidates = _sliced_candidates(4)
    try:
        baseline_wf = _load("rbaseline")
        RunEngine(baseline_wf.run_config, workflow=baseline_wf).run()
    finally:
        run_engine_module.discover_ligand_candidates = original
    baseline_ranking = (tmp_path / "rbaseline" / "rbaseline_final_ranking.csv").read_text()

    # split: session 1 discovers all 4 but genuinely CRASHES (an
    # uncaught exception, never reaching run_completed_successfully =
    # True) after 2 compounds -- unlike simply discovering fewer
    # candidates, this leaves ranking_state.jsonl on disk exactly like
    # a real interruption would (DD-058E's own cleanup-on-success rule
    # only fires once a run reaches the end; a truncated-library run
    # that completes normally is a legitimately different, already-done
    # run, not an interruption -- see the real bug this distinction
    # caught during review: cleaning up ranking_state.jsonl after ANY
    # successful run, including one that only ever intended to cover a
    # smaller library, would make a later --resume attempt reconstruct
    # an empty/wrong final_ranking.csv from a missing file instead of
    # refusing loudly; RunEngine now detects and refuses that case
    # explicitly).
    real_pipeline = coordinator_module._execute_candidate_pipeline
    call_count = {"n": 0}

    def _crash_after_two(**kwargs):
        call_count["n"] += 1
        if call_count["n"] == 3:
            raise RuntimeError("simulated crash mid-run (test-only)")
        return real_pipeline(**kwargs)

    run_engine_module.discover_ligand_candidates = _sliced_candidates(4)
    coordinator_module._execute_candidate_pipeline = _crash_after_two
    try:
        split_wf = _load("rsplit")
        with pytest.raises(RuntimeError, match="simulated crash mid-run"):
            RunEngine(split_wf.run_config, workflow=split_wf).run()
    finally:
        run_engine_module.discover_ligand_candidates = original
        coordinator_module._execute_candidate_pipeline = real_pipeline

    assert (tmp_path / "rsplit" / "rsplit.ranking_state.jsonl").exists()  # survived the crash, not cleaned up

    run_engine_module.discover_ligand_candidates = _sliced_candidates(4)
    try:
        resume_wf = _load("rsplit", resume="always")
        RunEngine(resume_wf.run_config, workflow=resume_wf).run()
    finally:
        run_engine_module.discover_ligand_candidates = original

    resumed_ranking = (tmp_path / "rsplit" / "rsplit_final_ranking.csv").read_text()
    assert resumed_ranking == baseline_ranking
    # DD-058E review fix: ranking_state.jsonl is an internal-only
    # checkpoint artifact, removed once the run actually completes.
    assert not (tmp_path / "rsplit" / "rsplit.ranking_state.jsonl").exists()


def test_resume_auto_with_no_prior_output_behaves_like_fresh_run(
    tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor,
):
    """
    The graceful-degradation half of DD-058E decision 11, which DD-133
    made explicit: `auto` (now the DEFAULT) starts a fresh run when
    nothing has been written yet, with no error. This is the first-run
    regression scenario, and it is the reason `auto` could become the
    default at all -- under `always` the same situation is a hard
    failure (see tests/unit/test_checkpoint_policy.py).
    """

    vina_bin = _require_vina(real_vina_bin)
    config = _make_config(
        tmp_path, vina_bin, cid3152_docking_box, cid3152_receptor, "fresh_via_resume",
        resume="auto", overwrite=False,
    )
    original = run_engine_module.discover_ligand_candidates
    run_engine_module.discover_ligand_candidates = _sliced_candidates(2)
    try:
        RunEngine(config).run()  # must not raise
    finally:
        run_engine_module.discover_ligand_candidates = original

    summary_text = (tmp_path / "fresh_via_resume.summary.csv").read_text()
    assert ",ok," in summary_text
