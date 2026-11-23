"""
test_run_engine_resume_orchestration.py

Mocked (no real docking binary) unit coverage for DD-058E's resume
orchestration inside RunEngine.run() itself: which candidates get
skipped vs re-attempted across two invocations against the same
output paths. Complements tests/integration/test_run_engine_resume.py
(real Vina, proves byte-identical final output) by isolating the
control-flow decision -- "was this compound's pipeline function even
called again" -- from real docking-engine behavior.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.exceptions import DockingRunnerError

import dock2md.run_engine as run_engine_module
from dock2md.docking_runner import PreparedReceptor, prepare_ligands_sequentially
from dock2md.exceptions import LigandPreparationError
from dock2md.ligand_preparer import LigandCandidate
from dock2md.run_engine import RunEngine
from dock2md.utils import RunConfig
from dock2md.vina_runner import VinaRunner


@pytest.fixture(autouse=True)
def _skip_box_receptor_overlap_check(monkeypatch):
    """F-20 / DD-256: these tests use a placeholder receptor path that is
    never read (receptor preparation is faked); the box/receptor overlap
    refusal is covered by tests/unit/test_box_receptor_overlap.py."""
    monkeypatch.setattr(
        "dock2md.run_engine.coordinator.require_box_encloses_receptor",
        lambda *a, **k: 0,
    )


ASPIRIN_SMILES = "CC(=O)OC1=CC=CC=C1C(=O)O"


def _candidate(identifier: str) -> LigandCandidate:
    return LigandCandidate(
        identifier=identifier, id_source="user_supplied", original_format="smiles", smiles=ASPIRIN_SMILES,
    )


def _patch_receptor_prep(monkeypatch):
    def fake_prepare_receptor(self, receptor_path, workspace, box, flexible_residues=()):
        return PreparedReceptor(path=workspace / "receptor.pdbqt")

    monkeypatch.setattr(VinaRunner, "prepare_receptor", fake_prepare_receptor)


def _base_config(tmp_path: Path, **overrides) -> RunConfig:
    kwargs = dict(
        receptor=tmp_path / "receptor.pdb", ligands="unused.sdf",
        csv_output=tmp_path / "out.csv", score_threshold=-7.0,
        box_center=(0.0, 0.0, 0.0), engine="vina", overwrite=True,
    )
    kwargs.update(overrides)
    return RunConfig(**kwargs)


@pytest.mark.parametrize("with_ranking", [True, False])
def test_dock_only_keeps_ranking_active_exactly_when_a_ranking_is_declared(tmp_path, with_ranking):
    """DD-468: the coordinator used to force ranking off for every dock-only
    run, so a declared ranking silently produced no final_ranking.csv."""
    from dock2md.ranking import RankingSpec

    class _Workflow:
        ranking_spec = (
            RankingSpec(strategy="single", metrics=("docking_score",), primary_metric="docking_score")
            if with_ranking else None
        )

    config = _base_config(tmp_path, dock_only=True, keep_raw_docking_output=tmp_path / "poses")
    engine = RunEngine(config, workflow=_Workflow())
    assert engine._ranking_active is with_ranking


def _fake_dock_only_pipeline(monkeypatch, tmp_path, scores):
    """Every real docking dependency replaced; each candidate docks to `scores[id]`.

    The candidate's identity travels through the fake files (prepared ligand,
    then docking output), so each one gets its own score.
    """
    from unittest.mock import MagicMock

    from dock2md.docking_engine_adapter import VinaEngineAdapter
    from dock2md.ligand_preparer import PreparedLigand
    from dock2md.models import DockingScore, ScoreDirection

    candidates = [_candidate(identifier) for identifier in scores]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)

    def fake_prepare(self, candidate):
        prepared = MagicMock(spec=PreparedLigand)
        prepared.identifier = candidate.identifier
        prepared.write_sdf.return_value = tmp_path / "unused_ref.sdf"
        return prepared

    monkeypatch.setattr(run_engine_module.LigandPreparer, "prepare", fake_prepare)

    def fake_prepare_ligand(self, prepared, workspace):
        path = Path(workspace) / "ligand.pdbqt"
        path.write_text(prepared.identifier)
        return path

    monkeypatch.setattr(VinaRunner, "prepare_ligand", fake_prepare_ligand)
    monkeypatch.setattr(VinaRunner, "prepare_ligands", lambda self, batch: prepare_ligands_sequentially(self, batch))

    def fake_execute(self, receptor, ligand_path, box, workspace):
        out = Path(workspace) / "ligand_out.pdbqt"
        out.write_text(Path(ligand_path).read_text())
        return out

    monkeypatch.setattr(VinaRunner, "execute", fake_execute)

    def fake_scan_scores(self, units):
        identifier = Path(units[0].path).read_text().strip()
        record = MagicMock()
        record.identifier = identifier
        record.pose = 1
        record.container_entry = None
        record.raw_scores = None
        record.score = DockingScore(
            engine="vina", name="docking_score", value=scores[identifier],
            direction=ScoreDirection.LOWER_IS_BETTER, units="kcal/mol",
        )
        return [record], []

    monkeypatch.setattr(VinaEngineAdapter, "scan_scores", fake_scan_scores)
    return candidates


class _DockOnlyRankingWorkflow:
    """The attributes a ranking-active run reads, with ranking on the docking score alone."""

    def __init__(self, tmp_path):
        from dock2md.ranking import RankingSpec

        self.ranking_spec = RankingSpec(
            strategy="single", metrics=("docking_score",), primary_metric="docking_score",
        )
        self.eligibility_expression = None
        self.eligibility_expression_text = None
        self.key_contacts = None
        self.key_contacts_text = None
        self.essential_residues = None
        self.essential_residues_text = None
        self.binding_site = None
        self.binding_site_text = None
        self.reference_fingerprint = None
        self.reference_fingerprint_source = None
        self.final_ranking_csv = tmp_path / "final_ranking.csv"
        self.run_manifest_path = None


def _ranked_ids(path: Path) -> list[str]:
    import csv

    with path.open(newline="") as handle:
        return [row["compound_id"] for row in csv.DictReader(handle)]


def test_dock_only_run_writes_final_ranking_csv(monkeypatch, tmp_path):
    """DD-468: before, ranking was forced off for a dock-only run, so a
    declared ranking wrote nothing."""
    scores = {"WEAK": -4.0, "BEST": -9.0, "MID": -6.5}
    _fake_dock_only_pipeline(monkeypatch, tmp_path, scores)
    config = _base_config(
        tmp_path, dock_only=True, keep_raw_docking_output=tmp_path / "poses", score_threshold=0.0,
    )

    RunEngine(config, workflow=_DockOnlyRankingWorkflow(tmp_path)).run()

    assert _ranked_ids(tmp_path / "final_ranking.csv") == ["BEST", "MID", "WEAK"]
    # The ranking state is removed once the run completes, as for a full run.
    assert not (tmp_path / "out.ranking_state.jsonl").exists()


def test_resume_reattempts_failed_compounds_but_not_terminal_ones(monkeypatch, tmp_path):
    """
    DD-058E decision 10 ("resume ALL non-terminal compounds"), verified
    at the orchestration level: a compound that failed in session 1
    must have its pipeline actually re-invoked in session 2; a compound
    that reached a TERMINAL outcome (here: ligand_preparation always
    fails for "GATE_ME" too, but via a distinct sentinel so it's
    identifiable -- both fail here since simulating a full success path
    needs the whole reconstruction/PLIP chain mocked, which
    tests/integration/test_run_engine_resume.py already covers for
    real) must NOT be re-invoked.
    """

    candidates = [_candidate("RETRY_ME"), _candidate("STAY_DONE")]
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: candidates)
    _patch_receptor_prep(monkeypatch)

    prepare_calls: list[str] = []

    def fake_prepare(self, candidate):
        prepare_calls.append(candidate.identifier)
        if candidate.identifier == "STAY_DONE":
            # Reaches a TERMINAL outcome (gated) via score_threshold,
            # not ligand_preparation -- needs a real-shaped prepared
            # ligand and a real-shaped docking score below threshold.
            from dock2md.ligand_preparer import PreparedLigand
            from unittest.mock import MagicMock

            prepared = MagicMock(spec=PreparedLigand)
            prepared.write_sdf.return_value = tmp_path / "unused_ref.sdf"
            return prepared
        raise LigandPreparationError(f"sentinel failure for {candidate.identifier}")

    monkeypatch.setattr(run_engine_module.LigandPreparer, "prepare", fake_prepare)

    def fake_prepare_ligand(self, prepared, workspace):
        return workspace / "ligand.pdbqt"

    monkeypatch.setattr(VinaRunner, "prepare_ligand", fake_prepare_ligand)

    #
    # DD-126: VinaRunner overrides `prepare_ligands` to prepare a whole
    # chunk with one real Meeko launch, so stubbing `prepare_ligand`
    # alone would leave the real batch route running against this
    # test's mock ligands. Routing the batch entry point through the
    # shared default keeps this test's own stub authoritative, and
    # keeps what it pins (resume re-attempts failed compounds, never
    # terminal ones) independent of how preparation is scheduled.
    #
    monkeypatch.setattr(
        VinaRunner, "prepare_ligands",
        lambda self, batch: prepare_ligands_sequentially(self, batch),
    )

    def fake_execute(self, receptor, ligand_path, box, workspace):
        out_path = workspace / "out.pdbqt"
        out_path.write_text("")
        return out_path

    monkeypatch.setattr(VinaRunner, "execute", fake_execute)

    from unittest.mock import MagicMock

    from dock2md.docking_engine_adapter import VinaEngineAdapter
    from dock2md.models import DockingScore, ScoreDirection

    def fake_scan_scores(self, units):
        record = MagicMock()
        record.pose = 1
        record.container_entry = None
        record.raw_scores = None
        record.score = DockingScore(
            engine="vina", name="docking_score", value=100.0,  # never passes threshold -7.0
            direction=ScoreDirection.LOWER_IS_BETTER, units="kcal/mol",
        )
        return [record], []

    monkeypatch.setattr(VinaEngineAdapter, "scan_scores", fake_scan_scores)

    config = _base_config(tmp_path)
    RunEngine(config).run()

    summary_text = (tmp_path / "out.summary.csv").read_text()
    assert "RETRY_ME" in summary_text and ",failed," in summary_text
    assert "STAY_DONE" in summary_text and ",gated," in summary_text
    assert prepare_calls == ["RETRY_ME", "STAY_DONE"]  # both attempted in session 1

    # ---- session 2: --resume ----
    #
    # DD-135: session 1 above runs to completion, and a completed run is
    # not a checkpoint (DD-133) -- so it must be made to look like what
    # this test has always MEANT it to be, a run that died partway. An
    # interrupted run is exactly a fingerprint with no completion stamp,
    # so removing the stamp is the faithful simulation rather than a way
    # around the new refusal.
    #
    # Before DD-135 this step was unnecessary here purely because the
    # flags-only path wrote no manifest and therefore could never be
    # recognised as finished -- the defect DD-135 removes. The equivalent
    # workflow run already refused at this point.
    #
    _simulate_interruption(tmp_path / "out.csv")

    prepare_calls.clear()
    resume_config = _base_config(tmp_path, resume="always", overwrite=False)
    RunEngine(resume_config).run()

    # RETRY_ME (failed, non-terminal) was re-attempted; STAY_DONE
    # (gated, terminal) was NOT -- the whole point of decision 10.
    assert prepare_calls == ["RETRY_ME"]

    rows = [line for line in (tmp_path / "out.summary.csv").read_text().splitlines()[1:] if line.strip()]
    retry_me_rows = [r for r in rows if r.startswith("RETRY_ME,")]
    stay_done_rows = [r for r in rows if r.startswith("STAY_DONE,")]
    assert len(retry_me_rows) == 2  # one row from each session -- not deduplicated
    assert len(stay_done_rows) == 1  # only ever written once


def _write_prior_summary_row(csv_path: Path, identifier: str, candidate_index: int) -> None:
    from dock2md.interaction_dataset import InteractionDatasetWriter, ProcessingSummaryRecord

    with InteractionDatasetWriter(csv_path) as writer:
        writer.write_summary(ProcessingSummaryRecord(
            identifier=identifier, pose=1, cid=None, ligand_source="explicit_ligand",
            status="ok", interaction_count=0, chemistry_basis="reference_chemistry",
            candidate_index=candidate_index,
        ))


def _simulate_interruption(csv_path: Path) -> None:
    """
    DD-135: turn a finished run's artifacts into an interrupted run's.

    Both end-of-run artifacts have to go, because both are written only
    once a run reaches the end: the `completed_at` stamp on the resume
    fingerprint (the authoritative signal), and `run_manifest.json`
    (still honoured as completion evidence, for checkpoints written
    before DD-135). A run that died partway has neither.
    """
    import json

    from dock2md.resume import run_provenance_path

    path = run_provenance_path(csv_path)
    payload = json.loads(path.read_text(encoding="utf-8"))
    payload.pop("completed_at", None)
    path.write_text(json.dumps(payload), encoding="utf-8")

    manifest = csv_path.parent / "run_manifest.json"
    if manifest.exists():
        manifest.unlink()


def _write_matching_provenance(config, csv_path: Path) -> None:
    from dock2md import __version__
    from dock2md.resume import RunProvenance, run_provenance_path

    RunProvenance.capture(config, __version__).write(run_provenance_path(csv_path))


def test_resume_refuses_when_ranking_state_missing_but_compounds_completed(monkeypatch, tmp_path):
    """
    DD-058E review fix: ranking_state.jsonl is deleted once a run
    completes successfully (it's served its purpose). If a LATER
    --resume is attempted against outputs where ranking is active and
    completed compounds already exist, but ranking_state.jsonl is
    gone (the prior run already finished, there is nothing left to
    resume), RunEngine must refuse loudly -- never silently finalize
    final_ranking.csv from an empty self._ranking_rows.
    """

    import pytest

    from dock2md.exceptions import DockingRunnerError
    from dock2md.ranking import RankingSpec

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: [_candidate("A")])
    _patch_receptor_prep(monkeypatch)

    csv_path = tmp_path / "out.csv"
    _write_prior_summary_row(csv_path, "A", 0)
    # No ranking_state.jsonl written -- simulates a prior run that
    # already completed fully and had it cleaned up.
    assert not (tmp_path / "out.ranking_state.jsonl").exists()

    config = _base_config(tmp_path, csv_output=csv_path, resume="always", overwrite=False)
    _write_matching_provenance(config, csv_path)

    class _FakeWorkflow:
        ranking_spec = RankingSpec(strategy="single", metrics=("docking_score",), primary_metric="docking_score")
        eligibility_expression = None
        key_contacts = None
        reference_fingerprint = None
        final_ranking_csv = tmp_path / "final_ranking.csv"
        run_manifest_path = None

    engine = RunEngine(config, workflow=_FakeWorkflow())

    # The provenance written above has no `completed_at`: the prior run did
    # not finish, so the refusal must not claim that it did (DD-468 review).
    with pytest.raises(DockingRunnerError, match="ranking_state.jsonl") as excinfo:
        engine.run()
    assert "did not finish" in str(excinfo.value)
    assert "already finished successfully" not in str(excinfo.value)


def test_manifest_records_resume_provenance(monkeypatch, tmp_path):
    """
    DD-058E review fix: the final manifest must record whether a run
    consisted of more than one invocation, and how many compounds were
    already complete before this invocation started -- otherwise
    resume leaves no trace of itself in the run's own provenance.
    """

    import json

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: [_candidate("A")])
    _patch_receptor_prep(monkeypatch)

    csv_path = tmp_path / "out.csv"
    _write_prior_summary_row(csv_path, "A", 0)

    # DD-135: the manifest location is RunConfig's, not the workflow's.
    config = _base_config(
        tmp_path, csv_output=csv_path, resume="always", overwrite=False,
        run_manifest=tmp_path / "manifest.json",
    )
    _write_matching_provenance(config, csv_path)

    class _FakeWorkflow:
        ranking_spec = None
        eligibility_expression = None
        eligibility_expression_text = None
        key_contacts = None
        key_contacts_text = None
        essential_residues = None
        essential_residues_text = None
        binding_site = None
        binding_site_text = None
        reference_fingerprint = None
        reference_fingerprint_source = None
        final_ranking_csv = None
        run_manifest_path = tmp_path / "manifest.json"
        effective_configuration = {}

    RunEngine(config, workflow=_FakeWorkflow()).run()

    manifest = json.loads((tmp_path / "manifest.json").read_text())
    assert manifest["run_stage"]["resume_used"] is True
    assert manifest["run_stage"]["resumed_compound_count"] == 1
    # DD-133: the mode asked for and the state actually found, so the
    # decision is reconstructible without the original command line.
    assert manifest["run_stage"]["resume_mode"] == "always"
    assert manifest["run_stage"]["checkpoint_state"] == "resumable"


# ==========================================================
# DD-133: the three modes, at the orchestration level
# ==========================================================


def _fake_workflow(manifest_path):
    class _FakeWorkflow:
        ranking_spec = None
        eligibility_expression = None
        eligibility_expression_text = None
        key_contacts = None
        key_contacts_text = None
        essential_residues = None
        essential_residues_text = None
        binding_site = None
        binding_site_text = None
        reference_fingerprint = None
        reference_fingerprint_source = None
        final_ranking_csv = None
        run_manifest_path = manifest_path
        effective_configuration = {}

    return _FakeWorkflow()


def test_auto_is_the_default_and_resumes_without_any_flag(monkeypatch, tmp_path):
    """
    DD-133's headline behaviour change, and the one that could not be
    had before: with no resume option given at all, an interrupted run
    at the same output paths is CONTINUED. Before this, the default
    refused outright ("output already exists"), and the only way to
    continue was an explicit flag.
    """
    monkeypatch.setattr(
        run_engine_module, "discover_ligand_candidates", lambda *a, **k: [_candidate("A")],
    )
    _patch_receptor_prep(monkeypatch)

    csv_path = tmp_path / "out.csv"
    _write_prior_summary_row(csv_path, "A", 0)

    config = _base_config(tmp_path, csv_output=csv_path, overwrite=False)
    assert config.resume == "auto"  # nothing was asked for
    _write_matching_provenance(config, csv_path)

    RunEngine(config).run()  # must not raise "output already exists"

    rows = [
        line for line in (tmp_path / "out.summary.csv").read_text().splitlines()[1:]
        if line.strip()
    ]
    assert len(rows) == 1  # the completed compound was skipped, not redone


def test_auto_refuses_a_finished_run_rather_than_appending_to_it(monkeypatch, tmp_path):
    """
    The safety property that makes `auto` viable as a default. A run
    that WROTE ITS MANIFEST is finished; resuming it would append to
    outputs that are already final. `auto` refuses instead -- it starts
    fresh only from genuine absence.
    """
    import pytest
    from dock2md.exceptions import DockingRunnerError

    monkeypatch.setattr(
        run_engine_module, "discover_ligand_candidates", lambda *a, **k: [_candidate("A")],
    )
    _patch_receptor_prep(monkeypatch)

    csv_path = tmp_path / "out.csv"
    manifest_path = tmp_path / "manifest.json"
    _write_prior_summary_row(csv_path, "A", 0)

    # DD-135: the manifest location is RunConfig's, not the workflow's.
    # A bare manifest with no completion stamp in the fingerprint is the
    # LEGACY shape (a run finished under DD-134 or earlier), which must
    # still classify as complete.
    config = _base_config(
        tmp_path, csv_output=csv_path, overwrite=False, run_manifest=manifest_path,
    )
    _write_matching_provenance(config, csv_path)
    manifest_path.write_text("{}")  # the prior run finished

    with pytest.raises(DockingRunnerError, match=r"finished successfully"):
        RunEngine(config, workflow=_fake_workflow(manifest_path)).run()


def test_always_fails_on_a_first_run_where_auto_would_proceed(monkeypatch, tmp_path):
    """
    The mode that did not exist before DD-133. The old boolean silently
    degraded to a fresh run here, so "I know there is something to
    resume, tell me if I'm wrong" was inexpressible.
    """
    import pytest
    from dock2md.exceptions import DockingRunnerError

    monkeypatch.setattr(
        run_engine_module, "discover_ligand_candidates", lambda *a, **k: [_candidate("A")],
    )
    _patch_receptor_prep(monkeypatch)

    config = _base_config(
        tmp_path, csv_output=tmp_path / "nothing_here.csv",
        resume="always", overwrite=False,
    )
    with pytest.raises(DockingRunnerError, match=r"requires an existing checkpoint"):
        RunEngine(config).run()


def test_never_ignores_a_resumable_checkpoint_and_overwrite_still_governs(monkeypatch, tmp_path):
    """
    `never` does not itself decide anything about existing outputs -- it
    only declines to resume. Protecting those outputs remains the
    ordinary output preflight's job, which is a different rule.
    """
    import pytest
    from dock2md.exceptions import WriterError

    monkeypatch.setattr(
        run_engine_module, "discover_ligand_candidates", lambda *a, **k: [_candidate("A")],
    )
    _patch_receptor_prep(monkeypatch)

    csv_path = tmp_path / "out.csv"
    _write_prior_summary_row(csv_path, "A", 0)

    config = _base_config(tmp_path, csv_output=csv_path, resume="never", overwrite=False)
    _write_matching_provenance(config, csv_path)

    with pytest.raises(WriterError):
        RunEngine(config).run()

    # ...and with overwrite, it starts over: the completed compound is
    # redone, not skipped.
    config = _base_config(tmp_path, csv_output=csv_path, resume="never", overwrite=True)
    # Every compound fails in this fake run by design; DD-372 makes that an error.
    with pytest.raises(DockingRunnerError, match="No compound was processed successfully"):
        RunEngine(config).run()
    rows = [
        line for line in (tmp_path / "out.summary.csv").read_text().splitlines()[1:]
        if line.strip()
    ]
    assert len(rows) == 1
    assert rows[0].startswith("A,")


def test_manifest_records_mode_and_state_for_a_non_resumed_run(monkeypatch, tmp_path):
    """
    DD-133: `resume_used` alone could not distinguish "resume was off"
    from "resume was on and found nothing" -- both wrote nothing. Mode
    plus observed state determines the decision, so recording both makes
    the resume behaviour reproducible from the manifest ALONE.
    """
    import json

    monkeypatch.setattr(
        run_engine_module, "discover_ligand_candidates", lambda *a, **k: [_candidate("A")],
    )
    _patch_receptor_prep(monkeypatch)

    manifest_path = tmp_path / "manifest.json"
    # DD-135: the manifest location is RunConfig's, not the workflow's.
    config = _base_config(
        tmp_path, csv_output=tmp_path / "fresh.csv", overwrite=False,
        run_manifest=manifest_path,
    )
    # Every compound fails in this fake run by design; DD-372 makes that an error.
    with pytest.raises(DockingRunnerError, match="No compound was processed successfully"):
        RunEngine(config, workflow=_fake_workflow(manifest_path)).run()

    run_stage = json.loads(manifest_path.read_text())["run_stage"]
    assert run_stage["resume_mode"] == "auto"
    assert run_stage["checkpoint_state"] == "absent"
    assert "resume_used" not in run_stage  # absent means "no resume happened"
