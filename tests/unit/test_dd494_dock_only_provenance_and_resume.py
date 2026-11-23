"""
DD-494: a `dock` run is recorded as the docking-only run it is, and `dock` and `run` do not resume each other.

Shown with real Vina on the `4960afa6` tree:

* `dock` wrote `PROVENANCE.md` saying the compounds were "reconstructed into
  MD-ready protein-ligand complexes ... and analyzed for protein-ligand
  interactions with PLIP" and "Complexes reconstructed successfully: 0", while
  its own Environment section listed no PLIP; its `run_manifest.json` said
  `"command": "run"` and `"interactions_enabled": true` (flags-only `dock` and
  `dock --config` alike);
* a `dock --config` run interrupted after compound 0, resumed with `run
  --config` against the same files, exited 0 and left `docked` and `ok` rows in
  one summary under one manifest.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from dock2md import __version__
from dock2md.exceptions import DockingRunnerError, WriterError
from dock2md.interaction_dataset import InteractionDatasetWriter, ProcessingSummaryRecord
from dock2md.publication_provenance import write_provenance_markdown
from dock2md.resume import (
    RunProvenance, refuse_mixed_dock_only_summary, run_provenance_path,
)
from dock2md.run_engine import RunEngine
from dock2md.run_manifest import (
    FunnelCounts, RunManifest, RunStageDetail, build_effective_configuration,
)
from dock2md.utils import RunConfig
from dock2md.vina_runner import VinaRunner
from tests.unit.test_run_engine_resume_orchestration import (
    _base_config, _fake_dock_only_pipeline, _simulate_interruption,
)

SCORES = {"AAA": -9.0, "BBB": -6.0, "CCC": -7.5}

RECONSTRUCTED_CLAIM = "reconstructed into MD-ready protein-ligand complexes"
PLIP_CLAIM = "analyzed for protein-ligand interactions with PLIP"
RECONSTRUCTED_LINE = "Complexes reconstructed successfully"


class _Crash(BaseException):
    """A process dying mid-run."""


@pytest.fixture(autouse=True)
def _isolate(monkeypatch):
    monkeypatch.setattr(
        "dock2md.run_engine.coordinator.require_box_encloses_receptor", lambda *a, **k: 0,
    )
    monkeypatch.setattr(VinaRunner, "get_version_info", lambda self: "vina-test")


# ---------------------------------------------------------------------------
# PROVENANCE.md
# ---------------------------------------------------------------------------


def _manifest(
    *, command: str = "run", dock_only=None, interactions_enabled: bool = True,
    resume_used=None, resumed_compound_count=None, execution_parameters=None,
    runner_kwargs=None,
) -> RunManifest:
    effective = {
        "interactions_enabled": interactions_enabled, "poses_per_compound": 3,
        "embedding_seed": 42, "score_threshold": 0.0,
    }
    if runner_kwargs is not None:
        effective["runner_kwargs"] = runner_kwargs
    return RunManifest(
        command=command, dock2md_version="0.5.0",
        funnel=FunnelCounts(
            discovered_compound_count=4, selected_compound_count=4, reconstruction_success_count=0,
        ),
        run_stage=RunStageDetail(
            engine="vina", engine_version="AutoDock Vina v1.2.5",
            effective_configuration=effective, execution_parameters=execution_parameters,
            box_center=[1.0, 2.0, 3.0], box_size=[20.0, 20.0, 20.0],
            dock_only=dock_only, resume_used=resume_used,
            resumed_compound_count=resumed_compound_count,
        ),
    )


def _provenance_text(tmp_path: Path, manifest: RunManifest) -> str:
    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, manifest, receptor=tmp_path / "receptor.pdb", ligands="lig.smi",
        citation_path=tmp_path / "CITATION.txt", run_manifest_path=tmp_path / "run_manifest.json",
    )
    return path.read_text(encoding="utf-8")


def _section(text: str, heading: str) -> str:
    return text.split(f"## {heading}")[1].split("\n## ")[0]


@pytest.mark.parametrize(
    "signals",
    [
        dict(dock_only=True),
        dict(command="dock"),
        dict(interactions_enabled=False),
    ],
    ids=["run_stage.dock_only", "command=dock", "interactions_enabled=false"],
)
def test_a_dock_only_manifest_claims_neither_reconstruction_nor_plip(tmp_path, signals):
    text = _provenance_text(tmp_path, _manifest(**signals))

    assert RECONSTRUCTED_CLAIM not in text
    assert PLIP_CLAIM not in text
    assert "PLIP" not in _section(text, "Methods summary")
    assert RECONSTRUCTED_LINE not in _section(text, "Run")
    assert "Poses analyzed per compound" not in _section(text, "Configuration")
    methods = _section(text, "Methods summary")
    assert (
        "Compounds were docked against the supplied receptor with AutoDock Vina "
        "(AutoDock Vina v1.2.5) using a docking box centered at [1.0, 2.0, 3.0] with "
        "dimensions [20.0, 20.0, 20.0] Å using Dock2MD 0.5.0." in methods
    )


def test_a_full_run_manifest_keeps_the_existing_claims_and_lines(tmp_path):
    text = _provenance_text(tmp_path, _manifest())

    assert RECONSTRUCTED_CLAIM in _section(text, "Methods summary")
    assert PLIP_CLAIM in _section(text, "Methods summary")
    assert "- Complexes reconstructed successfully: 0" in _section(text, "Run")
    assert "- Poses analyzed per compound: 3" in _section(text, "Configuration")


def test_an_older_manifest_with_none_of_the_signals_reads_as_the_full_run_it_was(tmp_path):
    manifest = _manifest()
    manifest.run_stage.effective_configuration.pop("interactions_enabled")  # predates the key
    text = _provenance_text(tmp_path, manifest)

    assert RECONSTRUCTED_CLAIM in text and PLIP_CLAIM in text


def test_a_resumed_run_says_so_in_the_run_and_methods_sections(tmp_path):
    text = _provenance_text(tmp_path, _manifest(resume_used=True, resumed_compound_count=2))

    assert "- Resumed run: yes (2 compound(s) completed by an earlier invocation)" in _section(text, "Run")
    assert (
        "The run was resumed from an interrupted checkpoint (2 compound(s) completed in an "
        "earlier invocation were reused without reprocessing)." in _section(text, "Methods summary")
    )


def test_an_uninterrupted_run_makes_no_resume_statement(tmp_path):
    text = _provenance_text(tmp_path, _manifest())

    assert "Resumed run" not in text
    assert "resumed from an interrupted checkpoint" not in text


def test_a_resumed_dock_only_run_discloses_the_resume_without_the_full_run_claims(tmp_path):
    text = _provenance_text(
        tmp_path, _manifest(dock_only=True, resume_used=True, resumed_compound_count=0),
    )

    assert "- Resumed run: yes (0 compound(s)" in text
    assert PLIP_CLAIM not in text


def test_the_configuration_section_records_the_engine_seed_and_exhaustiveness(tmp_path):
    text = _provenance_text(
        tmp_path, _manifest(execution_parameters={"seed": 7, "exhaustiveness": 16}),
    )
    configuration = _section(text, "Configuration")

    assert "- Docking random seed: 7" in configuration
    assert "- Docking exhaustiveness: 16" in configuration


def test_seed_and_exhaustiveness_fall_back_to_the_effective_configuration(tmp_path):
    text = _provenance_text(
        tmp_path, _manifest(runner_kwargs={"seed": 11, "exhaustiveness": 4}),
    )

    assert "- Docking random seed: 11" in _section(text, "Configuration")
    assert "- Docking exhaustiveness: 4" in _section(text, "Configuration")


def test_an_unseeded_run_states_no_seed(tmp_path):
    text = _provenance_text(tmp_path, _manifest())

    assert "Docking random seed" not in text
    assert "Docking exhaustiveness" not in text


# ---------------------------------------------------------------------------
# The manifest a dock-only run writes
# ---------------------------------------------------------------------------


def test_run_stage_dock_only_is_absent_for_a_full_run_and_present_for_dock(tmp_path):
    full = tmp_path / "full.json"
    dock = tmp_path / "dock.json"
    _manifest().write(full)
    _manifest(dock_only=True).write(dock)

    assert "dock_only" not in json.loads(full.read_text())["run_stage"]
    assert json.loads(dock.read_text())["run_stage"]["dock_only"] is True
    assert RunManifest.from_dict(json.loads(dock.read_text())).run_stage.dock_only is True  # round-trips


def test_a_flags_only_dock_run_writes_a_manifest_that_says_dock(monkeypatch, tmp_path):
    _fake_dock_only_pipeline(monkeypatch, tmp_path, SCORES)
    config = _base_config(
        tmp_path, dock_only=True, keep_raw_docking_output=tmp_path / "poses", score_threshold=0.0,
        run_manifest=tmp_path / "run_manifest.json",
    )

    RunEngine(config).run()

    manifest = json.loads((tmp_path / "run_manifest.json").read_text())
    assert manifest["command"] == "dock"
    assert manifest["run_stage"]["dock_only"] is True
    assert manifest["run_stage"]["effective_configuration"]["interactions_enabled"] is False
    provenance = (tmp_path / "PROVENANCE.md").read_text()
    assert RECONSTRUCTED_CLAIM not in provenance and PLIP_CLAIM not in provenance
    assert RECONSTRUCTED_LINE not in provenance


def test_dock_config_records_interactions_as_not_enabled(tmp_path):
    """`dock --config` leaves `interactions.enabled` at its YAML default but stops after docking."""

    from dock2md.workflow_config import load_workflow_config

    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("ATOM\n", encoding="utf-8")
    (tmp_path / "library.smi").write_text("CCO ethanol\n", encoding="utf-8")
    document = tmp_path / "workflow.yaml"
    document.write_text(
        f"meta:\n  schema_version: 2\nreceptor: {receptor}\nligands: {tmp_path / 'library.smi'}\n"
        "docking:\n  engine: vina\n  box:\n    center: [0.0, 0.0, 0.0]\n    size: [20.0, 20.0, 20.0]\n"
        f"output:\n  interactions_csv: {tmp_path / 'interactions.csv'}\n"
        f"  keep_raw_docking_output: {tmp_path / 'poses'}\n",
        encoding="utf-8",
    )

    as_dock = load_workflow_config(str(document), cli_overrides={"dock_only": True})
    as_run = load_workflow_config(str(document), cli_overrides={})

    assert as_dock.effective_configuration["interactions_enabled"] is False
    assert as_run.effective_configuration["interactions_enabled"] is True


# ---------------------------------------------------------------------------
# The resume fingerprint
# ---------------------------------------------------------------------------


def _config(tmp_path: Path, *, dock_only: bool) -> RunConfig:
    return _base_config(
        tmp_path, dock_only=dock_only, score_threshold=0.0, overwrite=False,
        **({"keep_raw_docking_output": tmp_path / "poses"} if dock_only else {}),
    )


def _legacy(provenance: RunProvenance) -> RunProvenance:
    """A fingerprint written before DD-494: no `dock_only` field."""

    provenance.effective_config.pop("dock_only")
    return provenance


@pytest.mark.parametrize("written_by_dock", [True, False])
def test_check_compatible_refuses_the_other_mode(tmp_path, written_by_dock):
    written = RunProvenance.capture(_config(tmp_path, dock_only=written_by_dock), __version__)

    with pytest.raises(WriterError, match=r"mismatched field\(s\): \['dock_only'\]"):
        written.check_compatible(_config(tmp_path, dock_only=not written_by_dock), __version__)


@pytest.mark.parametrize("dock_only", [True, False])
def test_check_compatible_accepts_the_same_mode(tmp_path, dock_only):
    written = RunProvenance.capture(_config(tmp_path, dock_only=dock_only), __version__)

    written.check_compatible(_config(tmp_path, dock_only=dock_only), __version__)


@pytest.mark.parametrize("dock_only", [True, False])
def test_a_legacy_fingerprint_still_resumes_in_the_same_mode(tmp_path, dock_only):
    written = _legacy(RunProvenance.capture(_config(tmp_path, dock_only=dock_only), __version__))

    written.check_compatible(_config(tmp_path, dock_only=dock_only), __version__)


def test_a_legacy_fingerprint_does_not_hide_another_mismatch(tmp_path):
    written = _legacy(RunProvenance.capture(_config(tmp_path, dock_only=True), __version__))
    other = _base_config(
        tmp_path, dock_only=True, keep_raw_docking_output=tmp_path / "poses",
        score_threshold=-1.0, overwrite=False,
    )

    with pytest.raises(WriterError, match="score_threshold"):
        written.check_compatible(other, __version__)


# ---------------------------------------------------------------------------
# The summary statuses
# ---------------------------------------------------------------------------


def _row(status: str, index: int = 0) -> dict:
    return {"status": status, "candidate_index": str(index), "identifier": f"C{index}"}


@pytest.mark.parametrize("status", ["ok", "zero_interactions", "gated", "filtered"])
def test_a_full_run_resumes_every_status_except_docked(status):
    refuse_mixed_dock_only_summary({0: _row(status)}, dock_only=False, summary_csv_path=Path("s.csv"))


@pytest.mark.parametrize("status", ["docked", "gated", "filtered"])
def test_a_dock_only_run_resumes_every_status_except_the_analysed_ones(status):
    refuse_mixed_dock_only_summary({0: _row(status)}, dock_only=True, summary_csv_path=Path("s.csv"))


def test_a_full_run_refuses_a_dock_only_checkpoint():
    with pytest.raises(WriterError) as excinfo:
        refuse_mixed_dock_only_summary(
            {0: _row("docked"), 1: _row("ok", 1)}, dock_only=False, summary_csv_path=Path("s.csv"),
        )
    assert "dock-only run (`dock`)" in str(excinfo.value)
    assert "`dock2md dock`" in str(excinfo.value.fix_suggestion)
    assert "--overwrite" in str(excinfo.value.fix_suggestion)


@pytest.mark.parametrize("status", ["ok", "zero_interactions"])
def test_a_dock_only_run_refuses_a_full_run_checkpoint(status):
    with pytest.raises(WriterError) as excinfo:
        refuse_mixed_dock_only_summary({0: _row(status)}, dock_only=True, summary_csv_path=Path("s.csv"))
    assert "full run (`run`)" in str(excinfo.value)
    assert "dock2md run" in str(excinfo.value.fix_suggestion)


# ---------------------------------------------------------------------------
# End to end through RunEngine
# ---------------------------------------------------------------------------


def _crash_on_nth_dock(monkeypatch, n: int) -> None:
    real_execute = VinaRunner.execute
    calls = {"count": 0}

    def execute(self, receptor, ligand_path, box, workspace):
        calls["count"] += 1
        if calls["count"] == n:
            raise _Crash()
        return real_execute(self, receptor, ligand_path, box, workspace)

    monkeypatch.setattr(VinaRunner, "execute", execute)


def _interrupted_dock_checkpoint(monkeypatch, tmp_path) -> Path:
    """`dock` docks AAA and dies on BBB."""

    _fake_dock_only_pipeline(monkeypatch, tmp_path, SCORES)
    _crash_on_nth_dock(monkeypatch, 2)
    with pytest.raises(_Crash):
        RunEngine(RunConfig(**{**_kwargs(tmp_path, dock_only=True), "overwrite": True})).run()
    return tmp_path / "out.csv"


def _kwargs(tmp_path: Path, *, dock_only: bool) -> dict:
    config = _config(tmp_path, dock_only=dock_only)
    return {
        "receptor": config.receptor, "ligands": config.ligands, "csv_output": config.csv_output,
        "score_threshold": config.score_threshold, "box_center": config.box_center,
        "engine": config.engine, "overwrite": config.overwrite, "dock_only": dock_only,
        **({"keep_raw_docking_output": tmp_path / "poses"} if dock_only else {}),
    }


def test_run_refuses_to_resume_a_dock_checkpoint_it_can_identify(monkeypatch, tmp_path):
    csv_path = _interrupted_dock_checkpoint(monkeypatch, tmp_path)
    summary = InteractionDatasetWriter.derive_summary_path(csv_path)
    before = [p.read_bytes() for p in (csv_path, summary)]

    with pytest.raises((WriterError, DockingRunnerError), match="dock_only"):
        RunEngine(RunConfig(**{**_kwargs(tmp_path, dock_only=False), "resume": "always"})).run()

    assert [p.read_bytes() for p in (csv_path, summary)] == before


def test_run_refuses_a_legacy_dock_checkpoint_by_its_statuses(monkeypatch, tmp_path):
    csv_path = _interrupted_dock_checkpoint(monkeypatch, tmp_path)
    summary = InteractionDatasetWriter.derive_summary_path(csv_path)
    path = run_provenance_path(csv_path)
    payload = json.loads(path.read_text())
    payload["effective_config"].pop("dock_only")  # as written before DD-494
    path.write_text(json.dumps(payload))
    before = [p.read_bytes() for p in (csv_path, summary)]

    with pytest.raises((WriterError, DockingRunnerError), match="dock-only run"):
        RunEngine(RunConfig(**{**_kwargs(tmp_path, dock_only=False), "resume": "always"})).run()

    assert [p.read_bytes() for p in (csv_path, summary)] == before


def test_dock_refuses_a_legacy_full_run_checkpoint_by_its_statuses(monkeypatch, tmp_path):
    _fake_dock_only_pipeline(monkeypatch, tmp_path, SCORES)
    csv_path = tmp_path / "out.csv"
    with InteractionDatasetWriter(csv_path, overwrite=True) as writer:
        writer.write_summary(ProcessingSummaryRecord(
            identifier="AAA", pose=1, cid=None, ligand_source="explicit_ligand", status="ok",
            interaction_count=2, chemistry_basis="reference_chemistry", candidate_index=0,
        ))
    legacy = _legacy(RunProvenance.capture(_config(tmp_path, dock_only=False), __version__))
    legacy.write(run_provenance_path(csv_path))
    before = csv_path.read_bytes()

    with pytest.raises((WriterError, DockingRunnerError), match="full run"):
        RunEngine(RunConfig(**{**_kwargs(tmp_path, dock_only=True), "resume": "always"})).run()

    assert csv_path.read_bytes() == before


def test_a_legacy_dock_checkpoint_still_resumes_under_dock(monkeypatch, tmp_path):
    csv_path = _interrupted_dock_checkpoint(monkeypatch, tmp_path)
    path = run_provenance_path(csv_path)
    payload = json.loads(path.read_text())
    payload["effective_config"].pop("dock_only")
    path.write_text(json.dumps(payload))
    monkeypatch.undo()
    monkeypatch.setattr(
        "dock2md.run_engine.coordinator.require_box_encloses_receptor", lambda *a, **k: 0,
    )
    monkeypatch.setattr(VinaRunner, "get_version_info", lambda self: "vina-test")
    _fake_dock_only_pipeline(monkeypatch, tmp_path, SCORES)

    RunEngine(RunConfig(**{**_kwargs(tmp_path, dock_only=True), "resume": "always"})).run()

    with InteractionDatasetWriter.derive_summary_path(csv_path).open(newline="") as handle:
        import csv

        assert [row["identifier"] for row in csv.DictReader(handle)] == ["AAA", "BBB", "CCC"]


def test_a_dock_run_resumes_a_dock_checkpoint_and_says_so_in_its_provenance(monkeypatch, tmp_path):
    csv_path = _interrupted_dock_checkpoint(monkeypatch, tmp_path)
    monkeypatch.undo()
    monkeypatch.setattr(
        "dock2md.run_engine.coordinator.require_box_encloses_receptor", lambda *a, **k: 0,
    )
    monkeypatch.setattr(VinaRunner, "get_version_info", lambda self: "vina-test")
    _fake_dock_only_pipeline(monkeypatch, tmp_path, SCORES)

    RunEngine(RunConfig(**{
        **_kwargs(tmp_path, dock_only=True), "resume": "always",
        "run_manifest": tmp_path / "run_manifest.json",
    })).run()

    provenance = (tmp_path / "PROVENANCE.md").read_text()
    assert "- Resumed run: yes (1 compound(s) completed by an earlier invocation)" in provenance
    assert PLIP_CLAIM not in provenance
    manifest = json.loads((tmp_path / "run_manifest.json").read_text())
    assert manifest["command"] == "dock"
    assert manifest["run_stage"]["resume_used"] is True


def test_build_effective_configuration_default_is_unchanged():
    """The builder's default is still `interactions_enabled=True` (a full run)."""

    config = RunConfig(
        receptor="r.pdb", ligands="l.smi", csv_output="o.csv", score_threshold=0.0,
        box_center=(0.0, 0.0, 0.0),
    )
    assert build_effective_configuration(config)["interactions_enabled"] is True
