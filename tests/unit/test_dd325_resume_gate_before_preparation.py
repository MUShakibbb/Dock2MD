"""
test_dd325_resume_gate_before_preparation.py

DD-325 (b): `md run --resume` checks the new invocation against the record of the
run it continues BEFORE anything is prepared. The gate used to sit after the
preparation step, so a refused resume had already replaced `prep/` (probed:
`temperature_k` 300 -> 310 printed "System preparation ... done" and then
refused, with new checksums on every `prep/*.gro`).

Uses the same fake engines as `test_md_run_orchestrator_dispatch.py`; what is
asserted is ORDER -- which calls happened, and which did not.
"""

from __future__ import annotations

from dataclasses import replace

import pytest

import dock2md.md_run_orchestrator as orch
from dock2md.exceptions import MDResumeError
from tests.unit.test_md_run_orchestrator_dispatch import _Recorder, _make_config, _patch_engines


def _fresh_run(monkeypatch, tmp_path, **config_kwargs):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = _make_config(tmp_path, mode="apo", **config_kwargs)
    orch.run_md_workflow(config)
    return config


def test_a_refused_resume_does_not_prepare_anything(monkeypatch, tmp_path):
    config = _fresh_run(monkeypatch, tmp_path)

    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    changed = replace(config, resume=True, protocol={"temperature_k": 310.0})
    with pytest.raises(MDResumeError, match="does not match"):
        orch.run_md_workflow(changed)

    touched = [c for c in recorder.calls if c.startswith(("PreparationEngine", "SimulationEngine", "AnalysisEngine"))]
    assert touched == [], f"a refused resume must not reach preparation, simulation or analysis: {touched}"
    assert not any(c.startswith("resolve_") for c in recorder.calls), "nor resolve devices"


def test_a_refused_resume_leaves_the_prepared_system_directory_alone(monkeypatch, tmp_path):
    """The fake preparation engine WRITES into prep/ like the real one, so a late gate would show."""

    from tests.unit.test_md_run_orchestrator_dispatch import _fake_prepared_system

    config = _fresh_run(monkeypatch, tmp_path)
    prep = config.workspace / "prep"
    prep.mkdir(exist_ok=True)
    marker = prep / "system_ions.gro"
    marker.write_text("original prepared system\n")

    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)

    class WritingPreparationEngine:
        def prepare_apo(self, receptor_path, force_field_family_arg, workspace, *, solvation_config=None):
            workspace.mkdir(parents=True, exist_ok=True)
            (workspace / "system_ions.gro").write_text("REWRITTEN by preparation\n")
            return _fake_prepared_system(force_field_family_arg, has_ligand=False)

    monkeypatch.setattr(orch, "_build_preparation_backend", lambda config, ff_dir_overrides: WritingPreparationEngine())

    with pytest.raises(MDResumeError):
        orch.run_md_workflow(replace(config, resume=True, protocol={"temperature_k": 310.0}))
    assert marker.read_text() == "original prepared system\n"

    # control: the same fake DOES rewrite the file when the resume is accepted (DD-324, unchanged here)
    orch.run_md_workflow(replace(config, resume=True))
    assert marker.read_text() == "REWRITTEN by preparation\n"


def test_an_accepted_resume_still_prepares_as_before(monkeypatch, tmp_path):
    """DD-324 is a separate question; this change must not alter an accepted resume."""

    config = _fresh_run(monkeypatch, tmp_path)

    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    orch.run_md_workflow(replace(config, resume=True))

    assert "PreparationEngine.prepare_apo" in recorder.calls
    assert any(c.startswith("SimulationEngine.run_all_stages") for c in recorder.calls)


def test_resume_with_no_prior_record_is_not_refused(monkeypatch, tmp_path):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    orch.run_md_workflow(_make_config(tmp_path, mode="apo", resume=True))
    assert "PreparationEngine.prepare_apo" in recorder.calls


def test_every_replicas_record_is_checked_before_preparation(monkeypatch, tmp_path):
    config = _fresh_run(monkeypatch, tmp_path, resume=False)
    config = replace(config, replicas=2)
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    orch.run_md_workflow(config)  # two fresh replicas, each writes its own record

    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    with pytest.raises(MDResumeError):
        orch.run_md_workflow(replace(config, resume=True, protocol={"temperature_k": 310.0}))
    assert not any(c.startswith("PreparationEngine") for c in recorder.calls)
