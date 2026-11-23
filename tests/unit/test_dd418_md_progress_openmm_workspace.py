"""
DD-418: `md progress` on an OpenMM workspace says it cannot report it, instead of "nothing in progress".

Colab finding F-38: an OpenMM `md run` polled every 8 s for its whole 308 s answered "No stage
currently in progress" (exit 0) on every poll while em, nvt, npt and production ran, because the
command reads GROMACS's `sim/<stage>.log`/`.mdp` and the OpenMM engine writes neither.
"""

from __future__ import annotations

import json

from dock2md.cli import CLI
from dock2md.md_progress import openmm_workspace_evidence

_V1_STAGES = ("em", "nvt", "npt", "production")
_STATE_CSV = '#"Step","Time (ps)","Potential Energy (kJ/mole)"\n500,1.0,-422255.4\n'
_GROMACS_LOG = "           Step           Time\n            500        1.00000\n"
_GROMACS_MDP = "nsteps = 50000\ndt = 0.002\n"


def _provenance(workspace, engine):
    effective = {"mode": "complex", "protocol": {}}
    if engine is not None:
        effective["engine"] = engine
    (workspace / "md.ledger.run_provenance.json").write_text(
        json.dumps({"dock2md_version": "0.4.0", "effective_config": effective}), encoding="utf-8",
    )


def _md_progress(workspace, capsys):
    cli = CLI()
    rc = cli._run_md_progress(cli.parser.parse_args(["md", "progress", str(workspace)]))
    captured = capsys.readouterr()
    return rc, captured.out, captured.err


def test_recorded_openmm_engine_is_refused_while_em_has_written_nothing(tmp_path, capsys):
    """The F-38 case at its earliest: OpenMM's em writes no file in sim/ until it ends."""

    (tmp_path / "sim").mkdir()
    _provenance(tmp_path, "openmm")
    rc, out, err = _md_progress(tmp_path, capsys)
    assert rc == 1
    assert "No stage currently in progress" not in out
    assert "is an OpenMM run (md.ledger.run_provenance.json records engine: openmm)" in err
    assert "md.ledger.csv" in err and "sim/<stage>.state.csv" in err


def test_recorded_openmm_engine_is_refused_during_production(tmp_path, capsys):
    sim = tmp_path / "sim"
    sim.mkdir()
    _provenance(tmp_path, "openmm")
    (sim / "em.state.xml").write_text("<State/>", encoding="utf-8")
    (sim / "nvt.chk").write_bytes(b"\0")
    (sim / "production.state.csv").write_text(_STATE_CSV, encoding="utf-8")
    rc, out, err = _md_progress(tmp_path, capsys)
    assert (rc, out) == (1, "")
    assert "OpenMM run" in err


def test_a_record_older_than_the_engine_key_falls_back_to_openmm_stage_files(tmp_path, capsys):
    """Records written before DD-325 hold no `engine`; OpenMM's own files still identify the run."""

    sim = tmp_path / "sim"
    sim.mkdir()
    _provenance(tmp_path, None)
    (sim / "nvt.chk").write_bytes(b"\0")
    (sim / "nvt.state.csv").write_text(_STATE_CSV, encoding="utf-8")
    rc, _, err = _md_progress(tmp_path, capsys)
    assert rc == 1
    assert "sim/ holds OpenMM stage files (nvt.chk, nvt.state.csv) and no stage .log" in err


def test_an_unreadable_record_does_not_crash_the_command(tmp_path):
    sim = tmp_path / "sim"
    sim.mkdir()
    (tmp_path / "md.ledger.run_provenance.json").write_text("{not json", encoding="utf-8")
    (sim / "production.state.csv").write_text(_STATE_CSV, encoding="utf-8")
    assert openmm_workspace_evidence(tmp_path, sim, _V1_STAGES) is not None
    (sim / "production.state.csv").unlink()
    assert openmm_workspace_evidence(tmp_path, sim, _V1_STAGES) is None


def test_a_gromacs_run_is_reported_as_before(tmp_path, capsys):
    sim = tmp_path / "sim"
    sim.mkdir()
    _provenance(tmp_path, "gromacs")
    (sim / "nvt.log").write_text(_GROMACS_LOG, encoding="utf-8")
    (sim / "nvt.mdp").write_text(_GROMACS_MDP, encoding="utf-8")
    rc, out, err = _md_progress(tmp_path, capsys)
    assert rc == 0
    assert "Stage: nvt" in out
    assert "OpenMM" not in err


def test_a_gromacs_stage_log_wins_over_a_stray_openmm_like_file(tmp_path):
    """Without a recorded engine, a stage `.log` means GROMACS: the file fallback never fires."""

    sim = tmp_path / "sim"
    sim.mkdir()
    (sim / "em.log").write_text(_GROMACS_LOG, encoding="utf-8")
    (sim / "notes.state.csv").write_text(_STATE_CSV, encoding="utf-8")
    assert openmm_workspace_evidence(tmp_path, sim, _V1_STAGES) is None


def test_a_finished_gromacs_workspace_still_says_nothing_is_in_progress(tmp_path, capsys):
    sim = tmp_path / "sim"
    sim.mkdir()
    (sim / "production.log").write_text(_GROMACS_LOG + "Finished mdrun on rank 0\n", encoding="utf-8")
    rc, out, _ = _md_progress(tmp_path, capsys)
    assert rc == 0
    assert "No stage currently in progress" in out
