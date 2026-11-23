"""
DD-339/340/341: three ways one failure was told more than once, or told
in the maintainer's words rather than the user's.

DD-339 -- the DD-199 identity-gate warning was maintainer prose. It named
a DD number, an internal gate and two internal strategy numbers ("rather
than attempting Step 1/Step 2"), and its reason ended with a paragraph
arguing why the gate should exist ("not something a permissive match
should paper over") -- addressed to whoever might weaken it, useless to
someone whose two files simply disagree.

DD-340 -- `screen` restated every failure. Stage 1 logged one warning per
failed compound/pose; stage 2 logged the same identifier, pose, stage and
message again as "Excluded from fingerprints"; the closing error made
three. A standalone `fingerprint` run still reports them, because there
the rows are news -- it reads a summary CSV some earlier invocation
wrote.

DD-341 -- `batch` restated one cause per compound. The recorded skip
reason embedded the compound's own identifier, so fourteen jobs skipped
because no `-l/--ligand-dir` was passed recorded fourteen *distinct*
reasons and the summary could not tell it was one cause.
"""

from __future__ import annotations

import logging
import shutil
from pathlib import Path
from types import SimpleNamespace

import pytest

from dock2md.cli import CLI
from dock2md.exceptions import Dock2MDError
from dock2md.fingerprint_engine import FingerprintEngine

FIXTURE = Path(__file__).resolve().parents[1] / "fixtures" / "cid3152"
IDENTIFIER = "cid3152_docking"


# ------------------------------------------------------------ DD-339


def _gate_reason(reference_n: int, pose_n: int) -> str:
    from dock2md.chemistry import AtomMapper

    reference = [object()] * reference_n
    pose = [object()] * pose_n
    _ok, reason = AtomMapper._identity_gate(reference, pose, {})
    return reason or ""


def test_the_count_mismatch_reason_states_the_measurement():
    reason = _gate_reason(13, 28)
    assert "Heavy-atom count differs" in reason, "pinned: reaches the summary CSV"
    assert "reference has 13" in reason
    assert "pose has 28" in reason


def test_the_count_mismatch_reason_drops_the_design_argument():
    """The defect itself."""

    reason = _gate_reason(13, 28)
    assert "paper over" not in reason
    assert "signature of a genuine" not in reason


# ------------------------------------------------------------ DD-341


@pytest.fixture
def dock_dir(tmp_path):
    path = tmp_path / "dock"
    path.mkdir()
    for name in ("A", "B", "C"):
        shutil.copy(FIXTURE / "cid3152_docking.pdbqt", path / f"{name}.pdbqt")
    return path


def _batch_md_no_ligdir(dock_dir, out):
    cli = CLI()
    args = cli.parser.parse_args([
        "batch", "-r", str(FIXTURE / "receptor.pdb"), "-d", str(dock_dir),
        "--pose", "1", "-o", str(out), "--overwrite", "--mode", "md",
    ])
    with pytest.raises(Dock2MDError, match=r"no complexes were built"):
        cli._run_batch(args)


def test_one_cause_is_summarized_once(dock_dir, tmp_path, capsys):
    _batch_md_no_ligdir(dock_dir, tmp_path / "out")
    err = capsys.readouterr().err

    assert "skipped 3 jobs, same reason:" in err
    assert err.count("--mode md needs reference chemistry") == 1, (
        "the shared cause appears once in the summary, not once per compound"
    )


def test_every_name_is_still_printed(dock_dir, tmp_path, capsys):
    """Grouping shortens the report; it must not drop anything."""

    _batch_md_no_ligdir(dock_dir, tmp_path / "out")
    err = capsys.readouterr().err
    for name in ("A.pdbqt", "B.pdbqt", "C.pdbqt"):
        assert name in err


def test_the_live_warnings_keep_the_per_compound_filenames(dock_dir, tmp_path, caplog):
    """The feed stays specific -- that is what makes it actionable for one
    compound -- while the recorded reason is the groupable cause."""

    caplog.set_level(logging.DEBUG)
    _batch_md_no_ligdir(dock_dir, tmp_path / "out")
    warnings = [r.getMessage() for r in caplog.records if r.levelno == logging.WARNING]
    assert any("'A.sdf'/'A.mol2'" in m for m in warnings)
    assert any("identifier 'B'" in m for m in warnings)


def test_a_single_skip_is_formatted_exactly_as_before(tmp_path, capsys):
    """A group of one keeps DD-278's original line, which is the common
    case and what its tests pin."""

    dock = tmp_path / "dock"
    dock.mkdir()
    shutil.copy(FIXTURE / "cid3152_docking.pdbqt", dock / "only.pdbqt")
    _batch_md_no_ligdir(dock, tmp_path / "out")
    err = capsys.readouterr().err
    assert "  skipped only.pdbqt: " in err
    assert "same reason" not in err


# ------------------------------------------------------------ DD-340


def _drive_fingerprint_run(monkeypatch, tmp_path, *, report_failed_rows):
    """
    Drive the real `FingerprintEngine.run` far enough to reach the
    excluded-rows loop, with its data layer stubbed. Asserting on the
    constructor alone would pass against the unfixed code, since the flag
    is only meaningful where `run` reads it.
    """

    from dock2md import fingerprint_engine as mod

    failed = [{
        "identifier": "3152", "pose": "1",
        "failure_stage": "reconstruction", "message": "FileMissingError: nope",
    }]
    monkeypatch.setattr(mod, "read_interaction_rows", lambda *_a, **_k: [])
    monkeypatch.setattr(mod, "read_summary_rows", lambda *_a, **_k: [])
    monkeypatch.setattr(mod, "build_fingerprints", lambda *_a, **_k: ([], failed))
    monkeypatch.setattr(mod, "write_sparse_csv", lambda *_a, **_k: None)

    from dock2md.utils import FingerprintConfig

    config = FingerprintConfig(
        interactions_csv=tmp_path / "i.csv",
        summary_csv=tmp_path / "i.summary.csv",
        output=tmp_path / "f.csv",
    )
    engine = FingerprintEngine(config, report_failed_rows=report_failed_rows)
    try:
        engine.run()
    except Exception:
        # Reaching the excluded-rows loop is all this needs; the stages
        # after it want a real dataset.
        pass


def test_a_standalone_fingerprint_run_reports_each_excluded_row(monkeypatch, tmp_path, caplog):
    """The standalone command is the one caller for whom these rows are
    news -- it reads a summary CSV some earlier invocation wrote."""

    caplog.set_level(logging.DEBUG)
    _drive_fingerprint_run(monkeypatch, tmp_path, report_failed_rows=True)
    assert any("Excluded from fingerprints" in r.getMessage() for r in caplog.records)


def test_an_embedded_run_does_not_restate_them(monkeypatch, tmp_path, caplog):
    """The defect itself: inside a screen, stage 1 already said this."""

    caplog.set_level(logging.DEBUG)
    _drive_fingerprint_run(monkeypatch, tmp_path, report_failed_rows=False)
    assert not any("Excluded from fingerprints" in r.getMessage() for r in caplog.records)


def test_the_count_line_survives_either_way(monkeypatch, tmp_path, caplog):
    """Suppressing the restatement must not hide how many were dropped."""

    caplog.set_level(logging.DEBUG)
    _drive_fingerprint_run(monkeypatch, tmp_path, report_failed_rows=False)
    assert any("1 failed compound/pose skipped" in r.getMessage() for r in caplog.records)


def test_screen_constructs_its_stage_with_reporting_off(monkeypatch, tmp_path):
    """
    Pins the wiring, not just the flag. Reverting `screen_engine.py` to
    `FingerprintEngine(config)` leaves the constructor tests green but
    fails this one.
    """

    from dock2md import screen_engine as mod

    seen = {}

    class _Fake:
        def __init__(self, config, *, report_failed_rows=True):
            seen["report_failed_rows"] = report_failed_rows

        def run(self):
            pass

    monkeypatch.setattr(mod, "FingerprintEngine", _Fake)

    engine = mod.ScreenEngine.__new__(mod.ScreenEngine)
    # Exactly the attributes `_run_fingerprint_stage` reads.
    engine.config = SimpleNamespace(
        feature_policy=None, overwrite=True, quiet=False,
        reference_id="x", reference_pose=1, requirement=None,
    )
    mod.ScreenEngine._run_fingerprint_stage(
        engine,
        interactions_csv=tmp_path / "i.csv",
        summary_csv=tmp_path / "i.summary.csv",
        fingerprints_csv=tmp_path / "f.csv",
        comparison_csv=tmp_path / "c.csv",
        screening_csv=tmp_path / "s.csv",
        retention_detail_csv=tmp_path / "r.csv",
    )

    assert seen["report_failed_rows"] is False
