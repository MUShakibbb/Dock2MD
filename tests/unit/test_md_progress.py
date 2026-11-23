"""
test_md_progress.py

DD-069 amendment (2026-08-10): pure-Python tests for `md_progress.py`
against captured/synthetic real GROMACS `.log`/`.mdp` text -- no
subprocess, no real GROMACS binary needed. Fixture text is copied
verbatim (or trivially shortened) from real logs produced by the
live DD-151 campaign run this module was built to observe.
"""

from __future__ import annotations

import os

from dock2md.md_progress import (
    compute_stage_progress,
    detect_active_stage,
    format_stage_progress,
    is_process_alive,
    is_stage_finished,
    parse_last_step_time,
    parse_reported_performance_ns_per_day,
    read_planned_stage_extent,
)

_RUNNING_LOG = """\
   Energies (kJ/mol)
           Bond          Angle    Proper Dih. Per. Imp. Dih.          LJ-14

           Step           Time
         172000      344.00000

   Energies (kJ/mol)
           Bond          Angle    Proper Dih. Per. Imp. Dih.          LJ-14
"""

_CPI_APPENDED_LOG = """\
           Step           Time
          50000      100.00000

           Step           Time
          50000      100.00000

           Step           Time
          75000      150.00000
"""

_FINISHED_LOG = """\
           Step           Time
         500000     1000.00000

               Core t (s)   Wall t (s)        (%)
       Time:    20906.078     2613.261      800.0
                 (ns/day)    (hour/ns)    (ms/step)  (Matom*steps/s)
Performance:        8.266        2.904       20.906            2.631
Finished mdrun on rank 0 Mon Aug 10 18:44:07 2026
"""

_FRESH_LOG = """\
Log file opened on Mon Aug 10 21:52:00 2026
Host: node1  pid: 12345  Rank ID: 0  Number of ranks:  1
"""

_PRODUCTION_MDP = "dt                      = 0.002\nnsteps                  = 500000\n"
_EM_MDP = "nsteps                  = 50000\n"


def test_parse_last_step_time_prefers_the_last_block():
    assert parse_last_step_time(_RUNNING_LOG) == (172000, 344.0)


def test_parse_last_step_time_uses_last_not_first_for_cpi_continuation():
    """A `-cpi` continuation appends to the existing log rather than
    overwriting it -- an early block from before the checkpoint restart
    must never be read as current."""

    assert parse_last_step_time(_CPI_APPENDED_LOG) == (75000, 150.0)


def test_parse_last_step_time_returns_none_for_a_fresh_stage():
    assert parse_last_step_time(_FRESH_LOG) is None


def test_is_stage_finished():
    assert is_stage_finished(_FINISHED_LOG) is True
    assert is_stage_finished(_RUNNING_LOG) is False


def test_parse_reported_performance_ns_per_day():
    assert parse_reported_performance_ns_per_day(_FINISHED_LOG) == 8.266
    assert parse_reported_performance_ns_per_day(_RUNNING_LOG) is None


def test_read_planned_stage_extent():
    assert read_planned_stage_extent(_PRODUCTION_MDP) == (500000, 0.002)
    assert read_planned_stage_extent("no relevant keys here") is None


def test_is_process_alive_true_for_self():
    assert is_process_alive(os.getpid()) is True


def test_is_process_alive_false_for_a_pid_that_cannot_exist():
    # PID 1 always exists on a real system; use a value far beyond any
    # plausible PID space instead of guessing a "safe" dead PID.
    assert is_process_alive(2**30) is False


def test_detect_active_stage_picks_the_latest_unfinished(tmp_path):
    sim_dir = tmp_path / "sim"
    sim_dir.mkdir()
    (sim_dir / "minimize.log").write_text(_FINISHED_LOG)
    (sim_dir / "solvent_relax.log").write_text(_FINISHED_LOG)
    (sim_dir / "thermalize.log").write_text(_RUNNING_LOG)

    stage_order = ("minimize", "solvent_relax", "thermalize", "density_relax")
    assert detect_active_stage(sim_dir, stage_order) == "thermalize"


def test_detect_active_stage_returns_none_when_everything_is_finished(tmp_path):
    sim_dir = tmp_path / "sim"
    sim_dir.mkdir()
    (sim_dir / "minimize.log").write_text(_FINISHED_LOG)

    assert detect_active_stage(sim_dir, ("minimize",)) is None


def test_compute_stage_progress_time_based_without_prior_sample_has_no_rate():
    """First-ever poll: real progress fraction, but no rate/ETA can be
    honestly computed from a single sample -- confidence stays
    'unknown', never fabricated."""

    progress = compute_stage_progress("production_v2", _RUNNING_LOG, _PRODUCTION_MDP)
    assert progress.progress_fraction == 172000 / 500000
    assert progress.rate_ns_per_day is None
    assert progress.eta_seconds is None
    assert progress.confidence == "unknown"


def test_compute_stage_progress_time_based_with_prior_sample_yields_a_rate():
    progress = compute_stage_progress(
        "production_v2", _RUNNING_LOG, _PRODUCTION_MDP,
        prior_sample=(300.0, 1000.0), wall_clock_now=1300.0,
    )
    # 44 ps advanced over 300 s wall clock.
    expected_ns_per_day = (44.0 / 1000.0) / 300.0 * 86400.0
    assert progress.rate_ns_per_day is not None
    assert abs(progress.rate_ns_per_day - expected_ns_per_day) < 1e-6
    assert progress.eta_seconds is not None
    assert progress.confidence == "low"
    assert progress.rate_is_measured is False


def test_compute_stage_progress_finished_stage_uses_measured_performance():
    progress = compute_stage_progress("thermalize", _FINISHED_LOG, _PRODUCTION_MDP)
    assert progress.finished is True
    assert progress.progress_fraction == 1.0
    assert progress.rate_ns_per_day == 8.266
    assert progress.rate_is_measured is True
    assert progress.confidence == "moderate"
    assert progress.eta_seconds is None  # already finished


def test_compute_stage_progress_em_is_step_budget_not_time_fraction():
    progress = compute_stage_progress(
        "minimize",
        "           Step           Time\n         31150       62.30000\n",
        _EM_MDP,
    )
    assert progress.kind == "step_budget"
    assert progress.current_step == 31150
    assert progress.progress_fraction == 31150 / 50000
    # EM never gets a time-based ETA.
    assert progress.eta_seconds is None


def test_compute_stage_progress_dead_process_is_reported_not_hidden():
    progress = compute_stage_progress(
        "production_v2", _RUNNING_LOG, _PRODUCTION_MDP, pid=2**30,
    )
    assert progress.process_alive is False
    rendered = format_stage_progress(progress)
    assert "NOT RUNNING" in rendered


def test_format_stage_progress_never_prints_none():
    progress = compute_stage_progress("production_v2", _FRESH_LOG, _PRODUCTION_MDP)
    rendered = format_stage_progress(progress)
    assert "None" not in rendered
    assert "unknown" in rendered.lower()
