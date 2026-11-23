"""
test_thermodynamics_analyzer.py

DD-100 Slice 1: pure-Python validation of `ThermodynamicsAnalyzer`'s
guard logic and energy-term-listing parser -- no real GROMACS
subprocess call here (the real, positive `gmx energy` path is already
exercised end-to-end by `test_analysis_engine_runs_default_capabilities`
in tests/integration/test_analysis_engine_real.py, against a real
production `.edr` that test's own pipeline produces).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.exceptions import AnalysisError
from dock2md.thermodynamics_analysis import _ENERGY_TERM_RE, _TARGET_TERMS, ThermodynamicsAnalyzer

# Real `gmx energy` term-listing text, copied verbatim from a real run
# against a real `.edr` (see DD-100) -- confirms the parser survives
# real GROMACS formatting (variable column spacing, hyphenated/dotted
# term names), not a synthetic approximation of it.
_REAL_LISTING_TEXT = """
  1  Bond             2  Angle            3  Proper-Dih.      4  Per.-Imp.-Dih.
  5  LJ-14            6  Coulomb-14       7  LJ-(SR)          8  Disper.-corr.
  9  Coulomb-(SR)    10  Coul.-recip.    11  Potential       12  Kinetic-En.
 13  Total-Energy    14  Conserved-En.   15  Temperature     16  Pres.-DC
 17  Pressure        18  Constr.-rmsd    19  Box-X           20  Box-Y
 21  Box-Z           22  Volume          23  Density         24  pV
"""


def test_energy_term_regex_parses_real_gmx_energy_listing():
    terms = {
        match.group(2): int(match.group(1))
        for match in _ENERGY_TERM_RE.finditer(_REAL_LISTING_TEXT)
    }
    for term in _TARGET_TERMS:
        assert term in terms, f"{term!r} missing from parsed listing"
    assert terms["Temperature"] == 15
    assert terms["Pressure"] == 17
    assert terms["Volume"] == 22
    assert terms["Box-Z"] == 21


class _FakeCoordinatePath:
    def __init__(self, parent: Path):
        self.parent = parent


class _FakeAuthoritativeState:
    def __init__(self, sim_dir: Path):
        self.coordinate_path = _FakeCoordinatePath(sim_dir)


class _FakeSimulationRun:
    def __init__(self, sim_dir: Path, *, completed: bool = True, stage_name: str = "production"):
        self.stage_status = {stage_name: "completed" if completed else "failed"}
        self.authoritative_state = _FakeAuthoritativeState(sim_dir)


def test_refuses_when_production_stage_did_not_complete(tmp_path):
    run = _FakeSimulationRun(tmp_path, completed=False)
    with pytest.raises(AnalysisError, match="did not complete"):
        ThermodynamicsAnalyzer().run(run, tmp_path / "out")


def test_refuses_when_no_edr_exists(tmp_path):
    """
    DD-100's own GROMACS-only guard: an OpenMM-produced `SimulationRun`
    has a `production` stage marked 'completed' but writes no
    `production.edr` at all (OpenMM has no `.edr`; it reports
    thermodynamic state through `StateDataReporter` instead, not wired
    into this analyzer). Must refuse clearly, not silently no-op or
    crash on a missing-file traceback.
    """

    run = _FakeSimulationRun(tmp_path, completed=True)
    with pytest.raises(AnalysisError, match="GROMACS-only"):
        ThermodynamicsAnalyzer().run(run, tmp_path / "out")


def test_v1_thermodynamics_still_resolves_production_by_default(tmp_path):
    """v1 callers pass no `production_stage_name` at all -- the default
    must stay exactly 'production', unchanged."""

    run = _FakeSimulationRun(tmp_path, completed=True, stage_name="production")
    with pytest.raises(AnalysisError, match="GROMACS-only"):
        ThermodynamicsAnalyzer().run(run, tmp_path / "out")


def test_v2_thermodynamics_resolves_production_v2_stage_name(tmp_path):
    """
    DD-151 campaign finding (2026-08-11): `ThermodynamicsAnalyzer` used
    to hardcode 'production' with no way to override it, so a real v2
    run -- whose production stage is legitimately named 'production_v2'
    -- always failed with "the 'production' stage did not complete"
    even after production_v2 finished cleanly (1000/1000 ps, confirmed
    via the campaign's actual failed run). Passing
    `production_stage_name="production_v2"` must resolve the real
    stage instead of the v1 default, and progress past the
    stage-completion guard to the next real check (missing .edr, in
    this fixture -- proving the v1-hardcoded name is no longer used).
    """

    run = _FakeSimulationRun(tmp_path, completed=True, stage_name="production_v2")
    with pytest.raises(AnalysisError, match="GROMACS-only"):
        ThermodynamicsAnalyzer().run(run, tmp_path / "out", production_stage_name="production_v2")


def test_v2_stage_name_is_not_satisfied_by_a_v1_shaped_run(tmp_path):
    """The inverse of the real bug: a run whose only completed stage is
    'production' must NOT be accepted when 'production_v2' is
    requested -- proves the parameter is actually consulted, not
    ignored in either direction."""

    run = _FakeSimulationRun(tmp_path, completed=True, stage_name="production")
    with pytest.raises(AnalysisError, match="'production_v2'.*did not complete"):
        ThermodynamicsAnalyzer().run(run, tmp_path / "out", production_stage_name="production_v2")
