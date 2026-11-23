"""
test_edr_reader.py

Pure-Python validation of `edr_reader.py`'s term-listing parser and
window-statistics logic -- no real GROMACS subprocess call (mirrors
`test_thermodynamics_analyzer.py`'s own split: the real, positive
`gmx energy` path belongs in `tests/integration/`, exercised against a
real `.edr`). `run_gmx_command` is monkeypatched here to return real,
verbatim `gmx energy` output copied from `test_thermodynamics_analyzer.py`'s
own fixture, so the parsing logic is exercised against real GROMACS
formatting quirks, not a synthetic approximation.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md import edr_reader
from dock2md.exceptions import AnalysisError, SimulationError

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
        for match in edr_reader._ENERGY_TERM_RE.finditer(_REAL_LISTING_TEXT)
    }
    assert terms["Temperature"] == 15
    assert terms["Density"] == 23


def test_read_edr_series_refuses_missing_file(tmp_path):
    with pytest.raises(SimulationError, match="No '.edr' file"):
        edr_reader.read_edr_series(
            tmp_path / "missing.edr", ("Density", "Temperature"), tmp_path,
        )


def _install_fake_gmx(monkeypatch, *, listing_text: str, energy_xvg_text: str):
    calls: list[list[str]] = []

    def _fake_run_gmx_command(gmx, args, *, cwd, timeout, input_text=""):
        calls.append(args)
        if "-o" in args:
            out_path = Path(args[args.index("-o") + 1])
            if "_listing" in out_path.name or out_path.name.startswith("_edr_reader_listing"):
                out_path.write_text("")
                return listing_text
            out_path.write_text(energy_xvg_text)
            return "wrote energy xvg"
        return listing_text

    monkeypatch.setattr(edr_reader, "run_gmx_command", _fake_run_gmx_command)
    monkeypatch.setattr(edr_reader, "resolve_binary", lambda name, override=None: "gmx")
    return calls


def test_read_edr_series_reorders_columns_by_term_number(tmp_path, monkeypatch):
    """
    Real, confirmed gotcha (carried from thermodynamics_analysis.py):
    `gmx energy` writes `.xvg` columns sorted by ascending term NUMBER,
    not by request order. Density (23) is requested before Temperature
    (15) here -- if the parser trusted request order it would swap the
    two series.
    """

    edr_path = tmp_path / "production.edr"
    edr_path.write_text("fake edr")

    energy_xvg = "0.0 300.1 997.2\n10.0 300.4 997.5\n20.0 299.9 997.1\n"
    _install_fake_gmx(monkeypatch, listing_text=_REAL_LISTING_TEXT, energy_xvg_text=energy_xvg)

    series = edr_reader.read_edr_series(edr_path, ("Density", "Temperature"), tmp_path)

    assert series["Temperature"] == ((0.0, 300.1), (10.0, 300.4), (20.0, 299.9))
    assert series["Density"] == ((0.0, 997.2), (10.0, 997.5), (20.0, 997.1))


def test_read_edr_series_returns_empty_for_absent_terms(tmp_path, monkeypatch):
    """An NVT-only listing (no Density term at all) must not fabricate one."""

    nvt_listing = "  1  Bond   2  Potential   3  Temperature\n"
    edr_path = tmp_path / "thermalize.edr"
    edr_path.write_text("fake edr")
    _install_fake_gmx(monkeypatch, listing_text=nvt_listing, energy_xvg_text="0.0 300.0\n")

    series = edr_reader.read_edr_series(edr_path, ("Density", "Temperature"), tmp_path)

    assert "Density" not in series
    assert "Temperature" in series


def test_assess_density_temperature_windows_to_early_frames(tmp_path, monkeypatch):
    edr_path = tmp_path / "production.edr"
    edr_path.write_text("fake edr")

    # Frames at 0/5/10/50/100 ps -- only the first three fall inside a
    # 20 ps window; the late frames must not pull the mean/stdev.
    energy_xvg = (
        "0.0 300.0 1000.0\n"
        "5.0 302.0 1002.0\n"
        "10.0 298.0 998.0\n"
        "50.0 500.0 1500.0\n"
        "100.0 600.0 1600.0\n"
    )
    _install_fake_gmx(monkeypatch, listing_text=_REAL_LISTING_TEXT, energy_xvg_text=energy_xvg)

    evidence = edr_reader.assess_density_temperature_at_production_start(
        edr_path, tmp_path, window_ps=20.0,
    )

    assert evidence.terms_available == ("Density", "Temperature")
    assert evidence.temperature_mean_k == pytest.approx(300.0)
    assert evidence.density_mean_kg_m3 == pytest.approx(1000.0)
    assert evidence.temperature_stdev_k > 0.0


def test_assess_density_temperature_reports_none_for_absent_term(tmp_path, monkeypatch):
    nvt_listing = "  1  Bond   2  Potential   3  Temperature\n"
    edr_path = tmp_path / "thermalize.edr"
    edr_path.write_text("fake edr")
    _install_fake_gmx(monkeypatch, listing_text=nvt_listing, energy_xvg_text="0.0 300.0\n5.0 301.0\n")

    evidence = edr_reader.assess_density_temperature_at_production_start(edr_path, tmp_path)

    assert evidence.density_mean_kg_m3 is None
    assert evidence.density_stdev_kg_m3 is None
    assert evidence.temperature_mean_k == pytest.approx(300.5)
