"""
test_dd342_md_log_surface.py

DD-342: MDAnalysis's "netCDF4 is not available" record is dropped, and only that record.
DD-343: an MD run's "Dependencies used" notice goes to stdout, once, and survives --quiet.

Before, a real `md run` printed `WARNING: netCDF4 is not available. Writing AMBER ncdf files will be
slow.` to stderr, which was also the only line `md run --quiet` printed there, and printed the
citation notice through the logger (stderr) while `interactions` and `screen` (DD-334) print it to
stdout.
"""

from __future__ import annotations

import logging
import subprocess
import sys
from dataclasses import replace

import pytest

import dock2md.md_run_orchestrator as orch
from dock2md.progress import set_quiet
from dock2md.third_party_logging import (
    _NETCDF4_LOGGER,
    _NetCDF4NoticeFilter,
    install_third_party_log_filters,
)
from tests.unit.test_md_run_orchestrator_dispatch import _Recorder, _make_config, _patch_engines

_NETCDF4 = "netCDF4 is not available. Writing AMBER ncdf files will be slow."


@pytest.fixture
def clean_amber_logger():
    """Leave the shared logger exactly as found, so no test depends on another's install."""

    target = logging.getLogger(_NETCDF4_LOGGER)
    saved = list(target.filters)
    target.filters = []
    yield target
    target.filters = saved


# ---------------------------------------------------------------- DD-342


def test_the_netcdf4_record_is_dropped(clean_amber_logger, caplog):
    install_third_party_log_filters()
    with caplog.at_level(logging.WARNING):
        clean_amber_logger.warning(_NETCDF4)
    assert _NETCDF4 not in caplog.text


def test_without_the_filter_the_record_does_reach_the_user(clean_amber_logger, caplog):
    # The control: proves the test above is not passing because the record never existed.
    with caplog.at_level(logging.WARNING):
        clean_amber_logger.warning(_NETCDF4)
    assert _NETCDF4 in caplog.text


def test_another_warning_on_the_same_logger_still_appears(clean_amber_logger, caplog):
    install_third_party_log_filters()
    with caplog.at_level(logging.WARNING):
        clean_amber_logger.warning("a different AMBER problem the user should see")
    assert "a different AMBER problem the user should see" in caplog.text


def test_other_mdanalysis_warnings_still_appear(clean_amber_logger, caplog):
    install_third_party_log_filters()
    with caplog.at_level(logging.WARNING):
        logging.getLogger("MDAnalysis").warning("something MDAnalysis genuinely warns about")
        logging.getLogger("MDAnalysis.topology.PDBParser").warning("so does a sibling module")
    assert "something MDAnalysis genuinely warns about" in caplog.text
    assert "so does a sibling module" in caplog.text


def test_the_logger_level_is_not_raised(clean_amber_logger):
    # DD-068 keeps MDAnalysis at WARNING because its other warnings can matter; hiding this one
    # message must not be done by raising the level.
    install_third_party_log_filters()
    assert clean_amber_logger.level == logging.NOTSET


def test_installing_twice_leaves_one_filter(clean_amber_logger):
    install_third_party_log_filters()
    install_third_party_log_filters()
    assert sum(isinstance(f, _NetCDF4NoticeFilter) for f in clean_amber_logger.filters) == 1


def test_main_installs_the_filter_before_anything_can_import_mdanalysis(clean_amber_logger, monkeypatch):
    import dock2md.cli as cli

    monkeypatch.setattr(cli, "run", lambda: 0)
    assert cli.main() == 0
    assert any(isinstance(f, _NetCDF4NoticeFilter) for f in clean_amber_logger.filters)


def test_a_real_mdanalysis_import_prints_nothing_once_installed():
    """
    End to end against the real library: the record is emitted at import time, so only a fresh
    interpreter can show whether the filter is early enough. Skipped where netCDF4 is installed,
    because then MDAnalysis emits nothing and there is nothing to prove.
    """

    pytest.importorskip("MDAnalysis")
    try:
        import netCDF4  # noqa: F401
    except ImportError:
        pass
    else:
        pytest.skip("netCDF4 is installed, so MDAnalysis never emits the record")

    program = (
        "import logging; logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s');"
        "from dock2md.third_party_logging import install_third_party_log_filters as i; i();"
        "import MDAnalysis"
    )
    result = subprocess.run([sys.executable, "-c", program], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert "netCDF4" not in result.stderr


# ---------------------------------------------------------------- DD-343


def _run_to_the_end(monkeypatch, tmp_path):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    # The stub engines record no dependencies, so supply the summary the real tracker would.
    monkeypatch.setattr(orch, "format_dependency_summary_lines", lambda manifest: ["GROMACS 2026.3"])
    orch.run_md_workflow(replace(_make_config(tmp_path, mode="apo"), protocol={"seed": 42}))


def _notice_lines(text: str) -> list[str]:
    return [line for line in text.splitlines() if "Dependencies used" in line]


def test_the_citation_notice_is_on_stdout_exactly_once(monkeypatch, tmp_path, capsys, caplog):
    set_quiet(False)
    with caplog.at_level(logging.INFO):
        _run_to_the_end(monkeypatch, tmp_path)
    captured = capsys.readouterr()

    lines = _notice_lines(captured.out)
    assert len(lines) == 1
    assert lines[0].startswith("Dependencies used: GROMACS 2026.3 (full citation list: ")
    assert lines[0].endswith("CITATION.txt)")
    # ... and nowhere else: not on stderr, not through the logger.
    assert "Dependencies used" not in captured.err
    assert "Dependencies used" not in caplog.text


@pytest.mark.parametrize("quiet", [False, True])
def test_the_citation_notice_survives_quiet(monkeypatch, tmp_path, capsys, quiet):
    # A result line, like the manifest and provenance paths printed beside it -- see DD-343.
    set_quiet(quiet)
    try:
        _run_to_the_end(monkeypatch, tmp_path)
    finally:
        set_quiet(False)
    assert len(_notice_lines(capsys.readouterr().out)) == 1


def test_no_notice_when_nothing_was_used(monkeypatch, tmp_path, capsys):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    monkeypatch.setattr(orch, "format_dependency_summary_lines", lambda manifest: [])
    orch.run_md_workflow(replace(_make_config(tmp_path, mode="apo"), protocol={"seed": 42}))
    assert _notice_lines(capsys.readouterr().out) == []
