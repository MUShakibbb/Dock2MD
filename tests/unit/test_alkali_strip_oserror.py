"""
The alkali-ion strip in `_meeko_prepare_receptor_pdbqt` used to swallow an
`OSError` with `pass`: when the cleaned receptor could not be written, the
unstripped receptor went to Meeko and the user saw only Meeko's later error
about the ion. The skip is now logged (pre-0.5.0 fix list, OPEN_ISSUES
2026-11-03 F2).
"""

from __future__ import annotations

import logging

import pytest

from dock2md import docking_runner


class _StopBeforeMeeko(Exception):
    pass


_NA_RECEPTOR = (
    "ATOM      1  N   ALA A   1      11.104  13.207  10.000  1.00 10.00           N  \n"
    "HETATM    2 NA    NA A 101       5.000   5.000   5.000  1.00 10.00          NA  \n"
    "END\n"
)


def test_unwritable_strip_output_is_logged_not_swallowed(tmp_path, monkeypatch, caplog):
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text(_NA_RECEPTOR)
    missing_dir = tmp_path / "does_not_exist"

    def _stop(_name):
        raise _StopBeforeMeeko

    monkeypatch.setattr(docking_runner, "resolve_binary", _stop)

    with caplog.at_level(logging.WARNING, logger=docking_runner.logger.name):
        with pytest.raises(_StopBeforeMeeko):
            docking_runner._meeko_prepare_receptor_pdbqt(receptor, missing_dir / "rec")

    messages = [r.getMessage() for r in caplog.records]
    assert any(
        "Could not check or strip alkali metal ions" in m and "receptor.pdb" in m
        for m in messages
    ), messages
