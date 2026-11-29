"""
DD-471, wiring: `GROMACSPreparationBackend.prepare` and `.prepare_apo` run the
residue-scope check before the engine (and so before `gmx pdb2gmx`). The engine is
replaced by a stub that fails the test if it is reached; no GROMACS is needed.
"""

from __future__ import annotations

import stat
import sys
from types import SimpleNamespace

import pytest

from dock2md.exceptions import UnsupportedResidueError
from dock2md.gromacs_backend import GROMACSPreparationBackend

_FAMILY = "CGenFF"  # a family whose policy takes an explicit force-field directory

_RTP = "[ bondedtypes ]\n  1 1 9 4 3\n[ ALA ]\n [ atoms ]\n  N N 0.0 0\n"
_RESIDUETYPES = "ALA\tProtein\nDT\tDNA\nHOH\tWater\n"


def _atom(serial, resname, record="ATOM  "):
    return (
        f"{record}{serial:>5d}  CA  {resname:>3} A{serial:>4}    "
        f"{1.0:>8.3f}{1.0:>8.3f}{1.0:>8.3f}{1.0:>6.2f}{0.0:>6.2f}          \n"
    )


@pytest.fixture
def backend(tmp_path):
    prefix = tmp_path / "prefix"
    (prefix / "bin").mkdir(parents=True)
    gmx = prefix / "bin" / ("gmx.cmd" if sys.platform == "win32" else "gmx")
    gmx.write_text("@echo off\r\nexit /b 0\r\n" if sys.platform == "win32" else "#!/bin/sh\nexit 0\n", encoding="utf-8")
    if sys.platform != "win32":
        gmx.chmod(gmx.stat().st_mode | stat.S_IXUSR)
    top = prefix / "share" / "gromacs" / "top"
    top.mkdir(parents=True)
    (top / "residuetypes.dat").write_text(_RESIDUETYPES)

    ff = tmp_path / "toy.ff"
    ff.mkdir()
    (ff / "aminoacids.rtp").write_text(_RTP)

    instance = GROMACSPreparationBackend(gmx_bin=str(gmx), ff_dir_overrides={_FAMILY: ff})

    def _engine_must_not_run(*args, **kwargs):
        raise AssertionError("the engine (and so pdb2gmx) was reached")

    instance._engine.prepare = _engine_must_not_run
    instance._engine.prepare_apo = _engine_must_not_run
    return instance


def _receptor(tmp_path, *residues):
    path = tmp_path / "receptor.pdb"
    path.write_text("".join(_atom(i + 1, name) for i, name in enumerate(residues)) + "END\n")
    return path


def _ligand_topology():
    return SimpleNamespace(native_parameters=SimpleNamespace(force_field_family=_FAMILY))


def test_apo_preparation_refuses_before_the_engine(tmp_path, backend):
    receptor = _receptor(tmp_path, "ALA", "DT")
    with pytest.raises(UnsupportedResidueError, match="DT"):
        backend.prepare_apo(receptor, _FAMILY, tmp_path / "ws")


def test_complex_preparation_refuses_before_the_engine(tmp_path, backend):
    receptor = _receptor(tmp_path, "ALA", "DT")
    with pytest.raises(UnsupportedResidueError, match="DT"):
        backend.prepare(receptor, _ligand_topology(), object(), tmp_path / "ws")


def test_a_supported_receptor_passes_the_check(tmp_path, backend):
    receptor = _receptor(tmp_path, "ALA", "HOH")
    backend._refuse_unsupported_residues(receptor, _FAMILY)  # does not raise


def test_the_check_is_skipped_when_gromacs_cannot_be_found(tmp_path, backend):
    backend._engine.gmx_bin = str(tmp_path / "no" / "such" / "gmx")
    receptor = _receptor(tmp_path, "ALA", "DT")
    backend._refuse_unsupported_residues(receptor, _FAMILY)  # no check, pdb2gmx would decide


def test_the_check_is_skipped_for_an_unknown_force_field_family(tmp_path, backend):
    receptor = _receptor(tmp_path, "ALA", "DT")
    backend._refuse_unsupported_residues(receptor, "NoSuchFamily")  # the engine raises its own error
