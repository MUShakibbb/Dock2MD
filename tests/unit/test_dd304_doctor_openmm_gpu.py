"""
DD-304 (campaign F-6): `dock2md doctor` must catch an OpenMM GPU platform that is
registered but cannot create a context.

On a GCP L4 host (driver 580 = CUDA 13.0) the shipped md-openmm environment resolved
cuda-version 13.4; OpenMM listed CUDA, `Context(...)` failed with
CUDA_ERROR_UNSUPPORTED_PTX_VERSION, `--device gpu` was refused (DD-261) and `doctor`
reported openmm OK. The real failure is simulated with a fake `openmm` module, since
the machines the suite runs on have no GPU.
"""

from __future__ import annotations

import sys
import types

import pytest

from dock2md.cli import doctor

_PTX = "Error loading CUDA module: CUDA_ERROR_UNSUPPORTED_PTX_VERSION (222)"


def _fake_openmm(*, registered, context_error=None, device="NVIDIA L4"):
    class _Platform:
        def __init__(self, name):
            self._name = name

        def getName(self):
            return self._name

        def getPropertyValue(self, context, key):
            return device

        @staticmethod
        def getNumPlatforms():
            return len(registered)

        @staticmethod
        def getPlatform(i):
            return _Platform(registered[i])

        @staticmethod
        def getPlatformByName(name):
            return _Platform(name)

    class _Context:
        def __init__(self, system, integrator, platform):
            if context_error is not None:
                raise Exception(context_error)

    module = types.ModuleType("openmm")
    module.Platform = _Platform
    module.System = type("System", (), {"addParticle": lambda self, m: None})
    module.VerletIntegrator = lambda step: object()
    module.Context = _Context
    return module


def _install(monkeypatch, **kwargs):
    monkeypatch.setitem(sys.modules, "openmm", _fake_openmm(**kwargs))


def test_a_cpu_host_has_no_gpu_row(monkeypatch):
    _install(monkeypatch, registered=["Reference", "CPU", "OpenCL"])
    assert doctor._openmm_gpu_row() is None


def test_openmm_not_importable_has_no_gpu_row(monkeypatch):
    monkeypatch.setitem(sys.modules, "openmm", None)  # makes `import openmm` raise ImportError
    assert doctor._openmm_gpu_row() is None


def test_a_working_cuda_platform_is_ok(monkeypatch):
    _install(monkeypatch, registered=["Reference", "CPU", "CUDA", "OpenCL"])
    status, detail = doctor._openmm_gpu_row()
    assert status == "OK" and "CUDA platform usable" in detail and "NVIDIA L4" in detail


def test_the_ptx_failure_is_reported_with_the_fix(monkeypatch):
    """Fails on main: doctor had no such row, and printed openmm OK."""

    _install(monkeypatch, registered=["Reference", "CPU", "CUDA", "OpenCL"], context_error=_PTX)
    status, detail = doctor._openmm_gpu_row()
    assert status == "BROKEN"
    assert "CUDA_ERROR_UNSUPPORTED_PTX_VERSION" in detail
    assert "nvidia-smi" in detail and "cuda-version" in detail and "--device cpu" in detail


def test_a_broken_gpu_is_shown_but_never_fails_doctor(monkeypatch, capsys):
    """A CPU-only MD user on this machine is legitimate: the row is informational like the Open Babel one."""

    _install(monkeypatch, registered=["Reference", "CPU", "CUDA"], context_error=_PTX)
    monkeypatch.setattr(doctor, "_is_available", lambda kind, name: True)
    assert doctor.run_doctor() == 0
    out = capsys.readouterr().out
    assert "[BROKEN ] openmm: GPU platform (CUDA/HIP) can create a context" in out
    assert "UNSUPPORTED_PTX_VERSION" in out


def test_no_gpu_row_is_printed_on_a_cpu_host(monkeypatch, capsys):
    _install(monkeypatch, registered=["Reference", "CPU"])
    monkeypatch.setattr(doctor, "_is_available", lambda kind, name: True)
    assert doctor.run_doctor() == 0
    assert "GPU platform" not in capsys.readouterr().out
