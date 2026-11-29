"""
test_execution_preferences.py

DD-085: `detect_gpu_capable_build`/`resolve_gromacs_device`/
`format_execution_summary` -- CPU/GPU device-preference resolution,
never part of the workflow YAML. Mocked `gmx --version` output covers
both real build shapes (`GPU support: disabled`/`CUDA`); one real test
(`real_gmx_bin`-gated) confirms the parsing against this project's own
actual, currently-installed GROMACS 2026.3, whose real build was
directly confirmed CPU-only (`GPU support: disabled`) while designing
this module.

`resolve_binary()` (via `detect_gpu_capable_build`/`resolve_gromacs_device`)
validates that its resolved path is a real, executable file BEFORE
`subprocess.run` is ever called -- mocking `subprocess.run` alone,
with a bare unresolvable name like `"gmx"` as the override, is not
enough on a machine/CI runner with no real `gmx` on PATH (a real,
CI-only regression found and fixed here: it passed locally only
because this machine happens to have a real `gmx` on PATH, masking the
bug). `sys.executable` is used as the fake `gmx_bin` in every mocked
test below instead -- a real, always-executable file on any machine,
whose actual behavior is irrelevant since `subprocess.run` itself is
mocked and never really invokes it.
"""

from __future__ import annotations

import subprocess
import sys

import pytest

import dock2md.execution_preferences as ep
from dock2md.exceptions import ExecutionPreferenceError
from dock2md.execution_preferences import (
    DevicePreference,
    OpenMMResolvedExecution,
    ResolvedExecution,
    detect_gpu_capable_build,
    format_execution_summary,
    format_openmm_execution_summary,
    resolve_gromacs_device,
    resolve_openmm_platform,
)

_CPU_ONLY_VERSION_OUTPUT = """\
GROMACS version:     2026.3
Precision:           mixed
Memory model:        64 bit
MPI library:         thread_mpi
OpenMP support:      enabled
GPU support:         disabled
"""

_GPU_CAPABLE_VERSION_OUTPUT = """\
GROMACS version:     2026.3
Precision:           mixed
GPU support:         CUDA
"""


def _fake_version_run(stdout: str):
    def _run(cmd, *, capture_output, text, check, timeout=None, **_kwargs):
        return subprocess.CompletedProcess(cmd, 0, stdout=stdout, stderr="")

    return _run


# ==========================================================
# detect_gpu_capable_build
# ==========================================================


def test_detect_gpu_capable_build_false_for_disabled_build(monkeypatch):
    monkeypatch.setattr(subprocess, "run", _fake_version_run(_CPU_ONLY_VERSION_OUTPUT))
    assert detect_gpu_capable_build(sys.executable) is False


def test_detect_gpu_capable_build_true_for_cuda_build(monkeypatch):
    monkeypatch.setattr(subprocess, "run", _fake_version_run(_GPU_CAPABLE_VERSION_OUTPUT))
    assert detect_gpu_capable_build(sys.executable) is True


def test_detect_gpu_capable_build_raises_when_version_line_missing(monkeypatch):
    monkeypatch.setattr(subprocess, "run", _fake_version_run("GROMACS version: 2026.3\n"))
    with pytest.raises(ExecutionPreferenceError, match="GPU support"):
        detect_gpu_capable_build(sys.executable)


def test_detect_gpu_capable_build_refuses_cleanly_when_version_exits_nonzero(monkeypatch):
    # A broken/half-removed GROMACS install exits non-zero on --version;
    # that is this module's own typed refusal, never a raw
    # CalledProcessError traceback reaching the CLI's catch-all.
    def _failing_run(cmd, *, capture_output, text, check, timeout=None, **_kwargs):
        # Emulate check=True on a genuinely non-zero exit (e.g. a broken
        # GROMACS whose libs are missing).
        raise subprocess.CalledProcessError(
            127, cmd,
            output="", stderr="gmx: error while loading shared libraries",
        )

    monkeypatch.setattr(subprocess, "run", _failing_run)
    with pytest.raises(ExecutionPreferenceError, match="exited with status 127"):
        detect_gpu_capable_build(sys.executable)


def test_detect_gpu_capable_build_refuses_cleanly_when_version_hangs(monkeypatch):
    # A hung binary must not stall an `md run` preflight forever -- the
    # probe is bounded at 5 s, same budget as probe_binary_version.
    def _hanging_run(cmd, *, capture_output, text, check, timeout=None, **_kwargs):
        raise subprocess.TimeoutExpired(cmd, timeout)

    monkeypatch.setattr(subprocess, "run", _hanging_run)
    with pytest.raises(ExecutionPreferenceError, match="did not finish within 5 s"):
        detect_gpu_capable_build(sys.executable)


def _real_gpu_support_value(gmx_bin) -> str:
    """The raw `GPU support:` value from a real `gmx --version`, read without the parser under test."""

    out = subprocess.run(
        [str(gmx_bin), "--version"], capture_output=True, text=True, check=True, timeout=30,
    ).stdout
    lines = [ln for ln in out.splitlines() if ln.strip().startswith("GPU support:")]
    assert len(lines) == 1, f"expected exactly one 'GPU support:' line, got {lines!r}"
    return lines[0].split(":", 1)[1].strip()


def test_detect_gpu_capable_build_real(real_gmx_bin):
    """Real `gmx --version`, no mocking -- confirms the parser against whichever real build is on PATH."""

    if not real_gmx_bin:
        pytest.skip("no real gmx binary on PATH")
    # The workstation's source build reports `disabled` (CPU-only); the
    # conda-forge build in the nightly reports `OpenCL` (#119 caveat: a
    # different build). The parser must be right about both.
    expected = _real_gpu_support_value(real_gmx_bin) != "disabled"
    assert detect_gpu_capable_build(str(real_gmx_bin)) is expected


# ==========================================================
# resolve_gromacs_device
# ==========================================================


def test_auto_passes_no_device_flags_regardless_of_gpu_capability(monkeypatch):
    monkeypatch.setattr(subprocess, "run", _fake_version_run(_GPU_CAPABLE_VERSION_OUTPUT))
    resolved = resolve_gromacs_device(DevicePreference.AUTO, gmx_bin=sys.executable)

    assert resolved.mdrun_device_flags == ()
    assert resolved.gpu_capable_build is True
    assert resolved.resolved_description == "runtime-selected by GROMACS"


def test_cpu_forces_all_four_calculation_types_to_cpu(monkeypatch):
    monkeypatch.setattr(subprocess, "run", _fake_version_run(_GPU_CAPABLE_VERSION_OUTPUT))
    resolved = resolve_gromacs_device(DevicePreference.CPU, gmx_bin=sys.executable)

    assert resolved.mdrun_device_flags == (
        "-nb", "cpu", "-pme", "cpu", "-bonded", "cpu", "-update", "cpu",
    )
    assert resolved.resolved_description == "CPU"


def test_gpu_forces_all_four_calculation_types_to_gpu_when_build_supports_it(monkeypatch):
    monkeypatch.setattr(subprocess, "run", _fake_version_run(_GPU_CAPABLE_VERSION_OUTPUT))
    resolved = resolve_gromacs_device(DevicePreference.GPU, gmx_bin=sys.executable)

    assert resolved.mdrun_device_flags == (
        "-nb", "gpu", "-pme", "gpu", "-bonded", "gpu", "-update", "gpu",
    )
    assert resolved.resolved_description == "GPU"


def test_gpu_refuses_cleanly_on_a_cpu_only_build_before_any_subprocess(monkeypatch):
    """
    The exact real behavior confirmed on this machine's own CPU-only
    build: a clean Dock2MD refusal, never a raw GROMACS failure.
    """

    monkeypatch.setattr(subprocess, "run", _fake_version_run(_CPU_ONLY_VERSION_OUTPUT))
    with pytest.raises(ExecutionPreferenceError, match="does not support GPU acceleration"):
        resolve_gromacs_device(DevicePreference.GPU, gmx_bin=sys.executable)


def test_gpu_refusal_real_against_this_machines_actual_cpu_only_build(real_gmx_bin):
    if not real_gmx_bin:
        pytest.skip("no real gmx binary on PATH")
    gpu_support = _real_gpu_support_value(real_gmx_bin)
    if gpu_support != "disabled":
        pytest.skip(f"needs a CPU-only gmx build; this one reports 'GPU support: {gpu_support}'")
    with pytest.raises(ExecutionPreferenceError, match="does not support GPU acceleration"):
        resolve_gromacs_device(DevicePreference.GPU, gmx_bin=str(real_gmx_bin))


# ==========================================================
# format_execution_summary
# ==========================================================


def test_format_execution_summary_never_fabricates_auto_device():
    resolved = ResolvedExecution(
        device_preference=DevicePreference.AUTO, gpu_capable_build=True,
        mdrun_device_flags=(), resolved_description="runtime-selected by GROMACS",
    )
    text = format_execution_summary(resolved, engine_label="GROMACS 2026.3", threads=16)

    assert "Device preference: auto" in text
    assert "Resolved execution: runtime-selected by GROMACS" in text
    assert "Execution device: GPU" not in text
    assert "Execution device: CPU" not in text
    assert "Threads: 16" in text


def test_format_execution_summary_omits_threads_line_when_not_given():
    resolved = ResolvedExecution(
        device_preference=DevicePreference.CPU, gpu_capable_build=False,
        mdrun_device_flags=("-nb", "cpu", "-pme", "cpu", "-bonded", "cpu", "-update", "cpu"),
        resolved_description="CPU",
    )
    text = format_execution_summary(resolved, engine_label="GROMACS 2026.3")

    assert "Threads" not in text


# ==========================================================
# F-17 (DD-261): OpenMM platform resolution. No real GPU needed: the
# three openmm-touching helpers are monkeypatched.
# ==========================================================


def _fake_openmm(monkeypatch, available, probe_fail=None):
    probe_fail = probe_fail or {}
    probed: list[str] = []

    def probe(name):
        probed.append(name)
        return probe_fail.get(name)

    monkeypatch.setattr(ep, "_openmm_available_platforms", lambda: tuple(available))
    monkeypatch.setattr(ep, "_openmm_plugin_load_failures", lambda: ("libOpenMMCUDA.so: libcuda.so.1: missing",))
    monkeypatch.setattr(ep, "_probe_openmm_platform", probe)
    return probed


def test_openmm_gpu_never_lands_on_cpu(monkeypatch):
    _fake_openmm(monkeypatch, ["Reference", "CPU"])
    with pytest.raises(ExecutionPreferenceError, match="--device gpu") as info:
        resolve_openmm_platform(DevicePreference.GPU)
    assert "libcuda.so.1" in str(info.value.found)


def test_openmm_gpu_refuses_when_cuda_registered_but_unusable(monkeypatch):
    _fake_openmm(monkeypatch, ["Reference", "CPU", "CUDA"], {"CUDA": "No compatible CUDA device"})
    with pytest.raises(ExecutionPreferenceError, match="no OpenMM GPU platform") as info:
        resolve_openmm_platform(DevicePreference.GPU)
    assert "CUDA: No compatible CUDA device" in str(info.value.found)


def test_openmm_gpu_does_not_accept_opencl_alone(monkeypatch):
    """Owner decision (DD-261): OpenCL may be a CPU ICD, so it never satisfies `gpu`."""

    probed = _fake_openmm(monkeypatch, ["Reference", "CPU", "OpenCL"])
    with pytest.raises(ExecutionPreferenceError, match="OpenCL is not accepted"):
        resolve_openmm_platform(DevicePreference.GPU)
    assert "OpenCL" not in probed


def test_openmm_gpu_selects_cuda(monkeypatch):
    _fake_openmm(monkeypatch, ["Reference", "CPU", "CUDA", "OpenCL"])
    r = resolve_openmm_platform(DevicePreference.GPU)
    assert (r.platform_name, r.platform_source) == ("CUDA", "device")


def test_openmm_gpu_selects_hip_when_cuda_absent(monkeypatch):
    _fake_openmm(monkeypatch, ["Reference", "CPU", "HIP", "OpenCL"])
    assert resolve_openmm_platform(DevicePreference.GPU).platform_name == "HIP"


def test_openmm_auto_prefers_gpu_then_falls_back_to_cpu_visibly(monkeypatch):
    _fake_openmm(monkeypatch, ["Reference", "CPU", "CUDA", "OpenCL"])
    assert resolve_openmm_platform(DevicePreference.AUTO).platform_name == "CUDA"

    _fake_openmm(monkeypatch, ["Reference", "CPU", "CUDA"], {"CUDA": "driver too old"})
    r = resolve_openmm_platform(DevicePreference.AUTO)
    assert r.platform_name == "CPU"
    assert r.gpu_probe_failures == ("CUDA: driver too old",)
    summary = format_openmm_execution_summary(r)
    assert "GPU platform unusable: CUDA: driver too old" in summary
    assert "falling back to the CPU platform" in summary


def test_openmm_auto_uses_opencl_only_after_cuda_hip_and_says_it_may_be_cpu(monkeypatch):
    _fake_openmm(monkeypatch, ["Reference", "CPU", "OpenCL"])
    r = resolve_openmm_platform(DevicePreference.AUTO)
    assert r.platform_name == "OpenCL"
    assert "CPU OpenCL driver" in format_openmm_execution_summary(r)

    _fake_openmm(monkeypatch, ["Reference", "CPU", "OpenCL"], {"OpenCL": "no ICD"})
    r = resolve_openmm_platform(DevicePreference.AUTO)
    assert r.platform_name == "CPU"
    assert r.gpu_probe_failures == ("OpenCL: no ICD",)


def test_openmm_cpu_is_cpu(monkeypatch):
    probed = _fake_openmm(monkeypatch, ["Reference", "CPU", "CUDA"])
    r = resolve_openmm_platform(DevicePreference.CPU)
    assert r.platform_name == "CPU"
    assert probed == []


@pytest.mark.parametrize("device,override", [
    (DevicePreference.GPU, "CPU"), (DevicePreference.GPU, "Reference"), (DevicePreference.GPU, "OpenCL"),
    (DevicePreference.CPU, "CUDA"), (DevicePreference.CPU, "OpenCL"),
])
def test_openmm_override_contradicting_device_is_refused(monkeypatch, device, override):
    _fake_openmm(monkeypatch, ["Reference", "CPU", "CUDA", "OpenCL"])
    with pytest.raises(ExecutionPreferenceError, match="contradicts"):
        resolve_openmm_platform(device, platform_override=override)


def test_openmm_override_unregistered_is_refused_early(monkeypatch):
    _fake_openmm(monkeypatch, ["Reference", "CPU"])
    with pytest.raises(ExecutionPreferenceError, match="not a registered OpenMM platform"):
        resolve_openmm_platform(DevicePreference.AUTO, platform_override="CUDA")


def test_openmm_gpu_override_that_fails_probe_is_refused_not_fallen_back(monkeypatch):
    _fake_openmm(monkeypatch, ["Reference", "CPU", "CUDA"], {"CUDA": "no device"})
    with pytest.raises(ExecutionPreferenceError, match="cannot create a context"):
        resolve_openmm_platform(DevicePreference.AUTO, platform_override="CUDA")


def test_openmm_override_honoured_under_auto(monkeypatch):
    _fake_openmm(monkeypatch, ["Reference", "CPU", "CUDA"])
    r = resolve_openmm_platform(DevicePreference.AUTO, platform_override="CPU")
    assert (r.platform_name, r.platform_source) == ("CPU", "openmm.platform")
    r = resolve_openmm_platform(DevicePreference.GPU, platform_override="CUDA")
    assert (r.platform_name, r.platform_source) == ("CUDA", "openmm.platform")


def test_openmm_manifest_dict_records_the_resolution():
    r = OpenMMResolvedExecution(
        device_preference=DevicePreference.AUTO, platform_name="CPU", platform_source="device",
        available_platforms=("Reference", "CPU", "CUDA"), gpu_probe_failures=("CUDA: x",),
    )
    assert r.as_manifest_dict() == {
        "engine": "openmm", "device_preference": "auto", "platform": "CPU",
        "platform_source": "device", "available_platforms": ["Reference", "CPU", "CUDA"],
        "gpu_probe_failures": ["CUDA: x"],
    }


def test_openmm_real_platform_query_needs_no_gpu():
    pytest.importorskip("openmm")
    r = resolve_openmm_platform(DevicePreference.CPU)
    assert r.platform_name == "CPU" and "CPU" in r.available_platforms


def test_openmm_real_probe_builds_a_cpu_context():
    pytest.importorskip("openmm")
    assert ep._probe_openmm_platform("CPU") is None
    assert ep._probe_openmm_platform("NoSuchPlatform") is not None


def test_execution_preferences_does_not_import_openmm_at_module_level():
    source = open(ep.__file__, encoding="utf-8").read()
    assert "\nimport openmm" not in source and "\nfrom openmm" not in source
