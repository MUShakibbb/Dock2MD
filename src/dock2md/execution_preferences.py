"""
execution_preferences.py

DD-085: engine-agnostic execution preferences (device selection,
thread count) -- CLI-only, deliberately never part of the scientific
workflow YAML (force field, protocol, solvation, analysis). `device`
in particular has no YAML key anywhere and never will (DD-085's own
explicit scope boundary); thread count inherits DD-069's pre-existing
`execution.nt` YAML precedent unchanged (grandfathered rather than
retroactively restricted, to avoid a real backward-compatibility
break -- see DD-085's own text for why).

The CLI expresses intent (`DevicePreference.AUTO/CPU/GPU`); a backend
decides how -- or whether -- to translate it into real engine flags.
This module was written when only GROMACS existed as a real backend, so it
stays a plain, GROMACS-named function rather than a `SimulationBackend`
abstraction invented ahead of a second real implementation -- the same
"abstract only after the pattern repeats" restraint DD-080/DD-084A
already established for this project. The `SimulationBackend` Protocol DD-079
scoped has since been implemented (`backend_protocols.py`, with
`GROMACSSimulationBackend` and `OpenMMSimulationBackend`); this module still
does not use it, and this comment changes no behaviour.

Investigated directly against the real, installed GROMACS 2026.3
before writing any of this (see DD-085's own design-decision text for
the full investigation): `gmx mdrun`'s own `-nb`/`-pme`/`-pmefft`/
`-bonded`/`-update` flags already default to `auto` -- GROMACS already
auto-detects and uses GPU when available and compatible with zero
flags at all, so `DevicePreference.AUTO` translates to NO flags,
deliberately never reimplementing detection GROMACS already performs.
`GPU support:` in `gmx --version`'s own stable output is the only real
build-capability signal available (GROMACS provides no structured
query API) -- parsed here, matching this project's own precedent for
reading a stable, narrow substring of real tool output where no better
mechanism exists (DD-067's EM-convergence text).

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import re
import subprocess
from dataclasses import dataclass
from enum import Enum
from typing import Optional

from .docking_runner import resolve_binary
from .exceptions import DockingRunnerError, ExecutionPreferenceError

_GPU_SUPPORT_RE = re.compile(r"^GPU support:\s*(\S+)", re.MULTILINE)

# GROMACS requires -pme/-update gpu to depend on -nb gpu already being
# gpu -- forcing all four to the same value is the only unambiguous way
# to guarantee a specific device end-to-end (confirmed via `gmx mdrun
# -h`, not assumed).
_GROMACS_DEVICE_FLAG_NAMES = ("-nb", "-pme", "-bonded", "-update")

# DD-268: GROMACS refuses `-pme gpu` for a non-dynamical integrator
# (`steep`, `cg`, `l-bfgs`, ...) -- "PME GPU does not support:
# Non-dynamical integrator" (real GROMACS 2026.3 CUDA, Colab F-15) --
# and GPU update is likewise dynamics-only. A minimisation stage
# therefore gets only `-nb gpu`; `-pme`/`-bonded`/`-update` stay at
# GROMACS's own `auto`, which places them where that integrator allows.
# `-bonded gpu` is left out too: whether GROMACS accepts it for EM was
# not confirmed, and `auto` is correct either way.
_GROMACS_MINIMIZATION_GPU_FLAGS = ("-nb", "gpu")


class DevicePreference(str, Enum):
    """User-expressed intent only -- never an engine flag name (DD-085)."""

    AUTO = "auto"
    CPU = "cpu"
    GPU = "gpu"


@dataclass(frozen=True, slots=True)
class ResolvedExecution:
    """
    What Dock2MD actually knows/decided, kept explicitly separate from
    what the user asked for (DD-085). `resolved_description` for
    `AUTO` is deliberately never "GPU" or "CPU" -- Dock2MD passes no
    device flags for `auto`, so it genuinely does not know which
    GROMACS chose at runtime without log-scraping, which this project
    has already established (DD-069) it will not do for information it
    doesn't actually have.
    """

    device_preference: DevicePreference
    gpu_capable_build: bool
    mdrun_device_flags: tuple[str, ...]
    resolved_description: str
    # DD-268: flags for a stage whose integrator is non-dynamical
    # (energy minimisation). `mdrun_device_flags` keeps its meaning --
    # the dynamics-stage flags -- for every existing reader. `None`
    # means "same as `mdrun_device_flags`".
    mdrun_minimization_device_flags: Optional[tuple[str, ...]] = None


def detect_gpu_capable_build(gmx_bin: Optional[str] = None) -> bool:
    """
    Real `gmx --version`, parsed for its own stable `GPU support:`
    line (`disabled`, or a real backend name like `CUDA`/`OpenCL`/
    `SYCL` when the build supports it). This is a build-time capability
    fact, not a runtime hardware-presence check -- GROMACS's own `auto`
    device flags already perform the runtime check themselves (see
    module docstring); Dock2MD never duplicates that.
    """

    try:
        binary = resolve_binary("gmx", override=gmx_bin)
    except DockingRunnerError as exc:
        raise ExecutionPreferenceError(str(exc)) from exc

    # A broken/half-removed GROMACS install can exit non-zero on
    # --version; that is this module's own error class, not a raw
    # CalledProcessError traceback -- and the probe is bounded, same
    # 5 s budget as probe_binary_version, so a hung binary cannot
    # stall an `md run` preflight.
    try:
        result = subprocess.run(
            [binary, "--version"], capture_output=True, text=True,
            encoding="utf-8", errors="replace",
            check=True, timeout=5.0,
        )
    except subprocess.TimeoutExpired as exc:
        raise ExecutionPreferenceError(
            f"'{binary} --version' did not finish within 5 s -- cannot "
            "determine this build's GPU support.",
            fix_suggestion="Confirm this is a real, working GROMACS installation.",
        ) from exc
    except subprocess.CalledProcessError as exc:
        detail = (exc.stderr or exc.stdout or "").strip().splitlines()
        raise ExecutionPreferenceError(
            f"'{binary} --version' exited with status {exc.returncode} -- "
            "cannot determine this build's GPU support"
            + (f": {detail[0]}" if detail else "")
            + ".",
            fix_suggestion="Confirm this is a real, working GROMACS installation.",
        ) from exc

    match = _GPU_SUPPORT_RE.search(result.stdout)
    if match is None:
        raise ExecutionPreferenceError(
            f"Could not determine GPU support from '{binary} --version' "
            "output -- no 'GPU support:' line found.",
            fix_suggestion="Confirm this is a real GROMACS installation and that --version runs cleanly.",
        )
    return match.group(1).strip().lower() != "disabled"


def resolve_gromacs_device(
    device_preference: DevicePreference, *, gmx_bin: Optional[str] = None,
) -> ResolvedExecution:
    """
    The one place a `DevicePreference` becomes real GROMACS flags (or
    deliberately none). Raises `ExecutionPreferenceError` -- before any
    `gmx mdrun` subprocess runs -- if `GPU` is requested against a
    build that cannot support it, so the user sees a clean Dock2MD
    refusal instead of a raw GROMACS failure.
    """

    gpu_capable = detect_gpu_capable_build(gmx_bin)

    if device_preference is DevicePreference.AUTO:
        return ResolvedExecution(
            device_preference=device_preference, gpu_capable_build=gpu_capable,
            mdrun_device_flags=(), resolved_description="runtime-selected by GROMACS",
        )

    if device_preference is DevicePreference.CPU:
        flags = tuple(v for name in _GROMACS_DEVICE_FLAG_NAMES for v in (name, "cpu"))
        return ResolvedExecution(
            device_preference=device_preference, gpu_capable_build=gpu_capable,
            mdrun_device_flags=flags, resolved_description="CPU",
        )

    # DevicePreference.GPU
    if not gpu_capable:
        raise ExecutionPreferenceError(
            "Requested --device gpu, but the installed GROMACS build does "
            "not support GPU acceleration ('GPU support: disabled').",
            fix_suggestion=(
                "Install/build a GPU-enabled GROMACS (CUDA/OpenCL/SYCL "
                "support), or run with --device cpu or --device auto instead."
            ),
        )
    flags = tuple(v for name in _GROMACS_DEVICE_FLAG_NAMES for v in (name, "gpu"))
    return ResolvedExecution(
        device_preference=device_preference, gpu_capable_build=gpu_capable,
        mdrun_device_flags=flags, resolved_description="GPU",
        mdrun_minimization_device_flags=_GROMACS_MINIMIZATION_GPU_FLAGS,
    )


def format_execution_summary(
    resolved: ResolvedExecution, *, engine_label: str, threads: Optional[int] = None,
) -> str:
    """
    Informational only (DD-085) -- never gates execution. Keeps
    "requested preference" and "resolved/known execution" on separate
    lines, deliberately never collapsing them into one fabricated
    "Execution device: GPU" claim for `auto` (see `ResolvedExecution`'s
    own docstring).
    """

    lines = [
        "Execution Environment",
        "----------------------",
        f"Engine: {engine_label}",
        f"GPU-capable build: {'Yes' if resolved.gpu_capable_build else 'No'}",
        f"Device preference: {resolved.device_preference.value}",
        f"Resolved execution: {resolved.resolved_description}",
    ]
    if threads is not None:
        lines.append(f"Threads: {threads}")
    return "\n".join(lines)


# ==========================================================
# F-17 (DD-261): the OpenMM analogue of `resolve_gromacs_device`.
# ==========================================================
#
# `--device` used to be accepted and ignored for `engine: openmm`: the
# platform came only from YAML `openmm.platform`, defaulting to "CPU",
# so a GPU user silently got a CPU run. This resolves the CLI intent to
# a real OpenMM platform BEFORE system preparation. `openmm` is imported
# inside functions only -- this module is imported on every GROMACS run
# (md_run_orchestrator), which must never require OpenMM (F-14).

# Platforms that can only run on a GPU. OpenCL is deliberately NOT one:
# an OpenCL platform can be served by a CPU ICD (e.g. pocl), so it
# never satisfies `--device gpu` and is only a last GPU-ish resort
# under `auto`, announced as possibly-CPU (DD-261).
_OPENMM_GPU_PLATFORMS = ("CUDA", "HIP")
_OPENMM_OPENCL_PLATFORM = "OpenCL"
_OPENMM_CPU_PLATFORMS = ("CPU", "Reference")
_OPENMM_PLATFORM_PLUGIN_RE = re.compile(r"libOpenMM(CUDA|HIP|OpenCL)\.")


@dataclass(frozen=True, slots=True)
class OpenMMResolvedExecution:
    device_preference: DevicePreference
    platform_name: str
    # "device" (derived from --device) or "openmm.platform" (YAML override).
    platform_source: str
    available_platforms: tuple[str, ...]
    # "CUDA: <reason>" for each GPU candidate that was tried and failed.
    gpu_probe_failures: tuple[str, ...] = ()

    def as_manifest_dict(self) -> dict:
        return {
            "engine": "openmm",
            "device_preference": self.device_preference.value,
            "platform": self.platform_name,
            "platform_source": self.platform_source,
            "available_platforms": list(self.available_platforms),
            "gpu_probe_failures": list(self.gpu_probe_failures),
        }


def _import_openmm():
    try:
        import openmm
    except ImportError as exc:
        raise ExecutionPreferenceError(
            "engine: openmm was selected, but the 'openmm' package cannot be imported.",
            fix_suggestion="Install OpenMM (see INSTALL.md) or run with engine: gromacs.",
            found=f"ImportError: {exc}",
        ) from exc
    return openmm


def _openmm_available_platforms() -> tuple[str, ...]:
    openmm = _import_openmm()
    return tuple(
        openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())
    )


def _openmm_plugin_load_failures() -> tuple[str, ...]:
    openmm = _import_openmm()
    try:
        return tuple(openmm.Platform.getPluginLoadFailures())
    except Exception:
        return ()


def _probe_openmm_platform(name: str) -> Optional[str]:
    """
    Builds a throwaway 1-particle Context on `name`. Returns None on
    success, else a one-line reason. Catches a platform that is
    registered but unusable (no device / driver mismatch) HERE, instead
    of at the first `Simulation(...)` after preparation.
    """

    openmm = _import_openmm()
    try:
        system = openmm.System()
        system.addParticle(1.0)
        context = openmm.Context(
            system, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName(name),
        )
        del context
        return None
    except Exception as exc:  # OpenMMException is not importable by a stable name
        text = str(exc).strip()
        return text.splitlines()[0] if text else type(exc).__name__


def _openmm_refusal(
    message: str, *, available: tuple[str, ...], extra: tuple[str, ...] = (),
) -> ExecutionPreferenceError:
    failures = _openmm_plugin_load_failures()
    # The platform plugins' own failures first -- OpenMM also reports
    # every RPMD/Drude companion plugin, which would crowd them out.
    platform_failures = tuple(f for f in failures if _OPENMM_PLATFORM_PLUGIN_RE.search(f))
    failures = platform_failures or failures
    found_lines = [f"registered OpenMM platforms: {', '.join(available) or '(none)'}"]
    found_lines.extend(extra)
    found_lines.extend(f"plugin load failure: {f}" for f in failures[:4])
    return ExecutionPreferenceError(
        message,
        expected="an OpenMM platform consistent with --device and openmm.platform",
        found="\n  ".join(found_lines),
        fix_suggestion=(
            "Use --device cpu (or --device auto) on a machine without a working CUDA/HIP "
            "platform, remove or correct 'openmm.platform' in the YAML, or install a "
            "GPU-enabled OpenMM build matching your driver."
        ),
    )


def resolve_openmm_platform(
    device_preference: DevicePreference, *, platform_override: Optional[str] = None,
) -> OpenMMResolvedExecution:
    """
    The one place a `DevicePreference` becomes a real OpenMM platform
    name (DD-261). `gpu` means CUDA or HIP -- never OpenCL, never a
    fallback; `auto` means the best usable platform, with every GPU
    probe failure reported; `cpu` means CPU. A YAML `openmm.platform`
    override is honoured but refused when it contradicts `--device`,
    is not registered, or (for a GPU platform) cannot build a context.
    Raises `ExecutionPreferenceError` before any preparation work.
    """

    available = _openmm_available_platforms()

    if platform_override is not None:
        if platform_override not in available:
            raise _openmm_refusal(
                f"openmm.platform: {platform_override!r} is not a registered OpenMM platform.",
                available=available,
            )
        is_gpu = platform_override in _OPENMM_GPU_PLATFORMS
        is_cpu = platform_override in _OPENMM_CPU_PLATFORMS
        if device_preference is DevicePreference.GPU and not is_gpu:
            raise _openmm_refusal(
                f"--device gpu contradicts openmm.platform: {platform_override!r} "
                "(--device gpu requires CUDA or HIP; OpenCL may run on a CPU driver).",
                available=available,
            )
        if device_preference is DevicePreference.CPU and not is_cpu:
            raise _openmm_refusal(
                f"--device cpu contradicts openmm.platform: {platform_override!r}.",
                available=available,
            )
        if not is_cpu:
            reason = _probe_openmm_platform(platform_override)
            if reason is not None:
                raise _openmm_refusal(
                    f"openmm.platform: {platform_override!r} is registered but cannot create a context.",
                    available=available, extra=(f"{platform_override}: {reason}",),
                )
        return OpenMMResolvedExecution(
            device_preference=device_preference, platform_name=platform_override,
            platform_source="openmm.platform", available_platforms=available,
        )

    if device_preference is DevicePreference.CPU:
        if "CPU" not in available:
            raise _openmm_refusal(
                "--device cpu: OpenMM's CPU platform is not registered.", available=available,
            )
        return OpenMMResolvedExecution(
            device_preference=device_preference, platform_name="CPU",
            platform_source="device", available_platforms=available,
        )

    failures: list[str] = []
    for name in _OPENMM_GPU_PLATFORMS:
        if name not in available:
            continue
        reason = _probe_openmm_platform(name)
        if reason is None:
            return OpenMMResolvedExecution(
                device_preference=device_preference, platform_name=name,
                platform_source="device", available_platforms=available,
                gpu_probe_failures=tuple(failures),
            )
        failures.append(f"{name}: {reason}")

    if device_preference is DevicePreference.GPU:
        raise _openmm_refusal(
            "Requested --device gpu, but no OpenMM GPU platform (CUDA/HIP) is usable. "
            "OpenCL is not accepted for --device gpu because it may be a CPU OpenCL driver.",
            available=available, extra=tuple(failures),
        )

    # AUTO, no usable CUDA/HIP: OpenCL next (announced as possibly-CPU by
    # format_openmm_execution_summary), then CPU -- reported, never silent.
    if _OPENMM_OPENCL_PLATFORM in available:
        reason = _probe_openmm_platform(_OPENMM_OPENCL_PLATFORM)
        if reason is None:
            return OpenMMResolvedExecution(
                device_preference=device_preference, platform_name=_OPENMM_OPENCL_PLATFORM,
                platform_source="device", available_platforms=available,
                gpu_probe_failures=tuple(failures),
            )
        failures.append(f"{_OPENMM_OPENCL_PLATFORM}: {reason}")

    if "CPU" not in available:
        raise _openmm_refusal(
            "No usable OpenMM GPU platform and no CPU platform.",
            available=available, extra=tuple(failures),
        )
    return OpenMMResolvedExecution(
        device_preference=device_preference, platform_name="CPU",
        platform_source="device", available_platforms=available,
        gpu_probe_failures=tuple(failures),
    )


def format_openmm_execution_summary(resolved: OpenMMResolvedExecution) -> str:
    """
    Informational, like `format_execution_summary`, but for OpenMM the
    platform IS known, so it is stated. A GPU probe failure and an
    OpenCL choice are each announced here -- the only place a user
    learns that `auto` did not land where they might assume.
    """

    source = "--device" if resolved.platform_source == "device" else "openmm.platform"
    lines = [
        "Execution Environment",
        "----------------------",
        "Engine: OpenMM",
        f"Available platforms: {', '.join(resolved.available_platforms)}",
        f"Device preference: {resolved.device_preference.value}",
        f"Platform: {resolved.platform_name} (from {source})",
    ]
    lines.extend(f"GPU platform unusable: {f}" for f in resolved.gpu_probe_failures)
    if resolved.gpu_probe_failures and resolved.platform_name in _OPENMM_CPU_PLATFORMS:
        lines.append(f"Note: falling back to the {resolved.platform_name} platform.")
    if resolved.platform_name == _OPENMM_OPENCL_PLATFORM:
        lines.append(
            "Note: OpenCL may be served by a CPU OpenCL driver (e.g. pocl); "
            "Dock2MD does not verify that it runs on a GPU."
        )
    return "\n".join(lines)
