"""Part of the dock2md CLI -- see cli/__init__.py.

`dock2md doctor` is a read-only environment check: it reports which
Python packages and external binaries are available (never installs,
downloads, or modifies anything) so a new user learns what is missing
*before* a long docking/MD run fails halfway.
"""

from __future__ import annotations

import argparse
import importlib.metadata
import importlib.util
import os
import shutil
import sys
from pathlib import Path


# (label, kind, name, fix hint) -- order is the display order.
_CHECKS: tuple[tuple[str, str, str, str], ...] = (
    ("python: rdkit", "python", "rdkit",
     "conda install -c conda-forge rdkit"),
    ("python: yaml", "python", "yaml",
     "conda install -c conda-forge pyyaml"),
    ("python: plip (docking/ranking + MD analysis)", "python", "plip",
     "conda install -c conda-forge plip"),
    ("python: meeko (docking preparation)", "python", "meeko",
     "pip install meeko==0.7.1"),
    ("python: MDAnalysis (MD trajectory analysis)", "python", "MDAnalysis",
     "pip install MDAnalysis==2.10.0"),
    ("python: openpyxl (XLSX ligand tables)", "python", "openpyxl",
     "pip install openpyxl==3.1.5"),
    ("python: spyrmsd (validate-docking symmetry RMSD)", "python", "spyrmsd",
     "pip install 'spyrmsd>=0.9.0,<0.10'"),
    ("python: openmm (OpenMM MD engine)", "python", "openmm",
     "conda install -c conda-forge openmm=8.5.2"),
    ("python: openmmforcefields (OpenMM system preparation)", "python",
     "openmmforcefields", "conda install -c conda-forge openmmforcefields=0.16.0"),
    ("python: openff.toolkit (OpenMM ligands, OpenFF force field)", "python",
     "openff.toolkit", "conda install -c conda-forge openff-toolkit=0.18.1"),
    ("binary: obabel (file conversion, PLIP support)", "binary", "obabel",
     "conda install -c conda-forge openbabel"),
    ("env: Open Babel not shadowed by a PyPI wheel (DD-245)", "shadow",
     "openbabel",
     "pip uninstall -y openbabel && conda install -c conda-forge "
     "--force-reinstall openbabel=3.1.1 -- never pip-install plip/"
     "openbabel into a conda env (see docs/INSTALL.md)"),
    ("binary: gmx (GROMACS MD engine)", "binary", "gmx",
     "install GROMACS separately -- see docs/INSTALL.md"),
    ("binary: acpype (GAFF2 parameterization)", "binary", "acpype",
     "conda install -c conda-forge acpype"),
    ("binary: vina (docking engine)", "binary", "vina",
     "conda install -c conda-forge vina (or put a Vina binary on PATH)"),
    ("binary: smina (docking engine)", "binary", "smina",
     "conda install -c conda-forge smina (or put a Smina binary on PATH)"),
    ("binary: gnina (docking engine)", "binary", "gnina",
     "install a GNINA binary and put it on PATH"),
    ("binary: rbdock (rDock docking engine)", "binary", "rbdock",
     "conda install -c bioconda rdock"),
    ("binary: rbcavity (rDock cavity mapping)", "binary", "rbcavity",
     "conda install -c bioconda rdock"),
    ("binary: autodock4 (AutoDock4 docking engine)", "binary", "autodock4",
     "conda install -c bioconda autodock"),
    ("binary: autogrid4 (AutoDock4 grid maps)", "binary", "autogrid4",
     "conda install -c bioconda autogrid"),
)

# DD-400: tools a single feature needs. Shown after the checks, never counted:
# a machine without Slurm or ADMET models is complete for everything else, so
# the exit code and every profile stay as they were. (label, kind, name, the
# feature that needs it, fix hint)
_OPTIONAL_CHECKS: tuple[tuple[str, str, str, str, str], ...] = (
    ("python: scipy", "python", "scipy", "trajectory clustering",
     "conda install -c conda-forge scipy"),
    ("python: matplotlib", "python", "matplotlib", "analysis and comparison figures",
     "conda install -c conda-forge matplotlib"),
    ("python: parmed", "python", "parmed", "OpenMM systems and CHARMM-GUI projects",
     "conda install -c conda-forge parmed"),
    ("python: admet_ai", "python", "admet_ai", "the ADMET property filter",
     'pip install "admet-ai>=2.0.1,<2.1" "chemprop>=2.2.2,<2.3" (see docs/INSTALL.md: '
     "chemprop 2.3 replaces conda's rdkit)"),
    ("python: pymol2", "python", "pymol2", "docking overlay figures",
     "pip install pymol-open-source (on a headless Linux machine it also needs "
     "libGL, for example: apt install libgl1)"),
    ("binary: ssh", "binary", "ssh", "remote execution (backend: ssh)",
     "install an OpenSSH client"),
    ("binary: sbatch", "binary", "sbatch", "Slurm submission (scheduler: slurm)",
     "run on a host with Slurm, or submit through ssh"),
)

# Names from _CHECKS that only one kind of workflow needs; the footer is
# built from these so it cannot drift from the table.
_MD_ONLY = ("MDAnalysis", "openmm", "openmmforcefields", "openff.toolkit",
            "gmx", "acpype")
_DOCKING_ENGINES = ("vina", "smina", "gnina", "rbdock", "rbcavity",
                    "autodock4", "autogrid4")

# DD-312: what each install profile needs, from the shipped environment
# files (`environment-docking.yml`, `-md-gromacs.yml`, `-md-openmm.yml`,
# DD-159). Names are `_CHECKS` names. `all` -- the default, and what
# `doctor` always did -- needs every entry, which no single profile
# installs, so a complete profile install exits 1 under it by design.
_PROFILE_BASE = ("rdkit", "yaml", "plip", "obabel", "openbabel")
_PROFILE_REQUIRED = {
    "docking": _PROFILE_BASE + ("meeko", "openpyxl", "spyrmsd"),
    "md-gromacs": _PROFILE_BASE + ("MDAnalysis", "gmx", "acpype"),
    "md-openmm": _PROFILE_BASE + (
        "MDAnalysis", "acpype", "openmm", "openmmforcefields", "openff.toolkit",
    ),
}
# Docking engines are not installed by any environment file and a user runs
# one or two of them, so the docking profile asks for AT LEAST ONE complete
# engine rather than all five. Each group is the binaries one engine invokes.
_DOCKING_ENGINE_GROUPS = (
    ("vina",), ("smina",), ("gnina",), ("rbdock", "rbcavity"), ("autodock4", "autogrid4"),
)
PROFILES = ("all",) + tuple(_PROFILE_REQUIRED)


_PLATFORM_HINT_OVERRIDES: dict[str, dict[str, str]] = {
    "win32": {
        "vina": (
            "download official vina_*_win.exe from AutoDock-Vina GitHub Releases "
            "and place vina.exe on PATH (conda-forge has no win-64 vina package)"
        ),
        "smina": (
            "conda create -n dock2md-smina -c conda-forge smina, then append its "
            "Library\\bin to PATH (separate env required due to libboost version)"
        ),
        "gnina": "GNINA requires Linux + NVIDIA CUDA (not available natively on Windows; use WSL2)",
        "autodock4": (
            "bioconda has no win-64 autodock4 build; use vina or smina on Windows, "
            "or run AutoDock4 inside WSL2 Ubuntu 24.04 (see docs/INSTALL.md)"
        ),
        "autogrid4": (
            "bioconda has no win-64 autogrid4 build; use vina or smina on Windows, "
            "or run AutoDock4 inside WSL2 Ubuntu 24.04 (see docs/INSTALL.md)"
        ),
        "rbdock": "bioconda rdock is Linux-only (not available natively on Windows; use WSL2)",
        "rbcavity": "bioconda rdock is Linux-only (not available natively on Windows; use WSL2)",
        "gmx": (
            "conda-forge has no win-64 GROMACS build; use WSL2 Ubuntu 24.04 for GROMACS MD "
            "(or put a native gmx.exe on PATH -- see docs/INSTALL.md)"
        ),
        "acpype": (
            "AmberTools has no win-64 conda-forge build; use WSL2 Ubuntu 24.04 for "
            "GAFF2/ACPYPE parameterization (see docs/INSTALL.md)"
        ),
        "openmmforcefields": (
            "openmmforcefields depends on AmberTools (no win-64 conda-forge build); "
            "use WSL2 Ubuntu 24.04 for OpenMM complex-mode MD (see docs/INSTALL.md)"
        ),
        "pymol2": "conda install -c conda-forge pymol-open-source",
    },
    "darwin": {
        "vina": (
            "conda create -n dock2md-docking -c conda-forge vina=1.2.5 smina=2020.12.10, "
            "then append its bin/ to PATH (see docs/INSTALL.md)"
        ),
        "smina": (
            "conda create -n dock2md-docking -c conda-forge vina=1.2.5 smina=2020.12.10, "
            "then append its bin/ to PATH (separate env required due to libboost version)"
        ),
        "gmx": (
            "conda create -n dock2md-gromacs -c conda-forge gromacs=2026.3, then append its "
            "bin/ to PATH (see docs/INSTALL.md)"
        ),
        "gnina": "GNINA requires Linux + NVIDIA CUDA (not available on macOS; use vina or smina)",
        "autodock4": (
            "bioconda has no osx-arm64 autodock4 build (unverified on macOS; use vina or smina)"
        ),
        "autogrid4": (
            "bioconda has no osx-arm64 autogrid4 build (unverified on macOS; use vina or smina)"
        ),
        "rbdock": "bioconda rdock is Linux-only (not available on macOS; use vina or smina)",
        "rbcavity": "bioconda rdock is Linux-only (not available on macOS; use vina or smina)",
        "pymol2": "pip install pymol-open-source (included in environment.yml)",
    },
}


def _platform_hint(name: str, default_hint: str, *, platform_key: str | None = None) -> str:
    key = sys.platform if platform_key is None else platform_key
    return _PLATFORM_HINT_OVERRIDES.get(key, {}).get(name, default_hint)


def _pypi_wheel_shadows_conda(name: str) -> bool:
    """True iff, inside a conda env, `name` has pip-visible metadata not
    written by conda. conda-forge's openbabel registers NO such metadata,
    so finding any means a PyPI wheel was installed over it (DD-245,
    colab/FINDINGS.md F-4) -- bindings and `obabel` silently replaced.
    """
    if not (Path(sys.prefix) / "conda-meta").is_dir():
        return False  # not a conda env: nothing to shadow
    try:
        dist = importlib.metadata.distribution(name)
    except importlib.metadata.PackageNotFoundError:
        return False
    return (dist.read_text("INSTALLER") or "").strip() != "conda"


# DD-482: packages that are present on disk but can still fail to import, so
# `find_spec` would report a tool that does not work. `pymol2` is the case that
# was seen: its compiled core needs libGL, which a headless Linux machine often
# lacks, and the package then installs cleanly but raises ImportError on import.
_MUST_IMPORT = frozenset({"pymol2"})


def _is_available(kind: str, name: str) -> bool:
    if kind == "shadow":
        return not _pypi_wheel_shadows_conda(name)
    if kind == "python":
        # DD-482: a package whose compiled core can fail AFTER a successful
        # install is imported, not just located (see _MUST_IMPORT).
        if name in _MUST_IMPORT:
            try:
                importlib.import_module(name)
            except ImportError:
                return False
            return True
        # find_spec("openff.toolkit") imports the parent package first
        # and RAISES (not returns None) when that parent is missing.
        try:
            return importlib.util.find_spec(name) is not None
        except ModuleNotFoundError:
            return False
    return shutil.which(name) is not None


def _openbabel_backend_row() -> tuple[str, str]:
    """
    DD-280 (DN-014 option c): PLIP's Open Babel backend against the
    declared version. Returns (status, detail). A different version is
    reported, never counted as a failure: conda-forge has no 3.1.1 build
    for Python 3.13 (Colab), so there it is the only installable backend,
    and every run records it (`plip_openbabel_backend` in
    run_manifest.json). `unknown` when the library cannot be imported --
    the plip and obabel rows already report a missing install.
    """
    from ..plip_environment import (
        OPENBABEL_DECLARED_SELF_REPORT,
        OPENBABEL_DECLARED_VERSION,
        _is_openbabel_datadir,
        _openbabel_backend,
        ensure_win32_openbabel_datadir,
    )

    ensure_win32_openbabel_datadir()
    version, _path, _notes = _openbabel_backend()
    if version is None:
        return "UNKNOWN", "Open Babel's Python library is not importable here."
    if version == OPENBABEL_DECLARED_SELF_REPORT:
        status = "OK"
        detail = (
            f"reports {version}, which is what the declared "
            f"openbabel={OPENBABEL_DECLARED_VERSION} package reports."
        )
    else:
        status = "DIFFERS"
        detail = (
            f"reports {version}; the environment files declare "
            f"openbabel={OPENBABEL_DECLARED_VERSION}, which reports itself as "
            f"{OPENBABEL_DECLARED_SELF_REPORT}. PLIP results are recorded with the "
            "backend version that produced them (plip_openbabel_backend in "
            "run_manifest.json); EV-UOX-007 shows the declared package and "
            "3.2.1 protonating the same input differently. See DN-014."
        )
    if sys.platform == "win32":
        babel_datadir = os.environ.get("BABEL_DATADIR")
        if not (
            babel_datadir
            and babel_datadir.strip()
            and _is_openbabel_datadir(Path(babel_datadir))
        ):
            detail += (
                " WARNING (DD-513): BABEL_DATADIR is unset or invalid on "
                "Windows; Open Babel data tables (atomtyp.txt, bondtyp.txt) "
                "may not load and PLIP may silently drop contacts."
            )
    return status, detail


# DD-513: CUDA/HIP failure substrings indicating no CUDA/HIP-capable GPU
# hardware is present (e.g. non-NVIDIA Windows host with the OpenMM CUDA
# plugin installed), as distinct from toolkit/driver mismatches such as
# CUDA_ERROR_UNSUPPORTED_PTX_VERSION (222), insufficient driver version, or
# hipErrorInvalidDeviceFunction.
_NO_CUDA_DEVICE_MARKERS: tuple[str, ...] = (
    "cuda error (801)",
    "cuda error (100)",
    "no cuda-capable device",
    "cuda_error_no_device",
    "cuda_error_not_supported",
    "hip error (100)",
    "hiperrornodevice",
    "no hip-capable device",
)


def _openmm_gpu_row() -> "tuple[str, str] | None":
    """
    DD-304 (campaign F-6) & DD-513: does OpenMM's GPU platform actually work?
    Returns (status, detail), or None when there is nothing to report.

    The `openmm` row above only proves the package imports. On a GPU host the
    shipped `environment-md-openmm.yml` can resolve a CUDA toolkit newer than
    the driver supports; OpenMM then registers the CUDA platform but cannot
    create a context (`CUDA_ERROR_UNSUPPORTED_PTX_VERSION`), and `--device gpu`
    is refused (DD-261) while `doctor` said everything was fine. Creating a real
    context is the only check that catches it.

    DD-513: on a non-NVIDIA host where CUDA/HIP plugins are registered but no
    CUDA-capable hardware exists (e.g. CUDA error 801 / 100), report `INFO`
    (checking whether OpenCL is usable) instead of a misleading CUDA toolkit
    `BROKEN` message.

    None when OpenMM is not importable (the `openmm` row reports that) or when no
    CUDA/HIP platform is registered (a CPU host, where there is nothing to check).
    """

    try:
        import openmm
    except ImportError:
        return None
    registered = [openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())]
    candidates = [name for name in ("CUDA", "HIP") if name in registered]
    if not candidates:
        return None
    failures = []
    for name in candidates:
        try:
            platform = openmm.Platform.getPlatformByName(name)
            system = openmm.System()
            system.addParticle(1.0)
            context = openmm.Context(system, openmm.VerletIntegrator(0.001), platform)
            try:
                device = platform.getPropertyValue(context, "DeviceName")
            except Exception:  # the property is informational only
                device = "device name unavailable"
            finally:
                del context
            return "OK", f"{name} platform usable ({device})."
        except Exception as exc:
            failures.append(f"{name}: {' '.join(str(exc).split())[:200]}")
    if failures and all(
        any(marker in failure.lower() for marker in _NO_CUDA_DEVICE_MARKERS)
        for failure in failures
    ):
        if "OpenCL" in registered:
            try:
                ocl_platform = openmm.Platform.getPlatformByName("OpenCL")
                ocl_system = openmm.System()
                ocl_system.addParticle(1.0)
                ocl_context = openmm.Context(
                    ocl_system, openmm.VerletIntegrator(0.001), ocl_platform,
                )
                try:
                    ocl_device = ocl_platform.getPropertyValue(ocl_context, "DeviceName")
                except Exception:  # the property is informational only
                    ocl_device = "device name unavailable"
                finally:
                    del ocl_context
                return (
                    "INFO",
                    f"No CUDA/HIP GPU detected ({'; '.join(failures)}); "
                    f"OpenCL platform usable ({ocl_device}) via `--device auto` "
                    "(note: OpenCL may run on a CPU driver such as pocl and is not "
                    "accepted for `--device gpu`; if an NVIDIA/AMD GPU is installed, "
                    "verify driver/WSL2/container GPU visibility), and `--device cpu` "
                    "works regardless.",
                )
            except Exception:
                pass
        return (
            "INFO",
            f"No CUDA/HIP GPU detected ({'; '.join(failures)}) "
            "(if an NVIDIA/AMD GPU is installed, verify driver/WSL2/container "
            "GPU visibility); `--device cpu` works regardless.",
        )
    return "BROKEN", (
        f"{'; '.join(failures)}. The installed OpenMM was probably built for a newer CUDA toolkit than "
        "your driver supports (CUDA_ERROR_UNSUPPORTED_PTX_VERSION is the usual sign). Check `nvidia-smi` for "
        "the driver's CUDA version, then `conda install cuda-version=<that version or lower>` in this "
        "environment (cuda-version=12.9 worked for a CUDA 13.0 driver). `--device cpu` works regardless."
    )


def run_doctor(*, verbose: bool = False, profile: str = "all") -> int:
    """Print one OK/MISSING/BROKEN line per `_CHECKS` entry, then the
    DD-280 Open Babel backend row; return 0 iff every check that
    applies passes.

    With the default `profile="all"`, every `_CHECKS` entry applies. A
    missing *optional* tool is then normal (e.g. no `gmx` on a
    docking-only machine) -- the exit code simply lets scripts gate
    on it, and every MISSING line names its own fix. A complete
    `md-openmm` install therefore exits 1, because docking engines and
    `gmx` are counted; that is by design for `all`, and what the
    profiles are for.

    With a named profile (DD-312), only what that profile needs
    (`_PROFILE_REQUIRED`) can fail the run. Everything else is still
    shown, as `ABSENT` rather than `MISSING` so a script grepping for
    MISSING is not misled, and never affects the exit code. The backend
    row (OK/DIFFERS/UNKNOWN) is informational in every mode and never
    affects the exit code: on Python 3.13 the only installable Open
    Babel differs from the declared one (DN-014).
    """
    if profile not in PROFILES:
        raise ValueError(f"unknown doctor profile {profile!r}; choose from {PROFILES}")
    required = None if profile == "all" else set(_PROFILE_REQUIRED[profile])
    missing = 0
    for label, kind, name, hint in _CHECKS:
        ok = _is_available(kind, name)
        counts = required is None or name in required
        if not ok and counts:
            missing += 1
        failed = "BROKEN" if kind == "shadow" else "MISSING"
        if not ok and not counts:
            failed = "ABSENT"
        print(f"[{'OK' if ok else failed:<7}] {label}")
        if verbose or (not ok and counts):
            print(f"          fix: {_platform_hint(name, hint)}")
    if profile == "docking":
        if any(all(_is_available("binary", name) for name in group) for group in _DOCKING_ENGINE_GROUPS):
            print("[OK     ] docking engine: at least one is complete")
        else:
            missing += 1
            engines = " | ".join("+".join(group) for group in _DOCKING_ENGINE_GROUPS)
            print("[MISSING] docking engine: none is complete")
            print(f"          fix: install the one(s) you run, any of: {engines}")
    for label, kind, name, feature, hint in _OPTIONAL_CHECKS:
        found = _is_available(kind, name)
        print(f"[{'OK' if found else 'OFF':<7}] {label} (optional: {feature})")
        if verbose or not found:
            print(f"          fix: {_platform_hint(name, hint)}")
    ob_status, ob_detail = _openbabel_backend_row()
    print(f"[{ob_status:<7}] env: PLIP's Open Babel backend is the declared version (DN-014)")
    if verbose or ob_status != "OK" or "WARNING (DD-513):" in ob_detail:
        print(f"          note: {ob_detail}")
    gpu_row = _openmm_gpu_row()
    if gpu_row is not None:
        # Informational like the Open Babel row: a broken GPU never fails doctor,
        # because CPU-only MD is a legitimate way to use this machine.
        gpu_status, gpu_detail = gpu_row
        print(f"[{gpu_status:<7}] openmm: GPU platform (CUDA/HIP) can create a context")
        if verbose or gpu_status != "OK":
            print(f"          note: {gpu_detail}")
    if profile != "all":
        if missing:
            print(f"\n{missing} check(s) failed for profile '{profile}' -- see the fix hint(s) above.")
        else:
            print(f"\nAll checks passed for profile '{profile}'.")
        return 0 if missing == 0 else 1
    if missing:
        print(
            f"\n{missing} check(s) failed -- see the fix hint(s) above. "
            "Only install what your workflow needs: docking-only users "
            f"can ignore {'/'.join(_MD_ONLY)}; MD-only users can ignore "
            f"{'/'.join(_DOCKING_ENGINES)}. Of the docking engines you "
            "need only the one(s) you run (rDock needs rbdock+rbcavity, "
            "AutoDock4 needs autodock4+autogrid4). For MD, GROMACS needs "
            "gmx; OpenMM needs openmm+openmmforcefields+openff.toolkit; "
            "openff.toolkit is also needed for force_field.family: OpenFF. "
            "`dock2md doctor --profile <docking|md-gromacs|md-openmm>` "
            "checks only what one install profile needs."
        )
    else:
        print("\nAll checks passed.")
    return 0 if missing == 0 else 1


class _DoctorMixin:
    def _doctor_command(self, subparsers) -> None:
        parser = subparsers.add_parser(
            "doctor",
            help="Check that Dock2MD's Python packages and external tools are installed.",
            description=(
                "Read-only environment check: reports OK/MISSING for each "
                "Python package and external binary Dock2MD can use, with a "
                "fix hint per missing item. Installs nothing."
            ),
        )
        parser.add_argument(
            "--verbose", action="store_true",
            help="Show the fix hint for every check, not just missing ones.",
        )
        parser.add_argument(
            "--profile", choices=PROFILES, default="all",
            help=(
                "Check only what one install profile needs (docking, md-gromacs, "
                "md-openmm); the exit code then ignores everything else. Default "
                "'all' checks every tool and exits 1 if any is missing."
            ),
        )

    def _run_doctor(self, args: argparse.Namespace) -> int:
        return run_doctor(verbose=args.verbose, profile=args.profile)
