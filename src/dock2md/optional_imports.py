"""
optional_imports.py

One guard for the optional, function-local imports (MDAnalysis, scipy,
matplotlib, ParmEd) that the trajectory-analysis and plotting modules make
only when a feature that needs them actually runs.

Before this module each such import was a bare `import X` inside a function.
Missing the package, the user got a raw `ModuleNotFoundError: No module named
'MDAnalysis'` with a traceback and no word about which extra or environment
file provides it. The few sites that already guarded their import
(`structural_analysis._load_universe`, `trajectory_interactions`, the
backend loader in `backend_protocols`) said so in a `DependencyMissingError`
or `AnalysisError` with an install hint; this makes the rest say the same
thing, in the same words, from one place.

Usage -- the imported names bind in the enclosing function, exactly as a
plain import statement there would:

    with optional_dependency("mdanalysis", needed_for="RMSD analysis"):
        from MDAnalysis.analysis import rms

PLIP is deliberately not here: `plip_runner` raises `PLIPError`, which is what
its callers (and `PLIPRunner.analyze`) already expect.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from contextlib import contextmanager
from typing import Iterator

from .exceptions import DependencyMissingError

# key -> (name shown to the user, install hint). The MDAnalysis text is the one
# `structural_analysis._load_universe` has always carried (pinned by
# tests/unit/test_err_hint_md.py); the others follow the pins in pyproject.toml's
# `md-gromacs` / `md-openmm` extras and the environment files.
_PACKAGES: dict[str, tuple[str, str]] = {
    "mdanalysis": (
        "MDAnalysis",
        "Install it with 'pip install MDAnalysis==2.10.0' "
        "(or 'conda env create -f environment-md-gromacs.yml' for "
        "GROMACS MD, 'environment-md-openmm.yml' for OpenMM), then "
        "re-run this command.",
    ),
    "scipy": (
        "SciPy",
        "Install it with 'pip install \"scipy>=1.12\"' (or 'pip install \"dock2md[md-gromacs]\"', "
        "which includes it), then re-run this command.",
    ),
    "matplotlib": (
        "Matplotlib",
        "Install it with 'pip install \"matplotlib>=3.6\"' (or 'pip install \"dock2md[md-gromacs]\"', "
        "which includes it), then re-run this command.",
    ),
    "parmed": (
        "ParmEd",
        "Install it with 'conda install -c conda-forge parmed=4.3.1' "
        "(or 'conda env create -f environment-md-openmm.yml'), then re-run this command.",
    ),
}


@contextmanager
def optional_dependency(package: str, *, needed_for: str) -> Iterator[None]:
    """
    Turn an `ImportError` raised inside the block into a `DependencyMissingError`
    that names the package, what needs it, and how to install it.

    An import that fails INSIDE dock2md is a real bug, never a missing optional
    dependency, and is re-raised untouched -- the same rule
    `backend_protocols._load_backend_class` applies. The original error is kept
    as `__cause__` and in the error's `found` line.

    `package` is a key of `_PACKAGES`; an unknown key is a programming error and
    raises `KeyError` immediately, not when a user happens to lack the package.
    """

    display, hint = _PACKAGES[package]
    try:
        yield
    except ImportError as exc:
        missing = getattr(exc, "name", None) or ""
        if missing == "dock2md" or missing.startswith("dock2md."):
            raise
        raise DependencyMissingError(
            f"{display} is not installed in the active Python environment, and {needed_for} needs it.",
            fix_suggestion=hint,
            expected=f"{display} importable in the environment Dock2MD is running in",
            found=f"ImportError: {exc}",
        ) from exc
