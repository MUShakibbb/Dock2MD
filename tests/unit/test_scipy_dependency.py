"""
test_scipy_dependency.py

Issue #117 / DD-159: scipy dependency declaration in MD extras and
clustering import contract.

Verifies:
1. `scipy` and the specific hierarchical clustering / distance symbols
   required by `clustering_analysis.py:102-103` are cleanly importable.
2. `clustering_analysis.py` module-level docstring does NOT make the
   stale claim that "scipy is already a mandatory pinned dependency",
   and accurately states it is declared in both MD profiles.
3. `pyproject.toml` declares "scipy>=1.12" under both `md-gromacs` and
   `md-openmm` optional-dependencies extras.
"""

from __future__ import annotations

from pathlib import Path
import tomllib

import pytest

import dock2md.clustering_analysis
from dock2md.analysis_engine import _OPT_IN_CAPABILITIES

REPO = Path(__file__).resolve().parents[2]


def test_scipy_imports_for_clustering():
    """Verify scipy and the specific symbols used by ClusteringAnalyzer import cleanly."""
    import scipy
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform

    assert hasattr(scipy, "__version__")
    assert callable(fcluster)
    assert callable(linkage)
    assert callable(squareform)


def test_clustering_analysis_docstring_has_no_stale_dependency_claims():
    """Verify clustering_analysis docstring does not falsely claim scipy is a mandatory pin."""
    doc = dock2md.clustering_analysis.__doc__
    assert doc is not None
    assert "mandatory pinned dependency" not in doc
    assert "mandatory pinned" not in doc
    assert "`scipy` is declared in both MD" in doc


def test_pyproject_md_extras_declare_scipy():
    """Verify pyproject.toml declares scipy>=1.12 in both md-gromacs and md-openmm extras."""
    pyproject_path = REPO / "pyproject.toml"
    assert pyproject_path.is_file(), f"pyproject.toml not found at {pyproject_path}"

    data = tomllib.loads(pyproject_path.read_text(encoding="utf-8"))
    optional_deps = data["project"]["optional-dependencies"]

    assert "md-gromacs" in optional_deps
    assert "md-openmm" in optional_deps
    assert "scipy>=1.12" in optional_deps["md-gromacs"]
    assert "scipy>=1.12" in optional_deps["md-openmm"]


def test_clustering_is_opt_in_capability():
    """Verify clustering is recognized as an opt-in MD capability in analysis_engine."""
    assert "clustering" in _OPT_IN_CAPABILITIES
