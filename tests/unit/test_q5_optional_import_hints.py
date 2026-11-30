"""
Pre-0.5.0 Q5: `numpy` is a declared core dependency, and an optional import that fails says what to install.

Two things were true of the packaging and the source:

* `numpy` is imported unconditionally at module level (`ligand_chemistry_restoration`,
  `clustering_analysis`, `dynamics_analysis`, ...) but was not in `dependencies`, so a
  clean `pip install dock2md` could not run `dock2md --help`'s command modules without
  getting it by accident from rdkit's own requirements.
* Fifteen function-local imports of MDAnalysis, SciPy, Matplotlib and ParmEd were bare
  `import X` statements. Missing, the user got a raw `ModuleNotFoundError` and a
  traceback. They now fail with a `DependencyMissingError` naming the package, what
  needed it and the install command (PLIP: a `PLIPError`, as `PLIPRunner.analyze` has
  always raised).

Not wrapped, deliberately, because they cannot be reached without the package: the
`from matplotlib...` in `analysis_figures._dssp` (only called with a `plt` its caller
already imported inside its own `ImportError` guard) and `trajectory_interactions.
_recenter_on_protein` (takes a live MDAnalysis `Universe`).
"""

from __future__ import annotations

import ast
import builtins
import inspect
import sys
import tomllib
from pathlib import Path
from types import SimpleNamespace

import pytest

from dock2md import (
    charmm_gui_project,
    clustering_analysis,
    comparison_plots,
    dssp_analysis,
    dynamics_analysis,
    ligand_dynamics,
    plip_runner,
    structural_analysis,
    trajectory_preparation,
    water_analysis,
)
from dock2md.exceptions import DependencyMissingError, PLIPError
from dock2md.optional_imports import _PACKAGES, optional_dependency

ROOT = Path(__file__).resolve().parents[2]


def _block(monkeypatch, *prefixes: str) -> None:
    """Make `import <prefix>` (and its submodules) raise the ImportError a missing package raises."""

    real_import = builtins.__import__

    def fake_import(name, *args, **kwargs):
        for prefix in prefixes:
            if name == prefix or name.startswith(prefix + "."):
                raise ImportError(f"No module named '{prefix}'", name=prefix)
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", fake_import)


# ---------------------------------------------------------------------------
# numpy
# ---------------------------------------------------------------------------


def _pyproject() -> dict:
    return tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))


def test_numpy_is_a_declared_core_dependency():
    dependencies = _pyproject()["project"]["dependencies"]

    assert "numpy" in dependencies
    assert {"rdkit", "pyyaml>=6.0"} <= set(dependencies)  # nothing that was there was dropped


def test_every_unconditional_top_level_third_party_import_is_declared():
    """A package imported at module level by dock2md must be installed with dock2md.

    Function-local and try-wrapped imports are the optional ones; only direct children
    of the module count. `openmm`/`openmmforcefields` are imported at the top of
    `openmm_backend`, which `backend_protocols` loads through its own `ImportError` guard
    and which the OpenMM environment file provides -- not a pip dependency.
    """

    declared = {"numpy", "rdkit", "yaml"}  # `pyyaml` installs the `yaml` module
    guarded_backend = {"openmm", "openmmforcefields"}
    stdlib = set(sys.stdlib_module_names) | {"__future__"}

    undeclared: dict[str, list[str]] = {}
    for path in sorted((ROOT / "src" / "dock2md").rglob("*.py")):
        for node in ast.parse(path.read_text(encoding="utf-8")).body:
            if isinstance(node, ast.Import):
                roots = [alias.name.split(".")[0] for alias in node.names]
            elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                roots = [node.module.split(".")[0]]
            else:
                continue
            for root in roots:
                if root in stdlib or root == "dock2md" or root in declared:
                    continue
                if root in guarded_backend and path.name == "openmm_backend.py":
                    continue
                undeclared.setdefault(root, []).append(path.relative_to(ROOT).as_posix())

    assert undeclared == {}


# ---------------------------------------------------------------------------
# The shared guard
# ---------------------------------------------------------------------------


def test_the_block_passes_through_when_the_import_works():
    with optional_dependency("scipy", needed_for="a test"):
        import json  # noqa: F401  (any import that exists)


def test_a_missing_package_becomes_an_actionable_dependency_error(monkeypatch):
    _block(monkeypatch, "MDAnalysis")

    with pytest.raises(DependencyMissingError) as excinfo:
        with optional_dependency("mdanalysis", needed_for="RMSD analysis"):
            import MDAnalysis  # noqa: F401

    error = excinfo.value
    assert "MDAnalysis is not installed in the active Python environment" in error.message
    assert "RMSD analysis needs it" in error.message
    assert "pip install MDAnalysis==2.10.0" in error.fix_suggestion
    assert "environment-md-gromacs.yml" in error.fix_suggestion
    assert error.expected and "importable" in error.expected
    assert error.found and "No module named 'MDAnalysis'" in error.found
    assert isinstance(error.__cause__, ImportError)  # the original is kept, not swallowed
    # The structured layout (`expected`/`found` given) labels the hint "Suggestion:", as the
    # backend loader's `DependencyMissingError` does.
    assert "Suggestion:\n  Install it with 'pip install MDAnalysis==2.10.0'" in str(error)


def test_a_failing_import_inside_dock2md_is_a_bug_and_is_not_disguised():
    """The same rule `backend_protocols._load_backend_class` applies."""

    with pytest.raises(ImportError) as excinfo:
        with optional_dependency("mdanalysis", needed_for="a test"):
            raise ImportError("cannot import name 'x' from 'dock2md.thing'", name="dock2md.thing")

    assert not isinstance(excinfo.value, DependencyMissingError)
    assert excinfo.value.name == "dock2md.thing"


def test_an_error_that_is_not_an_import_error_passes_through_unchanged():
    with pytest.raises(ValueError, match="not mine"):
        with optional_dependency("scipy", needed_for="a test"):
            raise ValueError("not mine")


def test_an_unknown_package_key_fails_loudly_at_once():
    with pytest.raises(KeyError):
        with optional_dependency("not-a-package", needed_for="a test"):
            pass


def test_the_mdanalysis_hint_is_the_one_the_existing_guard_carries(monkeypatch):
    """One wording for one cause: `structural_analysis._load_universe` has always said this."""

    _block(monkeypatch, "MDAnalysis")
    with pytest.raises(Exception) as existing:
        structural_analysis._load_universe(SimpleNamespace(structure_path="s.gro", trajectory_path="t.xtc"))

    assert existing.value.fix_suggestion == _PACKAGES["mdanalysis"][1]


def test_the_install_hints_name_the_versions_the_project_declares():
    extras = _pyproject()["project"]["optional-dependencies"]
    for extra in ("md-gromacs", "md-openmm"):
        assert {"MDAnalysis==2.10.0", "matplotlib>=3.6", "scipy>=1.12"} <= set(extras[extra])
    assert "MDAnalysis==2.10.0" in _PACKAGES["mdanalysis"][1]
    assert "matplotlib>=3.6" in _PACKAGES["matplotlib"][1]
    assert "scipy>=1.12" in _PACKAGES["scipy"][1]
    openmm_env = (ROOT / "environment-md-openmm.yml").read_text(encoding="utf-8")
    assert "parmed=4.3.1" in openmm_env and "parmed=4.3.1" in _PACKAGES["parmed"][1]


# ---------------------------------------------------------------------------
# Each site, driven with its package absent
# ---------------------------------------------------------------------------


def _prepared(**overrides):
    values = dict(structure_path="s.gro", trajectory_path="t.xtc", ligand_selection="resname LIG")
    values.update(overrides)
    return SimpleNamespace(**values)


def _call(function, **named):
    """Call `function`, giving every required parameter without one in `named` the value None."""

    signature = inspect.signature(function)
    arguments = {}
    for name, parameter in signature.parameters.items():
        if name in named:
            arguments[name] = named[name]
        elif parameter.default is inspect.Parameter.empty and parameter.kind in (
            inspect.Parameter.POSITIONAL_OR_KEYWORD, inspect.Parameter.KEYWORD_ONLY,
        ):
            arguments[name] = None
    return function(**arguments)


MDANALYSIS_SITES = [
    ("RMSDAnalyzer.run", lambda: _call(structural_analysis.RMSDAnalyzer().run)),
    ("RMSFAnalyzer.run", lambda: _call(structural_analysis.RMSFAnalyzer().run)),
    ("DSSPAnalyzer.run", lambda: _call(dssp_analysis.DSSPAnalyzer().run)),
    ("dynamics._aligned_universe", lambda: _call(dynamics_analysis._aligned_universe)),
    ("PCAAnalyzer.run", lambda: _call(dynamics_analysis.PCAAnalyzer().run)),
    ("LigandCOMAnalyzer.run", lambda: _call(ligand_dynamics.LigandCOMAnalyzer().run, prepared_trajectory=_prepared())),
    ("WaterSiteAnalyzer.run", lambda: _call(water_analysis.WaterSiteAnalyzer().run, reference_water_selection="x")),
    ("ClusteringAnalyzer.run", lambda: _call(clustering_analysis.ClusteringAnalyzer().run)),
]


@pytest.mark.parametrize("label,invoke", MDANALYSIS_SITES, ids=[s[0] for s in MDANALYSIS_SITES])
def test_each_mdanalysis_import_site_names_the_package_and_how_to_install_it(monkeypatch, label, invoke):
    _block(monkeypatch, "MDAnalysis")

    with pytest.raises(DependencyMissingError) as excinfo:
        invoke()

    assert "MDAnalysis is not installed" in excinfo.value.message
    assert "pip install MDAnalysis==2.10.0" in excinfo.value.fix_suggestion


@pytest.mark.parametrize("suffix", [".xtc", ".dcd"])
def test_counting_frames_without_mdanalysis_says_so(monkeypatch, tmp_path, suffix):
    trajectory = tmp_path / f"traj{suffix}"
    trajectory.write_bytes(b"not empty")
    _block(monkeypatch, "MDAnalysis")

    with pytest.raises(DependencyMissingError, match="MDAnalysis is not installed"):
        trajectory_preparation.count_trajectory_frames(trajectory)


def test_clustering_names_scipy_before_mdanalysis_when_scipy_is_the_one_missing(monkeypatch):
    _block(monkeypatch, "scipy")

    with pytest.raises(DependencyMissingError) as excinfo:
        _call(clustering_analysis.ClusteringAnalyzer().run)

    assert "SciPy is not installed" in excinfo.value.message
    assert "scipy>=1.12" in excinfo.value.fix_suggestion


def test_comparison_plots_without_matplotlib_names_the_package(monkeypatch, tmp_path):
    _block(monkeypatch, "matplotlib")

    with pytest.raises(DependencyMissingError) as excinfo:
        comparison_plots.write_rmsd_comparison({}, tmp_path)
    assert "Matplotlib is not installed" in excinfo.value.message
    assert "matplotlib>=3.6" in excinfo.value.fix_suggestion

    many_labels = [f"L{i}" for i in range(comparison_plots._MAX_STYLED_SERIES + 1)]
    with pytest.raises(DependencyMissingError, match="Matplotlib is not installed"):
        comparison_plots.assign_styles(many_labels)


def test_a_few_labels_need_no_matplotlib_at_all(monkeypatch):
    """The colormap import is only reached beyond the styled-series limit; short lists are unchanged."""

    _block(monkeypatch, "matplotlib")

    styles = comparison_plots.assign_styles(["a", "b"])

    assert set(styles) == {"a", "b"}


def test_reading_a_charmm_gui_ligand_without_parmed_names_the_package(monkeypatch, tmp_path):
    rtf = tmp_path / "lig.rtf"
    rtf.write_text("* x\n")
    _block(monkeypatch, "parmed")

    with pytest.raises(DependencyMissingError) as excinfo:
        charmm_gui_project.resolve_charmm_ligand_resname(rtf)

    assert "ParmEd is not installed" in excinfo.value.message
    assert "parmed=4.3.1" in excinfo.value.fix_suggestion


# ---------------------------------------------------------------------------
# PLIP stays a PLIPError
# ---------------------------------------------------------------------------


def test_plip_helpers_raise_plip_error_not_dependency_missing(monkeypatch, tmp_path):
    pdb = tmp_path / "x.pdb"
    pdb.write_text("END\n")
    _block(monkeypatch, "plip")

    with pytest.raises(PLIPError) as first:
        plip_runner.plip_id_to_file_serial(pdb)
    with pytest.raises(PLIPError) as second:
        _call(plip_runner.normalize_interactions, interaction_sets={})

    for error in (first.value, second.value):
        assert not isinstance(error, DependencyMissingError)
        assert error.message == "PLIP is not installed in the active Python environment."
        assert "conda install -c conda-forge plip" in error.fix_suggestion
        assert isinstance(error.__cause__, ImportError)


def test_the_runner_and_the_helpers_share_one_plip_error():
    """`PLIPRunner.analyze` used to build the message inline; it is now the same object builder."""

    error = plip_runner._plip_not_installed()

    assert isinstance(error, PLIPError)
    assert error.message == "PLIP is not installed in the active Python environment."
    assert "_plip_not_installed()" in inspect.getsource(plip_runner.PLIPRunner.analyze)


def test_the_skipped_sites_really_cannot_be_reached_without_their_package():
    """Pin why `_dssp` and `_recenter_on_protein` were left alone, so a change to either is noticed."""

    from dock2md import analysis_figures, trajectory_interactions

    assert list(inspect.signature(analysis_figures._dssp).parameters)[0] == "plt"
    assert list(inspect.signature(trajectory_interactions._recenter_on_protein).parameters)[0] == "u"
