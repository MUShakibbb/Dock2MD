"""
test_ligand_rmsd_capability.py

G5: `ligand_rmsd` is exposed as its own capability rather than as a
free-text selection on `rmsd`, because the two measure different
quantities:

  - superpose and measure on the SAME atoms -> internal conformational
    RMSD of those atoms;
  - superpose on the receptor and measure on the ligand -> pose drift
    within the binding site.

A caller handing a ligand selection to the single-group form would
silently obtain the first while believing they had measured the second.
These tests pin that distinction, the wiring that produces it, and the
refusals that prevent a silent fallback.

Pure Python: `_load_universe` and MDAnalysis's `rms.RMSD` are stubbed, so
the selection and column logic is exercised without a real trajectory.
Real-trajectory behaviour is covered by the integration suite.
"""

from __future__ import annotations

import pytest

import dock2md.analysis_engine as analysis_engine_module
import dock2md.structural_analysis as structural_analysis_module
from dock2md.analysis_engine import (
    AnalysisEngine, DEFAULT_APO_CAPABILITIES, DEFAULT_CAPABILITIES,
)
from dock2md.exceptions import AnalysisError
from dock2md.structural_analysis import RMSDAnalyzer
from dock2md.trajectory_preparation import PreparedTrajectory

LIGAND_SELECTION = "resname MOL"

# Column 2 is the superposed selection's own RMSD; column 3 is the first
# `groupselections` entry. They are given deliberately different values so
# a test can tell which one was read.
_SELECT_COL_A = 4.0     # -> 0.4 nm
_GROUP_COL_A = 9.0      # -> 0.9 nm


class _StubAtomGroup:
    def __init__(self, n):
        self._n = n

    def __bool__(self):
        return self._n > 0

    def __len__(self):
        return self._n


class _StubUniverse:
    """Returns atoms for every selection except those in `empty`."""

    def __init__(self, empty=()):
        self.empty = set(empty)
        self.queried = []

    def select_atoms(self, sel):
        self.queried.append(sel)
        return _StubAtomGroup(0 if sel in self.empty else 10)


class _StubRMSDRun:
    def __init__(self, rows):
        self.results = type("R", (), {"rmsd": rows})()

    def run(self):
        return self


def _install_stubs(monkeypatch, *, empty=()):
    """Stub the universe loader and rms.RMSD; return the recorded calls."""
    calls = {}
    universe = _StubUniverse(empty=empty)
    monkeypatch.setattr(structural_analysis_module, "_load_universe", lambda pt: universe)

    from MDAnalysis.analysis import rms

    def fake_rmsd(u, ref, select=None, groupselections=None, ref_frame=0, **kw):
        calls["select"] = select
        calls["groupselections"] = groupselections
        calls["ref_frame"] = ref_frame
        # frame, time_ps, rmsd(select), rmsd(group1)
        return _StubRMSDRun([[0, 0.0, _SELECT_COL_A, _GROUP_COL_A]])

    monkeypatch.setattr(rms, "RMSD", fake_rmsd)
    calls["universe"] = universe
    return calls


def _complex_trajectory(tmp_path, ligand_selection=LIGAND_SELECTION):
    return PreparedTrajectory(
        structure_path=tmp_path / "whole.gro",
        trajectory_path=tmp_path / "whole.xtc",
        ligand_residue_name="MOL",
        protein_selection="protein",
        ligand_selection=ligand_selection,
        n_atoms=100,
    )


# ======================================================================
# The distinction itself
# ======================================================================


def test_default_rmsd_superposes_and_measures_on_the_same_selection(tmp_path, monkeypatch):
    """Unchanged pre-G5 behaviour: one selection, no group, column 2 read."""

    calls = _install_stubs(monkeypatch)
    series = RMSDAnalyzer().run(_complex_trajectory(tmp_path))

    assert calls["select"] == "protein and backbone"
    assert calls["groupselections"] is None
    assert series.measured_selection is None
    assert series.values_nm == (_SELECT_COL_A / 10.0,)


def test_ligand_rmsd_superposes_on_receptor_and_measures_on_the_ligand(tmp_path, monkeypatch):
    """
    The load-bearing test. The ligand must be the MEASURED group while the
    receptor is the superposition group -- otherwise the number reported
    is the ligand's internal conformational change, not pose drift.
    """

    calls = _install_stubs(monkeypatch)
    series = RMSDAnalyzer().run(
        _complex_trajectory(tmp_path), measured_selection=LIGAND_SELECTION,
    )

    assert calls["select"] == "protein and backbone", "receptor must be the superposition group"
    assert calls["groupselections"] == [LIGAND_SELECTION], "ligand must be the measured group"
    assert series.measured_selection == LIGAND_SELECTION
    # Column 3, not column 2 -- reading the wrong column would silently
    # report the receptor's RMSD under a ligand label.
    assert series.values_nm == (_GROUP_COL_A / 10.0,)


# ======================================================================
# Refusals -- no silent fallback
# ======================================================================


def test_measured_selection_matching_no_atoms_is_refused(tmp_path, monkeypatch):
    """Must raise, never quietly fall back to the single-group default."""

    _install_stubs(monkeypatch, empty={LIGAND_SELECTION})
    with pytest.raises(AnalysisError, match="measured selection"):
        RMSDAnalyzer().run(
            _complex_trajectory(tmp_path), measured_selection=LIGAND_SELECTION,
        )


def test_superposition_selection_matching_no_atoms_is_still_refused(tmp_path, monkeypatch):
    _install_stubs(monkeypatch, empty={"protein and backbone"})
    with pytest.raises(AnalysisError, match="RMSD selection"):
        RMSDAnalyzer().run(
            _complex_trajectory(tmp_path), measured_selection=LIGAND_SELECTION,
        )


# ======================================================================
# Capability wiring
# ======================================================================


def test_ligand_rmsd_is_a_default_capability_and_ligand_required():
    assert "ligand_rmsd" in DEFAULT_CAPABILITIES
    assert "ligand_rmsd" not in DEFAULT_APO_CAPABILITIES, (
        "ligand RMSD is undefined without a ligand and must not survive "
        "into the apo capability set"
    )


def test_capability_wiring_reaches_the_analyzer_with_the_trajectory_ligand_selection(
    tmp_path, monkeypatch,
):
    """
    The selection must come from the PreparedTrajectory, not from user
    configuration, so `ligand_rmsd` and `ligand_com` can never describe
    different atoms.
    """

    trajectory = _complex_trajectory(tmp_path)
    monkeypatch.setattr(
        analysis_engine_module, "prepare_trajectory",
        lambda *a, **k: trajectory,
    )
    seen = {}

    class _Recorder:
        def run(self, prepared_trajectory, **kwargs):
            seen.update(kwargs)
            seen["trajectory"] = prepared_trajectory
            return structural_analysis_module.RMSDSeries(
                selection="protein and backbone", reference_frame=0,
                times_ps=(0.0,), values_nm=(0.1,),
                measured_selection=kwargs.get("measured_selection"),
            )

    monkeypatch.setattr(analysis_engine_module, "RMSDAnalyzer", _Recorder)
    monkeypatch.setattr(analysis_engine_module, "write_rmsd_csv", lambda *a, **k: None)

    result = AnalysisEngine().run(
        prepared_system=object(), simulation_run=object(),
        workspace=tmp_path / "out", identifier="run",
        capabilities=frozenset({"ligand_rmsd"}),
    )

    assert seen.get("measured_selection") == LIGAND_SELECTION
    assert result.ligand_rmsd is not None
    assert result.ligand_rmsd.measured_selection == LIGAND_SELECTION


def test_ligand_rmsd_on_an_apo_trajectory_is_refused(tmp_path, monkeypatch):
    """No ligand -> refuse, rather than silently measuring the receptor."""

    apo = PreparedTrajectory(
        structure_path=tmp_path / "whole.gro",
        trajectory_path=tmp_path / "whole.xtc",
        ligand_residue_name=None,
        protein_selection="protein",
        ligand_selection=None,
        n_atoms=100,
    )
    monkeypatch.setattr(
        analysis_engine_module, "prepare_trajectory", lambda *a, **k: apo,
    )

    with pytest.raises(AnalysisError, match="require[s]? a ligand"):
        AnalysisEngine().run(
            prepared_system=object(), simulation_run=object(),
            workspace=tmp_path / "out", identifier="apo_run",
            capabilities=frozenset({"ligand_rmsd"}),
        )


def test_plain_rmsd_capability_is_unaffected_by_the_addition(tmp_path, monkeypatch):
    """The pre-existing protein/backbone path must be untouched."""

    trajectory = _complex_trajectory(tmp_path)
    monkeypatch.setattr(
        analysis_engine_module, "prepare_trajectory", lambda *a, **k: trajectory,
    )
    seen = {}

    class _Recorder:
        def run(self, prepared_trajectory, **kwargs):
            seen.update(kwargs)
            return structural_analysis_module.RMSDSeries(
                selection="protein and backbone", reference_frame=0,
                times_ps=(0.0,), values_nm=(0.1,), measured_selection=None,
            )

    monkeypatch.setattr(analysis_engine_module, "RMSDAnalyzer", _Recorder)
    monkeypatch.setattr(analysis_engine_module, "write_rmsd_csv", lambda *a, **k: None)

    result = AnalysisEngine().run(
        prepared_system=object(), simulation_run=object(),
        workspace=tmp_path / "out", identifier="run",
        capabilities=frozenset({"rmsd"}),
    )

    assert "measured_selection" not in seen, (
        "the plain `rmsd` capability must not acquire a measured group"
    )
    assert result.rmsd is not None
    assert result.rmsd.measured_selection is None
    assert result.ligand_rmsd is None


# ======================================================================
# Drift guard
# ======================================================================


@pytest.mark.parametrize("template_name", ["md_standard.yaml", "md_charmm.yaml"])
def test_complex_template_capability_list_matches_the_default_set(template_name):
    """
    Both complex templates state that "the list below IS the default".
    G5 added a capability to `DEFAULT_CAPABILITIES` and the templates did
    NOT automatically follow -- the existing template tests kept passing
    because they pin each template's own list, not the correspondence
    between list and default.

    This pins the correspondence, so the next capability added cannot
    silently make that header comment false.
    """

    import re
    from pathlib import Path

    import dock2md

    text = (Path(dock2md.__file__).resolve().parent / "templates" / template_name).read_text()
    block = text.split("capabilities:", 1)[1]
    listed = set()
    for line in block.splitlines()[1:]:
        stripped = line.strip()
        if stripped.startswith("- "):
            listed.add(re.split(r"[\s#]", stripped[2:].strip())[0])
        elif stripped and not stripped.startswith("#"):
            break

    opt_in = analysis_engine_module._OPT_IN_CAPABILITIES
    assert listed == set(DEFAULT_CAPABILITIES) - set(opt_in), (
        f"{template_name}'s capability list has drifted from DEFAULT_CAPABILITIES; "
        f"missing={set(DEFAULT_CAPABILITIES) - set(opt_in) - listed}, "
        f"extra={listed - set(DEFAULT_CAPABILITIES)}"
    )
