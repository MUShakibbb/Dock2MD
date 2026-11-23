"""DD-224: water-site occupancy, residence and displacement.

The load-bearing test here is `test_site_stays_occupied_when_reference_water_leaves`.
A structured water is a property of a SITE, not of a molecule; bulk water
exchanges freely, and a site can remain continuously occupied while the
particular molecule in it is replaced. If `reference_water` were allowed
to define the site, "site occupancy" would silently collapse into "is
resid N still present?" and every ordinary exchange would be reported as
the site emptying.

The rest pin the preparation path: solvent must actually be retained, and
DD-223's PBC correction must be inherited rather than reimplemented.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from dock2md import trajectory_preparation as tp
from dock2md.exceptions import AnalysisError

np = pytest.importorskip("numpy")
mda = pytest.importorskip("MDAnalysis")

from dock2md.water_analysis import WaterSiteAnalyzer  # noqa: E402


# ---------------------------------------------------------------- semantics


def _universe_with_exchange(tmp_path):
    """Two waters and one anchor atom, across three frames.

    Frame 0: water A sits in the site (the reference).
    Frame 1: water A has left; water B has taken its place.
    Frame 2: neither is in the site.

    So the correct answers differ per frame and per question, which is
    exactly what a conflated implementation cannot express.
    """
    n = 3  # anchor CA, water A oxygen, water B oxygen
    u = mda.Universe.empty(
        n, n_residues=3, atom_resindex=[0, 1, 2], residue_segindex=[0, 0, 0],
        trajectory=True,
    )
    u.add_TopologyAttr("name", ["CA", "OW", "OW"])
    u.add_TopologyAttr("type", ["C", "O", "O"])
    u.add_TopologyAttr("resname", ["ALA", "SOL", "SOL"])
    u.add_TopologyAttr("resid", [1, 900, 901])
    u.add_TopologyAttr("segid", ["A"])

    frames = [
        # anchor,        water 900,        water 901
        [[0, 0, 0], [2.0, 0, 0], [30.0, 0, 0]],   # ref in site
        [[0, 0, 0], [30.0, 0, 0], [2.0, 0, 0]],   # exchanged
        [[0, 0, 0], [30.0, 0, 0], [30.0, 0, 0]],  # site empty
    ]
    from MDAnalysis.coordinates.memory import MemoryReader
    u.load_new(np.array(frames, dtype=np.float32), format=MemoryReader)
    return u


def test_site_stays_occupied_when_reference_water_leaves(monkeypatch, tmp_path):
    u = _universe_with_exchange(tmp_path)
    monkeypatch.setattr(mda, "Universe", lambda *a, **k: u)

    s = WaterSiteAnalyzer().run(
        tmp_path / "x.gro", tmp_path / "x.xtc",
        reference_water_selection="resid 900",
        site_atoms_selection="name CA",
        cutoff_nm=0.35,
    )

    assert s.site_occupied == [True, True, False], (
        "frame 1 has a different water in the site; occupancy must remain "
        "True. Reporting it empty would mean the site was defined by the "
        "reference molecule rather than by the protein (DD-224)."
    )
    assert s.reference_present == [True, False, False], (
        "the reference water leaves after frame 0; that is a separate "
        "question from whether the site is occupied"
    )
    assert s.occupant_resid[0] == 900
    assert s.occupant_resid[1] == 901, "the exchange must be visible by resid"
    assert s.occupant_resid[2] is None


def test_occupancy_and_retention_are_reported_separately(monkeypatch, tmp_path):
    u = _universe_with_exchange(tmp_path)
    monkeypatch.setattr(mda, "Universe", lambda *a, **k: u)
    s = WaterSiteAnalyzer().run(
        tmp_path / "x.gro", tmp_path / "x.xtc",
        reference_water_selection="resid 900",
        site_atoms_selection="name CA",
    )
    assert s.site_occupancy_fraction == pytest.approx(2 / 3)
    assert s.reference_retention_fraction == pytest.approx(1 / 3)
    assert s.site_occupancy_fraction != s.reference_retention_fraction, (
        "if these are ever equal by construction the two questions have "
        "been conflated"
    )
    assert s.distinct_occupants == 2
    assert s.exchange_events == 1


def test_ambiguous_reference_water_is_refused(monkeypatch, tmp_path):
    u = _universe_with_exchange(tmp_path)
    monkeypatch.setattr(mda, "Universe", lambda *a, **k: u)
    with pytest.raises(AnalysisError, match="exactly one water"):
        WaterSiteAnalyzer().run(
            tmp_path / "x.gro", tmp_path / "x.xtc",
            reference_water_selection="resname SOL",   # matches both
            site_atoms_selection="name CA",
        )


def test_solventless_trajectory_is_refused_with_the_reason(monkeypatch, tmp_path):
    u = mda.Universe.empty(1, n_residues=1, atom_resindex=[0],
                           residue_segindex=[0], trajectory=True)
    u.add_TopologyAttr("name", ["CA"])
    u.add_TopologyAttr("resname", ["ALA"])
    u.add_TopologyAttr("resid", [1])
    monkeypatch.setattr(mda, "Universe", lambda *a, **k: u)
    with pytest.raises(AnalysisError, match="strips solvent"):
        WaterSiteAnalyzer().run(
            tmp_path / "x.gro", tmp_path / "x.xtc",
            reference_water_selection="resid 900",
            site_atoms_selection="name CA",
        )


# ------------------------------------------------------- preparation path


def _capture(monkeypatch):
    seen: list[list[str]] = []
    stdin: list[str] = []

    def fake(gmx, args, *, cwd, timeout, input_text=""):
        seen.append(list(args))
        stdin.append(input_text)
        if args and args[0] == "trjconv" and "-dump" in args:
            from pathlib import Path
            Path(args[args.index("-o") + 1]).write_text("fake\n 40000\n")
        return ("  0 System : 1 atoms\n  1 Protein : 1 atoms\n"
                "  2 SOL : 1 atoms\n  3 MOL : 1 atoms\n")

    monkeypatch.setattr(tp, "run_gmx_command", fake)
    monkeypatch.setattr(tp, "resolve_binary", lambda *a, **k: "gmx")
    monkeypatch.setattr(tp, "list_ndx_groups",
                        lambda *a, **k: {"System": 0, "Protein": 1,
                                         "SOL": 2, "MOL": 3})
    return seen, stdin


def test_water_path_inherits_dd223_cluster_before_mol(monkeypatch, tmp_path):
    seen, _ = _capture(monkeypatch)
    tp.prepare_water_trajectory(tmp_path / "p.tpr", tmp_path / "p.xtc",
                                tmp_path / "w", gmx_bin="gmx")
    calls = [a for a in seen if a and a[0] == "trjconv"]
    cluster = [i for i, a in enumerate(calls)
               if "-pbc" in a and a[a.index("-pbc") + 1] == "cluster"]
    mol = [i for i, a in enumerate(calls)
           if "-pbc" in a and a[a.index("-pbc") + 1] == "mol"]
    assert cluster and mol and max(cluster) < min(mol), (
        "the water path must inherit DD-223's cluster-then-whole order, "
        "not reimplement PBC handling independently"
    )


def test_cluster_group_differs_from_output_group(monkeypatch, tmp_path):
    """Clustering bulk water is expensive and meaningless; the solute is
    what must be made contiguous."""
    seen, stdin = _capture(monkeypatch)
    tp.prepare_water_trajectory(tmp_path / "p.tpr", tmp_path / "p.xtc",
                                tmp_path / "w", gmx_bin="gmx")
    for args, text in zip(seen, stdin):
        if args and args[0] == "trjconv" and "-pbc" in args:
            groups = text.split()
            assert len(groups) == 2 and groups[0] != groups[1], (
                f"cluster and output groups must differ, got {groups!r}"
            )


def test_system_without_solvent_is_refused(monkeypatch, tmp_path):
    seen, _ = _capture(monkeypatch)
    monkeypatch.setattr(tp, "list_ndx_groups",
                        lambda *a, **k: {"System": 0, "Protein": 1})
    with pytest.raises(AnalysisError, match="no solvent to analyse"):
        tp.prepare_water_trajectory(tmp_path / "p.tpr", tmp_path / "p.xtc",
                                    tmp_path / "w", gmx_bin="gmx")


def test_solute_only_path_is_untouched_by_dd224(monkeypatch, tmp_path):
    """No water capability requested => the existing path must not change."""
    import inspect
    src = inspect.getsource(tp.prepare_trajectory)
    assert "water" not in src.lower(), (
        "prepare_trajectory must remain solvent-stripping and unaware of "
        "the water path; DD-224 is opt-in and must cost nothing by default"
    )


# ------------------------------------------------- capability integration


def test_water_site_is_opt_in_never_a_default():
    from dock2md.analysis_engine import DEFAULT_CAPABILITIES, _OPT_IN_CAPABILITIES
    assert "water_site" in _OPT_IN_CAPABILITIES
    assert "water_site" not in DEFAULT_CAPABILITIES, (
        "a default water_site would build a second, solvent-retaining "
        "trajectory for every run that never asked for one"
    )


def test_water_site_without_a_reference_is_refused_at_config_read_time():
    """Not after the simulation -- the whole point is failing in a second."""
    from dock2md.md_workflow_config import MDWorkflowConfigError
    import inspect
    import dock2md.md_workflow_config as cfg
    src = inspect.getsource(cfg)
    assert "analysis.water_site.reference" in src, (
        "the load-time refusal message must name the missing key"
    )
    assert issubclass(MDWorkflowConfigError, Exception)


def test_engine_refuses_water_site_without_reference(monkeypatch, tmp_path):
    """Second, independent guard at the engine, mirroring the DD-204 style
    of not relying on config validation as the only check."""
    from dock2md.analysis_engine import AnalysisEngine
    from dock2md.exceptions import AnalysisError
    import inspect
    src = inspect.getsource(AnalysisEngine.run)
    assert "water_site_reference" in src and "guessing one would invent" in src, (
        "the engine must refuse a water_site capability with no reference "
        "rather than inventing a site"
    )


def test_config_without_water_site_leaves_the_solute_path_untouched():
    """No capability requested => no water trajectory, no changed behaviour."""
    import inspect
    from dock2md import analysis_engine as ae
    src = inspect.getsource(ae.AnalysisEngine.run)
    # the water trajectory must be built ONLY inside the capability branch
    idx_branch = src.index('if "water_site" in capabilities:')
    idx_prep = src.index("prepare_water_trajectory(")
    assert idx_prep > idx_branch, (
        "prepare_water_trajectory is reachable outside the capability "
        "branch; a run that did not ask for water analysis would pay for it"
    )


# ------------------------------------------------- engine path derivation


def test_engine_locates_production_inputs_from_the_run_not_by_path_arithmetic(
    monkeypatch, tmp_path,
):
    """The water branch must find `production.tpr`/`.xtc` where the
    simulation actually wrote them.

    This is a BEHAVIOURAL test on purpose. The original wiring derived
    those paths by walking up two directories from the prepared
    trajectory's workspace, which resolved to `<run>/analysis/sim/...`
    while the simulation writes `<run>/sim/...`. Every source-text
    assertion in this file passed against that bug, because the text it
    asserted on was present and correct -- only the arithmetic was wrong.
    """
    from dock2md import analysis_engine as ae

    run_dir = tmp_path / "replica_01"
    sim_dir = run_dir / "sim"          # md_run_orchestrator writes here
    analysis_ws = run_dir / "analysis"  # ...and analyses here
    sim_dir.mkdir(parents=True)

    captured = {}

    class _State:
        coordinate_path = sim_dir / "production.gro"

    class _Run:
        authoritative_state = _State()
        stage_status = {"production": "completed"}

    class _Prepared:
        structure_path = analysis_ws / "trajectory" / "whole.gro"
        trajectory_path = analysis_ws / "trajectory" / "whole.xtc"
        ligand_residue_name = "LIG"
        ligand_selection = "resname LIG"
        protein_selection = "protein"
        n_atoms = 10

    def fake_prepare_trajectory(*a, **k):
        return _Prepared()

    def fake_prepare_water_trajectory(*, tpr_path, xtc_path, workspace, **k):
        captured["tpr"] = Path(tpr_path)
        captured["xtc"] = Path(xtc_path)
        raise _Stop()

    class _Stop(Exception):
        pass

    monkeypatch.setattr(ae, "prepare_trajectory", fake_prepare_trajectory)
    monkeypatch.setattr(ae, "prepare_water_trajectory", fake_prepare_water_trajectory)

    with pytest.raises(_Stop):
        ae.AnalysisEngine().run(
            object(), _Run(), analysis_ws,
            identifier="uox",
            capabilities=frozenset({"water_site"}),
            water_site_reference="resname SOL and resid 900",
        )

    assert captured["tpr"] == sim_dir / "production.tpr", (
        f"water_site looked for the production .tpr at {captured['tpr']}, "
        f"but the simulation wrote it to {sim_dir / 'production.tpr'}. "
        "Locate it from simulation_run.authoritative_state, the way "
        "prepare_trajectory does -- not by walking up from the analysis "
        "workspace, whose depth is the caller's choice."
    )
    assert captured["xtc"] == sim_dir / "production.xtc"


# ------------------------------------------------- engine result return


def _keywords_of_engine_return():
    """Keyword names of the `AnalysisResult(...)` call `AnalysisEngine.run` returns.

    Read from the syntax tree, not by substring: `"rmsd=" in source` is also
    true of `ligand_rmsd=`, so a text search cannot see `rmsd` being dropped.
    """
    import ast
    import inspect
    import textwrap
    from dock2md import analysis_engine as ae

    tree = ast.parse(textwrap.dedent(inspect.getsource(ae.AnalysisEngine.run)))
    calls = [
        node.value for node in ast.walk(tree)
        if isinstance(node, ast.Return)
        and isinstance(node.value, ast.Call)
        and getattr(node.value.func, "id", None) == "AnalysisResult"
    ]
    assert len(calls) == 1, (
        f"expected exactly one `return AnalysisResult(...)` in "
        f"AnalysisEngine.run, found {len(calls)}"
    )
    return {kw.arg for kw in calls[0].keywords}


def test_engine_run_returns_water_site():
    """AnalysisEngine.run must pass water_site to AnalysisResult.

    WaterSiteAnalyzer computes the series and write_water_site_csv writes it to
    disk, but AnalysisResult dropped the in-memory object (DD-344).
    """
    assert "water_site" in _keywords_of_engine_return(), (
        "AnalysisEngine.run must pass water_site to AnalysisResult"
    )


def test_all_analysis_result_fields_returned_by_engine():
    """Every AnalysisResult field must be passed by AnalysisEngine.run.

    Guards against silently computing or defining a capability result and
    dropping it from the returned AnalysisResult object (DD-344).
    """
    import dataclasses
    from dock2md import analysis_engine as ae

    declared = {f.name for f in dataclasses.fields(ae.AnalysisResult)}
    missing = sorted(declared - _keywords_of_engine_return())
    assert not missing, (
        f"Fields declared on AnalysisResult missing from AnalysisEngine.run "
        f"return statement: {missing}"
    )


