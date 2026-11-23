"""DD-223: the analysed trajectory must be clustered before it is made whole.

`-pbc mol` makes each MOLECULE whole individually and does not place
separate molecules in a common periodic image. The analysed group is
never one molecule -- protein plus ligand, plus one per receptor chain --
so a group that diffuses across a box face is reassembled piecewise in
different images and handed to the analyzers spatially torn apart, with
no error and no warning.

Measured on a real 25 ns UOX trajectory before the fix: 148 of 2501
frames had a backbone extent LARGER than the periodic box, which is
impossible for one connected object, and backbone RMSD in those frames
read 1.55 nm against 0.29 nm either side.

These tests pin the command SEQUENCE rather than re-measuring geometry,
because that is what a future refactor would silently revert. They run
against a fake `run_gmx_command`, so they need no GROMACS and are not
`slow`; the geometric validation lives in the DD-223 record and in the
real-GROMACS integration tier.
"""
from __future__ import annotations

import pytest

from dock2md import trajectory_preparation as tp


def _cmds(monkeypatch) -> list[list[str]]:
    """Capture every gmx argv the module issues, running none of them."""
    seen: list[list[str]] = []

    def fake(gmx, args, *, cwd, timeout, input_text=""):
        seen.append(list(args))
        # `make_ndx` group listings and the `.gro` atom-count read are
        # the only outputs the module parses; satisfy both cheaply.
        if args and args[0] == "trjconv" and "-dump" in args:
            out = args[args.index("-o") + 1]
            from pathlib import Path
            Path(out).write_text("fake\n 9383\n")
        return "  0 System : 1 atoms\n  1 Protein : 1 atoms\n"

    monkeypatch.setattr(tp, "run_gmx_command", fake)
    return seen


def _trjconv_calls(seen: list[list[str]]) -> list[list[str]]:
    return [a for a in seen if a and a[0] == "trjconv"]


def test_cluster_pass_precedes_every_pbc_mol_pass(monkeypatch, tmp_path):
    """The ordering IS the fix: clustering after making whole is useless."""
    seen = _cmds(monkeypatch)
    _run_prepare(monkeypatch, tmp_path)

    calls = _trjconv_calls(seen)
    cluster_at = [i for i, a in enumerate(calls)
                  if "-pbc" in a and a[a.index("-pbc") + 1] == "cluster"]
    mol_at = [i for i, a in enumerate(calls)
              if "-pbc" in a and a[a.index("-pbc") + 1] == "mol"]

    assert cluster_at, (
        "no `-pbc cluster` pass was issued; `-pbc mol` alone leaves a "
        "multi-molecule complex split across periodic images (DD-223)"
    )
    assert mol_at, "expected at least one `-pbc mol` pass"
    assert max(cluster_at) < min(mol_at), (
        "`-pbc cluster` must run BEFORE `-pbc mol`; clustering a "
        "trajectory that has already been centred does not repair the "
        "split it was meant to prevent"
    )


def test_whole_passes_read_the_clustered_trajectory(monkeypatch, tmp_path):
    """Reading the raw .xtc again would discard the clustering entirely."""
    seen = _cmds(monkeypatch)
    _run_prepare(monkeypatch, tmp_path)

    calls = _trjconv_calls(seen)
    for a in calls:
        if "-pbc" in a and a[a.index("-pbc") + 1] == "mol":
            src = a[a.index("-f") + 1]
            assert src.endswith("clustered.xtc"), (
                f"the `-pbc mol` pass reads {src!r}; it must consume the "
                "clustered trajectory, or the cluster pass is a no-op"
            )


def test_structure_and_trajectory_come_from_the_same_source(monkeypatch, tmp_path):
    """A reference structure imaged differently from its frames misfits."""
    seen = _cmds(monkeypatch)
    _run_prepare(monkeypatch, tmp_path)

    calls = _trjconv_calls(seen)
    mol_sources = {a[a.index("-f") + 1] for a in calls
                   if "-pbc" in a and a[a.index("-pbc") + 1] == "mol"}
    assert len(mol_sources) == 1, (
        f"the .gro reference and the .xtc frames were produced from "
        f"different sources {mol_sources}; they must agree about which "
        "periodic image the complex occupies"
    )


def test_compact_unit_cell_requested(monkeypatch, tmp_path):
    seen = _cmds(monkeypatch)
    _run_prepare(monkeypatch, tmp_path)

    for a in _trjconv_calls(seen):
        if "-pbc" in a and a[a.index("-pbc") + 1] == "mol":
            assert "-ur" in a and a[a.index("-ur") + 1] == "compact", (
                "`-ur compact` keeps the centred unit cell compact; "
                "without it the centred output can re-spread the complex"
            )


# --------------------------------------------------------------------
# The harness below is deliberately thin: these tests assert on the argv
# sequence, so the surrounding objects only need to be shaped correctly.

def _run_prepare(monkeypatch, tmp_path):
    pytest.importorskip("dock2md.trajectory_preparation")
    from types import SimpleNamespace

    sim_dir = tmp_path / "sim"
    sim_dir.mkdir()
    (sim_dir / "production.tpr").write_bytes(b"")
    # DD-356: the production trajectory must have at least two frames before any gmx call is made.
    import MDAnalysis as mda
    universe = mda.Universe.empty(1, trajectory=True)
    universe.dimensions = [30.0, 30.0, 30.0, 90.0, 90.0, 90.0]
    with mda.Writer(str(sim_dir / "production.xtc"), 1) as writer:
        writer.write(universe.atoms)
        writer.write(universe.atoms)
    (sim_dir / "production.gro").write_bytes(b"")

    monkeypatch.setattr(tp, "resolve_binary", lambda *a, **k: "gmx")
    monkeypatch.setattr(tp, "list_ndx_groups",
                        lambda *a, **k: {"System": 0, "Protein": 1})
    monkeypatch.setattr(tp, "extract_ligand_residue_name", lambda *a, **k: "MOL")

    # Apo shape on purpose: it is the SIMPLEST group the module builds,
    # so a cluster pass proven here is proven for the complex path too,
    # which only adds molecules and therefore only adds exposure.
    prepared_system = SimpleNamespace(
        has_ligand=False,
        provenance=SimpleNamespace(ligand_topology=SimpleNamespace(itp_path=None)),
    )
    simulation_run = SimpleNamespace(
        stage_status={"production": "completed"},
        authoritative_state=SimpleNamespace(
            coordinate_path=sim_dir / "production.gro",
        ),
    )

    tp.prepare_trajectory(prepared_system, simulation_run,
                          tmp_path / "work", gmx_bin="gmx")
