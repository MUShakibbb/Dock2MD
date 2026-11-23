"""DD-437: the passes after the clustering pass must describe the clustered file's own atoms.

The clustering pass writes only the analysed group. A `trjconv` run on that file needs a `-s` and a
selection that count the same atoms. They used to be the full system's run input and index, which
agree only when the group is the first N atoms of the system. A preserved metal ion sits between the
protein and the ligand (`Protein`, `Ion`, `ligand`, solvent), so for any complex with a metal the
ligand's numbers ran past the end of the file and `trjconv` aborted, after a complete simulation:

    Index[4622] 4625 is larger than the number of atoms in the trajectory file (4624).

Measured on real trajectories (EV-BENCH-274): VAL-011 and VAL-005 fail; VAL-002, which has no ion,
passed because its group happens to be a prefix of the system.

The DD-223 tests next to this file use an apo-shaped system "on purpose" and so never run the complex
branch where this lives. These tests do, and they pin the property, not a command order: every
`trjconv` pass after the clustering pass must read a run input and index that describe the clustered
file. They run against a fake `run_gmx_command` and need no GROMACS.
"""
from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

from dock2md import trajectory_preparation as tp


class _Gmx:
    """Records every call, with the text fed to its prompts, and runs nothing."""

    def __init__(self):
        self.calls: list[tuple[list[str], str]] = []

    def __call__(self, gmx, args, *, cwd, timeout, input_text=""):
        self.calls.append((list(args), input_text))
        if args and args[0] == "trjconv" and "-dump" in args:
            Path(args[args.index("-o") + 1]).write_text("fake\n 4624\n")
        return ""

    def by(self, tool):
        return [(a, i) for a, i in self.calls if a and a[0] == tool]

    def trjconv_with(self, pbc):
        return [(a, i) for a, i in self.by("trjconv") if a[a.index("-pbc") + 1] == pbc]


def _sim(tmp_path):
    sim_dir = tmp_path / "sim"
    sim_dir.mkdir()
    (sim_dir / "production.tpr").write_bytes(b"")
    (sim_dir / "production.gro").write_bytes(b"")
    import MDAnalysis as mda

    universe = mda.Universe.empty(1, trajectory=True)
    universe.dimensions = [30.0, 30.0, 30.0, 90.0, 90.0, 90.0]
    with mda.Writer(str(sim_dir / "production.xtc"), 1) as writer:
        writer.write(universe.atoms)
        writer.write(universe.atoms)  # DD-356: at least two frames before any gmx call
    return sim_dir


def _patch(monkeypatch, groups_calls):
    gmx = _Gmx()
    monkeypatch.setattr(tp, "run_gmx_command", gmx)
    monkeypatch.setattr(tp, "resolve_binary", lambda *a, **k: "gmx")
    monkeypatch.setattr(tp, "extract_ligand_residue_name", lambda *a, **k: "MOL")
    answers = iter(groups_calls)
    monkeypatch.setattr(tp, "list_ndx_groups", lambda *a, **k: next(answers))
    return gmx


def _complex(monkeypatch, tmp_path):
    base = {"System": 0, "Protein": 1, "MOL": 13}
    merged = {**base, "Protein_MOL": 20}
    gmx = _patch(monkeypatch, [base, merged])
    sim_dir = _sim(tmp_path)
    prepared = SimpleNamespace(
        has_ligand=True,
        provenance=SimpleNamespace(ligand_topology=SimpleNamespace(itp_path=Path("lig.itp"))),
    )
    run = SimpleNamespace(
        stage_status={"production": "completed"},
        authoritative_state=SimpleNamespace(coordinate_path=sim_dir / "production.gro"),
    )
    tp.prepare_trajectory(prepared, run, tmp_path / "work", gmx_bin="gmx")
    return gmx, sim_dir


def test_complex_passes_after_clustering_use_a_run_input_cut_to_the_group(monkeypatch, tmp_path):
    gmx, sim_dir = _complex(monkeypatch, tmp_path)
    work = tmp_path / "work"
    full_tpr = str(sim_dir / "production.tpr")

    cut = gmx.by("convert-tpr")
    assert len(cut) == 1, "expected exactly one convert-tpr call, cutting the run input to the analysed group"
    args, stdin = cut[0]
    assert args[args.index("-s") + 1] == full_tpr
    assert args[args.index("-n") + 1] == str(work / "complex.ndx")
    assert stdin == "20\n", "convert-tpr must keep the merged protein+ligand group (the centering group)"

    # the clustering pass still reads the FULL system, with the index that matches it
    (cluster, cluster_in), = gmx.trjconv_with("cluster")
    assert cluster[cluster.index("-s") + 1] == full_tpr
    assert cluster[cluster.index("-n") + 1] == str(work / "complex.ndx")
    assert cluster_in == "20\n20\n"

    # every later pass reads the clustered file, so -s must describe exactly its atoms
    later = gmx.trjconv_with("mol")
    assert len(later) == 2, "expected one pass for whole.xtc and one for whole.gro"
    for args, stdin in later:
        assert args[args.index("-f") + 1] == str(work / "clustered.xtc")
        assert args[args.index("-s") + 1] == str(work / "complex.tpr"), (
            "a pass over the clustered file must use the run input cut to its atoms; the full-system "
            "production.tpr numbers atoms the clustered file does not contain (DD-437)"
        )
        assert "-n" not in args, (
            "the full-system index counts atoms the clustered file lacks; with a cut run input the "
            "group is simply System (DD-437)"
        )
        assert stdin == "0\n0\n"


def test_run_input_is_cut_before_it_is_used(monkeypatch, tmp_path):
    gmx, _ = _complex(monkeypatch, tmp_path)
    order = [a[0] + (":" + a[a.index("-pbc") + 1] if a[0] == "trjconv" else "") for a, _ in gmx.calls]
    assert order.index("convert-tpr") < order.index("trjconv:mol")


def test_apo_path_is_unchanged(monkeypatch, tmp_path):
    """Protein is the first molecule of every topology, so the full run input still matches there."""
    gmx = _patch(monkeypatch, [{"System": 0, "Protein": 1}])
    sim_dir = _sim(tmp_path)
    prepared = SimpleNamespace(
        has_ligand=False,
        provenance=SimpleNamespace(ligand_topology=SimpleNamespace(itp_path=None)),
    )
    run = SimpleNamespace(
        stage_status={"production": "completed"},
        authoritative_state=SimpleNamespace(coordinate_path=sim_dir / "production.gro"),
    )
    tp.prepare_trajectory(prepared, run, tmp_path / "work", gmx_bin="gmx")

    assert not gmx.by("convert-tpr")
    for args, stdin in gmx.trjconv_with("mol"):
        assert args[args.index("-s") + 1] == str(sim_dir / "production.tpr")
        assert "-n" not in args
        assert stdin == "1\n1\n"


def test_water_path_clustering_pass_writes_every_atom(monkeypatch, tmp_path):
    """The later water passes use the full-system run input and index, so the file they read must hold every atom."""
    base = {"System": 0, "Protein": 1, "MOL": 13, "SOL": 16}
    merged = {**base, "Protein_MOL": 21, "Protein_MOL_SOL": 22}
    gmx = _patch(monkeypatch, [base, merged])
    tpr = tmp_path / "production.tpr"
    tpr.write_bytes(b"")
    tp.prepare_water_trajectory(
        tpr, tmp_path / "production.xtc", tmp_path / "work", ligand_residue_name="MOL", gmx_bin="gmx",
    )

    (cluster, cluster_in), = gmx.trjconv_with("cluster")
    assert cluster_in == "21\n0\n", (
        "clustering targets the solute (21) and must write the whole system (0): the passes after it "
        "read full-system numbers, which only agree with a file that holds every atom (DD-437)"
    )
    for args, stdin in gmx.trjconv_with("mol"):
        assert args[args.index("-s") + 1] == str(tpr)
        assert args[args.index("-n") + 1] == str(tmp_path / "work" / "water_complex.ndx")
        assert stdin == "21\n22\n", "the output must still be solute + water, so water_whole.* is unchanged"
