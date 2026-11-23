"""
test_dd238_md_analysis_chain_identity.py

DD-238: the MD analysis instrument must (a) carry the receptor's chain
identity into the per-frame complex it writes for PLIP, and (b) score only
the ligand's own PLIP binding site.

Both were real, measured defects on the UOX campaign's own trajectories:

* a `.gro` topology has no chain field, so every atom in the analysed PDB
  landed in one placeholder chain. Given a complex that is a single chain,
  PLIP does not merely mislabel residues -- it reports **no interaction at
  all** for the ligand. Measured on a real frame: 0 interactions in all 11
  categories as one chain, against 7 with the protein split A/B, on 205
  protein atoms that were within 4.1 A of the ligand either way.
* PLIP returns one binding site per residue it classifies as a ligand, and
  it classifies any residue it does not recognise as a standard amino acid
  as one. A receptor carrying the AMBER histidine tautomer names
  HID/HIE/HIP therefore yields a site per histidine, and their
  protein-protein contacts shared the keyspace with the real ligand's.

These tests are pure-Python -- no GROMACS, no PLIP, no trajectory.
"""

from __future__ import annotations

import collections
from pathlib import Path

import pytest

from dock2md.exceptions import AnalysisError
from dock2md.trajectory_interactions import (
    TrajectoryInteractionAnalyzer,
    _chain_ids_from_counts,
    _ligand_own_sites,
)
from dock2md.trajectory_preparation import PreparedTrajectory, _chain_residue_counts


def _pdb(tmp_path: Path, specs, name: str = "receptor.pdb") -> Path:
    """
    Write a minimal PDB. `specs` is a list of
    `(record, chain, resname, resseq, icode)` -- one CA per residue.

    Column positions follow the PDB spec exactly (chainID at index 21,
    resSeq 22:26, iCode 26), because the parser under test reads them
    positionally.
    """

    lines = []
    for serial, (record, chain, resname, resseq, icode) in enumerate(specs, start=1):
        lines.append(
            f"{record:<6}{serial:>5} {'CA':<4}{'':1}{resname:>3}{'':1}"
            f"{chain}{resseq:>4}{icode}   "
            f"{0.0:>8.3f}{0.0:>8.3f}{0.0:>8.3f}{1.0:>6.2f}{0.0:>6.2f}          C  ",
        )
    path = tmp_path / name
    path.write_text("\n".join(lines) + "\nEND\n", encoding="utf-8")
    return path


# --------------------------------------------------------------------------
# _chain_residue_counts
# --------------------------------------------------------------------------

def test_counts_two_chains_in_order(tmp_path):
    specs = [("ATOM", "A", "SER", 1, " "), ("ATOM", "A", "ALA", 2, " "),
             ("ATOM", "B", "GLY", 1, " "), ("ATOM", "B", "VAL", 2, " "),
             ("ATOM", "B", "THR", 3, " ")]
    assert _chain_residue_counts(_pdb(tmp_path, specs)) == (("A", 2), ("B", 3))


def test_counts_homodimer_with_identical_residue_numbers(tmp_path):
    """The case that motivates ordinal counts: both chains carry 1..2."""

    specs = [("ATOM", "A", "SER", 1, " "), ("ATOM", "A", "ALA", 2, " "),
             ("ATOM", "B", "SER", 1, " "), ("ATOM", "B", "ALA", 2, " ")]
    assert _chain_residue_counts(_pdb(tmp_path, specs)) == (("A", 2), ("B", 2))


def test_counts_single_chain(tmp_path):
    specs = [("ATOM", "A", "SER", 1, " "), ("ATOM", "A", "ALA", 2, " ")]
    assert _chain_residue_counts(_pdb(tmp_path, specs)) == (("A", 2),)


def test_counts_ignores_hetatm(tmp_path):
    """PreparationEngine documents a protein-only receptor; a stray HETATM
    must not shift the counts that get applied to the analysed protein."""

    specs = [("ATOM", "A", "SER", 1, " "), ("ATOM", "A", "ALA", 2, " "),
             ("HETATM", "A", "HOH", 900, " "), ("ATOM", "B", "GLY", 1, " ")]
    assert _chain_residue_counts(_pdb(tmp_path, specs)) == (("A", 2), ("B", 1))


def test_counts_does_not_inflate_on_insertion_codes(tmp_path):
    specs = [("ATOM", "A", "SER", 1, " "), ("ATOM", "A", "SER", 1, "A"),
             ("ATOM", "A", "ALA", 2, " ")]
    assert _chain_residue_counts(_pdb(tmp_path, specs)) == (("A", 3),)


def test_counts_refuses_reentrant_chain_id(tmp_path):
    """A chain ID appearing in two non-contiguous blocks makes a positional
    mapping ambiguous -- refuse rather than guess."""

    specs = [("ATOM", "A", "SER", 1, " "), ("ATOM", "B", "GLY", 1, " "),
             ("ATOM", "A", "ALA", 2, " ")]
    assert _chain_residue_counts(_pdb(tmp_path, specs)) is None


def test_counts_returns_none_without_a_path():
    assert _chain_residue_counts(None) is None


def test_counts_returns_none_for_a_missing_file(tmp_path):
    assert _chain_residue_counts(tmp_path / "nope.pdb") is None


def test_counts_returns_none_for_a_file_with_no_atom_records(tmp_path):
    path = tmp_path / "empty.pdb"
    path.write_text("REMARK nothing here\nEND\n", encoding="utf-8")
    assert _chain_residue_counts(path) is None


# --------------------------------------------------------------------------
# _chain_ids_from_counts
# --------------------------------------------------------------------------

def _universe(tmp_path, specs):
    import MDAnalysis as mda
    return mda.Universe(str(_pdb(tmp_path, specs)))


def test_chain_ids_assigns_protein_and_leaves_the_ligand_blank(tmp_path):
    specs = [("ATOM", "A", "SER", 1, " "), ("ATOM", "A", "ALA", 2, " "),
             ("ATOM", "B", "GLY", 1, " "),
             ("HETATM", "A", "MOL", 900, " ")]
    u = _universe(tmp_path, specs)
    ids = _chain_ids_from_counts(u, "protein", (("A", 2), ("B", 1)))
    assert ids is not None
    assert len(ids) == len(u.atoms)
    assert ids[:3] == ["A", "A", "B"]
    # the ligand is never handed a protein's chain
    assert ids[3] == ""


def test_chain_ids_refuses_when_the_composition_does_not_match(tmp_path):
    specs = [("ATOM", "A", "SER", 1, " "), ("ATOM", "A", "ALA", 2, " ")]
    u = _universe(tmp_path, specs)
    assert _chain_ids_from_counts(u, "protein", (("A", 5),)) is None


# --------------------------------------------------------------------------
# _ligand_own_sites
# --------------------------------------------------------------------------

def test_ligand_sites_keeps_only_the_ligand_residue_name():
    sets = {
        "HIE:A:19": object(),
        "HID:A:256": object(),
        "HIP:B:95": object(),
        "MOL:X:296": object(),
    }
    kept = _ligand_own_sites(sets, "MOL")
    assert sorted(kept) == ["MOL:X:296"]


def test_ligand_sites_matches_on_resname_not_chain():
    """PLIP names a blank chain `Z` (observed on a real frame) while the same
    ligand on an explicit chain appears as that chain -- so the chain field
    is not usable as the match key."""

    for key in ("MOL:Z:296", "MOL:X:296", "MOL:A:296", "MOL:L:296"):
        assert sorted(_ligand_own_sites({key: object()}, "MOL")) == [key]


def test_ligand_sites_passes_through_for_an_apo_trajectory():
    sets = {"HIE:A:19": object()}
    assert _ligand_own_sites(sets, None) is sets


def test_ligand_sites_empty_when_the_ligand_has_no_site():
    assert _ligand_own_sites({"HIE:A:19": object()}, "MOL") == {}


# --------------------------------------------------------------------------
# backward compatibility of the new dataclass field
# --------------------------------------------------------------------------

def test_chain_residue_counts_defaults_to_none_and_is_positional_safe(tmp_path):
    t = PreparedTrajectory(Path("a.gro"), Path("b.xtc"), None, "protein", None, 10)
    assert t.chain_residue_counts is None


def test_chain_residue_counts_accepts_an_explicit_value():
    t = PreparedTrajectory(
        Path("a.gro"), Path("b.xtc"), "MOL", "protein", "resname MOL", 10,
        chain_residue_counts=(("A", 295), ("B", 295)),
    )
    assert t.chain_residue_counts == (("A", 295), ("B", 295))


# --------------------------------------------------------------------------
# The analyzer itself: the APPLICATION of chain IDs, the site filter as
# wired, and the guard.
#
# These exist because the application line is exactly where a real bug was
# found during verification -- `u.atoms.chainIDs = ids` raises "Cannot set
# arbitrary attributes to a Group" on a Universe whose `.gro` source carried
# no chain field, which is every real trajectory this analyzer reads. The
# pure-function tests above do not touch that line.
# --------------------------------------------------------------------------

def _synthetic_complex_gro(tmp_path: Path) -> Path:
    """
    A minimal real `.gro` written by MDAnalysis: three protein residues
    (two in one chain, one in the other) plus a `MOL` ligand, one atom
    each. `.gro` is both a topology and a coordinate format, so the same
    path serves as structure and trajectory -- one frame, no GROMACS.
    """

    import MDAnalysis as mda
    import numpy as np

    u = mda.Universe.empty(4, n_residues=4, atom_resindex=[0, 1, 2, 3], trajectory=True)
    u.add_TopologyAttr("resnames", ["ALA", "GLY", "SER", "MOL"])
    u.add_TopologyAttr("names", ["CA", "CA", "CA", "C1"])
    u.add_TopologyAttr("resids", [1, 2, 1, 10])
    u.add_TopologyAttr("masses", [12.0, 12.0, 12.0, 12.0])
    u.atoms.positions = np.array(
        [[1.0, 1.0, 1.0], [2.0, 1.0, 1.0], [3.0, 1.0, 1.0], [1.5, 1.5, 1.0]],
        dtype=np.float32,
    )
    u.dimensions = np.array([10.0, 10.0, 10.0, 90.0, 90.0, 90.0], dtype=np.float32)
    path = tmp_path / "complex.gro"
    u.atoms.write(str(path))
    return path


def _prepared(gro: Path, counts) -> PreparedTrajectory:
    return PreparedTrajectory(
        structure_path=gro, trajectory_path=gro,
        ligand_residue_name="MOL", protein_selection="protein",
        ligand_selection="resname MOL", n_atoms=4,
        chain_residue_counts=counts,
    )


def _drive(tmp_path, monkeypatch, counts, sites):
    """Run the analyzer with PLIP and the normaliser faked out."""

    import dock2md.trajectory_interactions as ti

    gro = _synthetic_complex_gro(tmp_path)
    seen: dict = {}

    class _FakeRunner:
        def __init__(self, work_dir):
            self.work_dir = work_dir

        def analyze(self, pdb_path):
            return dict(sites)

    def _fake_normalize(interaction_sets, **kwargs):
        seen["sites"] = dict(interaction_sets)
        return ()

    monkeypatch.setattr(ti, "PLIPRunner", _FakeRunner)
    monkeypatch.setattr(ti, "normalize_interactions", _fake_normalize)

    workspace = tmp_path / "out"
    ti.TrajectoryInteractionAnalyzer().run(
        _prepared(gro, counts), workspace,
        identifier="dd238-test", chemistry_basis="heavy_atom",
    )
    pdb = workspace / "frame_0" / "complex.pdb"
    chains = collections.Counter(
        line[21] for line in pdb.read_text().splitlines()
        if line.startswith(("ATOM", "HETATM"))
    )
    return chains, seen


def test_run_writes_the_receptor_chains_and_leaves_the_ligand_unassigned(tmp_path, monkeypatch):
    chains, seen = _drive(
        tmp_path, monkeypatch, (("A", 2), ("B", 1)),
        {"HIE:X:1": "foreign", "MOL:X:10": "ligand"},
    )
    # the two protein chains reach the file PLIP is given
    assert chains["A"] == 2
    assert chains["B"] == 1
    # ...and the ligand is NOT handed a protein's chain (MDAnalysis writes
    # its own placeholder for an empty chain ID)
    assert chains.get("A", 0) + chains.get("B", 0) == 3
    # only the ligand's own site reaches the normaliser
    assert sorted(seen["sites"]) == ["MOL:X:10"]


def test_run_leaves_chains_unassigned_when_the_composition_is_unknown(tmp_path, monkeypatch):
    """The `None` path, asserted at the application level: no chain ID is
    written anywhere, so the file PLIP sees is the pre-change one."""

    chains, seen = _drive(
        tmp_path, monkeypatch, None,
        {"HIE:X:1": "foreign", "MOL:X:10": "ligand"},
    )
    assert "A" not in chains
    assert "B" not in chains
    # the site filter is independent of chain identity
    assert sorted(seen["sites"]) == ["MOL:X:10"]


def test_run_refuses_when_plip_reports_sites_but_none_is_the_ligands(tmp_path, monkeypatch):
    """A silent empty result here is indistinguishable from "the ligand
    formed no interactions" -- it must be loud."""

    with pytest.raises(AnalysisError, match="Refusing to score"):
        _drive(tmp_path, monkeypatch, (("A", 2), ("B", 1)), {"HIE:X:1": "foreign"})


def test_run_does_not_refuse_when_plip_reports_no_sites_at_all(tmp_path, monkeypatch):
    """No sites is a real, legitimate outcome (nothing detected); only
    "sites exist but none is the ligand's" is the anomaly."""

    chains, seen = _drive(tmp_path, monkeypatch, (("A", 2), ("B", 1)), {})
    assert seen["sites"] == {}
