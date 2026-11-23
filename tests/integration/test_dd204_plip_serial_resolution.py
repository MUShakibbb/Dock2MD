"""
DD-204 qualification: PLIP's `*_orig_idx` values really are PDB serial
numbers of the exact file PLIP was handed.

DD-204 resolves those values to ATOM NAMES so an externally declared,
experimentally supported interaction set can be scored. That resolution
rests entirely on one invariant, documented in `plip_runner.py` but --
until this test -- never measured end to end:

    every PLIP "*_orig_idx"/"*IDX"/"*_IDX_LIST" field is the exact PDB
    serial number from the file PLIP was given.

If that were false -- if the values were OpenBabel-internal or
PLIP-internal indices -- resolution would still "work" in the sense of
producing atom names, but they would be the names of the WRONG atoms, and
every occupancy scored against an expected set would be quietly
meaningless. A unit test with constructed observations cannot catch that,
because it never runs PLIP.

The check that has teeth is residue agreement: PLIP independently reports
which residue an interaction belongs to, so resolving its serials against
the file and comparing the residue we land on is a genuine cross-check of
two independent paths. An off-by-anything indexing scheme lands in a
different residue and fails here.

Uses a real, committed complex and the same MDAnalysis-write ->
PLIPRunner.analyze() path `TrajectoryInteractionAnalyzer` itself uses, so
the file under test is the file production hands PLIP.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.plip_runner import PLIPRunner, normalize_interactions
from dock2md.trajectory_interactions import _pdb_atom_index, _resolve_atom_names


#
# Derived from this file's own location, exactly as tests/conftest.py's
# REPO_ROOT is, so running from a git worktree reads THAT worktree's
# fixture rather than the canonical checkout's.
#
_REPO_ROOT = Path(__file__).resolve().parent.parent.parent


@pytest.fixture(scope="module")
def plip_on_a_real_complex(tmp_path_factory):
    """Run real PLIP once, through the production write-then-analyze path."""

    mda = pytest.importorskip("MDAnalysis")
    pytest.importorskip("plip")

    source = _REPO_ROOT / "examples" / "protein-ligand-basic" / "docked_complex.pdb"
    if not source.is_file():
        pytest.skip(f"fixture complex missing: {source}")

    work = tmp_path_factory.mktemp("dd204_plip")
    universe = mda.Universe(str(source))
    universe.guess_TopologyAttrs(context="default", to_guess=["elements"])
    written = work / "complex.pdb"
    universe.atoms.write(str(written))

    interaction_sets = PLIPRunner(work_dir=work).analyze(written)
    records = tuple(normalize_interactions(
        interaction_sets, identifier="dd204", pose=0,
        chemistry_basis="reference", docking_score=None, ligand_source="fixture",
    ))
    if not records:
        pytest.skip("real PLIP found no interactions in the fixture complex")
    return written, records


def test_plip_serials_resolve_into_the_residue_plip_itself_reports(
    plip_on_a_real_complex,
):
    """The cross-check: two independent paths must name the same residue."""

    written, records = plip_on_a_real_complex
    index = _pdb_atom_index(written)
    assert index, "the file handed to PLIP indexed to nothing"

    mismatches = []
    unresolved = []
    for record in records:
        serials = [
            token.strip()
            for token in (record.protein_atom_ids or "").replace(";", ",").split(",")
            if token.strip()
        ]
        assert serials, f"{record.interaction_type} carried no protein atom ids"

        residues = set()
        for token in serials:
            entry = index.get(int(token))
            if entry is None:
                unresolved.append((record.interaction_type, token))
                continue
            residues.add((entry[1].upper(), entry[2]))

        expected = (record.protein_resname.upper(), record.protein_resnum)
        if expected not in residues:
            mismatches.append((record.interaction_type, expected, sorted(residues)))

    assert not unresolved, (
        "PLIP reported atom ids that are not serials in the file it was given: "
        f"{unresolved[:5]}"
    )
    assert not mismatches, (
        "PLIP's atom ids do not resolve into the residue PLIP itself reports, "
        "so they are not PDB serials of this file and DD-204's atom-name "
        f"resolution would be scoring the wrong atoms: {mismatches[:5]}"
    )


def test_resolved_atom_names_are_real_names_from_the_file(plip_on_a_real_complex):
    """Names must come from the file, not be fabricated or empty."""

    written, records = plip_on_a_real_complex
    index = _pdb_atom_index(written)
    names_in_file = {entry[3].upper() for entry in index.values()}

    resolved_any = False
    for record in records:
        protein_names = _resolve_atom_names(record.protein_atom_ids, index)
        ligand_names = _resolve_atom_names(record.ligand_atom_ids, index)
        assert protein_names <= names_in_file
        assert ligand_names <= names_in_file
        if protein_names and ligand_names:
            resolved_any = True

    assert resolved_any, (
        "no interaction resolved to atom names on BOTH sides -- DD-204 needs "
        "both to score an expected set"
    )


def test_ligand_ids_resolve_to_the_ligand_residue(plip_on_a_real_complex):
    """A protein/ligand mix-up would silently invert every expected match."""

    written, records = plip_on_a_real_complex
    index = _pdb_atom_index(written)

    for record in records:
        for token in (record.ligand_atom_ids or "").replace(";", ",").split(","):
            token = token.strip()
            if not token:
                continue
            entry = index.get(int(token))
            assert entry is not None
            assert entry[1].upper() == record.ligand_resname.upper(), (
                f"ligand atom serial {token} resolves to residue {entry[1]}, "
                f"but the record names ligand {record.ligand_resname}"
            )


def test_a_hydrogen_bond_resolves_to_chemically_plausible_atoms(
    plip_on_a_real_complex,
):
    """
    Beyond bookkeeping: a hydrogen bond must land on atoms that could
    actually form one. Resolving to a carbon on both sides would pass
    every structural check above and still be wrong.
    """

    written, records = plip_on_a_real_complex
    index = _pdb_atom_index(written)

    hbonds = [r for r in records if r.interaction_type == "hydrogen_bond"]
    if not hbonds:
        pytest.skip("fixture complex has no hydrogen bond to check")

    for record in hbonds:
        protein_names = _resolve_atom_names(record.protein_atom_ids, index)
        ligand_names = _resolve_atom_names(record.ligand_atom_ids, index)
        partners = protein_names | ligand_names
        assert any(
            name.startswith(("N", "O", "S")) for name in partners
        ), (
            f"hydrogen bond {record.protein_resname}{record.protein_resnum} "
            f"resolved to {sorted(partners)}, none of which is a plausible "
            "donor/acceptor heavy atom"
        )
