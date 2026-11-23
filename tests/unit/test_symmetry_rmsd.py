"""
test_symmetry_rmsd.py

DD-214's measurement, as a package capability.

The tests are ordered by what they establish. Tests 1-2 are the
scientific property -- an automorphic relabelling is the same pose, so
the corrected answer is 0 while the index-paired answer is not. Test 3
is the negative control that makes tests 1-2 mean what they claim.
Tests 4-6 are the refusals: this must never answer a question it cannot
answer. The rest prove the plumbing.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.symmetry_rmsd import (
    SymmetryRMSDError,
    automorphism_count,
    symmetry_corrected_rmsd,
)

pytest.importorskip("spyrmsd")

REPO = Path(__file__).parent.parent.parent

# Real corpus reference ligands. VAL-002's is a tracked validation
# asset; the rest are tracked experiment references.
CORPUS = {
    "JZ4": REPO / "validation/systems/VAL-002_3HTB_JZ4/reference/JZ4_ideal.sdf",
    "STI": REPO / "experiments/VAL-003_1IEP/crystal_STI.sdf",
    "FOL": REPO / "experiments/VAL-004_1RA2/FOL_ideal.sdf",
    "ETS": REPO / "experiments/VAL-005_1CIL/ETS_ideal.sdf",
    "RIT": REPO / "experiments/VAL-006_1HXW/RIT_ideal.sdf",
}


def _load(path: Path):
    for mol in Chem.SDMolSupplier(str(path), removeHs=False):
        if mol is not None:
            return mol
    pytest.skip(f"no readable molecule in {path}")


def _relabelled_by_worst_automorphism(mol):
    """Return a copy of `mol` whose atoms are permuted by the
    automorphism that maximises index-paired displacement.

    This is the same molecule in the same pose -- only the atom
    NUMBERING differs -- so any non-zero RMSD between the two is pure
    labelling artefact.
    """

    heavy = Chem.RemoveAllHs(Chem.Mol(mol))
    autos = heavy.GetSubstructMatches(heavy, uniquify=False,
                                      useChirality=False, maxMatches=100_000)
    conf = heavy.GetConformer()
    positions = [list(conf.GetAtomPosition(i))
                 for i in range(heavy.GetNumAtoms())]

    def spread(perm):
        return sum(
            sum((positions[i][k] - positions[perm[i]][k]) ** 2
                for k in range(3))
            for i in range(len(perm))
        )

    worst = max(autos, key=spread)

    permuted = Chem.RWMol(heavy)
    new_conf = permuted.GetConformer()
    for i, source in enumerate(worst):
        new_conf.SetAtomPosition(i, positions[source])
    return heavy, permuted.GetMol()


# ---------------------------------------------------------------------
# 1-2. The scientific property
# ---------------------------------------------------------------------

@pytest.mark.parametrize("name", ["STI", "FOL", "ETS", "RIT"])
def test_an_automorphic_relabelling_has_zero_corrected_rmsd(name):
    """A molecule compared with itself under one of its own
    automorphisms is the same pose. The only correct answer is 0."""

    mol = _load(CORPUS[name])
    reference, relabelled = _relabelled_by_worst_automorphism(mol)

    result = symmetry_corrected_rmsd(reference, relabelled)

    assert result.rmsd == pytest.approx(0.0, abs=1e-6)


@pytest.mark.parametrize("name", ["STI", "FOL", "ETS", "RIT"])
def test_the_index_paired_value_is_not_zero_for_the_same_comparison(name):
    """DD-214's finding, as a test: the uncorrected number reports real
    displacement where there is none. If this ever starts passing at
    0.0, either the corpus file changed or RDKit's automorphism
    enumeration did -- and DD-214's measurements need re-deriving."""

    mol = _load(CORPUS[name])
    reference, relabelled = _relabelled_by_worst_automorphism(mol)

    result = symmetry_corrected_rmsd(reference, relabelled)

    assert result.index_paired_rmsd > 0.5, (
        "expected a substantial pure-labelling artefact; DD-214 measured "
        "0.854-1.190 A across these four ligands"
    )
    assert result.symmetry_correction > 0.5
    assert result.is_symmetric


# ---------------------------------------------------------------------
# 3. The negative control
# ---------------------------------------------------------------------

def test_a_ligand_with_no_symmetry_shows_no_correction():
    """JZ4 has a trivial automorphism group, so there is no relabelling
    to apply and the two numbers must coincide. Without this, the tests
    above would equally pass if something unrelated to symmetry were
    producing the difference."""

    mol = _load(CORPUS["JZ4"])

    assert automorphism_count(mol) == 1

    reference, relabelled = _relabelled_by_worst_automorphism(mol)
    result = symmetry_corrected_rmsd(reference, relabelled)

    assert result.index_paired_rmsd == pytest.approx(0.0, abs=1e-6)
    assert result.rmsd == pytest.approx(0.0, abs=1e-6)
    assert result.symmetry_correction == pytest.approx(0.0, abs=1e-6)
    assert not result.is_symmetric


def test_automorphism_counts_match_the_dd214_measurements():
    """The A6 stratifier. These counts are DD-214's evidence that four
    corpus systems carry non-trivial symmetry while none of them
    declares challenge axis A6."""

    assert automorphism_count(_load(CORPUS["JZ4"])) == 1
    assert automorphism_count(_load(CORPUS["FOL"])) == 2
    assert automorphism_count(_load(CORPUS["STI"])) == 4
    assert automorphism_count(_load(CORPUS["ETS"])) == 4
    assert automorphism_count(_load(CORPUS["RIT"])) == 16


# ---------------------------------------------------------------------
# 4-6. It never answers a question it cannot answer
# ---------------------------------------------------------------------

def test_a_heavy_atom_count_mismatch_is_refused():
    """Two different species have no meaningful symmetry-corrected RMSD.
    Returning a number here would be worse than failing: it would look
    exactly like a valid comparison."""

    a = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    b = Chem.AddHs(Chem.MolFromSmiles("CCCO"))
    AllChem.EmbedMolecule(a, randomSeed=0xD214)
    AllChem.EmbedMolecule(b, randomSeed=0xD214)

    with pytest.raises(SymmetryRMSDError, match="Heavy-atom count differs"):
        symmetry_corrected_rmsd(a, b)


def test_same_count_different_elements_is_refused():
    """The subtler half of the same refusal -- matching atom counts are
    not evidence of matching species."""

    a = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    b = Chem.AddHs(Chem.MolFromSmiles("CCC"))
    AllChem.EmbedMolecule(a, randomSeed=0xD214)
    AllChem.EmbedMolecule(b, randomSeed=0xD214)

    with pytest.raises(SymmetryRMSDError, match="elemental composition"):
        symmetry_corrected_rmsd(a, b)


def test_a_molecule_without_coordinates_is_refused():
    a = Chem.MolFromSmiles("CCO")
    b = Chem.MolFromSmiles("CCO")

    with pytest.raises(SymmetryRMSDError, match="3D coordinates"):
        symmetry_corrected_rmsd(a, b)


# ---------------------------------------------------------------------
# Plumbing
# ---------------------------------------------------------------------

def test_a_real_displacement_is_still_measured():
    """The correction must not flatten genuine movement to zero."""

    mol = _load(CORPUS["STI"])
    heavy = Chem.RemoveAllHs(Chem.Mol(mol))

    moved = Chem.Mol(heavy)
    conf = moved.GetConformer()
    for i in range(moved.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, (p.x + 1.0, p.y, p.z))

    result = symmetry_corrected_rmsd(heavy, moved)

    # a rigid 1 A translation is 1 A of RMSD, and no relabelling helps
    assert result.rmsd == pytest.approx(1.0, abs=1e-6)


def test_deuterium_does_not_reach_the_comparison():
    """DD-209's fix applies here too: the heavy-atom reduction uses
    `RemoveAllHs`, so an isotopically labelled hydrogen cannot survive
    into what is supposed to be a heavy-atom RMSD and inflate it."""

    deuterated = Chem.MolFromPDBBlock(
        "HETATM    1  C1  LIG L   1       0.000   0.000   0.000"
        "  1.00  0.00           C\n"
        "HETATM    2  O1  LIG L   1       1.430   0.000   0.000"
        "  1.00  0.00           O\n"
        "HETATM    3  D1  LIG L   1      -0.360   1.020   0.000"
        "  1.00  0.00           D\n",
        sanitize=False, removeHs=False,
    )

    assert symmetry_corrected_rmsd(
        deuterated, Chem.Mol(deuterated),
    ).heavy_atom_count == 2


def test_the_result_records_the_dependency_for_citation():
    """A published number must be able to cite the tool that produced
    it -- the reason spyrmsd was adopted rather than reimplemented."""

    from dock2md.dependency_tracking import get_used_dependencies, reset_dependency_tracking

    reset_dependency_tracking()
    mol = _load(CORPUS["JZ4"])
    symmetry_corrected_rmsd(mol, Chem.Mol(mol))

    assert "spyrmsd" in get_used_dependencies()
