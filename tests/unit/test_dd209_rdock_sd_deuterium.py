"""
test_dd209_rdock_sd_deuterium.py

DD-209 sibling (rdock_runner.py, 2026-09-09): `Chem.RemoveHs` does not
strip deuterium, so the "heavy-atom only" SD that `RDockRunner.
prepare_ligand` writes for rDock was not heavy-atom only for a
deuterated ligand -- the docking engine's input carried deuterium,
contradicting the method's own docstring. The DD-209 amendment
(2026-09-04) pre-filed this site with the instruction that any fix be
verified against a real rDock run rather than by inspection; that
verification lives in this PR's description and
`tests/integration/test_rdock_runner.py`'s real-binary suite.

Ordered like the DD-209 suite it clones: test 1 pins the third-party
behaviour the defect rests on; tests 2-3 pin the invariant and the
unconditional-safety property; tests 4-6 are the real entry point and
the strip-and-report contract.
"""

from __future__ import annotations

import logging

from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.ligand_preparer import LigandCandidate, LigandPreparer
from dock2md.rdock_runner import RDockRunner


def _isotopic_hydrogens(mol) -> list:
    return [
        a for a in mol.GetAtoms()
        if a.GetAtomicNum() == 1 and a.GetIsotope() != 0
    ]


def _deuterated_ethanol_mol():
    """Ethanol with the hydroxyl H and one methyl H deuterated, via the
    same isotope-setting route a neutron-structure PDB read produces."""
    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(mol, randomSeed=0xD209)
    hydrogens = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 1]
    for atom in hydrogens[:2]:
        atom.SetIsotope(2)
    return mol


class _MinimalPreparedLigand:
    """The single attribute prepare_ligand reads from PreparedLigand."""

    def __init__(self, rdkit_mol, identifier="deuterated_lig"):
        self.rdkit_mol = rdkit_mol
        self.identifier = identifier


# ---------------------------------------------------------------------
# 1. The third-party behaviour the defect rests on
# ---------------------------------------------------------------------

def test_rdkit_removehs_preserves_deuterium_in_a_prepared_ligand_mol():
    """Pinned first, same as the DD-209 suite: `RemoveHs` keeps
    isotopically labelled hydrogens, which is what made a molecule
    named `heavy_only` carry deuterium into the engine's input SD."""

    mol = _deuterated_ethanol_mol()

    survived = Chem.RemoveHs(mol)

    assert len(_isotopic_hydrogens(survived)) == 2, (
        "the fixture must actually be deuterated for this suite to mean "
        "anything"
    )
    assert survived.GetNumAtoms() == 3 + 2  # 3 heavy + 2 deuteriums


# ---------------------------------------------------------------------
# 2. The invariant the docstring claims
# ---------------------------------------------------------------------

def test_prepared_sd_is_actually_heavy_atom_only(tmp_path):
    """The fix. Whatever the isotopic labelling, nothing with atomic
    number 1 survives into the SD -- which is what the method's own
    docstring has claimed since it was written."""

    runner = RDockRunner()
    ligand = _MinimalPreparedLigand(_deuterated_ethanol_mol())

    sd_path = runner.prepare_ligand(ligand, tmp_path)

    written = next(Chem.SDMolSupplier(str(sd_path), sanitize=False))
    assert written is not None
    assert all(atom.GetAtomicNum() != 1 for atom in written.GetAtoms())
    assert _isotopic_hydrogens(written) == []


# ---------------------------------------------------------------------
# 3. The safety property that makes it unconditional
# ---------------------------------------------------------------------

def test_ordinary_ligand_sd_is_unchanged_by_the_fix(tmp_path):
    """`RemoveAllHs` is applied to every input, not only deuterated
    ones, so on input with no isotopic hydrogen the written SD must be
    indistinguishable from the pre-fix `RemoveHs` output -- the property
    that makes this a safe change to a path every rDock docking runs
    through, rather than one gated behind a deuterium check."""

    candidate = LigandCandidate(
        identifier="ethanol_plain", id_source="synthetic_row_index",
        original_format="smiles", smiles="CCO",
    )
    prepared = LigandPreparer(n_conformers=1).prepare(candidate)
    assert _isotopic_hydrogens(prepared.rdkit_mol) == []

    runner = RDockRunner()
    sd_path = runner.prepare_ligand(prepared, tmp_path)

    written = next(Chem.SDMolSupplier(str(sd_path), sanitize=False))
    previous = Chem.RemoveHs(prepared.rdkit_mol)

    assert written.GetNumAtoms() == previous.GetNumAtoms()
    assert (
        [a.GetAtomicNum() for a in written.GetAtoms()]
        == [a.GetAtomicNum() for a in previous.GetAtoms()]
    )


# ---------------------------------------------------------------------
# 4. The real entry point, end to end
# ---------------------------------------------------------------------

def test_deuterated_ligand_docks_input_is_written_without_deuterium(tmp_path):
    """The defect the amendment described, through the real
    `prepare_ligand` all rDock docking passes through -- the SD the
    engine will actually read, not a reimplementation of the strip."""

    runner = RDockRunner()
    ligand = _MinimalPreparedLigand(_deuterated_ethanol_mol())

    sd_path = runner.prepare_ligand(ligand, tmp_path)

    # Same assertion shape as tests/integration/test_rdock_runner.py:72
    # (all symbols != "H"), strengthened to the atomic-number level so
    # RDKit's deuterium-reports-as-"H" quirk cannot mask a regression.
    written = next(Chem.SDMolSupplier(str(sd_path), sanitize=False))
    assert all(atom.GetAtomicNum() != 1 for atom in written.GetAtoms())
    assert Chem.MolToSmiles(Chem.RemoveAllHs(written)) == "CCO"


def test_sanitized_path_still_sanitizes(tmp_path):
    """`RemoveAllHs` is called with default sanitization (the original
    `RemoveHs` also sanitized), so a molecule needing post-strip
    sanitization is still sanitized before SD writing."""

    runner = RDockRunner()
    ligand = _MinimalPreparedLigand(_deuterated_ethanol_mol())

    sd_path = runner.prepare_ligand(ligand, tmp_path)

    # sanitize=True (the default supplier behaviour) must succeed --
    # it would raise on a malformed graph.
    written = next(Chem.SDMolSupplier(str(sd_path)))
    assert written is not None


# ---------------------------------------------------------------------
# 5. The drop is reported, not silent
# ---------------------------------------------------------------------

def test_the_deuterium_drop_is_reported_not_silent(tmp_path, caplog):
    """DD-209's concern, applied to this sibling: flattening D out of a
    docking input without saying so is the part worth objecting to.
    The strip is unavoidable (rDock needs heavy-atom-only SD), but it
    must not be silent."""

    runner = RDockRunner()
    ligand = _MinimalPreparedLigand(
        _deuterated_ethanol_mol(), identifier="neutron_ligand",
    )

    with caplog.at_level(logging.WARNING, logger="dock2md.rdock_runner"):
        runner.prepare_ligand(ligand, tmp_path)

    assert "DD-209" in caplog.text
    assert "2 isotope-2 hydrogens" in caplog.text
    assert "neutron_ligand" in caplog.text


def test_no_report_when_there_is_nothing_to_report(tmp_path, caplog):
    """A warning that fires on every ordinary ligand would be noise,
    and would train a reader to ignore the one case that matters."""

    candidate = LigandCandidate(
        identifier="ethanol_plain", id_source="synthetic_row_index",
        original_format="smiles", smiles="CCO",
    )
    prepared = LigandPreparer(n_conformers=1).prepare(candidate)

    runner = RDockRunner()
    with caplog.at_level(logging.WARNING, logger="dock2md.rdock_runner"):
        runner.prepare_ligand(prepared, tmp_path)

    assert "DD-209" not in caplog.text
