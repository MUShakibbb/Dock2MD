"""
DD-470: a WARNING at ligand preparation for macrocyclic ligands (issue #523).

The unit tests need only RDKit. The two integration tests run the real
`mk_prepare_ligand.py` (Meeko 0.7.1 wrote `CG0`/`G0` for the 16-membered
lactone below and nothing for benzene, measured 2026-11-09) and are skipped
where Meeko is not on PATH.
"""

from __future__ import annotations

import logging
import shutil

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md import docking_runner
from dock2md.macrocycle_check import (
    MACROCYCLE_MIN_RING_SIZE,
    largest_ring_size,
    pdbqt_macrocycle_atom_types,
    warn_if_macrocycle,
)

_LOGGER = "dock2md.macrocycle_check"

_PDBQT_HEADER = "REMARK  test\nROOT\n"
_PDBQT_ATOM = "ATOM      1  C1  UNL     1       0.000   0.000   0.000  0.00  0.00    +0.000 {t:<2}\n"


def _write_pdbqt(path, atom_types):
    path.write_text(
        _PDBQT_HEADER
        + "".join(_PDBQT_ATOM.format(t=t) for t in atom_types)
        + "ENDROOT\nTORSDOF 0\n"
    )
    return path


def _write_sdf(path, smiles, name="lig"):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    mol.SetProp("_Name", name)
    writer = Chem.SDWriter(str(path))
    writer.write(mol)
    writer.close()
    return path


_LACTONE_16 = "O=C1CCCCCCCCCCCCCCO1"
_BENZENE = "c1ccccc1"


def test_threshold_is_twelve():
    assert MACROCYCLE_MIN_RING_SIZE == 12


def test_atom_types_found_in_file_order_and_aromatic_types_ignored(tmp_path):
    pdbqt = _write_pdbqt(tmp_path / "a.pdbqt", ["C", "CG0", "A", "G0", "OA", "G0"])
    assert pdbqt_macrocycle_atom_types(pdbqt) == ["CG0", "G0"]


def test_plain_ligand_has_no_macrocycle_atom_types(tmp_path):
    pdbqt = _write_pdbqt(tmp_path / "a.pdbqt", ["C", "A", "OA", "HD", "NA"])
    assert pdbqt_macrocycle_atom_types(pdbqt) == []


def test_largest_ring_size(tmp_path):
    assert largest_ring_size(_write_sdf(tmp_path / "m.sdf", _LACTONE_16)) == 16
    assert largest_ring_size(_write_sdf(tmp_path / "b.sdf", _BENZENE)) == 6
    assert largest_ring_size(_write_sdf(tmp_path / "e.sdf", "CCCCO")) == 0


def test_warns_on_glue_atoms_even_without_an_sdf(tmp_path, caplog):
    pdbqt = _write_pdbqt(tmp_path / "a.pdbqt", ["C", "CG0", "G0"])
    with caplog.at_level(logging.WARNING, logger=_LOGGER):
        assert warn_if_macrocycle("rapamycin", pdbqt) is True
    message = caplog.records[0].getMessage()
    assert "rapamycin" in message
    assert "CG0, G0" in message
    assert "rigid_macrocycles" in message
    assert "validate-docking" in message


def test_warns_on_a_large_ring_without_glue_atoms(tmp_path, caplog):
    pdbqt = _write_pdbqt(tmp_path / "a.pdbqt", ["C", "OA"])
    sdf = _write_sdf(tmp_path / "m.sdf", _LACTONE_16)
    with caplog.at_level(logging.WARNING, logger=_LOGGER):
        assert warn_if_macrocycle("lactone", pdbqt, sdf) is True
    message = caplog.records[0].getMessage()
    assert "ring of 16 atoms" in message
    assert "wrote macrocycle atom types" not in message


def test_no_warning_for_an_ordinary_ring_system(tmp_path, caplog):
    pdbqt = _write_pdbqt(tmp_path / "a.pdbqt", ["A", "OA"])
    sdf = _write_sdf(tmp_path / "b.sdf", _BENZENE)
    with caplog.at_level(logging.WARNING, logger=_LOGGER):
        assert warn_if_macrocycle("benzene", pdbqt, sdf) is False
    assert not caplog.records


def test_a_failing_check_never_raises(tmp_path, caplog):
    with caplog.at_level(logging.DEBUG, logger=_LOGGER):
        assert warn_if_macrocycle("x", tmp_path / "missing.pdbqt") is False
    assert not [r for r in caplog.records if r.levelno >= logging.WARNING]


_needs_meeko = pytest.mark.skipif(
    shutil.which("mk_prepare_ligand.py") is None, reason="Meeko's mk_prepare_ligand.py not on PATH",
)


@_needs_meeko
def test_real_meeko_preparation_of_a_macrocycle_warns(tmp_path, caplog):
    sdf = _write_sdf(tmp_path / "lactone.sdf", _LACTONE_16, name="lactone")
    with caplog.at_level(logging.WARNING, logger=_LOGGER):
        docking_runner._meeko_prepare_ligand_pdbqt(sdf, tmp_path / "lactone.pdbqt")
    messages = [r.getMessage() for r in caplog.records]
    assert len(messages) == 1, messages
    assert "ring of 16 atoms" in messages[0]
    assert "CG0" in messages[0] and "G0" in messages[0]


@_needs_meeko
def test_real_meeko_preparation_of_an_ordinary_ligand_is_silent(tmp_path, caplog):
    sdf = _write_sdf(tmp_path / "benzene.sdf", _BENZENE, name="benzene")
    with caplog.at_level(logging.WARNING, logger=_LOGGER):
        docking_runner._meeko_prepare_ligand_pdbqt(sdf, tmp_path / "benzene.pdbqt")
    assert not caplog.records
