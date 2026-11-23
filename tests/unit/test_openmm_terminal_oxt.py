"""
OpenMM backend: a receptor whose C-terminus has no OXT must prepare (campaign
finding F-2).

`Modeller.addHydrogens` raises "No template found ... missing 1 C atom" for an
uncapped chain end, which is what many real RCSB deposits are (3HTB, 1IEP,
4EY7). GROMACS' pdb2gmx builds the terminus, so the same file works there.

`tests/fixtures/rdock/1YET_receptor.pdb` has exactly one OXT, so removing it
gives a real receptor with the defect and the crystal OXT as an oracle.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
from openmm import unit
from openmm.app import Modeller, PDBFile, element

from dock2md.openmm_backend import OpenMMPreparationBackend, _cap_missing_c_terminal_oxt

RECEPTOR = Path(__file__).parent.parent / "fixtures" / "rdock" / "1YET_receptor.pdb"


def _modeller(*, drop_oxt: bool) -> tuple[Modeller, np.ndarray | None]:
    pdb = PDBFile(str(RECEPTOR))
    modeller = Modeller(pdb.topology, pdb.positions)
    oxts = [a for a in modeller.topology.atoms() if a.name == "OXT"]
    assert len(oxts) == 1, "fixture changed: this test needs exactly one OXT"
    crystal = np.array(pdb.positions.value_in_unit(unit.nanometer))[oxts[0].index]
    # Same order as every prepare route: hydrogens are stripped before capping.
    # (This fixture lists hydrogens in separate blocks, which OpenMM reads as
    # split residues -- exactly why the order matters.)
    modeller.delete([a for a in modeller.topology.atoms() if a.element == element.hydrogen])
    if drop_oxt:
        modeller.delete([a for a in modeller.topology.atoms() if a.name == "OXT"])
    return modeller, crystal


def _xyz(modeller: Modeller) -> np.ndarray:
    return np.array(modeller.positions.value_in_unit(unit.nanometer))


def test_missing_oxt_is_added_in_the_right_place_with_the_right_geometry():
    modeller, crystal = _modeller(drop_oxt=True)
    n_atoms, n_bonds = modeller.topology.getNumAtoms(), modeller.topology.getNumBonds()

    capped = _cap_missing_c_terminal_oxt(modeller)

    top = modeller.topology
    assert len(capped) == 1 and capped[0]["resname"] in {"ALA", "ARG", "ASN", "ASP", "CYS",
        "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR",
        "TRP", "TYR", "VAL"}
    assert top.getNumAtoms() == n_atoms + 1 and top.getNumBonds() == n_bonds + 1
    # Atom.index must equal iteration order, or createSystem mis-assigns positions.
    assert [a.index for a in top.atoms()] == list(range(top.getNumAtoms()))

    oxt = next(a for a in top.atoms() if a.name == "OXT")
    names = {a.name: a for a in oxt.residue.atoms()}
    xyz = _xyz(modeller)
    c, o, ca = (xyz[names[n].index] for n in ("C", "O", "CA"))
    assert np.linalg.norm(xyz[oxt.index] - c) == pytest.approx(0.125, abs=1e-6)
    u, v = (o - c), (xyz[oxt.index] - c)
    angle = np.degrees(np.arccos(u @ v / np.linalg.norm(u) / np.linalg.norm(v)))
    assert angle == pytest.approx(120.0, abs=8.0)  # trigonal, tolerant of a real C=O/CA geometry
    # The crystal's own OXT is the oracle: the built one must land on it, not the mirror image.
    assert np.linalg.norm(xyz[oxt.index] - crystal) < 0.05  # < 0.5 A


def test_an_existing_oxt_is_left_alone():
    modeller, _ = _modeller(drop_oxt=False)
    topology_before = modeller.topology
    assert _cap_missing_c_terminal_oxt(modeller) == []
    assert modeller.topology is topology_before  # untouched, not rebuilt


def test_apo_prep_of_an_oxt_less_receptor_succeeds_and_records_the_repair(tmp_path):
    """The reproducer: fails with 'No template found ... capping group' without the fix."""
    pdb = PDBFile(str(RECEPTOR))
    modeller = Modeller(pdb.topology, pdb.positions)
    modeller.delete([a for a in modeller.topology.atoms() if a.name == "OXT"])
    stripped = tmp_path / "receptor_no_oxt.pdb"
    with open(stripped, "w", encoding="utf-8") as fh:
        PDBFile.writeFile(modeller.topology, modeller.positions, fh, keepIds=True)
    assert " OXT " not in stripped.read_text(encoding="utf-8")

    prepared = OpenMMPreparationBackend().prepare_apo(stripped, "GAFF2", tmp_path / "prep")

    assert Path(prepared.topology_path).exists()
    record = json.loads((tmp_path / "prep" / "terminal_caps.json").read_text(encoding="utf-8"))
    assert len(record["added_oxt"]) == 1
    assert " OXT " in Path(prepared.coordinate_path).read_text(encoding="utf-8")


def test_no_sidecar_when_nothing_was_capped(tmp_path):
    prepared = OpenMMPreparationBackend().prepare_apo(RECEPTOR, "GAFF2", tmp_path / "prep")
    assert Path(prepared.topology_path).exists()
    assert not (tmp_path / "prep" / "terminal_caps.json").exists()
