"""
DD-262 (Colab F-12): Dock2MD's own Vina/Meeko PDBQT names every ligand atom
by its element alone, so each interactions/batch run logged three WARNINGs per
ligand for the designed connectivity-match route. Element-only pose names now
log at INFO; poses with real atom names that fail to match still WARN. The
mapping itself is unchanged.
"""

import logging

from dock2md.chemistry import AtomMapper
from dock2md.models import Atom, DockingPose, Ligand

_ELEMENTS = ["C", "C", "N", "O"]


def _atom(index, name, element, x):
    return Atom(
        index=index, name=name, element=element,
        residue_name="LIG", residue_index=1, chain_id="A",
        x=x, y=0.0, z=0.0,
    )


def _ligand():
    names = ["C1", "C2", "N3", "O4"]
    atoms = [_atom(i, names[i], _ELEMENTS[i], i * 1.5) for i in range(4)]
    return Ligand(
        filename="ref.sdf", name="ref", rdkit_mol=None, atoms=atoms,
        bonds=[(i, i + 1, 1) for i in range(3)], heavy_atom_count=4, total_atom_count=4,
    )


def _pose(names):
    return DockingPose(pose_number=1, atoms=[_atom(i, names[i], _ELEMENTS[i], i * 1.5) for i in range(4)])


def _mapping_warnings(caplog):
    return [r for r in caplog.records if r.name == "dock2md.chemistry" and r.levelno >= logging.WARNING]


def test_element_only_pose_names_map_by_connectivity_without_warnings(caplog):
    caplog.set_level(logging.DEBUG, logger="dock2md.chemistry")
    result = AtomMapper(_ligand(), _pose(["C", "C", "N", "O"])).map_with_status()
    assert result.mapping_status == "complete"
    assert {m.reference_atom.name: m.docking_atom.index for m in result.mappings} == {
        "C1": 0, "C2": 1, "N3": 2, "O4": 3,
    }
    assert _mapping_warnings(caplog) == []
    assert any("element-only" in r.getMessage() for r in caplog.records)


def test_real_atom_names_that_fail_to_match_still_warn(caplog):
    caplog.set_level(logging.DEBUG, logger="dock2md.chemistry")
    result = AtomMapper(_ligand(), _pose(["CA", "CB", "NX", "OX"])).map_with_status()
    assert result.mapping_status == "complete"
    assert any("geometry-perceived connectivity" in r.getMessage() for r in _mapping_warnings(caplog))


def test_element_only_check_is_exact():
    assert AtomMapper._element_only_pose_names(_pose(["C", "c", "N", "O"]).atoms)
    assert not AtomMapper._element_only_pose_names(_pose(["C1", "C", "N", "O"]).atoms)
    assert not AtomMapper._element_only_pose_names([])
