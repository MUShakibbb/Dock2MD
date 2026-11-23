"""DD-461: geometry perception bonds metals that sit within covalent range.

For the Fe3S4 cluster ``F3S`` (Population C entry 9WY9_F3S) RDKit's connect-the-dots
perception adds three Fe-Fe edges (2.7 A) that the CCD reference does not list, so the
DD-199 identity gate saw ring count 6 against 3 and refused a correct pair. The atom mapper
now drops perceived metal-metal edges, but only when the reference lists no metal-metal bond.

Coordinates: the deposited F3S of 9WY9 (pose side) and the CCD ideal F3S (reference side).
"""
from __future__ import annotations

import pytest

pytest.importorskip("rdkit")

from dock2md.chemistry import AtomMapper, ConnectivityMatcher as CM
from dock2md.models import Atom, DockingPose, Ligand

_ELEMENTS = ["FE", "FE", "FE", "S", "S", "S", "S"]

# 9WY9 deposited F3S (atoms FE1 FE2 FE3 S1 S2 S3 S4)
_POSE_XYZ = [
    (-4.665, -24.731, 3.710), (-2.126, -23.800, 3.793), (-4.188, -22.075, 3.072),
    (-3.039, -25.292, 5.077), (-6.019, -22.997, 3.931), (-3.475, -23.849, 2.107),
    (-2.357, -21.628, 4.110),
]
# CCD F3S ideal coordinates; atom order differs from the pose on the S side
_REF_XYZ = [
    (9.946, 0.144, 2.541), (8.246, 0.434, 4.507), (7.578, -0.955, 2.396),
    (9.574, 2.090, 3.671), (8.634, 0.126, 0.687), (9.191, -1.537, 3.886),
    (6.221, 0.537, 3.462),
]
# CCD F3S bonds (0-based): nine Fe-S, no Fe-Fe
_REF_BONDS = [(0, 3, 1), (0, 4, 1), (0, 5, 1), (1, 3, 1), (1, 5, 1), (1, 6, 1),
              (2, 4, 1), (2, 5, 1), (2, 6, 1)]
_FE_FE = [(0, 1, 1), (0, 2, 1), (1, 2, 1)]


def _atoms(xyz, elements, synthetic):
    return [Atom(index=i, name=f"{el}{i + 1}", element=el, residue_name="F3S", residue_index=1,
                 chain_id="A", x=x, y=y, z=z, record_type="HETATM", name_is_synthetic=synthetic)
            for i, ((x, y, z), el) in enumerate(zip(xyz, elements))]


def _edges(adjacency):
    return sum(len(n) for n in adjacency.values()) // 2


def _map(ref_bonds):
    ref = _atoms(_REF_XYZ, _ELEMENTS, synthetic=False)
    pose = _atoms(_POSE_XYZ, _ELEMENTS, synthetic=True)
    ligand = Ligand(filename="F3S_ideal.sdf", name="F3S", rdkit_mol=None, atoms=ref,
                    bonds=ref_bonds, heavy_atom_count=7, total_atom_count=7)
    return ref, pose, AtomMapper(ligand, DockingPose(pose_number=1, atoms=pose)).map_with_status()


@pytest.mark.parametrize("element, expected", [
    ("FE", True), ("Fe", True), ("ZN", True), ("CU", True), ("MG", True), ("NA", True),
    ("C", False), ("S", False), ("CL", False), ("B", False), ("SI", False), ("SE", False),
    ("XX", False),
])
def test_is_metal(element, expected):
    assert CM.is_metal(element) is expected


def test_perception_still_reports_the_fe_fe_contacts():
    """The finding itself: raw perception has 12 edges, the reference 9."""
    adjacency = CM.perceive_adjacency(_atoms(_POSE_XYZ, _ELEMENTS, synthetic=True))
    assert _edges(adjacency) == 12
    assert CM.metal_metal_edge_count(adjacency, _ELEMENTS) == 3


def test_fe3s4_cluster_is_mapped_when_reference_lists_no_fe_fe_bond():
    ref, pose, result = _map(_REF_BONDS)
    assert result.mapping_status == "complete", result.note
    assert result.matched_count == 7
    ref_adjacency = CM.adjacency_from_bonds(ref, _REF_BONDS)
    pose_adjacency = CM.perceive_adjacency(pose)
    by_ref = {m.reference_atom.index: m.docking_atom.index for m in result.mappings}
    # every reference bond lands on a perceived pose bond (the mapping is chemically right)
    for i, j, _ in _REF_BONDS:
        assert by_ref[j] in pose_adjacency[by_ref[i]]
    assert CM.ring_count(ref_adjacency) == 3


def test_reference_with_a_metal_metal_bond_keeps_every_perceived_edge():
    ref = _atoms(_REF_XYZ, _ELEMENTS, synthetic=False)
    pose = _atoms(_POSE_XYZ, _ELEMENTS, synthetic=True)
    perceived = CM.perceive_adjacency(pose)
    for listed in (_FE_FE[:1], _FE_FE):
        ref_adjacency = CM.adjacency_from_bonds(ref, _REF_BONDS + listed)
        kept = CM.drop_unlisted_metal_metal_edges(perceived, _ELEMENTS, ref_adjacency, _ELEMENTS)
        assert kept == perceived
        assert CM.metal_metal_edge_count(kept, _ELEMENTS) == 3


def test_reference_listing_all_fe_fe_bonds_still_maps():
    """A cluster whose reference does list Fe-Fe bonds matches the raw perceived graph."""
    _, _, result = _map(_REF_BONDS + _FE_FE)
    assert result.mapping_status == "complete", result.note


def test_organic_and_single_metal_graphs_are_returned_unchanged():
    # ethanol-like chain C-C-O
    organic = [Atom(index=i, name=f"A{i}", element=el, residue_name="LIG", residue_index=1,
                    chain_id="L", x=x, y=0.0, z=0.0)
               for i, (el, x) in enumerate([("C", 0.0), ("C", 1.52), ("O", 2.95)])]
    perceived = CM.perceive_adjacency(organic)
    reference = CM.adjacency_from_bonds(organic, [(0, 1, 1), (1, 2, 1)])
    out = CM.drop_unlisted_metal_metal_edges(perceived, ["C", "C", "O"], reference, ["C", "C", "O"])
    assert out is perceived

    # one Zn bonded to two S: a metal, but no metal-metal edge
    elements = ["ZN", "S", "S"]
    single = [Atom(index=i, name=f"A{i}", element=el, residue_name="LIG", residue_index=1,
                   chain_id="L", x=x, y=0.0, z=0.0)
              for i, (el, x) in enumerate([("ZN", 0.0), ("S", 2.3), ("S", -2.3)])]
    perceived = CM.perceive_adjacency(single)
    reference = CM.adjacency_from_bonds(single, [(0, 1, 1), (0, 2, 1)])
    out = CM.drop_unlisted_metal_metal_edges(perceived, elements, reference, elements)
    assert out is perceived
