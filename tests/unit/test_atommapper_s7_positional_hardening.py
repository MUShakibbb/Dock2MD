"""
Unit tests for the S7 hardening of `AtomMapper`'s positional fallback
and ambiguous-name provenance:

- `_positional_fallback` must refuse a file-order pairing when there is
  no unique name-match anchor agreeing with it -- file order alone is
  not atom identity.
- `map_with_status()` must surface ambiguous (duplicated) heavy-atom
  names on both sides on the `MappingResult` itself, so the fact that a
  mapping partly rests on order/graph inference is visible to callers,
  not just in a log line.
"""

import math

import pytest

from dock2md.chemistry import AtomMapper
from dock2md.models import Atom, DockingPose, Ligand


def _atom(index, name, element, x, y, z):
    return Atom(
        index=index, name=name, element=element,
        residue_name="LIG", residue_index=1, chain_id="A",
        x=x, y=y, z=z,
    )


def _chain_ligand(elements, names):
    atoms = [
        _atom(i, names[i], elements[i], float(i) * 1.5, 0.0, 0.0)
        for i in range(len(elements))
    ]
    bonds = [(i, i + 1, 1) for i in range(len(elements) - 1)]
    return Ligand(
        filename="ref.sdf", name="ref", rdkit_mol=None,
        atoms=atoms, bonds=bonds,
        heavy_atom_count=len(elements), total_atom_count=len(elements),
    )


def _pose_from(elements, names, coords=None):
    if coords is None:
        coords = [(float(i) * 1.5, 0.0, 0.0) for i in range(len(elements))]
    atoms = [
        _atom(i, names[i], elements[i], *coords[i])
        for i in range(len(elements))
    ]
    return DockingPose(pose_number=1, atoms=atoms)


class TestPositionalFallbackRequiresAnchor:
    """
    S7: file-order pairing is only trusted when anchored by at least
    one unique name match that agrees with it.
    """

    def test_zero_name_matches_positional_fallback_refused(self):
        """
        Identical element sequences and atom counts, but zero unique
        name matches (all pose names ambiguous, all reference names
        distinct): file order would pair everything, but nothing
        anchors that pairing to actual atom identity. The positional
        fallback must refuse so the graph fallback (or a loud failure)
        takes over instead of a pure guess.
        """
        reference_elements = ["C", "C", "N", "O"]
        reference_names = ["C1", "C2", "N3", "O4"]
        pose_elements = reference_elements
        pose_names = ["C", "C", "N", "O"]  # all ambiguous per element

        ligand = _chain_ligand(reference_elements, reference_names)
        pose = _pose_from(pose_elements, pose_names)

        reference_heavy = AtomMapper._heavy_atoms(ligand.atoms)
        pose_heavy = AtomMapper._heavy_atoms(pose.atoms)

        assert (
            AtomMapper._positional_fallback(reference_heavy, pose_heavy, [])
            is None
        )

    def test_single_agreeing_anchor_still_allows_positional_fallback(self):
        """
        The hardening must not overreach: one genuine, unique name
        match that agrees with file order is exactly the anchor the
        fallback's documented safety rule asks for, so the pairing is
        still accepted (status complete, all atoms matched).
        """
        reference_elements = ["N", "C", "C", "O"]
        reference_names = ["N1", "C2", "C3", "O4"]
        pose_elements = reference_elements
        pose_names = ["N1", "C9", "C8", "O7"]  # only N1 collides

        ligand = _chain_ligand(reference_elements, reference_names)
        pose = _pose_from(pose_elements, pose_names)

        result = AtomMapper(ligand, pose).map_with_status()

        assert result.mapping_status == "complete"
        assert result.matched_count == 4

    def test_ambiguous_pose_names_surface_on_mapping_result(self):
        """
        S7: duplicated pose heavy-atom names must be reported on the
        MappingResult (not only logged), on every path through
        map_with_status -- including the name-complete path.
        """
        reference_elements = ["C", "C", "N", "O"]
        reference_names = ["C1", "C2", "N3", "O4"]
        # Pose names that uniquely match the reference ones, plus an
        # unrelated duplicated name pair to exercise the flag.
        pose_elements = ["C", "C", "N", "O", "S", "S"]
        pose_names = ["C1", "C2", "N3", "O4", "S", "S"]
        pose = _pose_from(pose_elements, pose_names)
        ligand = _chain_ligand(reference_elements, reference_names)

        result = AtomMapper(ligand, pose).map_with_status()

        assert result.mapping_status == "complete"
        assert "S" in result.ambiguous_pose_names
        assert result.ambiguous_reference_names == frozenset()

    def test_ambiguous_reference_names_surface_on_mapping_result(self):
        """
        S7: duplicated reference heavy-atom names must likewise be
        reported on the MappingResult. Here the pose duplicates the
        same name, so both sides' duplicates are excluded from the
        name lookup (ambiguous) rather than raising, and the result
        must record that on both fields.
        """
        reference_elements = ["C", "C", "N", "O"]
        reference_names = ["C1", "C1", "N3", "O4"]
        pose_elements = reference_elements
        pose_names = ["C1", "C1", "N3", "O4"]

        ligand = _chain_ligand(reference_elements, reference_names)
        pose = _pose_from(pose_elements, pose_names)

        result = AtomMapper(ligand, pose).map_with_status()

        assert "C1" in result.ambiguous_pose_names
        assert "C1" in result.ambiguous_reference_names

    def test_graph_fallback_still_recovers_zero_anchor_case(self):
        """
        The zero-anchor refusal must not lose previously-working cases:
        a reordered pose with all-ambiguous names is resolved by the
        geometry-perceived connectivity fallback (strategy 3), which
        the refusal now properly hands over to.
        """
        n = 6
        coords = [
            (
                1.4 * math.cos(math.radians(60 * k)),
                1.4 * math.sin(math.radians(60 * k)),
                0.0,
            )
            for k in range(n)
        ]
        reference_elements = ["C"] * n
        reference_names = [f"C{i + 1}" for i in range(n)]
        pose_names = ["C"] * n  # all ambiguous

        ligand = _chain_ligand(reference_elements, reference_names)
        ligand.bonds = [(i, (i + 1) % n, 1) for i in range(n)]  # ring

        order = [3, 0, 5, 2, 1, 4]  # deterministic non-identity reorder
        pose = _pose_from(
            reference_elements, pose_names, [coords[o] for o in order],
        )

        result = AtomMapper(ligand, pose).map_with_status()

        assert result.mapping_status == "complete"
        assert result.matched_count == n
        assert result.ambiguous_pose_names == frozenset({"C"})
