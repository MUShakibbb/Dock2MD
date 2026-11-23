"""
Regression tests: S7 ambiguity fields must be populated on EVERY
`MappingResult` return path in `AtomMapper.map_with_status()` -- not
only the three early returns (name-complete, positional, graph).

Reviewer B (read-only pass) demonstrated with the real frozen DD-199
fixture (ZINC23172771): the mapping resolves via DD-199 Step 1 with
duplicated pose names C/N/O, yet the result reported an empty
ambiguity set. Four later return paths omit the fields:

- identity-gate failure  (chemistry.py ~765-774)
- DD-199 Step-1 retry success (~799-808)
- DD-199 Step-2 partial success (~846-859)
- final all-strategies-exhausted failure (~861-871)

The fix populates `ambiguous_pose_names` / `ambiguous_reference_names`
on those paths. It changes no matching/RMSD/acceptance semantics: the
fields had no src consumers beyond their declarations.

This file asserts three of those four returns. It does NOT cover the
DD-199 Step-2 partial-success path -- `ambiguous_pose_names` /
`ambiguous_reference_names` there are asserted in
`tests/regression/test_dd199_atommapper_permissive_matching.py`, and the
duplicated-reference-name case in
`tests/unit/test_atommapper_s7_positional_hardening.py`. Each return
needs its own construction: only the exhausted return requires a case
that passes the identity gate first, so it cannot be reached by the
fixtures the other two use.
"""

from pathlib import Path

from dock2md.chemistry import AtomMapper
from dock2md.models import Atom, DockingPose, Ligand
from dock2md.parser import LigandParser, DockingPoseParser

FIXTURES = Path(__file__).resolve().parents[1] / "fixtures" / "dd199_atommapper"


def _atom(index, name, element, x):
    return Atom(
        index=index, name=name, element=element,
        residue_name="LIG", residue_index=1, chain_id="A",
        x=x, y=0.0, z=0.0,
    )


def _chain_ligand(n, names):
    atoms = [_atom(i, names[i], "C", i * 1.5) for i in range(n)]
    return Ligand(
        filename="ref.sdf", name="ref", rdkit_mol=None,
        atoms=atoms, bonds=[(i, i + 1, 1) for i in range(n - 1)],
        heavy_atom_count=n, total_atom_count=n,
    )


def _element_ligand(n, elements, names):
    """Chain ligand with explicit per-atom elements and names."""
    atoms = [_atom(i, names[i], elements[i], i * 1.5) for i in range(n)]
    return Ligand(
        filename="ref.sdf", name="ref", rdkit_mol=None,
        atoms=atoms, bonds=[(i, i + 1, 1) for i in range(n - 1)],
        heavy_atom_count=n, total_atom_count=n,
    )


class TestAmbiguityPropagationAllPaths:
    def test_step1_retry_success_reports_duplicated_pose_names(self):
        """
        Real DD-199 fixture resolves via Step 1; its pose duplicates
        C/N/O -- previously reported as an EMPTY ambiguity set.
        """
        ligand = LigandParser().parse(FIXTURES / "zinc23172771_ref.sdf")
        pose = DockingPoseParser().parse(FIXTURES / "zinc23172771_pose1.pdbqt")
        result = AtomMapper(ligand, pose).map_with_status()

        assert result.mapping_status == "complete"
        assert result.note.startswith("Resolved via DD-199 Step 1")
        assert result.ambiguous_pose_names == frozenset({"C", "N", "O"})
        assert result.ambiguous_reference_names == frozenset()
        assert result.matched_count == 31

    def test_identity_gate_failure_reports_ambiguity_and_fails_loud(self):
        """
        Identity-gate refusal (3-atom chain vs 4-atom chain, all pose
        names duplicated 'C'): failed status, empty mappings, and the
        ambiguity provenance carried on the result.
        """
        ligand = _chain_ligand(3, ["C1", "C2", "C3"])
        pose = DockingPose(pose_number=1, atoms=[_atom(i, "C", "C", i * 1.5) for i in range(4)])
        result = AtomMapper(ligand, pose).map_with_status()

        assert result.mapping_status == "failed"
        assert "Heavy-atom count differs" in (result.note or "")
        assert result.mappings == []
        assert result.ambiguous_pose_names == frozenset({"C"})
        assert result.ambiguous_reference_names == frozenset()

    def test_exhausted_failure_reports_ambiguity_on_both_sides(self):
        """
        The final all-strategies-exhausted return is the one path that is
        reached only after the DD-199 identity gate, Step 1 and Step 2 have
        all declined -- so it is not covered by the two tests above, which
        stop at the identity gate.

        Construction: two 12-atom chains with the SAME elemental multiset
        (6 C, 6 N) but a different ORDER, so the identity gate passes
        (counts/ring/degree all agree) while the element-labelled graph
        match and the element-labelled MCS both come up short. Names are
        duplicated on both sides so the ambiguity lands in BOTH sets.

        Values were probed against the real code, not read off it: with the
        two `ambiguous_*` arguments removed from the exhausted return, both
        sets come back empty, so this assertion is a real guard.
        """
        n = 12
        reference_elements = ["C", "N"] * 6          # C N C N ...
        pose_elements = ["C"] * 6 + ["N"] * 6         # C-block, then N-block
        reference_names = ["C"] * 6 + ["N"] * 6       # both names duplicated

        ligand = _element_ligand(n, reference_elements, reference_names)
        pose = DockingPose(
            pose_number=1,
            atoms=[_atom(i, "C", pose_elements[i], i * 1.5) for i in range(n)],
        )

        result = AtomMapper(ligand, pose).map_with_status()

        assert result.mapping_status == "failed"
        assert "All AtomMapper strategies exhausted" in (result.note or "")
        assert result.mappings == []
        assert result.matched_count == 0
        assert result.ambiguous_pose_names == frozenset({"C"})
        assert result.ambiguous_reference_names == frozenset({"C", "N"})
