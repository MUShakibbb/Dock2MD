"""
Regression + adversarial tests for DD-199's `AtomMapper` hardening
(identity gate, Step 1 bond-perception threshold retry, Step 2 MCS
permissive partial matching), against PR #49's approved design.

Real-fixture coverage
----------------------
- `zinc23172771_ref.sdf` / `zinc23172771_pose1.pdbqt`: the ACTUAL frozen
  reference and docked pose (model 1 of the real 9-model PDBQT) from the
  real `erbb2` DEKOIS D1/D3 screen, copied verbatim from
  `campaign/DEKOIS/erbb2/{ligands,poses_clean}/` -- not modified. This is
  the real DD-196 `MissingHeavyAtomError` occurrence.
- `pygl_out_ref.sdf`: the ACTUAL frozen reference ligand for the DN-010
  `pygl-out` occurrence, copied verbatim from
  `campaign/DEKOIS/pygl-out/pygl-out_ref.sdf`. The docking pose that
  actually failed for this compound (a real GNINA Step-0 redocking run)
  existed only inside a `validate-docking` temp workspace
  (`/tmp/dock2md_validate_*`) that no longer exists -- `redocking_
  validation.py` never persists the raw docked PDBQT on failure, and the
  real run is long over. `pygl_out_ref.sdf`'s real atoms/bonds/local
  symmetry (two trimethylphenyl rings) are used directly below wherever
  the test is about *this ligand's own topology*; where the test needs a
  docked pose exhibiting the specific "one mis-perceived bond" mechanism
  the DD-199 amendment identified (GNINA's specific coordinates tripping
  RDKit's default connectivity perception), a synthetic pose is used
  instead and is labeled as such -- this is disclosed, not silently
  substituted.

Adversarial coverage (constructed, not real data): constitutional
isomers, symmetric ligands, reordered atoms, missing atoms, a single
mis-perceived bond, and genuinely different reference/pose molecules.
"""

from __future__ import annotations

import math
from pathlib import Path

import pytest

from dock2md.chemistry import AtomMapper, ConnectivityMatcher
from dock2md.exceptions import MissingHeavyAtomError
from dock2md.models import Atom, DockingPose, Ligand
from dock2md.parser import DockingPoseParser, LigandParser

FIXTURES = Path(__file__).parent.parent / "fixtures" / "dd199_atommapper"


def _atom(index: int, name: str, element: str, x: float, y: float, z: float) -> Atom:
    return Atom(
        index=index, name=name, element=element,
        residue_name="LIG", residue_index=1, chain_id="A",
        x=x, y=y, z=z,
    )


def _hexagon_with_two_substituents(bond_1_2_length: float) -> list[tuple[float, float, float]]:
    """
    Coordinates for a 6-membered ring (indices 0-5) with one substituent
    atom on ring position 0 and one on ring position 3 (para), scaled so
    unperturbed ring bonds are ~1.39 A. `bond_1_2_length` sets the
    distance between ring atoms 1 and 2 specifically, so callers can
    reproduce an intact ring (1.39) or a single stretched/mis-perceived
    bond (>1.97, RDKit's default "connect-the-dots" cutoff for two
    carbons at `covFactor=1.3`).
    """

    radius = 1.39 / (2 * math.sin(math.pi / 6))
    coords = [
        (radius * math.cos(math.radians(60 * k)), radius * math.sin(math.radians(60 * k)), 0.0)
        for k in range(6)
    ]

    x1, y1, z1 = coords[1]
    x2, y2, z2 = coords[2]
    dx, dy, dz = x2 - x1, y2 - y1, z2 - z1
    current_length = math.dist((x1, y1, z1), (x2, y2, z2))
    scale = bond_1_2_length / current_length
    coords[2] = (x1 + dx * scale, y1 + dy * scale, z1 + dz * scale)

    for ring_index in (0, 3):
        x, y, z = coords[ring_index]
        norm = math.hypot(x, y)
        unit_x, unit_y = x / norm, y / norm
        coords.append((x + unit_x * 1.5, y + unit_y * 1.5, 0.0))

    return coords


# ==========================================================
# Real fixture: erbb2 / ZINC23172771 (DD-196's second occurrence)
# ==========================================================


class TestRealErbb2Zinc23172771:
    """
    The real, frozen reference/pose pair that DD-196's amendment
    re-characterized: 31 heavy atoms on both sides (C23 N4 O3 S1),
    duplicate unnumbered C/N/O pose atom names, name-match and default
    exact-graph-isomorphism both genuinely fail (empirically confirmed:
    the pose's default-perceived graph has one spurious extra bond --
    ring count 4 vs. the reference's 3, degree-sequence delta exactly 2).
    """

    @pytest.fixture()
    def ligand(self):
        return LigandParser().parse(FIXTURES / "zinc23172771_ref.sdf")

    @pytest.fixture()
    def pose(self):
        return DockingPoseParser().parse(FIXTURES / "zinc23172771_pose1.pdbqt", pose=1)

    def test_default_strategies_and_default_perception_disagree_on_ring_count(self, ligand, pose):
        """
        Establishes the real failure mechanism directly: the pose's
        DEFAULT-perceived graph is NOT isomorphic to the reference (one
        spurious extra ring), which is why strategies 1-3 (unchanged by
        DD-199) still fail on this compound exactly as DN-010/DD-196
        originally found.
        """

        reference_heavy = AtomMapper._heavy_atoms(ligand.atoms)
        pose_heavy = AtomMapper._heavy_atoms(pose.atoms)

        reference_adjacency = ConnectivityMatcher.adjacency_from_bonds(
            reference_heavy, ligand.bonds
        )
        pose_adjacency = ConnectivityMatcher.perceive_adjacency(pose_heavy)

        assert ConnectivityMatcher.ring_count(reference_adjacency) == 3
        assert ConnectivityMatcher.ring_count(pose_adjacency) == 4

        assignment = ConnectivityMatcher.isomorphism(
            reference_adjacency,
            [a.element.strip().upper() for a in reference_heavy],
            pose_adjacency,
            [a.element.strip().upper() for a in pose_heavy],
        )
        assert assignment is None

    def test_map_with_status_resolves_complete_via_step1(self, ligand, pose):
        """
        DD-199 Step 1 (bond-perception threshold retry) finds an
        alternate perception under which the FULL exact isomorphism
        succeeds -- this is what actually fixes the real compound, not
        Step 2's permissive matching.
        """

        result = AtomMapper(ligand, pose).map_with_status()

        assert result.mapping_status == "complete"
        assert result.matched_count == 31
        assert result.reference_heavy_count == 31
        assert result.match_fraction == 1.0
        assert len(result.unmatched_reference_atoms) == 0
        assert "Step 1" in (result.note or "")

    def test_map_now_succeeds_instead_of_raising(self, ligand, pose):
        """
        The historical, unmodified contract: before DD-199, this exact
        real pair raised `MissingHeavyAtomError` (DD-196's second
        occurrence). It must now succeed via the plain `map()` entry
        point every existing caller uses -- no caller needs to change.
        """

        mappings = AtomMapper(ligand, pose).map()

        assert len(mappings) == 31
        matched_names = {m.reference_atom.name for m in mappings}
        assert matched_names == {a.name for a in AtomMapper._heavy_atoms(ligand.atoms)}

    def test_deterministic_across_reruns(self, ligand, pose):

        first = AtomMapper(ligand, pose).map_with_status()
        second = AtomMapper(ligand, pose).map_with_status()

        assert first.mapping_status == second.mapping_status == "complete"
        first_pairs = {(m.reference_atom.name, m.docking_atom.name, m.docking_atom.x) for m in first.mappings}
        second_pairs = {(m.reference_atom.name, m.docking_atom.name, m.docking_atom.x) for m in second.mappings}
        assert first_pairs == second_pairs


# ==========================================================
# Real fixture: pygl-out's real reference ligand
# ==========================================================


class TestRealPyglOutReference:
    """
    `pygl_out_ref.sdf` is the real, frozen DN-010 reference ligand (37
    heavy atoms, real local symmetry from two trimethylphenyl rings).
    The pose that actually failed no longer exists on disk (see module
    docstring) -- these tests use the reference's real topology paired
    with a pose built from its own real coordinates (reordered and
    ambiguously named, exactly as a real PDBQT ROOT/BRANCH-reordered,
    unnumbered-atom-name pose would be), which is something we CAN
    verify against real chemistry.
    """

    @pytest.fixture()
    def ligand(self):
        return LigandParser().parse(FIXTURES / "pygl_out_ref.sdf")

    def test_reference_has_37_heavy_atoms_and_real_local_symmetry(self, ligand):

        heavy = AtomMapper._heavy_atoms(ligand.atoms)
        assert len(heavy) == 37

        adjacency = ConnectivityMatcher.adjacency_from_bonds(heavy, ligand.bonds)
        # Confirmed real local symmetry: at least one repeated
        # (element, degree, neighbor-element-multiset) signature among
        # the heavy atoms -- the raw material that makes exact-
        # isomorphism search combinatorially harder.
        signatures = [
            (
                heavy[i].element.strip().upper(),
                len(adjacency[i]),
                tuple(sorted(heavy[j].element.strip().upper() for j in adjacency[i])),
            )
            for i in adjacency
        ]
        assert len(set(signatures)) < len(signatures)

    def test_reordered_ambiguously_named_pose_from_real_coordinates_still_resolves_complete(self, ligand):
        """
        Regression: a pose built from the reference's OWN real,
        unperturbed coordinates (reordered, duplicate-named -- exactly
        what a correctly-docked real PDBQT looks like) must still
        resolve via the existing, unmodified strategy 3 (default graph
        fallback) -- this is the real "Vina pose succeeds" side of the
        pygl-out story, and DD-199 must not have changed it.
        """

        reference_heavy = AtomMapper._heavy_atoms(ligand.atoms)

        rng_order = list(range(len(reference_heavy)))
        # deterministic "shuffle": reverse plus a rotation, not random --
        # keeps the test reproducible without seeding a PRNG.
        rng_order = rng_order[::-1]

        pose_atoms = [
            _atom(
                position,
                reference_heavy[original].element.strip().upper(),
                reference_heavy[original].element,
                reference_heavy[original].x,
                reference_heavy[original].y,
                reference_heavy[original].z,
            )
            for position, original in enumerate(rng_order)
        ]
        pose = DockingPose(pose_number=1, atoms=pose_atoms)

        result = AtomMapper(ligand, pose).map_with_status()

        assert result.mapping_status == "complete"
        assert result.matched_count == 37
        # Resolved by strategy 3 (unchanged), not a DD-199 step.
        assert result.note is None


# ==========================================================
# Synthetic: representative single-mis-perceived-bond + symmetry case
# ==========================================================


def _synthetic_symmetric_ligand_and_pose(bond_1_2_length: float):
    """
    A small, fully hand-built, clearly-synthetic molecule reproducing
    the mechanism identified in the DD-199 amendment: local two-fold
    ring symmetry (para-substituted 6-ring, substituents swap under a
    180-degree rotation -- the same shape as pygl-out's two equivalent
    trimethylphenyl rings, at a scale simple enough to hand-verify) plus
    a pose whose bond-graph perception can be made to miss exactly one
    real bond. 8 heavy atoms: 6 ring (C) + 2 substituents (N, so
    composition isn't uniform and positional fallback can't blindly
    "succeed" by pairing same-element atoms in the wrong order).
    """

    elements = ["C", "C", "C", "C", "C", "C", "N", "N"]
    bonds = [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (5, 0, 1), (0, 6, 1), (3, 7, 1)]

    reference_coords = _hexagon_with_two_substituents(1.39)  # intact geometry
    reference_atoms = [
        _atom(i, f"{elements[i]}{i + 1}", elements[i], *reference_coords[i])
        for i in range(8)
    ]
    ligand = Ligand(
        filename="synthetic_symmetric.sdf", name="synthetic_symmetric_ligand",
        rdkit_mol=None, atoms=reference_atoms, bonds=bonds,
        heavy_atom_count=8, total_atom_count=8,
    )

    pose_coords = _hexagon_with_two_substituents(bond_1_2_length)
    reorder = [3, 7, 0, 6, 1, 4, 2, 5]  # ROOT/BRANCH-style reordering
    pose_atoms = [
        _atom(
            new_position,
            elements[original],  # ambiguous, unnumbered pose name
            elements[original],
            *pose_coords[original],
        )
        for new_position, original in enumerate(reorder)
    ]
    pose = DockingPose(pose_number=1, atoms=pose_atoms)

    return ligand, pose


class TestSyntheticSymmetricSingleBadEdge:

    def test_intact_geometry_resolves_complete_via_existing_strategy(self):
        """Sanity baseline: with NO bond perturbed, strategy 3 (unchanged) succeeds."""

        ligand, pose = _synthetic_symmetric_ligand_and_pose(bond_1_2_length=1.39)
        result = AtomMapper(ligand, pose).map_with_status()

        assert result.mapping_status == "complete"
        assert result.matched_count == 8

    def test_single_stretched_bond_produces_partial_not_silently_complete(self):
        """
        Stretching ring bond 1-2 to 2.05 A puts it just past RDKit's
        default connectivity-perception cutoff for two carbons (~1.97 A
        at covFactor=1.3): the pose's perceived graph is missing exactly
        one real bond. Empirically, no single alternate `cov_factor`
        recovers this exact bond without ALSO introducing a spurious one
        elsewhere (the ring's substituents sit close enough to each
        other that a looser threshold creates a new false edge instead)
        -- so Step 1 does not resolve this case, and it correctly falls
        through to Step 2's MCS partial match. This is deliberately
        chosen BECAUSE it demonstrates Step 2, not Step 1 -- both steps
        need real coverage.
        """

        ligand, pose = _synthetic_symmetric_ligand_and_pose(bond_1_2_length=2.05)
        result = AtomMapper(ligand, pose).map_with_status()

        assert result.mapping_status == "partial"
        assert result.matched_count == 8
        assert result.match_fraction == 1.0
        assert "Step 2" in (result.note or "")
        # S7 provenance must survive the partial-return path.
        assert result.ambiguous_pose_names == frozenset({"C", "N"})
        assert result.ambiguous_reference_names == frozenset()

        # DD-199 requirement: `map()` must NEVER surface a partial result.
        with pytest.raises(MissingHeavyAtomError):
            AtomMapper(ligand, pose).map()

    def test_partial_match_deterministic_across_reruns(self):

        ligand, pose = _synthetic_symmetric_ligand_and_pose(bond_1_2_length=2.05)

        first = AtomMapper(ligand, pose).map_with_status()
        second = AtomMapper(ligand, pose).map_with_status()

        assert first.mapping_status == second.mapping_status == "partial"
        first_pairs = sorted(
            (m.reference_atom.name, m.docking_atom.name, round(m.docking_atom.x, 6))
            for m in first.mappings
        )
        second_pairs = sorted(
            (m.reference_atom.name, m.docking_atom.name, round(m.docking_atom.x, 6))
            for m in second.mappings
        )
        assert first_pairs == second_pairs


# ==========================================================
# Adversarial cases
# ==========================================================


class TestIdentityGateTolerance:
    """
    Issue #488 / DN-043: what the identity gate's two tolerances mean, on
    real molecule graphs. One added or removed bond moves the summed
    degree-rank difference by exactly 2; one RELOCATED bond by 0, 2 or 4
    with the ring count moving by at most 1; two spurious bonds move the
    ring count by 2 and are refused by the ring gate. Hence the degree
    tolerance of 4 and the ring tolerance of 1.
    """

    SMILES = ["CC(=O)Oc1ccccc1C(=O)O", "c1ccc2ccccc2c1", "C1CC1C(C)(C)C"]

    @staticmethod
    def _adjacency(smiles):
        from rdkit import Chem

        mol = Chem.MolFromSmiles(smiles)
        adj = {a.GetIdx(): set() for a in mol.GetAtoms()}
        for b in mol.GetBonds():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            adj[i].add(j)
            adj[j].add(i)
        return adj

    @staticmethod
    def _delta(ref, pose):
        from dock2md.chemistry import ConnectivityMatcher as CM

        degree = sum(
            abs(a - b) for a, b in zip(CM.degree_sequence(ref), CM.degree_sequence(pose))
        )
        return degree, abs(CM.ring_count(ref) - CM.ring_count(pose))

    @staticmethod
    def _edit(adj, remove=(), add=()):
        out = {k: set(v) for k, v in adj.items()}
        for i, j in remove:
            out[i].discard(j)
            out[j].discard(i)
        for i, j in add:
            out[i].add(j)
            out[j].add(i)
        return out

    @classmethod
    def _edges_and_non_edges(cls, adj):
        import itertools

        edges = sorted({tuple(sorted((i, j))) for i in adj for j in adj[i]})
        non = [e for e in itertools.combinations(sorted(adj), 2) if e not in set(edges)]
        return edges, non

    def test_the_shipped_tolerances(self):
        from dock2md.chemistry import AtomMapper

        assert AtomMapper._MAX_RING_COUNT_DELTA == 1
        assert AtomMapper._MAX_DEGREE_SEQUENCE_DELTA == 4

    def test_one_added_or_removed_bond_is_degree_delta_two(self):
        for smiles in self.SMILES:
            adj = self._adjacency(smiles)
            edges, non = self._edges_and_non_edges(adj)
            for e in non:
                degree, ring = self._delta(adj, self._edit(adj, add=[e]))
                assert (degree, ring) == (2, 1)
            for e in edges:
                degree, ring = self._delta(adj, self._edit(adj, remove=[e]))
                assert degree == 2 and ring <= 1

    def test_one_relocated_bond_stays_within_the_shipped_tolerances(self):
        from dock2md.chemistry import AtomMapper

        seen = set()
        for smiles in self.SMILES:
            adj = self._adjacency(smiles)
            edges, non = self._edges_and_non_edges(adj)
            for e in edges:
                for f in non:
                    degree, ring = self._delta(adj, self._edit(adj, remove=[e], add=[f]))
                    seen.add(degree)
                    assert degree <= AtomMapper._MAX_DEGREE_SEQUENCE_DELTA
                    assert ring <= AtomMapper._MAX_RING_COUNT_DELTA
        assert 4 in seen, "a relocation reaching 4 is why the tolerance is not 2"

    def test_two_spurious_bonds_are_refused_by_the_ring_gate(self):
        import itertools

        from dock2md.chemistry import AtomMapper

        for smiles in self.SMILES:
            adj = self._adjacency(smiles)
            _edges, non = self._edges_and_non_edges(adj)
            for e, f in itertools.islice(itertools.combinations(non, 2), 60):
                degree, ring = self._delta(adj, self._edit(adj, add=[e, f]))
                assert ring == 2 > AtomMapper._MAX_RING_COUNT_DELTA


class TestAdversarialCases:

    def test_constitutional_isomers_same_composition_refused(self):
        """
        Two 8-atom (7 C + 1 N) skeletons with IDENTICAL element
        composition but grossly different connectivity: reference is a
        linear chain (degree sequence 1,2,2,2,2,2,2,1), pose is a star
        (one center bonded to all seven others: degree sequence
        7,1,1,1,1,1,1,1). The single N anchors one real, unambiguous
        name match on each side (at DIFFERENT structural positions,
        which is what makes this a genuine isomer case rather than the
        trivially-uniform-element case where positional fallback would
        blindly "succeed" with no name anchor to contradict it -- see
        `_synthetic_symmetric_ligand_and_pose`'s own heteroatoms for the
        same reason). Same atom count, same composition, same ring
        count (0 both), but a degree-sequence delta of 10 -- far beyond
        DD-199's single-mis-perceived-bond tolerance (4), and not even
        graph-isomorphic to begin with. The identity gate must refuse
        rather than let Step 1/Step 2 attempt a permissive match between
        two genuinely different skeletons.
        """

        n = 8
        # N at the chain's far end (index 7).
        reference_elements = ["C"] * 7 + ["N"]
        reference_atoms = [
            _atom(i, ("N" if reference_elements[i] == "N" else f"C{i + 1}"), reference_elements[i], float(i) * 1.5, 0.0, 0.0)
            for i in range(n)
        ]
        reference_bonds = [(i, i + 1, 1) for i in range(n - 1)]
        ligand = Ligand(
            filename="chain.sdf", name="linear_chain", rdkit_mol=None,
            atoms=reference_atoms, bonds=reference_bonds,
            heavy_atom_count=n, total_atom_count=n,
        )

        # Star pose: center atom 0 bonded to all others, positioned so
        # every bond length is a real, unambiguous single C-C/C-N bond
        # (1.47 A), each leg at a distinct angle so no two pose atoms
        # coincide or create spurious extra contacts. N placed at arm
        # position 4 -- a DIFFERENT structural role than the reference's
        # chain-end N -- so the one real name match (N<->N) actively
        # contradicts a naive positional pairing instead of coincidentally
        # agreeing with it.
        pose_elements = ["C"] + ["C"] * 3 + ["N"] + ["C"] * 3
        pose_atoms = [_atom(0, "C", "C", 0.0, 0.0, 0.0)]
        for k in range(1, n):
            angle = math.radians(360 * k / (n - 1))
            name = "N" if pose_elements[k] == "N" else "C"
            pose_atoms.append(
                _atom(k, name, pose_elements[k], 1.47 * math.cos(angle), 1.47 * math.sin(angle), 0.0)
            )
        pose = DockingPose(pose_number=1, atoms=pose_atoms)

        result = AtomMapper(ligand, pose).map_with_status()

        assert result.mapping_status == "failed"
        # Either invariant (ring count or degree sequence) can be the one
        # that trips first -- both independently reflect the same real
        # structural gap here, and either is a correct refusal reason.
        assert "beyond what a single mis-perceived bond would explain" in (result.note or "")

        with pytest.raises(MissingHeavyAtomError):
            AtomMapper(ligand, pose).map()

    def test_missing_atoms_pose_has_fewer_refused_before_any_permissive_attempt(self):
        """A pose short one heavy atom must refuse at the identity gate on count alone."""

        reference_atoms = [_atom(i, f"C{i + 1}", "C", float(i), 0.0, 0.0) for i in range(6)]
        reference_bonds = [(i, i + 1, 1) for i in range(5)]
        ligand = Ligand(
            filename="chain6.sdf", name="chain6", rdkit_mol=None,
            atoms=reference_atoms, bonds=reference_bonds,
            heavy_atom_count=6, total_atom_count=6,
        )

        pose_atoms = [_atom(i, "C", "C", float(i), 0.0, 0.0) for i in range(5)]  # one short
        pose = DockingPose(pose_number=1, atoms=pose_atoms)

        result = AtomMapper(ligand, pose).map_with_status()

        assert result.mapping_status == "failed"
        assert "Heavy-atom count differs" in (result.note or "")

    def test_genuinely_different_molecules_different_composition_refused(self):
        """
        Same atom count, but the pose substitutes one N for a reference
        O -- a real "wrong ligand paired with this pose" scenario, not a
        naming or geometry quirk. Composition mismatch must refuse
        outright.
        """

        reference_atoms = [
            _atom(0, "C1", "C", 0.0, 0.0, 0.0),
            _atom(1, "O2", "O", 1.4, 0.0, 0.0),
            _atom(2, "C3", "C", 2.8, 0.0, 0.0),
        ]
        reference_bonds = [(0, 1, 1), (1, 2, 1)]
        ligand = Ligand(
            filename="cocC.sdf", name="c_o_c", rdkit_mol=None,
            atoms=reference_atoms, bonds=reference_bonds,
            heavy_atom_count=3, total_atom_count=3,
        )

        pose_atoms = [
            _atom(0, "C", "C", 0.0, 0.0, 0.0),
            _atom(1, "N", "N", 1.4, 0.0, 0.0),  # O -> N substitution
            _atom(2, "C", "C", 2.8, 0.0, 0.0),
        ]
        pose = DockingPose(pose_number=1, atoms=pose_atoms)

        result = AtomMapper(ligand, pose).map_with_status()

        assert result.mapping_status == "failed"
        assert "Elemental composition differs" in (result.note or "")

    def test_pure_reorder_no_perception_error_resolves_complete_via_existing_strategy(self):
        """
        Adversarial "reordered atoms" case with NO connectivity error at
        all: pure ROOT/BRANCH-style reordering of an otherwise-perfect
        pose. Must resolve via the pre-existing, unmodified graph
        fallback (strategy 3) -- confirms DD-199 changed nothing about
        this already-working path.
        """

        reference_atoms = [_atom(i, f"C{i + 1}", "C", float(i) * 1.5, 0.0, 0.0) for i in range(6)]
        reference_bonds = [(i, i + 1, 1) for i in range(5)]
        ligand = Ligand(
            filename="chain6b.sdf", name="chain6b", rdkit_mol=None,
            atoms=reference_atoms, bonds=reference_bonds,
            heavy_atom_count=6, total_atom_count=6,
        )

        reorder = [5, 0, 4, 1, 3, 2]
        pose_atoms = [
            _atom(position, "C", "C", float(original) * 1.5, 0.0, 0.0)
            for position, original in enumerate(reorder)
        ]
        pose = DockingPose(pose_number=1, atoms=pose_atoms)

        result = AtomMapper(ligand, pose).map_with_status()

        assert result.mapping_status == "complete"
        assert result.matched_count == 6
        assert result.note is None


# ==========================================================
# `MappingResult` contract
# ==========================================================


class TestMappingResultContract:

    def test_match_fraction_property(self):

        from dock2md.models import MappingResult

        complete = MappingResult(mapping_status="complete", reference_heavy_count=10, matched_count=10)
        partial = MappingResult(mapping_status="partial", reference_heavy_count=10, matched_count=7)
        failed = MappingResult(mapping_status="failed", reference_heavy_count=10, matched_count=0)

        assert complete.match_fraction == 1.0
        assert partial.match_fraction == pytest.approx(0.7)
        assert failed.match_fraction == 0.0

    def test_map_never_returns_a_bare_list_for_non_complete_status(self):
        """
        DD-199's opt-in rule, checked directly against the type contract:
        `AtomMapper.map()` returns `list[AtomMapping]` and only ever does
        so for a "complete" result; anything else raises. There is no
        code path in `map()` that can hand back a partial mapping.
        """

        ligand, pose = _synthetic_symmetric_ligand_and_pose(bond_1_2_length=2.05)

        result = AtomMapper(ligand, pose).map_with_status()
        assert result.mapping_status == "partial"

        with pytest.raises(MissingHeavyAtomError):
            AtomMapper(ligand, pose).map()


# ==========================================================
# Step 1 / Step 2 unit-level coverage (review follow-up)
# ==========================================================


class TestStepLevelCoverage:
    """
    Direct, unit-level checks on `_graph_fallback_retry_thresholds`
    (Step 1) and `ConnectivityMatcher.partial_match_mcs` (Step 2) in
    isolation, added after a code review specifically asked for
    "invalid threshold retry" coverage (a case no variant resolves) and
    for confirmation that Step 2 tolerates a malformed perceived graph
    rather than silently giving up on it.
    """

    def test_invalid_threshold_retry_returns_none_not_a_wrong_mapping(self):
        """
        The synthetic single-stretched-bond case (see
        `TestSyntheticSymmetricSingleBadEdge`) is deliberately one where
        NO alternate `cov_factor` variant recovers the correct bond
        without also introducing a spurious one elsewhere. Step 1 must
        return None outright -- never a wrong/inconsistent mapping --
        so the pipeline correctly falls through to Step 2 rather than
        accepting a bad isomorphism.
        """

        ligand, pose = _synthetic_symmetric_ligand_and_pose(bond_1_2_length=2.05)
        reference_heavy = AtomMapper._heavy_atoms(ligand.atoms)
        pose_heavy = AtomMapper._heavy_atoms(pose.atoms)
        name_mappings, _ = AtomMapper._map_by_name(reference_heavy, pose_heavy)

        result = AtomMapper._graph_fallback_retry_thresholds(
            reference_heavy, pose_heavy, name_mappings, ligand.bonds
        )

        assert result is None

    def test_step2_tolerates_a_spurious_high_valence_atom_in_the_perceived_graph(self):
        """
        Regression for a real bug found during code review: `build_mol`
        inside `ConnectivityMatcher.partial_match_mcs` sanitizes the
        geometry-perceived pose graph with RDKit's default valence check
        (`SANITIZE_PROPERTIES`). A mis-perceived pose graph -- exactly
        the input Step 2 exists to handle -- can produce a spurious
        high-degree atom; if that atom is carbon/nitrogen/oxygen (unlike
        the one real tested case, erbb2/ZINC23172771, where the spurious
        bond happened to land on a valence-tolerant sulfur), the
        resulting `AtomValenceException` was being caught by the
        surrounding broad `except Exception` and silently returned None
        -- Step 2 failing closed on the very input it is supposed to
        recover from. Fixed by also excluding `SANITIZE_PROPERTIES`
        (topology only is needed here, not valid organic valence).
        """

        # Reference: a plain 6-membered carbon ring, a real valid
        # topology. Pose: the SAME 6 atoms, but atom 0's perceived
        # adjacency additionally includes every other atom -- an
        # impossible degree-5 carbon, the exact failure mode a
        # mis-perceived geometry can produce.
        reference_adjacency = {0: {1, 5}, 1: {0, 2}, 2: {1, 3}, 3: {2, 4}, 4: {3, 5}, 5: {4, 0}}
        reference_elements = ["C"] * 6

        pose_adjacency = {
            0: {1, 2, 3, 4, 5}, 1: {0, 2}, 2: {0, 1, 3},
            3: {2, 0, 4}, 4: {3, 0, 5}, 5: {4, 0},
        }
        pose_elements = ["C"] * 6

        assignment = ConnectivityMatcher.partial_match_mcs(
            reference_adjacency, reference_elements, pose_adjacency, pose_elements
        )

        assert assignment is not None
        assert len(assignment) >= 3  # some real partial coverage, not a crash-to-None
