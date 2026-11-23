"""
chemistry.py

Chemical reconstruction engine for Dock2MD.

Responsibilities
----------------
* Heavy-atom mapping
* Coordinate transfer
* Hydrogen-coordinate optimization
* Bond-order preservation
* MD-ready ligand reconstruction

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import logging
import math
from copy import deepcopy

from .exceptions import (
    AtomMismatchError,
    ChemistryMismatchError,
    ChiralInversionError,
    CoordinateTransferError,
    DuplicateAtomNameError,
    MissingHeavyAtomError,
    StereochemicalAmbiguityError,
)

from .models import (
    Atom,
    AtomMapping,
    ComparisonResult,
    DockingPose,
    Ligand,
    MappingResult,
)

from .rdkit_utils import RDKitTopologyExtractor, rdkit_element_symbol


logger = logging.getLogger(__name__)


# ==========================================================
# Connectivity Matcher
# ==========================================================


class ConnectivityMatcher:
    """
    Geometry-perceived bond-graph matching, shared by `AtomMapper`
    (reference ligand vs. docking pose) and `LigandComparator`
    (reference complex ligand vs. target complex ligand).

    Neither consumer can always rely on names or file order to
    correspond atoms between two heavy-atom sets -- PDBQT reorders
    atoms into ROOT/BRANCH torsion-tree order, and two independently
    written complex PDBs have no reason to agree on either atom names
    or order at all. Connectivity (which atom is bonded to which) is
    the one thing that has to be structurally true regardless of
    naming or ordering, so it's the most robust common signal both
    consumers fall back to.
    """

    # Backtracking search nodes are capped so a pathologically
    # symmetric molecule (many atoms sharing element + degree) can't
    # hang the caller instead of just failing over to its own
    # informative error.
    SEARCH_BUDGET = 200_000

    # ------------------------------------------------------

    @staticmethod
    def perceive_adjacency(
        atoms: list[Atom],
        *,
        use_vdw: bool = False,
        cov_factor: float = 1.3,
    ) -> dict[int, set[int]] | None:
        """
        Perceive a heavy-atom bond graph from 3D coordinates alone.

        Used whenever the source file doesn't fully record
        connectivity itself: PDBQT's ROOT/BRANCH records only capture
        the single bond connecting one rigid fragment to the next
        (bonds within a fragment aren't recorded at all), and a
        finished complex PDB typically has no CONECT records for the
        ligand at all. Geometry is the only signal left in both
        cases, so this uses RDKit's distance/covalent-radius-based
        connectivity perception.

        `use_vdw`/`cov_factor` (DD-199): every existing call site uses
        the defaults, which reproduce RDKit's "connect-the-dots"
        perception exactly as before -- `cov_factor` has no effect
        unless `use_vdw=True`. `AtomMapper`'s Step 1 threshold-retry
        fallback is the only caller that varies these, to recover from
        a single mis-perceived bond on geometry that connect-the-dots
        gets wrong.
        """

        from rdkit import Chem
        from rdkit.Chem import rdDetermineBonds
        from rdkit.Geometry import Point3D

        rwmol = Chem.RWMol()

        for atom in atoms:
            rwmol.AddAtom(Chem.Atom(rdkit_element_symbol(atom.element)))

        conformer = Chem.Conformer(len(atoms))

        for index, atom in enumerate(atoms):
            conformer.SetAtomPosition(
                index, Point3D(atom.x, atom.y, atom.z)
            )

        rwmol.AddConformer(conformer, assignId=True)

        molecule = rwmol.GetMol()
        rdDetermineBonds.DetermineConnectivity(
            molecule, useVdw=use_vdw, covFactor=cov_factor
        )

        adjacency: dict[int, set[int]] = {
            index: set() for index in range(len(atoms))
        }

        for bond in molecule.GetBonds():
            begin = bond.GetBeginAtomIdx()
            end = bond.GetEndAtomIdx()
            adjacency[begin].add(end)
            adjacency[end].add(begin)

        return adjacency

    # ------------------------------------------------------

    # DD-461: atomic numbers that are NOT metals (nonmetals, noble gases
    # and the metalloids B, Si, Ge, As, Sb, Te). Every other element is
    # treated as a metal by `is_metal`.
    _NON_METAL_ATOMIC_NUMBERS = frozenset({
        1, 2, 5, 6, 7, 8, 9, 10, 14, 15, 16, 17, 18,
        32, 33, 34, 35, 36, 51, 52, 53, 54, 85, 86,
    })

    @staticmethod
    def is_metal(element: str) -> bool:
        """DD-461: True for a metal element symbol (any case)."""

        from rdkit import Chem

        try:
            atomic_number = Chem.GetPeriodicTable().GetAtomicNumber(
                rdkit_element_symbol(element)
            )
        except Exception:
            return False

        return (
            atomic_number > 0
            and atomic_number not in ConnectivityMatcher._NON_METAL_ATOMIC_NUMBERS
        )

    @staticmethod
    def metal_metal_edge_count(
        adjacency: dict[int, set[int]],
        elements: list[str],
    ) -> int:
        """DD-461: number of edges in `adjacency` joining two metal atoms."""

        metal = [ConnectivityMatcher.is_metal(e) for e in elements]

        return sum(
            1
            for i, neighbors in adjacency.items()
            for j in neighbors
            if i < j and metal[i] and metal[j]
        )

    @staticmethod
    def drop_unlisted_metal_metal_edges(
        perceived_adjacency: dict[int, set[int]],
        perceived_elements: list[str],
        reference_adjacency: dict[int, set[int]],
        reference_elements: list[str],
    ) -> dict[int, set[int]]:
        """
        DD-461: remove metal-metal edges from a geometry-perceived graph,
        but only when the reference graph lists no metal-metal bond at
        all.

        Distance-based perception bonds two metals that sit within
        covalent range (Fe-Fe at 2.7 A in an Fe3S4 cluster), whether or
        not the chemistry has a bond there; the CCD reference for such a
        cluster lists only the metal-ligand bonds. If the reference has
        no metal-metal bond, a correct pose has none either, so every
        perceived metal-metal edge is an artefact of perception.

        The rule is deliberately whole-reference, not per pair: before a
        mapping exists there is no way to say which reference metal a
        pose metal corresponds to, so if the reference lists ANY
        metal-metal bond the perceived graph is returned unchanged. A
        graph with no metal-metal edge is also returned unchanged, so
        ligands without two bonded metals see no difference. Returns a
        new dict; the input is not modified.
        """

        if not ConnectivityMatcher.metal_metal_edge_count(
            perceived_adjacency, perceived_elements
        ):
            return perceived_adjacency

        if ConnectivityMatcher.metal_metal_edge_count(
            reference_adjacency, reference_elements
        ):
            return perceived_adjacency

        metal = [ConnectivityMatcher.is_metal(e) for e in perceived_elements]

        return {
            i: {j for j in neighbors if not (metal[i] and metal[j])}
            for i, neighbors in perceived_adjacency.items()
        }

    # ------------------------------------------------------

    @staticmethod
    def degree_sequence(adjacency: dict[int, set[int]]) -> tuple[int, ...]:
        """DD-199: sorted heavy-atom degree multiset, one identity invariant."""

        return tuple(sorted(len(neighbors) for neighbors in adjacency.values()))

    # ------------------------------------------------------

    @staticmethod
    def ring_count(adjacency: dict[int, set[int]]) -> int:
        """
        DD-199: cyclomatic number (independent-cycle count) of a heavy-atom
        bond graph -- edges - nodes + connected_components. Used as a
        second, independent identity invariant alongside heavy-atom count
        and elemental composition: two constitutional isomers can share
        both of those while differing in ring count, which count/
        composition alone would never catch.
        """

        nodes = len(adjacency)
        edges = sum(len(neighbors) for neighbors in adjacency.values()) // 2

        visited: set[int] = set()
        components = 0

        for start in adjacency:

            if start in visited:
                continue

            components += 1
            stack = [start]
            visited.add(start)

            while stack:
                node = stack.pop()
                for neighbor in adjacency[node]:
                    if neighbor not in visited:
                        visited.add(neighbor)
                        stack.append(neighbor)

        return edges - nodes + components

    # ------------------------------------------------------

    @classmethod
    def partial_match_mcs(
        cls,
        reference_adjacency: dict[int, set[int]],
        reference_elements: list[str],
        pose_adjacency: dict[int, set[int]],
        pose_elements: list[str],
    ) -> dict[int, int] | None:
        """
        DD-199 Step 2: maximum-common-substructure (MCS) partial atom
        correspondence between a reference ligand's known bond graph and
        a pose's perceived bond graph, for use only once strategies 1-3
        and Step 1's threshold retry have all failed to find a FULL exact
        isomorphism.

        Unlike `ConnectivityMatcher.isomorphism`, this does not require
        the same atom count or a total bijection -- it tolerates one or
        more mis-perceived/missing bonds (or a small number of genuinely
        unmatched atoms) by finding the largest subgraph common to both
        sides. Returns a partial mapping (reference position -> pose
        position) covering as many atoms as RDKit's MCS search finds in
        common, or None if RDKit is unavailable or the two graphs share
        no common substructure at all.

        Determinism (DD-199 amendment, symmetry tie-breaking): a
        symmetric molecule can admit more than one equally-valid MCS
        atom correspondence. This resolves ties by taking the
        lexicographically smallest matching index-tuple independently on
        each side (both indexed against the same MCS query pattern, so
        position `i` of the reference match and position `i` of the pose
        match always refer to the same query atom) -- deterministic
        across reruns on identical input, though not guaranteed to be
        the geometrically best of several symmetry-equivalent choices.
        """

        try:
            from rdkit import Chem
            from rdkit.Chem import rdFMCS
        except Exception as exc:
            logger.debug(
                "MCS partial match unavailable: RDKit rdFMCS import "
                "failed: %s",
                exc,
            )
            return None

        def build_mol(elements: list[str], adjacency: dict[int, set[int]]):
            rwmol = Chem.RWMol()
            for element in elements:
                rwmol.AddAtom(Chem.Atom(rdkit_element_symbol(element)))
            seen: set[tuple[int, int]] = set()
            for i, neighbors in adjacency.items():
                for j in neighbors:
                    key = (min(i, j), max(i, j))
                    if key in seen:
                        continue
                    seen.add(key)
                    rwmol.AddBond(key[0], key[1], Chem.BondType.SINGLE)
            mol = rwmol.GetMol()
            # DD-199 review finding: SANITIZE_PROPERTIES (RDKit's default
            # organic-valence check) must ALSO be excluded here, not just
            # KEKULIZE/SETAROMATICITY. This graph is built from
            # geometry-perceived bonds, which is exactly the situation
            # most likely to produce a spurious high-degree atom (a
            # mis-perceived extra bond) -- the one real case tested
            # (erbb2/ZINC23172771) happened to land its spurious bond on
            # a sulfur (valence 5 is legal there), which accidentally
            # masked this: a carbon/nitrogen/oxygen version of the same
            # perception artifact raises `AtomValenceException`, caught
            # by the broad `except Exception` below, and silently
            # returns None -- Step 2 failing exactly on the malformed
            # graphs it exists to recover from. Only graph TOPOLOGY
            # (element identity + adjacency) is used below
            # (`atomCompare=CompareElements`, `bondCompare=CompareAny`);
            # no downstream step needs valid organic valence.
            Chem.SanitizeMol(
                mol,
                sanitizeOps=Chem.SANITIZE_ALL
                ^ Chem.SANITIZE_KEKULIZE
                ^ Chem.SANITIZE_SETAROMATICITY
                ^ Chem.SANITIZE_PROPERTIES,
            )
            return mol

        try:
            reference_mol = build_mol(reference_elements, reference_adjacency)
            pose_mol = build_mol(pose_elements, pose_adjacency)

            result = rdFMCS.FindMCS(
                [reference_mol, pose_mol],
                atomCompare=rdFMCS.AtomCompare.CompareElements,
                bondCompare=rdFMCS.BondCompare.CompareAny,
                ringMatchesRingOnly=False,
                completeRingsOnly=False,
                matchValences=False,
                timeout=10,
            )
        except Exception as exc:
            logger.debug("MCS partial match failed: %s", exc)
            return None

        if result.canceled or result.numAtoms == 0:
            return None

        pattern = Chem.MolFromSmarts(result.smartsString)
        if pattern is None:
            return None

        reference_matches = reference_mol.GetSubstructMatches(
            pattern, uniquify=True
        )
        pose_matches = pose_mol.GetSubstructMatches(pattern, uniquify=True)

        if not reference_matches or not pose_matches:
            return None

        reference_match = min(reference_matches)
        pose_match = min(pose_matches)

        return dict(zip(reference_match, pose_match))

    # ------------------------------------------------------

    @staticmethod
    def adjacency_from_bonds(
        atoms: list[Atom],
        bonds: list[tuple[int, int, int]],
    ) -> dict[int, set[int]]:
        """
        Build a bond graph from known (begin, end, order) bond tuples,
        keyed by position in `atoms`.

        Bonds touching an atom outside `atoms` (e.g. a hydrogen, when
        `atoms` is heavy-atoms-only) are silently dropped rather than
        raising -- callers routinely pass a bond list that includes
        atoms they've deliberately excluded from `atoms`.
        """

        position_by_index = {
            atom.index: position
            for position, atom in enumerate(atoms)
        }

        adjacency: dict[int, set[int]] = {
            position: set() for position in range(len(atoms))
        }

        for begin, end, _order in bonds:

            begin_position = position_by_index.get(begin)
            end_position = position_by_index.get(end)

            if begin_position is None or end_position is None:
                continue

            adjacency[begin_position].add(end_position)
            adjacency[end_position].add(begin_position)

        return adjacency

    # ------------------------------------------------------

    @classmethod
    def isomorphism(
        cls,
        left_adjacency: dict[int, set[int]],
        left_elements: list[str],
        right_adjacency: dict[int, set[int]],
        right_elements: list[str],
    ) -> dict[int, int] | None:
        """
        Find a bijection from left positions to right positions that
        preserves element identity and the full adjacency structure
        (both graphs must have the same atom count, so this is graph
        isomorphism, not subgraph matching).

        Backtracks over left positions ordered by descending degree
        (most constrained first), pruning candidates by element,
        degree, and neighbor-element multiset before ever checking
        adjacency consistency. Returns None if no isomorphism exists
        or if the search budget is exhausted.
        """

        size = len(left_elements)

        def neighbor_signature(
            adjacency: dict[int, set[int]],
            elements: list[str],
            position: int,
        ) -> tuple[str, ...]:
            return tuple(
                sorted(elements[n] for n in adjacency[position])
            )

        left_signatures = [
            neighbor_signature(left_adjacency, left_elements, i)
            for i in range(size)
        ]
        right_signatures = [
            neighbor_signature(right_adjacency, right_elements, j)
            for j in range(size)
        ]

        order = sorted(
            range(size),
            key=lambda i: -len(left_adjacency[i]),
        )

        candidates = [
            [
                j for j in range(size)
                if right_elements[j] == left_elements[i]
                and len(right_adjacency[j]) == len(left_adjacency[i])
                and right_signatures[j] == left_signatures[i]
            ]
            for i in range(size)
        ]

        assignment: dict[int, int] = {}
        used: set[int] = set()
        budget = [cls.SEARCH_BUDGET]

        def backtrack(position: int) -> dict[int, int] | None:

            if position == size:
                return dict(assignment)

            budget[0] -= 1

            if budget[0] <= 0:
                return None

            i = order[position]

            for j in candidates[i]:

                if j in used:
                    continue

                consistent = True

                for i2, j2 in assignment.items():
                    if (i2 in left_adjacency[i]) != (
                        j2 in right_adjacency[j]
                    ):
                        consistent = False
                        break

                if not consistent:
                    continue

                assignment[i] = j
                used.add(j)

                result = backtrack(position + 1)

                if result is not None:
                    return result

                del assignment[i]
                used.remove(j)

            return None

        return backtrack(0)


# ==========================================================
# Atom Mapper
# ==========================================================


class AtomMapper:
    """
    Map reference-ligand heavy atoms onto docking-pose atoms.

    Two correspondence strategies are combined:

    1. Name-based matching (preferred, and used wherever it's
       unambiguous). Atom names are compared directly. Docking-pose
       atom names that are NOT unique -- e.g. every carbon literally
       named "C" with no numbering, which real PDBQT files do produce
       -- cannot be used for name-based matching at all; those atoms
       are treated as unmatched by name rather than raising, so they
       can still be resolved below.

    2. Positional fallback, for whatever heavy atoms name-matching
       left unmatched -- whether because of ambiguous/duplicate pose
       names, or because the two files simply use different naming
       *schemes* (for example, an SDF reader may assign 'O3' using a
       running index across every atom, while OpenBabel/MGLTools-style
       ligand preparation commonly emits 'O1' using a per-element
       count). Atoms are paired by file order instead, but ONLY if
       that positional correspondence is consistent with every
       name-based match already found, and the heavy-atom element
       sequence is identical in order between ligand and pose. This
       relies on docking-prep tools preserving the source ligand's
       atom order, which holds for some ligand-preparation tools as
       long as no atoms are added, removed, or merged.

    3. Graph (connectivity) fallback, tried only if (2) is not
       usable. Real AutoDock/Vina PDBQT files reorder atoms into a
       ROOT/BRANCH torsion tree during preparation, which does NOT
       preserve the original ligand atom order whenever there is more
       than one rigid fragment -- so positional fallback routinely
       fails on genuine, correctly-docked poses, not just malformed
       ones. This strategy perceives the docking pose's heavy-atom
       bond graph directly from its 3D geometry (RDKit's
       `rdDetermineBonds`, since PDBQT does not otherwise encode
       intra-fragment connectivity), then finds a bijection onto the
       reference ligand's heavy-atom bond graph (from the reference's
       known bonds) using element, degree, and full adjacency as
       constraints. Symmetric molecules (e.g. two equivalent methyls)
       may admit more than one valid isomorphism; any one of them is
       chemically equivalent, so the first found is used.

    The cross-checks in (2) and (3) are the safety net: if a
    name-based match contradicts what positional order or the
    connectivity graph implies, that's treated as a genuine structural
    problem (the wrong ligand paired with this pose, dropped atoms,
    ...) rather than a naming quirk, and mapping fails loudly instead
    of guessing.

    Hydrogens are excluded entirely from both strategies, on both the
    ligand and the docking-pose side. Docking poses commonly omit
    hydrogens, or include only polar ones with inconsistent/duplicate
    names; hydrogen coordinates are reconstructed later, during
    optimization.

    Separately, if the REFERENCE ligand itself has duplicate heavy-atom
    names (a malformed MOL2, most plausibly), that is NOT treated the
    same as ambiguous pose names -- it fails loudly, since it would
    otherwise risk two different reference atoms silently mapping onto
    the same docking atom.
    """

    def __init__(
        self,
        ligand: Ligand,
        pose: DockingPose,
    ):
        self.ligand = ligand
        self.pose = pose

    # ------------------------------------------------------

    # DD-199: a Step 2 MCS partial match must cover at least this large a
    # fraction AND leave at most this many reference heavy atoms unmatched
    # to be accepted -- both conditions required. Provisional, per DD-199's
    # own text ("needs empirical setting"); the absolute cap is the
    # binding constraint on larger ligands, the fraction guards small ones.
    _MIN_PARTIAL_MATCH_FRACTION = 0.85
    _MAX_UNMATCHED_HEAVY_ATOMS = 5

    def map(self) -> list[AtomMapping]:
        """
        Create ligand-to-docking atom correspondence.

        Unchanged historical contract: returns a full mapping or raises
        `MissingHeavyAtomError`. A DD-199 "partial" result is NEVER
        returned here -- by design, only `map_with_status()` exposes it,
        so every existing caller keeps its exact current behavior except
        that a small number of previously-raising cases now succeed
        (DD-199 Step 1's threshold retry is still a full exact-isomorphism
        match, so it is safe to fold into the unconditional path).
        """

        result = self.map_with_status()

        if result.mapping_status == "complete":
            return result.mappings

        unmatched = ", ".join(
            atom.name for atom in result.unmatched_reference_atoms
        )
        pose_heavy = len(self._heavy_atoms(self.pose.atoms))
        if pose_heavy >= result.reference_heavy_count:
            # F-D5: nothing is missing. The pose has at least as many heavy
            # atoms as the reference, so the refusal is that they do not
            # match as a molecule (element or bond graph), not an absence.
            if not result.unmatched_reference_atoms:
                # DN-046: a "partial" result can cover every atom (the
                # fallback match ignored bond orders and dropped a bond).
                # Nothing is unplaced, so do not claim that it is.
                raise MissingHeavyAtomError(
                    f"The docking pose has {pose_heavy} heavy atoms and the "
                    f"reference ligand {result.reference_heavy_count}; every "
                    "atom can be paired, but the bonds perceived from the "
                    "pose are not the bonds of the reference, so the pose "
                    "is not accepted as the same molecule."
                    + self._macrocycle_hint()
                )
            raise MissingHeavyAtomError(
                f"The docking pose has {pose_heavy} heavy atoms and the "
                f"reference ligand {result.reference_heavy_count}, but they "
                "do not match as the same molecule (the elements, or the bonds "
                f"perceived from the pose, differ), so {len(result.unmatched_reference_atoms)} "
                f"reference atom(s) could not be placed: {unmatched}"
                + self._macrocycle_hint()
            )
        raise MissingHeavyAtomError(
            f"Missing docking heavy atoms: {unmatched}"
        )

    def _macrocycle_hint(self) -> str:
        """DD-476: a sentence naming a macrocycle reference as a likely reason for the refusal, or `""`."""

        from .macrocycle_check import macrocycle_reference_hint

        return macrocycle_reference_hint(getattr(getattr(self, "ligand", None), "rdkit_mol", None))

    # ------------------------------------------------------

    def map_with_status(self) -> MappingResult:
        """
        The mapping pipeline of `_map_with_status_core` (DD-199), with
        `MappingResult.name_evidence_used` set (DD-460).
        """

        result = self._map_with_status_core()
        result.name_evidence_used = not (
            self._synthetic_names(self._heavy_atoms(self.ligand.atoms))
            or self._synthetic_names(self._heavy_atoms(self.pose.atoms))
        )
        return result

    def _map_with_status_core(self) -> MappingResult:
        """
        DD-199: the full mapping pipeline, always returning a structured
        `MappingResult` with an explicit `mapping_status` in
        {"complete", "partial", "failed"} rather than raising on
        anything short of a full match.

        Strategies 1-3 (name / positional / exact graph) are byte-for-
        byte the same logic `map()` always ran, and behave identically
        to before. DD-199 adds two more steps, tried only once all three
        of those are exhausted:

        - Step 0: a mandatory reference<->pose identity gate (heavy-atom
          count, elemental composition, and -- once a candidate perceived
          graph exists -- ring count and degree-sequence multiset). A
          mismatch on any of these refuses outright; no permissive
          matching is attempted on a pair that already looks like it
          might not be the same molecule.
        - Step 1: retries bond-graph perception with alternate
          RDKit connectivity-perception parameters, still requiring a
          FULL exact isomorphism via the existing `ConnectivityMatcher.
          isomorphism` -- this targets a single mis-perceived bond, not
          a loosening of the match itself, so a Step 1 success is
          reported as "complete", identical in meaning to a strategy-3
          success.
        - Step 2: RDKit MCS-based permissive partial matching, only if
          Step 1 also fails. Produces "partial" status with an explicit
          match fraction and the list of unmatched reference atoms; a
          candidate covering too few atoms (see
          `_MIN_PARTIAL_MATCH_FRACTION` / `_MAX_UNMATCHED_HEAVY_ATOMS`)
          is rejected outright rather than accepted at low confidence.
        """

        reference_heavy = self._heavy_atoms(self.ligand.atoms)
        pose_heavy = self._heavy_atoms(self.pose.atoms)

        if not reference_heavy:
            raise MissingHeavyAtomError(
                "Reference ligand has no heavy atoms."
            )

        if not pose_heavy:
            raise MissingHeavyAtomError(
                "Docking pose has no heavy atoms."
            )

        # DD-262 (F-12): Dock2MD's own Vina/Meeko PDBQT names every ligand
        # atom by its element alone (`C`, `C`, ..., `O`), so name matching
        # can never succeed on that path and the connectivity match below
        # is the designed route, not a sign of a mismatched pair. The three
        # messages that path emits drop to INFO; poses carrying real atom
        # names keep their WARNINGs. Logging only -- no mapping decision
        # depends on this check.
        if self._element_only_pose_names(pose_heavy):
            logger.info(
                "Docking pose atom names are element-only (Dock2MD/Meeko PDBQT "
                "convention); heavy atoms will be matched by connectivity."
            )

        # DD-455 / DD-458: a name Dock2MD generated from element + running
        # index (an SDF carries no atom names) is not evidence of identity:
        # `C5` is the fifth atom overall in a reference that interleaves its
        # hydrogens and the fifth heavy atom in a heavy-atom-only pose. Taking
        # it as a name match refused a correct pose (DD-455) and, in the other
        # direction, reported `complete` for a constitutional isomer without
        # consulting the graph (DD-458). With either side's names synthetic,
        # no name evidence is used: the positional fallback then refuses (it
        # needs a name anchor) and the connectivity strategies decide.
        if self._synthetic_names(reference_heavy) or self._synthetic_names(pose_heavy):
            logger.info(
                "Atom names of the %s are generated from element and index, "
                "so they are not used as evidence; heavy atoms will be "
                "matched by connectivity.",
                "reference ligand and docking pose"
                if self._synthetic_names(reference_heavy) and self._synthetic_names(pose_heavy)
                else "reference ligand"
                if self._synthetic_names(reference_heavy)
                else "docking pose",
            )
            name_mappings, unmatched = [], list(reference_heavy)
        else:
            name_mappings, unmatched = self._map_by_name(reference_heavy, pose_heavy)

        # S7 hardening: duplicated (ambiguous) heavy-atom names on
        # either side mean part of the mapping below rests on order- or
        # graph-based inference rather than unique name evidence.
        # Record them on the MappingResult itself -- not just in the
        # log emitted inside _map_by_name -- so that fact is visible
        # wherever the result travels.
        pose_name_counts: dict[str, int] = {}
        for atom in pose_heavy:
            key = atom.name.strip().upper()
            pose_name_counts[key] = pose_name_counts.get(key, 0) + 1
        ambiguous_pose_names = {
            name for name, count in pose_name_counts.items() if count > 1
        }
        reference_name_counts: dict[str, int] = {}
        for atom in reference_heavy:
            key = atom.name.strip().upper()
            reference_name_counts[key] = reference_name_counts.get(key, 0) + 1
        ambiguous_reference_names = {
            name for name, count in reference_name_counts.items() if count > 1
        }

        if not unmatched and self._mapping_preserves_reference_connectivity(
            name_mappings, reference_heavy, pose_heavy, self.ligand.bonds,
        ):
            logger.info(
                "Mapped %d heavy atoms by name.",
                len(name_mappings),
            )
            return MappingResult(
                mapping_status="complete",
                mappings=name_mappings,
                reference_heavy_count=len(reference_heavy),
                matched_count=len(name_mappings),
                ambiguous_pose_names=frozenset(ambiguous_pose_names),
                ambiguous_reference_names=frozenset(ambiguous_reference_names),
            )
        if not unmatched:
            logger.warning(
                "Atom names matched all %d heavy atoms, but that mapping "
                "breaks reference bond lengths or connectivity -- ignoring atom "
                "names and falling back to connectivity matching.",
                len(reference_heavy),
            )
            name_mappings = []
            unmatched = list(reference_heavy)

        #
        # Some or all heavy atoms had no name match. This is common
        # even between a fully-consistent ligand/pose pair: the first
        # atom of each element often coincidentally gets the same
        # number under both a global-index scheme and a per-element
        # scheme, so a *partial* name match is the realistic case,
        # not just a total mismatch.
        #
        # Before giving up, try a positional (file-order) fallback,
        # but only trust it if it AGREES with every name match already
        # found. Agreement is the safety check: if a name-based match
        # contradicts what positional order implies, that is a sign
        # of a genuine structural problem (wrong ligand paired with
        # this pose, dropped atoms, ...) rather than a harmless naming
        # difference, and mapping must not silently guess.
        #

        positional_mappings = self._positional_fallback(
            reference_heavy,
            pose_heavy,
            name_mappings,
        )

        if positional_mappings is not None and self._mapping_preserves_reference_connectivity(
            positional_mappings, reference_heavy, pose_heavy, self.ligand.bonds,
        ):

            logger.warning(
                "Atom names matched for only %d/%d heavy atoms; used "
                "positional fallback for the rest, cross-checked "
                "against the name matches that were found. Verify "
                "the output carefully if the ligand and docking pose "
                "came from unrelated preparation tools.",
                len(reference_heavy) - len(unmatched),
                len(reference_heavy),
            )

            return MappingResult(
                mapping_status="complete",
                mappings=positional_mappings,
                reference_heavy_count=len(reference_heavy),
                matched_count=len(positional_mappings),
                ambiguous_pose_names=frozenset(ambiguous_pose_names),
                ambiguous_reference_names=frozenset(ambiguous_reference_names),
            )
        if positional_mappings is not None:
            logger.warning(
                "Positional fallback with partial name anchors violates "
                "reference bond lengths or connectivity -- discarding name "
                "anchors and trying connectivity matching.",
            )
            name_mappings = []
            unmatched = list(reference_heavy)

        #
        # Positional order didn't work out either -- most likely
        # because the docking pose is a real AutoDock/Vina PDBQT
        # whose ROOT/BRANCH torsion tree reordered atoms during
        # preparation. Fall back to perceiving the pose's connectivity
        # from geometry and matching that graph onto the reference
        # ligand's known bond graph.
        #

        graph_mappings = self._graph_fallback(
            reference_heavy,
            pose_heavy,
            name_mappings,
            self.ligand.bonds,
        )

        if graph_mappings is not None and self._mapping_preserves_reference_bonds(
            graph_mappings, self.ligand.bonds,
        ):

            logger.log(
                logging.INFO if AtomMapper._element_only_pose_names(pose_heavy) else logging.WARNING,
                "Atom names/order matched for only %d/%d heavy atoms; "
                "used a geometry-perceived connectivity match for the "
                "rest, cross-checked against the name matches that "
                "were found. Verify the output carefully if the "
                "ligand and docking pose came from unrelated "
                "preparation tools.",
                len(reference_heavy) - len(unmatched),
                len(reference_heavy),
            )

            return MappingResult(
                mapping_status="complete",
                mappings=graph_mappings,
                reference_heavy_count=len(reference_heavy),
                matched_count=len(graph_mappings),
                ambiguous_pose_names=frozenset(ambiguous_pose_names),
                ambiguous_reference_names=frozenset(ambiguous_reference_names),
            )

        #
        # DD-199: strategies 1-3 are exhausted. Before attempting either
        # permissive fallback, the identity gate must pass -- a pair that
        # doesn't even agree on heavy-atom count, elemental composition,
        # ring count, or degree sequence is refused outright rather than
        # handed to a permissive matcher.
        #

        reference_adjacency = ConnectivityMatcher.adjacency_from_bonds(
            reference_heavy, self.ligand.bonds
        )

        identity_ok, identity_reason = self._identity_gate(
            reference_heavy, pose_heavy, reference_adjacency
        )

        if not identity_ok:

            #
            # DD-339: say what is wrong and what to do about it. This read
            # "DD-199 identity gate refused a permissive match for 'X':
            # ... Reporting the original name-match failure rather than
            # attempting Step 1/Step 2." -- a DD number, an internal gate
            # name and two internal strategy numbers, none of which a user
            # can act on or look up. The behaviour is unchanged; only the
            # sentence is. The DD-199 reference stays in the code comment
            # above, which is where a maintainer looks for it.
            #
            # DD-339 revision: the first version of this message read
            # "Reference and pose for 'X' do not describe the same molecule,
            # so no atom mapping was attempted ... a wrong
            # --ligand/--ligand-dir file is the usual cause." A review found
            # three overclaims in it, all of which this avoids. Mapping WAS
            # attempted -- name matching and the graph match both ran and
            # failed before this point; only the looser fallbacks are
            # skipped. Not every reason reaching here is an identity
            # mismatch: two are connectivity-perception failures, and the
            # ring-count and degree-sequence checks are tolerant heuristics
            # over a graph this method's own docstring calls imperfect. And
            # a wrong file is the usual cause of a count or composition
            # mismatch, not of a perception failure -- so the hint is
            # conditional, and `identity_reason` says which case this is.
            logger.warning(
                "Could not map '%s' onto its reference ligand, and did not "
                "try a looser match: %s If these should be the same "
                "molecule, check that --ligand/--ligand-dir points at the "
                "right file for this pose.",
                self.ligand.name,
                identity_reason,
            )

            return MappingResult(
                mapping_status="failed",
                mappings=[],
                reference_heavy_count=len(reference_heavy),
                matched_count=0,
                unmatched_reference_atoms=unmatched,
                ambiguous_pose_names=frozenset(ambiguous_pose_names),
                ambiguous_reference_names=frozenset(ambiguous_reference_names),
                note=identity_reason,
            )

        #
        # Step 1: retry bond-graph perception with alternate parameters,
        # still requiring a full exact isomorphism.
        #

        retry_mappings = self._graph_fallback_retry_thresholds(
            reference_heavy,
            pose_heavy,
            name_mappings,
            self.ligand.bonds,
        )

        if retry_mappings is not None and self._mapping_preserves_reference_bonds(
            retry_mappings, self.ligand.bonds,
        ):

            logger.warning(
                "DD-199 Step 1: atom names/order/default-perception "
                "graph match all failed for %d/%d heavy atoms; resolved "
                "via an alternate bond-perception threshold, still a "
                "full exact isomorphism. Verify the output carefully.",
                len(reference_heavy) - len(unmatched),
                len(reference_heavy),
            )

            return MappingResult(
                mapping_status="complete",
                mappings=retry_mappings,
                reference_heavy_count=len(reference_heavy),
                matched_count=len(retry_mappings),
                ambiguous_pose_names=frozenset(ambiguous_pose_names),
                ambiguous_reference_names=frozenset(ambiguous_reference_names),
                note="Resolved via DD-199 Step 1 (alternate "
                     "bond-perception threshold).",
            )

        #
        # Step 2: permissive MCS-based partial matching. Never silently
        # promoted to "complete" -- always reported as "partial", with
        # its match fraction and unmatched-atom list, so downstream code
        # cannot mistake it for a full-confidence reconstruction.
        #

        partial = self._mcs_partial_fallback(
            reference_heavy,
            pose_heavy,
            name_mappings,
            reference_adjacency,
        )

        if partial is not None:

            partial_mappings, matched_reference_indices = partial
            matched_count = len(partial_mappings)
            partial_unmatched = [
                atom for atom in reference_heavy
                if atom.index not in matched_reference_indices
            ]

            logger.warning(
                "DD-199 Step 2: no full mapping found for '%s'; a "
                "PARTIAL MCS-based match covers %d/%d heavy atoms "
                "(match_fraction=%.3f). This is NOT a complete "
                "reconstruction -- callers must opt in via "
                "map_with_status() and must not compare its RMSD "
                "against the complete-mapping gate.",
                self.ligand.name,
                matched_count,
                len(reference_heavy),
                matched_count / len(reference_heavy),
            )

            return MappingResult(
                mapping_status="partial",
                mappings=partial_mappings,
                reference_heavy_count=len(reference_heavy),
                matched_count=matched_count,
                ambiguous_pose_names=frozenset(ambiguous_pose_names),
                ambiguous_reference_names=frozenset(ambiguous_reference_names),
                unmatched_reference_atoms=partial_unmatched,
                note=(
                    f"DD-199 Step 2 MCS partial match: "
                    f"{matched_count}/{len(reference_heavy)} heavy "
                    "atoms matched."
                ),
            )

        return MappingResult(
            mapping_status="failed",
            mappings=[],
            reference_heavy_count=len(reference_heavy),
            matched_count=0,
            unmatched_reference_atoms=unmatched,
            ambiguous_pose_names=frozenset(ambiguous_pose_names),
            ambiguous_reference_names=frozenset(ambiguous_reference_names),
            note="All AtomMapper strategies exhausted, including "
                 "DD-199's permissive fallbacks.",
        )

    # ------------------------------------------------------

    # DD-199: ring-count/degree-sequence tolerance for the identity gate
    # below. A single added or removed bond (as in the DD-199 amendment
    # on pygl-out/erbb2) changes ring count by 0 or 1 and the sum of
    # absolute degree-sequence differences by 2 (one edge, two endpoints),
    # while a single relocated bond can reach a degree-sequence delta of
    # 4 (see DN-043 below). Empirically confirmed against the real
    # frozen erbb2/ZINC23172771 pose: reference has 3 rings, the pose's
    # DEFAULT-perceived graph (the same one strategy 3 already tried and
    # failed on) has 4, with a degree-sequence delta of exactly 2 -- one
    # spurious extra bond. An exact-match gate on these invariants would
    # refuse the very case Step 1/Step 2 exist to rescue, since it is
    # computed from a graph already known to be imperfect. The tolerance
    # is deliberately narrow so it still refuses a pair whose perceived
    # graphs disagree more substantially than a perception error would
    # explain.
    #
    # What the two constants allow (DN-043, issue #488; checked by brute
    # force over single and double perturbations of several drug-like
    # graphs, and pinned by tests/regression/test_dd199_atommapper_
    # permissive_matching.py::TestIdentityGateTolerance):
    #   - ONE spurious or missing bond: degree delta exactly 2, ring delta
    #     0 or 1.
    #   - ONE bond RELOCATION (a true bond missed plus a spurious one
    #     perceived elsewhere), the most plausible single perception
    #     error: degree delta 0, 2 or 4, ring delta 0 or 1. This is why
    #     `_MAX_DEGREE_SEQUENCE_DELTA` is 4 and not 2; 2 would refuse
    #     genuine relocations.
    #   - TWO spurious bonds: degree delta 4, ring delta 2 -- refused by
    #     the ring gate.
    #   - TWO missing bonds: degree delta 4, ring delta 0 or 1 when at
    #     least one is acyclic -- these pass the gate; the Step 1/Step 2
    #     matches that follow still have to succeed on their own.
    # A relocation cannot change the ring count by 2 (edges and vertices
    # are fixed, components change by at most 1), so no wider ring
    # tolerance is needed for it; the earlier note here that it could was
    # wrong. The DD-199 wording "exactly one mis-perceived edge" refers to
    # the delta of 2 for an addition or removal; 4 was the shipped value
    # from the first implementation (53149c1) and every recorded result
    # used it.
    #
    _MAX_RING_COUNT_DELTA = 1
    _MAX_DEGREE_SEQUENCE_DELTA = 4

    @staticmethod
    def _identity_gate(
        reference_heavy: list[Atom],
        pose_heavy: list[Atom],
        reference_adjacency: dict[int, set[int]],
    ) -> tuple[bool, str | None]:
        """
        DD-199 Step 0: refuse to attempt any permissive match unless the
        reference and pose agree on identity. Heavy-atom count and
        elemental composition (exact) are the hard, perception-
        independent checks -- either mismatching is an unambiguous
        correspondence problem. Ring count and degree-sequence multiset
        add a second, independent signal against constitutional isomers
        that share both count and composition, but are checked with a
        narrow tolerance (see `_MAX_RING_COUNT_DELTA` /
        `_MAX_DEGREE_SEQUENCE_DELTA`) rather than exact equality, because
        they are computed from the pose's DEFAULT-perceived graph -- the
        same imperfect perception that already caused strategies 1-3 to
        fail -- and an exact-match requirement here would refuse the
        real cases (a single mis-perceived bond) this design exists to
        recover from.
        """

        if len(reference_heavy) != len(pose_heavy):
            #
            # DD-339: the reason a user reads is the measurement, not the
            # design argument behind it. This string used to end "This is
            # the signature of a genuine reference/pose correspondence
            # problem, not something a permissive match should paper
            # over" -- a maintainer's justification for the gate existing,
            # addressed to whoever might weaken it, and of no use to
            # someone who just needs to know their two files disagree.
            # That reasoning is recorded here, in the comment, rather than
            # in a string the user reads: a count mismatch is an
            # unambiguous correspondence problem, which is why this check
            # is exact while the ring-count and degree-sequence checks
            # below are tolerant. (An earlier version of this comment said
            # the argument was "already in the docstring"; it is not --
            # the docstring explains the exact-versus-tolerant split, not
            # this sentence. Corrected after review rather than left as a
            # pointer to something that was not there.) The "Heavy-atom
            # count differs" prefix is unchanged: it reaches
            # `MappingResult.note` and the summary CSV, and tests pin it.
            #
            return False, (
                f"Heavy-atom count differs: reference has "
                f"{len(reference_heavy)}, pose has {len(pose_heavy)}."
            )

        reference_composition = AtomMapper._element_multiset(reference_heavy)
        pose_composition = AtomMapper._element_multiset(pose_heavy)

        if reference_composition != pose_composition:
            return False, (
                f"Elemental composition differs: reference={dict(reference_composition)}, "
                f"pose={dict(pose_composition)}."
            )

        try:
            pose_adjacency = AtomMapper._perceive_pose_adjacency(
                pose_heavy, reference_heavy, reference_adjacency
            )
        except Exception as exc:
            return False, (
                "Could not perceive docking-pose connectivity from "
                f"geometry to compute ring-count/degree-sequence "
                f"invariants: {exc}"
            )

        if pose_adjacency is None:
            return False, (
                "Docking-pose connectivity perception returned nothing; "
                "cannot compute ring-count/degree-sequence invariants."
            )

        reference_degrees = ConnectivityMatcher.degree_sequence(reference_adjacency)
        pose_degrees = ConnectivityMatcher.degree_sequence(pose_adjacency)

        reference_rings = ConnectivityMatcher.ring_count(reference_adjacency)
        pose_rings = ConnectivityMatcher.ring_count(pose_adjacency)

        ring_delta = abs(reference_rings - pose_rings)

        if ring_delta > AtomMapper._MAX_RING_COUNT_DELTA:
            return False, (
                f"Ring count differs by {ring_delta} (reference has "
                f"{reference_rings}, pose's default-perceived graph has "
                f"{pose_rings}) -- beyond what a single mis-perceived "
                "bond would explain."
            )

        degree_delta = sum(
            abs(a - b) for a, b in zip(reference_degrees, pose_degrees)
        )

        if degree_delta > AtomMapper._MAX_DEGREE_SEQUENCE_DELTA:
            return False, (
                f"Degree-sequence multiset differs by {degree_delta} "
                "(summed absolute per-rank difference) between "
                "reference and pose's default-perceived graph -- beyond "
                "what a single mis-perceived bond would explain. "
                f"reference={reference_degrees}, pose={pose_degrees}."
            )

        return True, None

    # ------------------------------------------------------

    @staticmethod
    def _perceive_pose_adjacency(
        pose_heavy: list[Atom],
        reference_heavy: list[Atom],
        reference_adjacency: dict[int, set[int]],
        **perception_kwargs,
    ) -> dict[int, set[int]] | None:
        """
        Perceive the pose's bond graph and, per DD-461, drop metal-metal
        edges the reference does not list (see
        `ConnectivityMatcher.drop_unlisted_metal_metal_edges`).
        """

        pose_adjacency = ConnectivityMatcher.perceive_adjacency(
            pose_heavy, **perception_kwargs
        )

        if pose_adjacency is None:
            return None

        return ConnectivityMatcher.drop_unlisted_metal_metal_edges(
            pose_adjacency,
            [atom.element for atom in pose_heavy],
            reference_adjacency,
            [atom.element for atom in reference_heavy],
        )

    # ------------------------------------------------------

    @staticmethod
    def _element_multiset(atoms: list[Atom]) -> tuple[tuple[str, int], ...]:

        counts: dict[str, int] = {}
        for atom in atoms:
            key = atom.element.strip().upper()
            counts[key] = counts.get(key, 0) + 1

        return tuple(sorted(counts.items()))

    # ------------------------------------------------------

    @staticmethod
    def _graph_fallback_retry_thresholds(
        reference_heavy: list[Atom],
        pose_heavy: list[Atom],
        name_mappings: list[AtomMapping],
        ligand_bonds: list[tuple[int, int, int]],
    ) -> list[AtomMapping] | None:
        """
        DD-199 Step 1: retry `ConnectivityMatcher.perceive_adjacency` with
        alternate parameters, still requiring the existing FULL exact
        isomorphism (`ConnectivityMatcher.isomorphism`) to succeed. This
        targets geometry-perception fragility -- a single mis-perceived
        bond from the default "connect-the-dots" method -- rather than
        loosening the match itself, so a success here is exactly as
        trustworthy as a strategy-3 success.

        Only reached once the default-perception graph fallback
        (strategy 3) has already failed, so the default parameters are
        deliberately not retried here.
        """

        reference_adjacency = ConnectivityMatcher.adjacency_from_bonds(
            reference_heavy, ligand_bonds
        )
        reference_elements = [
            atom.element.strip().upper() for atom in reference_heavy
        ]
        pose_elements = [
            atom.element.strip().upper() for atom in pose_heavy
        ]

        # Alternate connectivity-perception parameters: the default call
        # (use_vdw=False) uses RDKit's "connect-the-dots" method, which
        # ignores `cov_factor` entirely -- that combination is strategy
        # 3's default and already failed by the time this runs. The
        # variants below switch to the van der Waals radius method,
        # where `cov_factor` scales each atom's covalent radius before
        # deciding whether two atoms are bonded; the spread covers a
        # nominal value and roughly +-10%/+-25%, on the theory that one
        # bond in a specific geometry (e.g. GNINA's docked coordinates)
        # can sit right at a perception threshold that a slightly
        # different scale factor resolves cleanly.
        threshold_variants = (
            {"use_vdw": True, "cov_factor": 1.3},
            {"use_vdw": True, "cov_factor": 1.17},
            {"use_vdw": True, "cov_factor": 1.43},
            {"use_vdw": True, "cov_factor": 0.975},
            {"use_vdw": True, "cov_factor": 1.625},
        )

        for variant in threshold_variants:

            try:
                pose_adjacency = AtomMapper._perceive_pose_adjacency(
                    pose_heavy, reference_heavy, reference_adjacency,
                    **variant,
                )
            except Exception as exc:
                logger.debug(
                    "DD-199 Step 1: perception variant %s failed: %s",
                    variant, exc,
                )
                continue

            if pose_adjacency is None:
                continue

            assignment = ConnectivityMatcher.isomorphism(
                reference_adjacency,
                reference_elements,
                pose_adjacency,
                pose_elements,
            )

            if assignment is None:
                continue

            mappings = [
                AtomMapping(
                    reference_atom=reference_heavy[ref_pos],
                    docking_atom=pose_heavy[pose_pos],
                )
                for ref_pos, pose_pos in assignment.items()
            ]

            mapping_by_reference_index = {
                mapping.reference_atom.index: mapping.docking_atom
                for mapping in mappings
            }

            consistent = all(
                mapping_by_reference_index.get(m.reference_atom.index)
                is m.docking_atom
                for m in name_mappings
            )

            if not consistent:
                logger.debug(
                    "DD-199 Step 1: perception variant %s produced an "
                    "isomorphism but it disagrees with an existing name "
                    "match -- rejected.",
                    variant,
                )
                continue

            logger.debug(
                "DD-199 Step 1: resolved via perception variant %s.",
                variant,
            )

            return mappings

        return None

    # ------------------------------------------------------

    @staticmethod
    def _mcs_partial_fallback(
        reference_heavy: list[Atom],
        pose_heavy: list[Atom],
        name_mappings: list[AtomMapping],
        reference_adjacency: dict[int, set[int]],
    ) -> tuple[list[AtomMapping], set[int]] | None:
        """
        DD-199 Step 2: permissive MCS-based partial atom correspondence,
        cross-checked against any existing name matches exactly like
        strategies 2/3 -- a candidate that disagrees with a confirmed
        name match is rejected outright, not silently overridden.

        Returns `(mappings, matched_reference_indices)` if the match
        covers enough of the reference (see `_MIN_PARTIAL_MATCH_FRACTION`
        / `_MAX_UNMATCHED_HEAVY_ATOMS`), else None.
        """

        try:
            pose_adjacency = AtomMapper._perceive_pose_adjacency(
                pose_heavy, reference_heavy, reference_adjacency
            )
        except Exception as exc:
            logger.debug(
                "DD-199 Step 2: could not perceive pose connectivity: %s",
                exc,
            )
            return None

        if pose_adjacency is None:
            return None

        reference_elements = [
            atom.element.strip().upper() for atom in reference_heavy
        ]
        pose_elements = [
            atom.element.strip().upper() for atom in pose_heavy
        ]

        assignment = ConnectivityMatcher.partial_match_mcs(
            reference_adjacency,
            reference_elements,
            pose_adjacency,
            pose_elements,
        )

        if not assignment:
            return None

        mappings = [
            AtomMapping(
                reference_atom=reference_heavy[ref_pos],
                docking_atom=pose_heavy[pose_pos],
            )
            for ref_pos, pose_pos in assignment.items()
        ]

        mapping_by_reference_index = {
            mapping.reference_atom.index: mapping.docking_atom
            for mapping in mappings
        }

        for mapping in name_mappings:
            expected = mapping_by_reference_index.get(
                mapping.reference_atom.index
            )
            if expected is not None and expected is not mapping.docking_atom:
                logger.debug(
                    "DD-199 Step 2: MCS partial match disagrees with an "
                    "existing name match for '%s' -- rejected.",
                    mapping.reference_atom.name,
                )
                return None

        matched_count = len(mappings)
        reference_count = len(reference_heavy)
        unmatched_count = reference_count - matched_count

        if (
            matched_count / reference_count
            < AtomMapper._MIN_PARTIAL_MATCH_FRACTION
            or unmatched_count > AtomMapper._MAX_UNMATCHED_HEAVY_ATOMS
        ):
            logger.debug(
                "DD-199 Step 2: MCS partial match covers only %d/%d "
                "heavy atoms -- below the acceptance threshold "
                "(fraction>=%.2f, unmatched<=%d); rejected rather than "
                "accepted at low confidence.",
                matched_count, reference_count,
                AtomMapper._MIN_PARTIAL_MATCH_FRACTION,
                AtomMapper._MAX_UNMATCHED_HEAVY_ATOMS,
            )
            return None

        matched_reference_indices = {
            mapping.reference_atom.index for mapping in mappings
        }

        return mappings, matched_reference_indices

    # ------------------------------------------------------

    @staticmethod
    def _element_only_pose_names(pose_heavy: list[Atom]) -> bool:
        """DD-262 (F-12): every pose heavy-atom name is just its element.

        DD-455: names Dock2MD generated itself count the same way, so a
        pair that is matched by connectivity because of them does not
        warn as if the pair were mismatched.
        """

        return bool(pose_heavy) and all(
            atom.name_is_synthetic
            or atom.name.strip().upper() == atom.element.strip().upper()
            for atom in pose_heavy
        )

    @staticmethod
    def _synthetic_names(atoms: list[Atom]) -> bool:
        """DD-455: every heavy-atom name was generated from element + index."""

        return bool(atoms) and all(atom.name_is_synthetic for atom in atoms)

    @staticmethod
    def _heavy_atoms(atoms: list[Atom]) -> list[Atom]:

        return [
            atom for atom in atoms
            if atom.element.strip().upper() not in {"H", "D", "T"}
        ]

    @staticmethod
    def _covalent_radius_for_element(element: str) -> float:
        sym = rdkit_element_symbol(element)
        if not sym:
            return 0.77
        try:
            from rdkit import Chem

            radius = Chem.GetPeriodicTable().GetRcovalent(sym)
            if radius and radius > 0:
                return float(radius)
        except Exception:
            pass
        return 0.77

    @classmethod
    def _mapping_preserves_reference_bonds(
        cls,
        mappings: list[AtomMapping],
        ligand_bonds: list[tuple[int, int, int]],
    ) -> bool:
        """
        Verify every heavy-heavy reference bond maps onto a physically plausible
        covalent interatomic distance in the pose (C1-01 / DD-506).
        """
        if not ligand_bonds or len(mappings) < 2:
            return True

        mapped_by_ref_idx = {
            m.reference_atom.index: m.docking_atom for m in mappings
        }
        for begin, end, _order in ligand_bonds:
            pose_a = mapped_by_ref_idx.get(begin)
            pose_b = mapped_by_ref_idx.get(end)
            if pose_a is None or pose_b is None:
                continue
            dx = pose_a.x - pose_b.x
            dy = pose_a.y - pose_b.y
            dz = pose_a.z - pose_b.z
            dist = math.sqrt(dx * dx + dy * dy + dz * dz)
            r_sum = (
                cls._covalent_radius_for_element(pose_a.element)
                + cls._covalent_radius_for_element(pose_b.element)
            )
            upper = max(2.15, 1.40 * r_sum)
            lower = 0.45 * r_sum
            if dist < lower or dist > upper:
                return False
        return True

    @classmethod
    def _mapping_preserves_reference_connectivity(
        cls,
        mappings: list[AtomMapping],
        reference_heavy: list[Atom],
        pose_heavy: list[Atom],
        ligand_bonds: list[tuple[int, int, int]],
    ) -> bool:
        """
        Verify both covalent bond-length plausibility and (when pose geometry
        perceives a complete bond graph) adjacency isomorphism (C1-01 / DD-506).
        """
        if not cls._mapping_preserves_reference_bonds(mappings, ligand_bonds):
            return False
        if not ligand_bonds or len(reference_heavy) < 2 or len(mappings) != len(reference_heavy):
            return True

        reference_adjacency = ConnectivityMatcher.adjacency_from_bonds(
            reference_heavy, ligand_bonds,
        )
        ref_edge_count = sum(len(nbrs) for nbrs in reference_adjacency.values()) // 2
        if ref_edge_count == 0:
            return True

        try:
            pose_adjacency = cls._perceive_pose_adjacency(
                pose_heavy, reference_heavy, reference_adjacency,
            )
        except Exception:
            pose_adjacency = None
        if pose_adjacency is None:
            return True

        pose_edge_count = sum(len(nbrs) for nbrs in pose_adjacency.values()) // 2
        if pose_edge_count != ref_edge_count:
            return True

        ref_pos_by_id = {id(atom): idx for idx, atom in enumerate(reference_heavy)}
        pose_pos_by_id = {id(atom): idx for idx, atom in enumerate(pose_heavy)}
        ref_to_pose: dict[int, int] = {}
        for m in mappings:
            r_pos = ref_pos_by_id.get(id(m.reference_atom))
            p_pos = pose_pos_by_id.get(id(m.docking_atom))
            if r_pos is None or p_pos is None:
                return False
            ref_to_pose[r_pos] = p_pos

        for u, nbrs in reference_adjacency.items():
            pu = ref_to_pose[u]
            mapped_nbrs = {ref_to_pose[v] for v in nbrs}
            if mapped_nbrs != pose_adjacency.get(pu, set()):
                return False
        return True

    # ------------------------------------------------------

    @staticmethod
    def _map_by_name(
        reference_heavy: list[Atom],
        pose_heavy: list[Atom],
    ) -> tuple[list[AtomMapping], list[Atom]]:
        """
        Attempt exact atom-name correspondence (heavy atoms only).

        Docking-pose atom names that are NOT unique -- for example,
        every carbon literally named "C" with no numbering, which is
        common for less carefully prepared or auto-converted PDBQT
        files -- cannot be used for name-based matching at all: there
        is no way to tell which "C" a given reference atom should
        correspond to. Those ambiguous names are excluded from the
        lookup rather than raising and aborting the whole mapping
        attempt. Any reference atom that only matches an ambiguous
        name falls through to `unmatched`, where the caller's
        positional fallback can still resolve it -- which is the
        entire point of having that fallback in the first place.
        """

        name_counts: dict[str, int] = {}

        for atom in pose_heavy:
            key = atom.name.strip().upper()
            name_counts[key] = name_counts.get(key, 0) + 1

        ambiguous_names = {
            name for name, count in name_counts.items() if count > 1
        }

        if ambiguous_names:
            logger.log(
                logging.INFO if AtomMapper._element_only_pose_names(pose_heavy) else logging.WARNING,
                "Docking pose has %d ambiguous (duplicated) heavy-atom "
                "name(s) -- %s -- which cannot be used for name-based "
                "matching. Affected atoms will rely on the positional "
                "fallback instead.",
                len(ambiguous_names),
                ", ".join(sorted(ambiguous_names)),
            )

        pose_lookup: dict[str, Atom] = {
            atom.name.strip().upper(): atom
            for atom in pose_heavy
            if atom.name.strip().upper() not in ambiguous_names
        }

        mappings: list[AtomMapping] = []
        unmatched: list[Atom] = []
        mapped_docking_atoms: set[int] = set()

        for reference_atom in reference_heavy:

            key = reference_atom.name.strip().upper()
            docking_atom = pose_lookup.get(key)

            if docking_atom is None:
                unmatched.append(reference_atom)
                continue

            if (
                reference_atom.element.strip().upper()
                != docking_atom.element.strip().upper()
            ):
                raise AtomMismatchError(
                    "Element mismatch for atom "
                    f"'{reference_atom.name}': "
                    f"reference={reference_atom.element}, "
                    f"docking={docking_atom.element}."
                )

            #
            # Symmetric safety check for the rarer opposite case: if
            # the REFERENCE ligand itself has duplicate heavy-atom
            # names (a malformed MOL2, most plausibly), two different
            # reference atoms could each independently look up and
            # match the SAME uniquely-named docking atom here. Nothing
            # above would catch that, and it would silently place two
            # atoms at the identical docked position. This is a sign
            # of a malformed reference ligand rather than a harmless
            # pose-naming quirk, so it fails loudly instead of falling
            # back to anything.
            #
            if id(docking_atom) in mapped_docking_atoms:
                raise DuplicateAtomNameError(
                    "Reference ligand has duplicate heavy-atom name "
                    f"'{reference_atom.name}': multiple reference atoms "
                    "resolve to the same docking atom."
                )

            mapped_docking_atoms.add(id(docking_atom))

            mappings.append(
                AtomMapping(
                    reference_atom=reference_atom,
                    docking_atom=docking_atom,
                )
            )

        return mappings, unmatched

    # ------------------------------------------------------

    @staticmethod
    def _positional_fallback(
        reference_heavy: list[Atom],
        pose_heavy: list[Atom],
        name_mappings: list[AtomMapping],
    ) -> list[AtomMapping] | None:
        """
        Build a positional (file-order) correspondence and accept it
        only if every name-based match already found agrees with what
        positional order implies.

        Returns None -- rather than raising -- if positional
        correspondence isn't usable at all (atom count or element
        sequence mismatch), or if it contradicts an existing name
        match. The caller falls back to the informative
        "missing atoms by name" error in either case.
        """

        if len(reference_heavy) != len(pose_heavy):

            logger.debug(
                "Positional fallback unavailable: reference ligand "
                "has %d heavy atoms, docking pose has %d.",
                len(reference_heavy),
                len(pose_heavy),
            )

            return None

        for reference_atom, docking_atom in zip(reference_heavy, pose_heavy):

            if (
                reference_atom.element.strip().upper()
                != docking_atom.element.strip().upper()
            ):

                logger.debug(
                    "Positional fallback unavailable: element "
                    "sequence mismatch (reference=%s, docking=%s).",
                    reference_atom.element,
                    docking_atom.element,
                )

                return None

        positional_by_index = {
            reference_atom.index: docking_atom
            for reference_atom, docking_atom in zip(
                reference_heavy, pose_heavy
            )
        }

        for mapping in name_mappings:

            expected = positional_by_index.get(
                mapping.reference_atom.index
            )

            if expected is not mapping.docking_atom:

                logger.debug(
                    "Positional fallback rejected: name match for "
                    "'%s' disagrees with file order -- treating this "
                    "as a genuine structural mismatch rather than a "
                    "naming quirk.",
                    mapping.reference_atom.name,
                )

                return None

        # S7 hardening: file order alone is not atom identity. It is
        # only trusted here when it is anchored by at least one
        # genuine, unique name match that agrees with it -- otherwise a
        # pose with entirely ambiguous names (or an arbitrary
        # tool-specific atom ordering) would let two chemically
        # unrelated atoms be paired silently. Zero agreeing anchors =>
        # refuse (return None) so the caller can try the
        # connectivity-graph fallback or fail loudly, instead of
        # shipping a pure guess.
        if not name_mappings:

            logger.log(
                logging.INFO if AtomMapper._element_only_pose_names(pose_heavy) else logging.WARNING,
                "Positional fallback refused: no unique atom-name "
                "match anchors the file-order pairing. Pairing %d "
                "heavy atoms by file order alone would be a guess, "
                "not evidence -- trying connectivity-based matching "
                "instead.",
                len(reference_heavy),
            )

            return None

        return [
            AtomMapping(
                reference_atom=reference_atom,
                docking_atom=docking_atom,
            )
            for reference_atom, docking_atom in zip(
                reference_heavy, pose_heavy
            )
        ]

    # ------------------------------------------------------

    @staticmethod
    def _graph_fallback(
        reference_heavy: list[Atom],
        pose_heavy: list[Atom],
        name_mappings: list[AtomMapping],
        ligand_bonds: list[tuple[int, int, int]],
    ) -> list[AtomMapping] | None:
        """
        Match reference and docking-pose heavy atoms by connectivity
        rather than name or file order, via `ConnectivityMatcher`.

        Real AutoDock/Vina PDBQT files place atoms in ROOT/BRANCH
        torsion-tree order, which is generally NOT the original
        ligand's atom order once a molecule has more than one rigid
        fragment -- so `_positional_fallback` fails even for a
        perfectly valid pose. PDBQT also has no record of
        intra-fragment bonds, so the pose's bond graph has to be
        perceived from its 3D coordinates instead of read off the
        file.

        Returns None (never raises) if RDKit's bond-perception is
        unavailable, if the two heavy-atom sets differ in size or
        element composition, if no isomorphism between the two graphs
        exists, or if the search budget is exhausted -- in every case
        the caller falls back to the informative "missing atoms by
        name" error.
        """

        if len(reference_heavy) != len(pose_heavy):
            return None

        reference_adjacency = ConnectivityMatcher.adjacency_from_bonds(
            reference_heavy, ligand_bonds
        )

        try:
            pose_adjacency = AtomMapper._perceive_pose_adjacency(
                pose_heavy, reference_heavy, reference_adjacency
            )
        except Exception as exc:
            logger.debug(
                "Graph fallback unavailable: could not perceive "
                "docking-pose connectivity from geometry: %s",
                exc,
            )
            return None

        if pose_adjacency is None:
            return None

        reference_elements = [
            atom.element.strip().upper() for atom in reference_heavy
        ]
        pose_elements = [
            atom.element.strip().upper() for atom in pose_heavy
        ]

        assignment = ConnectivityMatcher.isomorphism(
            reference_adjacency,
            reference_elements,
            pose_adjacency,
            pose_elements,
        )

        if assignment is None:
            logger.debug(
                "Graph fallback unavailable: no connectivity-based "
                "isomorphism found between reference ligand and "
                "docking pose."
            )
            return None

        mappings = [
            AtomMapping(
                reference_atom=reference_heavy[ref_pos],
                docking_atom=pose_heavy[pose_pos],
            )
            for ref_pos, pose_pos in assignment.items()
        ]

        mapping_by_reference_index = {
            mapping.reference_atom.index: mapping.docking_atom
            for mapping in mappings
        }

        for mapping in name_mappings:

            expected = mapping_by_reference_index.get(
                mapping.reference_atom.index
            )

            if expected is not mapping.docking_atom:

                logger.debug(
                    "Graph fallback rejected: name match for '%s' "
                    "disagrees with the connectivity-based match -- "
                    "treating this as a genuine structural mismatch "
                    "rather than a naming quirk.",
                    mapping.reference_atom.name,
                )

                return None

        return mappings


# ==========================================================
# Ligand Comparator
# ==========================================================


class LigandComparator:
    """
    Compare two independently-produced ligand poses by heavy-atom
    RMSD -- e.g. Dock2MD's reconstructed complex vs. a complex built
    by another pipeline (ChimeraX, Discovery Studio, ...), for the
    same compound in the same binding pocket.

    Unlike `AtomMapper`, neither side here carries known bond
    topology: both are read straight off a finished complex PDB, which
    typically has no CONECT records for the ligand. So atom
    correspondence always goes through geometry-perceived connectivity
    (`ConnectivityMatcher`) once name-matching leaves anything
    unmatched -- there's no separate "reference topology" to
    cross-check a positional/graph match against here, just the two
    coordinate sets.
    """

    @classmethod
    def compare(
        cls,
        reference_atoms: list[Atom],
        target_atoms: list[Atom],
    ) -> ComparisonResult:
        """Compute heavy-atom RMSD between two ligand atom sets."""

        reference_heavy = AtomMapper._heavy_atoms(reference_atoms)
        target_heavy = AtomMapper._heavy_atoms(target_atoms)

        if not reference_heavy or not target_heavy:
            raise MissingHeavyAtomError(
                "One or both ligands have no heavy atoms to compare."
            )

        if len(reference_heavy) != len(target_heavy):
            raise AtomMismatchError(
                "Heavy-atom count differs between the two ligands: "
                f"reference has {len(reference_heavy)}, target has "
                f"{len(target_heavy)}. RMSD requires the same compound "
                "on both sides."
            )

        warnings: list[str] = []

        name_mappings, unmatched = AtomMapper._map_by_name(
            reference_heavy, target_heavy
        )

        if not unmatched and cls._name_pairs_preserve_connectivity(
            reference_heavy, target_heavy, name_mappings,
        ):
            pairs = [
                (mapping.reference_atom, mapping.docking_atom)
                for mapping in name_mappings
            ]
            method = "name"
        else:
            if not unmatched:
                warnings.append(
                    "Atom names matched all heavy atoms, but did not preserve "
                    "geometry-perceived connectivity; matched by connectivity instead."
                )
                name_mappings = []
            pairs = cls._connectivity_pairs(reference_heavy, target_heavy)

            if pairs is None:
                raise AtomMismatchError(
                    "Could not establish a heavy-atom correspondence "
                    "between the two ligands, by name or by "
                    "geometry-perceived connectivity. Verify both "
                    "files contain the same compound in the same "
                    "binding pocket."
                )

            method = "connectivity"

            if name_mappings:
                warnings.append(
                    f"Only {len(name_mappings)}/{len(reference_heavy)} "
                    "heavy atoms matched by name; the rest were "
                    "matched by geometry-perceived connectivity."
                )

        squared_error = sum(
            (a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2
            for a, b in pairs
        )

        rmsd = math.sqrt(squared_error / len(pairs))

        return ComparisonResult(
            rmsd=rmsd,
            matched_atoms=len(pairs),
            reference_atom_count=len(reference_heavy),
            target_atom_count=len(target_heavy),
            method=method,
            warnings=warnings,
        )

    # ------------------------------------------------------

    @staticmethod
    def _name_pairs_preserve_connectivity(
        reference_heavy: list[Atom],
        target_heavy: list[Atom],
        name_mappings: list[AtomMapping],
    ) -> bool:
        """Verify a name-based bijection preserves perceived connectivity on both sides (C1-01)."""
        if len(reference_heavy) < 2 or len(name_mappings) != len(reference_heavy):
            return True
        try:
            reference_adjacency = ConnectivityMatcher.perceive_adjacency(reference_heavy)
            target_adjacency = ConnectivityMatcher.perceive_adjacency(target_heavy)
        except Exception:
            return True
        if reference_adjacency is None or target_adjacency is None:
            return True
        ref_edges = sum(len(v) for v in reference_adjacency.values()) // 2
        tgt_edges = sum(len(v) for v in target_adjacency.values()) // 2
        if ref_edges == 0 or tgt_edges == 0:
            return True
        ref_pos_by_id = {id(a): idx for idx, a in enumerate(reference_heavy)}
        tgt_pos_by_id = {id(a): idx for idx, a in enumerate(target_heavy)}
        ref_to_tgt = {
            ref_pos_by_id[id(m.reference_atom)]: tgt_pos_by_id[id(m.docking_atom)]
            for m in name_mappings
        }
        if ref_edges != tgt_edges:
            for u, nbrs in reference_adjacency.items():
                tu = target_heavy[ref_to_tgt[u]]
                ru = AtomMapper._covalent_radius_for_element(tu.element)
                for v in nbrs:
                    if u < v:
                        tv = target_heavy[ref_to_tgt[v]]
                        rv = AtomMapper._covalent_radius_for_element(tv.element)
                        dist = math.sqrt(
                            (tu.x - tv.x) ** 2 + (tu.y - tv.y) ** 2 + (tu.z - tv.z) ** 2
                        )
                        r_sum = ru + rv
                        if dist < 0.45 * r_sum or dist > max(2.15, 1.40 * r_sum):
                            return False
            return True
        return all(
            {ref_to_tgt[v] for v in nbrs} == target_adjacency.get(ref_to_tgt[u], set())
            for u, nbrs in reference_adjacency.items()
        )

    @staticmethod
    def _connectivity_pairs(
        reference_heavy: list[Atom],
        target_heavy: list[Atom],
    ) -> list[tuple[Atom, Atom]] | None:

        try:
            reference_adjacency = ConnectivityMatcher.perceive_adjacency(
                reference_heavy
            )
            target_adjacency = ConnectivityMatcher.perceive_adjacency(
                target_heavy
            )
        except Exception as exc:
            logger.debug(
                "Connectivity comparison unavailable: could not "
                "perceive geometry-based bonds: %s",
                exc,
            )
            return None

        if reference_adjacency is None or target_adjacency is None:
            return None

        reference_elements = [
            atom.element.strip().upper() for atom in reference_heavy
        ]
        target_elements = [
            atom.element.strip().upper() for atom in target_heavy
        ]

        assignment = ConnectivityMatcher.isomorphism(
            reference_adjacency,
            reference_elements,
            target_adjacency,
            target_elements,
        )

        if assignment is None:
            return None

        return [
            (reference_heavy[i], target_heavy[j])
            for i, j in assignment.items()
        ]


# ==========================================================
# Coordinate Transfer
# ==========================================================


class CoordinateTransfer:
    """
    Transfer docking coordinates onto the reference ligand.

    The reference ligand retains atom names, bond topology,
    formal charges, residue metadata, and explicit hydrogens.
    """

    def __init__(
        self,
        ligand: Ligand,
        mappings: list[AtomMapping],
        rebuild_hydrogens: bool = True,
    ):
        """
        `rebuild_hydrogens=False` (issue #582): the unmapped hydrogens are
        left out of the result instead of being rebuilt and checked
        (F-C1). It is for a reference that is an observed structure -- the
        crystal ligand of `validate-docking`, whose files carry no
        hydrogens -- where a rebuilt hydrogen would be an invented atom
        and a geometry the crystal does not support (a distorted ring, a
        planar atom the chemistry calls sp3) would be refused for atoms the
        comparison never uses. Atoms the structure does carry are kept.
        """
        self.reference = ligand
        self.mappings = mappings
        self.rebuild_hydrogens = rebuild_hydrogens

    # ------------------------------------------------------

    def transfer(self) -> Ligand:
        """Transfer mapped docking coordinates."""

        #
        # Prefer the reference ligand's own RDKit mol, when there is
        # one, over rebuilding it from the serialized atom/bond tuples
        # via `to_rdkit()`. `to_rdkit()` sets aromatic bonds to
        # BondType.AROMATIC with no Kekule pattern and re-sanitizes
        # from scratch; for some fused/heteroaromatic ring systems
        # that re-derives a *different* (though chemically valid)
        # aromaticity perception than the one the original SDF/MOL2
        # read already established -- which then trips
        # `BondOrderPreserver.verify()` even though nothing about the
        # topology actually changed. Reusing the original mol (atom
        # order is guaranteed to match `self.reference.atoms`, since
        # that's how `LigandParser` built it) sidesteps the
        # re-sanitization entirely. Only ligands with no RDKit mol at
        # all (MOL2-sourced) fall back to `to_rdkit()`.
        #
        if self.reference.rdkit_mol is not None:
            molecule = deepcopy(self.reference.rdkit_mol)
        else:
            molecule = RDKitTopologyExtractor.to_rdkit(
                self.reference
            )
            molecule = deepcopy(molecule)
            #
            # DD-479: a MOL2 reference has no RDKit mol of its own, and
            # `to_rdkit` only sanitises, so the molecule carries no chiral
            # tags and the stereo gate below would return early for an
            # inverted pose. Perceive the tetrahedral stereo from the
            # reference's own geometry, before the pose coordinates replace
            # it, as the SDF path already gets from the file's reader.
            #
            if molecule.GetNumConformers() > 0:
                _assign_3d_stereo_or_raise(molecule, "Reference ligand")

        if molecule.GetNumConformers() == 0:
            raise CoordinateTransferError(
                "Reference ligand contains no 3D conformer."
            )

        conformer = molecule.GetConformer()
        # Before the pose is applied: the frame the unmapped hydrogens are in.
        reference_positions = conformer.GetPositions().copy()

        atom_index_map = {
            atom.index: rd_index
            for rd_index, atom in enumerate(self.reference.atoms)
        }

        for mapping in self.mappings:

            reference_index = mapping.reference_atom.index

            if reference_index not in atom_index_map:
                raise CoordinateTransferError(
                    "Reference atom index "
                    f"{reference_index} is unavailable."
                )

            rd_index = atom_index_map[reference_index]
            docking_atom = mapping.docking_atom

            conformer.SetAtomPosition(
                rd_index,
                (
                    docking_atom.x,
                    docking_atom.y,
                    docking_atom.z,
                ),
            )

        mapped_indices = {
            atom_index_map[m.reference_atom.index] for m in self.mappings
        }

        self._verify_declared_stereochemistry(molecule, mapped_indices)

        # F-C1: the hydrogens are unmapped and still hold the reference
        # conformer's coordinates, a different frame from the pose.
        if self.rebuild_hydrogens:
            replace_unmapped_hydrogens(
                molecule, mapped_indices,
                reference_positions=reference_positions)
            verify_hydrogen_geometry(molecule, parents=mapped_indices)

        ligand = deepcopy(self.reference)

        transferred_atoms: list[Atom] = []

        for rd_index, atom in enumerate(self.reference.atoms):

            position = conformer.GetAtomPosition(rd_index)

            transferred_atoms.append(
                Atom(
                    index=atom.index,
                    name=atom.name,
                    element=atom.element,
                    residue_name=atom.residue_name,
                    residue_index=atom.residue_index,
                    chain_id=atom.chain_id,
                    x=float(position.x),
                    y=float(position.y),
                    z=float(position.z),
                    occupancy=atom.occupancy,
                    bfactor=atom.bfactor,
                    charge=atom.charge,
                    altloc=atom.altloc,
                    insertion_code=atom.insertion_code,
                    record_type=atom.record_type,
                    name_is_synthetic=atom.name_is_synthetic,
                )
            )

        ligand.atoms = transferred_atoms

        if not self.rebuild_hydrogens:
            molecule = self._drop_unmapped_hydrogens(
                ligand, molecule, mapped_indices)

        #
        # `molecule`'s conformer now holds the transferred coordinates.
        # Keep `ligand.rdkit_mol` pointing at it rather than the stale,
        # pre-docking conformer that `deepcopy(self.reference)` would
        # otherwise leave in place -- anything downstream that trusts
        # `ligand.rdkit_mol` (bond-order verification, further RDKit
        # processing, a future caller using Dock2MD as a library)
        # should see coordinates consistent with `ligand.atoms`.
        #

        ligand.rdkit_mol = molecule

        logger.info(
            "Transferred docking coordinates for %d mapped atoms.",
            len(self.mappings),
        )

        return ligand

    # ------------------------------------------------------

    @staticmethod
    def _drop_unmapped_hydrogens(ligand, molecule, mapped_indices: set[int]):
        """
        Issue #582: remove the hydrogens the pose does not carry (they still
        hold the reference conformer's frame) from `ligand` (atoms, bonds,
        counts) and from `molecule`, which is returned. Heavy atoms and any
        hydrogen the pose did carry stay, in their original order.
        """
        from rdkit import Chem

        drop_rd = [
            rd_index for rd_index, atom in enumerate(ligand.atoms)
            if atom.element.strip().upper() in {"H", "D", "T"}
            and rd_index not in mapped_indices
        ]
        if not drop_rd:
            return molecule

        dropped_ids = {ligand.atoms[i].index for i in drop_rd}
        ligand.atoms = [
            a for a in ligand.atoms if a.index not in dropped_ids
        ]
        ligand.bonds = [
            b for b in ligand.bonds
            if b[0] not in dropped_ids and b[1] not in dropped_ids
        ]
        ligand.total_atom_count = len(ligand.atoms)

        editable = Chem.RWMol(molecule)
        # A parent flagged NoImplicit (as Chem.AddHs sets it) would become a
        # radical once its hydrogen is deleted: carry the count on the parent
        # (review of #594). Consistent when the flag is off as well, since
        # RDKit's implicit count is the valence remainder after explicit Hs.
        for rd_index in drop_rd:
            for parent in editable.GetAtomWithIdx(rd_index).GetNeighbors():
                parent.SetNumExplicitHs(parent.GetNumExplicitHs() + 1)
        for rd_index in sorted(drop_rd, reverse=True):
            editable.RemoveAtom(rd_index)
        trimmed = editable.GetMol()
        # RemoveAtom leaves the ring information and the valence cache
        # uninitialised (found in the review of #594: GetRingInfo() raised).
        try:
            Chem.SanitizeMol(trimmed)
        except Exception:  # noqa: BLE001 - fall back to the cheap perception
            trimmed.UpdatePropertyCache(strict=False)
            Chem.FastFindRings(trimmed)
        return trimmed

    @staticmethod
    def _verify_declared_stereochemistry(
        molecule, mapped_indices: set[int],
    ) -> None:
        """DD-242: see `verify_declared_stereochemistry`."""
        verify_declared_stereochemistry(molecule, mapped_indices)


def replace_unmapped_hydrogens(
    molecule, mapped_indices: set[int], reference_positions=None,
) -> int:
    """
    F-C1: place again every hydrogen the pose does not carry, from the pose.

    `CoordinateTransfer` sets the mapped atoms to the docking pose. A hydrogen
    is unmapped and kept the reference conformer's coordinates, which are in
    another frame: at a stereocentre it ended up inside the heavy-atom tripod
    (1.45-1.5 A from two heavy atoms) with exit 0. Each hydrogen bound to a
    mapped heavy atom is rebuilt geometrically from that atom's neighbours.
    Atom order, names and bonds are unchanged, only coordinates move.

    When one atom carries several hydrogens (a CH2, an NH2), which rebuilt
    position belongs to which hydrogen is taken from `reference_positions`
    (the reference conformer's coordinates before the pose was applied):
    the assignment keeps each hydrogen on the side of its parent the
    reference puts it, so the two hydrogens of a prochiral CH2 are not
    exchanged. Without it they are taken in index order.

    The count of hydrogens rebuilt is returned. A parent whose hydrogens
    cannot be rebuilt (a count that does not come back) is left as it was and
    `verify_hydrogen_geometry` is what then refuses a bad result.
    """

    from rdkit import Chem

    to_place: dict[int, list[int]] = {}
    for atom in molecule.GetAtoms():
        idx = atom.GetIdx()
        if atom.GetAtomicNum() != 1 or idx in mapped_indices:
            continue
        nbrs = atom.GetNeighbors()
        if len(nbrs) != 1 or nbrs[0].GetAtomicNum() == 1:
            continue
        if nbrs[0].GetIdx() in mapped_indices:
            to_place.setdefault(nbrs[0].GetIdx(), []).append(idx)
    if not to_place:
        return 0

    work = Chem.RWMol(molecule)
    for hydrogen in sorted((h for hs in to_place.values() for h in hs), reverse=True):
        work.RemoveAtom(hydrogen)
    for parent in to_place:
        # Removing atoms keeps the relative order of the rest, so a parent's
        # index shifts down by the number of removed hydrogens before it.
        shifted = parent - sum(
            1 for hs in to_place.values() for h in hs if h < parent)
        atom = work.GetAtomWithIdx(shifted)
        # Exactly the hydrogens taken out come back. An implicit count from
        # valence would give none for a neutral aromatic nitrogen ([nH]).
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(len(to_place[parent]))
    try:
        work.UpdatePropertyCache(strict=False)
        rebuilt = Chem.AddHs(work.GetMol(), addCoords=True)
    except Exception as exc:  # pragma: no cover - defensive
        logger.warning("F-C1: hydrogens could not be rebuilt: %s", exc)
        return 0

    # Heavy atoms keep their relative order after removing the placed
    # hydrogens, so old index -> index in `rebuilt` is a running count.
    removed = {h for hs in to_place.values() for h in hs}
    new_index = {}
    n = 0
    for old in range(molecule.GetNumAtoms()):
        if old in removed:
            continue
        new_index[old] = n
        n += 1

    conformer = molecule.GetConformer()
    new_conformer = rebuilt.GetConformer()
    placed = 0
    for parent, hydrogens in to_place.items():
        added = [
            nb.GetIdx() for nb in rebuilt.GetAtomWithIdx(new_index[parent]).GetNeighbors()
            if nb.GetAtomicNum() == 1 and nb.GetIdx() >= n
        ]
        if len(added) != len(hydrogens):
            logger.warning(
                "F-C1: parent atom %d has %d unmapped hydrogens but %d were "
                "rebuilt; their coordinates are left as they were.",
                parent, len(hydrogens), len(added),
            )
            continue
        hydrogens = sorted(hydrogens)
        added = _match_hydrogens_to_reference(
            molecule, parent, hydrogens, sorted(added), new_conformer,
            reference_positions,
        )
        for hydrogen, source in zip(hydrogens, added):
            conformer.SetAtomPosition(
                hydrogen, new_conformer.GetAtomPosition(source))
            placed += 1
    return placed


def _match_hydrogens_to_reference(
    molecule, parent, hydrogens, added, new_conformer, reference_positions,
):
    """
    Order `added` so hydrogens[i] takes the position on its reference side.

    Only an atom with two or more heavy neighbours has a "side" that does not
    depend on the conformer: the sign of the signed volume of (neighbour 1,
    neighbour 2, hydrogen) around it, which tells the two hydrogens of a CH2
    apart. A methyl or an amine hydrogen turns about its single bond to the
    rest of the molecule, so its hydrogens are equivalent and are taken in
    index order.
    """

    if reference_positions is None or len(hydrogens) < 2:
        return added
    import itertools

    import numpy as np

    heavy = [
        n.GetIdx() for n in molecule.GetAtomWithIdx(parent).GetNeighbors()
        if n.GetAtomicNum() > 1
    ]
    if len(heavy) < 2:
        return added
    ref = np.asarray(reference_positions, dtype=float)
    conformer = molecule.GetConformer()

    def volume(origin, a, b, point):
        return float(np.dot(np.cross(a - origin, b - origin), point - origin))

    wanted = [
        np.sign(volume(ref[parent], ref[heavy[0]], ref[heavy[1]], ref[h]))
        for h in hydrogens
    ]
    origin = np.array(list(conformer.GetAtomPosition(parent)))
    a = np.array(list(conformer.GetAtomPosition(heavy[0])))
    b = np.array(list(conformer.GetAtomPosition(heavy[1])))
    signs = [
        np.sign(volume(origin, a, b, np.array(list(new_conformer.GetAtomPosition(i)))))
        for i in added
    ]
    best = min(
        itertools.permutations(range(len(added))),
        key=lambda order: sum(signs[k] != w for k, w in zip(order, wanted)),
    )
    return [added[k] for k in best]


# A hydrogen's nearest non-parent heavy atom is >= ~1.9 A away in a sound
# geometry (a geminal or vicinal H...X); the wrong-face hydrogens of F-C1
# sat at 1.45-1.5 A.
_HYDROGEN_MIN_HEAVY_DISTANCE = 1.6

# X-H bonds are 0.95 to 1.1 A (O-H, N-H, C-H, S-H 1.34); a rebuild that missed a
# hydrogen leaves it in the reference frame, far from its parent.
_HYDROGEN_BOND_LENGTH = (0.9, 1.45)


def verify_hydrogen_geometry(molecule, parents: set[int] | None = None) -> None:
    """
    F-C1: refuse a ligand with a hydrogen closer than 1.6 A to a heavy atom it
    is not bonded to, or a hydrogen whose bond to its parent is not 0.9-1.45 A.
    The first is on the wrong side of its parent (inside the tripod), the
    second was never placed. With `parents`, only
    hydrogens bound to those atoms are judged: `CoordinateTransfer` passes
    the mapped atoms, whose hydrogens it has just rebuilt. A heavy atom left
    unmapped keeps its reference coordinates, a mixed frame that is not this
    check's to judge.
    """

    import numpy as np
    from rdkit import Chem

    if molecule.GetNumConformers() == 0:
        return
    pt = Chem.GetPeriodicTable()
    positions = molecule.GetConformer().GetPositions()
    heavy = [a.GetIdx() for a in molecule.GetAtoms() if a.GetAtomicNum() > 1]
    if not heavy:
        return
    heavy_xyz = positions[heavy]
    bad: list[str] = []
    for atom in molecule.GetAtoms():
        if atom.GetAtomicNum() != 1:
            continue
        neighbours = atom.GetNeighbors()
        if neighbours and (parents is None or neighbours[0].GetIdx() in parents):
            length = float(np.linalg.norm(
                positions[atom.GetIdx()] - positions[neighbours[0].GetIdx()]))
            parent_rcov = pt.GetRcovalent(neighbours[0].GetAtomicNum())
            upper = max(_HYDROGEN_BOND_LENGTH[1], parent_rcov + 0.31 + 0.25)
            if not _HYDROGEN_BOND_LENGTH[0] < length < upper:
                bad.append(
                    f"H{atom.GetIdx()} bond to {neighbours[0].GetSymbol()}"
                    f"{neighbours[0].GetIdx()} is {length:.2f} A")
                continue
        bonded = {n.GetIdx() for n in atom.GetNeighbors()}
        if parents is not None and not (bonded & parents):
            continue
        distances = np.linalg.norm(heavy_xyz - positions[atom.GetIdx()], axis=1)
        for j, d in zip(heavy, distances):
            if j not in bonded and d < _HYDROGEN_MIN_HEAVY_DISTANCE:
                other = molecule.GetAtomWithIdx(j)
                bad.append(
                    f"H{atom.GetIdx()} is {d:.2f} A from {other.GetSymbol()}{j}"
                )
                break
    if bad:
        shown = "; ".join(bad[:5]) + (" ..." if len(bad) > 5 else "")
        raise CoordinateTransferError(
            f"{len(bad)} hydrogen(s) are misplaced: closer than "
            f"{_HYDROGEN_MIN_HEAVY_DISTANCE} A to a heavy atom they are not "
            f"bonded to, or with a bond to their parent outside "
            f"{_HYDROGEN_BOND_LENGTH[0]}-{_HYDROGEN_BOND_LENGTH[1]} A ({shown}). "
            "The ligand's hydrogens are not where their parent atoms put them, so "
            "the geometry would be wrong for every contact and MD built on it "
            "(F-C1)."
        )


def _assign_3d_stereo_or_raise(mol: Any, role: str) -> None:
    """Assign 3D stereochemistry, converting RDKit zero-length-vector crashes to CoordinateTransferError."""

    from rdkit import Chem

    try:
        Chem.AssignStereochemistryFrom3D(mol)
    except RuntimeError as exc:
        raise CoordinateTransferError(
            f"{role} has degenerate 3D coordinates and cannot define stereochemistry: {exc}"
        ) from exc


def verify_declared_stereochemistry(
    molecule,
    mapped_indices: set[int],
    *,
    tetrahedral: bool = True,
    double_bonds: bool = True,
) -> None:
    """
    DD-242: coordinates must realise every stereo element the chemistry
    declares -- tetrahedral centres and double-bond E/Z.

    `molecule` carries the declared chemistry (chiral tags, bond stereo) and,
    at the atoms in `mapped_indices`, the coordinates to be judged. Found by
    the Validation F discrepancy registry (issue #171): a pose of the other
    stereoisomer produced a molecule declaring one configuration while its
    geometry -- what PLIP, every geometric metric and MD follow -- encoded
    the other, with exit 0. DD-217 already refused this for tetrahedral
    centres on `reconstruct-ligand`; this is the same rule, applied to every
    path through `CoordinateTransfer`, and extended to double bonds on both.

    Refusals are CoordinateTransferError subclasses, so every caller already
    treats them as a per-compound failure:
      * inverted declared centre or flipped declared E/Z -> ChiralInversionError
      * near-planar centre (|v_norm| < 0.10, DD-217 / WR-02) or a double bond
        twisted between 60 and 120 degrees -> StereochemicalAmbiguityError

    Judged on a hydrogen-stripped copy (hydrogens may still carry the
    reference's coordinates), with declared and perceived stereo read from
    that same copy so the neighbour order behind every tag is identical.
    Not judged: an element whose atoms or heavy neighbours were not mapped
    (no pose reading exists); a centre with two or more terminal heavy atoms
    of one element (phosphate, sulfonate -- achiral, DD-217 invariant 4); a
    configurationally labile nitrogen (N+-H, or a neutral trivalent N that is
    neither a bridgehead nor in a three-membered ring); a metal or any other
    element outside the organic stereocentre set (a porphyrin Mg is planar by
    construction, not an ambiguous tetrahedral centre).

    Index-level disagreement is not by itself an inversion. The mapping may
    pair the pose with the reference through a graph symmetry (myo-inositol
    hexakisphosphate, a C2-symmetric macrocycle), so a tag can disagree at
    one index while the molecule is the declared stereoisomer. An inversion
    is refused only if, with stereo kept on the judged elements alone, the
    declared and the perceived molecule differ as canonical isomeric SMILES.
    """

    import math as _math

    from rdkit import Chem
    from rdkit.Chem import rdMolTransforms

    from .ligand_chemistry_restoration import compute_chiral_volume

    tetra_tags = (
        Chem.ChiralType.CHI_TETRAHEDRAL_CW,
        Chem.ChiralType.CHI_TETRAHEDRAL_CCW,
    )
    ez = (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ,
          Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOTRANS)
    has_tetra = tetrahedral and any(
        a.GetChiralTag() in tetra_tags for a in molecule.GetAtoms())
    has_ez = double_bonds and any(
        b.GetStereo() in ez for b in molecule.GetBonds())
    if not (has_tetra or has_ez):
        return

    heavy_original = [
        a.GetIdx() for a in molecule.GetAtoms() if a.GetAtomicNum() > 1
    ]
    try:
        # RemoveAllHs, not RemoveHs: RemoveHs keeps a hydrogen that defines
        # double-bond stereo (an amidine's [H]/N=C), so the heavy-atom count
        # check below failed and every such ligand was refused (thrombin's
        # benzamidine reference; found by the DD-232 reference-path check).
        # Hydrogens carry reference coordinates here, so a bond whose only
        # other substituent is H has no pose reading and is not judged.
        declared = Chem.RemoveAllHs(molecule, sanitize=False)
        declared.UpdatePropertyCache(strict=False)
        Chem.FastFindRings(declared)
    except Exception as exc:  # pragma: no cover - defensive
        raise CoordinateTransferError(
            "Could not prepare the transferred ligand for the declared-"
            f"stereochemistry check (DD-242): {exc}"
        ) from exc
    if declared.GetNumAtoms() != len(heavy_original):
        raise CoordinateTransferError(
            "Heavy-atom bookkeeping failed during the declared-"
            "stereochemistry check (DD-242)."
        )

    def mapped(idx: int) -> bool:
        return heavy_original[idx] in mapped_indices

    def label(idx: int) -> str:
        atom = declared.GetAtomWithIdx(idx)
        return f"{atom.GetSymbol()}{heavy_original[idx]}"

    perceived = Chem.Mol(declared)
    _assign_3d_stereo_or_raise(perceived, "Output ligand pose")
    conformer = declared.GetConformer()

    inverted: list[str] = []
    ambiguous: list[str] = []
    judged_atoms: set[int] = set()
    judged_bonds: set[int] = set()

    if has_tetra:
        ring_info = declared.GetRingInfo()
        for heavy_idx, atom in enumerate(declared.GetAtoms()):
            tag = atom.GetChiralTag()
            if tag not in tetra_tags:
                continue
            if atom.GetAtomicNum() not in _STEREOCENTRE_ELEMENTS:
                continue
            neighbours = [n.GetIdx() for n in atom.GetNeighbors()]
            if not all(mapped(i) for i in [heavy_idx] + neighbours):
                continue
            terminal_elements = [
                n.GetAtomicNum() for n in atom.GetNeighbors() if n.GetDegree() == 1
            ]
            if any(terminal_elements.count(z) >= 2 for z in set(terminal_elements)):
                continue
            if atom.GetAtomicNum() == 7:
                if atom.GetTotalNumHs() > 0:
                    continue
                if atom.GetDegree() == 3 and not (
                    ring_info.NumAtomRings(heavy_idx) >= 2
                    or ring_info.IsAtomInRingOfSize(heavy_idx, 3)
                ):
                    continue
            if len(neighbours) in (3, 4):
                _, v_norm = compute_chiral_volume(conformer, heavy_idx, neighbours)
                if abs(v_norm) < 0.10:
                    ambiguous.append(label(heavy_idx))
                    continue
            observed = perceived.GetAtomWithIdx(heavy_idx).GetChiralTag()
            if observed not in tetra_tags:
                continue
            judged_atoms.add(heavy_idx)
            if observed != tag:
                inverted.append(label(heavy_idx))

    if has_ez:
        # Declared E/Z, normalised to CIP E/Z labels on a copy that keeps the
        # declared bond stereo; perceived E/Z from the 3D coordinates.
        declared_ez = Chem.Mol(declared)
        Chem.AssignStereochemistry(declared_ez, cleanIt=True, force=True)
        for bond in declared_ez.GetBonds():
            want = bond.GetStereo()
            if want not in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
                continue
            a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            ends = [declared.GetAtomWithIdx(a), declared.GetAtomWithIdx(b)]
            involved = {a, b} | {n.GetIdx() for e in ends for n in e.GetNeighbors()}
            if not all(mapped(i) for i in involved):
                continue
            na = next((n.GetIdx() for n in ends[0].GetNeighbors() if n.GetIdx() != b), None)
            nb = next((n.GetIdx() for n in ends[1].GetNeighbors() if n.GetIdx() != a), None)
            where = f"{label(a)}={label(b)}"
            if na is not None and nb is not None:
                torsion = abs(rdMolTransforms.GetDihedralDeg(conformer, na, a, b, nb))
                if 60.0 < torsion < 120.0:
                    ambiguous.append(where)
                    continue
            got = perceived.GetBondBetweenAtoms(a, b).GetStereo()
            if got not in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
                continue
            judged_bonds.add(bond.GetIdx())
            if got != want:
                inverted.append(where)

    if ambiguous:
        raise StereochemicalAmbiguityError(
            f"Transferred coordinates leave {len(ambiguous)} declared stereo "
            f"element(s) geometrically ambiguous (near-planar centre, |v_norm| < "
            f"0.10, or a double bond twisted 60-120 degrees): {', '.join(ambiguous)}.",
            expected="unambiguous geometry at every declared stereo element",
            found=f"{len(ambiguous)} ambiguous declared stereo element(s)",
            fix_suggestion="Inspect the pose's coordinate quality at these atoms.",
        )
    if inverted and _same_stereoisomer(
            declared, perceived, judged_atoms, judged_bonds):
        return
    if inverted:
        raise ChiralInversionError(
            f"The pose's coordinates invert {len(inverted)} stereo element(s) "
            f"the reference chemistry declares: {', '.join(inverted)}. The "
            "result would declare one stereoisomer while its geometry is "
            "another.",
            expected="pose geometry matching every declared stereocentre and E/Z bond",
            found=f"{len(inverted)} inverted declared stereo element(s)",
            fix_suggestion=(
                "Check that the reference chemistry and the pose are the same "
                "stereoisomer. For a crystal structure, compare the deposited "
                "ligand's configuration with the CCD definition."
            ),
        )


# Elements judged as tetrahedral stereocentres (DD-242). Metals and oxygen
# are not: a coordination centre's "tag" is an artefact of perception.
_STEREOCENTRE_ELEMENTS = frozenset({5, 6, 7, 14, 15, 16, 32, 33, 34, 50, 51, 52})


def _same_stereoisomer(declared, perceived, judged_atoms, judged_bonds) -> bool:
    """
    True if `declared` and `perceived` are one stereoisomer up to graph
    symmetry, comparing stereo on the judged atoms and bonds only. Any
    failure to decide returns False, so the refusal stands.
    """
    from rdkit import Chem

    def canonical(mol) -> str:
        copy = Chem.Mol(mol)
        for atom in copy.GetAtoms():
            if atom.GetIdx() not in judged_atoms:
                atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        for bond in copy.GetBonds():
            if bond.GetIdx() not in judged_bonds:
                bond.SetStereo(Chem.BondStereo.STEREONONE)
            if bond.GetBondDir() != Chem.BondDir.NONE:
                bond.SetBondDir(Chem.BondDir.NONE)
        copy.RemoveAllConformers()
        return Chem.MolToSmiles(copy, isomericSmiles=True)

    try:
        declared_ez = Chem.Mol(declared)
        Chem.AssignStereochemistry(declared_ez, cleanIt=True, force=True)
        return canonical(declared_ez) == canonical(perceived)
    except Exception:  # pragma: no cover - defensive, fail closed
        return False


# ==========================================================
# Hydrogen Optimizer
# ==========================================================


class HydrogenOptimizer:
    """
    Optimize hydrogen coordinates while fixing heavy atoms.

    MMFF is attempted first. UFF is used as a fallback when
    MMFF parameters are unavailable -- EXCEPT for bonded
    alkaline-earth, transition or post-transition metals (DD-040): UFF's metal parameters
    are not scientifically defensible for coordination chemistry, so a
    bonded disallowed metal whose MMFF setup failed is refused loudly
    (the same class `LigandPreparer` already rejects) rather than
    silently UFF-optimized. Heavy atoms are `AddFixedPoint`-fixed, so
    the surface at stake is hydrogen positions around the coordinated
    metal -- exactly the geometry PLIP and downstream MD start from.
    """

    def __init__(
        self,
        ligand: Ligand,
    ):
        self.ligand = ligand

    # ------------------------------------------------------

    def optimize(self) -> Ligand:
        """Optimize hydrogen coordinates and return the ligand."""

        try:
            from rdkit.Chem import AllChem
        except ImportError:
            logger.warning(
                "RDKit force-field module unavailable; "
                "hydrogen optimization skipped."
            )
            return self.ligand

        #
        # Same reasoning as CoordinateTransfer.transfer(): reuse the
        # ligand's existing RDKit mol instead of rebuilding one from
        # scratch via `to_rdkit()`, which can re-derive a different
        # (though still chemically valid) aromaticity perception for
        # fused/heteroaromatic ring systems and spuriously trip the
        # bond-order preservation check downstream.
        #
        if self.ligand.rdkit_mol is not None:
            molecule = deepcopy(self.ligand.rdkit_mol)
        else:
            molecule = RDKitTopologyExtractor.to_rdkit(
                self.ligand
            )

        if molecule.GetNumConformers() == 0:
            logger.warning(
                "Ligand has no conformer; "
                "hydrogen optimization skipped."
            )
            return self.ligand

        force_field = None
        force_field_name = None

        try:
            properties = AllChem.MMFFGetMoleculeProperties(
                molecule
            )

            if properties is not None:
                force_field = (
                    AllChem.MMFFGetMoleculeForceField(
                        molecule,
                        properties,
                    )
                )

                if force_field is not None:
                    force_field_name = "MMFF"

        except Exception as exc:
            logger.debug(
                "MMFF initialization failed: %s",
                exc,
            )

        if force_field is None:
            # M2 / DD-040 gate: UFF is not a scientifically defensible
            # fallback for coordination chemistry. `LigandPreparer` already
            # rejects this exact molecule class upstream
            # (`_has_bonded_disallowed_metal`); the reconstruction/MD path
            # must apply the same rule here rather than silently
            # UFF-optimizing a Zn/Mg/Fe-type reference ligand the
            # preparation stage would refuse. The check runs against the
            # same `molecule` the force field just failed on (the ligand's
            # own RDKit mol, or the `to_rdkit()` rebuild of it) -- no new
            # topology source, no second definition of the metal class:
            # the atomic-number set lives in exactly one place
            # (`ligand_preparer._DISALLOWED_BONDED_METAL_ATOMIC_NUMS`) and
            # is imported, never copied. Imported lazily (function-local)
            # because `ligand_preparer` itself imports from this module
            # (`AtomMapper`/`CoordinateTransfer`/`HydrogenOptimizer` at
            # its line ~676) -- a top-level import here would be circular.
            from .ligand_preparer import _has_bonded_disallowed_metal

            if _has_bonded_disallowed_metal(molecule):
                raise ChemistryMismatchError(
                    "Hydrogen optimization refused: ligand contains a bonded "
                    "alkaline-earth, transition or post-transition metal (DD-040 set) "
                    "with no MMFF parameters "
                    "-- UFF is not a scientifically defensible fallback for "
                    "coordination chemistry (DD-040); rejected explicitly "
                    "rather than silently optimized with an inappropriate "
                    "force field."
                )
            try:
                force_field = (
                    AllChem.UFFGetMoleculeForceField(
                        molecule
                    )
                )

                if force_field is not None:
                    force_field_name = "UFF"

            except Exception as exc:
                logger.debug(
                    "UFF initialization failed: %s",
                    exc,
                )

        if force_field is None:
            logger.warning(
                "No compatible force field available; "
                "hydrogen optimization skipped."
            )
            return self.ligand

        try:
            for atom in molecule.GetAtoms():
                if atom.GetAtomicNum() != 1:
                    force_field.AddFixedPoint(
                        atom.GetIdx()
                    )

            force_field.Initialize()
            status = force_field.Minimize(
                maxIts=200
            )

            if status != 0:
                logger.warning(
                    "%s hydrogen optimization did not "
                    "fully converge (status %d).",
                    force_field_name,
                    status,
                )

            conformer = molecule.GetConformer()

            optimized_ligand = deepcopy(self.ligand)

            for rd_index, atom in enumerate(
                optimized_ligand.atoms
            ):
                position = conformer.GetAtomPosition(
                    rd_index
                )

                atom.x = float(position.x)
                atom.y = float(position.y)
                atom.z = float(position.z)

            #
            # Keep rdkit_mol in sync with the final, post-minimization
            # coordinates -- but only the coordinates. `molecule` is
            # the object the force field just ran on, and RDKit's MMFF
            # setup Kekulizes its input mol IN PLACE without restoring
            # aromatic bond types afterward, so adopting `molecule`
            # itself here would silently re-trip the bond-order
            # preservation check with a spurious Kekulized-vs-aromatic
            # mismatch. `optimized_ligand.rdkit_mol` (from the deepcopy
            # above) is untouched by the force field, so just move the
            # optimized positions onto its own conformer instead of
            # swapping in `molecule`. Only the `to_rdkit()` fallback
            # path (no original rdkit_mol) has no such mol to update in
            # place, so it still adopts `molecule` directly.
            #
            if optimized_ligand.rdkit_mol is not None:

                target_conformer = optimized_ligand.rdkit_mol.GetConformer()

                for rd_index in range(optimized_ligand.rdkit_mol.GetNumAtoms()):
                    target_conformer.SetAtomPosition(
                        rd_index,
                        conformer.GetAtomPosition(rd_index),
                    )

            else:
                optimized_ligand.rdkit_mol = molecule

            logger.info(
                "Hydrogen coordinates optimized using %s.",
                force_field_name,
            )

            return optimized_ligand

        except Exception as exc:
            logger.warning(
                "Hydrogen optimization failed: %s",
                exc,
            )

            return self.ligand


# ==========================================================
# Bond Order Preserver
# ==========================================================


class BondOrderPreserver:
    """Compare reference and reconstructed bond topology."""

    @staticmethod
    def verify(
        reference,
        rebuilt,
    ) -> bool:

        if (
            reference.GetNumAtoms()
            != rebuilt.GetNumAtoms()
        ):
            return False

        if (
            reference.GetNumBonds()
            != rebuilt.GetNumBonds()
        ):
            return False

        reference_bonds = {
            (
                min(
                    bond.GetBeginAtomIdx(),
                    bond.GetEndAtomIdx(),
                ),
                max(
                    bond.GetBeginAtomIdx(),
                    bond.GetEndAtomIdx(),
                ),
                bond.GetBondTypeAsDouble(),
            )
            for bond in reference.GetBonds()
        }

        rebuilt_bonds = {
            (
                min(
                    bond.GetBeginAtomIdx(),
                    bond.GetEndAtomIdx(),
                ),
                max(
                    bond.GetBeginAtomIdx(),
                    bond.GetEndAtomIdx(),
                ),
                bond.GetBondTypeAsDouble(),
            )
            for bond in rebuilt.GetBonds()
        }

        return reference_bonds == rebuilt_bonds