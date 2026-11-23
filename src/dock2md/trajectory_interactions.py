"""
trajectory_interactions.py

DD-068: per-frame PLIP interaction persistence over a real MD
trajectory. Reuses `plip_runner.py`'s `PLIPRunner`/`normalize_interactions`
COMPLETELY UNMODIFIED (per DD-063D's own design intent -- PLIP itself
stays wrapped as-is, never adapted for trajectory input) by writing
each frame's protein+ligand atoms out as its own temporary complex PDB
via MDAnalysis, then running the existing static-structure PLIP path
against it. Fingerprints/retention reuse `fingerprint.py`/`retention.py`
equally unmodified.

Real findings from manual verification (all confirmed via a real,
hands-on run against a real, 21-frame, PBC-whole trajectory before
this module was written)
-------------------------------------------------------------
* **A `.gro`-sourced MDAnalysis `Universe` carries no element
  information** (`AtomGroup.elements` raises "This Universe does not
  contain element information"). PLIP's own internal reader
  (OpenBabel) needs a populated PDB element column -- confirmed
  directly: writing a frame straight from an unmodified `.gro`-sourced
  `Universe` produces a PDB with a BLANK element column (columns
  77-78), and PLIP has previously been documented (`plip_runner.py`'s
  own module docstring) to fail on inputs with unreliable element
  columns. Fixed via MDAnalysis's own (non-deprecated, 2.x) guesser
  API: `universe.guess_TopologyAttrs(context="default",
  to_guess=["elements"])`, called once before writing any frame --
  confirmed to populate a correct element column (verified against
  real atom names: 'N'->'N', 'O1'->'O', ...), and confirmed PLIP then
  analyzes the result cleanly with real, varying interactions found
  per frame (not a static repeat -- three real frames of the same
  verification trajectory produced 10, 6, and 10 interaction records
  respectively).
* **Per-frame `InteractionFingerprint` objects do not need the
  CSV-round-trip `fingerprint_dataset.build_fingerprints` machinery.**
  That function exists to cross-validate a batch docking pipeline's
  `interactions.csv`/`interactions.summary.csv` pair -- there is no
  such pair for a live trajectory. `canonical_feature_key`
  (fingerprint.py) is the actual minimal, correct building block:
  confirmed a fingerprint built directly from one frame's
  `InteractionRecord` rows compares cleanly via `retention.
  compute_retention` against another frame's fingerprint, with no
  CSV I/O anywhere in between.

`chemistry_basis`/`ligand_source` are NOT invented here
-------------------------------------------------------------
An MD trajectory's ligand chemistry (bond order, formal charge,
protonation state) is fixed at parameterization time and does not
change during a classical MD run -- there is no new "chemistry
source" a trajectory frame introduces. `TrajectoryInteractionAnalyzer.
run()` therefore takes `chemistry_basis`/`ligand_source` as caller-
supplied parameters (mirroring `normalize_interactions`'s own existing
signature), passed through from whatever value the compound's own
docking-pipeline reconstruction already established -- never a new,
MD-specific enum value invented here (see `utils.ChemistryBasis`'s own
docstring: this project deliberately avoids overclaiming what a label
represents).

`pose` means "trajectory frame index" here, not "docking pose rank"
-------------------------------------------------------------
`InteractionFingerprint.pose` is reused, deliberately, to carry the
trajectory frame index for every fingerprint this module builds -- a
minimal, honest reuse of an existing integer identity field (both
concepts are "which member of this compound's structural ensemble"),
not a schema change to a frozen module.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from .exceptions import AnalysisError
from .fingerprint import FeaturePolicy, InteractionFingerprint, canonical_feature_key
from .interaction_dataset import InteractionRecord
from .models import DockingScore
from .plip_runner import PLIPRunner, normalize_interactions
from .retention import RetentionComparison, compute_retention
from .trajectory_preparation import PreparedTrajectory


def _recenter_on_protein(u, protein_selection: str) -> None:
    """
    DD-129 real bug fix: an OpenMM trajectory's own per-molecule PBC
    wrapping (DD-124's own `DCDReporter` default) can leave the ligand
    and protein represented in DIFFERENT periodic box images --
    physically adjacent/bonded, but tens of Angstroms apart in raw
    coordinates. Confirmed real (VAL-007's own post-DD-125 rerun): a
    genuine ~2 A ligand-protein contact read as ~65 A with no
    correction, causing PLIP to silently report zero interactions
    instead of the real ones present.

    RMSD/RMSF/radius-of-gyration/PCA/DCCM/DSSP (protein-only,
    intramolecular selections) and `LigandCOMAnalyzer` (a rigid-body-
    aligned RELATIVE displacement, immune to a constant per-frame
    offset -- confirmed, `ligand_dynamics.py`) are unaffected by this;
    only PLIP's own absolute-atom-distance-based interaction detection
    is. Applied here, once, to THIS analyzer's own local `Universe` --
    every analyzer in this codebase opens its own fresh `Universe`
    instance from the same files, so this never touches any other
    analyzer's own state.

    Uses MDAnalysis's own, tested `transformations.center_in_box`/
    `transformations.wrap` -- never a custom minimum-image
    reimplementation. `wrap(compound="residues")` needs no bond
    information (a real, confirmed constraint: OpenMM's own `PDBFile.
    writeFile` emits `CONECT` records only for the ligand, never the
    protein backbone) -- just the topology's own residue grouping,
    always present regardless of bonds. A no-op (within floating-point
    noise) for an already-centered/PBC-whole trajectory (e.g. GROMACS's
    own `prepare_trajectory`, which already runs `gmx trjconv -pbc mol
    -center` upstream) -- applied unconditionally rather than branching
    on engine, so any future backend/config that produces a
    split-image trajectory is protected too, not just today's known
    OpenMM case.
    """
    from MDAnalysis import transformations

    protein = u.select_atoms(protein_selection)
    if not protein:
        return
    u.trajectory.add_transformations(
        transformations.center_in_box(protein, wrap=True),
        transformations.wrap(u.atoms, compound="residues"),
    )


@dataclass(frozen=True, slots=True)
class AtomResolvedObservation:
    """
    DD-204: one observed interaction with its ATOM NAMES resolved.

    `InteractionRecord` carries `protein_atom_ids`/`ligand_atom_ids`, but
    those are PDB *serial numbers* assigned to the per-frame complex --
    not stable identifiers, and not something a pre-registration can
    quote. This is the same interaction with those serials resolved back
    to atom names against the very file PLIP was given, which is what an
    externally defined expected set is written in terms of.

    Atom names are sets rather than single values because a real
    interaction may involve several atoms on either side (a stacked ring
    contributes six).
    """

    protein_chain: str
    protein_resname: str
    protein_resnum: int
    protein_atoms: frozenset[str]
    ligand_atoms: frozenset[str]
    interaction_type: str


def _pdb_atom_index(pdb_path: Path) -> dict[int, tuple[str, str, int, str]]:
    """serial -> (chain, resname, resnum, atom name) for one written complex."""

    index: dict[int, tuple[str, str, int, str]] = {}
    for line in Path(pdb_path).read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        try:
            serial = int(line[6:11])
        except ValueError:
            continue
        chain = line[21].strip() or ""
        index[serial] = (
            chain, line[17:20].strip(), int(line[22:26]), line[12:16].strip(),
        )
    return index


def _chain_ids_from_counts(
    u, protein_selection: str, counts: tuple[tuple[str, int], ...],
) -> Optional[list[str]]:
    """
    DD-238. Per-atom chain IDs for the analysed `Universe`, from the
    receptor's ordinal chain composition.

    Returns `None` -- never a partial or padded answer -- when the
    composition does not describe the protein actually present. The
    trajectory and the receptor it was built from are two independent
    files; if they disagree about how many residues the protein has,
    these counts are not this system's, and applying them by position
    would silently mislabel residues. Refusing is the only safe answer.

    Atoms outside the protein selection are left with an empty chain ID
    and therefore keep whatever placeholder the writer uses for them --
    deliberately, so the ligand is never given a protein's chain.
    """

    residues = u.select_atoms(protein_selection).residues
    if len(residues) != sum(n_residues for _, n_residues in counts):
        return None

    chain_ids = [""] * len(u.atoms)
    position = 0
    for chain, n_residues in counts:
        for residue in residues[position:position + n_residues]:
            for index in residue.atoms.indices:
                chain_ids[index] = chain
        position += n_residues
    return chain_ids


# Width of the PDB residue-name field (columns 18-20).
_PDB_RESNAME_WIDTH = 3


def _ligand_own_sites(interaction_sets: dict, ligand_residue_name: Optional[str]) -> dict:
    """
    DD-238. Restrict PLIP's `interaction_sets` to the ligand's OWN site.

    PLIP keys a binding site `"{resname}:{chain}:{resnum}"` and returns
    one site per residue it classifies as a ligand -- and it classifies
    any residue it does not recognise as a standard amino acid as one. A
    receptor whose histidines carry the AMBER tautomer names `HID`/`HIE`/
    `HIP` (which pre-registration §4.2 requires, so the observed
    protonation is recorded rather than re-predicted) therefore yields a
    site per histidine. `normalize_interactions` walks every site, so
    those sites' protein-protein contacts land in the same keyspace as
    the real ligand's. Measured on a real UOX frame: 21 sites, and 8
    distinct non-ligand atom names appearing on the ligand side of the
    resulting observations.

    Choosing the ligand's own site is the CALLER's policy decision, not
    `normalize_interactions`'s job, so it is applied here and that shared
    function is left untouched for its four other callers (two in
    `interactions_engine`, one each in `run_engine.pipeline` and
    `reference_resolution`).

    Matched on RESIDUE NAME rather than chain: a `.gro`-derived per-frame
    PDB carries no chain for the ligand, and PLIP names a blank chain `Z`
    (observed directly), while the same ligand on an explicit chain
    appears as that chain. The residue name is the one field stable
    across both, and it comes from the same topology the PDB was written
    from.
    """

    if not ligand_residue_name:
        return interaction_sets
    # F-M1: PLIP reads the per-frame PDB, whose residue-name field holds three characters, so a
    # four-character topology name (Interchange's `MOL0`) reaches PLIP as `MOL` and the key is
    # `MOL:X:164`. The topology name is kept for every other consumer; only the comparison with
    # PLIP's key uses the name as the PDB format can carry it.
    pdb_name = ligand_residue_name[:_PDB_RESNAME_WIDTH]
    own = {
        key: value
        for key, value in interaction_sets.items()
        if key.split(":", 1)[0] == pdb_name
    }
    if len(own) > 1:
        # One ligand residue has one PLIP site. Two keys sharing its name (the
        # PDB-truncated `MOL` of an OpenFF `MOL0` beside a hetero residue
        # `MOL`) would be summed into one fingerprint without a sign of it.
        raise AnalysisError(
            f"{len(own)} PLIP binding sites match the ligand residue name "
            f"'{ligand_residue_name}' (as PLIP sees it in a PDB file: '{pdb_name}'): "
            f"{sorted(own)}. Refusing to merge them into one fingerprint; "
            "rename the other residue so the ligand's name is its own."
        )
    return own


def _resolve_atom_names(ids: str, index) -> frozenset[str]:
    names: set[str] = set()
    for token in (ids or "").replace(";", ",").split(","):
        token = token.strip()
        if not token:
            continue
        try:
            serial = int(token)
        except ValueError:
            continue
        entry = index.get(serial)
        if entry is not None:
            names.add(entry[3].upper())
    return frozenset(names)


@dataclass(frozen=True, slots=True)
class TrajectoryInteractionResult:
    """
    One compound's full per-frame interaction-persistence result.
    `fingerprints`/`retention_by_frame` are keyed by frame index (the
    same integer stored in each `InteractionFingerprint.pose`) so a
    caller can look either up without re-deriving frame identity.
    """

    identifier: str
    reference_frame: int
    frame_indices: tuple[int, ...]
    times_ps: tuple[float, ...]
    fingerprints: dict[int, InteractionFingerprint]
    retention_by_frame: dict[int, RetentionComparison]
    #
    # DD-204, both defaulted so every existing construction site keeps
    # working unchanged. `atom_observations` is the same per-frame PLIP
    # output with atom names resolved; `system_atoms` records which
    # atoms EXIST in the analysed system, which is what separates "this
    # interaction was never formed" from "its partner atoms were not in
    # the model at all".
    #
    atom_observations: dict[int, tuple[AtomResolvedObservation, ...]] = field(
        default_factory=dict,
    )
    system_atoms: frozenset[str] = frozenset()


class TrajectoryInteractionAnalyzer:
    """
    Per-frame PLIP interaction persistence -- one `PLIPRunner.analyze()`
    call per (strided) frame, normalized into `InteractionRecord` rows,
    folded into one `InteractionFingerprint` per frame, then compared
    against a fixed reference frame's fingerprint via
    `retention.compute_retention`.
    """

    def __init__(self, *, feature_policy: Optional[FeaturePolicy] = None):
        self.feature_policy = feature_policy or FeaturePolicy.default()

    def run(
        self,
        prepared_trajectory: PreparedTrajectory,
        workspace: Path,
        *,
        identifier: str,
        chemistry_basis: str,
        ligand_source: Optional[str] = None,
        docking_score: Optional[DockingScore] = None,
        reference_frame: int = 0,
        frame_stride: int = 1,
    ) -> TrajectoryInteractionResult:
        try:
            import MDAnalysis as mda
        except ImportError as exc:
            raise AnalysisError(
                "MDAnalysis is not installed in the active Python environment.",
                fix_suggestion=(
                    "Install it with 'pip install MDAnalysis==2.10.0' "
                    "(or 'conda env create -f environment-md-gromacs.yml' for "
                    "GROMACS MD, 'environment-md-openmm.yml' for OpenMM), then "
                    "re-run this command."
                ),
            ) from exc

        if frame_stride < 1:
            raise AnalysisError(f"frame_stride must be >= 1, got {frame_stride}.")

        from .dependency_tracking import record_use

        record_use("mdanalysis", detail="per-frame trajectory interaction analysis")
        workspace = Path(workspace)
        workspace.mkdir(parents=True, exist_ok=True)

        u = mda.Universe(str(prepared_trajectory.structure_path), str(prepared_trajectory.trajectory_path))
        u.guess_TopologyAttrs(context="default", to_guess=["elements"])
        _recenter_on_protein(u, prepared_trajectory.protein_selection)
        complex_atoms = u.select_atoms(
            f"{prepared_trajectory.protein_selection} or {prepared_trajectory.ligand_selection}",
        )
        if not complex_atoms:
            raise AnalysisError(
                f"Combined selection '{prepared_trajectory.protein_selection} or "
                f"{prepared_trajectory.ligand_selection}' matched no atoms.",
            )

        # DD-238. Restore chain identity before anything is written. The
        # `.gro` topology source has no chain field, so MDAnalysis's
        # PDBWriter would otherwise emit one placeholder chain for every
        # atom -- and PLIP, given a complex that is a single chain, does
        # not merely mislabel the residues: it reports NO interaction at
        # all for the ligand. Measured on a real UOX frame: 0 interactions
        # in all 11 categories with the whole complex as one chain, against
        # 7 with the protein split A/B, on 205 protein atoms that were
        # within 4.1 A of the ligand either way.
        #
        # `None` means the composition is unknown, and then nothing is set
        # -- byte-identical to the behaviour before this field existed.
        chain_counts = prepared_trajectory.chain_residue_counts
        if chain_counts:
            chain_ids = _chain_ids_from_counts(
                u, prepared_trajectory.protein_selection, chain_counts,
            )
            if chain_ids is not None:
                # `chainIDs` is a topology attribute, so it has to be ADDED
                # to a Universe whose `.gro` source never carried one --
                # plain attribute assignment on an `AtomGroup` raises
                # ("Cannot set arbitrary attributes to a Group"). When a
                # source does already provide it, assign instead of adding.
                if hasattr(u.atoms, "chainIDs"):
                    u.atoms.chainIDs = chain_ids
                else:
                    u.add_TopologyAttr("chainIDs", chain_ids)

        frame_indices: list[int] = []
        times_ps: list[float] = []
        fingerprints: dict[int, InteractionFingerprint] = {}
        atom_observations: dict[int, tuple[AtomResolvedObservation, ...]] = {}
        system_atoms: frozenset[str] = frozenset()

        for frame_index, ts in enumerate(u.trajectory):
            if frame_index % frame_stride != 0 and frame_index != reference_frame:
                continue

            frame_dir = workspace / f"frame_{frame_index}"
            frame_dir.mkdir(parents=True, exist_ok=True)
            pdb_path = frame_dir / "complex.pdb"
            complex_atoms.write(str(pdb_path))

            runner = PLIPRunner(work_dir=frame_dir)
            interaction_sets = runner.analyze(pdb_path)

            # DD-238. Score the LIGAND's site only. PLIP returns a site per
            # residue it classifies as a ligand, and any residue it does not
            # recognise as a standard amino acid counts as one -- so this
            # receptor's AMBER-named histidines (HID/HIE/HIP, required by
            # pre-registration section 4.2) each contribute a site whose
            # protein-protein contacts would otherwise share the keyspace
            # with the real ligand's.
            ligand_sites = _ligand_own_sites(
                interaction_sets, prepared_trajectory.ligand_residue_name,
            )
            if interaction_sets and not ligand_sites:
                # PLIP reported sites but none of them is the ligand's. The
                # filter cannot be silently producing an empty result -- that
                # is indistinguishable from "the ligand formed no
                # interactions" and would read as a real, wrong finding.
                raise AnalysisError(
                    f"Frame {frame_index}: PLIP reported {len(interaction_sets)} "
                    f"binding site(s) but none for the ligand residue "
                    f"'{prepared_trajectory.ligand_residue_name}' (as PLIP sees it in a PDB "
                    f"file: '{prepared_trajectory.ligand_residue_name[:_PDB_RESNAME_WIDTH]}'). Sites: "
                    f"{sorted(interaction_sets)[:8]}. Refusing to score a "
                    f"dataset that is not the ligand's own site.",
                )

            records: tuple[InteractionRecord, ...] = tuple(normalize_interactions(
                ligand_sites, identifier=identifier, pose=frame_index,
                docking_score=docking_score, ligand_source=ligand_source,
                chemistry_basis=chemistry_basis,
            ))

            features = frozenset(
                canonical_feature_key(
                    r.protein_chain, r.protein_resname, r.protein_resnum, r.interaction_type,
                )
                for r in records
            )
            fingerprints[frame_index] = InteractionFingerprint(
                identifier=identifier, pose=frame_index, score_value=None,
                features=features, chemistry_basis=chemistry_basis, ligand_source=ligand_source,
                feature_policy_id=self.feature_policy.policy_id,
                feature_policy=self.feature_policy.policy_string,
            )
            # DD-204: resolve PLIP's serials back to atom names against
            # the very file it was given, so an externally defined
            # expected set (written in atom names) can be scored.
            atom_index = _pdb_atom_index(pdb_path)
            atom_observations[frame_index] = tuple(
                AtomResolvedObservation(
                    protein_chain=r.protein_chain,
                    protein_resname=r.protein_resname,
                    protein_resnum=r.protein_resnum,
                    protein_atoms=_resolve_atom_names(r.protein_atom_ids, atom_index),
                    ligand_atoms=_resolve_atom_names(r.ligand_atom_ids, atom_index),
                    interaction_type=r.interaction_type,
                )
                for r in records
            )
            if frame_index == reference_frame:
                system_atoms = frozenset(
                    f"{(chain or '').upper()}:{resname.upper()}{resnum}:{name.upper()}"
                    for chain, resname, resnum, name in atom_index.values()
                )

            frame_indices.append(frame_index)
            times_ps.append(float(ts.time))

        if reference_frame not in fingerprints:
            raise AnalysisError(
                f"reference_frame={reference_frame} was not analyzed (check "
                "frame_stride/reference_frame against the trajectory's real "
                "frame count).",
            )

        reference_fp = fingerprints[reference_frame]
        retention_by_frame = {
            idx: compute_retention(fp, reference_fp)
            for idx, fp in fingerprints.items()
        }

        return TrajectoryInteractionResult(
            identifier=identifier, reference_frame=reference_frame,
            frame_indices=tuple(frame_indices), times_ps=tuple(times_ps),
            fingerprints=fingerprints, retention_by_frame=retention_by_frame,
            atom_observations=atom_observations, system_atoms=system_atoms,
        )


def write_frame_interaction_fingerprints_csv(result: TrajectoryInteractionResult, path: Path) -> None:
    """One row per (frame, feature) -- sparse, mirrors `fingerprint_dataset.write_sparse_csv`'s own shape."""

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["frame_index", "time_ps", "feature"])
        for frame_index, time_ps in zip(result.frame_indices, result.times_ps):
            fp = result.fingerprints[frame_index]
            for feature in sorted(fp.features):
                writer.writerow([frame_index, time_ps, feature])


def write_retention_csv(result: TrajectoryInteractionResult, path: Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow([
            "frame_index", "time_ps", "jaccard_similarity",
            "reference_retention_fraction", "residue_retention_fraction",
            "shared_feature_count", "reference_feature_count", "query_feature_count",
        ])
        for frame_index, time_ps in zip(result.frame_indices, result.times_ps):
            comparison = result.retention_by_frame[frame_index]
            writer.writerow([
                frame_index, time_ps, comparison.jaccard_similarity,
                comparison.reference_retention_fraction, comparison.residue_retention_fraction,
                len(comparison.shared_features), comparison.reference_feature_count,
                comparison.query_feature_count,
            ])
