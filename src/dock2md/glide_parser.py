"""
glide_parser.py

Native Schrodinger Glide `_pv.maegz` (pose-viewer, Maestro format)
docking-output parsing.

Real-fixture-audited facts this module encodes directly (real
~490,000-entry HTVS pose-viewer file, PDB 6WHA target, obtained from
another researcher with no redistribution restriction -- see the
Glide real-fixture-semantics audit report):

* A `_pv.maegz` file is a MULTI-COMPOUND CONTAINER -- one physical
  file holds one prepared-receptor block plus many thousands (in the
  real fixture, ~490,000) of ligand-pose blocks. This is a genuinely
  different shape than every other supported engine (Vina/rDock/
  Smina/GNINA all have one physical file per compound) -- see
  `models.DockingUnit` and DD-036 for the abstraction this motivated,
  and DD-037 for this adapter's own design decisions.
* The receptor block is reliably, exhaustively identifiable via the
  `b_glide_receptor` boolean property -- confirmed present on EXACTLY
  one block in the real file, never more, never zero. Every other
  block carries `i_i_glide_lignum` instead (confirmed: a complete,
  disjoint partition -- every non-receptor block has it, no receptor
  block does).
* `r_i_docking_score` and `r_i_glide_gscore` were confirmed identical
  in every one of 31 real sampled entries (0 divergences);
  `r_i_glide_eff_state_penalty` was 0.0 in every sample. `r_i_docking_score`
  is used as the primary score when present (falling back to
  `r_i_glide_gscore` if a real file ever omits it -- not observed, but
  not assumed impossible either); `units="kcal/mol"` is asserted from
  Glide's own published documentation convention, NOT derived from
  anything inside the file itself (no unit string appears anywhere in
  a real `_pv.maegz` file).
* `i_i_glide_posenum`/`i_i_glide_confnum` are confirmed EMPIRICALLY NOT
  usable as a pose-rank field (no correlation with score rank or file
  position across a real 31-entry sample spanning the whole file).
  `i_i_glide_lignum` is confirmed a campaign-wide (not per-file)
  monotonic ligand index, not a rank either. The real file is already
  globally sorted by score (best first); Dock2MD's own "pose 1..N"
  concept, for this adapter, means the Nth OCCURRENCE of one resolved
  compound identity IN FILE ORDER -- never these Glide-internal
  bookkeeping fields.
* Compound identity is the raw `s_m_title` string, VERBATIM (including
  any LigPrep protonation/stereo-state suffix, e.g. `.0`/`.1`/`.2`) --
  never normalized/collapsed. A real, confirmed case
  (`ZINCfh000001o3o9`) shows suffix assignment is NOT globally
  consistent across separate physical occurrences of what may be the
  "same" state (some occurrences of an identical 43-atom docked result
  carried a `.1` suffix, others carried no suffix at all) -- consistent
  with Dock2MD's established, project-wide principle of never inferring
  identity from geometry/chemistry, only from the docking output's own
  recorded label.
* The SAME title string can legitimately correspond to CHEMICALLY
  DIFFERENT structures within one real file (confirmed: two occurrences
  of the bare title `ZINCfh000001o3o9` share a 43-atom state, but a
  THIRD occurrence of that exact same bare title is a 42-atom, different-
  score, different structure) -- silently treating all same-titled
  occurrences as "poses" of one compound would conflate chemically
  distinct molecules under one identity, violating the fundamental
  Dock2MD invariant that all poses of one compound share the same
  topology.
* `(title, atom_count)` is ALSO NOT a sufficient chemistry
  discriminator -- confirmed by a dedicated real full-file audit (all
  490,243 real ligand blocks, 62.2s unsanitized pass): of 33,839 real
  `(title, atom_count)` groups with 2+ entries, 12,883 (38%) contain
  entries that are chemically DIFFERENT structures despite sharing
  both title and atom count (every differing group splits into exactly
  2 distinct structures, never 3+ -- consistent with LigPrep enumerating
  a tautomer/regiochemistry pair under one shared title with no
  distinguishing suffix). Real docking scores for these pairs differ by
  0.000-5.704 kcal/mol (mean 0.615; over half differ by >0.5 kcal/mol)
  -- a real, scientifically meaningful difference score alone cannot
  reliably flag (some pairs tie exactly). This adapter therefore groups
  occurrences by `(title, atom_count, chemistry_signature)`, where
  `chemistry_signature` is a deterministic RDKit-derived signature (see
  `_chemistry_signature`) computed ONLY for entries in a group that
  actually has 2+ members sharing (title, atom_count) -- the common
  case (a title/atom_count pair with exactly one entry) never pays this
  cost. See `_GLIDE_VARIANT_SUFFIX` below for the deterministic,
  order-based disambiguation this produces when a group turns out to
  be chemically heterogeneous.
* Real Maestro ligand blocks carry COMPLETE explicit hydrogens (heavy
  atoms + explicit H already satisfy full valence -- confirmed via
  RDKit sanitization succeeding without `AddHs()`, unlike rDock/rxDock's
  own output which only ever carries polar hydrogens). No `AddHs()`
  step is applied here.
* RDKit's `Chem.MaeMolSupplier` requires a file-like object (e.g.
  `gzip.open(path)`), NOT a raw path string -- passing a raw path
  raises a block-parsing error on the leading, ubiquitous, unnamed
  `s_m_m2io_version` header block every real Maestro file carries.
* Real chemistry is NOT universally sanitize-clean across the whole
  file -- a genuine RDKit valence error was found elsewhere in the
  real ~490,000-entry file during broad sampling. Every chemistry
  extraction here is therefore per-entry fault-isolated (a malformed
  ligand's chemistry failure never aborts discovery/scoring of any
  other entry in the same container).

This is NOT a docking-execution layer (no Glide/Schrodinger process is
ever invoked here) -- see `docking_engine_adapter.py`'s own module
docstring for that boundary.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import gzip
import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional

from .constants import GLIDE_OUTPUT_EXTENSIONS, MAEGZ_EXTENSION
from .docking_scores import DockingScoreRecord, ScoreScanFailure
from .exceptions import DockingScoreError, FileParsingError
from .models import DockingPose, DockingScore, DockingUnit, Ligand, ScoreDirection
from .rdkit_utils import RDKitTopologyExtractor

logger = logging.getLogger(__name__)

RECEPTOR_FLAG_PROPERTY = "b_glide_receptor"
LIGAND_MARKER_PROPERTY = "i_i_glide_lignum"
SCORE_PROPERTY = "r_i_docking_score"
GSCORE_FALLBACK_PROPERTY = "r_i_glide_gscore"

SCORE_SOURCE_GLIDE_MAEGZ = "glide_maegz"

#
# Deterministic disambiguation suffix applied when the SAME title
# string covers more than one distinct (by atom count) structure --
# never inferred/silently merged. The first-encountered (in file
# order) atom-count variant keeps the bare title; every subsequent
# distinct variant gets "#2", "#3", ... appended. This is a Dock2MD-
# assigned label, not a Glide-native one -- documented explicitly so
# it is never confused with a real Glide/LigPrep naming convention.
#
_GLIDE_VARIANT_SUFFIX = "#{n}"


def discover_glide_files(path: Path) -> list[Path]:
    """
    Glide discovery is dual-mode, unlike every other engine's
    discovery: `path` may be a directory containing one or more real
    `_pv.maegz`/`.mae` container files (aggregated across all of
    them), OR a single container file directly (the common real case
    -- one Glide job's output is already one complete container, not
    a directory of many small per-compound files). Sorted in both
    cases for deterministic downstream ordering.
    """

    if path.is_dir():
        files: set[Path] = set()
        for extension in GLIDE_OUTPUT_EXTENSIONS:
            files.update(path.rglob(f"*{extension}"))
        return sorted(files)

    if not path.exists():
        return []

    return [path]


def _open_supplier_with_handle(path: Path, *, sanitize: bool):
    from rdkit import Chem

    handle = None
    try:
        handle = gzip.open(path) if path.suffix.lower() == MAEGZ_EXTENSION else open(path, "rb")
        return Chem.MaeMolSupplier(handle, sanitize=sanitize), handle
    except (gzip.BadGzipFile, EOFError, OSError, RuntimeError, ValueError) as exc:
        if handle is not None:
            try:
                handle.close()
            except Exception:
                pass
        raise FileParsingError(
            f"Unable to open Glide file '{path}': {exc}",
            fix_suggestion="Provide a valid, non-corrupted Glide .mae or .maegz pose-viewer file.",
        ) from exc


def _open_supplier(path: Path, *, sanitize: bool):
    supplier, _handle = _open_supplier_with_handle(path, sanitize=sanitize)
    return supplier


@dataclass(frozen=True, slots=True)
class _GlideEntry:
    """One real ligand-pose block's lightweight (no-conformer-parse) metadata."""

    block_index: int
    title: str
    atom_count: int
    score: DockingScore
    lignum: Optional[int]


def _detect_score(mol, path: Path, block_index: int) -> DockingScore:
    has_docking_score = mol.HasProp(SCORE_PROPERTY)
    has_gscore = mol.HasProp(GSCORE_FALLBACK_PROPERTY)

    if not has_docking_score and not has_gscore:
        raise DockingScoreError(
            f"'{path}' block {block_index}: neither '{SCORE_PROPERTY}' nor "
            f"'{GSCORE_FALLBACK_PROPERTY}' present."
        )

    score_name = SCORE_PROPERTY if has_docking_score else GSCORE_FALLBACK_PROPERTY
    raw = mol.GetProp(score_name)

    try:
        value = float(str(raw).strip())
    except ValueError:
        raise DockingScoreError(
            f"'{path}' block {block_index}: non-numeric {score_name} value {raw!r}."
        )

    return DockingScore(
        engine="glide", name=score_name, value=value,
        #
        # Lower-is-better: Glide's docking score is a more-negative-is-
        # better empirical scoring function value, the same convention
        # as every other engine currently supported. "kcal/mol" is
        # Glide's own well-established, widely published documentation
        # convention -- not derived from anything inside this file
        # itself (see module docstring).
        #
        direction=ScoreDirection.LOWER_IS_BETTER, units="kcal/mol",
    )


def _scan_container(path: Path) -> list[_GlideEntry]:
    """
    ONE streaming, unsanitized (fast) pass over a real container file,
    extracting only lightweight scalar properties -- never building a
    full atom/bond graph here (that is `parse_glide_pose`'s job, for
    exactly the one entry actually requested). A single malformed
    block (confirmed to occur in the real full file) is logged and
    skipped, never aborting the rest of a large real scan.
    """

    supplier = _open_supplier(path, sanitize=False)
    entries: list[_GlideEntry] = []
    receptor_blocks = 0

    try:
        iterator = iter(supplier)
        block_index = 0
        while True:
            try:
                mol = next(iterator)
            except StopIteration:
                break
            except (gzip.BadGzipFile, EOFError, OSError, RuntimeError, ValueError) as exc:
                raise FileParsingError(
                    f"Unable to read Glide file '{path}' at block {block_index}: {exc}",
                    fix_suggestion="Verify the .mae/.maegz archive is complete and not corrupted.",
                ) from exc

            if mol is None:
                logger.warning("'%s' block %d: failed to parse; skipped.", path, block_index)
                block_index += 1
                continue

            if mol.HasProp(RECEPTOR_FLAG_PROPERTY):
                receptor_blocks += 1
                block_index += 1
                continue

            if not mol.HasProp(LIGAND_MARKER_PROPERTY):
                logger.warning(
                    "'%s' block %d: neither a receptor block nor a ligand block "
                    "(no '%s'/'%s' property); skipped.",
                    path, block_index, RECEPTOR_FLAG_PROPERTY, LIGAND_MARKER_PROPERTY,
                )
                block_index += 1
                continue

            try:
                title = mol.GetProp("_Name").strip() if mol.HasProp("_Name") else ""
                if not title:
                    raise DockingScoreError(f"'{path}' block {block_index}: blank ligand title.")
                score = _detect_score(mol, path, block_index)
                lignum = int(mol.GetProp(LIGAND_MARKER_PROPERTY))
            except Exception as exc:
                logger.warning("'%s' block %d: %s; skipped.", path, block_index, exc)
                block_index += 1
                continue

            entries.append(_GlideEntry(
                block_index=block_index, title=title, atom_count=mol.GetNumAtoms(),
                score=score, lignum=lignum,
            ))
            block_index += 1
    except FileParsingError:
        raise
    except (gzip.BadGzipFile, EOFError, OSError, RuntimeError, ValueError) as exc:
        raise FileParsingError(
            f"Unable to read Glide file '{path}': {exc}",
            fix_suggestion="Verify the .mae/.maegz archive is complete and not corrupted.",
        ) from exc

    if receptor_blocks != 1:
        raise FileParsingError(
            f"'{path}': expected exactly one receptor block "
            f"('{RECEPTOR_FLAG_PROPERTY}'), found {receptor_blocks}. Real Glide "
            "`_pv.maegz` output is confirmed to always carry exactly one -- "
            "refusing to guess which block(s) are the receptor for an "
            "anomalous file."
        )

    if not entries:
        raise FileParsingError(f"'{path}': no valid ligand-pose blocks found.")

    return entries


@dataclass(frozen=True, slots=True)
class _ContainerIndex:
    by_identity: dict[str, list[_GlideEntry]]
    identity_by_first_block: dict[int, str]


#
# Process-local, per-container-path cache: a real ~490,000-entry file
# is expensive enough to scan once that re-scanning it for every
# discover()/identify()/scan_scores() call within one Dock2MD run
# would be wasteful -- not persisted across separate process
# invocations, which is expected and sufficient (matches how every
# other engine's cheap discovery needs no cross-run persistence).
#
_INDEX_CACHE: dict[Path, _ContainerIndex] = {}


def _strip_unstable_nitrogen_stereo(mol) -> None:
    """
    Clears any chiral tag RDKit assigned to a NITROGEN atom, in place.

    `AssignStereochemistryFrom3D` perceives stereo purely from spatial
    geometry -- it has no concept of whether a perceived "stereocenter"
    is actually configurationally STABLE. A free (non-bridged) amine
    nitrogen inverts (pyramidal inversion) on a nanosecond timescale at
    room temperature -- real, well-established chemistry -- so its
    apparent "R"/"S" from one docked conformer is not a stable,
    experimentally distinguishable prepared state the way a carbon
    stereocenter's configuration is. Left unfiltered, this is a real
    theoretical risk of a POSE-DEPENDENT identity artifact: the exact
    same prepared LigPrep molecule, docked/minimized into two
    independent 3D results, could show a flipped nitrogen pyramidal
    sense purely from where the geometry optimization settled, and get
    incorrectly split into two different compound identities.

    A dedicated real full-file audit (33,839 real (title, atom_count)
    collision groups) found NO confirmed case of this actually
    happening -- every one of the 19 real groups with matching
    topology but differing full stereo signature remained genuinely
    distinct even after this exact filter was applied (a real carbon,
    or other stable, stereocenter difference was always also present).
    This filter is applied anyway as a zero-cost, evidence-informed
    hardening against a known real risk class, not because the real
    fixture proved it necessary -- it does not reduce discriminating
    power for any real case found, and removes a real theoretical
    failure mode for data not yet seen. This is deliberately a coarse,
    general rule (excludes every nitrogen stereocenter, not only
    genuinely free/unconstrained ones) -- correctly distinguishing a
    rare, genuinely configurationally-stable bridged/constrained
    nitrogen (e.g. a strained bicyclic bridgehead) from an ordinary
    free amine would require real structural/ring-strain analysis not
    justified by any evidence found in this real fixture.
    """

    from rdkit import Chem

    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "N" and atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)


def _chemistry_signature(path: Path, block_index: int) -> Optional[str]:
    """
    A deterministic, RDKit-derived chemistry signature for ONE real
    block -- used ONLY to disambiguate a real, confirmed case: two
    entries can share both title AND atom_count while being
    chemically different structures (see module docstring; a real
    full-file audit found this in 38% of 33,839 real (title,
    atom_count) groups with 2+ entries, always splitting into exactly
    2 distinct structures -- not a rare edge case).

    Stereochemistry is derived FROM THE REAL 3D CONFORMER
    (`AssignStereochemistryFrom3D`), never from the file's embedded
    `s_st_Chirality_*` LigPrep tags (those describe the INPUT 2D
    structure's parity, not the actual docked 3D structure -- the
    conformer is the ground truth for what was actually docked) --
    EXCEPT at nitrogen atoms, whose 3D-perceived stereo is deliberately
    discarded before signature computation (see
    `_strip_unstable_nitrogen_stereo`) since free amine nitrogen
    "chirality" is not a stable, prepared-state-distinguishing property.
    Canonical isomeric SMILES (`isomericSmiles=True`) on the sanitized,
    stereo-perceived (nitrogen-stripped) molecule captures connectivity,
    remaining stereochemistry, formal charge, and isotopes together --
    RDKit's canonical SMILES writer annotates all of these directly.
    Returns `None` on any real chemistry failure (e.g. a valence error,
    confirmed to occur elsewhere in the real full file) -- `None` is
    treated as its own always-unique identity by
    `_build_container_index`, never silently merged with anything,
    since we could not verify it matches.
    """

    from rdkit import Chem

    mol = _get_mol_at_block(path, block_index)
    if mol is None:
        return None

    try:
        Chem.SanitizeMol(mol)
        Chem.AssignStereochemistryFrom3D(mol)
        _strip_unstable_nitrogen_stereo(mol)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
    except Exception as exc:
        logger.warning(
            "'%s' block %d: chemistry-signature computation failed (%s); "
            "treated as its own unique identity.", path, block_index, exc,
        )
        return None


def _build_container_index(path: Path) -> _ContainerIndex:
    cached = _INDEX_CACHE.get(path)
    if cached is not None:
        return cached

    entries = _scan_container(path)

    #
    # Pass 1 grouping: (title, atom_count) -- NOT title alone, since a
    # real confirmed case shows the same title can legitimately cover
    # structures of different sizes (see module docstring). Groups
    # ordered by first appearance (file order).
    #
    atom_count_groups_by_title: dict[str, list[tuple[int, list[_GlideEntry]]]] = {}

    for entry in entries:
        groups = atom_count_groups_by_title.setdefault(entry.title, [])
        matched = next((g for g in groups if g[0] == entry.atom_count), None)
        if matched is None:
            groups.append((entry.atom_count, [entry]))
        else:
            matched[1].append(entry)

    #
    # Pass 2 (selective, expensive): a (title, atom_count) group with
    # 2+ entries is NOT automatically one compound -- real evidence
    # (see `_chemistry_signature`'s docstring) proves atom_count alone
    # is not a sufficient chemistry discriminator. Every entry in such
    # a group gets a real chemistry signature computed; entries with
    # only 1 occurrence never pay this cost at all (the common case:
    # most real (title, atom_count) groups are singletons).
    #
    # Candidate block indices are collected FIRST and signatures
    # computed in ASCENDING block-index order across the WHOLE file --
    # NOT grouped/iterated by title first. Titles are keyed by first
    # OCCURRENCE, but a title's OTHER (repeat) occurrences can sit
    # anywhere later in the file; iterating candidates title-by-title
    # would request blocks out of order across different titles,
    # defeating the resumable supplier cache's one-sequential-pass
    # guarantee and silently reintroducing an O(N^2)-shaped cost here
    # (the exact class of defect `_get_mol_at_block` was built to
    # avoid for `parse_pose()` -- found by direct measurement during
    # this same hardening pass, not assumed away).
    #
    candidate_block_indices: list[int] = []
    for atom_count_groups in atom_count_groups_by_title.values():
        for _atom_count, group_entries in atom_count_groups:
            if len(group_entries) > 1:
                candidate_block_indices.extend(e.block_index for e in group_entries)
    candidate_block_indices.sort()

    signature_by_block: dict[int, Optional[str]] = {
        block_index: _chemistry_signature(path, block_index)
        for block_index in candidate_block_indices
    }

    by_identity: dict[str, list[_GlideEntry]] = {}
    for title, atom_count_groups in atom_count_groups_by_title.items():
        signature_groups: list[tuple[tuple[int, Optional[str]], list[_GlideEntry]]] = []
        for atom_count, group_entries in atom_count_groups:
            if len(group_entries) == 1:
                signature_groups.append(((atom_count, None), group_entries))
                continue

            for entry in group_entries:
                signature = signature_by_block[entry.block_index]
                #
                # `None` (signature computation failed) is deliberately
                # never matched against ANY existing sub-group,
                # including another `None` -- each becomes its own
                # unique group via the entry's own block_index, so two
                # DIFFERENT unverifiable entries are never silently
                # assumed identical.
                #
                key = (atom_count, signature) if signature is not None else (atom_count, f"__unverified_block_{entry.block_index}")
                matched = next((g for g in signature_groups if g[0] == key), None)
                if matched is None:
                    signature_groups.append((key, [entry]))
                else:
                    matched[1].append(entry)
        for variant_number, (_key, variant_entries) in enumerate(signature_groups, start=1):
            identity = title if variant_number == 1 else f"{title}{_GLIDE_VARIANT_SUFFIX.format(n=variant_number)}"
            by_identity[identity] = variant_entries

    identity_by_first_block = {
        variant_entries[0].block_index: identity
        for identity, variant_entries in by_identity.items()
    }

    index = _ContainerIndex(by_identity=by_identity, identity_by_first_block=identity_by_first_block)
    _INDEX_CACHE[path] = index
    return index


def discover_glide_entries(path: Path) -> list[DockingUnit]:
    """
    One `DockingUnit` per resolved compound identity (see module
    docstring for the `(title, atom_count, chemistry_signature)`
    grouping/suffix rule) -- NEVER one per raw block, matching every
    other engine's "discover() returns one unit per compound" contract.
    `entry_index` is the block index of that identity's FIRST
    occurrence in file order.
    """

    units: list[DockingUnit] = []
    for container_path in discover_glide_files(path):
        index = _build_container_index(container_path)
        for identity, variant_entries in index.by_identity.items():
            units.append(DockingUnit(path=container_path, entry_index=variant_entries[0].block_index))
    return sorted(units, key=lambda u: (str(u.path), u.entry_index))


def identify_glide_entry(unit: DockingUnit) -> str:
    index = _build_container_index(unit.path)
    identity = index.identity_by_first_block.get(unit.entry_index)
    if identity is None:
        raise DockingScoreError(
            f"'{unit.path}': no ligand entry found at block index {unit.entry_index}."
        )
    return identity


def scan_glide_scores(
    units: list[DockingUnit],
) -> tuple[list[DockingScoreRecord], list[ScoreScanFailure]]:
    """
    Emits ONE record per (identity, occurrence) pair -- "occurrence"
    being the Nth entry sharing that identity in file order, addressed
    as `pose` exactly like every other engine's multi-pose file.
    """

    records: list[DockingScoreRecord] = []
    failures: list[ScoreScanFailure] = []

    for unit in units:
        try:
            index = _build_container_index(unit.path)
            identity = index.identity_by_first_block[unit.entry_index]
            occurrences = index.by_identity[identity]
        except Exception as exc:
            failures.append(ScoreScanFailure(docking_file=unit.path, message=str(exc)))
            logger.warning("Glide score scan failed for '%s' entry %s: %s", unit.path, unit.entry_index, exc)
            continue

        for pose_number, entry in enumerate(occurrences, start=1):
            records.append(DockingScoreRecord(
                identifier=identity,
                docking_file=unit.path,
                pose=pose_number,
                score=entry.score,
                score_source=SCORE_SOURCE_GLIDE_MAEGZ,
                container_entry=entry.block_index,
            ))

    return records, failures


@dataclass
class _ResumableSupplier:
    """
    One live, forward-only iterator over a container, remembering the
    block index its NEXT `next()` call will yield. Real benchmark on a
    50,000-real-block slice found `parse_glide_pose` reopening the
    container from scratch on every call costs ~28ms for an early
    block but ~5.5s for a late one (linear in block position) -- for a
    real batch/interactions run over a whole container, calls arrive
    in the SAME ascending file order `discover()` itself already
    returns (see `discover_glide_entries`), so resuming a single
    shared iterator turns what would otherwise be an O(N^2) full-run
    cost (a fresh O(N) rescan per one of N compounds) into a single
    O(N) pass -- the difference between a real full-file run finishing
    in minutes vs. being practically infeasible.

    Falls back to restarting from block 0 whenever the requested block
    is BEHIND the iterator's current position (a real, correctness-
    preserving path for out-of-order/random access -- just not the
    fast one) -- never wrong, only sometimes slower.
    """

    iterator: Any
    next_block_index: int
    handle: Any = None

    def close(self) -> None:
        if self.handle is not None:
            try:
                self.handle.close()
            except Exception:
                pass
            self.handle = None


#
# Process-local, per-container-path cache -- mirrors `_INDEX_CACHE`'s
# lifetime (lives for the process, never explicitly evicted; a real
# Dock2MD invocation is one bounded run against one or a few container
# files, not a long-lived server holding many open containers).
#
_SUPPLIER_CACHE: dict[Path, _ResumableSupplier] = {}


def _get_mol_at_block(path: Path, target_block_index: int):
    state = _SUPPLIER_CACHE.get(path)

    if state is None or target_block_index < state.next_block_index:
        if state is not None:
            state.close()
        supplier, handle = _open_supplier_with_handle(path, sanitize=False)
        state = _ResumableSupplier(iterator=iter(supplier), next_block_index=0, handle=handle)
        _SUPPLIER_CACHE[path] = state

    mol = None
    while state.next_block_index <= target_block_index:
        try:
            candidate = next(state.iterator)
        except StopIteration:
            break
        except (gzip.BadGzipFile, EOFError, OSError, RuntimeError, ValueError) as exc:
            evicted = _SUPPLIER_CACHE.pop(path, None)
            if evicted is not None:
                evicted.close()
            raise FileParsingError(
                f"Unable to read Glide file '{path}' at block {state.next_block_index}: {exc}",
                fix_suggestion="Verify the .mae/.maegz archive is complete and not corrupted.",
            ) from exc
        if state.next_block_index == target_block_index:
            mol = candidate
        state.next_block_index += 1

    return mol


def parse_glide_pose(unit: DockingUnit, pose_number: int) -> DockingPose:
    """
    Full atom/chemistry extraction for exactly ONE requested
    (identity, pose) pair. Requires one bounded forward scan of the
    container up to the target block (gzip streams have no cheap
    random-access seek) -- unsanitized while skipping, so discarded
    blocks cost only iteration, never full valence/aromaticity
    perception; the ONE target block is then explicitly sanitized on
    its own, isolating a real per-entry chemistry failure (confirmed
    to occur elsewhere in the real full file) to just this one pose.
    See `_get_mol_at_block`/`_ResumableSupplier` for why this scan is
    resumed across calls rather than always restarting from block 0.
    """

    from rdkit import Chem

    index = _build_container_index(unit.path)
    identity = index.identity_by_first_block.get(unit.entry_index)
    if identity is None:
        raise FileParsingError(f"'{unit.path}': no ligand entry found at block index {unit.entry_index}.")

    occurrences = index.by_identity[identity]
    if pose_number < 1 or pose_number > len(occurrences):
        raise FileParsingError(
            f"Pose {pose_number} not found for '{identity}' in '{unit.path}' "
            f"({len(occurrences)} occurrence(s) available)."
        )

    target = occurrences[pose_number - 1]
    mol = _get_mol_at_block(unit.path, target.block_index)

    if mol is None:
        raise FileParsingError(
            f"'{unit.path}': block {target.block_index} (pose {pose_number} of "
            f"'{identity}') could not be re-read."
        )

    try:
        Chem.SanitizeMol(mol)
    except Exception as exc:
        raise FileParsingError(
            f"'{unit.path}' block {target.block_index} ('{identity}' pose "
            f"{pose_number}): RDKit failed to sanitize real Glide ligand "
            f"chemistry -- {exc}"
        ) from exc

    if mol.GetNumConformers() == 0:
        raise FileParsingError(
            f"'{unit.path}' block {target.block_index} ('{identity}' pose "
            f"{pose_number}): no 3D conformer."
        )

    atoms = RDKitTopologyExtractor.extract_atoms(mol)
    bonds = RDKitTopologyExtractor.extract_bonds(mol)

    chemistry = Ligand(
        filename=unit.path.name,
        name=f"{identity}_pose{pose_number}",
        rdkit_mol=mol,
        atoms=atoms,
        bonds=bonds,
        formal_charge=Chem.GetFormalCharge(mol),
        heavy_atom_count=mol.GetNumHeavyAtoms(),
        total_atom_count=mol.GetNumAtoms(),
    )

    return DockingPose(
        pose_number=pose_number, atoms=atoms, score=target.score,
        filename=unit.path.name, chemistry=chemistry,
    )
