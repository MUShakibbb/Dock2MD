"""
parser.py

Input parsing framework for Dock2MD.

Responsibilities
----------------
* Protein parsing
* Ligand parsing
* Docking pose parsing
* Pose selection
* Identifier resolution (Scoring-based)
* Batch matching
* Automatic mode detection

Author
------
Md Misbah Uddin Shakib
"""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional, Iterator

from .constants import (
    AUTODOCK_ELEMENTS, COFACTORS, METALS, PDB_EXTENSION, PDBQT_EXTENSION,
    MOL2_EXTENSION, SD_EXTENSION, SDF_EXTENSION, STANDARD_RESIDUES, WATER_RESIDUES,
)
from .exceptions import (
    AmbiguousLigandMatchError, Dock2MDError, DuplicateCompoundIdentityError,
    FileMissingError, FileParsingError, PDBQTParseError, ProteinReadError,
    UnsupportedFileFormatError,
)
from .models import DockingPose, DockingScore, DockingUnit, Ligand, Protein, Atom, ScoreDirection
from .rdkit_utils import RDKitTopologyExtractor
from .utils import BuildMode

logger = logging.getLogger(__name__)


# DD-184: Meeko's flexible-macrocycle preparation breaks one ring C-C bond
# and represents it with two atom-type tokens that are NOT plain 1-2-letter
# AutoDock types: `CG<n>` (the real, retained ring-closure carbon) and
# `G<n>` (a virtual glue pseudo-atom placed at the *other* real endpoint's
# coordinates, purely to preserve local geometry for scoring -- not a real
# ligand atom). Verified against the real corpus: this vocabulary is
# exactly {CG0, CG1, G0, G1}, consistent with Meeko only ever breaking a
# C-C bond, so `CG<n>` resolves to carbon unambiguously.
_MACROCYCLE_CLOSURE_CARBON_RE = re.compile(r"^CG\d+$")
_MACROCYCLE_GLUE_RE = re.compile(r"^G\d+$")


def _is_macrocycle_glue_atom_type(token: str) -> bool:
    """
    True for a Meeko flexible-macrocycle glue pseudo-atom type (`G<n>`).

    Not a real ligand atom -- callers must exclude it entirely (not count
    it as heavy, not offer it to `AtomMapper`), rather than merely assign
    it a placeholder element.
    """

    return bool(_MACROCYCLE_GLUE_RE.match(token.strip().upper()))


def _resolve_autodock_element(raw: str) -> str:
    """
    Translate a PDBQT atom-type token into a real element symbol.

    The column PDBQT shares with the standard PDB element field
    actually holds the AutoDock *atom type* (e.g. 'A' for an aromatic
    carbon, 'OA' for an oxygen H-bond acceptor, 'HD' for a polar
    hydrogen) rather than a plain periodic-table symbol. Feeding that
    token straight into `Atom.element` -- as if it already were the
    element -- produces atoms RDKit doesn't recognize ('A' is not an
    element) and can silently make same-element atoms look different
    (e.g. an aromatic ring carbon typed 'A' vs. a plain 'C'). Anything
    not in the table (metals, uncommon types) is assumed to already
    be a plain element symbol.

    `CG<n>` (Meeko's macrocycle ring-closure carbon, DD-184) resolves to
    carbon explicitly, ahead of the table lookup -- see
    `_MACROCYCLE_CLOSURE_CARBON_RE`'s docstring above for why this is
    unambiguous. Callers must exclude `G<n>` glue pseudo-atoms via
    `_is_macrocycle_glue_atom_type` before ever reaching this function;
    it does not handle that case.
    """

    token = raw.strip()

    if _MACROCYCLE_CLOSURE_CARBON_RE.match(token.upper()):
        return "C"

    return AUTODOCK_ELEMENTS.get(token.upper(), token)


def _extract_pdbqt_atom_type(line: str) -> str:
    """
    Extract the AutoDock atom-type token from one PDBQT ATOM/HETATM
    line -- the one place this happens, reused by every PDBQT atom
    parser (`ProteinParser._parse_pdbqt`, `LigandParser
    ._parse_pdbqt_reference`, `DockingPoseParser._parse_pose`).

    A fixed column slice (`line[76:78]`) is NOT reliable: AutoDock's
    partial-charge field is written with a plain '%.3f'-style format,
    so a negative charge (e.g. '-0.084', 6 characters) is one
    character WIDER than a positive one (e.g. '0.160', 5 characters)
    with no compensating padding in real files -- shifting every
    column after it one place to the left. That silently truncated a
    genuine two-letter ELEMENT symbol to its first letter (e.g. 'Cl'
    -> 'C', turning a chlorine atom into carbon in a real benchmark
    compound; 'Br'/'Na'/'Mg'/'Ca'/'Fe'/'Zn'/'Mn' are at the same
    structural risk). It was invisible for AutoDock's two-letter
    H-bond-role SUFFIX codes ('OA', 'NA', 'SA', 'HD', 'HS') only by
    coincidence -- their first character already is the correct
    element, so truncating the second character never changed the
    result for those.

    Robust instead of column-positional: the type token is always the
    LAST whitespace-separated token on a well-formed line (nothing
    follows it), regardless of how wide the preceding charge field
    rendered. A "last token" that isn't 1-2 alphabetic characters is
    not a plausible AutoDock type at all (e.g. the type column is
    genuinely absent) -- "" is returned so callers fall back to their
    existing name-based inference instead of misreading an unrelated
    field.

    DD-184: `CG<n>`/`G<n>` (Meeko macrocycle ring-closure/glue tokens)
    are explicitly whitelisted on top of the 1-2-alpha rule above -- NOT
    a relaxation of it. Every other multi-character or digit-bearing
    "last token" still returns "" exactly as before; only these two
    known, verified patterns are recognized.
    """

    tokens = line.split()
    if not tokens:
        return ""

    candidate = tokens[-1]
    if 1 <= len(candidate) <= 2 and candidate.isalpha():
        return candidate

    upper = candidate.upper()
    if _MACROCYCLE_CLOSURE_CARBON_RE.match(upper) or _MACROCYCLE_GLUE_RE.match(upper):
        return candidate

    return ""


# ==========================================================
# Input Resolver
# ==========================================================


class InputResolver:
    """
    Centralized logic for mode detection.

    AUTO infers the mode from whether a ligand was provided (the
    previous, and still the default, behavior). MD and VISUALIZATION
    let a caller force one or the other explicitly -- previously
    BuildConfig.mode was validated but silently ignored everywhere
    downstream; this is what actually makes it do something.
    """

    @staticmethod
    def resolve(
        ligand: Optional[Ligand],
        mode: BuildMode = BuildMode.AUTO,
    ) -> bool:
        """Returns True if visualization mode should be used."""

        if mode == BuildMode.MD:

            if ligand is None:
                raise FileParsingError(
                    "BuildMode.MD was requested, but no authoritative "
                    "ligand is available for this compound."
                )

            return False

        if mode == BuildMode.VISUALIZATION:

            return True

        # AUTO
        return ligand is None

    @staticmethod
    def visualization_mode(ligand: Optional[Ligand]) -> bool:
        return ligand is None

    @staticmethod
    def md_mode(ligand: Optional[Ligand]) -> bool:
        return ligand is not None


# ==========================================================
# Identifier Resolver
# ==========================================================


class IdentifierResolver:
    """
    Intelligently resolves identifiers using a scoring algorithm.

    Database-prefixed identifiers (CHEMBL, ZINC) are matched and
    returned FIRST, with their prefix intact. This is not optional:
    stripping the prefix collapses distinct compounds onto the same
    identifier. 'CHEMBL20456_best.pdbqt' and a plain '20456_out.pdbqt'
    are unrelated molecules and must never resolve to the same key,
    or a batch run can silently graft one compound's chemistry onto
    another compound's docking pose.

    CID (PubChem) is the one exception: PubChem CIDs are commonly
    used interchangeably with bare numeric filenames in practice, so
    'CID998.sdf' and '998.sdf' are intentionally treated as the same
    identifier.
    """

    NUMERIC_SCORE = 100
    UNKNOWN_SCORE = 40
    PREFIX_SCORES = {"cid": 80, "compound": 70, "lig": 60}
    IGNORE = {"out", "dock", "docking", "pose", "model", "conf", "result", "best"}

    # Highest-priority, namespace-preserving identifiers.
    _DATABASE_PREFIX = re.compile(r"(CHEMBL\d+|ZINC\d+|CID\d+)", re.IGNORECASE)

    @classmethod
    def resolve(cls, filename: str | Path) -> str:
        stem = Path(filename).stem

        #
        # CHEMBL / ZINC / CID take priority over generic token scoring.
        # CHEMBL and ZINC keep their prefix; CID does not.
        #
        match = cls._DATABASE_PREFIX.search(stem)

        if match:

            value = match.group(1).upper()

            if value.startswith("CID"):

                return value[3:]

            return value

        #
        # Generic fallback: token-based numeric scoring, with a
        # meaningful-token fallback for non-numeric compound names.
        #

        stem = stem.lower()

        tokens = re.split(r"[^a-zA-Z0-9]+", stem)

        candidates = []
        meaningful_tokens = []

        for i, token in enumerate(tokens):

            if not token:
                continue

            #
            # A noise word directly, e.g. bare "pose" or "out" with no
            # digit attached -- never contributes to the identifier.
            #
            if token in cls.IGNORE:
                continue

            match = re.match(r"^([a-z]+)(\d+)$", token)

            if match:

                prefix, number = match.groups()

                if prefix in cls.IGNORE:
                    #
                    # e.g. "pose1", "model2" -- this is positional or
                    # technical noise, not part of the compound's
                    # identity, even though it ends in a digit. Taking
                    # its trailing number as the identifier is exactly
                    # what caused 'aspirin_pose1.pdbqt' to resolve to
                    # the bare digit '1' instead of 'aspirin' -- a
                    # digit that plenty of unrelated files could also
                    # produce.
                    #
                    continue

                score = cls.PREFIX_SCORES.get(prefix, cls.UNKNOWN_SCORE)
                candidates.append((number, score + (10 - i)))
                meaningful_tokens.append(token)
                continue

            if token.isdigit():
                candidates.append((token, cls.NUMERIC_SCORE + (10 - i)))
                meaningful_tokens.append(token)
                continue

            # Plain alphabetic token, not noise: e.g. "aspirin",
            # "compound" -- keep as a fallback identity component even
            # though it isn't itself a numeric candidate.
            meaningful_tokens.append(token)

        if candidates:
            candidates.sort(key=lambda x: x[1], reverse=True)
            return candidates[0][0]

        if meaningful_tokens:
            #
            # No numeric identifier anywhere -- this is the common
            # case for chemical-name-based filenames (e.g. "aspirin",
            # "caffeine"). Join the non-noise tokens so that
            # 'aspirin.sdf' and 'aspirin_pose1.pdbqt' resolve to the
            # same identifier, instead of returning the raw stem
            # (which would keep the noise suffix and never match).
            #
            return "_".join(meaningful_tokens)

        logger.debug("No identifier extracted from '%s'; using stem.", stem)
        return stem


# ==========================================================
# Dataset-Native Compound Identity
# ==========================================================
#
# Deliberately separate from IdentifierResolver.resolve() above, which
# is PubChem-CID-oriented (numeric-token scoring, used by
# resolve_identifier_as_cid()/--identifier-source pubchem/--fetch-pubchem
# -- all unchanged). CompoundIdentity is Dock2MD's dataset-native
# compound identifier: any string, never coerced to int, never
# required to be numeric or CID-shaped, never sent to PubChem. A
# compound identifier is not inherently a PubChem CID -- CID
# resolution is a separate, optional, explicit-opt-in mechanism (see
# resolve_identifier_as_cid/extract_explicit_cid in interactions_engine.py).
#
# The CHEMBL/ZINC/CID prefix check is reused (not duplicated) from
# IdentifierResolver, so an existing CID/CHEMBL/ZINC-style dataset
# (e.g. 'cid3152_docking.pdbqt') resolves identically to how it always
# has -- this checkpoint is additive for dataset-native names that
# don't match that pattern, not a replacement for it.


# Anchored, single-source-of-truth docking-output suffix set: stripped
# only from the END of a docking-output filename's stem, never from
# the middle or start, and never applied to reference-ligand
# filenames at all (see CompoundIdentity.from_reference_filename).
DOCKING_OUTPUT_SUFFIXES: tuple[str, ...] = (
    "_out",
    "_docked",
    "_dock",
    "_vina",
)


class CompoundIdentity:
    """
    Centralized filename -> dataset-native compound-identity
    normalization. One source of truth, used by DirectoryMatcher,
    InteractionsEngine, docking_scores.py, and parser.py's batch/build
    orchestration alike -- never duplicated ad hoc at any call site.
    """

    @staticmethod
    def _database_prefix_identity(stem: str) -> Optional[str]:
        """
        Reuses IdentifierResolver's own CHEMBL/ZINC/CID detection
        exactly (never reimplemented) -- this is what keeps existing
        CID/CHEMBL/ZINC-style filenames resolving identically to
        their current, already-tested behavior.
        """

        match = IdentifierResolver._DATABASE_PREFIX.search(stem)

        if match is None:
            return None

        value = match.group(1).upper()

        if value.startswith("CID"):
            return value[3:]

        return value

    @classmethod
    def from_docking_filename(cls, filename: str | Path) -> str:
        """
        Docking-output filename -> compound identity.

        1. CHEMBL/ZINC/CID prefix, if present, wins (unchanged from
           today's behavior) -- e.g. 'cid3152_docking.pdbqt' -> '3152'.
        2. Otherwise, strip exactly one recognized, anchored
           docking-output suffix from the end of the stem, if present
           -- e.g. 'rank_1_Mol_0_out.pdbqt' -> 'rank_1_Mol_0'.
        3. Otherwise, the full stem is the identity, unchanged --
           an unrecognized suffix is never silently discarded.

        Case is preserved throughout -- never silently lowercased.
        """

        stem = Path(filename).stem

        prefix_identity = cls._database_prefix_identity(stem)

        if prefix_identity is not None:
            return prefix_identity

        for suffix in DOCKING_OUTPUT_SUFFIXES:
            if stem.endswith(suffix) and len(stem) > len(suffix):
                return stem[: -len(suffix)]

        return stem

    @classmethod
    def from_reference_filename(cls, filename: str | Path) -> str:
        """
        Reference-ligand filename -> compound identity.

        1. CHEMBL/ZINC/CID prefix, if present, wins (same reuse as
           the docking-output side, so a CID/CHEMBL/ZINC-style
           reference file matches its CID/CHEMBL/ZINC-style docking
           counterpart under the identical rule).
        2. Otherwise, the COMPLETE stem is the identity -- reference-
           ligand filenames are never docking-output-suffix-stripped,
           even if they happen to contain similar-looking text (e.g.
           a reference literally named 'ligand_dock.pdbqt' keeps
           'ligand_dock' whole; only a *docking-output* filename ever
           has a trailing suffix stripped).
        """

        stem = Path(filename).stem

        prefix_identity = cls._database_prefix_identity(stem)

        if prefix_identity is not None:
            return prefix_identity

        return stem


def _identify_unit_by_filename(unit: DockingUnit) -> str:
    """`identify` default for `check_no_duplicate_docking_identities` -- the
    filename-only Vina/PDBQT convention, unwrapped to operate on the unit's
    underlying `path` (see `DockingUnit`)."""

    return CompoundIdentity.from_docking_filename(unit.path)


def check_no_duplicate_docking_identities(
    docking_units: list[Path | DockingUnit], identify=_identify_unit_by_filename,
    allow_shared_identity: bool = False,
) -> None:
    """
    Raises `DuplicateCompoundIdentityError` if two or more DISTINCT
    docking units normalize to the same compound identity -- e.g.
    'rank_1_Mol_0_out.pdbqt' and 'rank_1_Mol_0_docked.pdbqt' both
    resolving to 'rank_1_Mol_0'.

    Multiple poses inside one SINGLE file/entry sharing an identity is
    not a duplicate (that is the normal, expected multi-pose case) --
    this only ever compares distinct units (by `(path, entry_index)`).

    `identify` defaults to the filename-only Vina/PDBQT convention for
    backward compatibility; callers using a different engine adapter
    (e.g. rDock/rxDock, whose identity is embedded in the file, not
    the filename) pass that adapter's own `identify` instead. Elements
    of `docking_units` may be bare `Path`s (normalized to `DockingUnit`
    with `entry_index=None`) or already-built `DockingUnit`s.

    `allow_shared_identity` must be `True` only for an adapter whose
    real output shape is many-distinct-files-per-compound (currently
    only GOLD, `identity_shared_across_units` -- see DD-096 and
    `DockingEngineAdapter`'s own docstring): there, many distinct units
    sharing one identity is the expected multi-pose case, mirroring
    "multiple poses inside one file" for every other engine, not a
    real naming collision -- this function becomes a no-op in that
    case rather than raising on the engine's own designed shape.
    """

    if allow_shared_identity:
        return

    units_by_identity: dict[str, list[DockingUnit]] = {}

    for raw in docking_units:
        unit = raw if isinstance(raw, DockingUnit) else DockingUnit(path=raw)
        identity = identify(unit)
        units_by_identity.setdefault(identity, []).append(unit)

    for identity, units in units_by_identity.items():
        distinct_units = sorted(set(units), key=lambda u: (str(u.path), u.entry_index if u.entry_index is not None else -1))
        if len(distinct_units) > 1:
            raise DuplicateCompoundIdentityError(
                f"Compound identity '{identity}' is produced by more "
                f"than one docking unit: {[u.path.name for u in distinct_units]}. "
                "Rename the files so each docking-output compound has a "
                "unique dataset-native identity."
            )


# ==========================================================
# Directory Matcher (Ranked)
# ==========================================================


class DirectoryMatcher:
    def __init__(
        self,
        ligand_directory: Path,
        *,
        extensions: tuple[str, ...] = (MOL2_EXTENSION, SDF_EXTENSION, PDBQT_EXTENSION),
    ):
        #
        # DD-185: `extensions` defaults to the historical, unchanged
        # tuple -- every existing caller (`--ligand-dir`) is
        # unaffected. It exists so the co-located-companion resolution
        # tier (`InteractionsEngine._colocated_matcher_for`) can scope
        # itself to `.sdf`/`.mol2` chemistry-companion files only,
        # excluding `.pdbqt` -- a docking file's own directory
        # routinely also contains its prepared-input `.pdbqt` sibling
        # (see DD-185's Defect 1) and the docking file itself, both of
        # which would otherwise index as spurious reference-ligand
        # candidates and raise `AmbiguousLigandMatchError` for a
        # compound that has a perfectly good `.sdf` companion sitting
        # right there.
        #
        self.directory = Path(ligand_directory)
        self._extensions = extensions
        self._index = self._build_index()

    def _build_index(self):
        if not self.directory.exists() or not self.directory.is_dir(): return {}
        index = {}
        for file in self.directory.rglob("*"):
            if file.suffix.lower() in self._extensions:
                ident = CompoundIdentity.from_reference_filename(file)
                index.setdefault(ident, []).append(file)
        return index

    def find(self, docking_file: Path, *, identity: Optional[str] = None) -> Optional[Path]:
        """
        `identity`, if given, is used verbatim instead of re-deriving
        one from `docking_file`'s name -- lets a caller that already
        has the ACTUAL adapter-computed identity (e.g. rDock/rxDock's
        content-embedded identity, or a future container-backed
        engine's per-entry identity, neither of which is necessarily
        derivable from the physical file's name alone) pass it in
        directly, instead of this method silently re-deriving a
        possibly-different, filename-only identity. Defaults to the
        previous filename-only behavior for full backward
        compatibility with every existing caller.
        """

        docking_id = identity if identity is not None else CompoundIdentity.from_docking_filename(docking_file)
        matches = self._index.get(docking_id, [])
        if not matches: return None

        exact_stem_matches = [
            p for p in matches if p.stem.lower() == docking_file.stem.lower()
        ]

        if len(exact_stem_matches) == 1:
            return exact_stem_matches[0]

        if len(matches) > 1:
            candidates = sorted(p.name for p in matches)
            raise AmbiguousLigandMatchError(
                f"Docking file '{docking_file.name}' (compound identity "
                f"'{docking_id}') matches more than one reference-ligand "
                f"file in '{self.directory}': {candidates}. No implicit "
                "format priority is applied -- name the intended file "
                "unambiguously, or remove the extra candidate(s)."
            )

        return matches[0]


class ColocatedLigandResolver:
    """
    DD-185 / DD-263: the one co-located reference-ligand lookup, shared
    by `interactions`/`screen` (InteractionsEngine) and `build`/`batch`
    (BuildEngine / BatchLoader). Finds a compound's chemistry companion
    sitting beside its docking file, or in the `ligands/` folder next to the
    `poses/` folder (DD-297) -- the shape `dock2md run` and `dock` write -- with no `--ligand`/`--ligand-dir` at all.

    Scoped to the docking file's own directory, one `DirectoryMatcher`
    per (directory, extension), memoized. Never indexes `.pdbqt`: the
    prepared-input sibling and the docking file itself would otherwise
    become spurious candidates (see `DirectoryMatcher.__init__`), and
    PDBQT is never trusted as chemistry. `dock` writes only the SDF, so
    its output resolves unambiguously; a same-identity SDF *and* MOL2 is
    ambiguous (DD-185), exactly as before this helper existed.

    Ambiguity inside one format is NOT a hard failure here, unlike the
    explicit `--ligand-dir` tier: this tier runs automatically, with no
    user decision behind it, so an ambiguous match means "no confident
    match" (None) and the caller falls through to its next tier.
    """

    def __init__(self):
        self._matchers: dict[Path, DirectoryMatcher] = {}

    def _matcher_for(self, directory: Path) -> DirectoryMatcher:
        resolved = directory.resolve()
        matcher = self._matchers.get(resolved)
        if matcher is None:
            matcher = DirectoryMatcher(resolved, extensions=(MOL2_EXTENSION, SDF_EXTENSION))
            self._matchers[resolved] = matcher
        return matcher

    @staticmethod
    def _search_directories(docking_file: Path) -> list[Path]:
        """
        The pose's own directory first -- recursive, so it covers a sibling
        `<id>.sdf` (DD-185), a pre-DD-297 `chemistry/` sub-folder and a
        hand-made folder -- then the `ligands/` folder that sits NEXT TO the
        poses folder (DD-297: `<out>/poses/<id>_out.pdbqt` and
        `<out>/ligands/<id>.sdf`; one level further up when the poses are
        sharded, `<out>/poses/NNNN/`).
        """

        parent = docking_file.parent
        directories = [parent]
        base = parent.parent if re.fullmatch(r"\d{4}", parent.name) else parent
        sibling = base.parent / "ligands"
        if sibling != parent and sibling.is_dir():
            directories.append(sibling)
        return directories

    def find(self, docking_file: Path, *, identity: Optional[str] = None) -> Optional[Path]:
        for directory in self._search_directories(docking_file):
            try:
                found = self._matcher_for(directory).find(docking_file, identity=identity)
            except AmbiguousLigandMatchError:
                return None
            if found is not None:
                return found
        return None


# ==========================================================
# Pose Selector
# ==========================================================


def parse_pose_token(token: str) -> tuple[int, int]:
    """
    Parse one comma-separated pose-expression token into (start, end)
    -- a bare 'N' becomes (N, N), 'N-M' becomes (N, M). Raises
    `ValueError` for anything else (a non-integer token, or more than
    one '-'), exactly as this logic already did inline before being
    extracted here -- behavior-preserving, not a rewrite.

    Shared, purely mechanical piece: `PoseSelector.parse` below (the
    lenient policy every existing `--pose` CLI flag already uses,
    unchanged) and the strict existing-docking-analysis YAML pose
    validator (DD-053, `analysis_workflow_config.py`) both call this
    same function, then each apply their OWN validation policy on top
    of it (lenient filter-and-continue vs. strict reject-on-first-
    violation) -- avoids two independent, potentially-diverging
    implementations of "how do I read one pose/range token" existing
    side by side.
    """

    if "-" in token:
        start, end = map(int, token.split("-"))
        return start, end
    value = int(token)
    return value, value


class PoseSelector:
    @staticmethod
    def parse(expression: str | None, maximum_pose: int) -> list[int]:
        if not expression: return [1]
        try:
            if expression.lower() == "all": return list(range(1, maximum_pose + 1))
            poses = set()
            for part in expression.split(","):
                start, end = parse_pose_token(part)
                if start > end:
                    raise FileParsingError(
                        f"Invalid pose range '{part}': start ({start}) "
                        f"is greater than end ({end})."
                    )
                poses.update(range(start, end + 1))
        except ValueError:
            raise FileParsingError(f"Invalid pose expression: '{expression}'")

        selected = sorted(p for p in poses if 1 <= p <= maximum_pose)

        if not selected:
            raise FileParsingError(
                f"Pose expression '{expression}' selected no poses "
                f"(valid range is 1-{maximum_pose})."
            )

        return selected


def parse_pose_expression(expression: Any) -> tuple[int, ...]:
    """
    Strict pose-selection syntax (DD-053): the same grammar
    `PoseSelector.parse` accepts (comma-separated tokens, each a single
    positive integer or a `start-end` range -- 'N', 'N-M') via the same
    shared `parse_pose_token`, held to a STRICTER policy than
    `PoseSelector`'s deliberately lenient one:

        1             -> (1,)
        1-3           -> (1, 2, 3)
        1,2,4         -> (1, 2, 4)
        1-3,7         -> (1, 2, 3, 7)
        1-3,5,8-10    -> (1, 2, 3, 5, 8, 9, 10)

    Rejects rather than silently drops or dedupes: invalid characters,
    a descending range (start > end), a duplicate pose number appearing
    more than once -- whether from a repeated literal, or from two
    ranges that overlap (e.g. '1-5,3-7': 3, 4, and 5 appear in both) --
    and zero/negative pose indices (poses are 1-based). A leading-minus
    token (e.g. '-2') has no valid grammar in this syntax at all -- there
    is no negative-number form -- so it is rejected by the generic
    invalid-token path; a literal `0` (or a range containing it) gets
    its own specific "1-based" message, since `0` otherwise parses as a
    syntactically valid, merely out-of-domain integer.

    Only syntax/structure is checked here -- NOT whether a pose number
    is within some real docking file's actual pose count, which isn't
    knowable from the expression alone (unchanged: still enforced,
    separately, wherever `PoseSelector.parse` itself runs against a
    real file).

    Raises a plain `ValueError`, not a Dock2MD-specific exception --
    same convention as `utils._validate_score_selection_options`: a
    caller-agnostic, dependency-light validator that any YAML/config
    loader can call and wrap into its OWN exception type with its own
    path prefix at its own boundary (see `analysis_workflow_config.py`,
    the first such caller). Kept here, next to `PoseSelector`, rather
    than inside any one config loader -- pose-expression syntax is a
    general parsing concern, not specific to any single command's
    workflow YAML, and every future consumer should share this one
    implementation rather than re-deriving it.
    """

    if isinstance(expression, bool) or not isinstance(expression, (str, int)):
        raise ValueError(
            f"must be a string (e.g. '1-3,7') or a plain integer, got "
            f"{expression!r} ({type(expression).__name__})."
        )

    text = str(expression).strip()
    if not text:
        raise ValueError("must not be empty.")

    poses: list[int] = []
    seen: set[int] = set()

    for raw_token in text.split(","):
        token = raw_token.strip()
        if not token:
            raise ValueError(f"empty entry between commas in '{text}'.")

        try:
            start, end = parse_pose_token(token)
        except ValueError:
            raise ValueError(
                f"invalid pose token '{token}' in '{text}' -- expected a "
                "positive integer (e.g. '3') or a range (e.g. '1-3')."
            )

        if start <= 0 or end <= 0:
            raise ValueError(
                f"pose indices are 1-based -- '{token}' in '{text}' is "
                "not a positive integer."
            )
        if start > end:
            raise ValueError(
                f"descending range '{token}' in '{text}' -- start "
                f"({start}) is greater than end ({end})."
            )

        for p in range(start, end + 1):
            if p in seen:
                raise ValueError(
                    f"duplicate pose {p} (from '{token}') in '{text}' -- "
                    "each pose number may appear at most once, whether "
                    "repeated directly or produced by an overlapping range."
                )
            seen.add(p)
            poses.append(p)

    return tuple(poses)


# ==========================================================
# Parsers
# ==========================================================


class BaseParser:
    SUPPORTED_EXTENSIONS: tuple[str, ...] = ()
    def validate(self, file: Path) -> Path:
        if not file.exists(): raise FileMissingError(f"File not found: {file}")
        if not file.is_file(): raise FileParsingError(f"Not a file: {file}")
        if file.suffix.lower() not in self.SUPPORTED_EXTENSIONS:
            raise UnsupportedFileFormatError(f"Unsupported format: {file.suffix}")
        return file


class ProteinParser(BaseParser):
    SUPPORTED_EXTENSIONS = (PDB_EXTENSION, PDBQT_EXTENSION)

    def __init__(self, include_hetatm: bool = True):
        self.include_hetatm = include_hetatm

    def parse(self, file: Path) -> Protein:
        file = self.validate(file)
        logger.info("Reading receptor: %s", file)
        try:
            return self._parse_pdb(file) if file.suffix.lower() == PDB_EXTENSION else self._parse_pdbqt(file)
        except Exception as exc:
            raise FileParsingError(f"Unable to parse receptor '{file}'.") from exc

    def _parse_pdb(self, file: Path) -> Protein:
        atoms, pdb_lines, chain_ids = [], [], set()
        has_hetero = has_metals = has_cofactors = False
        METALS = {"ZN", "MG", "MN", "FE", "CA", "CU", "CO", "NI", "NA", "K", "CL", "CD", "HG"}
        COFACTORS = {"NAD", "NDP", "NAP", "FAD", "FMN", "HEM", "HEME", "SAM", "SAH", "ATP", "ADP", "AMP", "GDP", "GTP", "COA"}
        MODIFIED_POLYMER_HETATMS = {
            "MSE", "SEP", "TPO", "PTR", "CSO", "CSD", "CME", "CSS",
            "KCX", "MLY", "M3L", "HYP", "LLP", "PCA",
        }
        skipped_modified_residues: list[str] = []
        skipped_modified_seen: set[tuple[str, str, str]] = set()

        model_count = 0
        with file.open("r", encoding="utf-8-sig") as handle:
            for line in handle:
                record = line[:6].strip()
                if record == "MODEL":
                    model_count += 1
                    if model_count > 1:
                        raise ProteinReadError(
                            f"Receptor '{file.name}' contains multiple MODEL records "
                            "(NMR/ensemble PDB); split or extract a single model before running Dock2MD."
                        )
                    continue
                if record not in ("ATOM", "HETATM", "TER"): continue

                skip = False
                if record == "HETATM":
                    # has_hetero/has_metals/has_cofactors describe the
                    # INPUT file and must be recorded regardless of
                    # whether this HETATM ends up excluded below.
                    has_hetero = True
                    residue_name = line[17:20].strip().upper()
                    element = line[76:78].strip().upper()
                    if residue_name in COFACTORS: has_cofactors = True
                    if element in METALS: has_metals = True
                    skip = not self.include_hetatm
                    if skip and residue_name in MODIFIED_POLYMER_HETATMS:
                        chain_tok = line[21:22].strip() or "-"
                        resseq_tok = line[22:27].strip()
                        key = (chain_tok, resseq_tok, residue_name)
                        if key not in skipped_modified_seen:
                            skipped_modified_seen.add(key)
                            skipped_modified_residues.append(
                                f"{residue_name} {chain_tok}:{resseq_tok}"
                            )

                if skip:
                    continue

                # Also exclude from the verbatim raw-line buffer, since
                # the writer later copies pdb_lines as-is: filtering
                # only `atoms` would leave excluded HETATM records in
                # the output file regardless of this flag.
                pdb_lines.append(line.rstrip("\n"))

                if record == "TER": continue

                atom = Atom(
                    index=int(line[6:11]), name=line[12:16].strip(), element=line[76:78].strip(),
                    residue_name=line[17:20].strip(), residue_index=int(line[22:26]), chain_id=line[21].strip(),
                    x=float(line[30:38]), y=float(line[38:46]), z=float(line[46:54]),
                    occupancy=float(line[54:60]) if line[54:60].strip() else 1.00,
                    bfactor=float(line[60:66]) if line[60:66].strip() else 0.00,
                    charge=0.0, altloc=line[16].strip(), insertion_code=line[26].strip(), record_type=record,
                )
                atoms.append(atom)
                if atom.chain_id: chain_ids.add(atom.chain_id)
        if not atoms:
            raise ProteinReadError(f"No atoms found in receptor '{file.name}'.")
        if skipped_modified_residues:
            preview = ", ".join(skipped_modified_residues[:5])
            extra = (
                f" (+{len(skipped_modified_residues) - 5} more)"
                if len(skipped_modified_residues) > 5 else ""
            )
            logger.warning(
                "Receptor '%s': skipped %d modified polymer HETATM residue(s) "
                "(%s%s) because include_hetatm=False; dropping in-chain modified "
                "residues can leave backbone chain break(s) for downstream MD. "
                "Pass --include-hetatm to retain HETATM records so MD scope "
                "validation can diagnose unsupported residues explicitly.",
                file.name, len(skipped_modified_residues), preview, extra,
            )
        logger.info("Loaded receptor '%s' (%d atoms)", file.name, len(atoms))
        return Protein(filename=file.name, atoms=atoms, pdb_lines=pdb_lines, chain_ids=sorted(chain_ids),
                       segment_count=len(chain_ids), has_hetero=has_hetero, has_metals=has_metals, has_cofactors=has_cofactors)

    def _parse_pdbqt(self, file: Path) -> Protein:
        atoms, pdb_lines, chain_ids = [], [], set()
        has_hetero = has_metals = has_cofactors = False
        METALS = {"ZN", "MG", "MN", "FE", "CA", "CU", "CO", "NI", "NA", "K", "CL", "CD", "HG"}
        COFACTORS = {"NAD", "NDP", "NAP", "FAD", "FMN", "HEM", "HEME", "SAM", "SAH", "ATP", "ADP", "AMP", "GDP", "GTP", "COA"}

        model_count = 0
        with file.open("r", encoding="utf-8-sig") as handle:
            for line in handle:
                record = line[:6].strip()
                if record == "MODEL":
                    model_count += 1
                    if model_count > 1:
                        raise ProteinReadError(
                            f"Receptor '{file.name}' contains multiple MODEL records "
                            "(NMR/ensemble PDB); split or extract a single model before running Dock2MD."
                        )
                    continue
                if record not in ("ATOM", "HETATM", "TER"): continue

                atom_type = _extract_pdbqt_atom_type(line)
                if _is_macrocycle_glue_atom_type(atom_type):
                    continue

                element = _resolve_autodock_element(atom_type)

                skip = False
                if record == "HETATM":
                    has_hetero = True
                    residue_name = line[17:20].strip().upper()
                    if residue_name in COFACTORS: has_cofactors = True
                    if element.upper() in METALS: has_metals = True
                    skip = not self.include_hetatm

                if skip:
                    continue

                pdb_lines.append(line.rstrip("\n"))

                if record == "TER": continue

                atom = Atom(
                    index=int(line[6:11]), name=line[12:16].strip(), element=element,
                    residue_name=line[17:20].strip(), residue_index=int(line[22:26]), chain_id=line[21].strip(),
                    x=float(line[30:38]), y=float(line[38:46]), z=float(line[46:54]),
                    occupancy=1.00, bfactor=0.00, charge=0.0, altloc=line[16].strip(),
                    insertion_code=line[26].strip(), record_type=record,
                )
                atoms.append(atom)
                if atom.chain_id: chain_ids.add(atom.chain_id)
        if not atoms:
            raise ProteinReadError(f"No atoms found in receptor '{file.name}'.")
        logger.info("Loaded receptor PDBQT '%s' (%d atoms)", file.name, len(atoms))
        return Protein(filename=file.name, atoms=atoms, pdb_lines=pdb_lines, chain_ids=sorted(chain_ids),
                       segment_count=len(chain_ids), has_hetero=has_hetero, has_metals=has_metals, has_cofactors=has_cofactors)


class LigandParser(BaseParser):
    #
    # `.sd` and `.sdf` are the identical MDL SD molfile format (same
    # convention already applied to rDock/rxDock's own docking output,
    # see RDOCK_OUTPUT_EXTENSIONS) -- a real reference ligand shipped
    # as `.sd` (e.g. an rDock-ecosystem reference ligand) was
    # previously rejected here outright even though
    # `reference_box.read_reference_coordinates`/`discover_ligand_
    # candidates` already accepted it, a real gap found via
    # `validate-docking`'s own real-binary smoke test (DD-097).
    #
    SUPPORTED_EXTENSIONS = (MOL2_EXTENSION, SDF_EXTENSION, SD_EXTENSION, PDBQT_EXTENSION)
    def parse(self, file: Path) -> Ligand:
        file = self.validate(file)
        logger.info("Reading ligand: %s", file)
        try:
            if file.suffix.lower() in (SDF_EXTENSION, SD_EXTENSION):
                return self._parse_sdf(file)
            if file.suffix.lower() == PDBQT_EXTENSION:
                return self._parse_pdbqt_reference(file)
            return self._parse_mol2(file)
        except Dock2MDError:
            # Preserve specific FileParsingError / FileMissingError diagnoses
            # (matching DockingPoseParser.parse, DD-148).
            raise
        except Exception as exc:
            raise FileParsingError(f"Unable to parse ligand '{file}'.") from exc

    @staticmethod
    def _diagnose_unreadable_sdf(file: Path) -> tuple[str, Optional[str]]:
        try:
            raw = file.read_text(encoding="utf-8", errors="replace")
        except OSError:
            return f"Unable to read SDF '{file}'.", None
        if not raw.strip():
            return (
                f"SDF file '{file}' is empty (no molecule records).",
                "Provide a valid, non-empty SDF ligand file.",
            )
        lines = raw.splitlines()
        if len(lines) < 4:
            return (
                f"SDF file '{file}' is truncated or incomplete "
                f"(expected at least 4 header/counts lines, found {len(lines)}).",
                "Re-export or regenerate the complete SDF ligand file.",
            )
        counts_line = lines[3]
        if "V3000" in counts_line:
            if "M  V30 END CTAB" not in raw or "M  END" not in raw:
                return (
                    f"SDF file '{file}' is truncated or incomplete: V3000 record is "
                    "missing 'M  V30 END CTAB' or 'M  END' terminator.",
                    "Re-export or regenerate the complete SDF ligand file.",
                )
        else:
            n_atoms: Optional[int] = None
            n_bonds: Optional[int] = None
            if len(counts_line) >= 6:
                try:
                    n_atoms = int(counts_line[0:3])
                    n_bonds = int(counts_line[3:6])
                except ValueError:
                    n_atoms = n_bonds = None
            if n_atoms is not None and n_bonds is not None and n_atoms >= 0 and n_bonds >= 0:
                end_idx = next(
                    (
                        idx
                        for idx in range(4, len(lines))
                        if lines[idx].startswith("M  END") or lines[idx].startswith("$$$$")
                    ),
                    None,
                )
                available_body_lines = (end_idx - 4) if end_idx is not None else (len(lines) - 4)
                if available_body_lines < n_atoms:
                    return (
                        f"SDF file '{file}' is truncated or incomplete in its atom block: "
                        f"expected {n_atoms} atom line(s), found {max(0, available_body_lines)} "
                        "(missing 'M  END').",
                        "Re-export or regenerate the complete SDF ligand file.",
                    )
                if available_body_lines < n_atoms + n_bonds:
                    return (
                        f"SDF file '{file}' is truncated or incomplete in its bond block: "
                        f"expected {n_bonds} bond line(s), found {max(0, available_body_lines - n_atoms)} "
                        "(missing 'M  END').",
                        "Re-export or regenerate the complete SDF ligand file.",
                    )
                if end_idx is None:
                    return (
                        f"SDF file '{file}' is truncated or incomplete: missing 'M  END' "
                        "terminator after atom/bond blocks.",
                        "Re-export or regenerate the complete SDF ligand file.",
                    )
            elif not any(ln.startswith("M  END") or ln.startswith("$$$$") for ln in lines):
                return (
                    f"SDF file '{file}' is truncated or incomplete: missing 'M  END' terminator.",
                    "Re-export or regenerate the complete SDF ligand file.",
                )
        return f"Unable to read SDF '{file}': RDKit could not parse a valid molecule record.", None

    def _parse_sdf(self, file: Path) -> Ligand:
        from rdkit import Chem
        supplier = Chem.SDMolSupplier(str(file), removeHs=False)
        molecule = next((mol for mol in supplier if mol is not None), None)
        if molecule is None:
            message, fix_suggestion = self._diagnose_unreadable_sdf(file)
            raise FileParsingError(message, fix_suggestion=fix_suggestion)
        conformer = molecule.GetConformer()
        atoms = [Atom(index=i+1, name=f"{a.GetSymbol()}{i+1}", element=a.GetSymbol(), residue_name="LIG", residue_index=1,
                      chain_id="L", x=conformer.GetAtomPosition(a.GetIdx()).x,
                      y=conformer.GetAtomPosition(a.GetIdx()).y, z=conformer.GetAtomPosition(a.GetIdx()).z,
                      occupancy=1.00, bfactor=0.00, charge=float(a.GetFormalCharge()), record_type="HETATM",
                      name_is_synthetic=True)
                 for i, a in enumerate(molecule.GetAtoms())]
        #
        # int(b.GetBondTypeAsDouble()) truncates an aromatic bond's
        # order (1.5) down to 1, silently turning every aromatic bond
        # into a single bond. RDKitTopologyExtractor.extract_bonds
        # already has the correct RDKit-bond-order -> Dock2MD-code
        # mapping (1.5 -> 4); reuse it instead of duplicating it here.
        #
        bonds = RDKitTopologyExtractor.extract_bonds(molecule)
        logger.info("Loaded SDF ligand '%s' (%d atoms)", file.name, len(atoms))
        return Ligand(filename=file.name, name=file.stem, rdkit_mol=molecule, atoms=atoms, bonds=bonds,
                      formal_charge=Chem.GetFormalCharge(molecule), heavy_atom_count=molecule.GetNumHeavyAtoms(),
                      total_atom_count=molecule.GetNumAtoms())

    @staticmethod
    def _parse_mol2_unity_charge(token: str, atom_id: int) -> int:
        try:
            value = float(token)
        except ValueError as exc:
            raise FileParsingError(
                f"Invalid UNITY_ATOM_ATTR charge '{token}' on atom {atom_id}."
            ) from exc
        rounded = int(round(value))
        if abs(value - rounded) > 1e-6:
            raise FileParsingError(
                f"Non-integer UNITY_ATOM_ATTR formal charge '{token}' on atom {atom_id}."
            )
        return rounded

    @staticmethod
    def _resolve_mol2_charges_and_bonds(
        atoms: list[Atom],
        bonds: list[tuple[int, int, int]],
        sybyl_types: dict[int, str],
        unity_charges: dict[int, int],
    ) -> tuple[list[tuple[int, int, int]], int]:
        """Apply Tripos formal-charge rules and localize SYBYL `O.co2` aromatic carboxylate pairs."""
        adj: dict[int, list[tuple[int, int]]] = {atom.index: [] for atom in atoms}
        atom_by_idx = {atom.index: atom for atom in atoms}
        resolved_bonds = list(bonds)
        for bond_idx, (u, v, _order) in enumerate(resolved_bonds):
            if u in adj and v in adj:
                adj[u].append((v, bond_idx))
                adj[v].append((u, bond_idx))

        charges = dict(unity_charges)
        has_explicit_h = any(atom.element.strip().upper() in {"H", "D", "T"} for atom in atoms)
        for atom in atoms:
            idx = atom.index
            if idx not in charges and sybyl_types.get(idx) == "n.4":
                degree = len(adj[idx])
                if has_explicit_h and degree != 4:
                    raise FileParsingError(
                        f"Contradictory MOL2 atom typing on {atom.element} #{idx} ('{atom.name}'): "
                        f"type 'N.4' requires 4 bonds when hydrogens are explicit, found {degree}."
                    )
                charges[idx] = 1

        # SYBYL encodes delocalized carboxylates with `ar` bonds to `O.co2`
        # atoms; RDKit rejects non-ring `ar` bonds, so localize deterministically.
        for center_idx, nbrs in adj.items():
            center_atom = atom_by_idx[center_idx]
            oco2_ar = [
                (nbr_idx, bond_idx)
                for nbr_idx, bond_idx in nbrs
                if sybyl_types.get(nbr_idx) == "o.co2"
                and resolved_bonds[bond_idx][2] == 4
                and len(adj[nbr_idx]) == 1
            ]
            if len(oco2_ar) < 2:
                continue
            neg = [(n, bi) for n, bi in oco2_ar if charges.get(n, 0) < 0]
            neu = [(n, bi) for n, bi in oco2_ar if charges.get(n, 0) == 0]
            if neg and neu:
                u, v, _ = resolved_bonds[neu[0][1]]
                resolved_bonds[neu[0][1]] = (u, v, 2)
                for _n, bond_idx in neu[1:] + neg:
                    bu, bv, _ = resolved_bonds[bond_idx]
                    resolved_bonds[bond_idx] = (bu, bv, 1)
            elif not neg and len(oco2_ar) == 2 and center_atom.element.upper() != "N":
                u0, v0, _ = resolved_bonds[oco2_ar[0][1]]
                u1, v1, _ = resolved_bonds[oco2_ar[1][1]]
                resolved_bonds[oco2_ar[0][1]] = (u0, v0, 2)
                resolved_bonds[oco2_ar[1][1]] = (u1, v1, 1)
                charges[oco2_ar[1][0]] = -1
            elif not neg and len(oco2_ar) == 3 and center_atom.element.upper() in ("S", "P"):
                # DD-502: SYBYL encodes delocalized sulfonates (R-SO3-) and
                # phosphates (R-PO3^2-) with 3 `ar` bonds to `O.co2`.
                n_double = 2 if center_atom.element.upper() == "S" else 1
                for idx_o, (o_idx, bond_idx) in enumerate(oco2_ar):
                    bu, bv, _ = resolved_bonds[bond_idx]
                    if idx_o < n_double:
                        resolved_bonds[bond_idx] = (bu, bv, 2)
                    else:
                        resolved_bonds[bond_idx] = (bu, bv, 1)
                        charges[o_idx] = -1

        for atom in atoms:
            atom.charge = float(charges.get(atom.index, 0))
        net_charge = sum(int(round(atom.charge)) for atom in atoms)
        return resolved_bonds, net_charge

    def _parse_mol2(self, file: Path) -> Ligand:
        atoms: list[Atom] = []
        bonds: list[tuple[int, int, int]] = []
        sybyl_types: dict[int, str] = {}
        unity_charges: dict[int, int] = {}
        name = file.stem
        section: Optional[str] = None
        seen_molecule = False
        header_step = 0
        declared_atoms: Optional[int] = None
        declared_bonds: Optional[int] = None

        with file.open("r", encoding="utf-8-sig") as handle:
            lines = iter(handle)
            for raw_line in lines:
                line = raw_line.rstrip()
                if line.startswith("@<TRIPOS>MOLECULE"):
                    if seen_molecule and atoms:
                        break
                    seen_molecule = True
                    section = None
                    header_step = 0
                    declared_atoms = None
                    declared_bonds = None
                    try:
                        name = next(lines).strip()
                    except StopIteration:
                        pass
                    continue
                if seen_molecule and section is None and not line.startswith("@<TRIPOS>"):
                    header_step += 1
                    if header_step == 1 and declared_atoms is None and line.strip():
                        counts = line.split()
                        if counts[0].isdigit():
                            declared_atoms = int(counts[0])
                            if len(counts) >= 2 and counts[1].isdigit():
                                declared_bonds = int(counts[1])
                    continue
                if not line:
                    continue
                if line.startswith("@<TRIPOS>"):
                    section = line.strip()
                    continue
                if section == "@<TRIPOS>ATOM":
                    fields = line.split()
                    if len(fields) < 6:
                        continue
                    atom_idx = int(fields[0])
                    sybyl_token = fields[5].strip()
                    sybyl_types[atom_idx] = sybyl_token.lower()
                    # DD-495 (#599): normalize multi-substructure MOL2 ligands to a
                    # single `LIG` residue matching `_parse_sdf` and PDB writers.
                    atoms.append(Atom(
                        index=atom_idx,
                        name=fields[1],
                        element=sybyl_token.split(".")[0].capitalize(),
                        residue_name="LIG",
                        residue_index=1,
                        chain_id="L",
                        x=float(fields[2]),
                        y=float(fields[3]),
                        z=float(fields[4]),
                        occupancy=1.00,
                        bfactor=0.00,
                        charge=0.0,
                        record_type="HETATM",
                    ))
                elif section == "@<TRIPOS>BOND":
                    fields = line.split()
                    if len(fields) < 4:
                        continue
                    try:
                        bonds.append((
                            int(fields[1]),
                            int(fields[2]),
                            {"1": 1, "2": 2, "3": 3, "ar": 4, "am": 1}.get(fields[3].lower(), 1),
                        ))
                    except ValueError:
                        continue
                elif section == "@<TRIPOS>UNITY_ATOM_ATTR":
                    fields = line.split()
                    if len(fields) < 2:
                        continue
                    try:
                        atom_id = int(fields[0])
                        n_attrs = int(fields[1])
                    except ValueError as exc:
                        raise FileParsingError(
                            f"Malformed UNITY_ATOM_ATTR header '{line}' in '{file.name}'."
                        ) from exc
                    for _ in range(n_attrs):
                        try:
                            attr_line = next(lines).strip()
                        except StopIteration:
                            break
                        if attr_line.startswith("@<TRIPOS>"):
                            section = attr_line
                            break
                        parts = attr_line.split()
                        if len(parts) >= 2 and parts[0].lower() == "charge":
                            unity_charges[atom_id] = self._parse_mol2_unity_charge(parts[1], atom_id)

        if not seen_molecule:
            raise FileParsingError(
                f"MOL2 file '{file}' is empty or missing a '@<TRIPOS>MOLECULE' record.",
                fix_suggestion="Provide a valid, non-empty MOL2 ligand file.",
            )
        if declared_atoms is not None and len(atoms) < declared_atoms:
            raise FileParsingError(
                f"MOL2 file '{file}' is truncated or incomplete: expected {declared_atoms} atom(s) "
                f"per '@<TRIPOS>MOLECULE', found {len(atoms)}.",
                fix_suggestion="Re-export or regenerate the complete MOL2 ligand file.",
            )
        if declared_bonds is not None and len(bonds) < declared_bonds:
            raise FileParsingError(
                f"MOL2 file '{file}' is truncated or incomplete: expected {declared_bonds} bond(s) "
                f"per '@<TRIPOS>MOLECULE', found {len(bonds)}.",
                fix_suggestion="Re-export or regenerate the complete MOL2 ligand file.",
            )
        if not atoms:
            raise FileParsingError(
                f"MOL2 file '{file}' is truncated or incomplete (contains zero atoms).",
                fix_suggestion="Provide a valid MOL2 ligand file with an '@<TRIPOS>ATOM' block.",
            )

        bonds, net_charge = self._resolve_mol2_charges_and_bonds(
            atoms, bonds, sybyl_types, unity_charges,
        )
        logger.info("Loaded MOL2 ligand '%s' (%d atoms)", file.name, len(atoms))
        return Ligand(
            filename=file.name,
            name=name,
            rdkit_mol=None,
            atoms=atoms,
            bonds=bonds,
            formal_charge=net_charge,
            heavy_atom_count=sum(1 for a in atoms if a.element.strip().upper() not in ("H", "D", "T")),
            total_atom_count=len(atoms),
        )

    def _parse_pdbqt_reference(self, file: Path) -> Ligand:
        """
        Build a chemically-real `Ligand` from a `.pdbqt` reference
        file's embedded `REMARK SMILES` / `REMARK SMILES IDX`
        annotations -- NOT from geometry-based bond-order inference
        (empirically shown elsewhere to be unreliable: aromaticity
        and ~40% of bond orders wrong, formal charge unrecoverable,
        on a real Dock2MD reference compound). This is genuine,
        RDKit-parsed, tool-verified chemistry -- the SMILES already
        encodes correct bond order, aromaticity, and formal charge;
        nothing here is guessed from 3D coordinates.

        `REMARK SMILES IDX` gives an exact, file-provided bijection
        between the parsed SMILES's heavy atoms and the file's own
        heavy-atom serial numbers -- used to align real reference
        coordinates onto the correct RDKit atoms, and to reorder the
        RDKit molecule into the file's own heavy-atom sequence (the
        same sequence a same-compound docking pose preserves, since
        docking repositions atoms but never reorders or renames them)
        so `AtomMapper`'s existing positional-fallback strategy keeps
        working unmodified.

        `REMARK H PARENT` is deliberately NOT used -- its exact
        semantics were found ambiguous for some multi-hydrogen real
        files during investigation. All hydrogens (including the
        file's own explicit polar ones) are instead regenerated
        fresh via RDKit's `AddHs(addCoords=True)`, then left for the
        existing, unmodified `HydrogenOptimizer` to refine -- exactly
        the same downstream step every other reference-chemistry
        source already goes through.

        Never falls back to geometry-based inference: any missing or
        inconsistent metadata raises `FileParsingError` immediately
        rather than silently guessing a correspondence.
        """
        from rdkit import Chem
        from rdkit.Geometry import Point3D

        smiles: Optional[str] = None
        idx_pairs: list[tuple[int, int]] = []
        heavy_atoms: list[tuple[int, str]] = []  # (pdbqt_serial, element), in file order

        with file.open("r", encoding="utf-8-sig") as handle:
            for line in handle:
                if line.startswith("REMARK SMILES IDX"):
                    tokens = line.split()[3:]
                    for i in range(0, len(tokens) - 1, 2):
                        idx_pairs.append((int(tokens[i]), int(tokens[i + 1])))
                elif line.startswith("REMARK SMILES") and smiles is None:
                    parts = line.split(None, 2)
                    if len(parts) == 3:
                        smiles = parts[2].strip()
                elif line.startswith("ATOM") or line.startswith("HETATM"):
                    atom_type = _extract_pdbqt_atom_type(line)
                    if _is_macrocycle_glue_atom_type(atom_type):
                        continue
                    serial = int(line[6:11])
                    element = _resolve_autodock_element(atom_type)
                    if element not in {"H", "D", "T"}:
                        heavy_atoms.append((serial, element))

        if smiles is None:
            raise FileParsingError(
                f"Reference ligand '{file}' has no embedded 'REMARK SMILES' line -- "
                "cannot build chemistry-aware topology from a PDBQT reference "
                "without one."
            )

        if not idx_pairs:
            raise FileParsingError(
                f"Reference ligand '{file}' has a 'REMARK SMILES' line but no "
                "'REMARK SMILES IDX' mapping -- cannot safely align that chemistry "
                "onto this file's own atom coordinates."
            )

        molecule = Chem.MolFromSmiles(smiles)
        if molecule is None:
            raise FileParsingError(
                f"RDKit could not parse the embedded SMILES '{smiles}' from '{file}'."
            )

        if len(idx_pairs) != molecule.GetNumAtoms():
            raise FileParsingError(
                f"Reference ligand '{file}': 'REMARK SMILES IDX' covers {len(idx_pairs)} "
                f"atom(s) but the parsed SMILES has {molecule.GetNumAtoms()} heavy "
                "atom(s) -- refusing to guess a correspondence."
            )

        pdbqt_serial_to_rdindex = {pdbqt_serial: smiles_idx - 1 for smiles_idx, pdbqt_serial in idx_pairs}

        try:
            new_order = [pdbqt_serial_to_rdindex[serial] for serial, _element in heavy_atoms]
        except KeyError as exc:
            raise FileParsingError(
                f"Reference ligand '{file}': heavy-atom serial {exc} has no "
                "'REMARK SMILES IDX' entry -- refusing to guess a correspondence."
            ) from exc

        if len(set(new_order)) != len(new_order) or len(new_order) != molecule.GetNumAtoms():
            raise FileParsingError(
                f"Reference ligand '{file}': 'REMARK SMILES IDX' is not a clean "
                "bijection onto this file's heavy atoms -- refusing to guess a "
                "correspondence."
            )

        renumbered = Chem.RenumberAtoms(molecule, new_order)

        conformer = Chem.Conformer(renumbered.GetNumAtoms())
        heavy_coords: dict[int, tuple[float, float, float]] = {}
        with file.open("r", encoding="utf-8-sig") as handle:
            for line in handle:
                if line.startswith("ATOM") or line.startswith("HETATM"):
                    serial = int(line[6:11])
                    heavy_coords[serial] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))

        for position, (serial, _element) in enumerate(heavy_atoms):
            x, y, z = heavy_coords[serial]
            conformer.SetAtomPosition(position, Point3D(x, y, z))

        rwmol = Chem.RWMol(renumbered)
        rwmol.AddConformer(conformer, assignId=True)
        built = rwmol.GetMol()

        try:
            Chem.SanitizeMol(built)
        except Exception as exc:
            raise FileParsingError(
                f"RDKit failed to sanitize the reconstructed topology for '{file}'."
            ) from exc

        hydrogenated = Chem.AddHs(built, addCoords=True)
        hydrogenated_conformer = hydrogenated.GetConformer()

        atoms = [
            Atom(
                index=i + 1, name=f"{rd_atom.GetSymbol()}{i + 1}", element=rd_atom.GetSymbol(),
                residue_name="LIG", residue_index=1, chain_id="L",
                x=hydrogenated_conformer.GetAtomPosition(i).x,
                y=hydrogenated_conformer.GetAtomPosition(i).y,
                z=hydrogenated_conformer.GetAtomPosition(i).z,
                occupancy=1.00, bfactor=0.00, charge=float(rd_atom.GetFormalCharge()),
                record_type="HETATM", name_is_synthetic=True,
            )
            for i, rd_atom in enumerate(hydrogenated.GetAtoms())
        ]

        bonds = RDKitTopologyExtractor.extract_bonds(hydrogenated)
        logger.info(
            "Loaded PDBQT reference ligand '%s' via embedded SMILES (%d heavy + %d added H atoms)",
            file.name, len(heavy_atoms), hydrogenated.GetNumAtoms() - len(heavy_atoms),
        )
        return Ligand(
            filename=file.name, name=file.stem, rdkit_mol=hydrogenated, atoms=atoms, bonds=bonds,
            formal_charge=Chem.GetFormalCharge(hydrogenated), heavy_atom_count=hydrogenated.GetNumHeavyAtoms(),
            total_atom_count=hydrogenated.GetNumAtoms(),
        )


def parse_vina_result_score(line: str) -> Optional[float]:
    """
    Extract the Vina score from one 'REMARK VINA RESULT:' line, or
    `None` if the line is malformed -- the one shared implementation
    used both by `DockingPoseParser` (full pose parsing) and the
    lightweight docking-score scanner in `docking_scores.py`, so the
    "index 3 is the score" fact is never duplicated.
    """

    try:
        return float(line.split()[3])
    except (IndexError, ValueError):
        return None


class DockingPoseParser(BaseParser):
    SUPPORTED_EXTENSIONS = (PDBQT_EXTENSION,)
    def parse(self, file: Path, pose: int = 1) -> DockingPose:
        #
        # DD-148: Dock2MD's own errors propagate unchanged; only foreign
        # exceptions are wrapped. The blanket `except Exception` this
        # replaces flattened EVERY failure into "Unable to parse pose
        # '<file>'" -- including `validate`'s own "File not found", and
        # including the truncation error below, whose entire value is
        # the specific thing it says. A diagnosis that a wrapper then
        # discards is not a diagnosis.
        #
        try:
            return self._parse_pose(self.validate(file), pose)
        except Dock2MDError:
            raise
        except Exception as exc:
            raise FileParsingError(f"Unable to parse pose '{file}'.") from exc

    def _parse_pose(self, file: Path, pose: int) -> DockingPose:
        atoms, current_pose, reading, vina_score = [], 0, False, None
        has_model = False
        #
        # DD-148: whether the MODEL block this call actually read was
        # closed by its own ENDMDL. Not "does the file contain an
        # ENDMDL" -- a nine-pose file truncated inside pose 9 still
        # answers pose 1 correctly, and failing that request would be
        # wrong.
        #
        model_closed = False
        #
        # DD-054C: real Vina/Smina/GNINA `--flex` output appends each
        # moved flexible RECEPTOR side chain inside the SAME
        # MODEL/ENDMDL block as the ligand, delimited by its own
        # `BEGIN_RES <resname> <chain> <resnum>` / `END_RES ...` pair
        # (confirmed against real Vina 1.2.7 output, end-to-end
        # validation). These are receptor atoms, never ligand atoms --
        # skipped here so a flexible-docking pose parses exactly the
        # same ligand atom set a rigid pose would; previously they were
        # misread as extra ligand atoms, breaking reconstruction's
        # atom-count/name matching (MissingHeavyAtomError) for every
        # flexible-docking compound.
        #
        in_flex_residue = False
        with file.open("r", encoding="utf-8-sig") as handle:
            for line in handle:
                record = line[:6].strip()
                if record == "MODEL":
                    has_model = True
                    try: current_pose = int(line.split()[1])
                    except (IndexError, ValueError): current_pose += 1
                    reading = current_pose == pose
                    in_flex_residue = False
                    continue
                if line.startswith("REMARK VINA RESULT:"):
                    if reading:
                        score = parse_vina_result_score(line)
                        if score is not None:
                            vina_score = score
                    continue
                if record == "ENDMDL":
                    if reading:
                        model_closed = True
                        break
                    continue
                if line.startswith("BEGIN_RES"):
                    in_flex_residue = True
                    continue
                if line.startswith("END_RES"):
                    in_flex_residue = False
                    continue
                if in_flex_residue: continue
                if not has_model: reading = True
                if not reading or record not in ("ATOM", "HETATM"): continue
                atom_type = _extract_pdbqt_atom_type(line)
                if _is_macrocycle_glue_atom_type(atom_type):
                    continue
                element = _resolve_autodock_element(atom_type)
                atoms.append(Atom(index=int(line[6:11]), name=line[12:16].strip(), element=element,
                                  residue_name=line[17:20].strip(), residue_index=int(line[22:26]), chain_id=line[21].strip(),
                                  x=float(line[30:38]), y=float(line[38:46]), z=float(line[46:54]), occupancy=1.00,
                                  bfactor=0.00, charge=0.0, altloc=line[16].strip(), insertion_code=line[26].strip(), record_type=record))
        #
        # DD-148: checked BEFORE the empty-pose check, because a file
        # cut immediately after its MODEL line satisfies both and
        # "truncated" is the actionable one -- "pose not found" would
        # send the user looking for a pose that is in fact present in
        # the run that produced this file.
        #
        # Only MODEL-framed input can be checked this way. An unframed
        # PDBQT (no MODEL record at all, the shape a prepared ligand
        # file has) carries no end-of-record marker, so truncation
        # there is undetectable here and is NOT claimed to be caught.
        #
        if has_model and reading and not model_closed:
            raise PDBQTParseError(
                f"Docking output '{file}' ends inside pose {pose} without its "
                "closing ENDMDL record -- the file is truncated.",
                fix_suggestion=(
                    "Re-run the docking job, or re-copy the output file. If the "
                    "engine was interrupted or ran out of disk, its last pose is "
                    "incomplete and cannot be reconstructed from what was written."
                ),
                expected=f"a complete MODEL/ENDMDL block for pose {pose}",
                found=(
                    f"{len(atoms)} atom record(s) and then end-of-file, with no ENDMDL"
                ),
            )

        if not atoms: raise FileParsingError(f"Pose {pose} not found in '{file}'.")
        logger.info("Loaded pose %d (%d atoms)", pose, len(atoms))
        score = (
            DockingScore(
                engine="vina", name="vina_affinity", value=vina_score,
                direction=ScoreDirection.LOWER_IS_BETTER, units="kcal/mol",
            )
            if vina_score is not None else None
        )
        return DockingPose(
    pose_number=pose,
    atoms=atoms,
    score=score,
    filename=file.name,
)


def discover_pdbqt_files(path: Path) -> list[Path]:
    """
    The one deterministic Vina/PDBQT discovery implementation -- sorted,
    so downstream processing order never depends on filesystem
    iteration order. Every call site that previously duplicated
    `sorted(path.rglob("*.pdbqt"))` calls this instead (directly, here
    in `BatchLoader`, or via `VinaEngineAdapter.discover` in
    `docking_engine_adapter.py` for the interactions/screen pipeline).

    DD-185: `dock2md dock`'s own runners (vina_runner.py and its four
    siblings) retain the PREPARED ligand input (`<id>.pdbqt`) alongside
    the DOCKED pose (`<id>_out.pdbqt`) in the same per-compound
    workspace directory. Both are real `.pdbqt` files this glob would
    otherwise return, and `CompoundIdentity.from_docking_filename`
    strips the `_out` suffix -- so without this exclusion, both
    resolve to the same compound identity and
    `check_no_duplicate_docking_identities` refuses every compound in
    a directory `dock2md dock` itself produced, before any analysis
    begins. A bare `<id>.pdbqt` is dropped ONLY when a
    docking-output-suffixed sibling (`<id>` + one of
    `DOCKING_OUTPUT_SUFFIXES`, same directory) also exists -- treated
    as strong, specific evidence the bare file is Dock2MD's own
    prepared-input leftover, not an independent docked pose some other
    tool produced. A bare `.pdbqt` with no such sibling is returned
    unchanged, exactly as before -- this does not change which files a
    genuinely external/standalone Vina workflow discovers.
    """

    all_files = sorted(path.rglob(f"*{PDBQT_EXTENSION}"))
    stems_by_dir: dict[Path, set[str]] = {}
    for file in all_files:
        stems_by_dir.setdefault(file.parent, set()).add(file.stem)

    def is_prepared_input_leftover(file: Path) -> bool:
        sibling_stems = stems_by_dir.get(file.parent, ())
        return any(
            f"{file.stem}{suffix}" in sibling_stems
            for suffix in DOCKING_OUTPUT_SUFFIXES
        )

    return [file for file in all_files if not is_prepared_input_leftover(file)]


class ComplexLigandParser(BaseParser):
    """
    Extract a ligand's atoms out of a finished protein-ligand complex
    PDB, for the `compare` command.

    Unlike `LigandParser` (SDF/MOL2), this doesn't need bond/topology
    information -- `compare` matches atoms by name or by
    geometry-perceived connectivity (see `LigandComparator`), so this
    only needs coordinates, elements, and residue metadata. The two
    complex files being compared may come from completely different
    pipelines with no shared naming convention for the ligand residue
    (Dock2MD's own writer always uses 'LIG', but a reference complex
    from another tool might use 'UNK', a PDB ligand code, ...), so the
    ligand residue itself is auto-detected rather than assumed.
    """

    SUPPORTED_EXTENSIONS = (PDB_EXTENSION,)

    def parse(self, file: Path) -> list[Atom]:
        file = self.validate(file)
        logger.info("Reading complex ligand: %s", file)
        try:
            return self._parse_ligand(file)
        except FileParsingError:
            raise
        except Exception as exc:
            raise FileParsingError(
                f"Unable to parse complex '{file}'."
            ) from exc

    def _parse_ligand(self, file: Path) -> list[Atom]:
        from .receptor_ligand_extraction import _element_from_pdb_line

        groups: dict[tuple[str, str, int], list[Atom]] = {}

        with file.open("r", encoding="utf-8-sig") as handle:
            for line in handle:

                if line[:6].strip() != "HETATM":
                    continue

                residue_name = line[17:20].strip().upper()

                if (
                    residue_name in STANDARD_RESIDUES
                    or residue_name in METALS
                    or residue_name in COFACTORS
                    or residue_name in WATER_RESIDUES
                ):
                    continue

                element = _element_from_pdb_line(line)
                if not element:
                    name_field = line[12:16].strip()
                    element = "".join(
                        c for c in name_field if c.isalpha()
                    )[:1].upper()

                atom = Atom(
                    index=int(line[6:11]), name=line[12:16].strip(), element=element,
                    residue_name=line[17:20].strip(), residue_index=int(line[22:26]), chain_id=line[21].strip(),
                    x=float(line[30:38]), y=float(line[38:46]), z=float(line[46:54]),
                    occupancy=1.00, bfactor=0.00, charge=0.0, altloc=line[16].strip(),
                    insertion_code=line[26].strip(), record_type="HETATM",
                )

                key = (residue_name, atom.chain_id, atom.residue_index)
                groups.setdefault(key, []).append(atom)

        if not groups:
            raise FileParsingError(
                f"No ligand-like HETATM residue found in '{file}'. "
                "(Standard amino acids, metals, cofactors, and waters "
                "are excluded automatically.)"
            )

        #
        # The ligand is taken to be the largest non-protein,
        # non-solvent HETATM group. A real docked ligand is
        # essentially always bigger than a single ion or small
        # crystallization additive, and this sidesteps having to know
        # its residue name in advance -- it varies by pipeline ('LIG'
        # from Dock2MD's own writer, 'UNK' from some other tools, a
        # PDB ligand code from a crystal structure, ...).
        #
        best_key = max(groups, key=lambda key: len(groups[key]))

        largest_size = len(groups[best_key])
        tied = [key for key in groups if len(groups[key]) == largest_size]

        if len(tied) > 1:
            logger.warning(
                "Multiple equally-sized candidate ligand residues "
                "found in '%s' (%s); using %s arbitrarily.",
                file.name, tied, best_key,
            )

        logger.info(
            "Loaded complex ligand '%s' from '%s' (%d atoms)",
            best_key[0], file.name, largest_size,
        )

        return groups[best_key]


# ==========================================================
# Orchestrators
# ==========================================================


class ParserFactory:
    @staticmethod
    def protein(include_hetatm: bool = True): return ProteinParser(include_hetatm=include_hetatm)
    @staticmethod
    def ligand(): return LigandParser()
    @staticmethod
    def docking(): return DockingPoseParser()


class StructureLoader:
    def load(
        self,
        rec: Path,
        dock: Path | DockingUnit,
        lig: Optional[Path],
        pose: int,
        mode: BuildMode = BuildMode.AUTO,
        include_hetatm: bool = False,
        adapter=None,
    ) -> ParserResult:
        """
        `adapter` (a `DockingEngineAdapter`) is REQUIRED -- not
        defaulted here, deliberately: this module cannot import
        `docking_engine_adapter.py` (that module already imports from
        this one; a default constructed here would be circular).
        Callers default it themselves -- `BuildEngine` does, to
        `VinaEngineAdapter`, preserving today's behavior exactly for
        every caller that doesn't ask for a different engine.

        `dock` accepts either a bare `Path` (normalized here into a
        `DockingUnit` with `entry_index=None`, preserving every
        existing caller's behavior exactly -- including direct test
        callers that predate `DockingUnit`) or an already-built
        `DockingUnit` (what `BatchLoader.jobs()` and container-aware
        callers pass).
        """
        if adapter is None:
            raise ValueError("StructureLoader.load() requires an explicit adapter.")
        if not isinstance(dock, DockingUnit):
            dock = DockingUnit(path=dock)
        protein = ParserFactory.protein(include_hetatm=include_hetatm).parse(rec)
        docking = adapter.parse_pose(dock, pose)
        ligand = ParserFactory.ligand().parse(lig) if lig else None
        #
        # MD-quality reconstruction is possible when EITHER an external
        # reference ligand was resolved OR the docking pose itself
        # carries validated native chemistry (`docking.chemistry`,
        # e.g. rDock/rxDock) -- either one is an equally authoritative
        # `Ligand` for `InputResolver.resolve`'s mode-detection purposes.
        #
        authoritative_chemistry = ligand if ligand is not None else docking.chemistry
        visualization = InputResolver.resolve(authoritative_chemistry, mode)
        return ParserResult(protein, docking, ligand, adapter.identify(dock),
                            pose, visualization, rec, dock.path, lig,
                            container_entry=dock.entry_index)


class BatchLoader:
    def __init__(
        self,
        rec: Path,
        dock_dir: Path,
        lig_dir: Optional[Path],
        pose: int,
        mode: BuildMode = BuildMode.AUTO,
        include_hetatm: bool = False,
        adapter=None,
    ):
        """`adapter` is required -- see `StructureLoader.load`'s docstring."""
        if adapter is None:
            raise ValueError("BatchLoader requires an explicit adapter.")
        self.rec, self.dock_dir = rec, dock_dir
        self.matcher = DirectoryMatcher(lig_dir) if lig_dir else None
        #
        # DD-263: `--mode md` with no ligand directory falls back to the
        # compound's co-located chemistry companion -- the same tier
        # `interactions` uses (`ColocatedLigandResolver`), so `dock`'s
        # own output feeds `batch --mode md` with no hand-made reference
        # folder. MD only: AUTO without `-l` keeps its documented
        # visualization behavior, and an explicit ligand directory
        # always wins (explicit > colocated > none).
        #
        self.colocated = (
            ColocatedLigandResolver()
            if lig_dir is None and mode == BuildMode.MD else None
        )
        self.pose = pose
        self.mode = mode
        self.include_hetatm = include_hetatm
        self.adapter = adapter
        # F-7: every job `jobs()` declines to yield, as (docking file
        # name, reason). Skips used to be log lines only, so the caller
        # could not tell "built everything" from "built nothing".
        self.skipped: list[tuple[str, str]] = []

    def _skip(self, name: str, reason: str, *, detail: Optional[str] = None) -> None:
        """
        DD-341: `reason` is the groupable cause, `detail` the per-compound
        wording.

        Both used to be one string, and because it embedded the compound's
        own identifier, fourteen jobs skipped for one cause ("you passed no
        -l/--ligand-dir") recorded fourteen distinct reasons -- so the
        end-of-run summary could not tell that it was one cause and printed
        the same sentence fourteen times. The live warning keeps the
        specific filenames, which is what makes it actionable for one
        compound; the recorded reason is the shared cause, which is what
        makes the summary readable for a thousand. `detail` defaults to
        `reason`, so every other call site is unchanged.
        """

        resolved = detail if detail is not None else reason
        logger.warning("Skipping '%s': %s", name, resolved)
        #
        # Both are recorded. The reporter groups on `reason` and prints
        # `detail` when a group turns out to hold a single job, so one
        # skipped compound reads exactly as it did before DD-341 rather
        # than losing its own filenames to a placeholder.
        #
        self.skipped.append((name, reason, resolved))

    def jobs(self) -> Iterator[ParserResult]:
        loader = StructureLoader()
        docking_units = self.adapter.discover(self.dock_dir)
        check_no_duplicate_docking_identities(
            docking_units, identify=self.adapter.identify,
            allow_shared_identity=getattr(self.adapter, "identity_shared_across_units", False),
        )

        if getattr(self.adapter, "identity_shared_across_units", False):
            #
            # e.g. GOLD (DD-096): one compound's poses are separate
            # physical files, so "one discovered unit = one job" below
            # is structurally wrong here -- it would process every
            # sibling file as its own, wrongly-labeled compound.
            # `scan_scores` already groups-then-ranks across sibling
            # files per compound identity (see `gold_parser.py`'s
            # `_group_and_rank`); one job is yielded per (identity,
            # requested pose) using the record's own resolved
            # `docking_file`, never raw file/directory order.
            #
            yield from self._jobs_shared_identity(loader, docking_units)
            return

        total = len(docking_units)
        for idx, dock in enumerate(docking_units, 1):
            identifier = self.adapter.identify(dock)
            lig, ligand_source = self._resolve_ligand(dock.path, identifier)

            #
            # Strict batch semantics: supplying a ligand directory is a
            # statement of MD reconstruction intent for the WHOLE batch,
            # not a per-compound best-effort. Without this check, a
            # docking file with no matching reference ligand would fall
            # through to `loader.load(..., lig=None, ...)`, and AUTO mode
            # would silently downgrade just that one compound to a
            # visualization complex -- indistinguishable in the output
            # from a compound that was *never* meant to be MD-reconstructed.
            # A typo'd or missing ligand file must be visibly skipped
            # instead, not quietly produce the wrong kind of output.
            #
            # Explicit `--mode visualization` is exempted: that's the user
            # overriding intent for the whole batch, so an unmatched
            # ligand there is expected and harmless (visualization mode
            # ignores the reference ligand regardless of whether one was
            # found).
            #
            if (
                self.matcher is not None
                and lig is None
                and self.mode != BuildMode.VISUALIZATION
            ):

                self._skip(
                    dock.path.name,
                    f"(identifier '{identifier}') no matching reference "
                    f"ligand found in '{self.matcher.directory}'.",
                )

                continue

            if self._missing_md_chemistry(lig):
                # DD-341: shared cause recorded, per-compound wording logged.
                self._skip(
                    dock.path.name,
                    "--mode md needs reference chemistry, but no -l/--ligand-dir "
                    "was given and no '<identifier>.sdf'/'<identifier>.mol2' sits "
                    "beside the docking file.",
                    detail=(
                        f"(identifier '{identifier}') --mode md needs reference "
                        f"chemistry, but no -l/--ligand-dir was given and no "
                        f"'{identifier}.sdf'/'{identifier}.mol2' sits beside the "
                        f"docking file."
                    ),
                )
                continue

            logger.info(
                "Processing %d/%d | %s -> %s (ligand_source=%s)", idx, total,
                dock.path.name, lig.name if lig else "None", ligand_source,
            )

            #
            # A failure loading ONE docking file (missing pose, unreadable
            # ligand, malformed record, ...) must not take down the rest
            # of the batch. The catch has to live inside this generator:
            # if it escaped a `yield`, the exception would propagate out
            # of the caller's `for job in batch.jobs():` and terminate
            # this generator for good, silently dropping every remaining
            # compound after the failure.
            #

            try:

                result = loader.load(
                    self.rec, dock, lig, self.pose,
                    mode=self.mode,
                    include_hetatm=self.include_hetatm,
                    adapter=self.adapter,
                )

            except Exception as exc:

                self._skip(dock.path.name, f"(pose {self.pose}) {exc}")

                continue

            result.ligand_source = ligand_source
            yield result

    def _resolve_ligand(self, docking_file: Path, identifier: str) -> tuple[Optional[Path], str]:
        """
        Reference ligand for one compound, with its source labeled the
        way `interactions` labels it: `--ligand-dir` match
        ("ligand_directory"), else -- `--mode md` only -- the co-located
        companion ("ligand_colocated", DD-263), else the pose's own
        native chemistry ("docking_pose") or nothing ("none").
        """

        if self.matcher is not None:
            lig = self.matcher.find(docking_file, identity=identifier)
            return lig, "ligand_directory" if lig is not None else "none"
        if self.colocated is not None:
            lig = self.colocated.find(docking_file, identity=identifier)
            if lig is not None:
                return lig, "ligand_colocated"
        if getattr(self.adapter, "provides_native_chemistry", False):
            return None, "docking_pose"
        return None, "none"

    def _missing_md_chemistry(self, lig: Optional[Path]) -> bool:
        """True when `--mode md` without a ligand directory found no
        reference chemistry at all (neither co-located nor native)."""

        return (
            self.colocated is not None
            and lig is None
            and not getattr(self.adapter, "provides_native_chemistry", False)
        )

    def _jobs_shared_identity(
        self, loader: "StructureLoader", docking_units: list[DockingUnit],
    ) -> Iterator[ParserResult]:
        """
        `jobs()`'s branch for an `identity_shared_across_units` adapter
        (see that method's own comment). `scan_scores` groups every
        discovered unit by its own compound identity and ranks each
        group independently, so this correctly handles a directory
        holding more than one distinct GOLD compound's sibling files,
        not just the single-compound case.
        """

        records, failures = self.adapter.scan_scores(docking_units)
        for failure in failures:
            self._skip(failure.docking_file.name, failure.message)

        matching = [r for r in records if r.pose == self.pose]
        total = len(matching)
        for idx, record in enumerate(matching, 1):
            identifier = record.identifier
            dock = DockingUnit(path=record.docking_file, entry_index=None)
            lig, ligand_source = self._resolve_ligand(record.docking_file, identifier)

            if (
                self.matcher is not None
                and lig is None
                and self.mode != BuildMode.VISUALIZATION
            ):
                self._skip(
                    record.docking_file.name,
                    f"(identifier '{identifier}') no matching reference "
                    f"ligand found in '{self.matcher.directory}'.",
                )
                continue

            if self._missing_md_chemistry(lig):
                self._skip(
                    record.docking_file.name,
                    f"(identifier '{identifier}') --mode md needs reference "
                    f"chemistry, but no -l/--ligand-dir was given and no "
                    f"'{identifier}.sdf'/'{identifier}.mol2' sits beside the "
                    f"docking file.",
                )
                continue

            logger.info(
                "Processing %d/%d | %s -> %s (ligand_source=%s)", idx, total,
                record.docking_file.name, lig.name if lig else "None", ligand_source,
            )

            try:
                result = loader.load(
                    self.rec, dock, lig, self.pose,
                    mode=self.mode,
                    include_hetatm=self.include_hetatm,
                    adapter=self.adapter,
                )
            except Exception as exc:
                self._skip(record.docking_file.name, f"(pose {self.pose}) {exc}")
                continue

            result.ligand_source = ligand_source
            yield result


@dataclass(slots=True)
class ParserResult:
    protein: Protein; docking_pose: DockingPose; ligand: Optional[Ligand]
    identifier: str; pose_number: int; visualization_mode: bool
    receptor_file: Path; docking_file: Path; ligand_file: Optional[Path]
    #
    # Provenance-only mirror of the `DockingUnit.entry_index` this
    # result was built from -- `None` for every file-backed engine
    # (unchanged today). Never read by reconstruction/PLIP/fingerprint
    # logic downstream; exists purely so a future container-backed
    # engine's output stays traceable to its exact source entry.
    #
    container_entry: Optional[int] = None
    #
    # DD-263: which resolution tier supplied `ligand_file` -- the same
    # vocabulary `interactions` writes to its summary's `ligand_source`
    # column ("explicit_ligand", "ligand_directory", "ligand_colocated",
    # "docking_pose", "none"). Set by the caller that resolved it.
    #
    ligand_source: str = "none"


# ==========================================================
# Convenience Functions
# ==========================================================

def load_single(
    rec: Path, dock: Path, lig: Optional[Path], pose: int,
    mode: BuildMode = BuildMode.AUTO, include_hetatm: bool = False, adapter=None,
) -> ParserResult:
    return StructureLoader().load(rec, dock, lig, pose, mode=mode, include_hetatm=include_hetatm, adapter=adapter)

def load_batch(
    rec: Path, dock_dir: Path, lig_dir: Optional[Path], pose: int,
    mode: BuildMode = BuildMode.AUTO, include_hetatm: bool = False, adapter=None,
) -> Iterator[ParserResult]:
    return BatchLoader(rec, dock_dir, lig_dir, pose, mode=mode, include_hetatm=include_hetatm, adapter=adapter).jobs()

def match_ligand(dock: Path, lig_dir: Path) -> Optional[Path]:
    return DirectoryMatcher(lig_dir).find(dock)
