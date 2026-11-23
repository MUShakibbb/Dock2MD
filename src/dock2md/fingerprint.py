"""
fingerprint.py

Residue-level, interaction-type-aware protein-ligand interaction
fingerprints for Dock2MD.

Responsibilities
----------------
* The canonical feature-key format (one builder, used everywhere)
* The `InteractionFingerprint` data model
* Binary Jaccard similarity between two fingerprints

Deliberately does NOT read CSVs, write CSVs, or know anything about
PLIP, PubChem, or reconstruction -- this module is pure, dependency-
free fingerprint math and representation. See `fingerprint_dataset.py`
for I/O and cross-validation against the normalized interaction
dataset, and `fingerprint_engine.py` for CLI orchestration.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass, field
from typing import Optional

from .exceptions import FingerprintDatasetError

# ==========================================================
# Feature Key
# ==========================================================


# The interaction_type values Dock2MD's PLIP normalization layer
# (plip_runner.py) actually produces -- see its "PLIP category ->
# Dock2MD interaction_type" mapping table. A fingerprint feature is
# only ever built from one of these; anything else (a spelling
# variant like 'hbond', 'pi-stack', 'hydrophobic_contact', or a typo)
# is a dataset-integrity error, not silently accepted or normalized
# here -- normalization already happened once, upstream, on purpose.
KNOWN_INTERACTION_TYPES = frozenset({
    "hydrogen_bond",
    "hydrophobic",
    "pi_stacking",
    "pi_cation",
    "salt_bridge",
    "halogen_bond",
    "water_bridge",
    "metal_complex",
})

# Blank/whitespace-only chain IDs are real (some receptors simply
# don't assign one) and must not silently collapse into an empty-
# string feature key, which would be ambiguous to parse back and easy
# to confuse with a genuinely missing field. One explicit, documented
# placeholder is used instead.
BLANK_CHAIN_PLACEHOLDER = "_"


def build_geometry_index(
    measurements: "list[tuple[str, Optional[float], Optional[float]]]",
) -> tuple[tuple[str, tuple[tuple[Optional[float], Optional[float]], ...]], ...]:
    """
    DD-179: group `(feature_key, distance, angle)` triples into the sorted,
    hashable shape `InteractionFingerprint.geometry` holds.

    The one place this grouping is defined, so the live path
    (`build_query_fingerprint`, from interaction records) and the offline
    path (`build_fingerprints`, from interactions.csv rows) cannot drift into
    two different notions of the same fingerprint's geometry. Sorting keeps
    the fingerprint deterministic, which matters because it is serialized
    into resume state and compared across runs.

    A triple whose distance AND angle are both absent is dropped: it carries
    no geometry, and keeping it would make "no measurement" indistinguishable
    from "measured as nothing".
    """

    grouped: dict[str, list[tuple[Optional[float], Optional[float]]]] = {}
    for feature_key, distance, angle in measurements:
        if distance is None and angle is None:
            continue
        grouped.setdefault(feature_key, []).append((distance, angle))
    return tuple(
        (key, tuple(sorted(values, key=lambda m: (m[0] is None, m[0] or 0.0))))
        for key, values in sorted(grouped.items())
    )


def canonical_feature_key(
    protein_chain: str,
    protein_resname: str,
    protein_resnum: int,
    interaction_type: str,
) -> str:
    """
    The one canonical fingerprint feature-key builder -- every module
    that needs a feature key calls this, rather than constructing the
    string independently.

    Format: "{chain}:{resname}{resnum}:{interaction_type}"
    e.g. "A:PHE295:hydrogen_bond".

    DD-191: `chain` and `resname` are normalized to UPPERCASE. The key is
    an identity -- "A:TRP286:pi_stacking" and "A:trp286:pi_stacking" must
    be the same feature, not two that silently fail to match and score a
    real interaction as absent (confirmed: unnormalized, they compared
    unequal and any Jaccard-based similarity between them was 0.0 instead
    of the correct 1.0). PLIP's own casing is uppercase in practice --
    confirmed empirically across all 21 real DEKOIS targets' frozen
    `interactions.csv` (chain and resname columns, ~15 distinct residue
    names each), zero non-uppercase values found -- so this is closing a
    real gap the same shape as DD-185's identifier-casing defects, not
    working around live mixed-case data. `interaction_type` is NOT
    touched: it is drawn exclusively from `KNOWN_INTERACTION_TYPES`
    (validated below), an internal vocabulary this project defines and
    controls, not an external string with its own casing history.

    A PDB insertion code is part of the residue number (DD-351):
    `protein_resnum` is an int for an ordinary residue and a string such
    as "60D" for an insertion-coded one, giving "H:TRP60D:hydrophobic".
    PLIP itself cannot read an insertion code (DD-350: it rewrote every
    such residue to number 0, merging e.g. thrombin's Tyr60A and Tyr184A
    into `H:TYR0`); `plip_runner.plip_safe_residue_numbers` works around
    that and restores the real identity before a record reaches here.
    Keys of receptors without insertion codes are unchanged.

    Raises `FingerprintDatasetError` for an `interaction_type` outside
    `KNOWN_INTERACTION_TYPES` -- an unrecognized type is far more
    likely a spelling variant or upstream regression than a new,
    intentionally-unmapped PLIP category, and silently accepting it
    would let a typo silently fragment what should be one feature.
    """

    if interaction_type not in KNOWN_INTERACTION_TYPES:
        raise FingerprintDatasetError(
            f"Unrecognized interaction_type '{interaction_type}'. "
            f"Expected one of: {sorted(KNOWN_INTERACTION_TYPES)}.",
            fix_suggestion=(
                "If this is a genuinely new PLIP category, add it to "
                "plip_runner.py's normalization mapping AND to "
                "fingerprint.py's KNOWN_INTERACTION_TYPES; if it's a "
                "spelling variant or typo, fix the source data."
            ),
        )

    chain = protein_chain.strip() if protein_chain else ""
    chain = chain if chain else BLANK_CHAIN_PLACEHOLDER
    chain = chain.upper()
    resname = protein_resname.upper()

    return f"{chain}:{resname}{normalize_residue_number(protein_resnum)}:{interaction_type}"


def canonical_atom_feature_key(
    protein_chain: str,
    protein_resname: str,
    protein_resnum: int,
    protein_atom: str,
    ligand_atom: str,
    interaction_type: str,
) -> str:
    """
    DD-204: the atom-resolved sibling of `canonical_feature_key`.

    Format: "{chain}:{resname}{resnum}:{protein_atom}-{ligand_atom}:{type}"
    e.g. "A:ARG176:NH1-N3:hydrogen_bond".

    ADDITIVE, and deliberately so. `canonical_feature_key` has ~40
    references across six modules and its format is load-bearing for
    Jaccard similarity, retention comparison, the ranking fingerprints
    and the frozen DEKOIS corpus -- so this does not change it, it sits
    beside it. Residue-level features keep behaving byte for byte as
    before.

    It exists because a residue-level key cannot express an
    experimentally pre-registered interaction. Two hydrogen bonds from
    the SAME residue to DIFFERENT ligand atoms -- Arg176's NH2 to a
    carbonyl and its NH1 to a ring nitrogen, say -- collapse to one
    feature, so a run can lose one of them entirely and still report
    unchanged occupancy for that residue.

    Normalization mirrors `canonical_feature_key` exactly (uppercase
    chain and resname, validated interaction type) so the two keys agree
    about identity wherever they overlap. Atom names are uppercased for
    the same reason: they are an identity, and 'NH1' and 'nh1' must not
    be two features that silently fail to match.
    """

    base = canonical_feature_key(
        protein_chain, protein_resname, protein_resnum, interaction_type,
    )
    chain_res, _, itype = base.rpartition(":")
    p_atom = (protein_atom or "").strip().upper() or "?"
    l_atom = (ligand_atom or "").strip().upper() or "?"
    return f"{chain_res}:{p_atom}-{l_atom}:{itype}"


# ==========================================================
# Residue Identity (for feature-policy residue filtering)
# ==========================================================


# Shared with retention.py's `parse_feature_key` (imported from here,
# not redefined there) -- residue names are always alphabetic (PHE,
# TRP, LIG, ...); the residue number is a maximal, optionally
# '-'-signed trailing digit run. Non-greedy resname capture + greedy
# anchored digit-suffix capture is what makes the resname/resnum split
# unambiguous for any real residue name.
#
# DD-351: the number may end in ONE letter, a PDB insertion code ("60D").
# Every key that matched before still matches and splits the same way.
_RESIDUE_PATTERN = re.compile(r"^(.+?)(-?\d+[A-Za-z]?)$")

_RESIDUE_NUMBER_PATTERN = re.compile(r"^(-?\d+)([A-Za-z]?)$")


def normalize_residue_number(value) -> "int | str":
    """
    A residue number as this package carries it (DD-351): an `int` for an
    ordinary residue, and the string "60D" (number, then the insertion code
    in uppercase) for an insertion-coded one. Accepts an int or the text of
    either form. Raises `FingerprintDatasetError` for anything else.
    """

    if isinstance(value, int) and not isinstance(value, bool):
        return value
    match = _RESIDUE_NUMBER_PATTERN.match(str(value).strip())
    if match is None:
        raise FingerprintDatasetError(
            f"Malformed residue number {value!r}: expected an integer, "
            "optionally followed by one insertion-code letter (e.g. '60D')."
        )
    number, icode = match.groups()
    return f"{int(number)}{icode.upper()}" if icode else int(number)


def residue_number_sort_key(value) -> tuple[int, str]:
    """(number, insertion code) -- orders 60 < 60A < 60B < 61."""

    match = _RESIDUE_NUMBER_PATTERN.match(str(value).strip())
    if match is None:
        raise FingerprintDatasetError(f"Malformed residue number {value!r}.")
    return int(match.group(1)), match.group(2).upper()


@dataclass(frozen=True, slots=True)
class ResidueIdentity:
    """
    A bare residue identity (no interaction type) -- used only for
    `--residues`/`--exclude-residues` filtering, never for the
    canonical feature key itself. Deliberately a separate type from
    `retention.FeatureIdentity`: a residue filter has no interaction-
    type component to fake, so it is never routed through
    `parse_feature_key`.
    """

    chain: str
    resname: str
    #: int, or "60D" for an insertion-coded residue (DD-351).
    resnum: "int | str"

    def __str__(self) -> str:
        return f"{self.chain}:{self.resname}{self.resnum}"


def parse_residue_key(token: str) -> ResidueIdentity:
    """
    Parse one `--residues`/`--exclude-residues` CLI token (e.g.
    'A:PHE295', '_:PHE100') into a `ResidueIdentity`.

    Canonicalizes case (chain/resname uppercased -- real PDB/PLIP
    residue names and chain IDs are always uppercase in practice, and
    `canonical_feature_key` never itself normalizes case, so this
    makes filter input robust without changing that convention).

    Leading/trailing whitespace is stripped; internal whitespace
    (e.g. 'A : PHE295') is rejected, not repaired. A residue-number-
    only token (e.g. 'A:295') is rejected -- ambiguous, and
    inconsistent with the canonical feature-key format, which always
    requires a residue name. An insertion code is written after the
    number, 'H:TRP60D' (DD-351).

    Raises `FingerprintDatasetError` for any malformed token.
    """

    text = token.strip()
    parts = text.split(":")

    if len(parts) != 2:
        raise FingerprintDatasetError(
            f"Malformed residue key {token!r}: expected exactly one "
            "':'-separated chain:residue pair, e.g. 'A:PHE295'."
        )

    chain, residue_part = parts

    if any(ch.isspace() for ch in chain) or any(ch.isspace() for ch in residue_part):
        raise FingerprintDatasetError(
            f"Malformed residue key {token!r}: internal whitespace is "
            "not permitted."
        )

    if not chain:
        raise FingerprintDatasetError(
            f"Malformed residue key {token!r}: chain segment is empty "
            f"(a blank chain must use the placeholder "
            f"{BLANK_CHAIN_PLACEHOLDER!r}, never an empty string)."
        )

    match = _RESIDUE_PATTERN.match(residue_part)

    if match is None:
        raise FingerprintDatasetError(
            f"Malformed residue key {token!r}: residue segment "
            f"{residue_part!r} does not end in a residue number."
        )

    resname, resnum_text = match.groups()

    if resname.isdigit():
        raise FingerprintDatasetError(
            f"Malformed residue key {token!r}: residue segment "
            f"{residue_part!r} has no residue name, only a number."
        )

    canonical_chain = chain if chain == BLANK_CHAIN_PLACEHOLDER else chain.upper()

    return ResidueIdentity(
        chain=canonical_chain,
        resname=resname.upper(),
        resnum=normalize_residue_number(resnum_text),
    )


# ==========================================================
# Feature Policy (fingerprint-construction filtering)
# ==========================================================


def _canonical_types_segment(interaction_types: frozenset[str]) -> str:
    if interaction_types == frozenset(KNOWN_INTERACTION_TYPES):
        return "*"
    return ",".join(sorted(interaction_types))


def _canonical_residues_segment(residue_mode: str, residues: frozenset[ResidueIdentity]) -> str:
    if residue_mode == "unrestricted":
        return "*"
    body = ",".join(sorted(str(r) for r in residues))
    return f"!{body}" if residue_mode == "exclude" else body


@dataclass(frozen=True, slots=True)
class FeaturePolicy:
    """
    The EFFECTIVE fingerprint feature-construction policy: which
    interaction types and which residues are allowed to contribute a
    feature. Represents the resolved outcome, never the CLI syntax
    that produced it -- an include-list and an equivalent exclude-list
    (for interaction types, a closed universe) resolve to the same
    `interaction_types` set and therefore the same `policy_string`/
    `policy_id`.

    Residues are an OPEN universe (unlike interaction types): there is
    no fixed "all possible residues" to resolve an exclude-list
    against ahead of time, so `residue_mode` is retained explicitly.
    An include-mode and an exclude-mode policy are never considered
    equivalent, even if they happen to name the same residues.

    Self-validating: this dataclass must never represent an invalid
    policy, since `policy_string`/`policy_id` become scientific
    provenance written to CSV output. `resolve_feature_policy()` (see
    utils.py) is the CLI/config-facing normalization factory that
    constructs one of these from raw include/exclude arguments; this
    class enforces the invariants regardless of caller.
    """

    interaction_types: frozenset[str]
    residue_mode: str
    residues: frozenset[ResidueIdentity]

    def __post_init__(self) -> None:
        if not self.interaction_types:
            raise FingerprintDatasetError(
                "FeaturePolicy.interaction_types must not be empty -- a "
                "policy that can never match any feature is not valid."
            )

        unknown_types = self.interaction_types - KNOWN_INTERACTION_TYPES
        if unknown_types:
            raise FingerprintDatasetError(
                f"FeaturePolicy.interaction_types contains unrecognized "
                f"type(s) {sorted(unknown_types)!r}; expected a subset of "
                f"{sorted(KNOWN_INTERACTION_TYPES)!r}."
            )

        if self.residue_mode not in ("unrestricted", "include", "exclude"):
            raise FingerprintDatasetError(
                "FeaturePolicy.residue_mode must be one of 'unrestricted', "
                f"'include', 'exclude' -- got {self.residue_mode!r}."
            )

        if self.residue_mode == "unrestricted" and self.residues:
            raise FingerprintDatasetError(
                "FeaturePolicy.residue_mode is 'unrestricted' but "
                "residues is non-empty -- unrestricted must carry no "
                "residue set."
            )

        if self.residue_mode in ("include", "exclude") and not self.residues:
            raise FingerprintDatasetError(
                f"FeaturePolicy.residue_mode is {self.residue_mode!r} but "
                "residues is empty -- an include/exclude policy must name "
                "at least one residue."
            )

        non_residue_members = [
            r for r in self.residues if not isinstance(r, ResidueIdentity)
        ]
        if non_residue_members:
            raise FingerprintDatasetError(
                "FeaturePolicy.residues must contain only ResidueIdentity "
                f"instances -- found {len(non_residue_members)} invalid "
                "member(s)."
            )

    @property
    def policy_string(self) -> str:
        """
        Deterministic, human-readable canonical policy grammar:
        'types=<* | sorted,comma-joined>;residues=<* | sorted,comma-
        joined | !sorted,comma-joined>'. Independent of CLI input
        order or duplicate values -- a pure function of the already-
        resolved, already-validated fields.
        """
        types_segment = _canonical_types_segment(self.interaction_types)
        residues_segment = _canonical_residues_segment(self.residue_mode, self.residues)
        return f"types={types_segment};residues={residues_segment}"

    @property
    def policy_id(self) -> str:
        """
        Deterministic 'fp_<12 hex>' identifier: SHA-256 (never Python's
        randomized `hash()`) over the UTF-8 encoding of `policy_string`
        itself, truncated to 12 hex characters (48 bits) -- ample for
        the realistic corpus of distinct, user-authored policies any
        one project will ever generate.
        """
        digest = hashlib.sha256(self.policy_string.encode("utf-8")).hexdigest()
        return f"fp_{digest[:12]}"

    @staticmethod
    def default() -> "FeaturePolicy":
        """Today's behavior: all known interaction types, unrestricted residues."""
        return FeaturePolicy(
            interaction_types=frozenset(KNOWN_INTERACTION_TYPES),
            residue_mode="unrestricted",
            residues=frozenset(),
        )


# ==========================================================
# Feature Schema (matrix column vocabulary + ordering contract)
# ==========================================================


class FeatureSpaceMode:
    """
    Controlled vocabulary for a matrix export's feature-space mode --
    never free-form prose (this becomes provenance in the run
    manifest).

    OBSERVED: the matrix's columns are the sorted union of whatever
    features the fingerprints actually being exported contain --
    today's existing, unchanged `write_matrix_csv` behavior.
    Exploratory/descriptive use: the vocabulary is a property of THIS
    dataset, not reusable as-is against a different one.

    FIXED: the matrix's columns are a deterministic, externally
    supplied (or previously-generated and saved) vocabulary, reused
    as-is regardless of what this particular dataset happens to
    observe -- the same frozen feature space a later dataset (a
    validation/test/external set) can also be built against, which is
    what makes ML feature vectors comparable across runs.
    """

    OBSERVED = "observed"
    FIXED = "fixed"


@dataclass(frozen=True, slots=True)
class FeatureSchema:
    """
    A deterministic, ordered canonical feature vocabulary -- the exact
    column set (and column order) a dense binary matrix is built
    against.

    `features` is always stored in one canonical order (ascending
    sort of the canonical feature-key strings) regardless of how it
    was constructed or read from disk -- `schema_id` is therefore a
    pure function of the feature SET alone, never of incidental file/
    construction order, which is what makes a schema saved from one
    dataset safely reusable against another.

    Deliberately does not itself know about `InteractionFingerprint`,
    CSV I/O, or FeaturePolicy compatibility -- see
    `fingerprint_dataset.py` for schema CSV I/O and the compatibility
    gate applied at matrix-export time.
    """

    features: tuple[str, ...]
    mode: str

    def __post_init__(self) -> None:
        if not self.features:
            raise FingerprintDatasetError(
                "FeatureSchema.features must not be empty."
            )

        if len(set(self.features)) != len(self.features):
            raise FingerprintDatasetError(
                "FeatureSchema.features must not contain duplicates."
            )

        if tuple(self.features) != tuple(sorted(self.features)):
            raise FingerprintDatasetError(
                "FeatureSchema.features must already be in canonical "
                "(ascending sorted) order -- construct via "
                "FeatureSchema.from_fingerprints() or sort the supplied "
                "feature list before constructing one directly."
            )

        if self.mode not in (FeatureSpaceMode.OBSERVED, FeatureSpaceMode.FIXED):
            raise FingerprintDatasetError(
                "FeatureSchema.mode must be 'observed' or 'fixed' -- got "
                f"{self.mode!r}."
            )

    @property
    def schema_id(self) -> str:
        """
        Deterministic 'schema_<12 hex>' identifier: SHA-256 over the
        newline-joined, already-canonically-ordered feature list --
        same algorithm family as FeaturePolicy.policy_id/
        FeatureRequirement.requirement_policy_id, with its own 'schema_'
        namespace prefix. Depends only on WHICH features are present,
        never on `mode` -- an observed schema and a fixed schema built
        from the identical feature set are the same schema by this id,
        by design (mode is provenance about how the schema was
        obtained, not part of its identity).
        """
        digest = hashlib.sha256("\n".join(self.features).encode("utf-8")).hexdigest()
        return f"schema_{digest[:12]}"

    @staticmethod
    def from_fingerprints(fingerprints: list["InteractionFingerprint"]) -> "FeatureSchema":
        """The OBSERVED schema: the sorted union of every feature actually present."""
        vocabulary = sorted({feature for fp in fingerprints for feature in fp.features})
        if not vocabulary:
            raise FingerprintDatasetError(
                "Cannot derive an observed FeatureSchema: no fingerprint in "
                "this set has any feature (every fingerprint is empty)."
            )
        return FeatureSchema(features=tuple(vocabulary), mode=FeatureSpaceMode.OBSERVED)


def require_matching_feature_policy(
    query: InteractionFingerprint,
    reference: InteractionFingerprint,
) -> None:
    """
    The feature-policy counterpart to `require_matching_chemistry_basis`:
    two fingerprints built under different feature policies (different
    interaction-type/residue filtering) must not be silently compared
    -- their feature universes are not the same thing, so a Jaccard
    similarity or retention fraction between them would be
    scientifically ambiguous with no way for a reader of the CSV to
    know it happened.
    """

    if query.feature_policy_id == reference.feature_policy_id:
        return

    raise FingerprintDatasetError(
        "Cannot compare fingerprints built under different feature "
        f"policies: query '{query.identifier}' pose {query.pose} is "
        f"'{query.feature_policy}' ({query.feature_policy_id}), "
        f"reference '{reference.identifier}' pose {reference.pose} is "
        f"'{reference.feature_policy}' ({reference.feature_policy_id})."
    )


# ==========================================================
# Fingerprint Model
# ==========================================================


# ==========================================================
# DD-207 -- author-declared acceptance bands
# ==========================================================
#
# Lives here rather than in interaction_profile.py because
# `InteractionFingerprint.constraints` is annotated with it, and the
# report round-trip resolves that annotation at RUNTIME via
# `typing.get_type_hints`. A TYPE_CHECKING-only import satisfies the
# type checker and then raises NameError there, so the name has to be
# genuinely importable from this module -- and interaction_profile.py
# already imports from here, so it cannot be the owner without a cycle.
#
@dataclass(frozen=True)
class GeometricBand:
    """One author-declared acceptance band, e.g. `<=3.2` or `2.7-3.1`.

    Frozen and comparable so a fingerprint carrying bands stays hashable,
    the same discipline `InteractionFingerprint.geometry` follows.
    """

    lower: Optional[float]
    upper: Optional[float]
    lower_inclusive: bool
    upper_inclusive: bool
    text: str

    def accepts(self, value: Optional[float]) -> bool:
        """True when `value` falls inside the band.

        `None` -- the quantity could not be measured -- is NOT accepted.
        This is the opposite of `geometry_quality`'s convention, and
        deliberately so: for a GRADE, unknown means full marks so an older
        dataset is not penalized for missing data; for a REQUIREMENT,
        unknown means unmet, because reporting a criterion as satisfied
        when it was never evaluated is the silent-pass trap DD-206 exists
        to prevent.
        """

        if value is None:
            return False
        if self.lower is not None:
            if value < self.lower or (value == self.lower and not self.lower_inclusive):
                return False
        if self.upper is not None:
            if value > self.upper or (value == self.upper and not self.upper_inclusive):
                return False
        return True


@dataclass(frozen=True, slots=True)
class InteractionFingerprint:
    """
    One compound/pose's residue-interaction fingerprint.

    `features` is a `frozenset` of canonical feature keys -- a sparse
    representation, not a dense binary vector: a large library's
    fingerprints are cheap to hold this way (a few dozen short strings
    each) without depending on, or even knowing, the global feature
    vocabulary. A dense 0/1 vector is only ever materialized on
    export, against a vocabulary computed from the fingerprints
    actually being exported together (see fingerprint_dataset.py).

    Both the dataclass and `features` are immutable (`frozen=True`,
    `frozenset`) -- a fingerprint, once built, cannot be silently
    mutated by downstream comparison/export code.

    An empty `features` set is a valid, real fingerprint (a compound
    PLIP legitimately found zero interactions for) -- it is NOT how a
    failed compound is represented. Failed compounds never get an
    `InteractionFingerprint` at all; see fingerprint_dataset.py's
    handling of the processing-summary CSV.
    """

    identifier: str
    pose: int
    #
    # Generic docking-score provenance, replacing the former Vina-only
    # `vina_score` field (the second-engine checkpoint's schema
    # migration). `score_value` keeps no default (same position/
    # requiredness `vina_score` always had); the other four default to
    # `None` so existing/synthetic construction that only cares about
    # the score value itself needs no changes -- only populated for
    # real, production-built fingerprints (see fingerprint_dataset.py).
    #
    score_value: Optional[float]
    features: frozenset[str]
    #
    # Provenance (see utils.ChemistryBasis/LigandSource). chemistry_basis
    # is always known and required -- every InteractionRecord/
    # ProcessingSummaryRecord a fingerprint could be built from always
    # carries one. ligand_source stays Optional: legacy datasets predating
    # this field, or a source dataset that genuinely doesn't record one,
    # have nothing honest to put here.
    #
    chemistry_basis: str
    ligand_source: Optional[str] = None
    docking_engine: Optional[str] = None
    score_name: Optional[str] = None
    score_direction: Optional[str] = None
    score_units: Optional[str] = None
    #
    # Feature-policy provenance (see FeaturePolicy above). Required,
    # keyword-only (ordering forces this, since `ligand_source` above
    # already has a default) -- every fingerprint `build_fingerprints`
    # constructs is built under exactly one FeaturePolicy, and that
    # provenance must never be left blank, same discipline as
    # chemistry_basis.
    #
    feature_policy_id: str = field(kw_only=True)
    feature_policy: str = field(kw_only=True)
    #
    # DD-179: the GEOMETRY behind each feature key -- `((feature_key,
    # ((distance, angle), ...)), ...)`, sorted, so the whole fingerprint
    # stays hashable and comparable exactly as before.
    #
    # One feature key can carry several measurements: two hydrogen bonds to
    # the same residue collapse to one key, and DD-179's approved rule is to
    # grade on the BEST of them rather than an arbitrary first.
    #
    # Empty by default and empty for every fingerprint built before this
    # field existed. Empty means "geometry unknown", never "bad geometry" --
    # `geometry_quality` degrades to the literature range rather than
    # scoring 0, so an older dataset ranks as it always did instead of
    # silently penalizing every compound in it.
    #
    geometry: tuple[tuple[str, tuple[tuple[Optional[float], Optional[float]], ...]], ...] = ()
    #
    # DD-207: author-declared acceptance BANDS, `((feature_key, distance_band,
    # angle_band), ...)`, sorted, so a fingerprint carrying them stays
    # hashable exactly as `geometry` does.
    #
    # Only a curated profile ever populates this, and only for the rows that
    # declared a band -- a presence-only profile leaves it empty and is
    # therefore indistinguishable downstream from a DD-205 profile.
    #
    # This is NOT geometry. `geometry` above records what was MEASURED;
    # this records what the author will ACCEPT. The distinction is the whole
    # reason bands are legal on a curated reference while DD-179's grading
    # is not (DD-206): grading needs a measurement, a criterion does not.
    #
    constraints: tuple[tuple[str, Optional[GeometricBand], Optional[GeometricBand]], ...] = ()

    def constraint_for(
        self, feature_key: str
    ) -> tuple[Optional[GeometricBand], Optional[GeometricBand]]:
        """The `(distance_band, angle_band)` declared for one feature key;
        `(None, None)` when this fingerprint declares no band for it."""

        for key, distance, angle in self.constraints:
            if key == feature_key:
                return distance, angle
        return None, None

    def geometry_for(
        self, feature_key: str
    ) -> tuple[tuple[Optional[float], Optional[float]], ...]:
        """Every `(distance, angle)` measured for one feature key; empty if
        this fingerprint carries no geometry for it."""

        for key, measurements in self.geometry:
            if key == feature_key:
                return measurements
        return ()

    def __post_init__(self) -> None:
        if not self.feature_policy_id or not str(self.feature_policy_id).strip():
            raise FingerprintDatasetError(
                "InteractionFingerprint.feature_policy_id must not be "
                "blank."
            )

        if not self.feature_policy or not str(self.feature_policy).strip():
            raise FingerprintDatasetError(
                "InteractionFingerprint.feature_policy must not be blank."
            )

        expected_id = f"fp_{hashlib.sha256(self.feature_policy.encode('utf-8')).hexdigest()[:12]}"
        if self.feature_policy_id != expected_id:
            raise FingerprintDatasetError(
                f"InteractionFingerprint feature_policy_id/feature_policy "
                f"mismatch for identifier '{self.identifier}' pose "
                f"{self.pose}: feature_policy_id={self.feature_policy_id!r} "
                f"does not match the hash of feature_policy="
                f"{self.feature_policy!r} (expected {expected_id!r})."
            )

    @property
    def feature_count(self) -> int:
        return len(self.features)

    @property
    def key(self) -> tuple[str, int]:
        """Primary fingerprint identity: identifier + pose."""
        return (self.identifier, self.pose)


def require_matching_chemistry_basis(
    query: InteractionFingerprint,
    reference: InteractionFingerprint,
) -> None:
    """
    The one shared provenance gate for every fingerprint-to-fingerprint
    comparison (comparison.csv, screening.csv, retention_detail.csv):
    reject comparing a `reference_chemistry` fingerprint against a
    `heavy_atom` one.

    Not because either analysis tier is individually invalid -- PLIP
    can process either -- but because their scientific chemistry basis
    differs, and empirical testing found a real, silent divergence
    case between them (see the MD-vs-heavy-atom audit). A mismatched
    comparison would be scientifically ambiguous with no way for a
    reader of the CSV to know it happened. Matching bases (including
    heavy_atom vs heavy_atom, for internal/programmatic use -- no
    public command produces heavy_atom fingerprints yet) are always
    allowed. There is deliberately no override flag yet: heavy-atom
    analysis is not exposed publicly, so there is no legitimate
    current need for one; it belongs with that tier's own design.
    """

    if query.chemistry_basis == reference.chemistry_basis:
        return

    raise FingerprintDatasetError(
        "Cannot compare fingerprints built on different chemistry "
        f"bases: query '{query.identifier}' pose {query.pose} is "
        f"'{query.chemistry_basis}', reference '{reference.identifier}' "
        f"pose {reference.pose} is '{reference.chemistry_basis}'."
    )


# ==========================================================
# Similarity
# ==========================================================


def jaccard_similarity(a: frozenset[str], b: frozenset[str]) -> float:
    """
    Binary Jaccard (== Tanimoto for binary sets) similarity between
    two fingerprints' feature sets.

    Edge-case policy (documented, not incidental):
      * both empty            -> 1.0 (two ligands with no detected
                                  receptor interactions are, by this
                                  metric, identical to each other, not
                                  incomparable or maximally different)
      * exactly one empty      -> 0.0 (no shared feature is possible)
      * identical non-empty    -> 1.0
      * disjoint (non-empty)   -> 0.0

    This is a set-based protein-interaction-pattern similarity, not an
    RDKit/cheminformatics molecular fingerprint -- no molecular
    fingerprint library is used or needed here.
    """

    if not a and not b:
        return 1.0

    if not a or not b:
        return 0.0

    intersection = len(a & b)
    union = len(a | b)

    return intersection / union
