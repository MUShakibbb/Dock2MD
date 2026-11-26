"""
retention.py

Reference interaction retention analysis for Dock2MD's fingerprint
subsystem: how much of a selected reference fingerprint's interaction
pattern survives in each query fingerprint, at three granularities --
exact feature, residue, and per-interaction-type category.

Pure math/model module, exactly like fingerprint.py's charter: no CSV
I/O, no PLIP knowledge. See retention_dataset.py for I/O.
`fingerprint.py`/`fingerprint_dataset.py` are unmodified and frozen;
this is a new, additive layer built on top of their public API
(`InteractionFingerprint`, `KNOWN_INTERACTION_TYPES`,
`jaccard_similarity`), not a fork of it.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import hashlib
import logging
from dataclasses import dataclass
from typing import Optional

from .exceptions import FingerprintDatasetError
from .fingerprint import (
    BLANK_CHAIN_PLACEHOLDER,
    KNOWN_INTERACTION_TYPES,
    FeaturePolicy,
    FeatureSchema,
    InteractionFingerprint,
    ResidueIdentity,
    jaccard_similarity,
    require_matching_chemistry_basis,
    require_matching_feature_policy,
)
from .fingerprint import _RESIDUE_PATTERN, normalize_residue_number  # shared with parse_residue_key; not redefined here

logger = logging.getLogger(__name__)

# Fixed, documented column/iteration order for the 8 interaction
# types -- deliberately the order they're listed in the project's own
# normalization mapping (plip_runner.py) and design report, not
# `sorted(KNOWN_INTERACTION_TYPES)`'s alphabetical order, so compact
# CSV columns read in a stable, intentional sequence.
INTERACTION_TYPE_ORDER: tuple[str, ...] = (
    "hydrogen_bond",
    "hydrophobic",
    "pi_stacking",
    "pi_cation",
    "salt_bridge",
    "halogen_bond",
    "water_bridge",
    "metal_complex",
)

assert frozenset(INTERACTION_TYPE_ORDER) == KNOWN_INTERACTION_TYPES


# ==========================================================
# Centralized Feature-Key Parsing
# ==========================================================


@dataclass(frozen=True, slots=True)
class FeatureIdentity:
    """The decoded identity behind one canonical feature-key string."""

    chain: str
    resname: str
    #: int, or "60D" for an insertion-coded residue (DD-351).
    resnum: "int | str"
    interaction_type: str

    @property
    def residue_key(self) -> str:
        """Canonical residue-only identity: '{chain}:{resname}{resnum}'."""
        return f"{self.chain}:{self.resname}{self.resnum}"


def parse_feature_key(feature: str) -> FeatureIdentity:
    """
    The one centralized canonical-feature-key parser/decoder. Every
    place in the retention subsystem that needs chain/resname/resnum/
    interaction_type from a feature string calls this -- never ad hoc
    `rsplit`/`startswith`/`endswith` on the raw string.

    Format (defined and frozen in fingerprint.py's
    `canonical_feature_key`, not redefined or altered here):

        "{chain}:{resname}{resnum}:{interaction_type}"

    e.g. "A:TRP286:pi_stacking", or "_:PHE100:hydrophobic" for the
    blank-chain placeholder.

    Negative residue numbers are supported: `canonical_feature_key`
    already produces e.g. "PHE-5" for `resnum=-5` (Python's default
    int-to-str includes the sign), and the trailing "-5" is still an
    unambiguous maximal signed-digit suffix.

    Raises `FingerprintDatasetError`, clearly, for:
      * not exactly 3 ':'-separated parts
      * an interaction_type outside `KNOWN_INTERACTION_TYPES`
      * an empty chain segment (a genuinely blank chain must use the
        `BLANK_CHAIN_PLACEHOLDER`, never serialize as empty)
      * a residue segment with no trailing digit run at all, or with
        nothing before that digit run (empty resname)

    One inherited ambiguity, not introduced here: because
    `canonical_feature_key` concatenates resname and resnum with no
    separator, a (hypothetical, non-standard) residue name that itself
    ends in digits is indistinguishable from a shorter resname plus a
    residue number. Real PLIP-reported residue names (standard amino
    acids, 'LIG', ...) are always purely alphabetic, so this doesn't
    arise in practice; it's a property of the frozen serialization
    format, not something this parser could resolve without changing
    that format.
    """

    parts = feature.split(":")

    if len(parts) != 3:
        raise FingerprintDatasetError(
            f"Malformed feature key {feature!r}: expected exactly 3 "
            "':'-separated parts (chain:residue:interaction_type), "
            f"found {len(parts)}."
        )

    chain, residue_part, interaction_type = parts

    if interaction_type not in KNOWN_INTERACTION_TYPES:
        raise FingerprintDatasetError(
            f"Malformed feature key {feature!r}: unrecognized "
            f"interaction_type {interaction_type!r}. Expected one of: "
            f"{sorted(KNOWN_INTERACTION_TYPES)}."
        )

    if not chain:
        raise FingerprintDatasetError(
            f"Malformed feature key {feature!r}: chain segment is "
            f"empty (a blank chain must serialize as the placeholder "
            f"{BLANK_CHAIN_PLACEHOLDER!r}, never an empty string)."
        )

    match = _RESIDUE_PATTERN.match(residue_part)

    if match is None:
        raise FingerprintDatasetError(
            f"Malformed feature key {feature!r}: residue segment "
            f"{residue_part!r} does not end in a residue number."
        )

    resname, resnum_text = match.groups()

    #
    # `_RESIDUE_PATTERN`'s non-greedy `(.+?)` always captures at least
    # one character, so a purely-numeric residue segment (e.g. "295",
    # no residue name at all) still "matches" -- with the regex simply
    # peeling off a leading digit or two as a nonsensical "resname".
    # Real residue names are never purely numeric, so this is the
    # actual malformed-input signal to check for, not `not resname`
    # (which this pattern can never produce).
    #
    if resname.isdigit():
        raise FingerprintDatasetError(
            f"Malformed feature key {feature!r}: residue segment "
            f"{residue_part!r} has no residue name, only a number."
        )

    return FeatureIdentity(
        chain=chain,
        resname=resname,
        resnum=normalize_residue_number(resnum_text),
        interaction_type=interaction_type,
    )


# ==========================================================
# Retention Model
# ==========================================================


@dataclass(frozen=True, slots=True)
class CategoryRetention:
    """
    One interaction type's retention within one query-vs-reference
    comparison.

    `retention` is `None` (not `0.0`) when `reference_count == 0` --
    there is nothing of that category in the reference to retain or
    lose, so a numeric ratio would be undefined, not "complete loss".
    """

    reference_count: int
    shared_count: int
    retention: Optional[float]


@dataclass(frozen=True, slots=True)
class RetentionComparison:
    """
    One query fingerprint's full retention comparison against one
    reference fingerprint -- exact-feature, residue, and per-category
    granularity, computed once by `compute_retention`.

    Immutable at the dataclass/frozenset level; `category_retention`
    is a plain `dict` (keyed by interaction_type, in
    `INTERACTION_TYPE_ORDER`) since `CategoryRetention` itself is
    already frozen -- not worth the extra ceremony of a read-only
    mapping wrapper for an internal, single-producer object.
    """

    query_identifier: str
    query_pose: int
    #
    # Generic docking-score provenance, replacing the former Vina-only
    # `query_vina_score` (the second-engine checkpoint's schema
    # migration) -- query-side only, mirroring the pre-existing
    # asymmetry (there was never a "reference_vina_score" either).
    #
    query_docking_engine: Optional[str]
    query_score_name: Optional[str]
    query_score_value: Optional[float]
    query_score_direction: Optional[str]
    query_score_units: Optional[str]

    reference_identifier: str
    reference_pose: int

    shared_features: frozenset[str]
    lost_reference_features: frozenset[str]
    gained_query_features: frozenset[str]

    shared_residues: frozenset[str]
    lost_reference_residues: frozenset[str]
    gained_query_residues: frozenset[str]

    query_feature_count: int
    reference_feature_count: int
    query_residue_count: int
    reference_residue_count: int

    jaccard_similarity: float
    reference_retention_fraction: Optional[float]
    residue_retention_fraction: Optional[float]

    category_retention: dict[str, CategoryRetention]


def compute_retention(
    query: InteractionFingerprint,
    reference: InteractionFingerprint,
    *,
    enforce_chemistry_basis: bool = True,
) -> RetentionComparison:
    """
    Compare one query fingerprint against one reference fingerprint.

    Residue identity is derived exclusively via `parse_feature_key(...)
    .residue_key` -- the one centralized decoder -- never independent
    string slicing. Per-category counts come from filtering each
    fingerprint's features by `parse_feature_key(...).interaction_type`
    the same way.

    `enforce_chemistry_basis` (DD-205) defaults to `True`, so every
    existing caller keeps the gate exactly as it was. It exists for one
    caller: a curated interaction profile
    (`interaction_profile.CURATED_PROFILE_CHEMISTRY_BASIS`), which is
    authored intent rather than a measurement. `require_matching_
    chemistry_basis` guards against comparing two different ANALYSIS
    TIERS, and a profile is not an analysis tier -- nothing was measured
    to produce it -- so the gate has nothing to compare and exempting it
    is the intent, not a loophole. The feature-POLICY gate below is never
    optional: a profile is built under `FeaturePolicy.default()`, the
    same policy candidates are built under, so it still applies and still
    passes. For a curated profile carrying blank-chain wildcards (`_:`),
    matched reference keys are counted against any matching query chain and
    `jaccard_similarity` is defined as `|shared_ref| / (|R| + |unmatched_Q|)`
    (bounded in `[0, 1]`; curated-profile ranking itself scores desired
    coverage via `reference_retention_fraction` / `curated_profile_coverage`).
    """

    if enforce_chemistry_basis:
        require_matching_chemistry_basis(query, reference)
    require_matching_feature_policy(query, reference)

    reference_identities = {f: parse_feature_key(f) for f in reference.features}
    query_identities = {f: parse_feature_key(f) for f in query.features}

    # DD-507: for curated interaction profiles (`chemistry_basis == 'curated_profile'`),
    # a blank-chain placeholder (`_:RES:type`) matches any chain carrying that
    # residue and interaction type, matching `templates/interaction_profile.csv`.
    # Non-curated references and exact-chain curated profiles keep exact set arithmetic.
    wildcard_prefix = f"{BLANK_CHAIN_PLACEHOLDER}:"
    use_curated_wildcard = (
        getattr(reference, "chemistry_basis", None) == "curated_profile"
        and any(f.startswith(wildcard_prefix) for f in reference.features)
    )
    if use_curated_wildcard:
        shared_set: set[str] = set()
        matched_query_set: set[str] = set()
        for ref_key, ref_ident in reference_identities.items():
            if ref_ident.chain == BLANK_CHAIN_PLACEHOLDER:
                hits = [
                    q_key for q_key, q_ident in query_identities.items()
                    if (q_ident.resname, q_ident.resnum, q_ident.interaction_type) == (
                        ref_ident.resname, ref_ident.resnum, ref_ident.interaction_type,
                    )
                ]
                if hits:
                    shared_set.add(ref_key)
                    matched_query_set.update(hits)
            elif ref_key in query.features:
                shared_set.add(ref_key)
                matched_query_set.add(ref_key)
        shared_features = frozenset(shared_set)
        lost_reference_features = reference.features - shared_features
        gained_query_features = query.features - matched_query_set

        reference_residues = {ident.residue_key for ident in reference_identities.values()}
        query_residues = {ident.residue_key for ident in query_identities.values()}
        query_res_by_name_num: dict[tuple[str, object], set[str]] = {}
        for ident in query_identities.values():
            query_res_by_name_num.setdefault((ident.resname, ident.resnum), set()).add(ident.residue_key)
        shared_res_set: set[str] = set()
        matched_query_res: set[str] = set()
        for ident in reference_identities.values():
            rk = ident.residue_key
            if ident.chain == BLANK_CHAIN_PLACEHOLDER:
                hits_r = query_res_by_name_num.get((ident.resname, ident.resnum), set())
                if hits_r:
                    shared_res_set.add(rk)
                    matched_query_res.update(hits_r)
            elif rk in query_residues:
                shared_res_set.add(rk)
                matched_query_res.add(rk)
        shared_residues = frozenset(shared_res_set)
        lost_reference_residues = reference_residues - shared_residues
        gained_query_residues = query_residues - matched_query_res
        denom = len(reference.features) + len(gained_query_features)
        computed_jaccard = (len(shared_features) / denom) if denom else 1.0
    else:
        shared_features = query.features & reference.features
        lost_reference_features = reference.features - query.features
        gained_query_features = query.features - reference.features

        reference_residues = {ident.residue_key for ident in reference_identities.values()}
        query_residues = {ident.residue_key for ident in query_identities.values()}

        shared_residues = reference_residues & query_residues
        lost_reference_residues = reference_residues - query_residues
        gained_query_residues = query_residues - reference_residues
        computed_jaccard = jaccard_similarity(query.features, reference.features)

    reference_feature_count = len(reference.features)
    reference_retention_fraction = (
        len(shared_features) / reference_feature_count
        if reference_feature_count else None
    )

    reference_residue_count = len(reference_residues)
    residue_retention_fraction = (
        len(shared_residues) / reference_residue_count
        if reference_residue_count else None
    )

    category_retention: dict[str, CategoryRetention] = {}

    for interaction_type in INTERACTION_TYPE_ORDER:
        reference_type_features = {
            f for f, ident in reference_identities.items()
            if ident.interaction_type == interaction_type
        }
        shared_type_features = reference_type_features & shared_features

        reference_type_count = len(reference_type_features)
        shared_type_count = len(shared_type_features)

        category_retention[interaction_type] = CategoryRetention(
            reference_count=reference_type_count,
            shared_count=shared_type_count,
            retention=(
                shared_type_count / reference_type_count
                if reference_type_count else None
            ),
        )

    return RetentionComparison(
        query_identifier=query.identifier,
        query_pose=query.pose,
        query_docking_engine=query.docking_engine,
        query_score_name=query.score_name,
        query_score_value=query.score_value,
        query_score_direction=query.score_direction,
        query_score_units=query.score_units,
        reference_identifier=reference.identifier,
        reference_pose=reference.pose,
        shared_features=frozenset(shared_features),
        lost_reference_features=frozenset(lost_reference_features),
        gained_query_features=frozenset(gained_query_features),
        shared_residues=frozenset(shared_residues),
        lost_reference_residues=frozenset(lost_reference_residues),
        gained_query_residues=frozenset(gained_query_residues),
        query_feature_count=len(query.features),
        reference_feature_count=reference_feature_count,
        query_residue_count=len(query_residues),
        reference_residue_count=reference_residue_count,
        jaccard_similarity=computed_jaccard,
        reference_retention_fraction=reference_retention_fraction,
        residue_retention_fraction=residue_retention_fraction,
        category_retention=category_retention,
    )


# ==========================================================
# Required-Feature Screening (v1: exact-feature only)
# ==========================================================
#
# A separate, additive concept from FeaturePolicy: FeaturePolicy
# answers "which interactions are included in this fingerprint at
# all?" (fingerprint construction, see fingerprint.py). FeatureRequirement
# answers "which of those interactions must a query retain to satisfy
# a screening qualification?" (a pure post-hoc judgment over an
# already-built fingerprint -- it never touches .features,
# jaccard_similarity, or RetentionComparison).
#
# Reference-derived requirements and residue-level requirements are
# deliberately out of scope for this checkpoint (v1 is exact-feature,
# user-specified only) -- see the design audit for the reasoning.


@dataclass(frozen=True, slots=True)
class FeatureRequirement:
    """
    A user-specified set of exact canonical features a query fingerprint
    must satisfy, plus the ALL/ANY mode used to judge satisfaction.

    Self-validating, exactly like FeaturePolicy: this dataclass must
    never represent an invalid or ambiguous requirement, since
    `requirement_policy`/`requirement_policy_id` become scientific
    provenance written to CSV output.

    "No requirement configured" is represented by the ABSENCE of a
    FeatureRequirement (`Optional[FeatureRequirement] = None` at every
    call site), never by an empty-but-present one -- an empty
    `features` set is rejected here, mirroring FeaturePolicy's own
    empty-`interaction_types` rejection.
    """

    features: frozenset[str]
    mode: str

    def __post_init__(self) -> None:
        if not self.features:
            raise FingerprintDatasetError(
                "FeatureRequirement.features must not be empty -- 'no "
                "requirement configured' is represented by omitting "
                "FeatureRequirement entirely (None), not by an empty one."
            )

        for feature in self.features:
            # parse_feature_key raises FingerprintDatasetError, with
            # full context, for any malformed canonical feature string
            # -- reused here rather than re-validating independently.
            parse_feature_key(feature)

        if self.mode not in ("all", "any"):
            raise FingerprintDatasetError(
                f"FeatureRequirement.mode must be 'all' or 'any' -- got "
                f"{self.mode!r}."
            )

    @property
    def requirement_policy_string(self) -> str:
        """
        Deterministic, human-readable canonical grammar:
        'features=<sorted,comma-joined>;mode=<all|any>'. Independent of
        CLI input order or duplicate values.
        """
        return f"features={','.join(sorted(self.features))};mode={self.mode}"

    @property
    def requirement_policy_id(self) -> str:
        """
        Deterministic 'req_<12 hex>' identifier: SHA-256 over the UTF-8
        encoding of `requirement_policy_string`, truncated to 12 hex
        characters -- same algorithm as FeaturePolicy.policy_id, but a
        distinct 'req_' prefix so the two provenance namespaces are
        never visually confusable in a CSV.
        """
        digest = hashlib.sha256(self.requirement_policy_string.encode("utf-8")).hexdigest()
        return f"req_{digest[:12]}"


@dataclass(frozen=True, slots=True)
class RequirementResult:
    """
    One query fingerprint's evaluation against one FeatureRequirement.
    Pure math over already-built `.features` sets -- no reference
    fingerprint is needed for this computation itself (the reference
    only matters for the separate, config-time FeaturePolicy-
    representability check and the reference-absence warning below).
    """

    required_feature_count: int
    matched_required_feature_count: int
    missing_required_feature_count: int
    required_feature_fraction: float
    required_feature_pass: bool
    matched_required_features: frozenset[str]
    missing_required_features: frozenset[str]


def evaluate_requirement(
    query: InteractionFingerprint,
    requirement: Optional[FeatureRequirement],
) -> Optional[RequirementResult]:
    """
    Returns `None` when no requirement is configured -- callers (the
    CSV writers) must render every requirement-derived column blank in
    that case, not a numeric 0.0/1.0 sentinel.

    R = requirement.features, Q = query.features:
      matched  = R ∩ Q
      missing  = R - Q
      fraction = |matched| / |R|                (never divides by zero:
                                                   R is never empty for
                                                   a constructed
                                                   FeatureRequirement)
      pass ("all") = missing is empty (R ⊆ Q)
      pass ("any") = matched is non-empty (R ∩ Q ≠ ∅)
    """

    if requirement is None:
        return None

    matched = requirement.features & query.features
    missing = requirement.features - query.features

    if requirement.mode == "all":
        passed = not missing
    else:  # "any" -- validated to be one of exactly these two by __post_init__
        passed = bool(matched)

    return RequirementResult(
        required_feature_count=len(requirement.features),
        matched_required_feature_count=len(matched),
        missing_required_feature_count=len(missing),
        required_feature_fraction=len(matched) / len(requirement.features),
        required_feature_pass=passed,
        matched_required_features=frozenset(matched),
        missing_required_features=frozenset(missing),
    )


def validate_requirement_within_policy(
    requirement: Optional[FeatureRequirement],
    feature_policy: FeaturePolicy,
) -> None:
    """
    Hard-reject, at configuration time: a required feature must be
    representable inside the active FeaturePolicy's allowed universe,
    or it can never be satisfied by ANY fingerprint (reference or
    query) built under this policy, regardless of what the raw PLIP
    data says. This is a mathematical impossibility, not merely an
    unusual configuration -- unlike `warn_if_requirement_absent_from_
    reference` below, which handles a DIFFERENT, merely-unusual case
    and therefore only warns.

    Deliberately does not require a resolved reference fingerprint --
    both `requirement` and `feature_policy` are known at config-
    construction time, so this can run before any file is touched.
    """

    if requirement is None:
        return

    for feature in requirement.features:
        identity = parse_feature_key(feature)

        if identity.interaction_type not in feature_policy.interaction_types:
            raise FingerprintDatasetError(
                f"Required feature {feature!r} has interaction_type "
                f"'{identity.interaction_type}', which is not in the "
                f"active FeaturePolicy's allowed interaction types "
                f"('{feature_policy.policy_string}') -- this requirement "
                "could never be satisfied by any fingerprint built under "
                "this policy."
            )

        residue = ResidueIdentity(
            chain=identity.chain, resname=identity.resname, resnum=identity.resnum,
        )

        if feature_policy.residue_mode == "include" and residue not in feature_policy.residues:
            raise FingerprintDatasetError(
                f"Required feature {feature!r} names residue '{residue}', "
                f"which is not in the active FeaturePolicy's residue "
                f"include-list ('{feature_policy.policy_string}') -- this "
                "requirement could never be satisfied by any fingerprint "
                "built under this policy."
            )

        if feature_policy.residue_mode == "exclude" and residue in feature_policy.residues:
            raise FingerprintDatasetError(
                f"Required feature {feature!r} names residue '{residue}', "
                f"which is excluded by the active FeaturePolicy "
                f"('{feature_policy.policy_string}') -- this requirement "
                "could never be satisfied by any fingerprint built under "
                "this policy."
            )


def validate_schema_within_policy(schema: FeatureSchema, feature_policy: FeaturePolicy) -> None:
    """
    Hard-reject, at export-configuration time: exactly the same
    reasoning as `validate_requirement_within_policy` above, applied to
    a fixed FeatureSchema instead of a FeatureRequirement -- a schema
    feature whose interaction_type or residue is outside the active
    FeaturePolicy's allowed universe can never be populated by any
    fingerprint built under that policy, so that matrix column would
    be a permanent, misleading all-zero column rather than a real
    "not observed here" result.
    """

    for feature in schema.features:
        identity = parse_feature_key(feature)

        if identity.interaction_type not in feature_policy.interaction_types:
            raise FingerprintDatasetError(
                f"Schema feature {feature!r} has interaction_type "
                f"'{identity.interaction_type}', which is not in the "
                f"active FeaturePolicy's allowed interaction types "
                f"('{feature_policy.policy_string}') -- this schema column "
                "could never be populated by any fingerprint built under "
                "this policy."
            )

        residue = ResidueIdentity(
            chain=identity.chain, resname=identity.resname, resnum=identity.resnum,
        )

        if feature_policy.residue_mode == "include" and residue not in feature_policy.residues:
            raise FingerprintDatasetError(
                f"Schema feature {feature!r} names residue '{residue}', "
                f"which is not in the active FeaturePolicy's residue "
                f"include-list ('{feature_policy.policy_string}') -- this "
                "schema column could never be populated by any fingerprint "
                "built under this policy."
            )

        if feature_policy.residue_mode == "exclude" and residue in feature_policy.residues:
            raise FingerprintDatasetError(
                f"Schema feature {feature!r} names residue '{residue}', "
                f"which is excluded by the active FeaturePolicy "
                f"('{feature_policy.policy_string}') -- this schema column "
                "could never be populated by any fingerprint built under "
                "this policy."
            )


def warn_if_requirement_absent_from_reference(
    requirement: Optional[FeatureRequirement],
    reference: InteractionFingerprint,
) -> None:
    """
    A required feature entirely absent from the reference's OWN
    fingerprint is unusual -- Dock2MD's screening is reference-
    retention-oriented, so requiring something the reference itself
    doesn't have tests an independent structural criterion, not
    reference-retention -- but it is not impossible (some query could
    still gain that contact even though the reference lacks it), so
    this warns rather than rejects. Deliberately different from
    `validate_requirement_within_policy`'s hard rejection, which
    handles a genuine mathematical impossibility, not a merely unusual
    configuration.
    """

    if requirement is None:
        return

    absent = requirement.features - reference.features

    if absent:
        logger.warning(
            "Required feature(s) %s are absent from the reference "
            "fingerprint's own features (identifier '%s' pose %s) -- "
            "this requirement tests an independent structural criterion, "
            "not reference-retention.",
            sorted(absent), reference.identifier, reference.pose,
        )
