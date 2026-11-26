"""
interaction_profile.py

A user-authored, machine-readable PROTEIN-LIGAND INTERACTION PROFILE.

Responsibilities
----------------
* Define one canonical CSV format for declaring a set of wanted
  protein-ligand interactions (`chain`, `residue`, `interaction_type`)
* Parse that CSV into canonical fingerprint feature keys, validating
  against the project's own interaction vocabulary
* Build the `InteractionFingerprint` that `interaction_similarity`
  compares every candidate against
* Emit a starter template CSV from a fingerprint, for `dock2md
  profile-template`

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
import re
from pathlib import Path
from typing import Iterable, NamedTuple, Optional

from .fingerprint import (
    BLANK_CHAIN_PLACEHOLDER,
    KNOWN_INTERACTION_TYPES,
    FeaturePolicy,
    FingerprintDatasetError,
    GeometricBand,
    InteractionFingerprint,
    canonical_feature_key,
    normalize_residue_number,
)
from .retention import parse_feature_key

# ==========================================================
# DD-205 -- curated interaction profiles
# ==========================================================
#
# WHY THIS MODULE EXISTS
#
# `interaction_similarity` previously had exactly two ways to name its
# reference: a `pose:` (Dock2MD reconstructs the known binder and runs
# PLIP on it) or an `interactions_csv:` (a stored Dock2MD dataset). Both
# describe ONE OBSERVED MOLECULE. That is the gap: a pose is often a
# standard drug, and a standard drug does not necessarily form every
# interaction a project cares about. A reference derived from it can only
# ever ask "does this candidate look like that drug?".
#
# A curated profile inverts the question. It declares the interactions
# the candidate is expected to FORM, so a project can require contacts
# its reference ligand happens not to make. It is authored intent, not
# an observation -- which is why it is deliberately treated differently
# from an analysis result (see `CURATED_PROFILE_CHEMISTRY_BASIS`).
#
# DESIGN CONSTRAINTS RESPECTED HERE
#
# * The CSV is a thin, hand-editable view over the existing canonical
#   feature key. Every row becomes a key built by `canonical_feature_key`
#   -- never a second, parallel string format. `canonical_feature_key` is
#   load-bearing for Jaccard similarity, retention, ranking and the frozen
#   DEKOIS corpus (DD-204 counts 40 references across six modules), so
#   this module only ever CALLS it, never changes it.
# * Interaction types are validated against `KNOWN_INTERACTION_TYPES`, the
#   project's own closed vocabulary, so a typo fails loudly at config
#   load instead of silently fragmenting one feature into two.
# * Granularity is inherited from the feature key, i.e. RESIDUE level.
#   Two hydrogen bonds to the same residue collapse to one feature; that
#   is a documented limitation, not an oversight (see DD-204, which needs
#   atom resolution for the UOX benchmark and explicitly requires any
#   atom-resolved key to be additive rather than a change to this one).

#: The `chemistry_basis` stamped on a fingerprint built from a curated
#: profile.
#:
#: `require_matching_chemistry_basis` exists to stop one ANALYSIS TIER
#: (e.g. `reference_chemistry`) being compared against another (e.g.
#: `heavy_atom`), because the two are not the same measurement. A curated
#: profile is not an analysis tier at all -- nothing was measured to
#: produce it -- so that gate has no meaning for it and comparing it
#: against an analysed candidate is exactly the intent. Stamping a
#: distinct, explicitly-named basis keeps that exemption visible and
#: auditable (every downstream CSV reports this basis) instead of
#: smuggling the profile in under a real tier's name.
#:
#: It also lets `ranking` recognise a curated profile and score it by
#: DESIRED COVERAGE rather than Jaccard -- see DD-205 decision D2.
CURATED_PROFILE_CHEMISTRY_BASIS = "curated_profile"

#: Required CSV columns, in the order they are written.
PROFILE_COLUMNS = ("chain", "residue", "interaction_type")

#: Columns a user may leave in the file for their own bookkeeping, ignored
#: on purpose. Ignoring a `comment` IS its behavior -- there is nothing for
#: it to do -- so no warning is owed for one.
PROFILE_IGNORED_COLUMNS = ("comment",)

#: Columns whose NAME promises behavior the package does not implement.
#: These are not ignorable: `weight` was shipped in the template header and
#: example rows, parsed, discarded, and warned about nowhere, so a user who
#: wrote `2.0` next to a catalytic hydrogen bond got an unweighted ranking
#: and no indication of it -- the same defect class as DD-206, where a
#: geometry flag was accepted and silently dropped.
#:
#: A warning would not have been enough. The run would still finish and
#: still emit a ranking the user believes is weighted, so the WRONG RESULT
#: survives, not merely a missed message. It is refused instead (DD-208).
PROFILE_UNIMPLEMENTED_COLUMNS = ("weight",)

#: Back-compatible union of both, kept because the pair used to be one name.
PROFILE_RESERVED_COLUMNS = PROFILE_UNIMPLEMENTED_COLUMNS + PROFILE_IGNORED_COLUMNS

_PROFILE_SUFFIXES = frozenset({".csv"})

# ==========================================================
# DD-207 -- author-declared geometric bands
# ==========================================================
#
# A band is an ACCEPTANCE CRITERION, not a measurement. The author is not
# claiming the reference was measured at this distance; they are declaring
# what they will accept -- exactly what a tolerance on a structure-based
# pharmacophore feature is. That is why bands are legal on a curated
# profile while DD-179's `geometry:` grading is not (DD-206): grading needs
# a reference measurement, a criterion does not.
#

#: Only these types populate `InteractionRecord.angle`; the rest set it to
#: None (verified in plip_runner.py, not assumed). An angle band on any
#: other type could never match, so it is refused rather than left to
#: score zero forever.
ANGLE_BEARING_TYPES = frozenset({
    "hydrogen_bond", "water_bridge", "pi_stacking", "halogen_bond",
})

#: Types that refuse a DISTANCE band. Only hydrophobic, on DD-182's
#: evidence: PLIP defines the contact as any qualified carbon pair within
#: 4.0 A with no angle criterion, and hydrophobic association is driven by
#: buried surface area rather than a preferred separation, so there is no
#: distance to constrain toward. The corpus measured 3.35-3.99 A over 58
#: experimental contacts -- essentially the whole detection window.
DISTANCE_BAND_REFUSED_TYPES = frozenset({"hydrophobic"})

#: PLIP's own detection ceiling per type, in angstroms. Every interaction
#: PLIP reports is already inside these, so a band can only ever NARROW --
#: one lying entirely beyond the ceiling can never match and is refused at
#: parse time rather than scoring a silent zero. `water_bridge` is absent
#: deliberately: its record distance is one leg of a relay and we have no
#: single documented ceiling to check against, so it is left unchecked
#: rather than checked against a fabricated number.
PLIP_DISTANCE_CEILING = {
    "hydrogen_bond": 4.1,
    "salt_bridge": 5.5,
    "pi_cation": 6.0,
    "halogen_bond": 4.0,
    "metal_complex": 3.0,
    "pi_stacking": 5.5,
    "hydrophobic": 4.0,
}

_BAND_RANGE = re.compile(r"^(?P<lo>\d+(?:\.\d+)?)\s*-\s*(?P<hi>\d+(?:\.\d+)?)$")
_BAND_OP = re.compile(r"^(?P<op><=|>=|<|>)\s*(?P<value>\d+(?:\.\d+)?)$")


class ProfileRow(NamedTuple):
    """One parsed profile row: its feature key plus any declared bands."""

    feature_key: str
    distance: Optional[GeometricBand]
    angle: Optional[GeometricBand]


def parse_band(cell: str, *, quantity: str, where: str) -> Optional[GeometricBand]:
    """Parse one band cell. Blank yields `None` (presence-only)."""

    text = (cell or "").strip()
    if not text:
        return None

    match = _BAND_RANGE.match(text)
    if match:
        lo, hi = float(match.group("lo")), float(match.group("hi"))
        if lo > hi:
            raise FingerprintDatasetError(
                f"{where}: inverted {quantity} range {text!r} -- the lower "
                f"bound {lo} is above the upper bound {hi}."
            )
        return GeometricBand(lo, hi, True, True, text)

    match = _BAND_OP.match(text)
    if match:
        op, value = match.group("op"), float(match.group("value"))
        if op in ("<=", "<"):
            return GeometricBand(None, value, True, op == "<=", text)
        return GeometricBand(value, None, op == ">=", True, text)

    raise FingerprintDatasetError(
        f"{where}: unparseable {quantity} band {text!r}. Expected a "
        "comparison (<=3.2, <3.2, >=2.5, >2.5) or a range (2.7-3.1), or an "
        "empty cell for presence-only."
    )


def validate_band_against_type(
    band: Optional[GeometricBand],
    *,
    interaction_type: str,
    quantity: str,
    where: str,
) -> None:
    """Refuse a band the interaction type could never satisfy.

    All four DD-207 refusals land at parse time, which is config-load time
    for a curated profile -- never at scoring time, after docking has
    already run (DD-206's placement rule).
    """

    if band is None:
        return

    if quantity == "angle" and interaction_type not in ANGLE_BEARING_TYPES:
        raise FingerprintDatasetError(
            f"{where}: {interaction_type!r} records no angle, so the angle "
            f"band {band.text!r} could never be satisfied. PLIP reports an "
            f"angle only for: {', '.join(sorted(ANGLE_BEARING_TYPES))}."
        )

    if quantity == "distance" and interaction_type in DISTANCE_BAND_REFUSED_TYPES:
        raise FingerprintDatasetError(
            f"{where}: a distance band ({band.text!r}) is not accepted for "
            "'hydrophobic'. PLIP defines the contact as any qualified carbon "
            "pair within 4.0 A with no angle criterion, and hydrophobic "
            "association is driven by buried surface area rather than a "
            "preferred separation, so there is no optimal C...C distance to "
            "constrain toward (DD-182). Measured over 58 experimental "
            "contacts in the validation corpus the observed range was "
            "3.35-3.99 A -- essentially PLIP's whole detection window, so a "
            "band here would exclude almost nothing while implying a "
            "precision the interaction does not have. Declare the contact "
            "without a distance."
        )

    if quantity == "distance":
        ceiling = PLIP_DISTANCE_CEILING.get(interaction_type)
        if ceiling is not None and band.lower is not None and band.lower > ceiling:
            raise FingerprintDatasetError(
                f"{where}: the {quantity} band {band.text!r} lies entirely "
                f"beyond PLIP's detection ceiling for {interaction_type!r} "
                f"({ceiling} A), so no detected interaction could ever "
                "satisfy it. Every interaction PLIP reports is already "
                "inside that ceiling -- a band can only narrow it."
            )

    if quantity == "angle":
        if band.lower is not None and band.lower > 180.0:
            raise FingerprintDatasetError(
                f"{where}: the angle band {band.text!r} lies beyond 180 "
                "degrees and could never be satisfied."
            )


# `resname` is alphabetic, `resnum` is a signed integer run. Real PLIP
# residue names (standard amino acids, ligand codes) are purely
# alphabetic, so this split is unambiguous -- the same property
# `retention.parse_feature_key` documents for the frozen key format.
# DD-351: the number may end in one insertion-code letter ("TRP60D").
_RESIDUE_PATTERN = re.compile(r"^(?P<resname>[A-Za-z]+?)(?P<resnum>-?\d+[A-Za-z]?)$")


def is_curated_profile(fingerprint: object) -> bool:
    """True when `fingerprint` was built from a curated profile rather
    than measured from a pose or a stored dataset.

    Deliberately attribute-based rather than `isinstance`: a curated
    profile is still an ordinary `InteractionFingerprint`, and inventing a
    second fingerprint type would fork every downstream consumer that
    already handles one.
    """

    return getattr(fingerprint, "chemistry_basis", None) == CURATED_PROFILE_CHEMISTRY_BASIS


def parse_residue_field(residue: str) -> tuple[str, str, int]:
    """
    Split one CSV `residue` cell into `(chain, resname, resnum)`.

    Two accepted spellings, because both are natural to type by hand:

    * `"ASP123"`   -- chain comes from the `chain` column (or the blank
      placeholder when that column is empty)
    * `"A:ASP123"` -- an explicit chain, which OVERRIDES the `chain`
      column for that row so a mixed-chain profile stays readable

    Raises `FingerprintDatasetError` when no residue number can be found.
    """

    text = residue.strip()
    if not text:
        raise FingerprintDatasetError(
            "Empty 'residue' value -- expected RESNAME+RESNUM "
            "(e.g. 'ASP123') or CHAIN:RESNAME+RESNUM (e.g. 'A:ASP123')."
        )

    chain: Optional[str] = None
    if ":" in text:
        chain, _, text = text.partition(":")
        chain = chain.strip()
        text = text.strip()
        if not chain or not text:
            raise FingerprintDatasetError(
                f"Malformed 'residue' value {residue!r}: a 'CHAIN:' prefix "
                "must be followed by a residue name and number."
            )

    match = _RESIDUE_PATTERN.match(text)
    if match is None:
        raise FingerprintDatasetError(
            f"Malformed 'residue' value {residue!r}: expected a residue name "
            "followed by a residue number (e.g. 'ASP123'); a purely numeric "
            "residue is not a valid residue name."
        )

    return chain or "", match.group("resname"), normalize_residue_number(match.group("resnum"))


def _iter_data_rows(path: Path):
    """Yield `(line_number, row_dict)` for every non-empty, non-comment
    CSV row, having validated the header.

    A leading `#` comment line is accepted anywhere, including before the
    header -- the shipped template `templates/interaction_profile.csv`
    opens with explanatory comments, and a format users are expected to
    hand-edit should tolerate annotation.
    """

    # `utf-8-sig` strips a leading BOM if present, so a profile authored in
    # an editor that adds one (and whose first line is then a BOM-prefixed
    # '#' comment) is not mis-read as the header row.
    with path.open(newline="", encoding="utf-8-sig") as handle:
        lines = [
            (number, raw)
            for number, raw in enumerate(handle, start=1)
            if raw.strip() and not raw.lstrip().startswith("#")
        ]

    if not lines:
        raise FingerprintDatasetError(f"'{path}' contains no data rows.")

    # `csv.reader` over the raw (comment-stripped) lines keeps the dialect
    # handling (quoted fields, embedded commas) that `str.split` would lose.
    reader = csv.reader(raw for _, raw in lines)
    try:
        header = next(reader)
    except StopIteration:  # pragma: no cover - guarded by the check above
        raise FingerprintDatasetError(f"'{path}' contains no data rows.")

    normalised = [column.strip().lower() for column in header]
    for required in PROFILE_COLUMNS:
        if required not in normalised:
            raise FingerprintDatasetError(
                f"'{path}' is missing the required column {required!r}. "
                f"Expected columns: {', '.join(PROFILE_COLUMNS)}."
            )

    for offset, row in enumerate(reader):
        if not any(cell.strip() for cell in row):
            continue
        yield lines[offset + 1][0], dict(zip(normalised, row))


def _parse_profile_rows(path: Path) -> list[ProfileRow]:
    """
    Read a curated interaction-profile CSV into canonical feature keys.

    Returns a `frozenset`, so duplicate rows collapse: declaring the same
    interaction twice is a harmless editing artefact, not two features.

    Raises `FingerprintDatasetError` -- never a silent partial parse --
    for a missing column, an unparseable residue, or an interaction type
    outside `KNOWN_INTERACTION_TYPES`. An empty profile is rejected too:
    a reference that declares nothing to satisfy would make every metric
    derived from it undefined, and failing at config load is cheaper than
    diagnosing a column of nulls after a full run.
    """

    path = Path(path)
    if path.suffix.lower() not in _PROFILE_SUFFIXES:
        raise FingerprintDatasetError(
            f"Unsupported profile format ({path.name}, "
            f"{path.suffix or 'no suffix'}). Supported: "
            f"{', '.join(sorted(_PROFILE_SUFFIXES))}."
        )

    rows: list[ProfileRow] = []

    for line_number, row in _iter_data_rows(path):
        residue_cell = (row.get("residue") or "").strip()
        declared_chain = (row.get("chain") or "").strip()
        interaction_type = (row.get("interaction_type") or "").strip().lower()

        try:
            inline_chain, resname, resnum = parse_residue_field(residue_cell)
        except FingerprintDatasetError as exc:
            raise FingerprintDatasetError(
                f"{path.name} line {line_number}: {exc}"
            ) from exc

        # DD-208: `weight` is parsed but NOT implemented, so a value here
        # would be discarded and the run would still produce a ranking --
        # an unweighted one the user believes is weighted. Refuse rather
        # than warn: a warning leaves the wrong RESULT standing, and this
        # is exactly the shape of the DD-206 trap. An empty cell is fine,
        # so a file that merely carries the column still loads.
        weight_cell = (row.get("weight") or "").strip()
        if weight_cell:
            raise FingerprintDatasetError(
                f"{path.name} line {line_number}: per-interaction 'weight' "
                f"is not implemented, so the value {weight_cell!r} would be "
                "silently discarded and the ranking would be unweighted. "
                "Remove the value (an empty cell is accepted) or drop the "
                "column. To emphasise an interaction, declare a tighter "
                "geometric requirement for it rather than a larger weight "
                "-- see DD-207."
            )

        if interaction_type not in KNOWN_INTERACTION_TYPES:
            raise FingerprintDatasetError(
                f"{path.name} line {line_number}: unrecognized "
                f"interaction_type {interaction_type!r}. Expected one of: "
                f"{sorted(KNOWN_INTERACTION_TYPES)}."
            )

        # An explicit chain inside the residue cell wins; otherwise fall
        # back to the `chain` column, and finally to the blank-chain
        # placeholder (never an empty string -- see `parse_feature_key`).
        chain = inline_chain or declared_chain or BLANK_CHAIN_PLACEHOLDER

        # DD-207: optional acceptance bands. Absent columns and blank cells
        # both mean presence-only, so a DD-205-era profile parses unchanged.
        where = f"{path.name} line {line_number}"
        distance_band = parse_band(
            row.get("distance", ""), quantity="distance", where=where,
        )
        angle_band = parse_band(
            row.get("angle", ""), quantity="angle", where=where,
        )
        validate_band_against_type(
            distance_band, interaction_type=interaction_type,
            quantity="distance", where=where,
        )
        validate_band_against_type(
            angle_band, interaction_type=interaction_type,
            quantity="angle", where=where,
        )

        rows.append(ProfileRow(
            feature_key=canonical_feature_key(
                protein_chain=chain,
                protein_resname=resname,
                protein_resnum=resnum,
                interaction_type=interaction_type,
            ),
            distance=distance_band,
            angle=angle_band,
        ))

    if not rows:
        raise FingerprintDatasetError(
            f"'{path}' declares no interactions. A curated profile must name "
            "at least one -- an empty set cannot be scored against."
        )

    return rows


def read_interaction_profile(path: Path) -> frozenset[str]:
    """
    Read a curated interaction-profile CSV into canonical feature keys.

    The feature-only view of `_parse_profile_rows`, kept because most
    callers want exactly this. Returns a `frozenset`, so duplicate rows
    collapse: declaring the same interaction twice is a harmless editing
    artefact, not two features.
    """

    return frozenset(row.feature_key for row in _parse_profile_rows(path))


def read_profile_constraints(
    path: Path,
) -> tuple[tuple[str, Optional[GeometricBand], Optional[GeometricBand]], ...]:
    """
    DD-207: the declared bands, keyed by feature, sorted and hashable.

    Rows carrying no band at all are omitted entirely, so a presence-only
    profile produces an EMPTY tuple and is indistinguishable downstream
    from a DD-205 profile -- the band-aware scoring path is never entered
    for one.

    When duplicate rows declare bands for the same feature key, the first
    is kept: the keys collapse in `features` anyway, and silently
    intersecting two different author-declared criteria would invent a
    third the author never wrote.
    """

    return _constraints_from_rows(_parse_profile_rows(path))


def _constraints_from_rows(
    rows: list[ProfileRow],
) -> tuple[tuple[str, Optional[GeometricBand], Optional[GeometricBand]], ...]:
    """Collapse parsed rows into the sorted, hashable constraint tuple."""

    seen: dict[str, tuple[Optional[GeometricBand], Optional[GeometricBand]]] = {}
    for row in rows:
        if row.distance is None and row.angle is None:
            continue
        seen.setdefault(row.feature_key, (row.distance, row.angle))
    return tuple(
        (key, bands[0], bands[1]) for key, bands in sorted(seen.items())
    )


def build_profile_fingerprint(
    path: Path,
    *,
    identifier: Optional[str] = None,
) -> InteractionFingerprint:
    """
    Build the reference `InteractionFingerprint` for a curated profile.

    No receptor, no reconstruction, no PLIP: the profile names its
    features directly, so resolution is two file reads and cannot fail
    for the reasons a pose can (wrong coordinate frame, zero detected
    interactions, missing chemistry). That is the point -- a curated
    profile is available in every entry point that accepts a stored
    dataset, including ones with no receptor at all.

    `chemistry_basis` is `CURATED_PROFILE_CHEMISTRY_BASIS` (see that
    constant for why), and `feature_policy` is the default policy, so a
    profile-built fingerprint matches the policy of every candidate
    fingerprint built under the default -- the gate
    `require_matching_feature_policy` still applies and still passes.
    """

    path = Path(path)
    # One parse, both views: `read_interaction_profile` and
    # `read_profile_constraints` each re-read the file, and a reference
    # resolved at config load should not read it twice.
    rows = _parse_profile_rows(path)
    features = frozenset(row.feature_key for row in rows)
    constraints = _constraints_from_rows(rows)
    policy = FeaturePolicy.default()

    return InteractionFingerprint(
        identifier=identifier or path.stem,
        pose=1,
        score_value=None,
        features=features,
        chemistry_basis=CURATED_PROFILE_CHEMISTRY_BASIS,
        ligand_source="curated_profile",
        feature_policy_id=policy.policy_id,
        feature_policy=policy.policy_string,
        constraints=constraints,
    )


def matching_query_features(
    declared_key: str,
    query_features: Iterable[str],
) -> tuple[str, ...]:
    """
    DD-507: return the canonical query feature key(s) matching `declared_key`.

    * Explicit chain (`A:ASP123:hydrogen_bond`): exact-key membership only.
    * Blank-chain wildcard (`_:PHE100:hydrophobic`, documented in
      `templates/interaction_profile.csv` as matching any chain): matches every
      query feature sharing `(resname, resnum, interaction_type)` regardless of
      chain, returned in deterministic sorted order.
    """

    prefix = f"{BLANK_CHAIN_PLACEHOLDER}:"
    if not declared_key.startswith(prefix):
        return (declared_key,) if declared_key in query_features else ()

    target = parse_feature_key(declared_key)
    matched = []
    for candidate in query_features:
        ident = parse_feature_key(candidate)
        if (ident.resname, ident.resnum, ident.interaction_type) == (
            target.resname, target.resnum, target.interaction_type,
        ):
            matched.append(candidate)
    return tuple(sorted(matched))


def curated_profile_coverage(query, reference) -> float:
    """
    DD-207 / DD-507: desired coverage, with author-declared bands applied as
    filters and `_:` blank-chain entries matching any chain.

    Generalizes DD-205's `|Q n R| / |R|` without changing its shape. A
    declared row counts when the candidate forms that feature (matching any
    chain when declared with `BLANK_CHAIN_PLACEHOLDER`) AND, if a band was
    declared for it, at least one matching measurement falls inside the band.
    The denominator is unchanged, so an exact-chain presence-only profile
    produces exactly the number it always did.

    A band is a FILTER, not a weight: a satisfied row counts 1.0 whether
    it sat at the middle or the edge of its band. Grading inside the band
    would need the reference's own measured geometry, which a curated
    profile does not have -- that is DD-206's territory and stays refused.

    Several measurements can share one feature key (two hydrogen bonds to
    the same residue collapse to one key), and a wildcard row can match
    several chains. The band is satisfied if ANY matching measurement falls
    inside it, mirroring DD-179's approved "grade on the best of them" rule
    rather than picking an arbitrary first.

    The distance compared here is already the type-correct quantity: the
    query's geometry index is built through `geometry_quality.
    scoring_distance`, so a hydrogen bond carries its DONOR-ACCEPTOR
    separation, not PLIP's H...acceptor one (DD-182). Nothing is
    re-derived here, and the 0.79 A category error that mismatch would
    reintroduce cannot occur.

    A feature whose quantity could not be measured does NOT satisfy a band
    -- see `GeometricBand.accepts` for why a requirement and a grade have
    opposite safe defaults for missing data.
    """

    declared = reference.features
    if not declared:
        raise FingerprintDatasetError(
            "A curated profile declares no interactions; coverage is "
            "undefined. Config load rejects this, so reaching it here is a bug."
        )

    satisfied = 0
    for feature_key in declared:
        matched_keys = matching_query_features(feature_key, query.features)
        if not matched_keys:
            continue

        distance_band, angle_band = reference.constraint_for(feature_key)
        if distance_band is None and angle_band is None:
            satisfied += 1
            continue

        if any(
            (distance_band is None or distance_band.accepts(distance))
            and (angle_band is None or angle_band.accepts(angle))
            for matched_key in matched_keys
            for distance, angle in query.geometry_for(matched_key)
        ):
            satisfied += 1

    return satisfied / len(declared)


def write_interaction_profile(
    path: Path,
    features: Iterable[str],
    *,
    source: Optional[str] = None,
) -> int:
    """
    Write a starter interaction-profile CSV from `features` (canonical
    feature keys), as emitted by `dock2md profile-template`.

    Every feature is decoded through `parse_feature_key` -- the one
    centralized decoder -- rather than by splitting the key by hand, so
    the emitted file round-trips through `read_interaction_profile`
    unchanged.

    Returns the number of interaction rows written.
    """

    path = Path(path)
    rows = []
    for feature_key in sorted(features):
        identity = parse_feature_key(feature_key)
        rows.append(
            {
                "chain": identity.chain,
                "residue": f"{identity.resname}{identity.resnum}",
                "interaction_type": identity.interaction_type,
            }
        )

    if not rows:
        raise FingerprintDatasetError(
            "No interactions to write -- a profile template with zero rows "
            "would be unusable as a reference and is refused rather than "
            "emitted empty."
        )

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        # Rows FIRST, reference material after. What the user edits should be
        # the first thing they see; a screenful of explanation above the data
        # buries it. `_iter_data_rows` skips '#' lines and blank lines
        # wherever they appear, so trailing commentary parses identically to
        # leading commentary -- this is a layout choice with no behavioural
        # consequence, which is exactly the property the format promises.
        banner = "DOCK2MD  ·  CURATED INTERACTION PROFILE"
        handle.write("# " + "=" * 76 + "\n")
        handle.write(f"#   {banner}\n")
        if source:
            handle.write(f"#   Generated from: {source}\n")
        handle.write(
            "#   Edit the rows below. Everything under them is reference.\n"
        )
        handle.write("# " + "=" * 76 + "\n\n")

        writer = csv.DictWriter(handle, fieldnames=list(PROFILE_COLUMNS))
        writer.writeheader()
        writer.writerows(rows)

        handle.write("\n\n")
        handle.write("# " + "-" * 76 + "\n")
        handle.write("#   FORMATTING IS FREE\n")
        handle.write("# " + "-" * 76 + "\n")
        handle.write(
            "#   The parser reads TEXT, never layout. Column padding, blank\n"
            "#   lines, '#' comments anywhere, row order and the case of\n"
            "#   interaction_type all leave the meaning unchanged. Only the\n"
            "#   header names, the commas, and the text in each field matter.\n"
            "#\n"
        )
        handle.write("# " + "-" * 76 + "\n")
        handle.write("#   EDITING THIS PROFILE\n")
        handle.write("# " + "-" * 76 + "\n")
        handle.write(
            "#   Delete any row you do NOT want to require; add rows for\n"
            "#   interactions you want candidates to form. Scoring is\n"
            "#   COVERAGE -- how many declared interactions the candidate\n"
            "#   forms. Extras are neither rewarded nor punished.\n"
            "#\n"
            "#   interaction_type must be one of:\n"
        )
        for chunk in _wrap_types(sorted(KNOWN_INTERACTION_TYPES)):
            handle.write(f"#     {chunk}\n")
        handle.write(
            "#\n"
            "#   OPTIONAL: add 'distance' and 'angle' columns to require a\n"
            "#   geometry, not just a contact -- <=3.2, <3.2, >=140, >2.5 or\n"
            "#   a range 2.7-3.1. Blank, or no column at all, means presence\n"
            "#   only. A hydrogen bond's distance is DONOR...ACCEPTOR; angle\n"
            "#   applies only to hydrogen_bond, water_bridge, pi_stacking and\n"
            "#   halogen_bond; hydrophobic takes no distance band. Anything\n"
            "#   that could never be satisfied is refused at config load.\n"
        )

    return len(rows)


def _wrap_types(types: list[str], per_line: int = 4) -> list[str]:
    """Group the interaction vocabulary into short, aligned lines."""

    width = max(len(t) for t in types) + 2
    return [
        "".join(t.ljust(width) for t in types[i:i + per_line]).rstrip()
        for i in range(0, len(types), per_line)
    ]
