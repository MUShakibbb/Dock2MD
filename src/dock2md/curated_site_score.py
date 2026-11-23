"""
curated_site_score.py

D4 (2026-08-26 reconciliation): the Curated-Site Contact Score (CSCS) -- a
reference-independent, biologically curated residue-set ranking metric,
composed from DD-179/DD-182's existing geometry_quality.py primitives
rather than a parallel scoring system.

RESULT -- read before using: in its own specified test (DD-198, D4 vs D1 on
the 21-target DEKOIS corpus), adding CSCS to GNINA CNNscore did NOT improve
early enrichment. The effect was predominantly negative: 13 of 19 targets
worse, pooled BEDROC delta -0.123, combined p = 1.0000. CSCS did reduce
DD-193's tie problem. It is kept as the implementation of that frozen
result, not as a recommended ranking metric, and nothing ships it enabled
(docs/validation/D0_D4_VALIDATION_SYNTHESIS.md).

Restricted to the two interaction types DD-182 found scientifically
defensible for reference-independent distance grading -- hydrogen_bond
(checked against 80 real hydrogen bonds) and salt_bridge (literature-
supported, uncalibrated but not falsified). Every other type contributes
presence only, per DD-182's "no type is owed a distance score merely for
being in the list": hydrophobic's distance ramp was built, measured against
58 real contacts, and found to penalize correct geometry (DD-182 SS1);
metal_complex's single optimum conflates Zn/Ca chemistry (DD-182 SS4);
pi_cation grades the wrong quantity, distance instead of offset (DD-182
SS4); halogen_bond has zero corpus evidence and is angle-dominated (DD-182
SS4); pi_stacking/water_bridge have no reference-independent model built at
all (DD-179 SS2f).

Deliberately does NOT call `ranking.KeyContactSet.satisfaction(use_geometry
=True)`: that path grades every type in `geometry_quality._DISTANCE_
GEOMETRY`, which still includes metal_complex/pi_cation/halogen_bond under
DD-179's "ship uncalibrated, evaluate the whole feature together" licence --
a licence this module's own standalone, pre-registered hypothesis test does
not inherit. See docs D4 reconciliation (2026-08-26) for the full evidence
trail; nothing here restates it, only implements the resulting formula.

CSCS is a pure function of one compound's own query fingerprint and a
fixed, pre-registered curated residue set -- no reference compound, no
DEKOIS activity label, no other ranking output. It does not know what
`REFLIG` is.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from dataclasses import dataclass

from .fingerprint import InteractionFingerprint
from .geometry_quality import best_quality_within_range
from .retention import parse_feature_key

#: The only two interaction types DD-182 found scientifically defensible
#: for reference-independent distance grading. See module docstring for
#: why the other six are excluded rather than approximated.
CONTINUOUS_TYPES: frozenset[str] = frozenset({"hydrogen_bond", "salt_bridge"})


class CuratedSiteError(Exception):
    """Raised for a malformed curated-site configuration."""


@dataclass(frozen=True, slots=True)
class CuratedSite:
    """
    A pre-registered, fixed curated residue set (D4's `S`), keyed by
    `"{chain}:{resname}{resnum}"` -- the same format
    `parse_feature_key(...).residue_key` produces, so a curated residue
    matches a query fingerprint's features with no reparsing and no second
    key format to keep in sync.

    Self-validating: an empty curated site is a hard configuration error,
    never a silent `0/0`, matching `KeyContactSet`'s own discipline in
    `ranking.py`.
    """

    residues: frozenset[str]

    def __post_init__(self) -> None:
        if not self.residues:
            raise CuratedSiteError(
                "CuratedSite requires at least one residue -- an empty "
                "curated site is rejected (never a 0/|S| ratio)."
            )


def curated_residue_quality(
    residue_key: str, query: InteractionFingerprint,
) -> float:
    """
    One curated residue's quality in [0, 1] for one compound's query
    fingerprint.

    0.0 if the residue was not contacted at all -- a curated residue the
    pose never reaches contributes nothing, by construction, with no
    separate "absent" rule needed.

    Otherwise the MAX over every feature detected at that residue
    (DD-179's approved "best contact per residue" rule, the same one
    `ranking._contact_geometry_quality` applies): a feature whose
    interaction type is in `CONTINUOUS_TYPES` is graded by
    `best_quality_within_range` against its DD-182-checked literature
    range, using the query fingerprint's geometry -- which is already the
    corrected scoring distance (D...A for hydrogen bonds, not PLIP's raw
    H...acceptor `distance`; see `ranking.fingerprint_from_records`, which
    calls `geometry_quality.scoring_distance` before the geometry is ever
    stored on the fingerprint). Every other type -- and a CONTINUOUS_TYPES
    feature with no recorded geometry at all, e.g. a dataset built before
    the geometry field existed -- scores a flat 1.0 for being present.
    "Present but ungraded" must never read as "bad": that would silently
    penalize a compound for a gap in Dock2MD's own data, not for its
    chemistry.
    """

    matched = [
        feature_key for feature_key in query.features
        if parse_feature_key(feature_key).residue_key == residue_key
    ]
    if not matched:
        return 0.0

    best = 0.0
    for feature_key in matched:
        interaction_type = parse_feature_key(feature_key).interaction_type
        if interaction_type not in CONTINUOUS_TYPES:
            best = max(best, 1.0)
            continue
        measurements = query.geometry_for(feature_key)
        if not measurements:
            best = max(best, 1.0)
            continue
        distances = tuple(distance for distance, _angle in measurements)
        best = max(best, best_quality_within_range(interaction_type, distances))
    return best


def curated_site_contact_score(
    site: CuratedSite, query: InteractionFingerprint,
) -> float:
    """
    CSCS: `Sum(quality(r) for r in S) / |S|`, bounded [0, 1].

    A pure function of `site` (fixed, pre-registered, independent of
    DEKOIS activity labels, REFLIG, and every other ranking output -- it
    is built once from external annotation before any screening happens)
    and `query` (this one compound's own detected interactions).
    Deterministic: no randomness, no I/O, no mutable shared state -- the
    same `(site, query)` pair always returns the same float.
    """

    total = sum(
        curated_residue_quality(residue_key, query) for residue_key in site.residues
    )
    return total / len(site.residues)
