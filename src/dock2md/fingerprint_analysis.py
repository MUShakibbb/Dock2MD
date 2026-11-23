"""
fingerprint_analysis.py

Generic, study-agnostic descriptive statistics over an already-built
fingerprint set -- the routine characterization work every fingerprint
run needs (feature-count distribution, feature/residue/interaction-type
prevalence, pairwise similarity summary), regardless of what protein,
pocket, or study the fingerprints came from.

Motivation: a real ~300-compound benchmark needed two ad hoc,
throwaway scripts (~250 lines combined) to answer exactly these
questions, because Dock2MD could generate fingerprints and pairwise
similarities but could not describe them. This module closes that
package gap generically.

Deliberately contains NO residue names, NO biological interpretation,
and NO study-specific combination logic (e.g. "polar anchor
occupancy", "primary anchor" definitions) -- those belong to
downstream/external analysis, or to the requirement/profile layer,
never hard-coded here.

Pure computation + CSV writers only -- does not read interactions.csv,
does not know about PLIP, does not run reconstruction. Operates
entirely on an already-built `list[InteractionFingerprint]`.
"""

from __future__ import annotations

import csv
import statistics
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .fingerprint import InteractionFingerprint, jaccard_similarity
from .retention import parse_feature_key


def _quantile(sorted_values: list[float], fraction: float) -> float:
    if not sorted_values:
        return 0.0
    n = len(sorted_values)
    idx = fraction * (n - 1)
    lo = int(idx)
    hi = min(lo + 1, n - 1)
    frac = idx - lo
    return sorted_values[lo] + (sorted_values[hi] - sorted_values[lo]) * frac


# ==========================================================
# Fingerprint-level summary
# ==========================================================


@dataclass(frozen=True, slots=True)
class FingerprintSummary:
    fingerprint_count: int
    empty_fingerprint_count: int
    non_empty_fingerprint_count: int
    feature_count_min: int
    feature_count_max: int
    feature_count_mean: float
    feature_count_median: float
    feature_count_q1: float
    feature_count_q3: float
    observed_feature_count: int

    FIELDNAMES = (
        "fingerprint_count", "empty_fingerprint_count", "non_empty_fingerprint_count",
        "feature_count_min", "feature_count_max", "feature_count_mean",
        "feature_count_median", "feature_count_q1", "feature_count_q3",
        "observed_feature_count",
    )

    def to_row(self) -> dict:
        return {name: getattr(self, name) for name in self.FIELDNAMES}


def summarize_fingerprints(fingerprints: list[InteractionFingerprint]) -> FingerprintSummary:
    counts = sorted(fp.feature_count for fp in fingerprints)
    empty = sum(1 for c in counts if c == 0)
    observed = {feature for fp in fingerprints for feature in fp.features}

    return FingerprintSummary(
        fingerprint_count=len(fingerprints),
        empty_fingerprint_count=empty,
        non_empty_fingerprint_count=len(fingerprints) - empty,
        feature_count_min=counts[0] if counts else 0,
        feature_count_max=counts[-1] if counts else 0,
        feature_count_mean=statistics.mean(counts) if counts else 0.0,
        feature_count_median=statistics.median(counts) if counts else 0.0,
        feature_count_q1=_quantile(counts, 0.25),
        feature_count_q3=_quantile(counts, 0.75),
        observed_feature_count=len(observed),
    )


def write_fingerprint_summary_csv(
    summary: FingerprintSummary,
    path: Path,
    pairwise_summary: Optional["PairwiseSummary"] = None,
) -> None:
    """
    Single-row CSV -- one run's headline fingerprint statistics, plus
    (when computed) the pairwise Jaccard distribution summary merged
    into the same row -- kept as one file rather than a fifth,
    unrequested CSV, since it's the same "one run's descriptive
    statistics" concept.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    row = summary.to_row()
    fieldnames = list(FingerprintSummary.FIELDNAMES)

    if pairwise_summary is not None:
        pairwise_fields = [f for f in PairwiseSummary.FIELDNAMES if f != "fingerprint_count"]
        fieldnames.extend(f"pairwise_{name}" for name in pairwise_fields)
        pairwise_row = pairwise_summary.to_row()
        row.update({f"pairwise_{name}": pairwise_row[name] for name in pairwise_fields})
    else:
        pairwise_fields = [f for f in PairwiseSummary.FIELDNAMES if f != "fingerprint_count"]
        fieldnames.extend(f"pairwise_{name}" for name in pairwise_fields)
        row.update({f"pairwise_{name}": "" for name in pairwise_fields})

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerow(row)


# ==========================================================
# Canonical-feature prevalence
# ==========================================================


@dataclass(frozen=True, slots=True)
class FeaturePrevalenceRow:
    feature_key: str
    compound_count: int
    percentage: float

    FIELDNAMES = ("feature_key", "compound_count", "percentage")

    def to_row(self) -> dict:
        return {"feature_key": self.feature_key, "compound_count": self.compound_count,
                "percentage": round(self.percentage, 4)}


def compute_feature_prevalence(fingerprints: list[InteractionFingerprint]) -> list[FeaturePrevalenceRow]:
    """
    One row per canonical feature actually observed anywhere in this
    fingerprint set -- ranked most- to least-prevalent, ties broken by
    feature key for determinism. Prevalence is a plain frequency
    statistic; it is not, by itself, a claim of biological importance.
    """
    n = len(fingerprints)
    counter: Counter[str] = Counter()
    for fp in fingerprints:
        counter.update(fp.features)

    rows = [
        FeaturePrevalenceRow(feature, count, (100.0 * count / n) if n else 0.0)
        for feature, count in counter.items()
    ]
    rows.sort(key=lambda r: (-r.compound_count, r.feature_key))
    return rows


def write_feature_prevalence_csv(rows: list[FeaturePrevalenceRow], path: Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FeaturePrevalenceRow.FIELDNAMES)
        writer.writeheader()
        for row in rows:
            writer.writerow(row.to_row())


# ==========================================================
# Residue-engagement prevalence (any interaction type)
# ==========================================================


@dataclass(frozen=True, slots=True)
class ResiduePrevalenceRow:
    residue_key: str
    compound_count: int
    percentage: float
    interaction_type_breakdown: str

    FIELDNAMES = ("residue_key", "compound_count", "percentage", "interaction_type_breakdown")

    def to_row(self) -> dict:
        return {
            "residue_key": self.residue_key,
            "compound_count": self.compound_count,
            "percentage": round(self.percentage, 4),
            "interaction_type_breakdown": self.interaction_type_breakdown,
        }


def compute_residue_prevalence(fingerprints: list[InteractionFingerprint]) -> list[ResiduePrevalenceRow]:
    """
    One row per residue (chain:resname+resnum) that engages ANY
    interaction type in ANY fingerprint here -- "engagement" is
    residue-level, independent of interaction type, exactly the
    generic building block a study-specific rule (e.g. "GLN47 AND
    (ARG136 OR TYR356)") would need. No residue is ever hard-coded or
    assumed; every one comes from the data itself.
    """
    n = len(fingerprints)
    compounds_by_residue: dict[str, set[tuple[str, int]]] = {}
    types_by_residue: dict[str, Counter[str]] = {}

    for fp in fingerprints:
        residues_seen_this_fp: set[str] = set()
        for feature in fp.features:
            identity = parse_feature_key(feature)
            residue_key = f"{identity.chain}:{identity.resname}{identity.resnum}"
            compounds_by_residue.setdefault(residue_key, set()).add(fp.key)
            types_by_residue.setdefault(residue_key, Counter())[identity.interaction_type] += 1
            residues_seen_this_fp.add(residue_key)

    rows = []
    for residue_key, compound_keys in compounds_by_residue.items():
        count = len(compound_keys)
        breakdown = ";".join(
            f"{itype}:{cnt}" for itype, cnt in sorted(types_by_residue[residue_key].items())
        )
        rows.append(ResiduePrevalenceRow(
            residue_key=residue_key, compound_count=count,
            percentage=(100.0 * count / n) if n else 0.0,
            interaction_type_breakdown=breakdown,
        ))

    rows.sort(key=lambda r: (-r.compound_count, r.residue_key))
    return rows


def write_residue_prevalence_csv(rows: list[ResiduePrevalenceRow], path: Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=ResiduePrevalenceRow.FIELDNAMES)
        writer.writeheader()
        for row in rows:
            writer.writerow(row.to_row())


# ==========================================================
# Interaction-type prevalence (across every residue)
# ==========================================================


@dataclass(frozen=True, slots=True)
class InteractionTypePrevalenceRow:
    interaction_type: str
    compound_count: int
    percentage: float
    feature_occurrence_count: int

    FIELDNAMES = ("interaction_type", "compound_count", "percentage", "feature_occurrence_count")

    def to_row(self) -> dict:
        return {
            "interaction_type": self.interaction_type,
            "compound_count": self.compound_count,
            "percentage": round(self.percentage, 4),
            "feature_occurrence_count": self.feature_occurrence_count,
        }


def compute_interaction_type_prevalence(
    fingerprints: list[InteractionFingerprint],
) -> list[InteractionTypePrevalenceRow]:
    """
    One row per canonical interaction type actually observed anywhere
    in this fingerprint set -- `compound_count` is how many distinct
    compounds/poses have at least one feature of that type (any
    residue); `feature_occurrence_count` is the total number of
    distinct residue-features of that type across the whole set.
    """
    n = len(fingerprints)
    compounds_by_type: dict[str, set[tuple[str, int]]] = {}
    occurrence_by_type: Counter[str] = Counter()

    for fp in fingerprints:
        for feature in fp.features:
            identity = parse_feature_key(feature)
            compounds_by_type.setdefault(identity.interaction_type, set()).add(fp.key)
            occurrence_by_type[identity.interaction_type] += 1

    rows = [
        InteractionTypePrevalenceRow(
            interaction_type=itype, compound_count=len(compound_keys),
            percentage=(100.0 * len(compound_keys) / n) if n else 0.0,
            feature_occurrence_count=occurrence_by_type[itype],
        )
        for itype, compound_keys in compounds_by_type.items()
    ]
    rows.sort(key=lambda r: (-r.compound_count, r.interaction_type))
    return rows


def write_interaction_type_prevalence_csv(rows: list[InteractionTypePrevalenceRow], path: Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=InteractionTypePrevalenceRow.FIELDNAMES)
        writer.writeheader()
        for row in rows:
            writer.writerow(row.to_row())


# ==========================================================
# Prevalence-band counts (configurable thresholds)
# ==========================================================


def prevalence_band_counts(
    rows: list[FeaturePrevalenceRow], thresholds: tuple[float, ...] = (75.0, 50.0, 25.0),
    below: float = 5.0,
) -> dict[str, int]:
    """
    Configurable ">=X%"/"<Y%" feature counts -- generic bands, not tied
    to any one study's chosen cutoffs.
    """
    result = {f">={t:g}%": sum(1 for r in rows if r.percentage >= t) for t in thresholds}
    result[f"<{below:g}%"] = sum(1 for r in rows if r.percentage < below)
    return result


# ==========================================================
# Pairwise similarity summary (in-memory, no mandatory dense CSV)
# ==========================================================


@dataclass(frozen=True, slots=True)
class PairwiseSummary:
    """
    Computed directly from the in-memory fingerprint list -- O(n^2)
    time is unavoidable for an exact result, but this never requires
    writing the O(n^2) dense `pairwise.csv` artifact to disk merely to
    obtain summary statistics (see cli.py's `--pairwise` for the
    separate, still fully opt-in, persisted dense matrix).
    """

    fingerprint_count: int
    pair_count: int
    jaccard_min: float
    jaccard_max: float
    jaccard_mean: float
    jaccard_median: float
    jaccard_q1: float
    jaccard_q3: float

    FIELDNAMES = (
        "fingerprint_count", "pair_count", "jaccard_min", "jaccard_max",
        "jaccard_mean", "jaccard_median", "jaccard_q1", "jaccard_q3",
    )

    def to_row(self) -> dict:
        return {name: getattr(self, name) for name in self.FIELDNAMES}


def compute_pairwise_summary(fingerprints: list[InteractionFingerprint]) -> Optional[PairwiseSummary]:
    """Returns None for fewer than 2 fingerprints (no pair exists)."""
    ordered = sorted(fingerprints, key=lambda f: f.key)
    n = len(ordered)
    if n < 2:
        return None

    values = []
    for i in range(n):
        for j in range(i + 1, n):
            values.append(jaccard_similarity(ordered[i].features, ordered[j].features))

    sv = sorted(values)
    return PairwiseSummary(
        fingerprint_count=n,
        pair_count=len(values),
        jaccard_min=sv[0],
        jaccard_max=sv[-1],
        jaccard_mean=statistics.mean(sv),
        jaccard_median=statistics.median(sv),
        jaccard_q1=_quantile(sv, 0.25),
        jaccard_q3=_quantile(sv, 0.75),
    )


def most_similar_pairs(
    fingerprints: list[InteractionFingerprint], top_n: int = 10,
) -> list[tuple[str, str, float]]:
    """
    Top `top_n` non-identical (different identifier-or-pose) pairs by
    Jaccard similarity, descending, ties broken by label pair for
    determinism. Labels are "{identifier}_pose{pose}", matching
    `write_pairwise_csv`'s existing convention.
    """
    return _ranked_pairs(fingerprints, top_n, descending=True)


def least_similar_pairs(
    fingerprints: list[InteractionFingerprint], top_n: int = 10,
) -> list[tuple[str, str, float]]:
    """Bottom `top_n` pairs by Jaccard similarity, ascending."""
    return _ranked_pairs(fingerprints, top_n, descending=False)


def _ranked_pairs(
    fingerprints: list[InteractionFingerprint], top_n: int, *, descending: bool,
) -> list[tuple[str, str, float]]:
    ordered = sorted(fingerprints, key=lambda f: f.key)
    labels = [f"{fp.identifier}_pose{fp.pose}" for fp in ordered]

    pairs = []
    for i in range(len(ordered)):
        for j in range(i + 1, len(ordered)):
            value = jaccard_similarity(ordered[i].features, ordered[j].features)
            pairs.append((labels[i], labels[j], value))

    pairs.sort(key=lambda p: (-p[2] if descending else p[2], p[0], p[1]))
    return pairs[:top_n]


def write_pairwise_summary_csv(summary: PairwiseSummary, path: Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=PairwiseSummary.FIELDNAMES)
        writer.writeheader()
        writer.writerow(summary.to_row())
