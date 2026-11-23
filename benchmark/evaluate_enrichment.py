"""
evaluate_enrichment.py

The DEKOIS ranking benchmark's evaluation stage: turns Dock2MD ranking CSVs
into the enrichment numbers `docs/BENCHMARK_EVALUATION_SPEC.md` pre-registers.

**This script implements a frozen specification.** Every rule below is fixed
before any DEKOIS data exists, and the spec is the authority: if the two ever
disagree, this file is the bug. In particular it does not choose a tie policy,
an alpha, or a significance threshold at runtime -- those are decided in the
spec and encoded here as constants.

One script, one invocation shape, every arm of both experiments. There are
deliberately no per-arm branches: an evaluation that treats the arms
differently cannot support a comparison between them. The only per-EXPERIMENT
difference is which arm pair is contrasted and whether the tie bracket acts as
a gate (§0.2 vs §5.3) -- both declared in `EXPERIMENTS`, not scattered through
the code.

What it refuses to do
---------------------
- Rank a compound set that differs between arms (spec §3). A silent
  per-arm population difference makes the comparison meaningless while
  looking entirely normal, so it is a hard refusal rather than a warning.
- Compute a Wilcoxon test below 6 targets (spec §0.1, §5). At N=3 the best
  achievable two-sided p is 0.25, so a reported p-value could only mislead.
- Break ties randomly or by input order (spec §4). Both make the result
  depend on something that is not the science.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import statistics
import sys
from dataclasses import dataclass, field, asdict
from pathlib import Path
from typing import Optional

# --------------------------------------------------------------------------
# Frozen constants. These come from docs/BENCHMARK_EVALUATION_SPEC.md and are
# NOT runtime options -- exposing them as flags is how a pre-registered
# analysis quietly becomes a tuned one.
# --------------------------------------------------------------------------

BEDROC_ALPHA = 20.0          # spec §1: ~80% of weight in the top ~8%
EF_FRACTIONS = (0.01, 0.05)  # spec §1: EF@1% (secondary only), EF@5%
WILCOXON_MIN_N = 6           # spec §0.1: below this the test cannot reach 0.05
BOOTSTRAP_RESAMPLES = 10_000  # spec §5
BOOTSTRAP_SEED = 20260818    # spec §5: fixed and recorded
MIN_ACTIVES_PER_TARGET = 5   # spec §6.1 gate 5
MIN_COVERAGE = 0.95          # spec §6.1 gate 2
MAX_REDOCK_RMSD_A = 2.0      # spec §6.1 gate 1
MIN_VALID_TARGETS = 3        # spec §6.2

TIE_POLICIES = ("pessimistic", "optimistic")  # spec §4; pessimistic is headline
HEADLINE_TIE_POLICY = "pessimistic"


class EvaluationError(Exception):
    """A pre-registered rule was violated. Never downgraded to a warning."""


# --------------------------------------------------------------------------
# Ranked-list construction
# --------------------------------------------------------------------------

def sort_key_for_engine(engine: str) -> bool:
    """
    Return True when a LOWER metric value is better.

    Docking scores are engine-directional: Vina/smina report binding free
    energy, so more negative is better. Similarity metrics are always
    higher-is-better. Getting this backwards silently inverts every ranking,
    which is why it is resolved from the engine rather than guessed from the
    values' signs.
    """
    return engine.lower() in {"vina", "smina", "rdock", "autodock4"}


def build_ranked_labels(
    rows: list[tuple[str, float, int]],
    *,
    lower_is_better: bool,
    tie_policy: str,
) -> list[list[int]]:
    """
    Sort (identifier, score, label) into the best-first list of [label] rows
    RDKit's scoring functions expect.

    RDKit neither sorts nor resolves ties -- it reads the order given. The tie
    policy is therefore this function's entire responsibility, and it is
    result-determining: on an all-tied list, optimistic scores a perfect
    BEDROC of 1.0 and pessimistic scores 0.0 from identical data.

    `pessimistic` places decoys before actives within a tie (lower bound on
    what the ranking can claim); `optimistic` places actives first (upper
    bound). Both are computed for every reported number so the bracket is
    always visible.
    """
    if tie_policy not in TIE_POLICIES:
        raise EvaluationError(
            f"tie_policy must be one of {TIE_POLICIES}, got {tie_policy!r}. "
            "Random and input-order tie-breaking are prohibited by spec §4."
        )

    # Primary key: the score. Secondary key: the label, oriented so that the
    # policy decides who wins a tie. `sorted` is stable, but we never rely on
    # that -- input order must not influence the result.
    actives_first_within_tie = tie_policy == "optimistic"

    def key(row: tuple[str, float, int]):
        _identifier, score, label = row
        primary = score if lower_is_better else -score
        # Within equal primary: 0 sorts before 1. To put actives (label 1)
        # first we invert the label; to put them last we use it as-is.
        secondary = -label if actives_first_within_tie else label
        return (primary, secondary)

    return [[label] for _identifier, _score, label in sorted(rows, key=key)]


def tie_diagnostics(scores: list[float], *, top_fraction: float = 0.05) -> dict:
    """
    Per-arm tie structure (spec §4).

    Reported because the arms are not tied equally: binary interaction
    similarity is a ratio of small integer counts and ties heavily, while
    geometry weighting makes the score continuous and breaks those ties by
    construction. Without these numbers, an improvement produced purely by
    finer granularity is indistinguishable from one produced by better
    science.
    """
    n = len(scores)
    if n == 0:
        return {
            "n": 0, "distinct_values": 0, "fraction_in_ties": 0.0,
            "largest_tie_group": 0, "distinct_values_in_top_fraction": 0,
        }

    counts: dict[float, int] = {}
    for s in scores:
        counts[s] = counts.get(s, 0) + 1

    in_ties = sum(c for c in counts.values() if c > 1)
    top_n = max(1, int(round(n * top_fraction)))
    top_scores = sorted(scores, reverse=True)[:top_n]

    return {
        "n": n,
        "distinct_values": len(counts),
        "fraction_in_ties": round(in_ties / n, 6),
        "largest_tie_group": max(counts.values()),
        "distinct_values_in_top_fraction": len(set(top_scores)),
    }


# --------------------------------------------------------------------------
# Metrics
# --------------------------------------------------------------------------

def compute_metrics(ranked_labels: list[list[int]]) -> dict:
    """BEDROC(alpha=20), EF@1%, EF@5%, ROC-AUC over a pre-sorted list."""
    from rdkit.ML.Scoring.Scoring import CalcBEDROC, CalcEnrichment, CalcAUC

    n_actives = sum(row[0] for row in ranked_labels)
    if n_actives == 0:
        raise EvaluationError(
            "no actives in the ranked list -- enrichment is undefined. "
            "This should have been caught by spec §6.1 gate 5."
        )

    ef = CalcEnrichment(ranked_labels, 0, list(EF_FRACTIONS))
    return {
        "bedroc_alpha20": float(CalcBEDROC(ranked_labels, 0, BEDROC_ALPHA)),
        "ef_1pct": float(ef[0]),
        "ef_5pct": float(ef[1]),
        "roc_auc": float(CalcAUC(ranked_labels, 0)),
    }


# --------------------------------------------------------------------------
# Inputs
# --------------------------------------------------------------------------

@dataclass
class TargetInputs:
    """One target's per-arm rankings plus its labels and gate evidence."""
    target_id: str
    engine: str
    # arm name -> {identifier: score}
    arm_scores: dict[str, dict[str, float]]
    # identifier -> 1 active / 0 decoy
    labels: dict[str, int]
    redock_rmsd_A: Optional[float] = None
    coverage: Optional[float] = None
    reference_feature_count: Optional[int] = None
    # Spec §3.0: the co-crystallized ligand is docked as part of the library,
    # so it lands here and would score 1.0 against itself. It defines the
    # fingerprint; it is NOT a member of the population enrichment is measured
    # over. Declared explicitly rather than guessed from an identifier, because
    # string-matching a name is exactly how this goes wrong silently.
    reference_id: Optional[str] = None
    # Which arms are lower-is-better, by name. Derived from each arm's ranked
    # metric, never from its position or its name -- an evaluator that infers
    # direction from a string breaks the moment an arm is renamed.
    lower_is_better_arms: tuple[str, ...] = ()
    # DD-233: the reference row's `fingerprint_similarity` in each arm's
    # ranking, when the file carries that column. Information only.
    reference_similarity_by_arm: dict[str, Optional[float]] = field(
        default_factory=dict)


@dataclass
class GateResult:
    target_id: str
    passed: bool
    failures: list[str] = field(default_factory=list)


def apply_target_gates(t: TargetInputs, evaluable: set[str]) -> GateResult:
    """
    Spec §6.1. Every gate is checked BEFORE any enrichment number for the
    target is computed, so a gate can never be evaluated with knowledge of
    the result it would exclude.
    """
    failures: list[str] = []

    if t.redock_rmsd_A is None:
        failures.append("gate1_redock: no RMSD recorded")
    elif t.redock_rmsd_A > MAX_REDOCK_RMSD_A:
        failures.append(
            f"gate1_redock: top-scored pose RMSD {t.redock_rmsd_A:.2f} A "
            f"> {MAX_REDOCK_RMSD_A} A"
        )

    if t.coverage is None:
        failures.append("gate2_coverage: no coverage recorded")
    elif t.coverage < MIN_COVERAGE:
        failures.append(
            f"gate2_coverage: {t.coverage:.3f} < {MIN_COVERAGE}"
        )

    if not t.reference_feature_count:
        failures.append(
            "gate3_reference: reference fingerprint is empty -- similarity "
            "would be trivially zero for every compound"
        )

    arms = sorted(t.arm_scores)
    if len(arms) < 2:
        failures.append(f"gate4_arm_parity: need >=2 arms, got {arms}")

    n_actives = sum(t.labels.get(i, 0) for i in evaluable)
    if n_actives < MIN_ACTIVES_PER_TARGET:
        failures.append(
            f"gate5_labels: {n_actives} actives among evaluable compounds "
            f"< {MIN_ACTIVES_PER_TARGET}"
        )
    unlabelled = [i for i in evaluable if i not in t.labels]
    if unlabelled:
        failures.append(
            f"gate5_labels: {len(unlabelled)} evaluable compounds carry no "
            f"active/decoy label (e.g. {unlabelled[:3]})"
        )

    return GateResult(t.target_id, not failures, failures)


def evaluable_set(t: TargetInputs) -> set[str]:
    """
    Spec §3: a compound counts only if EVERY arm produced a finite score for
    it, and it is then dropped from all arms together.

    Note what is NOT excluded: a score of 0.0 is a real measurement (the pose
    reproduced none of the reference's interactions) and is retained, ranked
    last. Merging "scored zero" with "no data" would delete exactly the true
    negatives that make enrichment meaningful.
    """
    sets = []
    for scores in t.arm_scores.values():
        sets.append({
            i for i, s in scores.items()
            if s is not None and s == s and s not in (float("inf"), float("-inf"))
        })
    if not sets:
        return set()
    common = set.intersection(*sets)
    # Spec §3.0: the reference defines the fingerprint and is excluded from the
    # enrichment population. It stays in the ranking output as a sanity
    # diagnostic (see `reference_diagnostic`), but it scores 1.0 against itself
    # and would take rank 1 in every similarity arm -- an artefact, not a result.
    if t.reference_id is not None:
        common = common - {t.reference_id}
    return common


def reference_diagnostic(t: TargetInputs) -> dict:
    """
    Spec §3.0 point 3: the reference is excluded from enrichment but stays
    visible in the output.

    DD-232/DD-233. §3.0 also said the reference "should appear at rank 1 with
    similarity ≈ 1.0" and treated anything else as a broken pipeline. That
    expectation is withdrawn (DD-232). The library holds the *docked* crystal
    ligand while the fingerprint comes from the *crystal* pose, so a
    self-similarity below 1.0 is expected. In a blended arm, rank does not
    follow similarity at all. The pipeline check that replaces it
    (reference-path consistency, DD-232) is a separate, per-target step.

    What remains here is information: the reference's score and rank in each
    arm, and its `fingerprint_similarity` where the ranking file records one.
    Nothing is keyed on the `is_reference_compound` marker as a statement about
    pose identity -- it matches on (compound_id, pose index), not coordinates.
    Nothing here warns and nothing gates.
    """
    if t.reference_id is None:
        return {"declared": False}

    out: dict = {
        "declared": True, "reference_id": t.reference_id, "arms": {},
        "self_match_rule": "withdrawn by DD-232; reported for information only",
    }
    for arm, scores in sorted(t.arm_scores.items()):
        score = scores.get(t.reference_id)
        if score is None:
            out["arms"][arm] = {"present": False}
            continue
        lower_better = arm in t.lower_is_better_arms
        better = [s for s in scores.values()
                  if (s < score if lower_better else s > score)]
        out["arms"][arm] = {
            "present": True,
            "score": score,
            "rank": len(better) + 1,
            "n_ranked": len(scores),
            "fingerprint_similarity": t.reference_similarity_by_arm.get(arm),
        }
    return out


def read_reference_similarity(path: Path, *, id_column: str,
                              reference_id: str) -> Optional[float]:
    """DD-233: the reference row's fingerprint_similarity, or None when the
    file has no such column or the row carries no parseable value."""
    with path.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        if "fingerprint_similarity" not in (reader.fieldnames or []):
            return None
        for row in reader:
            if row.get(id_column) == reference_id:
                try:
                    return float(row["fingerprint_similarity"])
                except (TypeError, ValueError):
                    return None
    return None


def assert_arm_parity(t: TargetInputs, evaluable: set[str]) -> None:
    """Spec §3.4 -- hard refusal, never a warning."""
    for arm, scores in t.arm_scores.items():
        missing = evaluable - set(scores)
        if missing:
            raise EvaluationError(
                f"{t.target_id}/{arm}: {len(missing)} evaluable compounds "
                f"absent from this arm. The arms must rank an identical "
                f"population (spec §3)."
            )


# --------------------------------------------------------------------------
# Per-target and cross-target evaluation
# --------------------------------------------------------------------------

def evaluate_target(t: TargetInputs) -> dict:
    """All arms x both tie policies for one target."""
    evaluable = evaluable_set(t)
    assert_arm_parity(t, evaluable)

    gate = apply_target_gates(t, evaluable)
    result = {
        "target_id": t.target_id,
        "engine": t.engine,
        "n_evaluable": len(evaluable),
        "n_actives": sum(t.labels.get(i, 0) for i in evaluable),
        "gate_passed": gate.passed,
        "gate_failures": gate.failures,
        "arms": {},
    }
    if not gate.passed:
        return result  # excluded: no enrichment number is computed at all

    lower_is_better_by_arm = {
        arm: (arm in t.lower_is_better_arms) for arm in t.arm_scores
    }

    for arm, scores in sorted(t.arm_scores.items()):
        rows = [(i, scores[i], t.labels[i]) for i in sorted(evaluable)]
        entry = {
            "tie_diagnostics": tie_diagnostics([r[1] for r in rows]),
            "metrics": {},
        }
        for policy in TIE_POLICIES:
            ranked = build_ranked_labels(
                rows,
                lower_is_better=lower_is_better_by_arm[arm],
                tie_policy=policy,
            )
            entry["metrics"][policy] = compute_metrics(ranked)
        result["arms"][arm] = entry

    result["reference_diagnostic"] = reference_diagnostic(t)
    return result


def bootstrap_median_ci(
    deltas: list[float], *, resamples: int = BOOTSTRAP_RESAMPLES,
    seed: int = BOOTSTRAP_SEED,
) -> dict:
    """Percentile bootstrap CI of the median delta, over targets (spec §5)."""
    import random as _random

    if not deltas:
        return {"median": None, "ci95_low": None, "ci95_high": None, "n": 0}
    rng = _random.Random(seed)
    n = len(deltas)
    medians = []
    for _ in range(resamples):
        sample = [deltas[rng.randrange(n)] for _ in range(n)]
        medians.append(statistics.median(sample))
    medians.sort()
    lo = medians[int(0.025 * resamples)]
    hi = medians[min(int(0.975 * resamples), resamples - 1)]
    return {
        "median": statistics.median(deltas),
        "ci95_low": lo,
        "ci95_high": hi,
        "n": n,
        "resamples": resamples,
        "seed": seed,
    }


def contrast(
    per_target: list[dict], arm_a: str, arm_b: str, metric: str,
    *, tie_policy: str = HEADLINE_TIE_POLICY,
) -> dict:
    """
    One pre-registered contrast (spec §2, §5).

    A paired observation is ONE TARGET -- compounds are not the unit, since
    the endpoints are per-target scalars over whole ranked lists and pairing
    on compounds would inflate N by orders of magnitude while ignoring
    within-target correlation.
    """
    included = [t for t in per_target if t["gate_passed"]]
    deltas, per_target_rows = [], []
    for t in included:
        a = t["arms"][arm_a]["metrics"][tie_policy][metric]
        b = t["arms"][arm_b]["metrics"][tie_policy][metric]
        d = b - a
        deltas.append(d)
        per_target_rows.append(
            {"target_id": t["target_id"], arm_a: a, arm_b: b, "delta": d}
        )

    out = {
        "contrast": f"{arm_a} -> {arm_b}",
        "metric": metric,
        "tie_policy": tie_policy,
        "n_targets": len(deltas),
        "per_target": per_target_rows,   # always reported, never only pooled
        "bootstrap": bootstrap_median_ci(deltas),
        "n_exact_zero_deltas": sum(1 for d in deltas if d == 0.0),
        "wilcoxon": None,
        "wilcoxon_withheld_reason": None,
    }

    if len(deltas) < WILCOXON_MIN_N:
        out["wilcoxon_withheld_reason"] = (
            f"N={len(deltas)} < {WILCOXON_MIN_N}: the exact two-sided paired "
            f"Wilcoxon cannot reach p<0.05 at this N regardless of the data "
            f"(best achievable p at N=3 is 0.25), so no test is computed and "
            f"no significance claim is available. Spec §0.1."
        )
    else:
        from scipy.stats import wilcoxon
        try:
            res = wilcoxon(deltas, alternative="two-sided", method="exact")
        except TypeError:  # older scipy
            res = wilcoxon(deltas, alternative="two-sided", mode="exact")
        out["wilcoxon"] = {
            "statistic": float(res.statistic), "p_value": float(res.pvalue),
            "n": len(deltas), "alternative": "two-sided", "method": "exact",
        }
    return out


def bracket_verdict(per_target: list[dict], arm_a: str, arm_b: str,
                    metric: str) -> dict:
    """
    Spec §4's decision rule, applied mechanically rather than by judgement
    after seeing the numbers.

    If the sign of the median delta is not the same under BOTH tie policies,
    the contrast is "not separable from tie-breaking" and does not support
    enabling Geometry -- however large the pessimistic number is.
    """
    signs = {}
    for policy in TIE_POLICIES:
        c = contrast(per_target, arm_a, arm_b, metric, tie_policy=policy)
        m = c["bootstrap"]["median"]
        signs[policy] = None if m is None else (0 if m == 0 else (1 if m > 0 else -1))

    consistent = (
        signs[TIE_POLICIES[0]] is not None
        and signs[TIE_POLICIES[0]] == signs[TIE_POLICIES[1]]
    )
    return {
        "contrast": f"{arm_a} -> {arm_b}",
        "metric": metric,
        "median_delta_sign": signs,
        "separable_from_tie_breaking": consistent,
        "verdict": (
            "direction consistent under both tie policies"
            if consistent else
            "NOT separable from tie-breaking -- reported as a granularity "
            "effect, not attributed to the arm's scoring change (spec §4)"
        ),
    }


# --------------------------------------------------------------------------
# I/O
# --------------------------------------------------------------------------

REFERENCE_COLUMN = "is_reference_compound"


def resolve_score_column(entry: dict, arm: str, fallback: Optional[str]) -> str:
    """
    DD-230. Which column holds THIS arm's ordering.

    A single global `--score-column` cannot express Experiment B: its two arms
    rank on different columns by construction. `baseline` is
    `single`/`docking_score`, so the ordering column is `docking_score`;
    `dock2md` is `weighted_rank_sum`, whose ordering column is
    `aggregate_rank_value`.

    That is not a formatting detail. `docking_score` is a BASE column of every
    `final_ranking.csv` (`ranking._base_fieldnames`), so it is present in BOTH
    arms' files. A global `--score-column docking_score` therefore reads a
    real column in both and silently scores the `dock2md` arm on the raw
    docking score instead of its weighted rank sum -- the run completes,
    reports a near-null, and nothing raises. That is the DD-189 failure mode
    (one shared column cannot be correct for two files with different
    schemas), and it is refused here rather than warned about.

    Resolution order: the manifest's per-arm `score_columns[arm]`, else the
    global `--score-column`. There is still NO default -- an arm resolving to
    nothing is refused -- so DD-189's guarantee ("always state the ordering
    explicitly") is preserved; it can simply now be stated per arm.

    This is a per-arm READ, not a per-arm EVALUATION: every arm still passes
    through identical metrics, gates and tie policies. Reading each arm on its
    own ordering is what makes the arms comparable in the first place.
    """
    per_arm = entry.get("score_columns") or {}
    if not isinstance(per_arm, dict):
        raise EvaluationError(
            f"target {entry.get('target_id')!r}: `score_columns` must be a "
            f"mapping of arm -> column name, got {type(per_arm).__name__}."
        )
    unknown = sorted(set(per_arm) - set(entry.get("arms", {})))
    if unknown:
        raise EvaluationError(
            f"target {entry.get('target_id')!r}: `score_columns` names arm(s) "
            f"{unknown} that this target does not declare (arms: "
            f"{sorted(entry.get('arms', {}))}). A mistyped arm name would "
            f"otherwise be ignored and the global fallback used silently."
        )
    # An arm that IS named must name a real column. `per_arm.get(arm) or
    # fallback` let `score_columns: {dock2md: ""}` fall through to the global
    # column -- the exact wrong-ordering read this function exists to refuse,
    # completing with exit 0.
    if arm in per_arm:
        column = per_arm[arm]
        if not isinstance(column, str) or not column.strip():
            raise EvaluationError(
                f"target {entry.get('target_id')!r}: `score_columns[{arm!r}]` "
                f"is {column!r}; it must be a non-empty column name. Omit the "
                f"arm from `score_columns` to use --score-column instead."
            )
        return column
    column = fallback
    if not column:
        raise EvaluationError(
            f"target {entry.get('target_id')!r}: no score column for arm "
            f"{arm!r}. State it as `score_columns[{arm!r}]` in the manifest, "
            f"or pass --score-column. There is no default: the correct column "
            f"depends on the arm's ranking strategy (the raw metric name for "
            f"`single`, `aggregate_rank_value` for an aggregate strategy), so "
            f"guessing would silently evaluate the wrong ordering (DD-189)."
        )
    return column


# Columns whose direction `final_ranking.csv` fixes by construction: both are
# ranks, ascending-is-better (ranking.py sorts the aggregate ascending).
_RANK_COLUMNS_LOWER_IS_BETTER = ("aggregate_rank_value", "final_rank")


def verify_score_direction(path: Path, *, column: str, lower_is_better: bool
                           ) -> str:
    """
    DD-230. Check the manifest's direction for this arm against what the
    ranking file itself says, and return how the direction was established.

    Naming a per-arm column made a second silent failure reachable: an arm
    read on `aggregate_rank_value` but left out of `lower_is_better_arms`
    defaults to higher-is-better and is scored backwards, with exit 0. Where
    the file fixes the direction -- a rank column, or `docking_score` with its
    own `docking_score_direction` -- a disagreement is refused. Any other
    column carries no direction in the file, so the manifest is the only
    source and that is what gets recorded.
    """
    manifest_says = "lower_is_better" if lower_is_better else "higher_is_better"
    if column in _RANK_COLUMNS_LOWER_IS_BETTER:
        file_says = "lower_is_better"
        basis = f"rank column ({column})"
    elif column == "docking_score":
        with path.open(newline="", encoding="utf-8") as fh:
            reader = csv.DictReader(fh)
            if "docking_score_direction" not in (reader.fieldnames or []):
                return "manifest (file records no docking_score_direction)"
            seen = {row["docking_score_direction"] for row in reader
                    if row.get("docking_score_direction")}
        if len(seen) != 1:
            raise EvaluationError(
                f"{path}: docking_score_direction is {sorted(seen) or 'empty'}; "
                f"expected exactly one direction for the whole ranking."
            )
        file_says = seen.pop()
        basis = "file (docking_score_direction)"
    else:
        return "manifest (column carries no direction in the file)"
    if file_says != manifest_says:
        raise EvaluationError(
            f"{path}: column {column!r} is {file_says} in the ranking file, but "
            f"the manifest scores this arm as {manifest_says}. Fix "
            f"`lower_is_better_arms`; scoring it as declared would invert the "
            f"ordering."
        )
    return basis


def read_ranking_csv(path: Path, *, id_column: str, score_column: str
                     ) -> tuple[dict[str, float], Optional[str]]:
    """
    Return this arm's {identifier: score}, plus the reference identifier if
    Dock2MD marked one.

    DD-183 added `is_reference_compound` to `final_ranking.csv`, so the
    reference is identifiable from the ranking itself rather than by
    string-matching a name or hand-copying an id into the manifest. Reading it
    here means the exclusion follows what Dock2MD ACTUALLY marked, and a
    manifest that disagrees can be caught instead of silently winning.
    """
    scores: dict[str, float] = {}
    reference: Optional[str] = None
    with path.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        fields = reader.fieldnames or []
        for col in (id_column, score_column):
            if col not in fields:
                raise EvaluationError(
                    f"{path}: column {col!r} not found; available: {fields}"
                )
        has_ref_col = REFERENCE_COLUMN in fields
        for row in reader:
            identifier = row[id_column]
            if has_ref_col and str(row[REFERENCE_COLUMN]).strip().lower() == "true":
                if reference is not None and reference != identifier:
                    raise EvaluationError(
                        f"{path}: two compounds are marked "
                        f"{REFERENCE_COLUMN}: {reference!r} and {identifier!r}. "
                        f"Exactly one reference defines the fingerprint."
                    )
                reference = identifier
            raw = row[score_column]
            if raw is None or raw == "":
                continue
            try:
                scores[identifier] = float(raw)
            except ValueError:
                continue  # unparseable == no data; spec §3 drops it from all arms
    return scores, reference


def read_labels_csv(path: Path, *, id_column: str, label_column: str
                    ) -> dict[str, int]:
    labels: dict[str, int] = {}
    with path.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            raw = str(row[label_column]).strip().lower()
            if raw in ("1", "active", "true"):
                labels[row[id_column]] = 1
            elif raw in ("0", "decoy", "inactive", "false"):
                labels[row[id_column]] = 0
            else:
                raise EvaluationError(
                    f"{path}: unrecognised activity label {row[label_column]!r} "
                    f"for {row[id_column]!r}. Spec §6.1 gate 5 requires exactly "
                    f"one unambiguous label per compound."
                )
    return labels


def parse_sha256sums(path: Path) -> dict[str, str]:
    """
    Read a standard `sha256sum` manifest: `<hash>  <relative path>` per line.

    Standard format on purpose -- it is generated and checkable with
    `sha256sum -c` by anyone, including a reviewer with no Dock2MD installed.
    A bespoke format would make the provenance chain verifiable only by us,
    which defeats a large part of the point.
    """
    sums: dict[str, str] = {}
    for lineno, line in enumerate(path.read_text().splitlines(), 1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split(None, 1)
        if len(parts) != 2 or len(parts[0]) != 64:
            raise EvaluationError(
                f"{path}:{lineno}: not a sha256sum line: {line!r}"
            )
        digest, name = parts
        sums[name.lstrip("*").strip()] = digest.lower()
    if not sums:
        raise EvaluationError(f"{path}: no checksums listed")
    return sums


def verify_frozen_dataset(root: Path, checksums_file: Path) -> dict:
    """
    Verify that every artifact in the frozen dataset still hashes to what it
    hashed to when the campaign froze it.

    This is what turns "Experiment B reuses Experiment A's complexes" from an
    assertion into a checkable fact. The failure it guards against is silent:
    complexes regenerated for a tidier output directory, a re-docked pose set,
    an interactions.csv rebuilt after a code change. None of those announce
    themselves, and all of them make the two experiments incomparable while
    their numbers still look entirely normal.

    Refuses on ANY mismatch or missing file. There is no "warn and continue"
    here -- a benchmark that proceeds over a changed dataset produces a result
    nobody can interpret afterwards.
    """
    declared = parse_sha256sums(checksums_file)
    missing, changed, verified = [], [], []
    for name, expected in sorted(declared.items()):
        target = (root / name)
        if not target.exists():
            missing.append(name)
            continue
        actual = sha256(target)
        (verified if actual == expected else changed).append(name)

    if missing or changed:
        raise EvaluationError(
            "frozen dataset does not match its checksums "
            f"({checksums_file}):\n"
            + (f"  MISSING: {missing}\n" if missing else "")
            + (f"  CHANGED: {changed}\n" if changed else "")
            + "  Any regeneration makes this a NEW frozen dataset: re-run "
              "every arm of both experiments against it rather than mixing "
              "results computed over different inputs."
        )
    return {
        "checksums_file": str(checksums_file),
        "root": str(root),
        "n_verified": len(verified),
        "artifacts": verified,
    }


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run_manifest(targets: list[TargetInputs], extra: dict) -> dict:
    """Spec §8: every number must be regenerable from what this records."""
    return {
        "spec": "docs/BENCHMARK_EVALUATION_SPEC.md",
        "frozen_constants": {
            "bedroc_alpha": BEDROC_ALPHA,
            "ef_fractions": list(EF_FRACTIONS),
            "wilcoxon_min_n": WILCOXON_MIN_N,
            "bootstrap_resamples": BOOTSTRAP_RESAMPLES,
            "bootstrap_seed": BOOTSTRAP_SEED,
            "headline_tie_policy": HEADLINE_TIE_POLICY,
            "min_actives_per_target": MIN_ACTIVES_PER_TARGET,
            "min_coverage": MIN_COVERAGE,
            "max_redock_rmsd_A": MAX_REDOCK_RMSD_A,
            "min_valid_targets": MIN_VALID_TARGETS,
        },
        "targets": [t.target_id for t in targets],
        **extra,
    }


# Each experiment declares ONE contrast, as an ordered (control, test) arm
# pair. Spec §2: the two experiments are never pooled -- they answer different
# questions on different arm pairs, and only Experiment A gates Geometry.
EXPERIMENTS = {
    "A": {
        "name": "Geometry ablation",
        "contrast": ("g0", "g1"),
        # §0.2's granularity confound is specific to this contrast, so the
        # bracket rule is applied here as a gate.
        "apply_tie_bracket": True,
    },
    "B": {
        "name": "final benchmark",
        "contrast": ("baseline", "dock2md"),
        # §5.3: B's tie structure differs and must be characterised on its own
        # terms. Diagnostics are still reported for both arms; the bracket is
        # computed and reported but NOT treated as a gate without that
        # characterisation.
        "apply_tie_bracket": False,
    },
}


def evaluate_all(targets: list[TargetInputs], experiment: str) -> dict:
    """Full evaluation of ONE experiment: per-target metrics, its contrast,
    the tie bracket, and the run verdict."""
    if experiment not in EXPERIMENTS:
        raise EvaluationError(
            f"unknown experiment {experiment!r}; expected one of "
            f"{sorted(EXPERIMENTS)} (spec §2)."
        )
    design = EXPERIMENTS[experiment]

    per_target = [evaluate_target(t) for t in targets]
    included = [t for t in per_target if t["gate_passed"]]

    report = {
        "experiment": experiment,
        "experiment_name": design["name"],
        "per_target": per_target,
        "n_targets_total": len(per_target),
        "n_targets_included": len(included),
        "contrasts": {},
        "tie_bracket": {},
    }

    arms_present = sorted({a for t in included for a in t["arms"]})
    a, b = design["contrast"]
    pairs = []
    if a in arms_present and b in arms_present:
        pairs.append((a, b))
    elif included:
        raise EvaluationError(
            f"experiment {experiment} declares arms {a!r} and {b!r}, but the "
            f"included targets carry {arms_present}. An experiment must be "
            f"evaluated on the arms it declares (spec §2)."
        )

    for a, b in pairs:
        for metric in ("bedroc_alpha20", "ef_1pct", "ef_5pct", "roc_auc"):
            key = f"{a}_vs_{b}:{metric}"
            report["contrasts"][key] = contrast(included, a, b, metric)
        # The bracket is computed on the PRIMARY endpoint for both experiments
        # -- the diagnostics are cheap and always worth having. Whether it acts
        # as a GATE is per-experiment (§0.2 vs §5.3).
        verdict = bracket_verdict(included, a, b, "bedroc_alpha20")
        verdict["acts_as_gate"] = design["apply_tie_bracket"]
        if not design["apply_tie_bracket"]:
            verdict["note"] = (
                "Reported, not gating. Spec §5.3: this experiment's tie "
                "structure must be characterised on its own terms before the "
                "bracket rule is applied as a decision rule, because §0.2's "
                "granularity mechanism is specific to the g0/g1 contrast."
            )
        report["tie_bracket"][f"{a}_vs_{b}"] = verdict

    run_ok = len(included) >= MIN_VALID_TARGETS and bool(pairs)
    report["run_valid"] = run_ok
    report["run_verdict"] = (
        "valid run"
        if run_ok else
        f"FAILED run: {len(included)} target(s) passed the gates "
        f"(need >={MIN_VALID_TARGETS}) or arms missing. Spec §6.2: a failed "
        f"run produces no enrichment claim of any kind."
    )
    return report


def main(argv: Optional[list[str]] = None) -> int:
    p = argparse.ArgumentParser(
        description="Evaluate one DEKOIS ranking experiment (A: Geometry "
                    "ablation, g0 vs g1; B: final benchmark, baseline vs "
                    "dock2md) per docs/BENCHMARK_EVALUATION_SPEC.md (frozen).",
    )
    p.add_argument("--manifest", required=True, type=Path,
                   help="JSON describing targets, per-arm ranking CSVs, labels "
                        "and gate evidence. May declare `experiment`.")
    p.add_argument("--experiment", choices=sorted(EXPERIMENTS), default=None,
                   help="Which experiment these arms belong to. Required "
                        "unless the manifest declares it.")
    p.add_argument("-o", "--output", required=True, type=Path,
                   help="Output JSON report path.")
    # DD-189: final_ranking.csv (dock2md rank's real output) and labels.csv
    # (the frozen corpus's own artifact) genuinely use different identifier
    # columns -- compound_id and identifier respectively -- so one shared
    # --id-column can never be correct for both files at once. Split into
    # two, each defaulted to its own file's REAL schema (verified against
    # actual dock2md rank / labels.csv output, not assumed).
    p.add_argument("--ranking-id-column", default="compound_id",
                   help="Identifier column in final_ranking.csv.")
    p.add_argument("--labels-id-column", default="identifier",
                   help="Identifier column in labels.csv.")
    # DD-189: no default. Which column holds "the score this arm ranked on"
    # depends on the ranking strategy (the raw metric name for `single`,
    # `aggregate_rank_value` for `rank_sum`/`weighted_rank_sum` -- see
    # write_final_ranking_csv) and differs between Experiment A and
    # Experiment B. A default here previously silently assumed Experiment
    # A's shape (or, worse, a column that matched neither) -- REQUIRED
    # forces every caller to state which ordering it is actually
    # evaluating, rather than inheriting one experiment's assumption by
    # accident.
    p.add_argument("--score-column", default=None,
                   help="Fallback column holding the score each arm ranked on "
                        "-- the raw metric name for `single` strategy, "
                        "`aggregate_rank_value` for `rank_sum`/"
                        "`weighted_rank_sum`. Still NO default: an arm that "
                        "resolves to no column at all is refused, so the "
                        "ordering is always stated explicitly (DD-189). When "
                        "the arms rank on DIFFERENT columns -- Experiment B: "
                        "`baseline` on `docking_score`, `dock2md` on "
                        "`aggregate_rank_value` -- declare per-arm "
                        "`score_columns: {arm: column}` in the manifest, which "
                        "overrides this fallback for the named arms (DD-230).")
    p.add_argument("--label-column", default="activity")
    p.add_argument("--require-frozen-dataset", action="store_true",
                   help="Refuse any target that does not declare and verify\n                        a `frozen_dataset`. Use for manuscript runs: it turns\n                        'the inputs are the frozen ones' from an assumption\n                        into a checked precondition.")
    args = p.parse_args(argv)

    spec = json.loads(args.manifest.read_text(encoding="utf-8"))
    targets, checksums, provenance = [], {}, {}
    arm_orderings: dict[str, dict[str, dict]] = {}
    for entry in spec["targets"]:
        # Verify the frozen dataset BEFORE reading anything from it, so a
        # drifted artifact is refused rather than quietly scored.
        frozen = entry.get("frozen_dataset")
        if frozen:
            root = Path(frozen["root"])
            sums_file = Path(frozen.get("checksums", root / "checksums.sha256"))
            try:
                provenance[entry["target_id"]] = verify_frozen_dataset(root, sums_file)
            except EvaluationError as exc:
                print(f"REFUSED: {entry['target_id']}: {exc}", file=sys.stderr)
                return 2
        elif args.require_frozen_dataset:
            print(f"REFUSED: {entry['target_id']} declares no `frozen_dataset`, "
                  f"and --require-frozen-dataset was given. A manuscript run "
                  f"must verify its inputs rather than trust them.",
                  file=sys.stderr)
            return 2

        arm_scores = {}
        marked_references: dict[str, str] = {}
        for arm, csv_path in entry["arms"].items():
            path = Path(csv_path)
            # DD-230: each arm is read on ITS OWN ordering column. A single
            # global --score-column would silently score Experiment B's
            # `dock2md` arm on its raw docking_score (a base column present in
            # both arms' files) instead of its aggregate_rank_value.
            lower_is_better = arm in entry.get("lower_is_better_arms", ())
            try:
                column = resolve_score_column(entry, arm, args.score_column)
                arm_scores[arm], marked = read_ranking_csv(
                    path, id_column=args.ranking_id_column, score_column=column)
                basis = verify_score_direction(
                    path, column=column, lower_is_better=lower_is_better)
            except EvaluationError as exc:
                print(f"REFUSED: {entry['target_id']}: {exc}", file=sys.stderr)
                return 2
            arm_orderings.setdefault(entry["target_id"], {})[arm] = {
                "score_column": column,
                "lower_is_better": lower_is_better,
                "direction_basis": basis,
            }
            if marked is not None:
                marked_references[arm] = marked
            checksums[str(path)] = sha256(path)

        # The arms re-rank ONE dataset, so any reference Dock2MD marked must be
        # the same compound in all of them. A disagreement means the arms did
        # not come from the same interactions.csv -- exactly the frozen-dataset
        # violation the plan's Step 2b rule exists to prevent.
        if len(set(marked_references.values())) > 1:
            print(f"REFUSED: {entry['target_id']}: arms disagree on the "
                  f"reference compound: {marked_references}. The arms must "
                  f"re-rank one frozen dataset.", file=sys.stderr)
            return 2

        declared = entry.get("reference_id")
        detected = next(iter(marked_references.values()), None)
        if declared is not None and detected is not None and declared != detected:
            print(f"REFUSED: {entry['target_id']}: manifest declares reference "
                  f"{declared!r} but the rankings mark {detected!r}. Resolve "
                  f"which is correct rather than letting one silently win.",
                  file=sys.stderr)
            return 2
        # DD-190: spec §3.0 requires the reference EXCLUDED from every
        # target's enrichment population. Before this, a target with
        # neither a declared `reference_id` nor a detected
        # `is_reference_compound` marker fell through to `reference_id =
        # None` -- evaluable_set() then excludes nothing, and the
        # reference is silently scored as an ordinary compound. That is
        # exactly the pre-registration violation §3.0 exists to prevent,
        # and it produced no error, only a quieter report. Refuse instead.
        if declared is None and detected is None:
            print(f"REFUSED: {entry['target_id']}: no reference compound "
                  f"identified -- manifest declares no `reference_id` and no "
                  f"ranking CSV marks `is_reference_compound`. Spec §3.0 "
                  f"requires the reference excluded from enrichment; "
                  f"proceeding would silently score it as an ordinary "
                  f"compound instead.", file=sys.stderr)
            return 2
        entry["reference_id"] = declared if declared is not None else detected
        reference_similarity_by_arm = {
            arm: read_reference_similarity(
                Path(csv_path), id_column=args.ranking_id_column,
                reference_id=entry["reference_id"])
            for arm, csv_path in entry["arms"].items()
        }
        labels_path = Path(entry["labels"])
        checksums[str(labels_path)] = sha256(labels_path)
        targets.append(TargetInputs(
            target_id=entry["target_id"],
            engine=entry.get("engine", "vina"),
            arm_scores=arm_scores,
            labels=read_labels_csv(labels_path, id_column=args.labels_id_column,
                                   label_column=args.label_column),
            redock_rmsd_A=entry.get("redock_rmsd_A"),
            coverage=entry.get("coverage"),
            reference_feature_count=entry.get("reference_feature_count"),
            reference_id=entry.get("reference_id"),
            lower_is_better_arms=tuple(entry.get("lower_is_better_arms", ())),
            reference_similarity_by_arm=reference_similarity_by_arm,
        ))

    experiment = spec.get("experiment", args.experiment)
    if experiment is None:
        print("REFUSED: the manifest must declare `experiment` (\"A\" or \"B\"), "
              "or pass --experiment. The two experiments have different arms "
              "and different tie-bracket semantics (spec §2, §5.3).",
              file=sys.stderr)
        return 2

    try:
        report = evaluate_all(targets, experiment)
    except EvaluationError as exc:
        print(f"REFUSED: {exc}", file=sys.stderr)
        return 2

    report["manifest"] = run_manifest(targets, {
        "input_checksums": checksums,
        "frozen_dataset_verification": provenance,
        # DD-230: arms may be read on different columns, so which column and
        # which direction each arm was scored on is part of what makes the
        # numbers regenerable (spec §8).
        "arm_orderings": arm_orderings,
    })
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"wrote {args.output}")
    print(f"  experiment {report['experiment']} ({report['experiment_name']})")
    print(f"  {report['run_verdict']}")
    for key, verdict in report["tie_bracket"].items():
        gate = "gating" if verdict.get("acts_as_gate") else "reported, not gating"
        print(f"  {key} [{gate}]: {verdict['verdict']}")
    # DD-233: no rank-based "pipeline suspect" warning. Its premise is withdrawn
    # (DD-232); the reference's rank and similarity stay in the report as
    # information.
    return 0 if report["run_valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
