"""
test_benchmark_arm_invariants.py

CI enforcement for the DEKOIS ranking benchmark's two experiments.

  Experiment A -- Geometry ablation:  g0 (geometry OFF) vs g1 (geometry ON)
  Experiment B -- final benchmark:    baseline (docking) vs dock2md

The arms ARE the experiments. Their comparability is asserted in prose in
`docs/BENCHMARK_EVALUATION_SPEC.md` and was verified once by hand; these
tests make it a property the repository cannot lose. The specific failure
they exist to prevent is a silent one: an edit to g1 that also changes the
strategy, the primary metric, or the reference would still parse, still run,
and still produce enrichment numbers -- numbers that answer a different
question than the one the benchmark claims to ask.

Two families here:

1. **Arm invariants** -- the shipped configs parse, and differ only where
   the design says they may.
2. **Evaluation rules** -- the frozen decisions in the spec that are easiest
   to erode by a well-meaning refactor: tie policy, the Wilcoxon floor,
   arm-parity refusal, zero-versus-missing, and reference exclusion.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest
import yaml

from dock2md.workflow_config import _build_ranking, WorkflowConfigError

REPO = Path(__file__).parent.parent.parent
CONFIGS = REPO / "benchmark" / "configs"
# Experiment A -- Geometry ablation (the contrast that gates Geometry)
G0 = CONFIGS / "experiment_a" / "g0_geometry_off.yaml"
G1 = CONFIGS / "experiment_a" / "g1_geometry_on.yaml"
# Experiment B -- final benchmark (not run until A reports)
B_BASE = CONFIGS / "experiment_b" / "baseline_docking_score.yaml"
B_PROD = CONFIGS / "experiment_b" / "dock2md_production.yaml"
ALL_CONFIGS = (G0, G1, B_BASE, B_PROD)

# A real corpus pose, so the reference actually resolves. The shipped configs
# carry a REPLACE_ME placeholder filled per target at campaign time; these
# tests substitute a genuine file so the resolution path is exercised rather
# than mocked.
REAL_POSE = REPO / "validation/systems/VAL-002_3HTB_JZ4/inputs/docked_smina.sdf"


def _load(path: Path) -> dict:
    doc = yaml.safe_load(path.read_text())
    ranking = doc["ranking"]
    if "reference_compound" in ranking:
        ranking["reference_compound"]["pose"] = str(REAL_POSE)
    return doc


def _build(path: Path):
    doc = _load(path)
    return _build_ranking(doc["ranking"], doc.get("engine", "vina"), True, {})


def _evaluator():
    """
    Import the benchmark script by path -- it is not an installed module.

    The `sys.modules` registration is load-bearing, not boilerplate: the
    script uses `from __future__ import annotations`, so its dataclass
    annotations are strings, and `dataclasses` resolves them by looking the
    defining module up in `sys.modules`. Omitting this raises inside
    `@dataclass` at import time.
    """
    if "evaluate_enrichment" in sys.modules:
        return sys.modules["evaluate_enrichment"]
    spec = importlib.util.spec_from_file_location(
        "evaluate_enrichment", REPO / "benchmark" / "evaluate_enrichment.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["evaluate_enrichment"] = mod
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------- arm shape

@pytest.mark.parametrize("path", list(ALL_CONFIGS))
def test_every_arm_config_exists_and_parses(path):
    """A benchmark whose configs do not parse is discovered after docking."""
    assert path.exists(), f"missing arm config: {path}"
    spec, *_ = _build(path)
    assert spec.strategy in ("single", "weighted_rank_sum")


def test_primary_metric_is_docking_score_in_every_arm():
    """
    `primary_metric` selects the representative pose BEFORE ranking. If it
    differed between arms they would rank DIFFERENT POSES, and the benchmark
    would silently become a pipeline comparison rather than a ranking one.
    """
    for path in ALL_CONFIGS:
        spec, *_ = _build(path)
        assert spec.primary_metric == "docking_score", path.name


def test_g0_and_g1_differ_only_by_geometry():
    """Experiment A's contrast must be one variable, or it measures nothing."""
    spec2, *_rest2 = _build(G0)
    spec3, *_rest3 = _build(G1)

    assert spec2.strategy == spec3.strategy
    assert list(spec2.metrics) == list(spec3.metrics)
    assert spec2.primary_metric == spec3.primary_metric

    assert spec2.geometry.interaction_similarity is False
    assert spec3.geometry.interaction_similarity is True


def test_g0_and_g1_produce_different_rankings_when_geometry_disagrees_with_binary():
    """
    DD-188. The tests above (and the ones before them, pre-DD-188) prove the
    shipped configs differ by exactly the geometry key -- STRUCTURE. None of
    them prove that difference ever changes a ranking -- EFFECT. That gap is
    exactly how DD-183 shipped `compute_metric_value`'s
    `fingerprint_similarity` branch returning the plain binary Jaccard value
    unconditionally, silently severing Geometry from ranking for this
    metric while every structural test here kept passing: the configs still
    differed by one key, `dock2md rank` still ran, `final_ranking.csv`
    still had the right shape -- it just never reordered anything (real,
    21-target execution: 0/21 targets produced a different row order
    between arms).

    This test runs the REAL shipped G0/G1 `RankingSpec`s (via `_build`,
    the same helper every test above uses) against synthetic candidates
    whose geometry deliberately disagrees with their binary similarity, and
    asserts the two arms produce DIFFERENT final orders. An ablation that
    cannot change its output is not an ablation.
    """
    from dock2md.fingerprint import FeaturePolicy, InteractionFingerprint
    from dock2md.models import DockingScore, ScoreDirection
    from dock2md.ranking import CompoundRankingRow, rank_compounds

    spec_g0, *_rest0 = _build(G0)
    spec_g1, *_rest1 = _build(G1)

    policy = FeaturePolicy.default()

    def fp(identifier, features, geometry=()):
        return InteractionFingerprint(
            identifier=identifier, pose=1, score_value=-10.0,
            features=frozenset(features), chemistry_basis="reference_chemistry",
            feature_policy_id=policy.policy_id, feature_policy=policy.policy_string,
            geometry=geometry,
        )

    # Reference observed the bond at the literature optimum (2.9 A).
    reference = fp(
        "REF", ["A:ASP123:hydrogen_bond", "A:HIS57:hydrogen_bond"],
        geometry=(("A:ASP123:hydrogen_bond", ((2.9, None),)),
                   ("A:HIS57:hydrogen_bond", ((2.9, None),))),
    )
    # Both candidates share BOTH reference features -- identical binary
    # Jaccard similarity (1.0 each) -- but "ZGOOD" reproduces the
    # reference's geometry closely while "APOOR" reproduces it badly.
    # Identifiers are deliberately chosen so alphabetical tie-break order
    # (APOOR < ZGOOD) is the OPPOSITE of the geometry-preferred order: g0
    # (a real tie on the binary value) must rank APOOR first by tie-break
    # alone, so if g1 also ranked APOOR first, that would be
    # indistinguishable from geometry silently doing nothing -- the exact
    # failure mode this test exists to catch.
    good = fp(
        "ZGOOD", ["A:ASP123:hydrogen_bond", "A:HIS57:hydrogen_bond"],
        geometry=(("A:ASP123:hydrogen_bond", ((2.9, None),)),
                   ("A:HIS57:hydrogen_bond", ((2.9, None),))),
    )
    poor = fp(
        "APOOR", ["A:ASP123:hydrogen_bond", "A:HIS57:hydrogen_bond"],
        geometry=(("A:ASP123:hydrogen_bond", ((4.1, None),)),
                   ("A:HIS57:hydrogen_bond", ((4.1, None),))),
    )

    def score(name):
        return DockingScore(engine="vina", name="vina_affinity", value=-8.0,
                            direction=ScoreDirection.LOWER_IS_BETTER, units="kcal/mol")

    def row(f):
        return CompoundRankingRow(
            compound_id=f.identifier, representative_pose=1,
            representative_pose_primary_metric="docking_score",
            docking_engine="vina", docking_score=score(f.identifier),
            heavy_atom_count=20, raw_scores=None, query_fingerprint=f,
        )

    rows_g0 = [row(good), row(poor)]
    rows_g1 = [row(good), row(poor)]

    ranked_g0 = rank_compounds(rows_g0, spec_g0, reference_fingerprint=reference)
    ranked_g1 = rank_compounds(rows_g1, spec_g1, reference_fingerprint=reference)

    order_g0 = [r.compound_id for r in ranked_g0]
    order_g1 = [r.compound_id for r in ranked_g1]

    # G0 (geometry off): identical binary similarity -> a real, structural
    # tie, broken alphabetically -> APOOR first.
    assert order_g0 == ["APOOR", "ZGOOD"], order_g0
    # G1 (geometry on): the tie must break on geometric quality instead --
    # ZGOOD first, the reverse of alphabetical order.
    assert order_g1 == ["ZGOOD", "APOOR"], order_g1
    assert order_g0 != order_g1, (
        "g0 and g1 produced the SAME ranking on data engineered to diverge "
        "-- Geometry did not reach the ranking (this is the DD-183/DD-188 "
        "regression)."
    )


def test_g0_and_g1_reference_the_same_pose():
    """
    A differing reference would make the geometry contrast incoherent -- the
    arms would be comparing against two different molecules' interactions.

    Read with `yaml.safe_load` directly rather than through `_load`: that
    helper substitutes a real pose path so the resolution path can be
    exercised, which would normalise away exactly the difference this test
    exists to catch. (It did: a mutation changing g1's declared pose
    survived the first version of this test.)
    """
    raw2 = yaml.safe_load(G0.read_text())["ranking"]["reference_compound"]
    raw3 = yaml.safe_load(G1.read_text())["ranking"]["reference_compound"]
    assert raw2 == raw3, (
        "G0 and G1 declare different reference compounds; the Geometry "
        f"contrast would not be one-variable. {raw2} != {raw3}"
    )


def test_baseline_and_g0_differ_only_by_the_ranked_metric():
    """The baseline and G0 differ in ranked metric alone."""
    spec1, *_ = _build(B_BASE)
    spec2, *_ = _build(G0)
    assert spec1.strategy == spec2.strategy
    assert spec1.primary_metric == spec2.primary_metric
    assert list(spec1.metrics) == ["docking_score"]
    assert list(spec2.metrics) == ["fingerprint_similarity"]


def test_no_arm_blends_docking_score_with_similarity():
    """
    A combined arm would confound "similarity helps" with "the blend helps",
    which is why the primary comparison is single-metric throughout.
    """
    for path in (G0, G1, B_BASE):
        spec, *_ = _build(path)
        assert len(spec.metrics) == 1, f"{path.name} ranks on >1 metric"


def test_g0_does_not_write_geometry_enabled_false():
    """
    Absence is the off state. An explicit `enabled: false` in G0 would sit
    one keystroke away from silently turning the control arm into the test arm.
    """
    text = G0.read_text()
    stripped = "\n".join(l.split("#")[0] for l in text.splitlines())
    assert "geometry" not in stripped, "G0 must carry no geometry block"


def test_all_arms_use_the_new_vocabulary_consistently():
    """
    The parser picks vocabulary from the metrics SHAPE, not the metric name,
    and refuses a mixed document. Pinning one vocabulary removes the chance of
    an arm silently parsing under the other.
    """
    for path in ALL_CONFIGS:
        *_head, vocabulary, _warnings = _build(path)
        assert vocabulary == "new", path.name
        # Comments legitimately DISCUSS the old key; only live config must
        # not use it, so the check runs on comment-stripped text.
        config_only = "\n".join(l.split("#")[0] for l in path.read_text().splitlines())
        assert "fingerprint_reference" not in config_only, path.name


def test_geometry_is_off_everywhere_except_g1():
    """
    Guards the project-wide invariant that Geometry ships OFF, and enforces
    spec §0.4's gate: Experiment B's production arm must NOT enable Geometry
    until Experiment A has validated it.

    **This test is expected to be changed — deliberately.** If Experiment A
    shows a robust benefit surviving the §4 tie bracket, someone uncomments the
    `geometry:` block in `dock2md_production.yaml`, and this test then fails
    until it is updated to match. That failure is the point: it forces the
    decision to be made explicitly, with the evidence in hand, rather than
    arriving as an untracked default. Do not pre-emptively relax it.
    """
    for path in (G0, B_BASE, B_PROD):
        spec, *_ = _build(path)
        assert spec.geometry.interaction_similarity is False, path.name
        assert spec.geometry.important_residues is False, path.name


# -------------------------------------------------------- evaluation rules

def test_tie_policy_brackets_the_result():
    """
    Identical scores, opposite conclusions -- the reason the spec mandates
    both policies rather than picking one.
    """
    ev = _evaluator()
    rows = [(f"c{i}", 1.0, 1 if i < 10 else 0) for i in range(100)]

    pess = ev.build_ranked_labels(rows, lower_is_better=False, tie_policy="pessimistic")
    opt = ev.build_ranked_labels(rows, lower_is_better=False, tie_policy="optimistic")

    assert ev.compute_metrics(opt)["ef_1pct"] > ev.compute_metrics(pess)["ef_1pct"]
    assert ev.compute_metrics(pess)["ef_1pct"] == 0.0
    assert ev.compute_metrics(opt)["bedroc_alpha20"] == pytest.approx(1.0)


def test_random_and_input_order_tie_breaking_are_refused():
    ev = _evaluator()
    with pytest.raises(ev.EvaluationError, match="prohibited"):
        ev.build_ranked_labels([("a", 1.0, 1)], lower_is_better=False,
                               tie_policy="random")


def test_pessimistic_ranking_is_independent_of_input_order():
    """A result that depends on file order is not a result."""
    ev = _evaluator()
    rows = [(f"c{i}", float(i % 3), i % 2) for i in range(30)]
    a = ev.build_ranked_labels(rows, lower_is_better=False, tie_policy="pessimistic")
    b = ev.build_ranked_labels(list(reversed(rows)), lower_is_better=False,
                               tie_policy="pessimistic")
    assert a == b


def test_wilcoxon_is_withheld_below_six_targets():
    """
    Spec §0.1: at N=3 the best achievable two-sided p is 0.25, so reporting a
    p-value could only mislead. The test must be ABSENT, not merely caveated.
    """
    ev = _evaluator()
    per_target = [_fake_target(ev, f"T{i}", arm2=0.5, arm3=0.6) for i in range(3)]
    c = ev.contrast(per_target, "arm2", "arm3", "bedroc_alpha20")
    assert c["wilcoxon"] is None
    assert "cannot reach p<0.05" in c["wilcoxon_withheld_reason"]
    assert c["bootstrap"]["median"] is not None      # descriptive result stands
    assert len(c["per_target"]) == 3                 # per-target always shown


def test_wilcoxon_is_computed_at_six_targets():
    ev = _evaluator()
    per_target = [_fake_target(ev, f"T{i}", arm2=0.5, arm3=0.6) for i in range(6)]
    c = ev.contrast(per_target, "arm2", "arm3", "bedroc_alpha20")
    assert c["wilcoxon"] is not None
    assert c["wilcoxon"]["p_value"] <= 0.05


def test_arm_parity_violation_is_refused_not_warned():
    """A per-arm population difference makes the comparison meaningless."""
    ev = _evaluator()
    t = ev.TargetInputs(
        target_id="T", engine="vina",
        arm_scores={"arm2": {"a": 1.0, "b": 2.0}, "arm3": {"a": 1.0, "b": 2.0}},
        labels={"a": 1, "b": 0},
    )
    # Force a divergence the intersection would otherwise hide.
    object.__setattr__(t, "arm_scores", {"arm2": {"a": 1.0, "b": 2.0},
                                         "arm3": {"a": 1.0}})
    with pytest.raises(ev.EvaluationError, match="identical population"):
        ev.assert_arm_parity(t, {"a", "b"})


def test_zero_score_is_kept_but_missing_is_dropped():
    """
    A pose reproducing none of the reference's contacts scores 0.0 -- a real
    measurement, and exactly the true-negative signal enrichment depends on.
    Merging it with "no data" would delete that signal.
    """
    ev = _evaluator()
    t = ev.TargetInputs(
        target_id="T", engine="vina",
        arm_scores={
            "arm2": {"keep": 0.0, "drop": float("nan")},
            "arm3": {"keep": 0.0, "drop": 0.4},
        },
        labels={"keep": 1, "drop": 0},
    )
    assert ev.evaluable_set(t) == {"keep"}


def test_failed_gate_yields_no_enrichment_number():
    """Spec §6.2: a failed run produces no claim, not a partial one."""
    ev = _evaluator()
    t = ev.TargetInputs(
        target_id="T", engine="vina",
        arm_scores={"arm2": {"a": 1.0}, "arm3": {"a": 1.0}},
        labels={"a": 1},
        redock_rmsd_A=9.9,          # fails gate 1
        coverage=0.99, reference_feature_count=5,
    )
    out = ev.evaluate_target(t)
    assert out["gate_passed"] is False
    assert out["arms"] == {}, "an excluded target must produce no metrics"


def test_a_pure_granularity_gain_is_not_credited_to_geometry():
    """
    **The most important property in this file.**

    G0 and G1 are given the SAME underlying signal -- identical score
    distributions, with arm 3 differing only by jitter that breaks ties. The
    ground truth is therefore "no real difference". Under the pessimistic
    headline policy, the tie-broken arm nonetheless scores HIGHER, because breaking a tie
    that mixes actives and decoys rescues actives from the bottom of their
    tie group. That is precisely the false positive the spec was written to
    prevent: it would read as Geometry working.

    The bracket must refuse to credit it.
    """
    ev = _evaluator()
    rng = __import__("random").Random(7)

    per_target = []
    for t in range(3):
        n, n_actives = 200, 20
        ids = [f"c{i:04d}" for i in range(n)]
        actives = set(ids[:n_actives])
        labels = {i: (1 if i in actives else 0) for i in ids}

        coarse, fine = {}, {}
        for i in ids:
            base = (rng.choice([0.4, 0.6, 0.8]) if i in actives
                    else rng.choice([0.0, 0.2, 0.4, 0.6]))
            coarse[i] = base                       # heavy, MIXED tie groups
            fine[i] = base + rng.random() * 0.19   # same signal, ties broken

        per_target.append(ev.evaluate_target(ev.TargetInputs(
            target_id=f"T{t}", engine="vina",
            arm_scores={"arm2": coarse, "arm3": fine},
            labels=labels,
            redock_rmsd_A=1.2, coverage=0.98, reference_feature_count=11,
        )))

    headline = ev.contrast(per_target, "arm2", "arm3", "bedroc_alpha20",
                           tie_policy="pessimistic")
    assert headline["bootstrap"]["median"] > 0, (
        "fixture no longer reproduces the confound: the tie-broken arm should "
        "look better "
        "under the pessimistic policy purely from breaking mixed ties"
    )

    verdict = ev.bracket_verdict(per_target, "arm2", "arm3", "bedroc_alpha20")
    assert verdict["separable_from_tie_breaking"] is False
    assert "NOT separable from tie-breaking" in verdict["verdict"]

    # And the diagnostics must make the cause visible rather than implicit.
    d2 = per_target[0]["arms"]["arm2"]["tie_diagnostics"]
    d3 = per_target[0]["arms"]["arm3"]["tie_diagnostics"]
    assert d2["distinct_values"] < d3["distinct_values"]
    assert d2["fraction_in_ties"] > d3["fraction_in_ties"]


def _fake_target(ev, tid, *, arm2, arm3):
    """Minimal per-target result shaped like evaluate_target's output."""
    def arm(v):
        return {"tie_diagnostics": {}, "metrics": {
            p: {"bedroc_alpha20": v, "ef_1pct": v, "ef_5pct": v, "roc_auc": v}
            for p in ev.TIE_POLICIES}}
    return {"target_id": tid, "gate_passed": True,
            "arms": {"arm2": arm(arm2), "arm3": arm(arm3)}}


# ------------------------------------------------- reference exclusion (§3.0)

def test_reference_compound_is_excluded_from_the_evaluated_population():
    """
    Spec §3.0. The co-crystallized ligand is docked as part of the library, so
    it scores 1.0 against itself and would take rank 1 in every similarity arm.
    It defines the fingerprint; it is not a member of the population enrichment
    is measured over.
    """
    ev = _evaluator()
    scores = {"ref": 1.0, "a": 0.8, "b": 0.2}
    t = ev.TargetInputs(
        target_id="T", engine="vina",
        arm_scores={"g0": dict(scores), "g1": dict(scores)},
        labels={"ref": 1, "a": 1, "b": 0},
        reference_id="ref",
    )
    assert "ref" not in ev.evaluable_set(t)
    assert ev.evaluable_set(t) == {"a", "b"}


def test_without_a_declared_reference_nothing_is_dropped():
    """The exclusion must be opt-in and explicit, never inferred from a name."""
    ev = _evaluator()
    scores = {"ref": 1.0, "a": 0.8}
    t = ev.TargetInputs(
        target_id="T", engine="vina",
        arm_scores={"g0": dict(scores), "g1": dict(scores)},
        labels={"ref": 1, "a": 1},
    )
    assert ev.evaluable_set(t) == {"ref", "a"}


def test_reference_stays_visible_as_a_sanity_diagnostic():
    """
    Spec §3.0 point 3: excluded from the statistics, still reported. It should
    sit at rank 1; if it does not, the fingerprint pipeline is suspect and the
    diagnostic is how that becomes visible.
    """
    ev = _evaluator()
    scores = {"ref": 1.0, "a": 0.8, "b": 0.2}
    t = ev.TargetInputs(
        target_id="T", engine="vina",
        arm_scores={"g0": dict(scores), "g1": dict(scores)},
        labels={"ref": 1, "a": 1, "b": 0},
        reference_id="ref",
    )
    diag = ev.reference_diagnostic(t)
    assert diag["declared"] is True
    assert diag["arms"]["g0"]["rank"] == 1
    assert diag["arms"]["g0"]["score"] == 1.0


def test_a_reference_not_at_rank_one_is_still_reported():
    """A broken pipeline must surface, not be silently absorbed."""
    ev = _evaluator()
    scores = {"ref": 0.3, "a": 0.9}
    t = ev.TargetInputs(
        target_id="T", engine="vina",
        arm_scores={"g0": dict(scores)},
        labels={"ref": 1, "a": 1},
        reference_id="ref",
    )
    assert ev.reference_diagnostic(t)["arms"]["g0"]["rank"] == 2


# ------------------------------------------------ experiment scoping (§2/§5.3)

def test_each_experiment_declares_its_own_arm_pair():
    ev = _evaluator()
    assert ev.EXPERIMENTS["A"]["contrast"] == ("g0", "g1")
    assert ev.EXPERIMENTS["B"]["contrast"] == ("baseline", "dock2md")


def test_the_tie_bracket_gates_experiment_a_but_not_experiment_b():
    """
    Spec §0.2 vs §5.3. The granularity confound is specific to g0/g1; B's tie
    structure must be characterised on its own terms before the bracket is used
    as a decision rule there.
    """
    ev = _evaluator()
    assert ev.EXPERIMENTS["A"]["apply_tie_bracket"] is True
    assert ev.EXPERIMENTS["B"]["apply_tie_bracket"] is False


def test_an_unknown_experiment_is_refused():
    ev = _evaluator()
    with pytest.raises(ev.EvaluationError, match="unknown experiment"):
        ev.evaluate_all([], "C")


def test_evaluating_an_experiment_on_the_wrong_arms_is_refused():
    """
    Handing Experiment A's evaluator a manifest carrying B's arms must fail
    loudly rather than silently producing an empty contrast.
    """
    ev = _evaluator()
    t = ev.TargetInputs(
        target_id="T", engine="vina",
        arm_scores={"baseline": {"a": 1.0, "b": 2.0}, "dock2md": {"a": 1.0, "b": 2.0}},
        labels={"a": 1, "b": 0, "c": 0, "d": 0, "e": 0, "f": 1, "g": 1, "h": 1, "i": 1},
        redock_rmsd_A=1.0, coverage=0.99, reference_feature_count=5,
    )
    # Give it enough actives to pass gate 5 so the arm mismatch is what fails.
    t.arm_scores["baseline"].update({k: 1.0 for k in "cdefghi"})
    t.arm_scores["dock2md"].update({k: 1.0 for k in "cdefghi"})
    with pytest.raises(ev.EvaluationError, match="declares arms"):
        ev.evaluate_all([t], "A")


# --------------------------------------- reading DD-183's reference marker

def _write_ranking(tmp_path, name, rows, *, ref=None):
    """rows: [(identifier, score)]; ref marks is_reference_compound."""
    path = tmp_path / name
    header = "identifier,ranking_score"
    if ref is not None:
        header += ",is_reference_compound"
    lines = [header]
    for ident, score in rows:
        line = f"{ident},{score}"
        if ref is not None:
            line += f",{'true' if ident == ref else 'false'}"
        lines.append(line)
    path.write_text("\n".join(lines) + "\n")
    return path


def test_reference_is_read_from_dock2mds_own_marker(tmp_path):
    """
    DD-183 added `is_reference_compound` to final_ranking.csv. Reading it beats
    hand-copying an identifier into the manifest: the exclusion then follows
    what Dock2MD ACTUALLY marked, not what someone believed it marked.
    """
    ev = _evaluator()
    path = _write_ranking(tmp_path, "g0.csv",
                          [("REF", 1.0), ("a", 0.5), ("b", 0.1)], ref="REF")
    scores, reference = ev.read_ranking_csv(
        path, id_column="identifier", score_column="ranking_score")
    assert reference == "REF"
    assert set(scores) == {"REF", "a", "b"}


def test_a_ranking_without_the_marker_column_still_reads(tmp_path):
    """Backward compatible: the column is optional, absence is not an error."""
    ev = _evaluator()
    path = _write_ranking(tmp_path, "g0.csv", [("a", 0.5), ("b", 0.1)])
    scores, reference = ev.read_ranking_csv(
        path, id_column="identifier", score_column="ranking_score")
    assert reference is None
    assert set(scores) == {"a", "b"}


def test_two_marked_references_are_refused(tmp_path):
    """Exactly one reference defines the fingerprint."""
    ev = _evaluator()
    path = tmp_path / "g0.csv"
    path.write_text("identifier,ranking_score,is_reference_compound\n"
                    "R1,1.0,true\nR2,1.0,true\na,0.5,false\n")
    with pytest.raises(ev.EvaluationError, match="two compounds are marked"):
        ev.read_ranking_csv(path, id_column="identifier",
                            score_column="ranking_score")


# --------------------------------- DD-189: evaluator vs. a REAL rank output

def test_evaluate_enrichment_runs_end_to_end_against_a_real_dock2md_rank_output(tmp_path):
    """
    DD-189. The three tests above call `read_ranking_csv` with hand-rolled
    `identifier,ranking_score` fixtures -- they prove the evaluator agrees
    with the fixture author, not with `dock2md rank`. That gap is exactly
    how `evaluate_enrichment.py`'s own CLI defaults (`--id-column identifier
    --score-column ranking_score`) went unnoticed for matching NEITHER
    `final_ranking.csv`'s real `compound_id` column NOR any real score
    column, alongside `EXPERIMENT_A_RUNBOOK.md` documenting the same wrong
    schema -- both invisible until Experiment A actually ran `--evaluate`
    against real ranking output for the first time.

    This test builds `final_ranking.csv` the REAL way -- `rank_compounds` +
    `write_final_ranking_csv`, the exact functions `dock2md rank` calls --
    and a real `labels.csv`, then runs `evaluate_enrichment.main()`
    end-to-end (the same CLI entry point `run_experiment_a.py` invokes) and
    asserts it produces real enrichment numbers rather than refusing on a
    column-name mismatch.
    """
    from dock2md.fingerprint import FeaturePolicy, InteractionFingerprint
    from dock2md.models import DockingScore, ScoreDirection
    from dock2md.ranking import (
        CompoundRankingRow, RankingSpec, rank_compounds, write_final_ranking_csv,
    )

    policy = FeaturePolicy.default()
    reference = InteractionFingerprint(
        identifier="REF", pose=1, score_value=0.0,
        features=frozenset(["A:ASP1:hydrogen_bond", "A:ASP2:hydrogen_bond"]),
        chemistry_basis="reference_chemistry",
        feature_policy_id=policy.policy_id, feature_policy=policy.policy_string,
    )

    def fp(identifier, n_shared):
        # n_shared of 2 reference features present -> a real, varied
        # fingerprint_similarity spread (0.0/0.5/1.0), not a degenerate tie.
        feats = ["A:ASP1:hydrogen_bond", "A:ASP2:hydrogen_bond"][:n_shared]
        return InteractionFingerprint(
            identifier=identifier, pose=1, score_value=-8.0,
            features=frozenset(feats), chemistry_basis="reference_chemistry",
            feature_policy_id=policy.policy_id, feature_policy=policy.policy_string,
        )

    def row(identifier, n_shared):
        return CompoundRankingRow(
            compound_id=identifier, representative_pose=1,
            representative_pose_primary_metric="docking_score",
            docking_engine="vina",
            docking_score=DockingScore(engine="vina", name="vina_affinity", value=-8.0,
                                       direction=ScoreDirection.LOWER_IS_BETTER, units="kcal/mol"),
            heavy_atom_count=20, raw_scores=None, query_fingerprint=fp(identifier, n_shared),
        )

    # 5 actives (spec §6.1 gate 5) with high similarity, 5 decoys with low --
    # a real, non-degenerate enrichment signal.
    rows = (
        [row(f"active{i}", 2) for i in range(5)]
        + [row(f"decoy{i}", 0) for i in range(5)]
    )
    spec = RankingSpec(strategy="single", metrics=("fingerprint_similarity",),
                       primary_metric="docking_score")
    ranked = rank_compounds(rows, spec, reference_fingerprint=reference)

    csv_path = tmp_path / "g0_final_ranking.csv"
    write_final_ranking_csv(ranked, [], spec, csv_path)
    assert "compound_id" in csv_path.read_text().splitlines()[0]  # sanity: real schema

    labels_path = tmp_path / "labels.csv"
    labels_lines = ["identifier,activity"]
    labels_lines += [f"active{i},1" for i in range(5)]
    labels_lines += [f"decoy{i},0" for i in range(5)]
    labels_path.write_text("\n".join(labels_lines) + "\n")

    manifest = {
        "experiment": "A",
        "targets": [{
            "target_id": "T",
            "engine": "vina",
            "arms": {"g0": str(csv_path), "g1": str(csv_path)},
            "labels": str(labels_path),
            "redock_rmsd_A": 1.0,
            "coverage": 1.0,
            "reference_feature_count": 2,
            "reference_id": "REF",
        }],
    }
    manifest_path = tmp_path / "manifest.json"
    manifest_path.write_text(json.dumps(manifest))

    ev = _evaluator()
    out_path = tmp_path / "report.json"
    # A single-target manifest never reaches "run_valid" (spec needs >=3
    # targets to declare a run) -- that overall-run gate is not what this
    # test checks. What matters here is that the REAL final_ranking.csv and
    # labels.csv were read and scored at all, which a wrong --id-column/
    # --score-column would have refused outright before computing anything.
    ev.main([
        "--manifest", str(manifest_path), "-o", str(out_path),
        "--score-column", "fingerprint_similarity",
    ])
    report = json.loads(out_path.read_text())
    assert report["per_target"][0]["gate_passed"] is True, report["per_target"][0]
    assert "bedroc_alpha20" in report["per_target"][0]["arms"]["g0"]["metrics"]["pessimistic"]


# --------------------------------- DD-190: reference exclusion cannot be silent

def _minimal_manifest(tmp_path, *, reference_id=None, marked=None):
    """
    A tiny, real-shaped (compound_id/fingerprint_similarity) manifest +
    ranking CSVs, with `is_reference_compound` optionally marked on one
    compound per arm and/or a `reference_id` declared -- exactly the two
    inputs `main()`'s declared-vs-detected check reads.
    """
    # spec §6.1 gate 5 needs >=5 evaluable actives -- REF is excluded, so
    # 5 more actives (plus a couple of decoys) are needed alongside it.
    rows = [("REF", 1.0)] + [(f"active{i}", 0.6) for i in range(5)] \
        + [(f"decoy{i}", 0.4) for i in range(3)]

    def write_csv(name, ref_marked_id):
        path = tmp_path / name
        header = "compound_id,fingerprint_similarity"
        if ref_marked_id is not None:
            header += ",is_reference_compound"
        lines = [header]
        for ident, score in rows:
            line = f"{ident},{score}"
            if ref_marked_id is not None:
                line += f",{'true' if ident == ref_marked_id else 'false'}"
            lines.append(line)
        path.write_text("\n".join(lines) + "\n")
        return path

    g0 = write_csv("g0.csv", marked)
    g1 = write_csv("g1.csv", marked)
    labels_path = tmp_path / "labels.csv"
    labels_lines = ["identifier,activity", "REF,1"]
    labels_lines += [f"active{i},1" for i in range(5)]
    labels_lines += [f"decoy{i},0" for i in range(3)]
    labels_path.write_text("\n".join(labels_lines) + "\n")

    entry = {
        "target_id": "T", "engine": "vina",
        "arms": {"g0": str(g0), "g1": str(g1)},
        "labels": str(labels_path),
        "redock_rmsd_A": 1.0, "coverage": 1.0, "reference_feature_count": 2,
    }
    if reference_id is not None:
        entry["reference_id"] = reference_id
    manifest_path = tmp_path / "manifest.json"
    manifest_path.write_text(json.dumps({"experiment": "A", "targets": [entry]}))
    return manifest_path


def test_evaluate_enrichment_refuses_when_no_reference_is_identified(tmp_path, capsys):
    """
    DD-190. Before this, a target with no declared `reference_id` and no
    detected `is_reference_compound` marker fell through to `reference_id =
    None` -- evaluable_set() then excludes nothing, and the reference is
    silently scored as an ordinary compound, exactly the pre-registration
    violation spec §3.0 exists to prevent. This must refuse loudly instead.
    """
    ev = _evaluator()
    manifest_path = _minimal_manifest(tmp_path, reference_id=None, marked=None)
    rc = ev.main([
        "--manifest", str(manifest_path), "-o", str(tmp_path / "out.json"),
        "--score-column", "fingerprint_similarity",
    ])
    assert rc == 2
    assert "no reference compound" in capsys.readouterr().err


def test_evaluate_enrichment_refuses_on_declared_vs_detected_disagreement(tmp_path, capsys):
    """A typo'd or stale declared reference_id must not silently win."""
    ev = _evaluator()
    manifest_path = _minimal_manifest(tmp_path, reference_id="WRONG_ID", marked="REF")
    rc = ev.main([
        "--manifest", str(manifest_path), "-o", str(tmp_path / "out.json"),
        "--score-column", "fingerprint_similarity",
    ])
    assert rc == 2
    err = capsys.readouterr().err
    assert "manifest declares reference" in err and "WRONG_ID" in err and "REF" in err


def test_evaluate_enrichment_proceeds_when_only_the_marker_identifies_the_reference(tmp_path):
    """
    A detected marker alone (no declared reference_id) is sufficient -- not
    refused. (A single-target manifest never reaches spec's own >=3-target
    `run_valid` gate, which is unrelated to this check, so this asserts
    on the per-target result rather than the overall exit code.)
    """
    ev = _evaluator()
    manifest_path = _minimal_manifest(tmp_path, reference_id=None, marked="REF")
    ev.main([
        "--manifest", str(manifest_path), "-o", str(tmp_path / "out.json"),
        "--score-column", "fingerprint_similarity",
    ])
    report = json.loads((tmp_path / "out.json").read_text())
    assert report["per_target"][0]["gate_passed"] is True


# ------------------------------------- frozen-dataset provenance (Step 2c)

def _frozen(tmp_path, contents: dict, *, corrupt=None, drop=None):
    """Build a frozen dataset + its sha256sum manifest; optionally break it."""
    import hashlib
    root = tmp_path / "frozen"
    root.mkdir(exist_ok=True)
    lines = []
    for name, text in contents.items():
        f = root / name
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(text)
        digest = hashlib.sha256(text.encode()).hexdigest()
        lines.append(f"{digest}  {name}")
    sums = root / "checksums.sha256"
    sums.write_text("\n".join(lines) + "\n")
    if corrupt:
        (root / corrupt).write_text("tampered")
    if drop:
        (root / drop).unlink()
    return root, sums


def test_an_intact_frozen_dataset_verifies(tmp_path):
    ev = _evaluator()
    root, sums = _frozen(tmp_path, {
        "receptor.pdb": "R", "complexes/c1.pdb": "C", "interactions.csv": "I"})
    out = ev.verify_frozen_dataset(root, sums)
    assert out["n_verified"] == 3


def test_a_regenerated_complex_is_refused(tmp_path):
    """
    The realistic failure: complexes regenerated to tidy an output directory.
    Nothing about it announces itself, so it must be caught by the hash.
    """
    ev = _evaluator()
    root, sums = _frozen(tmp_path, {
        "receptor.pdb": "R", "complexes/c1.pdb": "C", "interactions.csv": "I"},
        corrupt="complexes/c1.pdb")
    with pytest.raises(ev.EvaluationError, match="CHANGED"):
        ev.verify_frozen_dataset(root, sums)


def test_a_missing_artifact_is_refused(tmp_path):
    ev = _evaluator()
    root, sums = _frozen(tmp_path, {
        "receptor.pdb": "R", "complexes/c1.pdb": "C"}, drop="complexes/c1.pdb")
    with pytest.raises(ev.EvaluationError, match="MISSING"):
        ev.verify_frozen_dataset(root, sums)


def test_the_refusal_says_to_rerun_both_experiments(tmp_path):
    """
    The tempting response to a checksum failure is to override it -- which is
    exactly the action that destroys the comparison. The message must say what
    to do instead.
    """
    ev = _evaluator()
    root, sums = _frozen(tmp_path, {"interactions.csv": "I"},
                         corrupt="interactions.csv")
    with pytest.raises(ev.EvaluationError, match="both experiments"):
        ev.verify_frozen_dataset(root, sums)


def test_checksums_use_the_standard_sha256sum_format(tmp_path):
    """
    Standard format on purpose: a reviewer can run `sha256sum -c` without
    Dock2MD. A bespoke format would make the chain verifiable only by us.
    """
    ev = _evaluator()
    f = tmp_path / "checksums.sha256"
    f.write_text("  \n# a comment\n" + "a" * 64 + "  some/file.pdb\n")
    assert ev.parse_sha256sums(f) == {"some/file.pdb": "a" * 64}


def test_a_malformed_checksum_line_is_refused(tmp_path):
    ev = _evaluator()
    f = tmp_path / "checksums.sha256"
    f.write_text("not-a-hash  file.pdb\n")
    with pytest.raises(ev.EvaluationError, match="not a sha256sum line"):
        ev.parse_sha256sums(f)


# ------------------------- DD-233: reference diagnostic is information only

def _off_rank_reference_manifest(tmp_path, *, marked):
    """REF docked (not the crystal pose): similarity 0.42, ranked mid-list --
    the frozen-DEKOIS shape DD-232 describes."""
    rows = [("REF", 0.42)] + [(f"active{i}", 0.6 + i * 0.01) for i in range(5)] \
        + [(f"decoy{i}", 0.3) for i in range(3)]
    paths = {}
    for arm in ("g0", "g1"):
        lines = ["compound_id,fingerprint_similarity,is_reference_compound"]
        lines += [f"{c},{s},{'true' if marked and c == 'REF' else 'false'}"
                  for c, s in rows]
        paths[arm] = tmp_path / f"{arm}.csv"
        paths[arm].write_text("\n".join(lines) + "\n")
    labels = tmp_path / "labels.csv"
    labels.write_text("\n".join(
        ["identifier,activity", "REF,1"] + [f"active{i},1" for i in range(5)]
        + [f"decoy{i},0" for i in range(3)]) + "\n")
    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps({"experiment": "A", "targets": [{
        "target_id": "T", "engine": "vina",
        "arms": {k: str(v) for k, v in paths.items()},
        "labels": str(labels), "reference_id": "REF",
        "redock_rmsd_A": 1.0, "coverage": 1.0, "reference_feature_count": 2,
    }]}))
    return manifest


@pytest.mark.parametrize("marked", [False, True],
                         ids=["unmarked", "marked-docked-REFLIG (Experiment A shape)"])
def test_an_off_rank_reference_raises_no_pipeline_warning(tmp_path, capsys, marked):
    """
    DD-232 withdrew "rank 1 or the pipeline is broken". The old code warned on
    every arm of every target; #136's first draft keyed the warning on the
    `is_reference_compound` marker, which matches (compound_id, pose index),
    so under Experiment A's configs (which declare compound_id: REFLIG) it
    would have called the docked REFLIG "the reference pose" and escalated to
    "this IS a fingerprint fault". Neither variant may warn.
    """
    ev = _evaluator()
    out = tmp_path / "r.json"
    ev.main(["--manifest", str(_off_rank_reference_manifest(tmp_path, marked=marked)),
             "--score-column", "fingerprint_similarity", "-o", str(out)])
    captured = capsys.readouterr()
    assert "pipeline suspect" not in captured.out + captured.err
    assert "fingerprint fault" not in captured.out + captured.err


def test_the_reference_similarity_is_reported_per_arm(tmp_path):
    ev = _evaluator()
    out = tmp_path / "r.json"
    ev.main(["--manifest", str(_off_rank_reference_manifest(tmp_path, marked=False)),
             "--score-column", "fingerprint_similarity", "-o", str(out)])
    diag = json.loads(out.read_text())["per_target"][0]["reference_diagnostic"]
    assert diag["self_match_rule"].startswith("withdrawn by DD-232")
    for arm in ("g0", "g1"):
        assert diag["arms"][arm]["fingerprint_similarity"] == pytest.approx(0.42)
        assert diag["arms"][arm]["rank"] > 1


def test_read_reference_similarity_is_none_without_the_column(tmp_path):
    ev = _evaluator()
    p = tmp_path / "b.csv"
    p.write_text("compound_id,docking_score\nREF,-7.0\n")
    assert ev.read_reference_similarity(
        p, id_column="compound_id", reference_id="REF") is None


# ------------------------------------ DD-230: one ordering column PER ARM

def _experiment_b_arm_files(tmp_path):
    """
    Build Experiment B's TWO arm files the way `dock2md rank` really writes
    them, through the same functions the CLI calls:

      baseline -- `single`/`docking_score`   -> `docking_score`, no aggregate
      dock2md  -- `weighted_rank_sum`        -> BOTH `docking_score` AND
                                                `aggregate_rank_value`

    The fixture is built so the two ORDERINGS genuinely disagree: decoys have
    the better docking scores, actives reproduce the reference contacts. That
    disagreement is the whole point -- it is what makes reading the wrong
    column a wrong ANSWER rather than a different spelling of the same one.
    """
    from dock2md.fingerprint import FeaturePolicy, InteractionFingerprint
    from dock2md.models import DockingScore, ScoreDirection
    from dock2md.ranking import (
        CompoundRankingRow, RankingSpec, rank_compounds, write_final_ranking_csv,
    )

    policy = FeaturePolicy.default()
    reference = InteractionFingerprint(
        identifier="REF", pose=1, score_value=0.0,
        features=frozenset(["A:ASP1:hydrogen_bond", "A:ASP2:hydrogen_bond"]),
        chemistry_basis="reference_chemistry",
        feature_policy_id=policy.policy_id, feature_policy=policy.policy_string,
    )

    def fp(identifier, n_shared):
        return InteractionFingerprint(
            identifier=identifier, pose=1, score_value=-8.0,
            features=frozenset(
                ["A:ASP1:hydrogen_bond", "A:ASP2:hydrogen_bond"][:n_shared]),
            chemistry_basis="reference_chemistry",
            feature_policy_id=policy.policy_id, feature_policy=policy.policy_string,
        )

    def row(identifier, n_shared, value):
        return CompoundRankingRow(
            compound_id=identifier, representative_pose=1,
            representative_pose_primary_metric="docking_score",
            docking_engine="vina",
            docking_score=DockingScore(
                engine="vina", name="vina_affinity", value=value,
                direction=ScoreDirection.LOWER_IS_BETTER, units="kcal/mol"),
            heavy_atom_count=20, raw_scores=None,
            query_fingerprint=fp(identifier, n_shared),
        )

    rows = [row("REF", 2, -7.0)]
    rows += [row(f"active{i}", 2, -6.0 - i * 0.1) for i in range(5)]
    rows += [row(f"decoy{i}", 0, -9.0 - i * 0.1) for i in range(5)]

    base_spec = RankingSpec(strategy="single", metrics=("docking_score",),
                            primary_metric="docking_score")
    # The production YAML key `interaction_similarity` maps to the internal
    # metric `fingerprint_similarity` (workflow_config/ranking.py's vocabulary
    # table), which is the column Experiment A also scores on.
    prod_spec = RankingSpec(
        strategy="weighted_rank_sum",
        metrics=("docking_score", "fingerprint_similarity"),
        primary_metric="docking_score", weights=(0.4, 0.6))

    base_csv = tmp_path / "baseline_final_ranking.csv"
    prod_csv = tmp_path / "dock2md_final_ranking.csv"
    write_final_ranking_csv(
        rank_compounds(rows, base_spec, reference_fingerprint=reference),
        [], base_spec, base_csv)
    write_final_ranking_csv(
        rank_compounds(rows, prod_spec, reference_fingerprint=reference),
        [], prod_spec, prod_csv)
    return base_csv, prod_csv


def _header(path):
    return path.read_text().splitlines()[0].split(",")


def test_the_baseline_arm_has_no_aggregate_column(tmp_path):
    """`single` has no aggregate step, so no `aggregate_rank_value` column."""
    base_csv, _ = _experiment_b_arm_files(tmp_path)
    header = _header(base_csv)
    assert "docking_score" in header
    assert "aggregate_rank_value" not in header


def test_the_dock2md_arm_carries_BOTH_columns(tmp_path):
    """
    The asymmetry DD-230 exists for. `docking_score` is a BASE column of every
    `final_ranking.csv`, so the dock2md arm has it too -- even though that arm
    is ordered by `aggregate_rank_value`.
    """
    _, prod_csv = _experiment_b_arm_files(tmp_path)
    header = _header(prod_csv)
    assert "docking_score" in header
    assert "aggregate_rank_value" in header


def test_a_single_global_column_cannot_express_experiment_b(tmp_path):
    """
    **The reason DD-230 exists.**

    Because the dock2md arm's file really does contain `docking_score`, a
    global `--score-column docking_score` reads a REAL column in both arms and
    silently scores dock2md on the raw docking score instead of its weighted
    rank sum. Nothing raises; the run reports a near-null that is an artefact
    of the column choice. This asserts the two columns order the compounds
    DIFFERENTLY, so that silent path is a wrong answer.
    """
    ev = _evaluator()
    _, prod_csv = _experiment_b_arm_files(tmp_path)

    by_docking, _ = ev.read_ranking_csv(
        prod_csv, id_column="compound_id", score_column="docking_score")
    by_aggregate, _ = ev.read_ranking_csv(
        prod_csv, id_column="compound_id", score_column="aggregate_rank_value")

    assert by_docking and by_aggregate
    # The reference is excluded from the comparison below, not because it is
    # inconvenient but because it is the reason spec §3.0 excludes it: it
    # matches itself perfectly, so it ranks first in any similarity-weighted
    # arm. Asserting on it would test the fixture, not the column choice.
    non_ref_docking = {k: v for k, v in by_docking.items() if k != "REF"}
    non_ref_aggregate = {k: v for k, v in by_aggregate.items() if k != "REF"}
    best_by_docking = min(non_ref_docking, key=non_ref_docking.get)
    best_by_aggregate = min(non_ref_aggregate, key=non_ref_aggregate.get)
    assert best_by_docking != best_by_aggregate, (
        "fixture no longer reproduces the DD-230 hazard: the two columns agree, "
        "so reading the wrong one would not change any result."
    )
    assert best_by_docking.startswith("decoy"), best_by_docking
    assert best_by_aggregate.startswith("active"), best_by_aggregate
    # ...and the reference does sit at rank 1 in the similarity-weighted arm,
    # which is exactly why §3.0 takes it out of the enrichment population.
    assert min(by_aggregate, key=by_aggregate.get) == "REF"


def test_resolve_score_column_prefers_the_manifest_per_arm_mapping():
    ev = _evaluator()
    entry = {"target_id": "T",
             "arms": {"baseline": "b.csv", "dock2md": "d.csv"},
             "score_columns": {"baseline": "docking_score",
                               "dock2md": "aggregate_rank_value"}}
    assert ev.resolve_score_column(entry, "baseline", None) == "docking_score"
    assert ev.resolve_score_column(entry, "dock2md", None) == "aggregate_rank_value"


def test_resolve_score_column_falls_back_to_the_global_flag():
    """Experiment A's shape: one shared column, no per-arm mapping."""
    ev = _evaluator()
    entry = {"target_id": "T", "arms": {"g0": "a.csv", "g1": "b.csv"}}
    assert ev.resolve_score_column(
        entry, "g0", "fingerprint_similarity") == "fingerprint_similarity"


def test_resolve_score_column_refuses_when_nothing_resolves():
    """
    DD-189's guarantee survives: there is still no default, so an arm whose
    ordering is unstated is refused rather than guessed at.
    """
    ev = _evaluator()
    entry = {"target_id": "T", "arms": {"baseline": "b.csv"}}
    with pytest.raises(ev.EvaluationError, match="no score column for arm"):
        ev.resolve_score_column(entry, "baseline", None)


def test_resolve_score_column_refuses_a_mistyped_arm_name():
    """
    A mistyped key would otherwise be ignored, the global fallback used, and
    the wrong column read with no complaint -- the same silent class of error
    this whole mechanism exists to remove.
    """
    ev = _evaluator()
    entry = {"target_id": "T",
             "arms": {"baseline": "b.csv", "dock2md": "d.csv"},
             "score_columns": {"basline": "docking_score"}}
    with pytest.raises(ev.EvaluationError, match="does not declare"):
        ev.resolve_score_column(entry, "baseline", "docking_score")


def test_experiment_b_evaluates_end_to_end_with_per_arm_columns(tmp_path):
    """
    DD-230, integration. Run B's REAL two-arm shape through `main()` with NO
    `--score-column` at all -- the manifest's `score_columns` supplies each
    arm's ordering.

    Before this, that invocation was impossible: the global flag had to name
    ONE column, and no single column is correct for both of B's arms. The
    assertions below pin the consequence, not just the plumbing -- the arms
    must come out DIFFERENT, because if both were read on one column the
    experiment would answer a question it does not claim to ask.
    """
    ev = _evaluator()
    base_csv, prod_csv = _experiment_b_arm_files(tmp_path)

    labels_path = tmp_path / "labels.csv"
    lines = ["identifier,activity", "REF,1"]
    lines += [f"active{i},1" for i in range(5)]
    lines += [f"decoy{i},0" for i in range(5)]
    labels_path.write_text("\n".join(lines) + "\n")

    # Three targets so the run clears spec's own >=3-target `run_valid` gate
    # (MIN_VALID_TARGETS); the arm files are shared, which is exactly how a
    # real campaign looks -- one ranking per target, same columns.
    targets = []
    for i in range(3):
        targets.append({
            "target_id": f"T{i}", "engine": "vina",
            "arms": {"baseline": str(base_csv), "dock2md": str(prod_csv)},
            "score_columns": {"baseline": "docking_score",
                              "dock2md": "aggregate_rank_value"},
            "labels": str(labels_path),
            "redock_rmsd_A": 1.0, "coverage": 1.0,
            "reference_feature_count": 2, "reference_id": "REF",
            # Both arms order ASCENDING: docking_score (Vina, more negative is
            # better) and aggregate_rank_value (1 = best). A's `[]` must not
            # be copied across.
            "lower_is_better_arms": ["baseline", "dock2md"],
        })
    manifest_path = tmp_path / "manifest_b.json"
    manifest_path.write_text(json.dumps({"experiment": "B", "targets": targets}))

    out_path = tmp_path / "report_b.json"
    rc = ev.main(["--manifest", str(manifest_path), "-o", str(out_path)])
    assert rc == 0, rc

    report = json.loads(out_path.read_text())
    assert report["experiment"] == "B"
    assert report["run_valid"] is True, report["run_verdict"]
    assert report["contrasts"], "B's baseline-vs-dock2md contrast is missing"

    pt = report["per_target"][0]
    assert pt["gate_passed"] is True, pt
    assert set(pt["arms"]) == {"baseline", "dock2md"}

    base_bedroc = pt["arms"]["baseline"]["metrics"]["pessimistic"]["bedroc_alpha20"]
    prod_bedroc = pt["arms"]["dock2md"]["metrics"]["pessimistic"]["bedroc_alpha20"]
    assert prod_bedroc > base_bedroc, (
        f"dock2md ({prod_bedroc}) did not beat the baseline ({base_bedroc}); the "
        "fixture ranks actives first only under the weighted rank sum, so an "
        "equal-or-worse dock2md arm means both arms were read on one column."
    )


# ------------------- DD-230: refusals that close the two exit-0 wrong results

def _experiment_b_manifest(tmp_path, *, score_columns, lower_is_better_arms):
    base_csv, prod_csv = _experiment_b_arm_files(tmp_path)
    labels_path = tmp_path / "labels.csv"
    lines = ["identifier,activity", "REF,1"]
    lines += [f"active{i},1" for i in range(5)]
    lines += [f"decoy{i},0" for i in range(5)]
    labels_path.write_text("\n".join(lines) + "\n")
    targets = [{
        "target_id": f"T{i}", "engine": "vina",
        "arms": {"baseline": str(base_csv), "dock2md": str(prod_csv)},
        "score_columns": score_columns,
        "labels": str(labels_path),
        "redock_rmsd_A": 1.0, "coverage": 1.0,
        "reference_feature_count": 2, "reference_id": "REF",
        "lower_is_better_arms": lower_is_better_arms,
    } for i in range(3)]
    manifest_path = tmp_path / "manifest_b.json"
    manifest_path.write_text(json.dumps({"experiment": "B", "targets": targets}))
    return manifest_path


def test_an_empty_per_arm_column_is_refused_not_replaced_by_the_global_flag(
        tmp_path, capsys):
    """
    `score_columns: {dock2md: ""}` used to fall through to --score-column,
    reading the dock2md arm on docking_score -- the DD-230 hazard itself,
    exit 0. A named arm must name a column.
    """
    ev = _evaluator()
    manifest = _experiment_b_manifest(
        tmp_path,
        score_columns={"baseline": "docking_score", "dock2md": ""},
        lower_is_better_arms=["baseline", "dock2md"])
    rc = ev.main(["--manifest", str(manifest), "--score-column", "docking_score",
                  "-o", str(tmp_path / "r.json")])
    assert rc == 2
    assert "must be a non-empty column name" in capsys.readouterr().err
    assert not (tmp_path / "r.json").exists()


def test_a_rank_column_scored_higher_is_better_is_refused(tmp_path, capsys):
    """
    Leaving the dock2md arm out of `lower_is_better_arms` scored
    aggregate_rank_value backwards (BEDROC ~0.002 vs ~1.0), exit 0. The rank
    column's direction is fixed by the ranking itself, so a manifest that
    contradicts it is refused.
    """
    ev = _evaluator()
    manifest = _experiment_b_manifest(
        tmp_path,
        score_columns={"baseline": "docking_score",
                       "dock2md": "aggregate_rank_value"},
        lower_is_better_arms=["baseline"])
    rc = ev.main(["--manifest", str(manifest), "-o", str(tmp_path / "r.json")])
    assert rc == 2
    err = capsys.readouterr().err
    assert "aggregate_rank_value" in err and "lower_is_better" in err
    assert not (tmp_path / "r.json").exists()


def test_docking_score_direction_is_checked_against_the_file(tmp_path, capsys):
    """Vina's docking_score is lower-is-better in the file; saying otherwise is refused."""
    ev = _evaluator()
    manifest = _experiment_b_manifest(
        tmp_path,
        score_columns={"baseline": "docking_score",
                       "dock2md": "aggregate_rank_value"},
        lower_is_better_arms=["dock2md"])
    rc = ev.main(["--manifest", str(manifest), "-o", str(tmp_path / "r.json")])
    assert rc == 2
    assert "docking_score" in capsys.readouterr().err


def test_the_report_records_each_arms_column_and_direction(tmp_path):
    """Spec §8: every number regenerable from the report -- including which
    column, in which direction, each arm was scored on."""
    ev = _evaluator()
    manifest = _experiment_b_manifest(
        tmp_path,
        score_columns={"baseline": "docking_score",
                       "dock2md": "aggregate_rank_value"},
        lower_is_better_arms=["baseline", "dock2md"])
    out = tmp_path / "r.json"
    assert ev.main(["--manifest", str(manifest), "-o", str(out)]) == 0
    orderings = json.loads(out.read_text())["manifest"]["arm_orderings"]
    assert orderings["T0"]["dock2md"] == {
        "score_column": "aggregate_rank_value", "lower_is_better": True,
        "direction_basis": "rank column (aggregate_rank_value)"}
    assert orderings["T0"]["baseline"]["score_column"] == "docking_score"
    assert orderings["T0"]["baseline"]["direction_basis"] == (
        "file (docking_score_direction)")


def test_a_column_without_a_recorded_direction_is_left_to_the_manifest(tmp_path):
    """Experiment A's fingerprint_similarity carries no direction in the file;
    the manifest stays the source, and that is what gets recorded."""
    ev = _evaluator()
    _, prod_csv = _experiment_b_arm_files(tmp_path)
    assert ev.verify_score_direction(
        prod_csv, column="fingerprint_similarity", lower_is_better=False
    ).startswith("manifest")
