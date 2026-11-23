"""
test_validation_d_reference_exclusion.py

DD-357: the three Validation D scripts (`run_validation_d.py`,
`run_d4_analysis.py`, `run_d2_d1_descriptive.py`) declare the co-crystal
reference (default `REFLIG`) and exclude it from the evaluated population
whatever the ranking files mark. Before this, they learned the reference only
from the rankings' `is_reference_compound` column, which D0/D1/D4 rankings and
every ranking from a pre-DD-183 tree leave unmarked, so `REFLIG` (labelled
active in every DEKOIS `labels.csv`) was counted as an active (DD-355).

Pinned here, on a tiny synthetic fixture (no real data):

1. Unmarked rankings: the reference is still excluded (n_evaluable and
   n_actives one lower than with it kept).
2. Refusals: empty declaration; a ranking marker that disagrees with the
   declaration; the declared reference labelled active but absent from every
   ranking; the declared reference absent from both labels and rankings; an
   evaluator that leaves the reference in.
3. Each script's `main` exits 2 (refused) and writes no report on a
   refusal, and writes a `provenance` block with the reference id otherwise.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""
from __future__ import annotations

import csv
import importlib.util
import json
import sys
from pathlib import Path

import pytest

VD = Path(__file__).resolve().parents[2] / "benchmark" / "validation_d"


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, VD / filename)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


_REGISTERED = ("evaluate_enrichment", "reference_exclusion", "run_validation_d",
               "run_d4_analysis", "run_d2_d1_descriptive")


@pytest.fixture(scope="module", autouse=True)
def _isolate_sys_modules():
    """run_validation_d.py registers its evaluator copy as
    sys.modules["evaluate_enrichment"], which would shadow
    benchmark/evaluate_enrichment.py for every later test on the same xdist
    worker. Restore sys.modules and sys.path after this module."""
    saved = {n: sys.modules.get(n) for n in _REGISTERED}
    saved_path = list(sys.path)
    yield
    for n, m in saved.items():
        if m is None:
            sys.modules.pop(n, None)
        else:
            sys.modules[n] = m
    sys.path[:] = saved_path


@pytest.fixture(scope="module")
def rx():
    return _load("reference_exclusion", "reference_exclusion.py")


@pytest.fixture(scope="module")
def rvd():
    return _load("run_validation_d", "run_validation_d.py")


# --------------------------------------------------------------------------
# A tiny fixture: 12 compounds (5 actives incl. REFLIG), every arm scored
# --------------------------------------------------------------------------

ACTIVES = ["A1", "A2", "A3", "A4", "A5"]
DECOYS = [f"D{i}" for i in range(1, 7)]
REF = "REFLIG"


def _write_rankings(rank_dir: Path, target: str, arms, *, mark_ref_in=(), drop_ref=False):
    rank_dir.mkdir(parents=True, exist_ok=True)
    ids = ACTIVES + DECOYS + ([] if drop_ref else [REF])
    for arm, col in arms.items():
        with open(rank_dir / f"{target}_{arm}_final_ranking.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["compound_id", col, "is_reference_compound"])
            for k, cid in enumerate(ids):
                marked = "true" if (cid == REF and arm in mark_ref_in) else "false"
                w.writerow([cid, f"{k + 1}.0", marked])


def _write_target(root: Path, target: str, *, extra_labels=()):
    td = root / target
    (td / "step0_redock").mkdir(parents=True, exist_ok=True)
    (td / "step0_redock" / "validation_report.json").write_text(
        json.dumps({"top_scored_rmsd": 1.0}))
    for eng in ("screen_out", "gnina_screen_out"):
        (td / eng).mkdir(exist_ok=True)
        (td / eng / "run_manifest.json").write_text(json.dumps(
            {"funnel": {"discovered_compound_count": 12, "reconstruction_success_count": 12}}))
        with open(td / eng / "interactions.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["identifier", "interaction_type"])
            w.writerow([REF, "hydrophobic"])
            w.writerow([REF, "hydrogen_bond"])
    with open(td / "labels.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["identifier", "activity"])
        for a in ACTIVES:
            w.writerow([a, 1])
        for d in DECOYS:
            w.writerow([d, 0])
        w.writerow([REF, 1])
        for row in extra_labels:
            w.writerow(row)


ALL_ARMS = {"D0": "docking_score", "D1": "docking_score",
            "D2": "aggregate_rank_value", "D3": "aggregate_rank_value"}


# --------------------------------------------------------------------------
# reference_exclusion.resolve_reference / assert_reference_excluded
# --------------------------------------------------------------------------

def test_resolve_accepts_declared_reference_present_and_unmarked(rx):
    labels = {REF: 1, "A1": 1}
    arms = {"D0": {REF: 1.0, "A1": 2.0}, "D1": {REF: 1.0, "A1": 2.0}}
    assert rx.resolve_reference("t", REF, labels, arms, {}) == REF


def test_resolve_refuses_empty_declaration(rx):
    with pytest.raises(rx.ReferenceExclusionError, match="no reference id declared"):
        rx.resolve_reference("t", "", {REF: 1}, {"D0": {REF: 1.0}}, {})


def test_resolve_refuses_marker_disagreeing_with_declaration(rx):
    with pytest.raises(rx.ReferenceExclusionError, match="rankings mark"):
        rx.resolve_reference("t", "XREF", {"XREF": 1, REF: 1},
                             {"D2": {REF: 1.0, "XREF": 2.0}}, {"D2": REF})


def test_resolve_refuses_labelled_active_reference_missing_from_rankings(rx):
    with pytest.raises(rx.ReferenceExclusionError, match="labels mark the declared reference"):
        rx.resolve_reference("t", REF, {REF: 1, "A1": 1}, {"D0": {"A1": 1.0}}, {})


def test_resolve_refuses_reference_found_nowhere(rx):
    with pytest.raises(rx.ReferenceExclusionError, match="neither the labels nor any ranking"):
        rx.resolve_reference("t", "reflig", {REF: 1}, {"D0": {REF: 1.0}}, {})


def test_assert_refuses_population_containing_reference(rx):
    labels = {REF: 1, "A1": 1, "D1": 0}
    arms = {"D0": {REF: 1.0, "A1": 2.0, "D1": 3.0}}
    leaked = {REF, "A1", "D1"}
    with pytest.raises(rx.ReferenceExclusionError, match="did not drop it"):
        rx.assert_reference_excluded("t", REF, labels, arms, leaked,
                                     {"n_evaluable": 3, "n_actives": 2})


def test_assert_refuses_counts_inconsistent_with_exclusion(rx):
    labels = {REF: 1, "A1": 1, "D1": 0}
    arms = {"D0": {REF: 1.0, "A1": 2.0, "D1": 3.0}}
    with pytest.raises(rx.ReferenceExclusionError, match="not the reference-excluded one"):
        rx.assert_reference_excluded("t", REF, labels, arms, {"A1", "D1"},
                                     {"n_evaluable": 3, "n_actives": 2})


def test_assert_accepts_reference_excluded_population(rx):
    labels = {REF: 1, "A1": 1, "D1": 0}
    arms = {"D0": {REF: 1.0, "A1": 2.0, "D1": 3.0}, "D1": {REF: 1.0, "A1": 2.0, "D1": 3.0}}
    rx.assert_reference_excluded("t", REF, labels, arms, {"A1", "D1"},
                                 {"n_evaluable": 2, "n_actives": 1})


# --------------------------------------------------------------------------
# run_validation_d: unmarked rankings still exclude the reference
# --------------------------------------------------------------------------

def test_unmarked_rankings_exclude_reference(rvd, tmp_path):
    _write_target(tmp_path / "camp", "t1")
    _write_rankings(tmp_path / "rank", "t1", ALL_ARMS)  # no arm marks REFLIG
    ti = rvd.build_target_inputs("t1", tmp_path / "camp", tmp_path / "rank")
    assert ti.reference_id == REF
    res = rvd.evaluate_with_reference_check(ti)
    assert REF not in rvd.ee.evaluable_set(ti)
    assert res["n_evaluable"] == len(ACTIVES) + len(DECOYS)
    assert res["n_actives"] == len(ACTIVES)


def test_evaluator_leaving_reference_in_is_refused(rvd, rx, tmp_path, monkeypatch):
    _write_target(tmp_path / "camp", "t1")
    _write_rankings(tmp_path / "rank", "t1", ALL_ARMS, mark_ref_in=("D2", "D3"))
    ti = rvd.build_target_inputs("t1", tmp_path / "camp", tmp_path / "rank")

    def leaky(t):  # the pre-exclusion evaluator: finite in every arm, nothing dropped
        return set.intersection(*[set(s) for s in t.arm_scores.values()])

    monkeypatch.setattr(rvd.ee, "evaluable_set", leaky)
    with pytest.raises(rvd.ReferenceExclusionError):
        rvd.evaluate_with_reference_check(ti)


def test_validation_d_main_refuses_and_writes_no_report(rvd, tmp_path):
    camp = tmp_path / "camp"
    _write_target(camp, "t1", extra_labels=[("XREF", 1)])
    out = tmp_path / "out"
    _write_rankings(out / "rankings", "t1", ALL_ARMS)
    rc = rvd.main(["--campaign-root", str(camp), "--out", str(out), "--targets", "t1",
                   "--analyze", "--reference-id", "XREF"])
    assert rc == 2
    assert not (out / "validation_d_report.json").exists()


# --------------------------------------------------------------------------
# run_d4_analysis / run_d2_d1_descriptive mains
# --------------------------------------------------------------------------

@pytest.fixture(scope="module")
def d4(rvd):
    return _load("run_d4_analysis", "run_d4_analysis.py")


@pytest.fixture(scope="module")
def d21(rvd):
    return _load("run_d2_d1_descriptive", "run_d2_d1_descriptive.py")


def test_d4_excludes_unmarked_reference_and_records_provenance(d4, tmp_path):
    camp, rank = tmp_path / "camp", tmp_path / "rank"
    _write_target(camp, "t1")
    _write_rankings(rank, "t1", {"D1": "docking_score", "D4": "aggregate_rank_value"})
    out = tmp_path / "d4.json"
    rc = d4.main(["--campaign-root", str(camp), "--ranking-dir", str(rank),
                  "--targets", "t1", "--out", str(out)])
    assert rc == 0
    report = json.loads(out.read_text())
    pt = report["per_target"][0]
    assert (pt["n_evaluable"], pt["n_actives"]) == (len(ACTIVES) + len(DECOYS), len(ACTIVES))
    prov = report["provenance"]
    assert prov["reference_id"] == REF
    assert set(prov["scripts_sha256"]) >= {"run_d4_analysis.py", "reference_exclusion.py"}
    assert "dock2md_source_tree" in prov and "packages" in prov


def test_d4_refuses_labelled_active_reference_absent_from_rankings(d4, tmp_path):
    camp, rank = tmp_path / "camp", tmp_path / "rank"
    _write_target(camp, "t1")
    _write_rankings(rank, "t1", {"D1": "docking_score", "D4": "aggregate_rank_value"},
                    drop_ref=True)
    out = tmp_path / "d4.json"
    rc = d4.main(["--campaign-root", str(camp), "--ranking-dir", str(rank),
                  "--targets", "t1", "--out", str(out)])
    assert rc == 2
    assert not out.exists()


def test_d2_d1_refuses_marker_disagreement(d21, tmp_path):
    camp, rank = tmp_path / "camp", tmp_path / "rank"
    _write_target(camp, "t1", extra_labels=[("XREF", 1)])
    _write_rankings(rank, "t1", {"D1": "docking_score", "D2": "aggregate_rank_value"},
                    mark_ref_in=("D2",))
    out = tmp_path / "d21.json"
    rc = d21.main(["--campaign-root", str(camp), "--ranking-dir", str(rank),
                   "--targets", "t1", "--out", str(out), "--reference-id", "XREF"])
    assert rc == 2
    assert not out.exists()
