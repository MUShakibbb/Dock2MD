"""
test_run_experiment_b.py

CI enforcement for the Experiment B front-end (`benchmark/run_experiment_b.py`).

Experiment B asks whether Dock2MD's ranking beats conventional docking-score
ranking. Its two arms are NOT treated identically, and every one of those
asymmetries is required by the frozen design rather than chosen -- which makes
them exactly the kind of thing a well-meaning "tidy-up" refactor would erase
while every existing test kept passing.

The four properties pinned here:

1. **`--receptor` goes to the `dock2md` arm only.** The baseline configures no
   reference compound, so `reference_resolution.ensure_reference_fingerprint`
   returns before the receptor is touched, and `_ranking_names_residues` is
   false for its `ranking:` block. Measured on the real frozen thrombin dataset
   the output is byte-identical with and without it. Passing it to the baseline
   would be inert -- and would attach a PLIP/RDKit dependency citation to an
   arm that uses neither.

2. **The two arms are read on different score columns.** The baseline is
   `single`/`docking_score`; the production arm is `weighted_rank_sum`, whose
   ordering lives in `aggregate_rank_value`. `docking_score` is a base column
   present in BOTH files, so a single global `--score-column` would silently
   score the production arm on its raw docking score (DD-230).

3. **Both arms order ascending.** The baseline because Vina's native direction
   is lower-is-better, the production arm because `aggregate_rank_value` is
   already rank space. Experiment A's `[]` must not be copied here.

4. **The baseline template is copied verbatim**, because it carries no
   `reference_compound` and therefore no placeholder to substitute --
   `run_experiment_a.instantiate_config` would raise on it.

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

REPO = Path(__file__).parent.parent.parent
DRIVER_PATH = REPO / "benchmark" / "run_experiment_b.py"
BASELINE_TEMPLATE = REPO / "benchmark" / "configs" / "experiment_b" / "baseline_docking_score.yaml"
PRODUCTION_TEMPLATE = REPO / "benchmark" / "configs" / "experiment_b" / "dock2md_production.yaml"

# A real corpus pose, so the production template's reference actually resolves
# (same fixture the arm-invariant tests use).
REAL_POSE = REPO / "validation/systems/VAL-002_3HTB_JZ4/inputs/docked_smina.sdf"


def _driver():
    """Import the driver by path -- `benchmark/` is not an importable package."""
    if "run_experiment_b" in sys.modules:
        return sys.modules["run_experiment_b"]
    spec = importlib.util.spec_from_file_location("run_experiment_b", DRIVER_PATH)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["run_experiment_b"] = mod
    spec.loader.exec_module(mod)
    return mod


def _evaluator():
    if "evaluate_enrichment" in sys.modules:
        return sys.modules["evaluate_enrichment"]
    spec = importlib.util.spec_from_file_location(
        "evaluate_enrichment", REPO / "benchmark" / "evaluate_enrichment.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["evaluate_enrichment"] = mod
    spec.loader.exec_module(mod)
    return mod


def _spec_for(template: Path):
    """Parse a shipped arm config through the real ranking-config parser."""
    from dock2md.workflow_config import _build_ranking

    doc = yaml.safe_load(template.read_text())
    ranking = doc["ranking"]
    if "reference_compound" in ranking:
        ranking["reference_compound"]["pose"] = str(REAL_POSE)
    spec, *_ = _build_ranking(ranking, doc.get("engine", "vina"), True, {})
    return spec


def _expected_score_column(spec) -> str:
    """
    The column `write_final_ranking_csv` actually orders this arm by.

    `single` orders by the metric itself; an aggregate strategy orders by
    `aggregate_rank_value` (`ranking.py`: `aggregate_column` is added only when
    `is_aggregate`).
    """
    if spec.strategy == "single":
        return spec.metrics[0]
    if spec.strategy in ("rank_sum", "weighted_rank_sum"):
        return "aggregate_rank_value"
    raise AssertionError(f"unhandled strategy {spec.strategy!r}")


# ------------------------------------------------------------- arm identity

def test_the_driver_exposes_the_frozen_arm_pair():
    b = _driver()
    assert b.ARMS == ("baseline", "dock2md")
    assert b.BASELINE_ARM == "baseline"
    assert b.PRODUCTION_ARM == "dock2md"


def test_declared_score_columns_match_what_each_config_actually_writes():
    """
    **The load-bearing invariant in this file.**

    The manifest's `score_columns` is a claim about what `dock2md rank` writes
    for each arm. Deriving the expectation from the shipped config's own
    strategy -- through the same parser the CLI uses -- means a config change
    that alters the ordering column fails here instead of silently evaluating
    the wrong ordering at run time.
    """
    b = _driver()
    for arm, template in ((b.BASELINE_ARM, BASELINE_TEMPLATE),
                          (b.PRODUCTION_ARM, PRODUCTION_TEMPLATE)):
        spec = _spec_for(template)
        assert b.SCORE_COLUMNS[arm] == _expected_score_column(spec), (
            f"{arm}: manifest declares {b.SCORE_COLUMNS[arm]!r} but the config's "
            f"strategy {spec.strategy!r} orders by "
            f"{_expected_score_column(spec)!r}"
        )


def test_the_two_arms_do_not_share_one_score_column():
    """
    If they ever did, DD-230's per-arm mechanism would be unnecessary -- and
    more importantly, a single global `--score-column` would become correct,
    which would hide the fact that it was never correct for B.
    """
    b = _driver()
    assert b.SCORE_COLUMNS[b.BASELINE_ARM] != b.SCORE_COLUMNS[b.PRODUCTION_ARM]


def test_both_arms_are_declared_lower_is_better():
    """
    Ascending for both, but for different reasons: the baseline because Vina's
    native direction is `lower_is_better`, the production arm because
    `aggregate_rank_value` already lives in rank space.

    Experiment A's `lower_is_better_arms: []` must NOT be copied here -- A's
    arms score on `fingerprint_similarity`, which is higher-is-better.
    """
    b = _driver()
    assert b.LOWER_IS_BETTER_ARMS == ("baseline", "dock2md")


# ----------------------------------------------------------- receptor policy

def test_only_the_dock2md_arm_is_given_a_receptor():
    """
    The baseline configures no reference compound, so `--receptor` is provably
    inert for it (byte-identical output on the real frozen thrombin dataset).
    Passing it would buy CLI symmetry at the cost of a dependency citation for
    an arm that uses neither PLIP nor the receptor.
    """
    b = _driver()
    assert b.ARMS_NEEDING_RECEPTOR == ("dock2md",)
    assert b.BASELINE_ARM not in b.ARMS_NEEDING_RECEPTOR


def test_rank_command_omits_receptor_for_the_baseline(tmp_path):
    b = _driver()
    cfg = tmp_path / "b.yaml"
    inter = tmp_path / "interactions.csv"
    out = tmp_path / "b.csv"

    cmd = b.rank_command(cfg, inter, out, receptor=None)
    assert "--receptor" not in cmd
    assert cmd[:2] == ["dock2md", "rank"]
    assert "--overwrite" in cmd


def test_rank_command_includes_receptor_for_dock2md(tmp_path):
    b = _driver()
    cmd = b.rank_command(tmp_path / "p.yaml", tmp_path / "i.csv",
                         tmp_path / "o.csv", receptor=tmp_path / "r.pdb")
    assert "--receptor" in cmd
    assert cmd[cmd.index("--receptor") + 1] == str(tmp_path / "r.pdb")


def test_the_baseline_config_declares_no_reference_compound():
    """
    The premise of the receptor asymmetry. If the baseline ever gained a
    `reference_compound`, the asymmetry would become a real confound and this
    test should fail loudly.
    """
    text = BASELINE_TEMPLATE.read_text()
    live = "\n".join(line.split("#")[0] for line in text.splitlines())
    assert "reference_compound" not in live


# ------------------------------------------------------- config instantiation

def test_baseline_template_is_copied_verbatim(tmp_path):
    """No placeholder to substitute -- and none invented."""
    b = _driver()
    out = tmp_path / "baseline.yaml"
    b.instantiate_config(BASELINE_TEMPLATE, tmp_path / "unused_ref.sdf", out)
    assert out.read_text() == BASELINE_TEMPLATE.read_text()


def test_production_template_placeholder_is_substituted(tmp_path):
    b = _driver()
    out = tmp_path / "production.yaml"
    b.instantiate_config(PRODUCTION_TEMPLATE, REAL_POSE, out)
    text = out.read_text()
    assert "REPLACE_ME" not in text
    assert str(REAL_POSE) in text
    # Nothing else moves: the arm differs from A's arms by the strategy only.
    assert "weighted_rank_sum" in text


def test_a_template_declaring_a_reference_without_a_placeholder_is_refused(tmp_path):
    """
    Template drift. Writing the file anyway would leave a `REPLACE_ME` path in
    a config that is about to be executed, surfacing later as a confusing
    file-not-found instead of a clear refusal here.
    """
    b = _driver()
    drifted = tmp_path / "drifted.yaml"
    drifted.write_text(
        "engine: vina\n"
        "ranking:\n"
        "  strategy: single\n"
        "  primary_metric: docking_score\n"
        "  metrics:\n"
        "    docking_score: {}\n"
        "  reference_compound:\n"
        "    pose: /some/real/path.sdf\n"
    )
    with pytest.raises(RuntimeError, match="has drifted"):
        b.instantiate_config(drifted, tmp_path / "ref.sdf", tmp_path / "out.yaml")


# ------------------------------------------------------------------ manifest

def _synthetic_campaign(tmp_path, target="T1"):
    """
    The minimum frozen file set `discover_targets` requires, plus the
    `provenance.command_line` that `extract_receptor_path` reads. Built to the
    real schema, so the manifest is assembled from real reads rather than
    stubs.
    """
    campaign = tmp_path / "campaign"
    td = campaign / target
    (td / "step0_redock").mkdir(parents=True)
    (td / "screen_out").mkdir(parents=True)

    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("ATOM\n")

    (td / f"{target}_ref.sdf").write_text("REF\n")
    (td / "labels.csv").write_text("identifier,activity\nREFLIG,1\nactive1,1\n")
    (td / "checksums.sha256").write_text("a" * 64 + f"  {target}_ref.sdf\n")
    (td / "step0_redock" / "validation_report.json").write_text(
        json.dumps({"top_scored_rmsd": 1.0}))
    import shlex

    (td / "screen_out" / "run_manifest.json").write_text(json.dumps({
        "funnel": {"discovered_compound_count": 100,
                   "reconstruction_success_count": 99},
        "provenance": {"command_line": shlex.join(["dock2md", "screen", "--receptor", str(receptor)])},
    }))
    (td / "screen_out" / "interactions.csv").write_text(
        "identifier,interaction_type\nREFLIG,hydrogen_bond\n")
    (td / "screen_out" / "interactions.summary.csv").write_text("identifier\nREFLIG\n")
    return campaign


def test_manifest_declares_the_experiment_b_contract(tmp_path):
    b = _driver()
    campaign = _synthetic_campaign(tmp_path)
    manifest = b.build_manifest(["T1"], campaign, tmp_path / "out")

    assert manifest["experiment"] == "B"
    entry = manifest["targets"][0]
    assert set(entry["arms"]) == {"baseline", "dock2md"}
    assert entry["score_columns"] == {"baseline": "docking_score",
                                      "dock2md": "aggregate_rank_value"}
    assert entry["lower_is_better_arms"] == ["baseline", "dock2md"]
    assert entry["reference_id"] == "REFLIG"
    assert entry["frozen_dataset"]["checksums"].endswith("checksums.sha256")


def test_the_manifest_is_accepted_by_the_evaluator_for_both_arms(tmp_path):
    """
    Cross-module check: DD-230 taught the evaluator to resolve a per-arm score
    column from the manifest, and this is the manifest that relies on it.
    Resolving each arm must succeed, and resolving with NO fallback at all must
    still work -- which is the whole point, since no single column is correct
    for both arms.
    """
    b = _driver()
    ev = _evaluator()
    campaign = _synthetic_campaign(tmp_path)
    entry = b.build_manifest(["T1"], campaign, tmp_path / "out")["targets"][0]

    for arm in ("baseline", "dock2md"):
        assert ev.resolve_score_column(entry, arm, None) == b.SCORE_COLUMNS[arm]


def test_manifest_declares_the_reference_for_the_baseline_too(tmp_path):
    """
    Spec §3.0 excludes the reference from the enrichment population of every
    target. The baseline arm's ranking CSV carries no `is_reference_compound`
    marker (it configures no reference), so the exclusion can only come from
    the manifest's declared `reference_id`. Without it the co-crystallized
    ligand would be scored as an ordinary compound in that arm.
    """
    b = _driver()
    campaign = _synthetic_campaign(tmp_path)
    entry = b.build_manifest(["T1"], campaign, tmp_path / "out")["targets"][0]
    assert entry["reference_id"] == b.REFERENCE_ID


# ------------------------------------------------------------- execution gate

def test_dry_run_executes_neither_rank_nor_evaluate(tmp_path, capsys):
    """
    The default must not execute Experiment B. Asserted by absence of the two
    output artifacts a real run produces: the ranking CSVs and the report.
    """
    b = _driver()
    campaign = _synthetic_campaign(tmp_path)
    out = tmp_path / "out"

    rc = b.main(["--campaign-root", str(campaign), "--targets", "T1",
                 "--out", str(out)])
    assert rc == 0
    assert "DRY-RUN" in capsys.readouterr().out

    # Configs + manifest ARE written (harmless, and they are the dry-run's point)
    assert (out / "T1_baseline.yaml").exists()
    assert (out / "T1_dock2md.yaml").exists()
    assert (out / "manifest_experiment_b.json").exists()
    # ...but nothing was ranked or scored
    assert not (out / "T1_baseline_final_ranking.csv").exists()
    assert not (out / "T1_dock2md_final_ranking.csv").exists()
    assert not (out / "report_experiment_b.json").exists()


def test_evaluate_without_run_rank_is_refused(tmp_path, capsys):
    """Ranking CSVs must exist before enrichment; the gate is explicit."""
    b = _driver()
    campaign = _synthetic_campaign(tmp_path)
    rc = b.main(["--campaign-root", str(campaign), "--targets", "T1",
                 "--out", str(tmp_path / "out"), "--evaluate"])
    assert rc == 2
    assert "--evaluate requires --run-rank" in capsys.readouterr().err


def test_dry_run_plan_omits_receptor_for_baseline_and_includes_it_for_dock2md(
        tmp_path, capsys):
    """
    The receptor policy as it reaches the actual command line -- the end-to-end
    version of the `rank_command` tests above.
    """
    b = _driver()
    campaign = _synthetic_campaign(tmp_path)
    b.main(["--campaign-root", str(campaign), "--targets", "T1",
            "--out", str(tmp_path / "out")])
    out = capsys.readouterr().out

    baseline_line = next(l for l in out.splitlines() if "baseline:" in l)
    dock2md_line = next(l for l in out.splitlines() if "dock2md:" in l)
    assert "--receptor" not in baseline_line
    assert "--receptor" in dock2md_line


# ------------------------------------ review fixes: dry-run, DD-232 prerequisite

def test_dry_run_with_run_rank_is_refused(capsys):
    driver = _driver()
    rc = driver.main(["--dry-run", "--run-rank"])
    assert rc == 2
    assert "contradict" in capsys.readouterr().err


def test_evaluate_without_the_reference_path_check_is_refused(capsys):
    """DD-232: the reference-path consistency check is a prerequisite for the
    Experiment B run -- no enrichment analysis without it."""
    driver = _driver()
    rc = driver.main(["--run-rank", "--evaluate"])
    assert rc == 2
    assert "--reference-path-check" in capsys.readouterr().err


def test_a_target_missing_from_the_check_is_refused(tmp_path):
    driver = _driver()
    report = tmp_path / "check.json"
    report.write_text('{"T1": 1.0}')
    with pytest.raises(ValueError, match="T2"):
        driver.load_reference_path_check(report, ["T1", "T2"])


def test_a_void_target_is_recorded_not_silently_dropped(tmp_path, monkeypatch):
    driver = _driver()
    monkeypatch.setattr(driver.A, "extract_gate_evidence", lambda td: {
        "redock_rmsd_A": 1.0, "coverage": 1.0, "reference_feature_count": 5})
    m = driver.build_manifest(["T1", "T2"], tmp_path, tmp_path,
                              void_targets={"T2": 0.8})
    assert [e["target_id"] for e in m["targets"]] == ["T1"]
    assert m["void_targets"]["T2"]["reference_path_jaccard"] == 0.8


def test_the_evaluator_runs_under_this_interpreter():
    import inspect
    src = inspect.getsource(_driver().main)
    assert "sys.executable" in src and '"python",' not in src
