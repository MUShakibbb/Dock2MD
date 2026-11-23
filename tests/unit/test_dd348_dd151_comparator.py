"""DD-348: the DD-151 v1-versus-v2 comparator's arms and verdicts.

These pin the reading of DD-157's decision rule that DD-348 fixed before any
comparison was computed. They use invented numbers only; the campaign's own
trajectories are not read here.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

yaml = pytest.importorskip("yaml")

REPO_ROOT = Path(__file__).resolve().parents[2]
VALIDATION = REPO_ROOT / "validation"
if str(VALIDATION) not in sys.path:
    sys.path.insert(0, str(VALIDATION))

import dd151_comparator as cmp  # noqa: E402

MANIFEST = REPO_ROOT / "experiments" / "dd151_v1_v2_experiment_manifest.yaml"


def _arm(values):
    return cmp.arm_summary(list(values))


# ------------------------------------------------------------------ arms


def test_every_system_has_five_runs_per_arm_from_the_frozen_manifest():
    arms = cmp.arms_from_manifest(yaml.safe_load(MANIFEST.read_text(encoding="utf-8")))
    assert sorted(arms) == ["VAL-002", "VAL-004", "VAL-005", "VAL-010", "VAL-013"]
    for system, by_arm in arms.items():
        assert len(by_arm["v1"]) == 5, system
        assert len(by_arm["v2"]) == 5, system
    assert sum(not r["pre_existing"] for a in arms.values() for r in a["v1"] + a["v2"]) == 39


def test_pre_existing_v1_runs_keep_their_label_and_directory():
    arms = cmp.arms_from_manifest(yaml.safe_load(MANIFEST.read_text(encoding="utf-8")))
    archived = arms["VAL-002"]["v1"][0]
    assert archived["pre_existing"] and archived["run_dir"] == "VAL-002_3HTB_JZ4/run_output_v1"
    assert arms["VAL-004"]["v1"][1]["run_dir"] == "VAL-004_1RA2/run_output_v1_dd151_replica_02"
    assert arms["VAL-004"]["v2"][0]["run_dir"] == "VAL-004_1RA2/run_output_v2_dd151_replica_01"


def test_every_system_names_a_known_contact():
    arms = cmp.arms_from_manifest(yaml.safe_load(MANIFEST.read_text(encoding="utf-8")))
    assert set(cmp.KNOWN_CONTACTS) == set(arms)


# --------------------------------------------------------------- primary


def test_primary_supports_needs_both_halves():
    v1 = _arm([0.20, 0.30, 0.10, 0.25, 0.15])
    tight = _arm([0.19, 0.20, 0.21, 0.20, 0.20])
    assert cmp.primary_verdict(v1, tight)["verdict"] == "supports"
    # Same median, spread not halved: the hypothesis is not shown.
    loose = _arm([0.20, 0.28, 0.12, 0.24, 0.16])
    assert cmp.primary_verdict(v1, loose)["verdict"] == "not_shown"


def test_primary_tolerance_and_worse_thresholds():
    v1 = _arm([0.10, 0.10, 0.10, 0.12, 0.08])
    # Just under +0.02 nm is still "equal-or-lower"; +0.06 nm is "worse" whatever the spread.
    assert cmp.primary_verdict(v1, _arm([0.119] * 4 + [0.1191]))["equal_or_lower_median"]
    worse = cmp.primary_verdict(v1, _arm([0.16, 0.16, 0.16, 0.16, 0.1601]))
    assert worse["verdict"] == "worse" and worse["materially_lower_spread"]
    between = cmp.primary_verdict(v1, _arm([0.14, 0.14, 0.14, 0.14, 0.1401]))
    assert between["verdict"] == "not_shown" and not between["equal_or_lower_median"]


# ------------------------------------------------------------- secondary


def test_secondary_names_the_ceiling_and_the_unreported_contact():
    full = _arm([1.0, 1.0, 1.0, 0.99, 1.0])
    assert cmp.secondary_verdict(full, full)["verdict"] == "ceiling"
    never = _arm([0.0] * 5)
    assert cmp.secondary_verdict(never, never)["verdict"] == "not_assessable"
    wide, narrow = _arm([0.3, 0.45, 0.78, 0.97, 0.6]), _arm([0.6, 0.65, 0.7, 0.62, 0.68])
    assert cmp.secondary_verdict(wide, narrow)["verdict"] == "moves_less"
    assert cmp.secondary_verdict(narrow, wide)["verdict"] == "does_not_move_less"


# ----------------------------------------------------------- mechanistic


def test_mechanistic_needs_halved_drift_and_no_worse_temperature():
    drift_v1, drift_v2 = _arm([2.0, 2.2, 1.8, 2.1, 1.9]), _arm([0.5, 0.6, 0.4, 0.7, 0.5])
    cool, warm = _arm([0.1, 0.2, 0.1, 0.3, 0.2]), _arm([0.6, 0.7, 0.5, 0.8, 0.6])
    assert cmp.mechanistic_verdict(drift_v1, drift_v2, warm, cool)["verdict"] == "clearly_improves"
    assert cmp.mechanistic_verdict(drift_v1, drift_v2, cool, warm)["verdict"] == "not_shown"
    assert cmp.mechanistic_verdict(drift_v1, drift_v1, warm, cool)["verdict"] == "not_shown"


# ---------------------------------------------------------------- overall


def test_sign_test_floor_at_five_systems():
    assert cmp.sign_test_one_sided(5, 5) == pytest.approx(1 / 32)
    assert cmp.sign_test_one_sided(4, 5) == pytest.approx(6 / 32)


def _system(primary, mechanistic, ratio=0.4):
    return {"primary": {"verdict": primary, "sd_ratio_v2_over_v1": ratio},
            "mechanistic": {"verdict": mechanistic}}


def test_overall_follows_dd157s_three_branches():
    four = {f"S{i}": _system("supports", "not_shown") for i in range(4)}
    four["S4"] = _system("not_shown", "not_shown", ratio=1.2)
    assert cmp.overall(four)["primary_supported_overall"]
    assert "is met" in cmp.overall(four)["dd157_rule_reading"]

    one_worse = dict(four, S4=_system("worse", "clearly_improves"))
    result = cmp.overall(one_worse)
    assert not result["primary_supported_overall"]
    assert "rejection branch" in result["dd157_rule_reading"]

    nothing = {f"S{i}": _system("not_shown", "not_shown", ratio=1.1) for i in range(5)}
    assert "is not met" in cmp.overall(nothing)["dd157_rule_reading"]
    mechanistic_only = {f"S{i}": _system("not_shown", "clearly_improves", ratio=1.1) for i in range(5)}
    assert "is met" in cmp.overall(mechanistic_only)["dd157_rule_reading"]


# ------------------------------------------------- multi-replica layout


def test_shared_file_is_found_in_the_run_or_one_level_up(tmp_path):
    """`execution.replicas` keeps the manifest and prep/ beside replica_NN/."""
    replica = tmp_path / "run_output_v1_replicas" / "replica_01"
    replica.mkdir(parents=True)
    (tmp_path / "run_output_v1_replicas" / "run_manifest.json").write_text("{}", encoding="utf-8")
    assert cmp.shared_file(replica, "run_manifest.json").parent.name == "run_output_v1_replicas"

    (replica / "run_manifest.json").write_text("{}", encoding="utf-8")
    assert cmp.shared_file(replica, "run_manifest.json").parent == replica

    with pytest.raises(cmp.ComparatorError, match="prep/system.gro"):
        cmp.shared_file(replica, "prep/system.gro")


def test_a_run_of_the_other_protocol_is_refused(tmp_path):
    (tmp_path / "run_manifest.json").write_text('{"md_stage": {"protocol_version": "v2"}}', encoding="utf-8")
    cmp.check_protocol(tmp_path, "v2")
    with pytest.raises(cmp.ComparatorError, match="expected a v1 run"):
        cmp.check_protocol(tmp_path, "v1")
