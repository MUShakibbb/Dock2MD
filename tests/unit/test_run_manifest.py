"""
Unit tests for run_manifest.py: StageTimer (monotonic, additive,
never-invented timings), FunnelCounts/RunManifest (explicit
compound-vs-pose count units, optional-field JSON writer), and
combine_screen_manifest (semantic composition -- never double-counts
lifecycle/funnel fields shared by both sub-engines).
"""

from __future__ import annotations

import json
import shlex
import time

from dock2md.run_manifest import (
    DOCK2MD_OUTPUT_SCHEMA_VERSION,
    FingerprintStageDetail,
    FunnelCounts,
    InteractionsStageDetail,
    RunManifest,
    StageTimer,
    combine_screen_manifest,
    split_command_line,
)


def test_stage_timer_records_positive_duration():
    timer = StageTimer()
    with timer.time_stage("reconstruction"):
        time.sleep(0.001)
    assert timer.stages["reconstruction"] > 0.0


def test_stage_timer_accumulates_repeated_calls():
    timer = StageTimer()
    with timer.time_stage("plip"):
        time.sleep(0.001)
    with timer.time_stage("plip"):
        time.sleep(0.001)
    assert len(timer.stages) == 1
    assert timer.stages["plip"] >= 0.002


def test_stage_timer_never_invents_unwrapped_stages():
    timer = StageTimer()
    with timer.time_stage("reconstruction"):
        pass
    assert "plip" not in timer.stages


def test_run_manifest_write_omits_none_fields(tmp_path):
    manifest = RunManifest(
        command="interactions",
        funnel=FunnelCounts(discovered_compound_count=100, discovered_pose_count=900),
    )
    path = tmp_path / "run_manifest.json"
    manifest.write(path)

    payload = json.loads(path.read_text(encoding="utf-8"))
    assert payload["command"] == "interactions"
    assert payload["funnel"]["discovered_compound_count"] == 100
    assert payload["funnel"]["discovered_pose_count"] == 900
    assert payload["schema_version"] == DOCK2MD_OUTPUT_SCHEMA_VERSION
    assert "eligible_compound_count" not in payload["funnel"]  # never-set field omitted
    assert "interactions_stage" not in payload  # never-set stage omitted entirely


def test_run_manifest_never_conflates_compound_and_pose_counts(tmp_path):
    """
    The exact real-benchmark scenario this correction addresses:
    discovered_compound_count (file/identity-level) and
    eligible_pose_count (pose-level) must be separately named fields,
    never the same generic key.
    """
    funnel = FunnelCounts(
        discovered_compound_count=1735,
        eligible_compound_count=1557,
        eligible_pose_count=13244,
        ineligible_compound_count=178,
        ineligible_pose_count=1530,
        selected_compound_count=312,
        selected_pose_count=312,
    )
    manifest = RunManifest(command="interactions", funnel=funnel)
    path = tmp_path / "run_manifest.json"
    manifest.write(path)

    payload = json.loads(path.read_text(encoding="utf-8"))["funnel"]
    assert payload["discovered_compound_count"] == 1735
    assert payload["eligible_compound_count"] == 1557
    assert payload["eligible_pose_count"] == 13244
    assert payload["discovered_compound_count"] != payload["eligible_pose_count"]


def test_run_manifest_from_dict_round_trip(tmp_path):
    original = RunManifest(
        command="fingerprint",
        funnel=FunnelCounts(fingerprint_count=294),
        fingerprint_stage=FingerprintStageDetail(feature_policy_id="fp_abc", observed_feature_count=36),
    )
    path = tmp_path / "manifest.json"
    original.write(path)

    reloaded = RunManifest.from_dict(json.loads(path.read_text(encoding="utf-8")))
    assert reloaded.funnel.fingerprint_count == 294
    assert reloaded.fingerprint_stage.feature_policy_id == "fp_abc"
    assert reloaded.fingerprint_stage.observed_feature_count == 36


def test_run_manifest_write_is_atomic_and_leaves_no_temp_file(tmp_path):
    # run_manifest.json is md_batch_orchestrator's sole completion/resume
    # anchor ("unparseable -> incomplete -> re-run"), so a crash mid-write
    # must never leave a truncated file at the anchor path. Pin the
    # temp-then-rename contract and that no .tmp straggler survives a
    # successful write.
    manifest = RunManifest(command="interactions", funnel=FunnelCounts())
    path = tmp_path / "nested" / "run_manifest.json"
    manifest.write(path)

    payload = json.loads(path.read_text(encoding="utf-8"))
    assert payload["command"] == "interactions"
    assert not list(tmp_path.rglob("*.tmp")), "no .tmp straggler after atomic write"

    # Overwrite-in-place must also stay atomic: the old complete payload is
    # only replaced by a complete new one, never truncated in between.
    manifest.funnel.discovered_compound_count = 7
    manifest.write(path)
    payload = json.loads(path.read_text(encoding="utf-8"))
    assert payload["funnel"]["discovered_compound_count"] == 7
    assert not list(tmp_path.rglob("*.tmp"))


# ==========================================================
# combine_screen_manifest -- semantic composition, no double-counting
# ==========================================================


def _interactions_manifest():
    return RunManifest(
        command="interactions",
        funnel=FunnelCounts(
            discovered_compound_count=1735,
            discovered_pose_count=14774,
            eligible_compound_count=1557,
            eligible_pose_count=13244,
            ineligible_compound_count=178,
            ineligible_pose_count=1530,
            selected_compound_count=312,
            selected_pose_count=312,
            reconstruction_success_count=312,
            reconstruction_failure_count=0,
            plip_success_count=312,
            plip_failure_count=0,
        ),
        interactions_stage=InteractionsStageDetail(
            docking_engine="vina", selection_policy="top_percent=20.0;selection_unit=compound",
            stage_timings_seconds={"reconstruction": 10.77, "plip": 31.93},
        ),
    )


def _fingerprint_manifest(fingerprint_count=312):
    return RunManifest(
        command="fingerprint",
        funnel=FunnelCounts(fingerprint_count=fingerprint_count),
        fingerprint_stage=FingerprintStageDetail(
            feature_policy_id="fp_792419f15a57", observed_feature_count=36,
            stage_timings_seconds={"fingerprint_construction": 0.05},
        ),
    )


def test_every_run_manifest_construction_site_sets_dock2md_version():
    """
    Structural guard, not a behavioral test: DD-058A found
    dock2md_version was a real RunManifest field that stayed None at
    every construction site for a long time before anyone noticed
    (DD-058F1 fixed it). This scans every `RunManifest(` call in the
    three engine modules that build a fresh manifest (RunEngine/
    InteractionsEngine/FingerprintEngine -- combine_screen_manifest is
    covered by its own dedicated test above) and fails loudly if a
    FUTURE call site is ever added without dock2md_version=, rather
    than relying on someone noticing it's silently absent from written
    JSON months later.
    """

    import re
    from pathlib import Path

    src_dir = Path(__file__).parent.parent.parent / "src" / "dock2md"
    for relpath in (
        "run_engine/coordinator.py",
        "interactions_engine.py",
        "fingerprint_engine.py",
    ):
        text = (src_dir / relpath).read_text()
        for match in re.finditer(r"RunManifest\(", text):
            start = match.end() - 1  # position of the opening '('
            depth = 0
            end = start
            for i in range(start, len(text)):
                if text[i] == "(":
                    depth += 1
                elif text[i] == ")":
                    depth -= 1
                    if depth == 0:
                        end = i
                        break
            call_text = text[start:end]
            assert "dock2md_version" in call_text, (
                f"{relpath}: a RunManifest(...) call near offset {start} "
                "does not set dock2md_version -- see DD-058F1."
            )


def test_combine_screen_manifest_populates_dock2md_version():
    """
    DD-058F1: dock2md_version was a real RunManifest field that stayed
    None at every construction site until this checkpoint -- without
    it, a run's manifest carries no record of which Dock2MD version
    produced it, blocking DD-058E's resume compatibility check.
    """

    from dock2md import __version__

    combined = combine_screen_manifest(_interactions_manifest(), _fingerprint_manifest())
    assert combined.dock2md_version == __version__


def test_combine_screen_manifest_copies_funnel_from_interactions_stage():
    combined = combine_screen_manifest(_interactions_manifest(), _fingerprint_manifest())

    assert combined.command == "screen"
    assert combined.funnel.discovered_compound_count == 1735
    assert combined.funnel.eligible_compound_count == 1557
    assert combined.funnel.selected_compound_count == 312
    assert combined.funnel.reconstruction_success_count == 312
    assert combined.funnel.plip_success_count == 312


def test_combine_screen_manifest_adds_fingerprint_count_without_duplicating_selected():
    combined = combine_screen_manifest(_interactions_manifest(), _fingerprint_manifest(fingerprint_count=312))

    # fingerprint_count is COPIED from the fingerprint stage, not
    # summed with selected_compound_count -- both happen to be 312
    # here because every selected compound produced a fingerprint, not
    # because the two numbers were added together (312 + 312 != 312).
    assert combined.funnel.fingerprint_count == 312
    assert combined.funnel.selected_compound_count == 312


def test_combine_screen_manifest_does_not_double_count_when_fingerprint_count_differs():
    """
    If fewer compounds produced a valid fingerprint than were selected
    (e.g. some had zero interactions filtered out downstream), the
    combined funnel must reflect the REAL fingerprint_count, never
    selected_compound_count + fingerprint_count summed together.
    """
    combined = combine_screen_manifest(_interactions_manifest(), _fingerprint_manifest(fingerprint_count=294))

    assert combined.funnel.selected_compound_count == 312
    assert combined.funnel.fingerprint_count == 294
    assert combined.funnel.fingerprint_count != 312 + 294


def test_combine_screen_manifest_preserves_separate_stage_detail():
    combined = combine_screen_manifest(_interactions_manifest(), _fingerprint_manifest())

    assert combined.interactions_stage.docking_engine == "vina"
    assert combined.interactions_stage.stage_timings_seconds == {"reconstruction": 10.77, "plip": 31.93}
    assert combined.fingerprint_stage.feature_policy_id == "fp_792419f15a57"
    assert combined.fingerprint_stage.stage_timings_seconds == {"fingerprint_construction": 0.05}
    # Stage timings are never summed across stages -- they measure
    # different work and must stay separately attributable.
    assert "plip" not in combined.fingerprint_stage.stage_timings_seconds
    assert "fingerprint_construction" not in combined.interactions_stage.stage_timings_seconds


def test_combine_screen_manifest_real_benchmark_funnel_arithmetic_coherent():
    """
    The real DHODH benchmark's identity-level funnel:
    1735 discovered -> 1557 eligible -> 312 selected -> 312
    reconstruction successes -> 312 PLIP successes -> 312 fingerprints.
    """
    combined = combine_screen_manifest(_interactions_manifest(), _fingerprint_manifest(fingerprint_count=312))
    funnel = combined.funnel

    assert funnel.discovered_compound_count == 1735
    assert funnel.eligible_compound_count == 1557
    assert funnel.ineligible_compound_count == 178
    assert funnel.eligible_compound_count + funnel.ineligible_compound_count == funnel.discovered_compound_count
    assert funnel.selected_compound_count == 312
    assert funnel.reconstruction_success_count == 312
    assert funnel.plip_success_count == 312
    assert funnel.fingerprint_count == 312


# ---------- split_command_line: the read side of `shlex.join(sys.argv)` ----------


def test_split_command_line_round_trips_a_posix_recorded_invocation():
    recorded = shlex.join(["-c", "screen", "--receptor", "/data/r.pdb", "--docking", "/d"])
    assert split_command_line(recorded) == [
        "-c", "screen", "--receptor", "/data/r.pdb", "--docking", "/d",
    ]


def test_split_command_line_keeps_linux_parsing_unchanged():
    # An unquoted POSIX path parses exactly as `shlex.split` always did.
    assert split_command_line("--receptor /data/r.pdb") == ["--receptor", "/data/r.pdb"]


def test_split_command_line_round_trips_windows_paths_and_apostrophes():
    # `shlex.join` is the recording contract on Windows too. POSIX mode
    # preserves quoted backslashes AND decodes the apostrophe escape
    # `'"'"'`; choosing non-POSIX mode from the reader's OS corrupts the
    # latter into three arguments.
    cases = [
        ["--receptor", r"C:\data\rec.pdb", "--docking", r"D:\d"],
        ["--receptor", r"C:\Program Files\rec.pdb"],
        ["--receptor", r"C:\data\it's here\rec.pdb"],
        ["--receptor", "/data/it's here/rec.pdb"],
    ]
    for argv in cases:
        assert split_command_line(shlex.join(argv)) == argv


def test_split_command_line_round_trips_empty_unicode_and_mixed_quote_arguments():
    argv = [
        "--empty", "", "--unicode", "C:\\data\\配体\\rec.pdb",
        "--literal", "a'b\"c d",
    ]
    assert split_command_line(shlex.join(argv)) == argv
