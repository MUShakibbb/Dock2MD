"""DD-442: the 5 ns replica study's manifest, generated configs, scorer and runner.

These pin the properties the pre-specified design relies on, with invented numbers only: no trajectory is read and
nothing is simulated. The point is that the design cannot drift from what it says: the seeds are unique and do not
collide with the DD-151 campaign's, a generated config differs from the shipped `md_standard.yaml` only in the keys the
manifest declares, the VAL-010 input hash agrees across the manifest, its asset record and the file itself, the
scorer counts a replica that lost its ligand (it must never drop out of the denominators), and the runner never
resumes a failed workspace in place or truncates the record of a failure.
"""
from __future__ import annotations

import hashlib
import os
import subprocess
import sys
import types
from pathlib import Path

import pytest

yaml = pytest.importorskip("yaml")

REPO_ROOT = Path(__file__).resolve().parents[2]
STUDY = REPO_ROOT / "validation" / "replicas_2026_11"
for path in (REPO_ROOT / "validation", STUDY):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

import make_configs as mc  # noqa: E402
import score_replicas as sr  # noqa: E402

MANIFEST = mc.load_manifest()
TEMPLATE = mc.load_template()
SYSTEMS = list(MANIFEST["systems"])
RUNS = [(s, r) for s in SYSTEMS for r in mc.replicas(MANIFEST)]


# ------------------------------------------------------------ manifest and configs


def test_the_study_is_four_systems_by_three_replicas_of_five_ns():
    assert SYSTEMS == ["VAL-003", "VAL-004", "VAL-006", "VAL-010"]
    assert len(RUNS) == 12
    assert MANIFEST["production_length_ns"] == 5.0
    assert MANIFEST["protocol_version"] == "v1"
    assert "VAL-005" not in SYSTEMS


def test_the_expected_frame_count_follows_from_the_length_and_the_template_interval():
    interval_ps = TEMPLATE["protocol"]["trajectory_interval_ps"]
    assert MANIFEST["expected_frames"] == int(MANIFEST["production_length_ns"] * 1000 / interval_ps) + 1 == 501


def test_the_manifest_is_internally_consistent():
    assert mc.validate_manifest(MANIFEST) == []


def test_seeds_follow_the_written_rule_and_are_unique():
    seeds = [mc.seed_for(MANIFEST, s, r) for s, r in RUNS]
    assert len(set(seeds)) == 12
    assert sorted(seeds) == [61011, 61012, 61013, 61021, 61022, 61023, 61031, 61032, 61033, 61041, 61042, 61043]


def test_seeds_do_not_collide_with_the_dd151_campaign():
    campaign = yaml.safe_load((REPO_ROOT / "experiments" / "dd151_v1_v2_experiment_manifest.yaml").read_text())
    used: set[int] = set()

    def collect(node):
        if isinstance(node, dict):
            for key, value in node.items():
                if key == "seed" and isinstance(value, int):
                    used.add(value)
                collect(value)
        elif isinstance(node, list):
            for item in node:
                collect(item)

    collect(campaign)
    assert used, "found no seeds in the DD-151 manifest; the collision check would be vacuous"
    assert not ({mc.seed_for(MANIFEST, s, r) for s, r in RUNS} & used)


@pytest.mark.parametrize("system,replica", RUNS)
def test_a_generated_config_differs_from_the_shipped_template_only_in_the_declared_keys(system, replica):
    config = mc.build_config(MANIFEST, TEMPLATE, system, replica)
    assert mc.keys_differing_from_template(config, TEMPLATE) <= set(MANIFEST["config_keys_set_per_run"])
    assert config["protocol"]["production_length_ns"] == 5.0
    assert config["protocol"]["seed"] == mc.seed_for(MANIFEST, system, replica)
    assert config["output"]["workspace"] == f"run_output_v1_rep5ns_replica_0{replica}"
    assert config["execution"]["resume"] is True
    assert config["execution"]["replicas"] == 1
    assert config["protocol"]["version"] == "v1"
    assert config["engine"] == "gromacs"


def test_a_retry_config_has_the_same_seed_a_new_workspace_and_the_same_declared_keys_only():
    original = mc.build_config(MANIFEST, TEMPLATE, "VAL-004", 2)
    retry = mc.build_config(MANIFEST, TEMPLATE, "VAL-004", 2, retry=True)
    assert retry["protocol"]["seed"] == original["protocol"]["seed"] == 61022
    assert retry["output"]["workspace"] == "run_output_v1_rep5ns_replica_02_retry1" != original["output"]["workspace"]
    assert mc.config_name_for(MANIFEST, 2, retry=True) == "rep5ns_v1_replica_02_retry1.yaml"
    assert mc.keys_differing_from_template(retry, TEMPLATE) <= set(MANIFEST["config_keys_set_per_run"])


def test_no_device_or_thread_count_is_written_into_a_config():
    config = mc.build_config(MANIFEST, TEMPLATE, "VAL-004", 1)
    assert config["execution"]["nt"] is None
    assert "device" not in config["execution"]


def test_make_configs_check_only_stops_on_a_changed_input(tmp_path):
    for spec in MANIFEST["systems"].values():
        for role in ("complex", "reference"):
            path = tmp_path / spec["dir"] / spec[role]["file"]
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("not the input the manifest names")
    problems = mc.check_inputs(MANIFEST, tmp_path)
    assert len(problems) == 8 and all("sha256" in p for p in problems)


def test_the_retry_cli_writes_one_config_and_refuses_a_second_retry(tmp_path, capsys):
    for spec in MANIFEST["systems"].values():
        for role in ("complex", "reference"):
            path = tmp_path / spec["dir"] / spec[role]["file"]
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("x")
    original = mc.check_inputs
    mc.check_inputs = lambda manifest, root: []          # the inputs here are placeholders; hashes are tested above
    try:
        assert mc.main(["--inputs-root", str(tmp_path), "--retry", "VAL-004:2"]) == 0
        written = list(tmp_path.glob("VAL-*/rep5ns_v1_replica_*_retry1.yaml"))
        assert [p.name for p in written] == ["rep5ns_v1_replica_02_retry1.yaml"]
        assert yaml.safe_load(written[0].read_text())["protocol"]["seed"] == 61022
        assert mc.main(["--inputs-root", str(tmp_path), "--retry", "VAL-004:2"]) == 1
        assert mc.main(["--inputs-root", str(tmp_path), "--retry", "VAL-005:1"]) == 1
    finally:
        mc.check_inputs = original


# ------------------------------------------------------------------ VAL-010 input


def test_val010_input_hash_agrees_across_manifest_asset_record_and_file():
    system_dir = REPO_ROOT / "validation" / "systems" / "VAL-010_4EY7_E20"
    file_sha = hashlib.sha256((system_dir / "inputs" / "complex_ter_split.pdb").read_bytes()).hexdigest()
    assert MANIFEST["systems"]["VAL-010"]["complex"]["sha256"] == file_sha
    record = next(a for a in yaml.safe_load((system_dir / "assets.yaml").read_text())["assets"]
                  if a["id"] == "complex_ter_split")
    assert record["sha256"] == file_sha
    assert record["location"]["in_repo"]["bytes"] == (system_dir / "inputs" / "complex_ter_split.pdb").stat().st_size


def test_val010_ter_split_is_the_generic_complex_plus_exactly_two_ter_lines():
    system_dir = REPO_ROOT / "validation" / "systems" / "VAL-010_4EY7_E20" / "inputs"
    base = (system_dir / "complex_generic.pdb").read_text().splitlines()
    cut = (system_dir / "complex_ter_split.pdb").read_text().splitlines()
    assert len(cut) - len(base) == 2
    assert [ln for ln in cut if not ln.startswith("TER")] == [ln for ln in base if not ln.startswith("TER")]
    assert sum(ln.startswith("TER") for ln in cut) - sum(ln.startswith("TER") for ln in base) == 2


def test_the_val010_ter_split_input_has_no_chain_gap_and_the_generic_one_has_two():
    from dock2md.receptor_gaps import find_chain_gaps

    system_dir = REPO_ROOT / "validation" / "systems" / "VAL-010_4EY7_E20" / "inputs"
    assert len(find_chain_gaps(system_dir / "complex_generic.pdb")) == 2
    assert find_chain_gaps(system_dir / "complex_ter_split.pdb") == []


# ------------------------------------------------------------------ scorer: statuses


def _workspace(root: Path, system: str = "VAL-004", replica: int = 1, *, retry: bool = False, csv: bool = True) -> Path:
    ws = root / MANIFEST["systems"][system]["dir"] / mc.workspace_for(MANIFEST, replica, retry=retry)
    (ws / "analysis" / "trajectory").mkdir(parents=True)
    (ws / "analysis" / "trajectory" / "whole.xtc").write_bytes(b"")
    if csv:
        (ws / "analysis" / "interaction_occupancy.csv").write_text("residue,interaction_type,occupancy_fraction\n")
    return ws


@pytest.fixture
def fake_comparator(monkeypatch):
    """Replace the comparator functions and the protocol check; return a mutable behaviour dict."""
    import protocol_identity as pi

    behaviour = {"frames": 501, "verdict": pi.VERIFIED, "occupancy": 1.0, "median": 0.15, "max": 0.3, "rmsd_error": None}

    def occupancy(run_path, contacts):
        return {f"{res} {kind}": behaviour["occupancy"] for res, kind in contacts}

    def rmsd(run_path):
        if behaviour["rmsd_error"]:
            raise sr.cmp.ComparatorError(behaviour["rmsd_error"])
        return {"frames": behaviour["frames"], "median_nm": behaviour["median"], "mean_nm": behaviour["median"],
                "max_nm": behaviour["max"], "final_nm": behaviour["median"], "median_nm_all_ca_fit": behaviour["median"],
                "pocket_residues": 40, "ligand_heavy_atoms": 20}

    monkeypatch.setattr(sr.cmp, "contact_occupancy", occupancy)
    monkeypatch.setattr(sr.cmp, "ligand_rmsd_to_crystal", rmsd)
    monkeypatch.setattr(sr.cmp, "production_start", lambda run_path: {"density_drift_kg_m3": 0.1})
    monkeypatch.setattr(sr, "count_frames", lambda ws: behaviour["frames"])
    monkeypatch.setattr(pi, "verify_protocol_identity",
                        lambda ws: types.SimpleNamespace(verdict=behaviour["verdict"], reason=None))
    return behaviour


def test_a_clean_run_is_scored(tmp_path, fake_comparator):
    _workspace(tmp_path)
    row = sr.score_replica(MANIFEST, "VAL-004", 1, [tmp_path])
    assert row["status"] == "scored"
    assert (row["pose_kept"], row["no_excursion"]) == (True, True)
    assert row["contacts_held"] == {"ASP27 salt_bridge": True}


def test_a_ligand_the_comparator_calls_a_periodic_image_is_counted_not_dropped(tmp_path, fake_comparator):
    _workspace(tmp_path)
    fake_comparator["rmsd_error"] = "run: a frame has ligand RMSD 3.10 nm (> 2.0); that is a periodic image, not a pose"
    row = sr.score_replica(MANIFEST, "VAL-004", 1, [tmp_path])
    assert row["status"] == "ligand_displaced"
    assert (row["pose_kept"], row["no_excursion"]) == (False, False)
    assert any("ligand leaving" in f for f in row["flags"])


def test_two_holding_replicas_and_one_that_lost_its_ligand_is_not_two_of_two(tmp_path, fake_comparator):
    for r in (1, 2, 3):
        _workspace(tmp_path, replica=r)
    rows = []
    for r in (1, 2, 3):
        fake_comparator["rmsd_error"] = (
            "run: a frame has ligand RMSD 3.10 nm (> 2.0); that is a periodic image, not a pose" if r == 3 else None)
        rows.append(sr.score_replica(MANIFEST, "VAL-004", r, [tmp_path]))
    summary = sr.summarise_system(MANIFEST, "VAL-004", rows)
    assert summary["n_counted"] == 3
    assert summary["pose_kept"] == {"k": 2, "n": 3, "median_nm_per_counted_replica": [0.15, 0.15, None]}
    assert summary["no_excursion"] == {"k": 2, "n": 3}
    assert summary["flags"], "the displaced run must be flagged for inspection"


def test_two_displaced_replicas_read_as_not_held_pose_not_a_system_that_cannot_be_assessed(tmp_path, fake_comparator):
    fake_comparator["rmsd_error"] = "run: a frame has ligand RMSD 3.10 nm (> 2.0); that is a periodic image, not a pose"
    fake_comparator["occupancy"] = 0.0
    for r in (1, 2, 3):
        _workspace(tmp_path, replica=r)
    rows = [sr.score_replica(MANIFEST, "VAL-004", r, [tmp_path]) for r in (1, 2, 3)]
    summary = sr.summarise_system(MANIFEST, "VAL-004", rows)
    assert summary["assessable"] is True
    assert summary["contacts"]["ASP27 salt_bridge"]["system_holds"] is False
    assert summary["pose_kept"]["k"] == 0 and summary["pose_kept"]["n"] == 3


def test_another_comparator_refusal_is_listed_with_its_message_and_not_counted(tmp_path, fake_comparator):
    _workspace(tmp_path)
    fake_comparator["rmsd_error"] = "run: the ligand heavy atoms of prep/system.gro and whole.gro differ"
    row = sr.score_replica(MANIFEST, "VAL-004", 1, [tmp_path])
    assert row["status"] == "comparator_error"
    assert "differ" in row["comparator_message"]


def test_a_trajectory_with_the_wrong_frame_count_is_not_scored(tmp_path, fake_comparator):
    _workspace(tmp_path)
    fake_comparator["frames"] = 321
    row = sr.score_replica(MANIFEST, "VAL-004", 1, [tmp_path])
    assert row["status"] == "incomplete_trajectory"


def test_a_missing_occupancy_file_is_incomplete_analysis_not_a_scored_zero(tmp_path, fake_comparator):
    _workspace(tmp_path, csv=False)
    row = sr.score_replica(MANIFEST, "VAL-004", 1, [tmp_path])
    assert row["status"] == "incomplete_analysis"


def test_a_protocol_drift_verdict_is_listed_and_not_counted(tmp_path, fake_comparator):
    _workspace(tmp_path)
    fake_comparator["verdict"] = "PROTOCOL_DRIFT_DETECTED"
    row = sr.score_replica(MANIFEST, "VAL-004", 1, [tmp_path])
    assert row["status"] == "protocol_not_verified"
    summary = sr.summarise_system(MANIFEST, "VAL-004", [row])
    assert summary["n_counted"] == 0 and summary["n_launched"] == 1


def _fail(tmp_path, replica=1, code="1", log="", system="VAL-004", workspace=True):
    """Leave the record of a run that failed: a workspace (optionally), a non-zero exit marker and a log."""
    if workspace:
        _workspace(tmp_path, system, replica)
    system_dir = tmp_path / MANIFEST["systems"][system]["dir"]
    system_dir.mkdir(parents=True, exist_ok=True)
    (system_dir / f"rep5ns_v1_replica_0{replica}.yaml.exit").write_text(f"{code} 2026-11-01T00:00:00\n")
    (system_dir / f"rep5ns_v1_replica_0{replica}.yaml.log").write_text(log)


def test_a_refused_run_is_scientific_by_rule_and_is_counted_with_every_endpoint_negative(tmp_path, fake_comparator):
    _fail(tmp_path, log="analysis failed\nError: refused by the gate\n")
    row = sr.score_replica(MANIFEST, "VAL-004", 1, [tmp_path])
    assert row["run_exit"]["class"] == "refused"
    assert row["status"] == "failed_scientific"
    assert (row["pose_kept"], row["no_excursion"]) == (False, False)
    assert row["contacts_held"] == {"ASP27 salt_bridge": False}
    summary = sr.summarise_system(MANIFEST, "VAL-004", [row])
    assert summary["n_counted"] == 1 and summary["contacts"]["ASP27 salt_bridge"]["k_held"] == 0


def test_a_crash_nobody_has_classified_is_flagged_and_blocks_the_assessment(tmp_path, fake_comparator):
    for r in (1, 2, 3):
        _workspace(tmp_path, replica=r)
    _fail(tmp_path, replica=3, code="137", log="Killed\n", workspace=False)
    rows = [sr.score_replica(MANIFEST, "VAL-004", r, [tmp_path]) for r in (1, 2, 3)]
    assert rows[2]["status"] == "incomplete" and rows[2]["unclassified_failure"] is True
    summary = sr.summarise_system(MANIFEST, "VAL-004", rows)
    assert summary["n_counted"] == 2 and summary["unclassified_failures"] == 1
    assert summary["assessable"] is False
    assert summary["contacts"]["ASP27 salt_bridge"]["system_holds"] is None


def test_the_owners_classification_decides_a_crash_scientific_counts_it_infrastructure_awaits_a_retry(tmp_path, fake_comparator):
    for r in (1, 2):
        _workspace(tmp_path, replica=r)
    _fail(tmp_path, replica=3, code="1", log="LINCS warnings\nStep 41200, time 82.4 (ps)  LINCS WARNING\n", workspace=False)
    scientific = sr.score_replica(MANIFEST, "VAL-004", 3, [tmp_path], {("VAL-004", 3): "scientific"})
    assert scientific["status"] == "failed_scientific" and scientific["failure_class"] == "scientific"
    infrastructure = sr.score_replica(MANIFEST, "VAL-004", 3, [tmp_path], {("VAL-004", 3): "infrastructure"})
    assert infrastructure["status"] == "incomplete"
    assert infrastructure["failure_class"] == "infrastructure"
    assert any("retry is pending" in f for f in infrastructure["flags"])
    assert "unclassified_failure" not in infrastructure


def test_a_scientific_failure_with_a_clean_retry_beside_it_is_not_rescued_by_the_retry(tmp_path, fake_comparator):
    _fail(tmp_path, replica=1, code="1", log="particles moved more than the cut-off\n")
    _workspace(tmp_path, replica=1, retry=True)
    row = sr.score_replica(MANIFEST, "VAL-004", 1, [tmp_path], {("VAL-004", 1): "scientific"})
    assert row["status"] == "failed_scientific"
    assert row["via_retry"] is False and "unused_retry_workspace" in row


def test_the_owners_classification_file_is_read_and_rejects_an_unknown_class(tmp_path):
    good = tmp_path / "c.yaml"
    good.write_text("VAL-004:\n  2: scientific\n  3: infrastructure\n")
    assert sr.load_classifications(good) == {("VAL-004", 2): "scientific", ("VAL-004", 3): "infrastructure"}
    assert sr.load_classifications(None) == {} and sr.load_classifications(tmp_path / "missing.yaml") == {}
    bad = tmp_path / "bad.yaml"
    bad.write_text("VAL-004:\n  2: probably-fine\n")
    with pytest.raises(ValueError):
        sr.load_classifications(bad)


def test_the_displaced_ligand_rule_keys_on_the_comparators_own_wording():
    """If the comparator's message changes, sr.DISPLACED_MESSAGE must change with it, or displaced runs go uncounted."""
    import inspect

    assert sr.DISPLACED_MESSAGE in inspect.getsource(sr.cmp.ligand_rmsd_to_crystal)


def test_the_last_attempt_in_the_exit_file_decides(tmp_path):
    system_dir = tmp_path / "VAL-004_1RA2"
    system_dir.mkdir()
    (system_dir / "c.yaml.exit").write_text("1 first attempt\n0 resumed attempt\n")
    assert sr.run_exit_note("VAL-004_1RA2", "c.yaml", [tmp_path])["class"] == "completed"
    (system_dir / "c.yaml.exit").write_text("0 first attempt\n137 later\n")
    assert sr.run_exit_note("VAL-004_1RA2", "c.yaml", [tmp_path])["class"] == "crashed"


def test_a_retry_of_a_classified_infrastructure_failure_is_scored_in_place_of_the_original(tmp_path, fake_comparator):
    _fail(tmp_path, code="137", log="Killed\n", workspace=False)       # failed before it made a workspace
    _workspace(tmp_path, retry=True)
    row = sr.score_replica(MANIFEST, "VAL-004", 1, [tmp_path], {("VAL-004", 1): "infrastructure"})
    assert row["status"] == "scored" and row["via_retry"] is True
    assert row["original"]["status"] == "incomplete" and row["original"]["failure_class"] == "infrastructure"
    assert row["seed"] == 61021


def test_a_retry_workspace_beside_an_unclassified_failure_is_not_scored(tmp_path, fake_comparator):
    _fail(tmp_path, code="137", log="Killed\n", workspace=False)
    _workspace(tmp_path, retry=True)
    row = sr.score_replica(MANIFEST, "VAL-004", 1, [tmp_path])
    assert row["status"] == "incomplete" and row["unclassified_failure"] is True
    assert row["via_retry"] is False and "unused_retry_workspace" in row


def test_a_retry_workspace_beside_a_completed_original_is_reported_and_not_scored(tmp_path, fake_comparator):
    _workspace(tmp_path)
    _workspace(tmp_path, retry=True)
    row = sr.score_replica(MANIFEST, "VAL-004", 1, [tmp_path])
    assert row["status"] == "scored" and row["via_retry"] is False
    assert "unused_retry_workspace" in row and any("retry workspace exists" in f for f in row["flags"])


def test_a_run_that_was_never_launched_is_not_found_and_is_not_counted_as_launched(tmp_path):
    row = sr.score_replica(MANIFEST, "VAL-004", 1, [tmp_path])
    assert row["status"] == "not_found"
    assert sr.summarise_system(MANIFEST, "VAL-004", [row])["n_launched"] == 0


def test_a_system_holds_a_contact_when_two_of_three_counted_replicas_hold_it(tmp_path, fake_comparator):
    for r, occ in ((1, 0.9), (2, 0.55), (3, 0.10)):
        _workspace(tmp_path, replica=r)
    rows = []
    for r, occ in ((1, 0.9), (2, 0.55), (3, 0.10)):
        fake_comparator["occupancy"] = occ
        rows.append(sr.score_replica(MANIFEST, "VAL-004", r, [tmp_path]))
    contact = sr.summarise_system(MANIFEST, "VAL-004", rows)["contacts"]["ASP27 salt_bridge"]
    assert (contact["k_held"], contact["n"], contact["system_holds"]) == (2, 3, True)


def test_the_occupancy_threshold_is_inclusive(tmp_path, fake_comparator):
    for r in (1, 2, 3):
        _workspace(tmp_path, replica=r)
    rows = []
    for occ in (0.50, 0.4999, 0.0):
        fake_comparator["occupancy"] = occ
        rows.append(sr.score_replica(MANIFEST, "VAL-004", len(rows) + 1, [tmp_path]))
    contact = sr.summarise_system(MANIFEST, "VAL-004", rows)["contacts"]["ASP27 salt_bridge"]
    assert (contact["k_held"], contact["system_holds"]) == (1, False)


def test_thresholds_in_the_manifest_are_the_ones_the_design_states():
    ends = MANIFEST["endpoints"]
    assert (ends["contact_held_min_occupancy"], ends["pose_kept_max_median_nm"], ends["no_excursion_max_nm"],
            ends["system_held_min_replicas"]) == (0.50, 0.40, 1.0, 2)
    design = (STUDY / "DESIGN.md").read_text(encoding="utf-8")
    for text in ("occupancy >= **0.50**", "<= **0.40 nm**", "above **1.0 nm**", "at least **2** of the counted replicas"):
        assert text in design, text


# ------------------------------------------------------------------------ runner


def _fake_environment(tmp_path: Path, *, dock2md_exit: int = 0, identity_exit: int = 0):
    """A PATH whose `dock2md` makes the workspace and exits as told, and whose `python` stands in for the identity check."""
    if sys.platform == "win32":
        pytest.skip("run_study.sh is a POSIX bash script")
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    (bin_dir / "dock2md").write_text(
        "#!/usr/bin/env bash\n"
        'ws=$(awk \'/^  workspace:/{print $2}\' "$3")\n'
        'echo "fake dock2md $*"\n'
        'mkdir -p "$ws"; echo data > "$ws/file.txt"\n'
        f"exit {dock2md_exit}\n")
    (bin_dir / "python").write_text(f"#!/usr/bin/env bash\necho 'PROTOCOL_V1_VERIFIED fake'\nexit {identity_exit}\n")
    for f in bin_dir.iterdir():
        f.chmod(0o755)
    root = tmp_path / "root"
    system_dir = root / "VAL-004_1RA2"
    system_dir.mkdir(parents=True)
    for r in (1, 2, 3):
        (system_dir / f"rep5ns_v1_replica_0{r}.yaml").write_text(
            f"output:\n  workspace: run_output_v1_rep5ns_replica_0{r}\n")
    (system_dir / "rep5ns_v1_replica_02_retry1.yaml").write_text(
        "output:\n  workspace: run_output_v1_rep5ns_replica_02_retry1\n")
    env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}")
    return root, env


def _run(root, env, *args):
    return subprocess.run(["bash", str(STUDY / "run_study.sh"), str(root), "8", *args], env=env,
                          capture_output=True, text=True)


def test_the_runner_runs_one_run_writes_the_record_and_skips_it_when_asked_again(tmp_path):
    root, env = _fake_environment(tmp_path)
    first = _run(root, env, "--only", "VAL-004_1RA2", "1")
    assert first.returncode == 0, first.stderr
    system_dir = root / "VAL-004_1RA2"
    assert (system_dir / "rep5ns_v1_replica_01.yaml.exit").read_text().split()[0] == "0"
    assert (system_dir / "run_output_v1_rep5ns_replica_01.sha256").read_text().strip()
    assert "fake dock2md md run rep5ns_v1_replica_01.yaml --device gpu --threads 8" in \
        (system_dir / "rep5ns_v1_replica_01.yaml.log").read_text()
    again = _run(root, env, "--only", "VAL-004_1RA2", "1")
    assert again.returncode == 0 and "SKIP" in again.stdout


def test_the_runner_stops_at_a_failed_run_keeps_the_record_and_refuses_to_run_it_in_place(tmp_path):
    root, env = _fake_environment(tmp_path, dock2md_exit=3)
    system_dir = root / "VAL-004_1RA2"
    first = _run(root, env, "--only", "VAL-004_1RA2", "2")
    assert first.returncode == 3 and "STOP" in first.stderr
    log_before = (system_dir / "rep5ns_v1_replica_02.yaml.log").read_text()
    assert log_before.strip()
    second = _run(root, env, "--only", "VAL-004_1RA2", "2")
    assert second.returncode == 1 and "Do not re-run it in place" in second.stderr
    # the failure record is intact and was not extended by a second attempt
    assert (system_dir / "rep5ns_v1_replica_02.yaml.log").read_text() == log_before
    assert (system_dir / "rep5ns_v1_replica_02.yaml.exit").read_text().split()[0] == "3"


def test_the_runner_retry_uses_the_retry_config_only_after_a_recorded_failure(tmp_path):
    root, env = _fake_environment(tmp_path)
    system_dir = root / "VAL-004_1RA2"
    refused = _run(root, env, "--retry", "VAL-004_1RA2", "2")
    assert refused.returncode == 1 and "nothing to retry" in refused.stderr
    (system_dir / "rep5ns_v1_replica_02.yaml.exit").write_text("137 preempted\n")
    retried = _run(root, env, "--retry", "VAL-004_1RA2", "2")
    assert retried.returncode == 0, retried.stderr
    assert (system_dir / "run_output_v1_rep5ns_replica_02_retry1").is_dir()
    # the original's record is untouched
    assert (system_dir / "rep5ns_v1_replica_02.yaml.exit").read_text() == "137 preempted\n"


def test_the_runner_stops_when_the_protocol_identity_check_fails_but_keeps_the_run(tmp_path):
    root, env = _fake_environment(tmp_path, identity_exit=1)
    result = _run(root, env, "--only", "VAL-004_1RA2", "1")
    assert result.returncode == 1 and "protocol identity did not verify" in result.stderr
    system_dir = root / "VAL-004_1RA2"
    assert (system_dir / "run_output_v1_rep5ns_replica_01").is_dir()
    assert (system_dir / "run_output_v1_rep5ns_replica_01.protocol_identity.txt").read_text().strip()


def test_a_protocol_identity_stop_is_not_skipped_past_when_the_run_is_asked_for_again(tmp_path):
    root, env = _fake_environment(tmp_path, identity_exit=1)
    system_dir = root / "VAL-004_1RA2"
    assert _run(root, env, "--only", "VAL-004_1RA2", "1").returncode == 1
    assert (system_dir / "rep5ns_v1_replica_01.yaml.identity").read_text().split()[0] == "1"
    again = _run(root, env, "--only", "VAL-004_1RA2", "1")
    assert again.returncode == 1 and "SKIP" not in again.stdout
    assert "did not verify" in again.stderr


def test_continue_is_disabled_and_leaves_a_failed_run_untouched(tmp_path):
    # DEVIATIONS.md row 9 / DD-445: `md run --resume` restarts an interrupted production from step 0 instead of
    # continuing it, so --continue would be a hidden same-seed re-run of the original.
    root, env = _fake_environment(tmp_path)
    system_dir = root / "VAL-004_1RA2"
    (system_dir / "run_output_v1_rep5ns_replica_01").mkdir()
    (system_dir / "rep5ns_v1_replica_01.yaml.exit").write_text("137 killed\n")
    (system_dir / "rep5ns_v1_replica_01.yaml.log").write_text("first attempt, killed\n")
    result = _run(root, env, "--continue", "VAL-004_1RA2", "1")
    assert result.returncode == 1 and "--continue is disabled" in result.stderr
    assert (system_dir / "rep5ns_v1_replica_01.yaml.log").read_text() == "first attempt, killed\n"
    assert (system_dir / "rep5ns_v1_replica_01.yaml.exit").read_text() == "137 killed\n"
    assert not (system_dir / "run_output_v1_rep5ns_replica_01" / "file.txt").exists()


def test_a_workspace_with_no_exit_record_is_never_resumed_in_place(tmp_path):
    root, env = _fake_environment(tmp_path)
    system_dir = root / "VAL-004_1RA2"
    (system_dir / "run_output_v1_rep5ns_replica_03").mkdir()          # the whole script was killed mid-run
    result = _run(root, env, "--only", "VAL-004_1RA2", "3")
    assert result.returncode == 1 and "an interrupted run" in result.stderr
    assert not (system_dir / "rep5ns_v1_replica_03.yaml.log").exists()   # no attempt was started
    assert not (system_dir / "run_output_v1_rep5ns_replica_03" / "file.txt").exists()


def test_an_interrupted_run_gets_the_one_retry_in_a_new_workspace_and_the_original_is_kept(tmp_path):
    root, env = _fake_environment(tmp_path)
    system_dir = root / "VAL-004_1RA2"
    original = system_dir / "run_output_v1_rep5ns_replica_02"
    original.mkdir()
    (original / "partial.txt").write_text("interrupted\n")
    retried = _run(root, env, "--retry", "VAL-004_1RA2", "2")
    assert retried.returncode == 0, retried.stderr
    assert (system_dir / "run_output_v1_rep5ns_replica_02_retry1").is_dir()
    assert "--resume" not in (system_dir / "rep5ns_v1_replica_02_retry1.yaml.log").read_text()
    assert [p.name for p in original.iterdir()] == ["partial.txt"]    # the interrupted workspace is untouched
