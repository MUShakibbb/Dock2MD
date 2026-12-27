"""
test_md_extend.py

DD-512: comprehensive unit tests for `dock2md md extend` covering CLI duration
parsing, workspace auto-discovery (single, `sim/`, multi-replica, `md batch`),
preflight guards, `md.extensions.json` state machine & `--resume`, mocked
GROMACS continuation safety & XTC offset cleanup, `md_progress.py` appended-log
parsing, `md run --resume` guard, atomic re-analysis rollback, manifest/
provenance rendering, and `--export-handoff` for both GROMACS and OpenMM.
"""

from __future__ import annotations

import ast
import json
import subprocess
from pathlib import Path

import pytest

from dock2md import __version__
from dock2md.cli import CLI
from dock2md.exceptions import MDExtendError, MDResumeError
from dock2md.md_extend import (
    CONTINUATION_FILENAME,
    EXTENSIONS_FILENAME,
    ExtendDurationSpec,
    ExtendTarget,
    compute_target_leg,
    export_manual_handoff,
    extend_md_workspace,
    inspect_extendable_workspace,
    parse_extend_arguments,
    resolve_extend_targets,
    write_continuation_record,
)
from dock2md.md_ledger import MDLedgerWriter
from dock2md.md_progress import (
    compute_stage_progress,
    is_stage_finished,
    parse_reported_performance_ns_per_day,
    read_extended_planned_steps,
)
from dock2md.publication_provenance import write_provenance_markdown
from dock2md.run_manifest import MDStageDetail, MDStageDetailV2, RunManifest, RunProvenanceDetail


# ==========================================================
# Fixture builders
# ==========================================================


def _make_gromacs_workspace(
    ws: Path,
    *,
    engine: str = "gromacs",
    protocol_version: str = "v1",
    mode: str = "apo",
    identifier: str = "PROT",
    prod_ns: float = 50.0,
    dt_ps: float = 0.002,
    traj_interval_ps: float = 10.0,
    completed_production: bool = True,
    original_version: str = __version__,
    include_manifest: bool = True,
    shared_root: Path | None = None,
    replica_meta: dict | None = None,
    stale_ledger_prefix: str = "",
) -> Path:
    ws.mkdir(parents=True, exist_ok=True)
    root = shared_root or ws
    sim_dir = ws / "sim"
    sim_dir.mkdir(parents=True, exist_ok=True)
    prep_dir = root / "prep"
    prep_dir.mkdir(parents=True, exist_ok=True)

    prod_stage = "production_v2" if protocol_version == "v2" else "production"
    nsteps = int(round((prod_ns * 1000.0) / dt_ps))

    prov = {
        "dock2md_version": original_version,
        "effective_config": {
            "engine": engine,
            "mode": mode,
            "identifier": identifier,
            "force_field_family": "GAFF2",
            "receptor_path": str(root / "receptor.pdb"),
            "protocol": {
                "version": protocol_version,
                "timestep_fs": dt_ps * 1000.0,
                "temperature_k": 300.0,
                "pressure_bar": 1.0,
                "production_length_ns": prod_ns,
                "trajectory_interval_ps": traj_interval_ps,
                "seed": 42,
            },
        },
    }
    if replica_meta is not None:
        prov["replica"] = replica_meta
    (ws / "md.ledger.run_provenance.json").write_text(json.dumps(prov, indent=2), encoding="utf-8")

    # Write ledger (optionally with foreign absolute paths to prove workspace-relative resolution)
    with MDLedgerWriter(ws / "md.ledger.csv") as ledger:
        for st in ("em", "nvt", "npt"):
            ledger.write_row(
                compound_id=identifier, stage=st, status="completed",
                coordinate_path=Path(f"{stale_ledger_prefix}/fake/sim/{st}.gro") if stale_ledger_prefix else (sim_dir / f"{st}.gro"),
                checkpoint_path=None if st == "em" else (sim_dir / f"{st}.cpt"),
                wall_seconds=1.0, exit_code=0, timestamp_utc="2026-12-20T00:00:00+00:00",
            )
        if completed_production:
            coord_name = f"{prod_stage}.state.xml" if engine == "openmm" else f"{prod_stage}.gro"
            cpt_name = f"{prod_stage}.chk" if engine == "openmm" else f"{prod_stage}.cpt"
            ledger.write_row(
                compound_id=identifier, stage=prod_stage, status="completed",
                coordinate_path=Path(f"{stale_ledger_prefix}/fake/sim/{coord_name}") if stale_ledger_prefix else (sim_dir / coord_name),
                checkpoint_path=Path(f"{stale_ledger_prefix}/fake/sim/{cpt_name}") if stale_ledger_prefix else (sim_dir / cpt_name),
                wall_seconds=10.0, exit_code=0, timestamp_utc="2026-12-20T01:00:00+00:00",
            )

    if engine == "gromacs":
        nstx = int(round(traj_interval_ps / dt_ps))
        (sim_dir / f"{prod_stage}.mdp").write_text(
            f"integrator = md\ndt = {dt_ps}\nnsteps = {nsteps}\nnstxout-compressed = {nstx}\n",
            encoding="utf-8",
        )
        (sim_dir / f"{prod_stage}.tpr").write_bytes(b"FAKE_TPR_V0")
        (sim_dir / f"{prod_stage}.cpt").write_bytes(b"FAKE_CPT_V0")
        (sim_dir / f"{prod_stage}.xtc").write_bytes(b"FAKE_XTC_V0")
        (sim_dir / f"{prod_stage}.edr").write_bytes(b"FAKE_EDR_V0")
        (sim_dir / f"{prod_stage}.gro").write_text("fake\n1\n    1ALA     CA    1   0.000   0.000   0.000\n   1.0 1.0 1.0\n", encoding="utf-8")
        (sim_dir / f"{prod_stage}.log").write_text(
            f"Log file opened on Sun Dec 20 00:00:00 2026\n"
            f"           Step           Time\n"
            f"       {nsteps:8d}  {prod_ns * 1000.0:10.5f}\n"
            f"Performance:       25.000        0.960        6.912            1.000\n"
            f"Finished mdrun on rank 0 Sun Dec 20 01:00:00 2026\n",
            encoding="utf-8",
        )
        (prep_dir / "receptor.top").write_text("#include \"amber14sb.ff/forcefield.itp\"\n[ molecules ]\nProtein 1\n", encoding="utf-8")
        (prep_dir / "ionized.gro").write_text("fake\n1\n    1ALA     CA    1   0.000   0.000   0.000\n   1.0 1.0 1.0\n", encoding="utf-8")
    else:
        (prep_dir / "system.xml").write_text("<System/>", encoding="utf-8")
        (prep_dir / "system.pdb").write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n", encoding="utf-8")
        (sim_dir / f"{prod_stage}.chk").write_bytes(b"FAKE_OPENMM_CHK")
        (sim_dir / f"{prod_stage}.state.xml").write_text("<State/>", encoding="utf-8")
        (sim_dir / f"{prod_stage}.dcd").write_bytes(b"FAKE_DCD")
        (sim_dir / f"{prod_stage}.state.csv").write_text(
            f'#"Step","Time (ps)","Temperature (K)"\n'
            f"{nsteps // 2},{prod_ns * 500.0},300.0\n"
            f"{nsteps},{prod_ns * 1000.0},300.1\n",
            encoding="utf-8",
        )

    if include_manifest and shared_root is None:
        if protocol_version == "v2":
            md_stage = MDStageDetailV2(
                force_field_family="GAFF2",
                gromacs_version="2026.3",
                stage_status={prod_stage: "completed"},
                stage_wall_seconds={prod_stage: 10.0},
                commands_executed=[],
                checkpoint_lineage=[],
                effective_mdp={prod_stage: {"nsteps": str(nsteps), "dt": str(dt_ps)}},
                input_provenance={"receptor_source_path": str(root / "receptor.pdb"), "receptor_source_sha256": "abc123"},
                structure_triage={
                    "heteroatoms_stripped": [{"resname": "SO4", "chain": "A", "resid": 501, "classification": "buffer"}],
                    "heteroatoms_stripped_counts": {"SO4": 1},
                },
            )
        else:
            md_stage = MDStageDetail(
                force_field_family="GAFF2",
                gromacs_version="2026.3" if engine == "gromacs" else "openmm 8.5.2",
                stage_status={"em": "completed", "nvt": "completed", "npt": "completed", prod_stage: "completed"},
                stage_wall_seconds={prod_stage: 10.0},
                commands_executed=[],
                checkpoint_lineage=[],
                derived_parameters={
                    prod_stage: {"user_declared": {"production_length_ns": prod_ns, "timestep_fs": dt_ps * 1000.0}, "dock2md_derived": {}}
                } if engine == "gromacs" else None,
                effective_mdp={prod_stage: {"nsteps": str(nsteps), "dt": str(dt_ps)}} if engine == "gromacs" else None,
                input_provenance={"receptor_source_path": str(root / "receptor.pdb"), "receptor_source_sha256": "abc123"},
                structure_triage={
                    "heteroatoms_stripped": [{"resname": "SO4", "chain": "A", "resid": 501, "classification": "buffer"}],
                    "heteroatoms_stripped_counts": {"SO4": 1},
                },
            )
        manifest = RunManifest(
            command="md_run",
            dock2md_version=original_version,
            md_stage=md_stage,
            provenance=RunProvenanceDetail(
                python_version="3.12",
                dependency_versions={"mdanalysis": "2.10.0", "rdkit": "2025.03.1"},
            ),
        )
        manifest.write(root / "run_manifest.json")

    return ws


# ==========================================================
# 1. Duration & argument parsing tests
# ==========================================================


def test_parse_extend_arguments_supported_forms():
    spec, ws = parse_extend_arguments(["+50"])
    assert spec == ExtendDurationSpec(mode="by", value_ns=50.0)
    assert ws == Path(".")

    spec, ws = parse_extend_arguments(["+50.5", "my_run"])
    assert spec == ExtendDurationSpec(mode="by", value_ns=50.5)
    assert ws == Path("my_run")

    spec, ws = parse_extend_arguments(["+25ns"])
    assert spec == ExtendDurationSpec(mode="by", value_ns=25.0)

    spec, ws = parse_extend_arguments([], by_ns=50.0)
    assert spec == ExtendDurationSpec(mode="by", value_ns=50.0)
    assert ws == Path(".")

    spec, ws = parse_extend_arguments(["my_run"], to_ns=100.0)
    assert spec == ExtendDurationSpec(mode="to", value_ns=100.0)
    assert ws == Path("my_run")

    spec, ws = parse_extend_arguments(["my_run"], resume=True)
    assert spec == ExtendDurationSpec(mode="resume")
    assert ws == Path("my_run")

    spec, ws = parse_extend_arguments([], analyze_only=True)
    assert spec == ExtendDurationSpec(mode="analyze_only")
    assert ws == Path(".")


def test_parse_extend_arguments_refuses_bare_unsigned_duration():
    with pytest.raises(MDExtendError) as exc_info:
        parse_extend_arguments(["50"])
    msg = str(exc_info.value)
    assert "+50" in msg and "--by 50" in msg and "--to" in msg

    with pytest.raises(MDExtendError) as exc_info2:
        parse_extend_arguments(["50", "run_output"])
    assert "+50" in str(exc_info2.value)


def test_parse_extend_arguments_refuses_conflicts_and_non_positive():
    with pytest.raises(MDExtendError):
        parse_extend_arguments(["+50"], by_ns=50.0)
    with pytest.raises(MDExtendError):
        parse_extend_arguments([], by_ns=50.0, to_ns=100.0)
    with pytest.raises(MDExtendError):
        parse_extend_arguments(["+0"])
    with pytest.raises(MDExtendError):
        parse_extend_arguments([], by_ns=-10.0)
    with pytest.raises(MDExtendError):
        parse_extend_arguments(["+50"], resume=True)
    with pytest.raises(MDExtendError):
        parse_extend_arguments(["+50"], analyze_only=True)
    with pytest.raises(MDExtendError):
        parse_extend_arguments([])


def test_parse_extend_arguments_allows_unspecified_when_enabled():
    spec, ws = parse_extend_arguments(["./ws"], allow_unspecified=True)
    assert spec == ExtendDurationSpec(mode="unspecified")
    assert ws == Path("./ws")


# ==========================================================
# 2. Workspace discovery tests
# ==========================================================


def test_resolve_extend_targets_single_and_sim_subdir(tmp_path):
    ws = _make_gromacs_workspace(tmp_path / "run_output")
    targets = resolve_extend_targets(ws)
    assert len(targets) == 1
    assert targets[0].workspace == ws.resolve()
    assert targets[0].shared_root == ws.resolve()

    # Running from inside `sim/` walks up automatically
    targets_from_sim = resolve_extend_targets(ws / "sim")
    assert len(targets_from_sim) == 1
    assert targets_from_sim[0].workspace == ws.resolve()


def test_resolve_extend_targets_multi_replica_and_filter(tmp_path):
    root = tmp_path / "multi_run"
    for idx in (1, 2, 3):
        _make_gromacs_workspace(
            root / f"replica_{idx:02d}",
            shared_root=root,
            replica_meta={"label": f"replica_{idx:02d}", "index": idx, "seed": 41 + idx},
        )
    all_targets = resolve_extend_targets(root)
    assert [t.replica_label for t in all_targets] == ["replica_01", "replica_02", "replica_03"]
    assert all(t.shared_root == root.resolve() for t in all_targets)

    filtered = resolve_extend_targets(root, replicas="1,replica_03")
    assert [t.replica_label for t in filtered] == ["replica_01", "replica_03"]

    with pytest.raises(MDExtendError):
        resolve_extend_targets(root, replicas="9")


def test_resolve_extend_targets_batch_root_moved_paths(tmp_path):
    batch_root = tmp_path / "batch_moved"
    item1 = _make_gromacs_workspace(batch_root / "item_01", identifier="LIG1")
    item2 = _make_gromacs_workspace(batch_root / "item_02", identifier="LIG2")
    # Store stale foreign paths in batch_manifest.json to verify basename-relative recovery
    (batch_root / "batch_manifest.json").write_text(json.dumps({
        "items": [
            {"index": 1, "id": "cmpd_A", "workspace": "/old/colab/batch/item_01"},
            {"index": 2, "id": "cmpd_B", "workspace": "/old/colab/batch/item_02"},
        ]
    }), encoding="utf-8")

    targets = resolve_extend_targets(batch_root)
    assert [t.batch_item_id for t in targets] == ["cmpd_A", "cmpd_B"]
    assert [t.workspace for t in targets] == [item1.resolve(), item2.resolve()]

    filtered = resolve_extend_targets(batch_root, items="cmpd_B")
    assert len(filtered) == 1
    assert filtered[0].workspace == item2.resolve()


# ==========================================================
# 3. Preflight & state machine tests
# ==========================================================


def test_preflight_refuses_incomplete_initial_production(tmp_path):
    ws = _make_gromacs_workspace(tmp_path / "incomplete", completed_production=False)
    target = ExtendTarget(workspace=ws, shared_root=ws)
    with pytest.raises(MDExtendError) as exc_info:
        inspect_extendable_workspace(target)
    assert "md run --resume" in str(exc_info.value)


def test_preflight_refuses_to_less_than_or_equal_current(tmp_path):
    ws = _make_gromacs_workspace(tmp_path / "ws50", prod_ns=50.0)
    info = inspect_extendable_workspace(ExtendTarget(workspace=ws, shared_root=ws))
    with pytest.raises(MDExtendError) as exc_info:
        compute_target_leg(info, ExtendDurationSpec(mode="to", value_ns=50.0))
    assert "--by 50" in str(exc_info.value)

    with pytest.raises(MDExtendError):
        compute_target_leg(info, ExtendDurationSpec(mode="to", value_ns=30.0))


def test_preflight_detects_v2_and_foreign_ledger_paths_and_cross_version_warning(tmp_path):
    ws = _make_gromacs_workspace(
        tmp_path / "ws_v2",
        protocol_version="v2",
        prod_ns=10.0,
        original_version="0.4.0",
        stale_ledger_prefix="/content/drive/MyDrive/old_run",
    )
    info = inspect_extendable_workspace(ExtendTarget(workspace=ws, shared_root=ws))
    assert info.production_stage == "production_v2"
    assert info.current_ns == pytest.approx(10.0)
    assert any("0.4.0" in w for w in info.warnings)
    ext_idx, ext_stage, from_s, to_s, is_res = compute_target_leg(
        info, ExtendDurationSpec(mode="by", value_ns=5.0),
    )
    assert (ext_idx, ext_stage, from_s, to_s, is_res) == (1, "production_v2_ext_01", 5_000_000, 7_500_000, False)


def test_preflight_refuses_missing_checkpoint_without_mutating(tmp_path):
    ws = _make_gromacs_workspace(tmp_path / "no_cpt")
    (ws / "sim" / "production.cpt").unlink()
    with pytest.raises(MDExtendError) as exc_info:
        inspect_extendable_workspace(ExtendTarget(workspace=ws, shared_root=ws))
    assert "production.cpt" in str(exc_info.value)

    ws_omm = _make_gromacs_workspace(tmp_path / "omm_no_state", engine="openmm")
    (ws_omm / "sim" / "production.chk").unlink()
    (ws_omm / "sim" / "production.state.xml").unlink()
    with pytest.raises(MDExtendError) as exc_info2:
        inspect_extendable_workspace(ExtendTarget(workspace=ws_omm, shared_root=ws_omm))
    assert "production.chk" in str(exc_info2.value)


# ==========================================================
# 4. Mocked GROMACS execution, backup, failure/resume & XTC cleanup
# ==========================================================


def test_gromacs_extend_preserves_frozen_files_cleans_xtc_offsets_and_updates_manifest(tmp_path, monkeypatch):
    ws = _make_gromacs_workspace(tmp_path / "gmx_ws", prod_ns=50.0)
    mdp_before = (ws / "sim" / "production.mdp").read_bytes()
    prov_before = (ws / "md.ledger.run_provenance.json").read_bytes()

    # Stale MDAnalysis XTC offset cache that MUST be cleaned after append
    stale_offset = ws / "sim" / ".production.xtc_offsets.npz"
    stale_offset.write_bytes(b"STALE_OFFSET_DATA")

    monkeypatch.setattr("dock2md.md_extend.resolve_binary", lambda name, override=None: "/usr/bin/fake_gmx")
    monkeypatch.setattr(
        "dock2md.md_extend.resolve_gromacs_device",
        lambda pref, gmx_bin=None: type("R", (), {
            "device_preference": pref, "gpu_capable_build": False,
            "mdrun_device_flags": (), "resolved_description": "CPU",
        })(),
    )

    calls: list[list[str]] = []

    def fake_run(cmd, **kwargs):
        calls.append(cmd)
        if "convert-tpr" in cmd:
            out_idx = cmd.index("-o") + 1
            Path(cmd[out_idx]).write_bytes(b"FAKE_TPR_EXT1")
            return subprocess.CompletedProcess(cmd, 0, "ok", "")
        return subprocess.CompletedProcess(cmd, 0, "", "")

    def fake_mdrun(cmd, cwd, forwarded, timeout=None):
        calls.append(cmd)
        # Simulate GROMACS appending to production.log and updating cpt/xtc
        sim_dir = ws / "sim"
        with (sim_dir / "production.log").open("a", encoding="utf-8") as fh:
            fh.write(
                "Log file opened on Mon Dec 21 00:00:00 2026\n"
                "           Step           Time\n"
                "       50000000   100000.00000\n"
                "Performance:       30.000        0.800        5.000            1.000\n"
                "Finished mdrun on rank 0 Mon Dec 21 01:00:00 2026\n"
            )
        (sim_dir / "production.cpt").write_bytes(b"FAKE_CPT_V1")
        return subprocess.CompletedProcess(cmd, 0, "ok", "")

    monkeypatch.setattr("dock2md.md_extend.subprocess.run", fake_run)
    monkeypatch.setattr("dock2md.md_extend._run_mdrun_forwarding_signals", fake_mdrun)

    outcomes = extend_md_workspace(ws, ExtendDurationSpec(mode="by", value_ns=50.0), no_analyze=True)
    assert len(outcomes) == 1
    out = outcomes[0]
    assert out.from_ns == pytest.approx(50.0)
    assert out.to_ns == pytest.approx(100.0)
    assert out.ext_stage == "production_ext_01"
    assert out.continuation_mode == "gmx_cpi_append"

    # Frozen protocol files MUST be byte-for-byte untouched!
    assert (ws / "sim" / "production.mdp").read_bytes() == mdp_before
    assert (ws / "md.ledger.run_provenance.json").read_bytes() == prov_before

    # Original tpr preserved as .ext0, pre-leg checkpoint backed up, stale XTC offset cleared!
    assert (ws / "sim" / "production.tpr.ext0").read_bytes() == b"FAKE_TPR_V0"
    assert (ws / "sim" / "production.tpr").read_bytes() == b"FAKE_TPR_EXT1"
    assert (ws / "sim" / "checkpoints" / "production_ext_01_base.cpt").read_bytes() == b"FAKE_CPT_V0"
    assert not stale_offset.exists()

    # Exact idempotent `-nsteps 50000000` and `-cpi` flags used
    assert any("convert-tpr" in c and "-nsteps" in c and "50000000" in c for c in calls)
    assert any("mdrun" in c and "-cpi" in c for c in calls)

    # Ledger, md.extensions.json, CONTINUATION.json, run_manifest.json, PROVENANCE.md all updated!
    ext_doc = json.loads((ws / EXTENSIONS_FILENAME).read_text(encoding="utf-8"))
    assert len(ext_doc["legs"]) == 1
    assert ext_doc["legs"][0]["status"] == "completed"
    assert ext_doc["legs"][0]["to_ns"] == pytest.approx(100.0)
    assert ext_doc["legs"][0]["analysis_current"] is False

    cont_doc = json.loads((ws / "sim" / CONTINUATION_FILENAME).read_text(encoding="utf-8"))
    assert cont_doc["current_steps"] == 50_000_000
    assert cont_doc["current_ns"] == pytest.approx(100.0)

    manifest = json.loads((ws / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["md_stage"]["input_provenance"]["receptor_source_sha256"] == "abc123"
    assert manifest["md_stage"]["structure_triage"]["heteroatoms_stripped_counts"] == {"SO4": 1}
    # Original run's derived_parameters and effective_mdp MUST remain faithfully preserved!
    assert manifest["md_stage"]["derived_parameters"]["production"]["user_declared"]["production_length_ns"] == pytest.approx(50.0)
    assert manifest["md_stage"]["effective_mdp"]["production"]["nsteps"] == "25000000"
    assert len(manifest["md_stage"]["extensions"]) == 1
    assert manifest["md_stage"]["extensions"][0]["to_steps"] == 50_000_000
    assert manifest["md_stage"]["extensions"][0]["analysis_current"] is False
    # Original dependency_versions MUST be preserved!
    assert manifest["provenance"]["dependency_versions"]["mdanalysis"] == "2.10.0"

    prov_md = (ws / "PROVENANCE.md").read_text(encoding="utf-8")
    assert "### Extended run" in prov_md
    assert "production_ext_01" in prov_md
    assert "100 ns" in prov_md
    assert "stale (`--no-analyze`)" in prov_md


def test_gromacs_extend_failure_never_restarts_and_allows_resume(tmp_path, monkeypatch):
    ws = _make_gromacs_workspace(tmp_path / "gmx_fail", prod_ns=50.0)
    monkeypatch.setattr("dock2md.md_extend.resolve_binary", lambda name, override=None: "/usr/bin/fake_gmx")
    monkeypatch.setattr(
        "dock2md.md_extend.resolve_gromacs_device",
        lambda pref, gmx_bin=None: type("R", (), {
            "device_preference": pref, "gpu_capable_build": False,
            "mdrun_device_flags": (), "resolved_description": "CPU",
        })(),
    )

    def fake_run(cmd, **kwargs):
        if "convert-tpr" in cmd:
            Path(cmd[cmd.index("-o") + 1]).write_bytes(b"FAKE_TPR_EXT1")
        return subprocess.CompletedProcess(cmd, 0, "ok", "")

    mdrun_attempts = {"n": 0}

    def failing_mdrun(cmd, cwd, forwarded, timeout=None):
        mdrun_attempts["n"] += 1
        return subprocess.CompletedProcess(cmd, 1, "", "Fatal error: simulated crash")

    monkeypatch.setattr("dock2md.md_extend.subprocess.run", fake_run)
    monkeypatch.setattr("dock2md.md_extend._run_mdrun_forwarding_signals", failing_mdrun)

    with pytest.raises(MDExtendError) as exc_info:
        extend_md_workspace(ws, ExtendDurationSpec(mode="by", value_ns=50.0), no_analyze=True)
    assert "simulated crash" in str(exc_info.value)
    assert mdrun_attempts["n"] == 1  # Never retried without -cpi!

    # Starting a new +25 leg must now be refused until --resume finishes leg 1
    with pytest.raises(MDExtendError) as exc_info2:
        extend_md_workspace(ws, ExtendDurationSpec(mode="by", value_ns=25.0), no_analyze=True)
    assert "--resume" in str(exc_info2.value)

    # Now resume succeeds and completes leg 1 to 100 ns
    def succeeding_mdrun(cmd, cwd, forwarded, timeout=None):
        with (ws / "sim" / "production.log").open("a", encoding="utf-8") as fh:
            fh.write(
                "Log file opened on Mon Dec 21 02:00:00 2026\n"
                "           Step           Time\n"
                "       50000000   100000.00000\n"
                "Finished mdrun on rank 0 Mon Dec 21 03:00:00 2026\n"
            )
        return subprocess.CompletedProcess(cmd, 0, "ok", "")

    monkeypatch.setattr("dock2md.md_extend._run_mdrun_forwarding_signals", succeeding_mdrun)
    outcomes = extend_md_workspace(ws, ExtendDurationSpec(mode="resume"), no_analyze=True)
    assert outcomes[0].ext_stage == "production_ext_01"
    assert outcomes[0].to_ns == pytest.approx(100.0)


def test_atomic_reanalysis_preserves_existing_analysis_on_failure(tmp_path, monkeypatch):
    ws = _make_gromacs_workspace(tmp_path / "atomic_ws", prod_ns=50.0)
    analysis_dir = ws / "analysis"
    analysis_dir.mkdir()
    sentinel = analysis_dir / "report.md"
    sentinel.write_text("# Original 50 ns report\n", encoding="utf-8")

    monkeypatch.setattr("dock2md.md_extend.resolve_binary", lambda name, override=None: "/usr/bin/fake_gmx")
    monkeypatch.setattr(
        "dock2md.md_extend.resolve_gromacs_device",
        lambda pref, gmx_bin=None: type("R", (), {
            "device_preference": pref, "gpu_capable_build": False,
            "mdrun_device_flags": (), "resolved_description": "CPU",
        })(),
    )
    monkeypatch.setattr(
        "dock2md.md_extend.subprocess.run",
        lambda cmd, **kw: (
            Path(cmd[cmd.index("-o") + 1]).write_bytes(b"TPR1") if "convert-tpr" in cmd else None,
            subprocess.CompletedProcess(cmd, 0, "", ""),
        )[1],
    )

    def fake_mdrun(cmd, cwd, forwarded, timeout=None):
        with (ws / "sim" / "production.log").open("a", encoding="utf-8") as fh:
            fh.write(
                "Log file opened on Mon Dec 21 00:00:00 2026\n"
                "           Step           Time\n"
                "       50000000   100000.00000\n"
                "Finished mdrun on rank 0 Mon Dec 21 01:00:00 2026\n"
            )
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr("dock2md.md_extend._run_mdrun_forwarding_signals", fake_mdrun)

    def broken_analysis(self, *args, **kwargs):
        # Write a partial file into staging dir, then blow up
        staging = args[2]
        Path(staging).mkdir(parents=True, exist_ok=True)
        (Path(staging) / "partial.csv").write_text("corrupt", encoding="utf-8")
        raise RuntimeError("PLIP crashed")

    monkeypatch.setattr("dock2md.md_extend.AnalysisEngine.run", broken_analysis)

    with pytest.raises(MDExtendError) as exc_info:
        extend_md_workspace(ws, ExtendDurationSpec(mode="by", value_ns=50.0))
    assert "--analyze-only" in str(exc_info.value)

    # Original analysis directory MUST remain untouched and staging dir cleaned up!
    assert sentinel.read_text(encoding="utf-8") == "# Original 50 ns report\n"
    assert not (ws / "analysis.staging").exists()
    # Trajectory extension leg IS still durably recorded as completed!
    ext_doc = json.loads((ws / EXTENSIONS_FILENAME).read_text(encoding="utf-8"))
    assert ext_doc["legs"][0]["status"] == "completed"


# ==========================================================
# 5. md_progress.py appended-log fix & md run --resume guard
# ==========================================================


def test_md_progress_appended_log_is_not_falsely_finished(tmp_path):
    appended_in_flight = (
        "Log file opened on Sun Dec 20 00:00:00 2026\n"
        "           Step           Time\n"
        "         500000     1000.00000\n"
        "Performance:       10.000        2.400       17.280            1.000\n"
        "Finished mdrun on rank 0 Sun Dec 20 01:00:00 2026\n"
        "Log file opened on Mon Dec 21 00:00:00 2026\n"
        "           Step           Time\n"
        "         750000     1500.00000\n"
    )
    assert is_stage_finished(appended_in_flight) is False

    appended_just_opened = (
        "           Step           Time\n"
        "         500000     1000.00000\n"
        "Finished mdrun on rank 0 Sun Dec 20 01:00:00 2026\n"
        "Log file opened on Mon Dec 21 00:00:00 2026\n"
    )
    assert is_stage_finished(appended_just_opened) is False

    appended_done = appended_in_flight + (
        "Performance:       12.500        1.920       13.824            1.000\n"
        "Finished mdrun on rank 0 Mon Dec 21 02:00:00 2026\n"
    )
    assert is_stage_finished(appended_done) is True
    assert parse_reported_performance_ns_per_day(appended_done) == pytest.approx(12.5)

    # Progress against extended to_steps via planned_steps_override
    (tmp_path / EXTENSIONS_FILENAME).write_text(json.dumps({
        "production_stage": "production",
        "legs": [{"ext_index": 1, "to_steps": 1_000_000, "status": "running"}],
    }), encoding="utf-8")
    override = read_extended_planned_steps(tmp_path, "production")
    assert override == 1_000_000
    prog = compute_stage_progress(
        "production", appended_in_flight, "dt = 0.002\nnsteps = 500000\n",
        planned_steps_override=override,
    )
    assert prog.finished is False
    assert prog.planned_steps == 1_000_000
    assert prog.progress_fraction == pytest.approx(0.75)


def test_md_run_resume_refuses_extended_workspace(tmp_path):
    from dock2md.md_run_orchestrator import run_md_workflow
    from dock2md.md_workflow_config import MDWorkflowConfig

    ws = tmp_path / "ext_ws"
    ws.mkdir()
    (ws / EXTENSIONS_FILENAME).write_text(json.dumps({"legs": [{"ext_index": 1}]}), encoding="utf-8")

    cfg = MDWorkflowConfig(
        engine="gromacs",
        mode="apo",
        receptor_path=tmp_path / "rec.pdb",
        identifier="PROT",
        docked_complex_path=None,
        reference_ligand_path=None,
        chemistry_basis=None,
        ligand_source=None,
        force_field_family="GAFF2",
        acpype_bin=None,
        cgenff_str_path=None,
        cgenff_mol2_path=None,
        cgenff_resname=None,
        cgenff_ff_dir=None,
        cgenff_charmm2gmx_script=None,
        cgenff_err_path=None,
        openff_offxml=None,
        protocol={"version": "v1", "production_length_ns": 1.0},
        solvation={},
        analysis_capabilities=frozenset({"rmsd"}),
        workspace=ws,
        resume=True,
        gmx_bin=None,
        nt=None,
    )
    with pytest.raises(MDResumeError) as exc_info:
        run_md_workflow(cfg)
    assert "md extend" in str(exc_info.value)


# ==========================================================
# 6. Manifest byte-identity (unextended) & PROVENANCE rendering
# ==========================================================


def test_unextended_manifest_and_provenance_omit_extensions(tmp_path):
    m1 = RunManifest(
        command="md_run",
        dock2md_version=__version__,
        md_stage=MDStageDetail(force_field_family="GAFF2", gromacs_version="2026.3"),
    )
    p1 = tmp_path / "m1.json"
    m1.write(p1)
    raw1 = json.loads(p1.read_text(encoding="utf-8"))
    assert "extensions" not in raw1["md_stage"]

    m2 = RunManifest(
        command="md_run",
        dock2md_version=__version__,
        md_stage=MDStageDetailV2(force_field_family="GAFF2", gromacs_version="2026.3"),
    )
    p2 = tmp_path / "m2.json"
    m2.write(p2)
    raw2 = json.loads(p2.read_text(encoding="utf-8"))
    assert "extensions" not in raw2["md_stage"]

    prov_path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        prov_path, m1, identifier="PROT",
        citation_path=tmp_path / "CITATION.txt", run_manifest_path=p1,
    )
    assert "### Extended run" not in prov_path.read_text(encoding="utf-8")


def test_extended_manifest_roundtrip_and_multi_replica_provenance(tmp_path):
    legs = [
        {
            "ext_index": 1, "stage": "production_ext_01", "status": "completed",
            "from_ns": 50.0, "to_ns": 100.0, "continuation_mode": "gmx_cpi_append",
            "dock2md_version": __version__,
        },
    ]
    md_stage = MDStageDetail(
        force_field_family="GAFF2",
        gromacs_version="2026.3",
        extensions=legs,
        replicas=[
            {"index": 1, "label": "replica_01", "seed": 42, "workspace": "replica_01", "stage_status": {"production": "completed"}, "extensions": legs},
            {"index": 2, "label": "replica_02", "seed": 43, "workspace": "replica_02", "stage_status": {"production": "completed"}},
        ],
    )
    m = RunManifest(command="md_run", dock2md_version=__version__, md_stage=md_stage)
    mpath = tmp_path / "run_manifest.json"
    m.write(mpath)
    loaded = RunManifest.from_dict(json.loads(mpath.read_text(encoding="utf-8")))
    assert loaded.md_stage.extensions == legs

    prov_path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        prov_path, loaded, identifier="PROT",
        citation_path=tmp_path / "CITATION.txt", run_manifest_path=mpath,
    )
    text = prov_path.read_text(encoding="utf-8")
    assert "### Extended run" in text
    assert "replica_01" in text
    assert "Production sampling was subsequently extended" in text


# ==========================================================
# 7. Manual handoff export & CLI dispatch tests
# ==========================================================


def test_export_manual_handoff_gromacs_and_openmm(tmp_path):
    gmx_ws = _make_gromacs_workspace(tmp_path / "gmx_ws", prod_ns=50.0)
    gmx_info = inspect_extendable_workspace(ExtendTarget(workspace=gmx_ws, shared_root=gmx_ws))
    gmx_out = export_manual_handoff(gmx_info, tmp_path / "gmx_handoff", target_ns=100.0)
    assert (gmx_out / "production.tpr").is_file()
    assert (gmx_out / "production.cpt").is_file()
    assert (gmx_out / "production.mdp").is_file()
    assert (gmx_out / CONTINUATION_FILENAME).is_file()
    assert (gmx_out / "EXTEND_README.md").is_file()
    sh_text = (gmx_out / "extend_manual.sh").read_text(encoding="utf-8")
    assert "-nsteps" in sh_text and "-noappend" in sh_text and "trjcat" in sh_text
    assert 'cd "$(dirname "$0")"' in sh_text and "sys.argv" in sh_text

    # Refuses non-empty export dir
    with pytest.raises(MDExtendError):
        export_manual_handoff(gmx_info, gmx_out, target_ns=100.0)

    omm_ws = _make_gromacs_workspace(tmp_path / "omm_ws", engine="openmm", prod_ns=50.0)
    omm_info = inspect_extendable_workspace(ExtendTarget(workspace=omm_ws, shared_root=omm_ws))
    omm_out = export_manual_handoff(omm_info, tmp_path / "omm_handoff", target_ns=100.0)
    assert (omm_out / "system.xml").is_file()
    assert (omm_out / "system.pdb").is_file()
    assert (omm_out / "production.state.xml").is_file()
    py_text = (omm_out / "extend_manual.py").read_text(encoding="utf-8")
    ast.parse(py_text)  # Generated standalone OpenMM script must be valid Python!
    assert "MonteCarloBarostat" in py_text and "loadState" in py_text


def test_cli_md_extend_dry_run_print_commands_and_bare_refusal(tmp_path, capsys, monkeypatch):
    ws = _make_gromacs_workspace(tmp_path / "cli_ws", prod_ns=50.0)

    # Dry run
    monkeypatch.setattr("sys.argv", ["dock2md", "md", "extend", "+50", str(ws), "--dry-run"])
    rc = CLI().run()
    assert rc == 0
    captured = capsys.readouterr()
    assert "Dry run:" in captured.out
    assert "50 ns" in captured.out and "100 ns" in captured.out
    assert not (ws / EXTENSIONS_FILENAME).exists()

    # Print commands (even without duration)
    monkeypatch.setattr("sys.argv", ["dock2md", "md", "extend", "--print-commands", str(ws)])
    rc2 = CLI().run()
    assert rc2 == 0
    out2 = capsys.readouterr().out
    assert "convert-tpr" in out2 and "-cpi" in out2

    # Bare number refused cleanly via typed error
    monkeypatch.setattr("sys.argv", ["dock2md", "md", "extend", "50", str(ws)])
    with pytest.raises(MDExtendError):
        CLI().run()


def test_write_continuation_record_writes_valid_json(tmp_path):
    ws = _make_gromacs_workspace(tmp_path / "cont_ws", prod_ns=10.0)
    out_path = write_continuation_record(
        ws, engine="gromacs", protocol_version="v1", production_stage="production",
        mode="apo", identifier="PROT", force_field_family="GAFF2",
        dt_ps=0.002, current_steps=5_000_000, temperature_k=300.0,
        pressure_bar=1.0, trajectory_interval_ps=10.0,
    )
    assert out_path == ws.resolve() / "sim" / CONTINUATION_FILENAME
    doc = json.loads(out_path.read_text(encoding="utf-8"))
    assert doc["current_ns"] == pytest.approx(10.0)
    assert doc["files"]["tpr"]["path"] == "sim/production.tpr"
    assert doc["files"]["cpt"]["sha256"]


# ==========================================================
# 8. Cross-model adversarial review regression tests (DD-512)
# ==========================================================


def test_md_progress_real_gromacs_2026_restarting_header():
    """Real GROMACS 2026.3 appended logs emit `Restarting from checkpoint` and
    `:-) GROMACS - gmx mdrun`, not `Log file opened on`."""
    appended_before_first_step = (
        "           Step           Time\n"
        "         500000     1000.00000\n"
        "Finished mdrun on rank 0 Sun Dec 20 01:00:00 2026\n"
        "Restarting from checkpoint, appending to previous log file.\n"
        "                      :-) GROMACS - gmx mdrun, 2026.3 (-:\n"
    )
    assert is_stage_finished(appended_before_first_step) is False

    completed = appended_before_first_step + (
        "           Step           Time\n"
        "        1000000     2000.00000\n"
        "Finished mdrun on rank 0 Mon Dec 21 01:00:00 2026\n"
    )
    assert is_stage_finished(completed) is True


def test_find_gromacs_ligand_itp_handles_simulations_parent_and_multichain(tmp_path):
    """Paths containing 'simulations'/'conditions'/'multiple' and multi-chain
    `topol_Protein_chain_A.itp` must never hide or shadow the real ligand `.itp`."""
    from dock2md.md_extend import _find_gromacs_ligand_itp

    root = tmp_path / "simulations" / "conditions_multiple_run"
    prep = root / "prep"
    param = root / "param" / "ligand.acpype"
    prep.mkdir(parents=True)
    param.mkdir(parents=True)
    lig_itp = param / "ligand_GMX.itp"
    lig_itp.write_text("[ moleculetype ]\nligand 3\n", encoding="utf-8")
    (prep / "topol_Protein_chain_A.itp").write_text("[ moleculetype ]\nProtein_chain_A 3\n", encoding="utf-8")
    (prep / "system.top").write_text(
        '#include "amber14sb.ff/forcefield.itp"\n\n'
        "; ligand parameters\n"
        f'#include "{lig_itp}"\n\n'
        '#include "topol_Protein_chain_A.itp"\n'
        '#include "amber14sb.ff/tip3p.itp"\n'
        '#include "amber14sb.ff/ions.itp"\n'
        "[ system ]\ncomplex\n",
        encoding="utf-8",
    )
    assert _find_gromacs_ligand_itp(root) == lig_itp


def test_parse_log_energy_blocks_and_averages_across_two_legs_and_v2_objectives(tmp_path):
    from dock2md.md_equilibration_evidence import VERDICT_NOT_ASSESSED, assess_stage
    from dock2md.md_provenance_capture import parse_log_averages, parse_log_energy_blocks

    log_path = tmp_path / "production_v2.log"
    lines = []
    for leg, steps in ((0, range(0, 600, 100)), (1, range(500, 1300, 100))):
        for st in steps:
            lines.append(
                f"           Step           Time\n"
                f"        {st:7d}       {st * 0.002:8.5f}\n\n"
                f"   Energies (kJ/mol)\n"
                f"      Potential    Temperature\n"
                f"   -1.00000e+05    3.00000e+02\n\n"
            )
        lines.append(
            f"        <======  ###############  ==>\n"
            f"        <====  A V E R A G E S  ====>\n"
            f"        <==  ###############  ======>\n\n"
            f"        Statistics over {(leg + 1) * 600 + 1} steps using {(leg + 1) * 6 + 1} frames\n\n"
            f"   Energies (kJ/mol)\n"
            f"      Potential    Temperature\n"
            f"   -1.00000e+05    3.00000e+02\n\n"
        )
    log_path.write_text("".join(lines), encoding="utf-8")

    blocks = parse_log_energy_blocks(log_path)
    assert [b["step"] for b in blocks] == list(range(0, 1300, 100))
    avgs = parse_log_averages(log_path)
    assert avgs["steps"] == 1201

    ev = assess_stage(log_path, "production_v2", reference_temperature_k=300.0)
    assert ev is not None
    assert ev.block_count == 13
    verdicts = {s.quantity: s.verdict for s in ev.series}
    assert verdicts["temperature_k"] != VERDICT_NOT_ASSESSED
    assert verdicts["potential_energy_kj_mol"] != VERDICT_NOT_ASSESSED


def test_corrupt_extensions_json_refuses_loudly_without_overwriting(tmp_path):
    ws = _make_gromacs_workspace(tmp_path / "corrupt_ws", prod_ns=50.0)
    ext_path = ws / EXTENSIONS_FILENAME
    ext_path.write_text("{not valid json", encoding="utf-8")

    with pytest.raises(MDExtendError) as exc_info:
        inspect_extendable_workspace(ExtendTarget(workspace=ws, shared_root=ws))
    assert "corrupt JSON" in str(exc_info.value)
    assert ext_path.read_text(encoding="utf-8") == "{not valid json"


def test_multi_replica_partial_resume_skips_completed_replicas(tmp_path, monkeypatch):
    root = tmp_path / "multi_resume"
    r1 = _make_gromacs_workspace(root / "replica_01", shared_root=root, prod_ns=50.0)
    r2 = _make_gromacs_workspace(root / "replica_02", shared_root=root, prod_ns=50.0)
    # Only replica_02 has an unfinished leg; replica_01 has none
    (r2 / EXTENSIONS_FILENAME).write_text(json.dumps({
        "schema_version": 1, "engine": "gromacs", "protocol_version": "v1",
        "production_stage": "production", "initial_steps": 25_000_000, "initial_ns": 50.0, "dt_ps": 0.002,
        "legs": [{
            "ext_index": 1, "stage": "production_ext_01", "status": "failed",
            "from_steps": 25_000_000, "to_steps": 50_000_000, "from_ns": 50.0, "to_ns": 100.0,
        }],
    }), encoding="utf-8")

    monkeypatch.setattr("dock2md.md_extend.resolve_binary", lambda name, override=None: "/usr/bin/fake_gmx")
    monkeypatch.setattr(
        "dock2md.md_extend.resolve_gromacs_device",
        lambda pref, gmx_bin=None: type("R", (), {
            "device_preference": pref, "gpu_capable_build": False,
            "mdrun_device_flags": (), "resolved_description": "CPU",
        })(),
    )
    monkeypatch.setattr(
        "dock2md.md_extend.subprocess.run",
        lambda cmd, **kw: (
            Path(cmd[cmd.index("-o") + 1]).write_bytes(b"TPR1") if "convert-tpr" in cmd else None,
            subprocess.CompletedProcess(cmd, 0, "", ""),
        )[1],
    )

    def fake_mdrun(cmd, cwd, forwarded, timeout=None):
        with (Path(cwd) / "production.log").open("a", encoding="utf-8") as fh:
            fh.write(
                "Restarting from checkpoint, appending to previous log file.\n"
                "           Step           Time\n"
                "       50000000   100000.00000\n"
                "Finished mdrun on rank 0 Mon Dec 21 01:00:00 2026\n"
            )
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr("dock2md.md_extend._run_mdrun_forwarding_signals", fake_mdrun)

    outcomes = extend_md_workspace(root, ExtendDurationSpec(mode="resume"), no_analyze=True)
    assert len(outcomes) == 1
    assert outcomes[0].target.replica_label == "replica_02"
    assert not (r1 / EXTENSIONS_FILENAME).exists()


def test_concurrent_extend_lock_blocks_live_pid_and_reclaims_dead_pid(tmp_path):
    import os
    import socket
    from dock2md.md_extend import _workspace_extend_lock

    sim_dir = tmp_path / "sim"
    sim_dir.mkdir()
    lock_path = sim_dir / ".extend.lock"

    # Live PID on this host must be refused
    lock_path.write_text(json.dumps({"pid": os.getpid(), "host": socket.gethostname()}), encoding="utf-8")
    with pytest.raises(MDExtendError) as exc_info:
        with _workspace_extend_lock(sim_dir):
            pass
    assert ".extend.lock" in str(exc_info.value)

    # Dead PID on this host is safely reclaimed and cleaned up on exit
    lock_path.write_text(json.dumps({"pid": 2**30, "host": socket.gethostname()}), encoding="utf-8")
    with _workspace_extend_lock(sim_dir):
        assert lock_path.is_file()
    assert not lock_path.exists()


def test_analyze_only_unextended_preserves_manifest_and_refuses_unfinished(tmp_path, monkeypatch):
    ws = _make_gromacs_workspace(tmp_path / "unext_an", prod_ns=50.0)
    manifest_before = (ws / "run_manifest.json").read_bytes()

    monkeypatch.setattr("dock2md.md_extend._reanalyze_extended_workspace", lambda info, gmx_bin=None: None)
    extend_md_workspace(ws, ExtendDurationSpec(mode="analyze_only"))
    # Unextended manifest must remain byte-for-byte untouched!
    assert (ws / "run_manifest.json").read_bytes() == manifest_before

    # Unfinished leg must refuse --analyze-only
    (ws / EXTENSIONS_FILENAME).write_text(json.dumps({
        "legs": [{"ext_index": 1, "stage": "production_ext_01", "status": "running", "from_steps": 1, "to_steps": 2, "from_ns": 1.0, "to_ns": 2.0}]
    }), encoding="utf-8")
    with pytest.raises(MDExtendError) as exc_info:
        extend_md_workspace(ws, ExtendDurationSpec(mode="analyze_only"))
    assert "--resume" in str(exc_info.value)


def test_dry_run_cannot_combine_with_export_handoff_and_bad_plus_tokens_refused(tmp_path):
    ws = _make_gromacs_workspace(tmp_path / "ws_flags", prod_ns=50.0)
    with pytest.raises(MDExtendError):
        extend_md_workspace(
            ws, ExtendDurationSpec(mode="by", value_ns=50.0),
            dry_run=True, export_handoff_dir=tmp_path / "out",
        )
    assert not (tmp_path / "out").exists()

    with pytest.raises(MDExtendError):
        parse_extend_arguments(["+inf"])
    with pytest.raises(MDExtendError):
        parse_extend_arguments(["+50", "+60"])
    with pytest.raises(MDExtendError):
        parse_extend_arguments(["./a", "./b"], resume=True)


def test_workspace_extend_lock_stale_unlink_failure_never_yields_or_deletes(tmp_path, monkeypatch):
    import socket
    from dock2md.md_extend import _workspace_extend_lock

    sim_dir = tmp_path / "sim"
    sim_dir.mkdir()
    lock_path = sim_dir / ".extend.lock"
    original_payload = json.dumps({"pid": 2**30, "host": socket.gethostname()})
    lock_path.write_text(original_payload, encoding="utf-8")

    real_unlink = Path.unlink
    unlink_attempts = 0

    def fail_first_unlink(self, *args, **kwargs):
        nonlocal unlink_attempts
        if self == lock_path:
            unlink_attempts += 1
            if unlink_attempts == 1:
                raise PermissionError("simulated unlink failure")
        return real_unlink(self, *args, **kwargs)

    monkeypatch.setattr(Path, "unlink", fail_first_unlink)

    yielded = False
    with pytest.raises(MDExtendError) as exc_info:
        with _workspace_extend_lock(sim_dir):
            yielded = True

    assert yielded is False
    assert "reclaim" in str(exc_info.value).lower()
    # Must fail on the first reclaim error without retrying or unlinking in finally.
    assert unlink_attempts == 1
    assert lock_path.is_file()
    assert lock_path.read_text(encoding="utf-8") == original_payload


def test_workspace_extend_lock_concurrent_recreation_on_retry_never_yields_or_clobbers(
    tmp_path, monkeypatch,
):
    import socket
    from dock2md.md_extend import _workspace_extend_lock

    sim_dir = tmp_path / "sim"
    sim_dir.mkdir()
    lock_path = sim_dir / ".extend.lock"
    my_host = socket.gethostname()
    lock_path.write_text(json.dumps({"pid": 2**30, "host": my_host}), encoding="utf-8")

    # Even if a concurrent writer's lock happens to carry a dead/non-running PID,
    # attempt 1 MUST NOT reclaim a second time, fall through to yield, or delete it.
    racer_payload = json.dumps({"pid": 2**30 + 1, "host": my_host, "owner": "concurrent-writer"})
    real_unlink = Path.unlink
    recreated = False

    def unlink_then_race(self, *args, **kwargs):
        nonlocal recreated
        res = real_unlink(self, *args, **kwargs)
        if self == lock_path and not recreated:
            recreated = True
            lock_path.write_text(racer_payload, encoding="utf-8")
        return res

    monkeypatch.setattr(Path, "unlink", unlink_then_race)

    yielded = False
    with pytest.raises(MDExtendError) as exc_info:
        with _workspace_extend_lock(sim_dir):
            yielded = True

    assert yielded is False
    assert recreated is True
    assert ".extend.lock" in str(exc_info.value)
    assert lock_path.is_file()
    assert lock_path.read_text(encoding="utf-8") == racer_payload


def test_exported_openmm_handoff_probes_context_and_writes_chk_atomically(tmp_path, monkeypatch):
    import os
    import sys
    import types

    omm_ws = _make_gromacs_workspace(tmp_path / "omm_ws", engine="openmm", prod_ns=50.0)
    omm_info = inspect_extendable_workspace(ExtendTarget(workspace=omm_ws, shared_root=omm_ws))
    omm_out = export_manual_handoff(omm_info, tmp_path / "omm_handoff", target_ns=100.0)

    py_path = omm_out / "extend_manual.py"
    py_text = py_path.read_text(encoding="utf-8")
    ast.parse(py_text)

    registered = ["CUDA", "OpenCL", "CPU", "Reference"]
    failing_platforms: set[str] = {"CUDA"}
    probed: list[str] = []
    probe_particles: list[float] = []
    ops: list[tuple[str, ...]] = []

    class FakePlatformObj:
        def __init__(self, name: str):
            self._name = name

        def getName(self) -> str:
            return self._name

    class FakePlatform:
        @staticmethod
        def getNumPlatforms() -> int:
            return len(registered)

        @staticmethod
        def getPlatform(idx: int) -> FakePlatformObj:
            return FakePlatformObj(registered[idx])

        @staticmethod
        def getPlatformByName(name: str) -> FakePlatformObj:
            if name not in registered:
                raise RuntimeError(f"Unknown platform {name}")
            return FakePlatformObj(name)

    class FakeSystem:
        def __init__(self):
            self.forces: list[object] = []

        def addParticle(self, mass: float) -> None:
            probe_particles.append(mass)

        def getNumForces(self) -> int:
            return len(self.forces)

        def getForce(self, idx: int) -> object:
            return self.forces[idx]

        def addForce(self, force: object) -> None:
            self.forces.append(force)

    class FakeContext:
        def __init__(self, system, integrator, platform):
            pname = platform.getName()
            probed.append(pname)
            if pname in failing_platforms:
                raise Exception(f"CUDA_ERROR_NO_DEVICE on {pname}")

    class FakeSimulation:
        def __init__(self, topology, system, integrator, platform):
            self.platform = platform
            self.reporters: list[object] = []
            self.currentStep = 25_000_000

        def loadCheckpoint(self, path: str) -> None:
            self.currentStep = 25_000_000

        def loadState(self, path: str) -> None:
            self.currentStep = 25_000_000

        def step(self, n: int) -> None:
            self.currentStep += n

        def saveCheckpoint(self, path: str) -> None:
            p = Path(path)
            p.write_bytes(b"NEW_CHK")
            ops.append(("saveCheckpoint", p.name))

        def saveState(self, path: str) -> None:
            p = Path(path)
            p.write_text("<State/>", encoding="utf-8")
            ops.append(("saveState", p.name))

    fake_openmm = types.ModuleType("openmm")
    fake_openmm.Context = FakeContext
    fake_openmm.LangevinMiddleIntegrator = lambda *a, **kw: object()
    fake_openmm.MonteCarloBarostat = type("FakeBarostat", (), {"__init__": lambda self, *a, **kw: None})
    fake_openmm.OpenMMException = RuntimeError
    fake_openmm.Platform = FakePlatform
    fake_openmm.System = FakeSystem
    fake_openmm.VerletIntegrator = lambda dt: ("verlet", dt)
    fake_openmm.XmlSerializer = types.SimpleNamespace(deserialize=lambda text: FakeSystem())
    fake_openmm.unit = types.SimpleNamespace(kelvin=1.0, picosecond=1.0, bar=1.0)

    fake_openmm_app = types.ModuleType("openmm.app")
    fake_openmm_app.DCDReporter = lambda *a, **kw: object()
    fake_openmm_app.PDBFile = lambda path: types.SimpleNamespace(topology=object())
    fake_openmm_app.Simulation = FakeSimulation
    fake_openmm_app.StateDataReporter = lambda *a, **kw: object()

    monkeypatch.setitem(sys.modules, "openmm", fake_openmm)
    monkeypatch.setitem(sys.modules, "openmm.app", fake_openmm_app)

    ns: dict[str, object] = {"__name__": "extend_manual", "__file__": str(py_path)}
    exec(compile(py_text, str(py_path), "exec"), ns)
    pick_platform = ns["pick_platform"]
    main_fn = ns["main"]

    # 1. CUDA registered but fails Context -> falls back cleanly to OpenCL.
    assert pick_platform(None) == "OpenCL"
    assert probed == ["CUDA", "OpenCL"]
    assert probe_particles == [1.0, 1.0]

    # 2. Both CUDA and OpenCL fail Context -> falls back cleanly to CPU.
    probed.clear()
    failing_platforms.add("OpenCL")
    assert pick_platform(None) == "CPU"
    assert probed == ["CUDA", "OpenCL", "CPU"]

    # 3. Explicit --device gpu refuses loudly when no GPU platform can create a Context.
    probed.clear()
    with pytest.raises(RuntimeError) as gpu_exc:
        pick_platform(None, device="gpu")
    assert "CUDA_ERROR_NO_DEVICE" in str(gpu_exc.value)
    assert probed == ["CUDA", "OpenCL"]

    # 4. Explicit --platform CUDA refuses loudly when CUDA Context creation fails.
    probed.clear()
    with pytest.raises(RuntimeError) as plat_exc:
        pick_platform("CUDA")
    assert "CUDA" in str(plat_exc.value) and "CUDA_ERROR_NO_DEVICE" in str(plat_exc.value)

    # 5. Executing main() writes both out_chk and out_xml atomically via .tmp + os.replace.
    real_replace = os.replace

    def spy_replace(src, dst):
        ops.append(("replace", Path(src).name, Path(dst).name))
        return real_replace(src, dst)

    monkeypatch.setattr(os, "replace", spy_replace)
    monkeypatch.setattr(sys, "argv", ["extend_manual.py", "--by-ns", "0.01"])
    assert main_fn() == 0

    assert ("saveCheckpoint", "production_ext.chk.tmp") in ops
    assert ("replace", "production_ext.chk.tmp", "production_ext.chk") in ops
    assert ops.index(("saveCheckpoint", "production_ext.chk.tmp")) < ops.index(
        ("replace", "production_ext.chk.tmp", "production_ext.chk")
    )
    assert ("saveState", "production_ext.state.xml.tmp") in ops
    assert ("replace", "production_ext.state.xml.tmp", "production_ext.state.xml") in ops
    assert (omm_out / "production_ext.chk").is_file()
    assert not (omm_out / "production_ext.chk.tmp").exists()
    assert (omm_out / "production_ext.state.xml").is_file()
    assert not (omm_out / "production_ext.state.xml.tmp").exists()


def test_export_manual_handoff_writes_explicit_lf_newlines(tmp_path, monkeypatch):
    gmx_ws = _make_gromacs_workspace(tmp_path / "gmx_ws", prod_ns=50.0)
    gmx_info = inspect_extendable_workspace(ExtendTarget(workspace=gmx_ws, shared_root=gmx_ws))
    omm_ws = _make_gromacs_workspace(tmp_path / "omm_ws", engine="openmm", prod_ns=50.0)
    omm_info = inspect_extendable_workspace(ExtendTarget(workspace=omm_ws, shared_root=omm_ws))

    gmx_out = tmp_path / "gmx_handoff"
    omm_out = tmp_path / "omm_handoff"
    watched_roots = (gmx_out.resolve(), omm_out.resolve())

    recorded_newlines: dict[str, str | None] = {}
    real_write_text = Path.write_text
    real_open = Path.open

    def _is_watched(path: Path) -> bool:
        resolved = path.resolve()
        return any(root == resolved.parent or root in resolved.parents for root in watched_roots)

    def spy_write_text(self, data, encoding=None, errors=None, newline=None):
        if _is_watched(self):
            recorded_newlines[self.name] = newline
            # Simulate native Windows text-mode CRLF translation whenever newline is omitted.
            if newline is None:
                return real_write_text(self, data, encoding=encoding, errors=errors, newline="\r\n")
        return real_write_text(self, data, encoding=encoding, errors=errors, newline=newline)

    def spy_open(self, mode="r", buffering=-1, encoding=None, errors=None, newline=None):
        if "w" in mode and "b" not in mode and _is_watched(self):
            recorded_newlines[self.name] = newline
            if newline is None:
                return real_open(self, mode, buffering=buffering, encoding=encoding, errors=errors, newline="\r\n")
        return real_open(self, mode, buffering=buffering, encoding=encoding, errors=errors, newline=newline)

    monkeypatch.setattr(Path, "write_text", spy_write_text)
    monkeypatch.setattr(Path, "open", spy_open)

    export_manual_handoff(gmx_info, gmx_out, target_ns=100.0)
    export_manual_handoff(omm_info, omm_out, target_ns=100.0)

    assert recorded_newlines.get("extend_manual.sh") == "\n"
    assert recorded_newlines.get("extend_manual.py") == "\n"
    assert recorded_newlines.get("EXTEND_README.md") == "\n"
    assert recorded_newlines.get(f"{CONTINUATION_FILENAME}.tmp") == "\n"

    for exported_file in (
        gmx_out / "extend_manual.sh",
        gmx_out / "EXTEND_README.md",
        gmx_out / CONTINUATION_FILENAME,
        omm_out / "extend_manual.py",
        omm_out / "EXTEND_README.md",
        omm_out / CONTINUATION_FILENAME,
    ):
        raw = exported_file.read_bytes()
        assert b"\n" in raw, f"{exported_file.name} unexpectedly empty"
        assert b"\r\n" not in raw, f"{exported_file.name} contains CRLF line endings"
        assert b"\r" not in raw, f"{exported_file.name} contains CR bytes"
