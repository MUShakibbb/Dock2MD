"""
test_md_extend_real.py

DD-512: real end-to-end tests for `dock2md md extend` on BOTH real OpenMM
and real GROMACS engines (zero mocking of simulation or analysis).

Tests:
1. Real OpenMM: `run_md_workflow` -> auto-written `sim/CONTINUATION.json` ->
   Leg 1 (`+0.00004` via binary `.chk`) -> Leg 2 (`.chk` deleted, `--to 0.00012`
   via portable `.state.xml` fallback) -> exact DCD frame count, strictly
   increasing `production.state.csv` steps, updated `analysis/rmsd.csv`,
   `run_manifest.json`, `PROVENANCE.md`, AND running the standalone
   `--export-handoff` `extend_manual.py` script in a real subprocess!
2. Real GROMACS: `run_md_workflow` -> auto-written `sim/CONTINUATION.json` ->
   Leg 1 (`+0.0002` via real `gmx convert-tpr -until` + `gmx mdrun -cpi`) ->
   Leg 2 (`--to 0.0006`) -> verifies `sim/production.mdp` and
   `md.ledger.run_provenance.json` stay byte-identical,
   `validation.protocol_identity.verify_protocol_identity` stays VERIFIED,
   stale `.xtc_offsets.npz` cache is cleaned, MDAnalysis reads the full
   appended `.xtc`, `analysis/rmsd.csv` reflects the full extended frame count,
   and `md run --resume` is refused on the extended workspace.
"""

from __future__ import annotations

import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

from dock2md.exceptions import MDResumeError
from dock2md.execution_preferences import DevicePreference
from dock2md.md_extend import (
    CONTINUATION_FILENAME,
    EXTENSIONS_FILENAME,
    ExtendDurationSpec,
    extend_md_workspace,
)
from dock2md.md_run_orchestrator import run_md_workflow
from dock2md.md_workflow_config import MDWorkflowConfig

pytestmark = pytest.mark.slow

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"
_CLEAN_RECEPTOR = FIXTURES_DIR / "rdock" / "1YET_receptor.pdb"


def _sha256_bytes(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _csv_data_rows(path: Path) -> list[list[str]]:
    with path.open("r", encoding="utf-8", newline="") as fh:
        rows = [r for r in csv.reader(fh) if r and not r[0].lstrip().startswith("#")]
    return rows[1:] if rows else []


def _make_apo_config(
    *,
    engine: str,
    ws: Path,
    identifier: str,
    protocol: dict,
    analysis_capabilities: frozenset[str],
    resume: bool = False,
    gmx_bin: str | None = None,
    nt: int | None = None,
    openmm_checkpoint_interval_steps: int | None = None,
    openmm_state_report_interval_steps: int | None = None,
) -> MDWorkflowConfig:
    return MDWorkflowConfig(
        engine=engine,
        mode="apo",
        receptor_path=_CLEAN_RECEPTOR,
        identifier=identifier,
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
        protocol=protocol,
        solvation={"box_type": "cubic", "box_distance_nm": 0.6},
        analysis_capabilities=analysis_capabilities,
        workspace=ws,
        resume=resume,
        gmx_bin=gmx_bin,
        nt=nt,
        openmm_checkpoint_interval_steps=openmm_checkpoint_interval_steps,
        openmm_state_report_interval_steps=openmm_state_report_interval_steps,
    )


def test_real_openmm_md_run_then_extend_and_state_xml_fallback(tmp_path):
    if not _CLEAN_RECEPTOR.exists():
        pytest.skip(f"fixture receptor not found: {_CLEAN_RECEPTOR}")

    ws = tmp_path / "openmm_run"
    cfg = _make_apo_config(
        engine="openmm",
        ws=ws,
        identifier="1YET_APO",
        protocol={
            "version": "v1",
            "em_nsteps": 10,
            "timestep_fs": 2.0,
            "constraints": "h-bonds",
            "temperature_k": 300.0,
            "pressure_bar": 1.0,
            "nvt_length_ps": 0.02,
            "npt_length_ps": 0.02,
            "production_length_ns": 0.00004,  # 20 steps = 0.04 ps
            "trajectory_interval_ps": 0.004,  # every 2 steps -> 10 frames
            "seed": 42,
        },
        analysis_capabilities=frozenset({"rmsd", "radius_of_gyration"}),
        openmm_checkpoint_interval_steps=10,
        openmm_state_report_interval_steps=5,
    )

    run_md_workflow(cfg, device_preference=DevicePreference.CPU)

    # 1. `md run` automatically emitted sim/CONTINUATION.json
    cont_path = ws / "sim" / CONTINUATION_FILENAME
    assert cont_path.is_file()
    cont0 = json.loads(cont_path.read_text(encoding="utf-8"))
    assert cont0["engine"] == "openmm"
    assert cont0["current_steps"] == 20
    assert len(_csv_data_rows(ws / "analysis" / "rmsd.csv")) == 10

    # 2. Leg 1: +0.00004 ns (20 -> 40 steps = 20 frames) via binary production.chk
    leg1 = extend_md_workspace(
        ws,
        ExtendDurationSpec(mode="by", value_ns=0.00004),
        device_preference=DevicePreference.CPU,
    )
    assert len(leg1) == 1
    assert leg1[0].continuation_mode == "openmm_chk"
    assert leg1[0].from_steps == 20
    assert leg1[0].to_steps == 40
    assert leg1[0].analyzed is True
    assert (ws / "sim" / "checkpoints" / "production_ext_01_base.chk").is_file()
    assert len(_csv_data_rows(ws / "analysis" / "rmsd.csv")) == 20

    # 3. Leg 2: remove binary `.chk` to force portable `.state.xml` fallback (--to 0.00012 ns -> 60 steps = 30 frames)
    (ws / "sim" / "production.chk").unlink()
    leg2 = extend_md_workspace(
        ws,
        ExtendDurationSpec(mode="to", value_ns=0.00012),
        device_preference=DevicePreference.CPU,
    )
    assert len(leg2) == 1
    assert leg2[0].continuation_mode == "openmm_state_xml"
    assert leg2[0].from_steps == 40
    assert leg2[0].to_steps == 60
    assert leg2[0].analyzed is True

    import MDAnalysis as mda
    u = mda.Universe(str(ws / "prep" / "system.pdb"), str(ws / "sim" / "production.dcd"))
    assert u.trajectory.n_frames == 30
    assert len(_csv_data_rows(ws / "analysis" / "rmsd.csv")) == 30

    # Verify strictly increasing steps in production.state.csv up to step 60
    csv_steps = [
        int(line.split(",")[0].strip().strip('"'))
        for line in (ws / "sim" / "production.state.csv").read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    assert csv_steps == sorted(set(csv_steps))
    assert csv_steps[-1] == 60

    # Verify manifest and PROVENANCE.md
    manifest = json.loads((ws / "run_manifest.json").read_text(encoding="utf-8"))
    assert len(manifest["md_stage"]["extensions"]) == 2
    assert [l["continuation_mode"] for l in manifest["md_stage"]["extensions"]] == ["openmm_chk", "openmm_state_xml"]
    assert "### Extended run" in (ws / "PROVENANCE.md").read_text(encoding="utf-8")

    # 4. Export standalone manual handoff bundle and actually execute it!
    handoff_dir = tmp_path / "openmm_handoff"
    extend_md_workspace(
        ws,
        ExtendDurationSpec(mode="by", value_ns=0.00002),
        export_handoff_dir=handoff_dir,
    )
    res = subprocess.run(
        [sys.executable, str(handoff_dir / "extend_manual.py"), "--by-ns", "0.00002", "--platform", "CPU"],
        cwd=handoff_dir, capture_output=True, text=True, check=False,
    )
    assert res.returncode == 0, f"extend_manual.py failed:\n{res.stdout}\n{res.stderr}"
    assert (handoff_dir / "production_ext.dcd").is_file()
    assert (handoff_dir / "production_ext.state.xml").is_file()


def test_real_gromacs_md_run_then_extend_and_protocol_identity(tmp_path, real_gmx_bin):
    if real_gmx_bin is None:
        pytest.skip("real gmx binary not available")
    if not _CLEAN_RECEPTOR.exists():
        pytest.skip(f"fixture receptor not found: {_CLEAN_RECEPTOR}")

    ws = tmp_path / "gmx_run"
    cfg = _make_apo_config(
        engine="gromacs",
        ws=ws,
        identifier="1YET_GMX",
        gmx_bin=str(real_gmx_bin),
        nt=8,
        protocol={
            "version": "v1",
            "em_nsteps": 3000,
            "timestep_fs": 2.0,
            "constraints": "h-bonds",
            "temperature_k": 300.0,
            "pressure_bar": 1.0,
            "nvt_length_ps": 0.1,
            "npt_length_ps": 0.1,
            "production_length_ns": 0.0002,  # 100 steps = 0.2 ps
            "trajectory_interval_ps": 0.02,  # every 10 steps -> 11 frames (0..0.2 ps)
            "seed": 42,
        },
        analysis_capabilities=frozenset({"rmsd", "radius_of_gyration", "thermodynamics"}),
    )

    run_md_workflow(cfg, device_preference=DevicePreference.CPU)

    # 1. Verify CONTINUATION.json & capture frozen-file digests + protocol identity before extending
    from validation.protocol_identity import verify_protocol_identity

    assert (ws / "sim" / CONTINUATION_FILENAME).is_file()
    mdp_sha = _sha256_bytes(ws / "sim" / "production.mdp")
    prov_sha = _sha256_bytes(ws / "md.ledger.run_provenance.json")
    before_identity = verify_protocol_identity(ws)
    assert before_identity.reproducible
    assert len(_csv_data_rows(ws / "analysis" / "rmsd.csv")) == 11

    # Plant a stale MDAnalysis XTC offset cache to prove extend clears it
    stale_offsets = ws / "sim" / ".production.xtc_offsets.npz"
    stale_offsets.write_bytes(b"CORRUPT_STALE_OFFSET_CACHE")

    # 2. Leg 1: +0.0002 ns (100 -> 200 steps = 0.4 ps -> 21 frames)
    leg1 = extend_md_workspace(
        ws,
        ExtendDurationSpec(mode="by", value_ns=0.0002),
        device_preference=DevicePreference.CPU,
        nt=8,
        gmx_bin=str(real_gmx_bin),
    )
    assert len(leg1) == 1
    assert leg1[0].continuation_mode == "gmx_cpi_append"
    assert leg1[0].from_steps == 100
    assert leg1[0].to_steps == 200
    assert leg1[0].analyzed is True
    assert (ws / "sim" / "production.tpr.ext0").is_file()
    assert (ws / "sim" / "checkpoints" / "production_ext_01_base.cpt").is_file()
    assert not stale_offsets.exists()

    # Frozen protocol artifacts MUST be byte-for-byte unchanged
    assert _sha256_bytes(ws / "sim" / "production.mdp") == mdp_sha
    assert _sha256_bytes(ws / "md.ledger.run_provenance.json") == prov_sha

    # Verify protocol_identity stays identical (zero drift) on the extended workspace!
    after_identity = verify_protocol_identity(ws)
    assert after_identity == before_identity, f"protocol_identity drifted: {after_identity}"
    assert after_identity.reproducible
    assert all(stage.matches for stage in after_identity.stages)

    import MDAnalysis as mda
    u1 = mda.Universe(str(ws / "sim" / "production.gro"), str(ws / "sim" / "production.xtc"))
    assert u1.trajectory.n_frames == 21
    assert len(_csv_data_rows(ws / "analysis" / "rmsd.csv")) == 21

    # 3. Leg 2: --to 0.0006 ns (200 -> 300 steps = 0.6 ps -> 31 frames)
    leg2 = extend_md_workspace(
        ws,
        ExtendDurationSpec(mode="to", value_ns=0.0006),
        device_preference=DevicePreference.CPU,
        nt=8,
        gmx_bin=str(real_gmx_bin),
    )
    assert leg2[0].ext_stage == "production_ext_02"
    assert leg2[0].to_steps == 300

    u2 = mda.Universe(str(ws / "sim" / "production.gro"), str(ws / "sim" / "production.xtc"))
    assert u2.trajectory.n_frames == 31
    assert len(_csv_data_rows(ws / "analysis" / "rmsd.csv")) == 31

    # Verify `md run --resume` is refused on this extended workspace
    resumed_cfg = _make_apo_config(
        engine="gromacs",
        ws=ws,
        identifier="1YET_GMX",
        gmx_bin=str(real_gmx_bin),
        nt=8,
        protocol=cfg.protocol,
        analysis_capabilities=cfg.analysis_capabilities,
        resume=True,
    )
    with pytest.raises(MDResumeError):
        run_md_workflow(resumed_cfg, device_preference=DevicePreference.CPU)

    # Verify manifest and PROVENANCE.md reflect both legs and updated equilibration evidence,
    # while keeping original effective_mdp faithfully untouched.
    manifest = json.loads((ws / "run_manifest.json").read_text(encoding="utf-8"))
    assert len(manifest["md_stage"]["extensions"]) == 2
    assert manifest["md_stage"]["extensions"][-1]["to_steps"] == 300
    assert manifest["md_stage"]["extensions"][-1]["analysis_current"] is True
    assert manifest["md_stage"]["effective_mdp"]["production"]["nsteps"] == "100"
    assert "production" in (manifest["md_stage"].get("equilibration_evidence") or {})
    assert "### Extended run" in (ws / "PROVENANCE.md").read_text(encoding="utf-8")
