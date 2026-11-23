"""
test_simulation_engine_resume_real.py

DD-069: real, end-to-end validation of `SimulationEngine.run_all_stages`'s
new `resume_from` parameter -- nothing mocked. Simulates a real
interruption (deliberately calling `run_all_stages` for only two
stages' worth of real ledger rows, by constructing a `ResumePoint`
after a real EM+NVT-only prefix run) and confirms a second, real call
with that `ResumePoint` skips EM/NVT and completes NPT/production,
mirroring DD-058E's own crash-and-resume proof methodology for docking.
"""

from __future__ import annotations

import os
import signal
import threading
import time
from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

import csv

from dock2md.acpype_backend import ACPYPEBackend
from dock2md.exceptions import SimulationError
from dock2md.execution_policy import ExecutionPolicy
from dock2md.md_ledger import MDLedgerWriter
from dock2md.md_resume import build_resume_point
from dock2md.preparation_engine import PreparationEngine
from dock2md.simulation_engine import SimulationEngine

# DD-086: every test here runs a real em/nvt/npt/production pipeline
# (plus a real interrupted/resumed continuation) -- real wall time,
# excluded from the fast, every-push CI job.
pytestmark = pytest.mark.slow

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"
_SHORT_PROTOCOL = {
    "temperature_k": 300.0, "pressure_bar": 1.0, "timestep_fs": 2.0,
    "constraints": "h-bonds", "tcoupl": "v-rescale", "pcoupl": "c-rescale",
    "pcoupltype": "isotropic", "production_length_ns": 0.0002,
    "nvt_length_ps": 0.1, "npt_length_ps": 0.1, "em_nsteps": 3000,
}


def test_resume_from_real_ledger_skips_completed_stages(
    tmp_path, real_docked_complex_pdb, real_gmx_bin, real_receptor_pdb, real_acpype_bin,
):
    if real_gmx_bin is None:
        pytest.skip("real gmx binary not available")
    if real_receptor_pdb is None:
        pytest.skip("real receptor PDB not available")
    if real_docked_complex_pdb is None:
        pytest.skip("real docked complex PDB not available")
    if real_acpype_bin is None:
        pytest.skip("real acpype binary not available")

    template = next(iter(Chem.SDMolSupplier(
        str(FIXTURES_DIR / "cid3152" / "cid3152_ligand.sdf"), removeHs=False,
    )))
    het_lines = [line for line in open(real_docked_complex_pdb) if line.startswith("HETATM")]
    raw_mol = Chem.MolFromPDBBlock("".join(het_lines), sanitize=False, removeHs=False)
    docked_mol = AllChem.AssignBondOrdersFromTemplate(template, raw_mol)
    Chem.SanitizeMol(docked_mol)

    backend = ACPYPEBackend(acpype_bin=str(real_acpype_bin), timeout=300.0)
    native = backend.parameterize(docked_mol, tmp_path / "param")
    ligand_topology = backend.to_gromacs_topology(native)

    prep_engine = PreparationEngine(gmx_bin=str(real_gmx_bin), timeout=300.0)
    prepared = prep_engine.prepare(real_receptor_pdb, ligand_topology, docked_mol, tmp_path / "prep")

    plan = ExecutionPolicy().build_gromacs_plan(prepared, _SHORT_PROTOCOL)

    ledger_path = tmp_path / "md.ledger.csv"
    sim_dir = tmp_path / "sim"

    # A real, complete run first -- writes a real, complete 4-row ledger.
    sim_engine = SimulationEngine(gmx_bin=str(real_gmx_bin), timeout=300.0, nt_override=8)
    with MDLedgerWriter(ledger_path) as ledger:
        first_run = sim_engine.run_all_stages(
            prepared, plan, sim_dir, compound_id="CID3152", ledger=ledger,
        )
    assert first_run.stage_status == {
        "em": "completed", "nvt": "completed", "npt": "completed", "production": "completed",
    }

    # Real resume point built from the SAME real ledger the first run wrote.
    resume_point = build_resume_point(ledger_path, "CID3152")
    assert resume_point.completed_stages == {"em", "nvt", "npt", "production"}

    # A second, real call with resume_from must skip every stage (all
    # four already completed) and return a SimulationRun whose
    # authoritative_state is exactly the resumed one -- no new grompp/
    # mdrun subprocess should run at all.
    second_run = sim_engine.run_all_stages(
        prepared, plan, sim_dir, compound_id="CID3152", resume_from=resume_point,
    )
    assert second_run.stage_status == {
        "em": "completed", "nvt": "completed", "npt": "completed", "production": "completed",
    }
    assert second_run.commands_executed == []
    assert second_run.authoritative_state.coordinate_path == resume_point.authoritative_state.coordinate_path


def test_resume_from_partial_ledger_continues_from_nvt(
    tmp_path, real_docked_complex_pdb, real_gmx_bin, real_receptor_pdb, real_acpype_bin,
):
    """
    The real, load-bearing case: a ledger that only recorded EM+NVT
    (a genuine mid-run interruption) must make `run_all_stages` skip
    ONLY those two stages and run real NPT/production from the resumed
    NVT state.
    """

    if real_gmx_bin is None:
        pytest.skip("real gmx binary not available")
    if real_receptor_pdb is None:
        pytest.skip("real receptor PDB not available")
    if real_docked_complex_pdb is None:
        pytest.skip("real docked complex PDB not available")
    if real_acpype_bin is None:
        pytest.skip("real acpype binary not available")

    template = next(iter(Chem.SDMolSupplier(
        str(FIXTURES_DIR / "cid3152" / "cid3152_ligand.sdf"), removeHs=False,
    )))
    het_lines = [line for line in open(real_docked_complex_pdb) if line.startswith("HETATM")]
    raw_mol = Chem.MolFromPDBBlock("".join(het_lines), sanitize=False, removeHs=False)
    docked_mol = AllChem.AssignBondOrdersFromTemplate(template, raw_mol)
    Chem.SanitizeMol(docked_mol)

    backend = ACPYPEBackend(acpype_bin=str(real_acpype_bin), timeout=300.0)
    native = backend.parameterize(docked_mol, tmp_path / "param")
    ligand_topology = backend.to_gromacs_topology(native)

    prep_engine = PreparationEngine(gmx_bin=str(real_gmx_bin), timeout=300.0)
    prepared = prep_engine.prepare(real_receptor_pdb, ligand_topology, docked_mol, tmp_path / "prep")

    plan = ExecutionPolicy().build_gromacs_plan(prepared, _SHORT_PROTOCOL)

    sim_dir = tmp_path / "sim"
    ledger_path = tmp_path / "md.ledger.csv"

    # Real full run first, to produce real em.gro/nvt.gro/nvt.cpt files
    # in `sim_dir` -- a resume point must point at files that actually
    # exist and are readable by a real `gmx grompp`, not fabricated
    # paths.
    sim_engine = SimulationEngine(gmx_bin=str(real_gmx_bin), timeout=300.0, nt_override=8)
    with MDLedgerWriter(ledger_path) as ledger:
        full_run = sim_engine.run_all_stages(
            prepared, plan, sim_dir, compound_id="CID3152", ledger=ledger,
        )
    assert full_run.stage_status["em"] == "completed"
    assert full_run.stage_status["nvt"] == "completed"

    # Real, deliberate truncation: keep only the em/nvt ledger rows --
    # exactly what a real interruption after NVT would have left
    # behind (npt/production never got the chance to write theirs).
    import csv
    with ledger_path.open("r", newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    truncated_rows = [r for r in rows if r["stage"] in ("em", "nvt")]
    with ledger_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(truncated_rows)

    resume_point = build_resume_point(ledger_path, "CID3152")
    assert resume_point.completed_stages == frozenset({"em", "nvt"})

    # A second, real call, in the SAME workspace (matching real usage
    # -- a resumed run continues where the interrupted one left its
    # files) -- resume_from must make it skip em/nvt entirely and run
    # only real npt+production.
    resumed_run = sim_engine.run_all_stages(
        prepared, plan, sim_dir, compound_id="CID3152", resume_from=resume_point,
    )
    assert resumed_run.stage_status == {
        "em": "completed", "nvt": "completed", "npt": "completed", "production": "completed",
    }
    # Only npt+production actually ran real subprocesses this time (grompp+mdrun each).
    stages_with_commands = {record.stage for record in resumed_run.commands_executed}
    assert stages_with_commands == {"npt", "production"}
    assert len(resumed_run.commands_executed) == 4  # grompp+mdrun x 2 stages


def test_interrupted_production_resumes_via_real_mdrun_cpi_continuation(
    tmp_path, real_docked_complex_pdb, real_gmx_bin, real_receptor_pdb, real_acpype_bin,
):
    """
    DD-076: the real, load-bearing case for true checkpoint
    continuation. `production`'s own real `.tpr`/`.cpt` (written by a
    real, completed `mdrun`) already exist in the workspace -- exactly
    what a SIGKILL mid-`production` would leave behind on disk, even
    though this test doesn't literally send a signal. The ledger is
    truncated to replace `production`'s real "completed" row with only
    a "running" row (exactly what `_run_stage` writes BEFORE `mdrun`
    starts, and exactly what an external kill leaves as that stage's
    LAST row). A second, real `run_all_stages` call with the resulting
    `ResumePoint` must resolve `production` via a real `mdrun -cpi`
    continuation against the SAME `.tpr` -- never re-invoking `grompp`
    for that stage.
    """

    if real_gmx_bin is None:
        pytest.skip("real gmx binary not available")
    if real_receptor_pdb is None:
        pytest.skip("real receptor PDB not available")
    if real_docked_complex_pdb is None:
        pytest.skip("real docked complex PDB not available")
    if real_acpype_bin is None:
        pytest.skip("real acpype binary not available")

    template = next(iter(Chem.SDMolSupplier(
        str(FIXTURES_DIR / "cid3152" / "cid3152_ligand.sdf"), removeHs=False,
    )))
    het_lines = [line for line in open(real_docked_complex_pdb) if line.startswith("HETATM")]
    raw_mol = Chem.MolFromPDBBlock("".join(het_lines), sanitize=False, removeHs=False)
    docked_mol = AllChem.AssignBondOrdersFromTemplate(template, raw_mol)
    Chem.SanitizeMol(docked_mol)

    backend = ACPYPEBackend(acpype_bin=str(real_acpype_bin), timeout=300.0)
    native = backend.parameterize(docked_mol, tmp_path / "param")
    ligand_topology = backend.to_gromacs_topology(native)

    prep_engine = PreparationEngine(gmx_bin=str(real_gmx_bin), timeout=300.0)
    prepared = prep_engine.prepare(real_receptor_pdb, ligand_topology, docked_mol, tmp_path / "prep")

    plan = ExecutionPolicy().build_gromacs_plan(prepared, _SHORT_PROTOCOL)

    sim_dir = tmp_path / "sim"
    ledger_path = tmp_path / "md.ledger.csv"

    # Real, complete run first -- this leaves real production.tpr/
    # production.cpt files in sim_dir, exactly what a genuine
    # interruption would have left on disk.
    sim_engine = SimulationEngine(gmx_bin=str(real_gmx_bin), timeout=300.0, nt_override=8)
    with MDLedgerWriter(ledger_path) as ledger:
        full_run = sim_engine.run_all_stages(
            prepared, plan, sim_dir, compound_id="CID3152", ledger=ledger,
        )
    assert full_run.stage_status["production"] == "completed"
    assert (sim_dir / "production.tpr").exists()
    assert (sim_dir / "production.cpt").exists()

    # Real, deliberate ledger surgery: replace production's own real
    # "completed" row with only a "running" row -- the one thing an
    # external kill mid-mdrun would have actually left behind.
    with ledger_path.open("r", newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    kept_rows = [r for r in rows if r["stage"] != "production"]
    kept_rows.append({
        "compound_id": "CID3152", "stage": "production", "status": "running",
        "coordinate_path": "", "checkpoint_path": "",
        "wall_seconds": "0.0", "exit_code": "-1", "timestamp_utc": "interrupted",
    })
    with ledger_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(kept_rows)

    resume_point = build_resume_point(ledger_path, "CID3152")
    assert resume_point.completed_stages == frozenset({"em", "nvt", "npt"})
    assert resume_point.interrupted_stage == "production"

    resumed_run = sim_engine.run_all_stages(
        prepared, plan, sim_dir, compound_id="CID3152", resume_from=resume_point,
    )
    assert resumed_run.stage_status["production"] == "completed"
    assert "production" in resumed_run.continued_stages

    # Real proof that continuation, not a restart, resolved production:
    # exactly one real subprocess ran for it (`mdrun -cpi`), never a
    # `grompp` call.
    production_commands = [r for r in resumed_run.commands_executed if r.stage == "production"]
    assert len(production_commands) == 1
    assert production_commands[0].label == "mdrun -cpi (continuation)"
    assert production_commands[0].exit_code == 0
    assert "grompp" not in production_commands[0].command


def test_sigterm_during_real_production_is_forwarded_and_resume_continues_with_mdrun_cpi(
    tmp_path, real_docked_complex_pdb, real_gmx_bin, real_receptor_pdb, real_acpype_bin,
):
    """
    DD-445: the real case. A SIGTERM reaches `dock2md` while a real `mdrun` is in `production`. It must be
    forwarded, `mdrun` must write its checkpoint and stop, the ledger must hold `failed` with exit code -15
    (DD-396 reads that as an interruption), and `--resume`'s path must then run `mdrun -cpi` with no `grompp`.
    """

    if real_gmx_bin is None:
        pytest.skip("real gmx binary not available")
    if real_receptor_pdb is None:
        pytest.skip("real receptor PDB not available")
    if real_docked_complex_pdb is None:
        pytest.skip("real docked complex PDB not available")
    if real_acpype_bin is None:
        pytest.skip("real acpype binary not available")

    template = next(iter(Chem.SDMolSupplier(
        str(FIXTURES_DIR / "cid3152" / "cid3152_ligand.sdf"), removeHs=False,
    )))
    het_lines = [line for line in open(real_docked_complex_pdb) if line.startswith("HETATM")]
    raw_mol = Chem.MolFromPDBBlock("".join(het_lines), sanitize=False, removeHs=False)
    docked_mol = AllChem.AssignBondOrdersFromTemplate(template, raw_mol)
    Chem.SanitizeMol(docked_mol)

    backend = ACPYPEBackend(acpype_bin=str(real_acpype_bin), timeout=300.0)
    native = backend.parameterize(docked_mol, tmp_path / "param")
    ligand_topology = backend.to_gromacs_topology(native)
    prep_engine = PreparationEngine(gmx_bin=str(real_gmx_bin), timeout=300.0)
    prepared = prep_engine.prepare(real_receptor_pdb, ligand_topology, docked_mol, tmp_path / "prep")

    # Long enough that the production is still running when the signal arrives.
    plan = ExecutionPolicy().build_gromacs_plan(prepared, dict(_SHORT_PROTOCOL, production_length_ns=0.02))
    sim_dir = tmp_path / "sim"
    ledger_path = tmp_path / "md.ledger.csv"
    # 0.02 ns takes several minutes on a CPU; the timeout must cover a continuation that redoes most of it.
    engine = SimulationEngine(gmx_bin=str(real_gmx_bin), timeout=1800.0, nt_override=8)

    def send_sigterm_once_production_is_stepping():
        log = sim_dir / "production.log"
        deadline = time.monotonic() + 300
        while time.monotonic() < deadline:
            if log.exists() and "Step           Time" in log.read_text(errors="replace"):
                break
            time.sleep(0.2)
        time.sleep(45.0)   # well inside the run, so the continuation has something to continue from
        os.kill(os.getpid(), signal.SIGTERM)

    sender = threading.Thread(target=send_sigterm_once_production_is_stepping)
    sender.start()
    before = signal.getsignal(signal.SIGTERM)
    with MDLedgerWriter(ledger_path) as ledger:
        with pytest.raises(SimulationError, match="interrupted by signal 15"):
            engine.run_all_stages(prepared, plan, sim_dir, compound_id="CID3152", ledger=ledger)
    sender.join()
    assert signal.getsignal(signal.SIGTERM) is before

    assert (sim_dir / "production.cpt").exists()                       # mdrun wrote it on the forwarded signal
    assert "Received the TERM signal" in (sim_dir / "production.log").read_text(errors="replace")
    with ledger_path.open("r", newline="", encoding="utf-8") as handle:
        last = [r for r in csv.DictReader(handle) if r["stage"] == "production"][-1]
    assert (last["status"], last["exit_code"]) == ("failed", "-15")

    resume_point = build_resume_point(ledger_path, "CID3152")
    assert resume_point.completed_stages == frozenset({"em", "nvt", "npt"})
    assert resume_point.interrupted_stage == "production"

    resumed = engine.run_all_stages(
        prepared, plan, sim_dir, compound_id="CID3152", resume_from=resume_point,
    )
    assert resumed.stage_status["production"] == "completed"
    assert "production" in resumed.continued_stages
    production_commands = [r for r in resumed.commands_executed if r.stage == "production"]
    assert len(production_commands) == 1
    assert production_commands[0].label == "mdrun -cpi (continuation)"
    assert production_commands[0].exit_code == 0
    assert "grompp" not in production_commands[0].command
