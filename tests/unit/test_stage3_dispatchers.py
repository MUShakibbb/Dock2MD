"""
tests/unit/test_stage3_dispatchers.py
=====================================
Comprehensive unit and integration test suite for Validation G Stage 3 external tool
dispatchers, execution engine, failure taxonomy, and Gate 6 safety lock.

Governed by docs/BENCHMARK_DESIGN.md §13 (PR #147).

Test Matrix:
------------
1. BaseToolDispatcher:
   - Executable discovery, explicit override, PATH lookup, fallback paths, missing executable error.
   - Subprocess invocation: success, non-zero return code, timeout, missing executable, missing/empty output artifacts.
2. VinaDispatcher:
   - Executable discovery, version probe, CLI command generation.
   - Vina output parsing: multi-pose PDBQT, single-pose PDBQT, empty output handling.
3. OpenBabelDispatcher:
   - CLI command generation, version probe, coordinate perception and RDKit SDF parsing.
   - Malformed/empty SDF handling.
4. MeekoDispatcher:
   - Ligand prep command generation, receptor prep command generation (-a / --allow_bad_res).
   - Macrocyclic atom dropping detection (TOOL_LIMIT).
5. AcpypeDispatcher:
   - CLI command generation, version probe.
   - Tier 1 (T1) parameterization feasibility audit:
     - Amber prmtop/inpcrd and GROMACS itp/gro artifact presence.
     - tleap error detection from leap.log.
     - SQM SCF quantum convergence verification.
     - NATOM consistency between prmtop and gro.
     - Formal vs partial charge balance within 1e-4 e.
6. GromacsDispatcher:
   - CLI command generation for grompp and mdrun (-nt 8).
   - Tier 3 (T3) physical energy minimization gate:
     - em.gro NaN coordinate detection.
     - Fmax threshold parsing (< 1000.0 kJ/(mol*nm)).
7. Gate 6 Execution Safety Lock (enforce_stage3_execution_lock):
   - Multi-key lock refusal when authorized_flag is False.
   - Multi-key lock refusal when env var DOCK2MD_GATE6_LIVE_EXECUTION_AUTHORIZED != 1.
   - Successful unlock only when BOTH flag and env var are set.
   - Pass-through for mock_mode=True and non-prospective manifests.
8. Stage3ExecutionEngine:
   - 3-arm orchestration across synthetic fixtures.
   - Coordinate identity invariant verification.
   - Provenance JSON recording.
"""

from __future__ import annotations

import os
from pathlib import Path
import subprocess
import sys
from typing import Any
from unittest.mock import MagicMock, patch

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

from validation.stage3_dispatchers import (
    EXPECTED_PROSPECTIVE_MANIFEST_SHA256,
    AcpypeDispatcher,
    BaseToolDispatcher,
    GromacsDispatcher,
    MeekoDispatcher,
    OpenBabelDispatcher,
    Stage3ExecutionEngine,
    Stage3ExecutionLockError,
    Stage3FailureTaxonomy,
    ToolExecutionRecord,
    VinaDispatcher,
    choose_receptor_default_altloc,
    compute_file_sha256,
    enforce_stage3_execution_lock,
)
from dock2md.exceptions import CoordinateTransferError
from validation.stage3_execution_harness import SystemTriadResult


# ==============================================================================
# 1. BaseToolDispatcher Tests
# ==============================================================================

def test_base_tool_dispatcher_resolve_success():
    """Verifies binary resolution via standard PATH lookup."""
    dispatcher = BaseToolDispatcher()
    python_bin = dispatcher.resolve("python" if sys.platform == "win32" else "python3")
    assert Path(python_bin).exists()
    assert os.access(python_bin, os.X_OK)


def test_base_tool_dispatcher_resolve_override(tmp_path):
    """Verifies resolution with an explicit executable override."""
    fake_bin = tmp_path / ("custom_tool.cmd" if sys.platform == "win32" else "custom_tool")
    fake_bin.write_text("@echo off\r\necho ok\r\n" if sys.platform == "win32" else "#!/bin/sh\necho ok\n", encoding="utf-8")
    if sys.platform != "win32":
        fake_bin.chmod(0o755)

    dispatcher = BaseToolDispatcher(executable_override=str(fake_bin))
    resolved = dispatcher.resolve("non_existent_tool")
    assert resolved == str(fake_bin.resolve())


def test_base_tool_dispatcher_resolve_override_missing():
    """Verifies that a non-existent explicit override raises FileNotFoundError."""
    dispatcher = BaseToolDispatcher(executable_override="/nonexistent/path/tool")
    with pytest.raises(FileNotFoundError, match="Configured override"):
        dispatcher.resolve("some_tool")


def test_base_tool_dispatcher_resolve_missing():
    """Verifies that a missing tool on PATH and fallbacks raises FileNotFoundError."""
    dispatcher = BaseToolDispatcher()
    with pytest.raises(FileNotFoundError, match="Required external executable"):
        dispatcher.resolve("completely_unknown_tool_xyz_123")


def test_base_tool_dispatcher_resolve_fallback(tmp_path):
    """Verifies that fallback paths are checked when tool is not on PATH."""
    fb_bin = tmp_path / ("fallback_tool.cmd" if sys.platform == "win32" else "fallback_tool")
    fb_bin.write_text("@echo off\r\necho fb\r\n" if sys.platform == "win32" else "#!/bin/sh\necho fb\n", encoding="utf-8")
    if sys.platform != "win32":
        fb_bin.chmod(0o755)

    dispatcher = BaseToolDispatcher()
    resolved = dispatcher.resolve("tool_not_on_path", fallback_paths=[str(fb_bin)])
    assert resolved == str(fb_bin.resolve())


def test_base_tool_dispatcher_subprocess_success(tmp_path):
    """Verifies successful subprocess execution and artifact tracking."""
    out_file = tmp_path / "out.txt"

    def mock_runner(cmd, cwd, timeout):
        out_file.write_text("hello world")
        return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="done", stderr="")

    dispatcher = BaseToolDispatcher(runner_fn=mock_runner)
    record = dispatcher._execute_subprocess(
        cmd=["echo", "test"],
        cwd=tmp_path,
        tool_name="MockTool",
        tool_version="1.0",
        expected_artifacts=[out_file],
    )

    assert record.success is True
    assert record.returncode == 0
    assert record.stdout == "done"
    assert "out.txt" in record.artifacts
    assert record.error_type is None


def test_base_tool_dispatcher_subprocess_nonzero_exit(tmp_path):
    """Verifies that non-zero exit codes are trapped and classified as NON_ZERO_EXIT."""
    def mock_runner(cmd, cwd, timeout):
        return subprocess.CompletedProcess(args=cmd, returncode=2, stdout="", stderr="Error occurred")

    dispatcher = BaseToolDispatcher(runner_fn=mock_runner)
    record = dispatcher._execute_subprocess(
        cmd=["fail_cmd"],
        cwd=tmp_path,
        tool_name="FailingTool",
    )

    assert record.success is False
    assert record.returncode == 2
    assert record.error_type == "NON_ZERO_EXIT"
    assert "status 2" in record.error_message


def test_base_tool_dispatcher_subprocess_timeout(tmp_path):
    """Verifies timeout handling."""
    def mock_runner(cmd, cwd, timeout):
        raise subprocess.TimeoutExpired(cmd=cmd, timeout=timeout, output="partial", stderr="timeout")

    dispatcher = BaseToolDispatcher(runner_fn=mock_runner, timeout=5.0)
    record = dispatcher._execute_subprocess(
        cmd=["sleep", "10"],
        cwd=tmp_path,
        tool_name="SleepTool",
    )

    assert record.success is False
    assert record.error_type == "TIMEOUT"
    assert "timed out after 5.0s" in record.error_message


def test_base_tool_dispatcher_subprocess_missing_artifact(tmp_path):
    """Verifies detection of missing expected artifacts when exit is 0."""
    missing_file = tmp_path / "missing.txt"

    def mock_runner(cmd, cwd, timeout):
        return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")

    dispatcher = BaseToolDispatcher(runner_fn=mock_runner)
    record = dispatcher._execute_subprocess(
        cmd=["generate"],
        cwd=tmp_path,
        tool_name="Producer",
        expected_artifacts=[missing_file],
    )

    assert record.success is False
    assert record.error_type == "MALFORMED_OUTPUT"
    assert "missing.txt (missing)" in record.error_message


def test_base_tool_dispatcher_subprocess_empty_artifact(tmp_path):
    """Verifies detection of empty (0-byte) expected artifacts when exit is 0."""
    empty_file = tmp_path / "empty.txt"
    empty_file.write_text("")  # 0 bytes

    def mock_runner(cmd, cwd, timeout):
        return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")

    dispatcher = BaseToolDispatcher(runner_fn=mock_runner)
    record = dispatcher._execute_subprocess(
        cmd=["generate"],
        cwd=tmp_path,
        tool_name="Producer",
        expected_artifacts=[empty_file],
    )

    assert record.success is False
    assert record.error_type == "MALFORMED_OUTPUT"
    assert "empty.txt (empty, 0 bytes)" in record.error_message


# ==============================================================================
# 2. VinaDispatcher Tests
# ==============================================================================

@pytest.fixture()
def mock_docking_tool_discovery(monkeypatch):
    """Keep synthetic dispatcher tests independent of installed binaries.

    Binary resolution is covered separately by the BaseToolDispatcher tests.
    These tests exercise command construction and mocked output auditing.
    """
    monkeypatch.setattr(VinaDispatcher, "discover", lambda self: "/mock/bin/vina")
    monkeypatch.setattr(VinaDispatcher, "probe_version", lambda self: "1.2.7")
    monkeypatch.setattr(MeekoDispatcher, "discover_ligand_tool", lambda self: "/mock/bin/mk_prepare_ligand.py")
    monkeypatch.setattr(MeekoDispatcher, "discover_receptor_tool", lambda self: "/mock/bin/mk_prepare_receptor.py")
    monkeypatch.setattr(AcpypeDispatcher, "discover", lambda self: "/mock/bin/acpype")
    monkeypatch.setattr(AcpypeDispatcher, "probe_version", lambda self: "2023.10.27")
    monkeypatch.setattr(GromacsDispatcher, "discover", lambda self: "/mock/bin/gmx")
    monkeypatch.setattr(GromacsDispatcher, "probe_version", lambda self: "2024.4")


@pytest.mark.usefixtures("mock_docking_tool_discovery")
def test_vina_dispatcher_command_construction(tmp_path):
    """Verifies that construct_command builds the exact invariant Vina arguments."""
    rec_pdbqt = tmp_path / "rec.pdbqt"
    lig_pdbqt = tmp_path / "lig.pdbqt"
    out_pdbqt = tmp_path / "out.pdbqt"

    dispatcher = VinaDispatcher()
    cmd = dispatcher.construct_command(
        receptor_pdbqt=rec_pdbqt,
        ligand_pdbqt=lig_pdbqt,
        output_pdbqt=out_pdbqt,
        center=(10.0, 20.0, 30.0),
        size=(15.0, 15.0, 15.0),
        exhaustiveness=8,
        num_modes=9,
        seed=20260916,
        cpu=8,
    )

    assert "vina" in cmd[0]
    assert "--receptor" in cmd and cmd[cmd.index("--receptor") + 1] == str(rec_pdbqt)
    assert "--ligand" in cmd and cmd[cmd.index("--ligand") + 1] == str(lig_pdbqt)
    assert "--center_x" in cmd and cmd[cmd.index("--center_x") + 1] == "10.0000"
    assert "--size_x" in cmd and cmd[cmd.index("--size_x") + 1] == "15.0000"
    assert "--exhaustiveness" in cmd and cmd[cmd.index("--exhaustiveness") + 1] == "8"
    assert "--num_modes" in cmd and cmd[cmd.index("--num_modes") + 1] == "9"
    assert "--seed" in cmd and cmd[cmd.index("--seed") + 1] == "20260916"
    assert "--cpu" in cmd and cmd[cmd.index("--cpu") + 1] == "8"
    assert "--out" in cmd and cmd[cmd.index("--out") + 1] == str(out_pdbqt)


def test_vina_dispatcher_parse_output_multi_model(tmp_path):
    """Verifies parsing of multi-model Vina docking PDBQT output."""
    vina_out = tmp_path / "docked.pdbqt"
    vina_out.write_text(
        "MODEL 1\n"
        "REMARK VINA RESULT:    -8.452      0.000      0.000\n"
        "ATOM      1  C   LIG     1      10.000  20.000  30.000  1.00  0.00     0.05 C\n"
        "ENDMDL\n"
        "MODEL 2\n"
        "REMARK VINA RESULT:    -7.810      1.520      2.100\n"
        "ATOM      1  C   LIG     1      10.500  20.500  30.500  1.00  0.00     0.05 C\n"
        "ENDMDL\n"
    )

    poses = VinaDispatcher.parse_vina_output(vina_out)
    assert len(poses) == 2
    assert poses[0]["pose"] == 1
    assert poses[0]["score"] == -8.452
    assert "MODEL 1" in poses[0]["pdbqt_block"]
    assert poses[1]["pose"] == 2
    assert poses[1]["score"] == -7.810


def test_vina_dispatcher_parse_output_single_model(tmp_path):
    """Verifies parsing of single-model Vina output without MODEL tags."""
    vina_out = tmp_path / "docked_single.pdbqt"
    vina_out.write_text(
        "REMARK VINA RESULT:    -9.200      0.000      0.000\n"
        "ATOM      1  C   LIG     1      10.000  20.000  30.000  1.00  0.00     0.05 C\n"
    )

    poses = VinaDispatcher.parse_vina_output(vina_out)
    assert len(poses) == 1
    assert poses[0]["pose"] == 1
    assert poses[0]["score"] == -9.200


@pytest.mark.usefixtures("mock_docking_tool_discovery")
def test_vina_dispatcher_empty_output(tmp_path):
    """Verifies that non-empty PDBQT with zero parsed poses results in EMPTY_OUTPUT error."""
    vina_out = tmp_path / "empty_poses.pdbqt"
    vina_out.write_text("REMARK AutoDock Vina generated 0 poses\n")

    def mock_runner(cmd, cwd, timeout):
        return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")

    dispatcher = VinaDispatcher(runner_fn=mock_runner)
    record, poses = dispatcher.run_docking(
        receptor_pdbqt=tmp_path / "rec.pdbqt",
        ligand_pdbqt=tmp_path / "lig.pdbqt",
        output_pdbqt=vina_out,
        center=(0.0, 0.0, 0.0),
        size=(20.0, 20.0, 20.0),
    )

    assert record.success is False
    assert record.error_type == "EMPTY_OUTPUT"
    assert len(poses) == 0


# ==============================================================================
# 3. OpenBabelDispatcher Tests
# ==============================================================================

def test_openbabel_dispatcher_command_construction(tmp_path):
    """Verifies construct_command syntax for Open Babel PDB to SDF perception."""
    inp = tmp_path / "ligand.pdb"
    out = tmp_path / "ligand.sdf"

    dispatcher = OpenBabelDispatcher()
    cmd = dispatcher.construct_command(inp, out, ph=7.4)

    assert "obabel" in cmd[0]
    assert cmd[1:] == [
        "-ipdb", str(inp),
        "-osdf", "-O", str(out),
        "-p", "7.4",
    ]


def test_openbabel_dispatcher_default_ph(tmp_path):
    """Verifies that construct_command defaults to pH 7.4 as preregistered in §13.3."""
    inp = tmp_path / "ligand.pdb"
    out = tmp_path / "ligand.sdf"

    dispatcher = OpenBabelDispatcher()
    cmd = dispatcher.construct_command(inp, out)

    assert "-p" in cmd
    p_idx = cmd.index("-p")
    assert cmd[p_idx + 1] == "7.4"


def test_openbabel_perceive_and_convert_success(tmp_path):
    """Verifies SDF parsing after successful Open Babel perception."""
    inp_pdb = tmp_path / "lig.pdb"
    inp_pdb.write_text("ATOM      1  C   LIG     1       0.000   0.000   0.000  1.00  0.00           C\n")
    out_sdf = tmp_path / "lig.sdf"

    # Write a valid SDF for the runner to simulate
    mol = Chem.MolFromSmiles("CCO")
    AllChem.EmbedMolecule(mol)
    w = Chem.SDWriter(str(out_sdf))
    w.write(mol)
    w.close()

    def mock_runner(cmd, cwd, timeout):
        return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="1 molecule converted", stderr="")

    dispatcher = OpenBabelDispatcher(runner_fn=mock_runner)
    record, parsed_mol = dispatcher.perceive_and_convert(inp_pdb, out_sdf)

    assert record.success is True
    assert parsed_mol is not None
    assert parsed_mol.GetNumHeavyAtoms() == 3


def test_openbabel_malformed_sdf_detection(tmp_path):
    """Verifies that an unparseable or corrupt SDF is trapped as MALFORMED_OUTPUT."""
    inp_pdb = tmp_path / "lig.pdb"
    out_sdf = tmp_path / "lig.sdf"
    out_sdf.write_text("CORRUPTED NON_SDF DATA $$$$\n")

    def mock_runner(cmd, cwd, timeout):
        return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="converted", stderr="")

    dispatcher = OpenBabelDispatcher(runner_fn=mock_runner)
    record, parsed_mol = dispatcher.perceive_and_convert(inp_pdb, out_sdf)

    assert record.success is False
    assert record.error_type == "MALFORMED_OUTPUT"
    assert parsed_mol is None


# ==============================================================================
# 4. MeekoDispatcher Tests
# ==============================================================================

@pytest.mark.usefixtures("mock_docking_tool_discovery")
def test_meeko_dispatcher_prepare_ligand_success(tmp_path):
    """Verifies ligand preparation with Meeko when atom counts match."""
    inp_sdf = tmp_path / "lig.sdf"
    out_pdbqt = tmp_path / "lig.pdbqt"

    out_pdbqt.write_text(
        "REMARK 2 active torsions\n"
        "ATOM      1  C1  UNL     1       0.000   0.000   0.000  1.00  0.00     0.05 C\n"
        "ATOM      2  C2  UNL     1       1.500   0.000   0.000  1.00  0.00     0.05 C\n"
        "ATOM      3  O1  UNL     1       2.200   1.200   0.000  1.00  0.00    -0.50 OA\n"
        "ATOM      4  H1  UNL     1      -0.500   0.900   0.000  1.00  0.00     0.05 HD\n"
    )

    def mock_runner(cmd, cwd, timeout):
        return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")

    dispatcher = MeekoDispatcher(runner_fn=mock_runner)
    record = dispatcher.prepare_ligand(inp_sdf, out_pdbqt, expected_heavy_atoms=3)

    assert record.success is True
    assert record.error_type is None


@pytest.mark.usefixtures("mock_docking_tool_discovery")
def test_meeko_dispatcher_macrocycle_atom_drop_trap(tmp_path):
    """Verifies detection and classification of macrocyclic heavy-atom dropping as TOOL_LIMIT."""
    inp_sdf = tmp_path / "macrocycle.sdf"
    out_pdbqt = tmp_path / "macrocycle.pdbqt"

    # Only 2 heavy atoms in PDBQT, but 5 expected
    out_pdbqt.write_text(
        "ATOM      1  C1  UNL     1       0.000   0.000   0.000  1.00  0.00     0.05 C\n"
        "ATOM      2  C2  UNL     1       1.500   0.000   0.000  1.00  0.00     0.05 C\n"
        "ATOM      3  H1  UNL     1      -0.500   0.900   0.000  1.00  0.00     0.05 HD\n"
    )

    def mock_runner(cmd, cwd, timeout):
        return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")

    dispatcher = MeekoDispatcher(runner_fn=mock_runner)
    record = dispatcher.prepare_ligand(inp_sdf, out_pdbqt, expected_heavy_atoms=5)

    assert record.success is False
    assert record.error_type == Stage3FailureTaxonomy.TOOL_LIMIT.value
    assert "Meeko atom drop detected" in record.error_message


@pytest.mark.usefixtures("mock_docking_tool_discovery")
def test_meeko_dispatcher_prepare_receptor_command(tmp_path):
    """Verifies receptor preparation flags including -a for incomplete loops."""
    inp_pdb = tmp_path / "rec.pdb"
    out_pdbqt = tmp_path / "rec.pdbqt"

    dispatcher = MeekoDispatcher()
    # Test through _execute_subprocess directly by checking the cmd generated in prepare_receptor
    with patch.object(dispatcher, "_execute_subprocess") as mock_exec:
        dispatcher.prepare_receptor(inp_pdb, out_pdbqt, allow_bad_res=True, default_altloc="A")
        called_cmd = mock_exec.call_args[1]["cmd"]
        assert "-a" in called_cmd
        assert "--default_altloc" in called_cmd
        assert "A" in called_cmd


# ==============================================================================
# 5. AcpypeDispatcher Tests (Tier 1 Audit)
# ==============================================================================

@pytest.mark.usefixtures("mock_docking_tool_discovery")
def test_acpype_command_construction(tmp_path):
    """Verifies construct_command sets GAFF2, AM1-BCC, and net charge correctly."""
    inp = tmp_path / "lig.sdf"
    dispatcher = AcpypeDispatcher()
    cmd = dispatcher.construct_command(inp, net_charge=-1)

    assert "acpype" in cmd[0]
    assert cmd[1:] == [
        "-i", str(inp),
        "-c", "bcc",
        "-a", "gaff2",
        "-n", "-1",
        "-o", "gmx",
        "-d",
    ]


@pytest.mark.usefixtures("mock_docking_tool_discovery")
def test_acpype_tier1_audit_success(tmp_path):
    """Verifies that all Tier 1 checks pass when artifacts are valid and consistent."""
    inp_sdf = tmp_path / "test.sdf"
    acpype_dir = tmp_path / "test.acpype"
    acpype_dir.mkdir(parents=True)

    # 1. prmtop with NATOM = 10
    prmtop = acpype_dir / "test_AC.prmtop"
    prmtop.write_text("%FLAG POINTERS\n%FORMAT(10I8)\n      10       2       0       0       0       0\n")

    # 2. inpcrd
    inpcrd = acpype_dir / "test_AC.inpcrd"
    inpcrd.write_text("Title\n      10\n 0.0 0.0 0.0\n")

    # 3. gro with 10 atoms
    gro = acpype_dir / "test_GMX.gro"
    gro.write_text("Test gro\n 10\n   1LIG     C1    1   0.000   0.000   0.000\n 1.0 1.0 1.0\n")

    # 4. itp with total charge = -1.00000
    itp = acpype_dir / "test_GMX.itp"
    itp.write_text(
        "[ atoms ]\n"
        ";   nr  type  resnr residue atom cgnr charge mass\n"
        "     1   c3       1     LIG   C1    1  -0.50000 12.011\n"
        "     2   o        1     LIG   O1    2  -0.50000 16.000\n"
        "[ bonds ]\n"
    )

    # 5. leap.log with 0 errors
    leap_log = acpype_dir / "leap.log"
    leap_log.write_text("Building topology...\nErrors = 0, Warnings = 0\nDone\n")

    # 6. acpype.log without convergence failure
    acpype_log = acpype_dir / "acpype.log"
    acpype_log.write_text("Total charge: -1\nFinished successfully\n")

    def mock_runner(cmd, cwd, timeout):
        return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="OK", stderr="")

    dispatcher = AcpypeDispatcher(runner_fn=mock_runner)
    record, audit = dispatcher.run_parameterization(inp_sdf, net_charge=-1, output_dir=tmp_path)

    assert record.success is True
    assert audit["tier1_valid"] is True
    assert audit["returncode_zero"] is True
    assert audit["files_exist"] is True
    assert audit["tleap_errors"] == 0
    assert audit["sqm_converged"] is True
    assert audit["natom_match"] is True
    assert audit["charge_balance_ok"] is True
    assert audit["assigned_charge"] == -1.0


@pytest.mark.usefixtures("mock_docking_tool_discovery")
def test_acpype_tier1_audit_tleap_error(tmp_path):
    """Verifies that tleap errors cause Tier 1 rejection as PARAM_FAIL."""
    inp_sdf = tmp_path / "test.sdf"
    acpype_dir = tmp_path / "test.acpype"
    acpype_dir.mkdir(parents=True)

    (acpype_dir / "test_AC.prmtop").write_text("%FLAG POINTERS\n%FORMAT(10I8)\n      5\n")
    (acpype_dir / "test_AC.inpcrd").write_text("Title\n 5\n")
    (acpype_dir / "test_GMX.gro").write_text("Test\n 5\n")
    (acpype_dir / "test_GMX.itp").write_text("[ atoms ]\n  1 c3 1 LIG C1 1 0.00 12.01\n")

    leap_log = acpype_dir / "leap.log"
    leap_log.write_text("Errors = 2, Warnings = 1\nFATAL: Parameter not found\n")

    def mock_runner(cmd, cwd, timeout):
        return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")

    dispatcher = AcpypeDispatcher(runner_fn=mock_runner)
    record, audit = dispatcher.run_parameterization(inp_sdf, net_charge=0, output_dir=tmp_path)

    assert record.success is False
    assert audit["tier1_valid"] is False
    assert record.error_type == Stage3FailureTaxonomy.PARAM_FAIL.value
    assert "tleap reported 2 error(s)" in record.error_message


@pytest.mark.usefixtures("mock_docking_tool_discovery")
def test_acpype_tier1_audit_sqm_divergence(tmp_path):
    """Verifies that SQM quantum SCF convergence failure triggers PARAM_FAIL."""
    inp_sdf = tmp_path / "test.sdf"
    acpype_dir = tmp_path / "test.acpype"
    acpype_dir.mkdir(parents=True)

    (acpype_dir / "test_AC.prmtop").write_text("%FLAG POINTERS\n%FORMAT(10I8)\n      5\n")
    (acpype_dir / "test_AC.inpcrd").write_text("Title\n 5\n")
    (acpype_dir / "test_GMX.gro").write_text("Test\n 5\n")
    (acpype_dir / "test_GMX.itp").write_text("[ atoms ]\n  1 c3 1 LIG C1 1 0.00 12.01\n")
    (acpype_dir / "leap.log").write_text("Errors = 0, Warnings = 0\n")

    acpype_log = acpype_dir / "acpype.log"
    acpype_log.write_text("SQM: Calculation did not converge in 500 cycles.\n")

    def mock_runner(cmd, cwd, timeout):
        return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")

    dispatcher = AcpypeDispatcher(runner_fn=mock_runner)
    record, audit = dispatcher.run_parameterization(inp_sdf, net_charge=0, output_dir=tmp_path)

    assert record.success is False
    assert audit["tier1_valid"] is False
    assert record.error_type == Stage3FailureTaxonomy.PARAM_FAIL.value
    assert "SQM quantum semi-empirical" in record.error_message


@pytest.mark.usefixtures("mock_docking_tool_discovery")
def test_acpype_tier1_audit_natom_mismatch(tmp_path):
    """Verifies that NATOM mismatch between prmtop and gro triggers PARAM_FAIL."""
    inp_sdf = tmp_path / "test.sdf"
    acpype_dir = tmp_path / "test.acpype"
    acpype_dir.mkdir(parents=True)

    (acpype_dir / "test_AC.prmtop").write_text("%FLAG POINTERS\n%FORMAT(10I8)\n      12\n")
    (acpype_dir / "test_AC.inpcrd").write_text("Title\n 12\n")
    (acpype_dir / "test_GMX.gro").write_text("Test\n 10\n")  # Mismatch: 10 vs 12
    (acpype_dir / "test_GMX.itp").write_text("[ atoms ]\n  1 c3 1 LIG C1 1 0.00 12.01\n")
    (acpype_dir / "leap.log").write_text("Errors = 0, Warnings = 0\n")
    (acpype_dir / "acpype.log").write_text("Finished\n")

    def mock_runner(cmd, cwd, timeout):
        return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")

    dispatcher = AcpypeDispatcher(runner_fn=mock_runner)
    record, audit = dispatcher.run_parameterization(inp_sdf, net_charge=0, output_dir=tmp_path)

    assert record.success is False
    assert audit["tier1_valid"] is False
    assert record.error_type == Stage3FailureTaxonomy.PARAM_FAIL.value
    assert "NATOM mismatch" in record.error_message


@pytest.mark.usefixtures("mock_docking_tool_discovery")
def test_acpype_tier1_audit_charge_balance_deviation(tmp_path):
    """Verifies that assigned partial charge deviating from target formal charge triggers PARAM_FAIL."""
    inp_sdf = tmp_path / "test.sdf"
    acpype_dir = tmp_path / "test.acpype"
    acpype_dir.mkdir(parents=True)

    (acpype_dir / "test_AC.prmtop").write_text("%FLAG POINTERS\n%FORMAT(10I8)\n      2\n")
    (acpype_dir / "test_AC.inpcrd").write_text("Title\n 2\n")
    (acpype_dir / "test_GMX.gro").write_text("Test\n 2\n")
    # Total charge = 0.50, but target was formal charge 0
    (acpype_dir / "test_GMX.itp").write_text(
        "[ atoms ]\n"
        "  1 c3 1 LIG C1 1 0.25000 12.01\n"
        "  2 c3 1 LIG C2 1 0.25000 12.01\n"
        "[ bonds ]\n"
    )
    (acpype_dir / "leap.log").write_text("Errors = 0, Warnings = 0\n")
    (acpype_dir / "acpype.log").write_text("Finished\n")

    def mock_runner(cmd, cwd, timeout):
        return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")

    dispatcher = AcpypeDispatcher(runner_fn=mock_runner)
    record, audit = dispatcher.run_parameterization(inp_sdf, net_charge=0, output_dir=tmp_path)

    assert record.success is False
    assert audit["tier1_valid"] is False
    assert record.error_type == Stage3FailureTaxonomy.PARAM_FAIL.value
    assert "Partial charge imbalance" in record.error_message


# ==============================================================================
# 6. GromacsDispatcher Tests (Tier 3 Gate)
# ==============================================================================

@pytest.mark.usefixtures("mock_docking_tool_discovery")
def test_gromacs_tier3_minimization_success(tmp_path):
    """Verifies successful 500-step minimization with Fmax below threshold."""
    gro = tmp_path / "test.gro"
    gro.write_text("Test\n 2\n 1LIG C1 1 0.0 0.0 0.0\n 1LIG C2 2 0.1 0.0 0.0\n 1.0 1.0 1.0\n")
    itp = tmp_path / "test.itp"
    itp.write_text("[ moleculetype ]\n LIG 3\n")
    em_dir = tmp_path / "em"

    def mock_runner(cmd, cwd, timeout):
        if "grompp" in cmd:
            (cwd / "em.tpr").write_text("TPR DATA")
            return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")
        elif "mdrun" in cmd:
            (cwd / "em.gro").write_text("Minim Gro\n 2\n 1LIG C1 1 0.0 0.0 0.0\n 1.0 1.0 1.0\n")
            (cwd / "em.log").write_text(
                "Steepest Descents converged to machine precision in 120 steps\n"
                "Maximum force = 485.321 kJ/(mol nm) at atom 2\n"
            )
            return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")
        return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")

    dispatcher = GromacsDispatcher(runner_fn=mock_runner)
    record, audit = dispatcher.run_energy_minimization(gro, itp, em_dir, max_steps=500, nt=8)

    assert record.success is True
    assert audit["tier3_valid"] is True
    assert audit["grompp_success"] is True
    assert audit["mdrun_success"] is True
    assert audit["no_nan_coordinates"] is True
    assert audit["fmax_below_threshold"] is True
    assert audit["fmax_value"] == 485.321


@pytest.mark.usefixtures("mock_docking_tool_discovery")
def test_gromacs_tier3_nan_coordinates_detected(tmp_path):
    """Verifies that NaN coordinates during minimization are trapped as SIMULATION_INSTABILITY."""
    gro = tmp_path / "test.gro"
    gro.write_text("Test\n 2\n 1.0 1.0 1.0\n")
    itp = tmp_path / "test.itp"
    itp.write_text("[ moleculetype ]\n LIG 3\n")
    em_dir = tmp_path / "em"

    def mock_runner(cmd, cwd, timeout):
        if "grompp" in cmd:
            (cwd / "em.tpr").write_text("TPR")
            return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")
        elif "mdrun" in cmd:
            (cwd / "em.gro").write_text("Minim Gro\n 2\n 1LIG C1 1   nan     nan     nan\n 1.0 1.0 1.0\n")
            return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")
        return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")

    dispatcher = GromacsDispatcher(runner_fn=mock_runner)
    record, audit = dispatcher.run_energy_minimization(gro, itp, em_dir)

    assert record.success is False
    assert record.error_type == "SIMULATION_INSTABILITY"
    assert audit["no_nan_coordinates"] is False
    assert audit["tier3_valid"] is False


@pytest.mark.usefixtures("mock_docking_tool_discovery")
def test_gromacs_tier3_fmax_exceeds_threshold(tmp_path):
    """Verifies that Fmax >= 1000 kJ/(mol*nm) does not qualify for Tier 3 validity."""
    gro = tmp_path / "test.gro"
    gro.write_text("Test\n 2\n 1.0 1.0 1.0\n")
    itp = tmp_path / "test.itp"
    itp.write_text("[ moleculetype ]\n LIG 3\n")
    em_dir = tmp_path / "em"

    def mock_runner(cmd, cwd, timeout):
        if "grompp" in cmd:
            (cwd / "em.tpr").write_text("TPR")
            return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")
        elif "mdrun" in cmd:
            (cwd / "em.gro").write_text("Minim Gro\n 2\n 1LIG C1 1 0.0 0.0 0.0\n 1.0 1.0 1.0\n")
            (cwd / "em.log").write_text("Maximum force = 2450.50 kJ/(mol nm) at atom 1\n")
            return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")
        return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")

    dispatcher = GromacsDispatcher(runner_fn=mock_runner)
    record, audit = dispatcher.run_energy_minimization(gro, itp, em_dir)

    assert record.success is True
    assert audit["fmax_value"] == 2450.50
    assert audit["fmax_below_threshold"] is False
    assert audit["tier3_valid"] is False


# ==============================================================================
# 7. Gate 6 Safety Lock Tests (enforce_stage3_execution_lock)
# ==============================================================================

def test_execution_lock_refuses_without_auth_flag(monkeypatch):
    """Asserts that live execution against prospective manifest is refused without authorized flag."""
    manifest_path = REPO_ROOT / "validation/data/manifests/val_g_stage3.yaml"
    monkeypatch.delenv("DOCK2MD_GATE6_LIVE_EXECUTION_AUTHORIZED", raising=False)

    with pytest.raises(Stage3ExecutionLockError, match="REFUSAL: Gate 6 Live Prospective Execution"):
        enforce_stage3_execution_lock(manifest_path, authorized_flag=False, mock_mode=False)


def test_execution_lock_refuses_without_env_var(monkeypatch):
    """Asserts that live execution is refused even if authorized_flag is True when env var is missing."""
    manifest_path = REPO_ROOT / "validation/data/manifests/val_g_stage3.yaml"
    monkeypatch.delenv("DOCK2MD_GATE6_LIVE_EXECUTION_AUTHORIZED", raising=False)

    with pytest.raises(Stage3ExecutionLockError, match="REFUSAL: Gate 6 Live Prospective Execution"):
        enforce_stage3_execution_lock(manifest_path, authorized_flag=True, mock_mode=False)


def test_execution_lock_refuses_with_wrong_env_var(monkeypatch):
    """Asserts that live execution is refused when env var is not exactly '1'."""
    manifest_path = REPO_ROOT / "validation/data/manifests/val_g_stage3.yaml"
    monkeypatch.setenv("DOCK2MD_GATE6_LIVE_EXECUTION_AUTHORIZED", "true")  # Needs "1"

    with pytest.raises(Stage3ExecutionLockError, match="REFUSAL: Gate 6 Live Prospective Execution"):
        enforce_stage3_execution_lock(manifest_path, authorized_flag=True, mock_mode=False)


def test_execution_lock_unlocked_with_both_keys(monkeypatch):
    """Asserts that execution lock succeeds when both authorized_flag and env var == 1 are provided."""
    manifest_path = REPO_ROOT / "validation/data/manifests/val_g_stage3.yaml"
    monkeypatch.setenv("DOCK2MD_GATE6_LIVE_EXECUTION_AUTHORIZED", "1")

    # Should not raise
    enforce_stage3_execution_lock(manifest_path, authorized_flag=True, mock_mode=False)


def test_execution_lock_allows_mock_mode(monkeypatch):
    """Asserts that mock_mode=True bypasses the lock to allow synthetic testing."""
    manifest_path = REPO_ROOT / "validation/data/manifests/val_g_stage3.yaml"
    monkeypatch.delenv("DOCK2MD_GATE6_LIVE_EXECUTION_AUTHORIZED", raising=False)

    # Should not raise
    enforce_stage3_execution_lock(manifest_path, authorized_flag=False, mock_mode=True)


def test_canonical_manifest_sha256_matches_disk():
    """Asserts that EXPECTED_PROSPECTIVE_MANIFEST_SHA256 exactly matches the canonical file on disk."""
    canonical_manifest = REPO_ROOT / "validation/data/manifests/val_g_stage3.yaml"
    assert canonical_manifest.exists()
    computed = compute_file_sha256(canonical_manifest)
    assert computed == EXPECTED_PROSPECTIVE_MANIFEST_SHA256
    assert computed == "87740c5f5c9c8dc3a94f17fc63a30161f4b0160540796c5666d894db800fd830"


def test_execution_lock_refuses_manifest_hash_mismatch(tmp_path, monkeypatch):
    """
    Asserts that Gate 6 lock enforces cryptographic cohort binding:
    Even when both authorization keys are provided, a modified or tampered manifest
    named val_g_stage3.yaml is loudly refused due to SHA-256 mismatch.
    """
    tampered_manifest = tmp_path / "val_g_stage3.yaml"
    tampered_manifest.write_text("cohort: tampered_manifest_content_xyz\n")

    monkeypatch.setenv("DOCK2MD_GATE6_LIVE_EXECUTION_AUTHORIZED", "1")

    with pytest.raises(Stage3ExecutionLockError, match="REFUSAL: Prospective cohort manifest SHA-256 mismatch"):
        enforce_stage3_execution_lock(tampered_manifest, authorized_flag=True, mock_mode=False)


def test_execution_lock_refuses_nonexistent_manifest():
    """Asserts that a non-existent manifest path is loudly refused."""
    nonexistent = Path("/nonexistent/manifest/val_g_stage3.yaml")
    with pytest.raises(Stage3ExecutionLockError, match="REFUSAL: Manifest path does not exist"):
        enforce_stage3_execution_lock(nonexistent, authorized_flag=True, mock_mode=False)


# ==============================================================================
# 8. Stage3ExecutionEngine Tests (3-Arm Orchestration)
# ==============================================================================

@pytest.mark.usefixtures("mock_docking_tool_discovery")
def test_stage3_execution_engine_orchestration(tmp_path):
    """
    Verifies full 3-arm orchestration across synthetic molecules using mock runner functions.
    Ensures that Arm 1, Arm 2, Arm 3 are dispatched, coordinate identity is validated,
    and system provenance JSON is recorded.
    """
    mol = Chem.MolFromSmiles("c1ccccc1C(=O)O")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)

    def mock_tool_runner(cmd, cwd, timeout):
        cmd_str = " ".join(cmd)
        if "vina" in cmd[0]:
            # Generate mock docked poses
            out_idx = cmd.index("--out") + 1
            Path(cmd[out_idx]).write_text(
                "MODEL 1\nREMARK VINA RESULT:    -7.200      0.000      0.000\n"
                "ATOM      1  C   LIG     1       0.000   0.000   0.000  1.00  0.00     0.05 C\nENDMDL\n"
            )
            return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="Vina ok", stderr="")
        elif "obabel" in cmd[0]:
            out_idx = cmd.index("-O") + 1
            w = Chem.SDWriter(cmd[out_idx])
            w.write(mol)
            w.close()
            return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="1 molecule converted", stderr="")
        elif "mk_prepare_ligand.py" in cmd[0]:
            out_idx = cmd.index("-o") + 1
            # Write PDBQT with 8 heavy atoms
            lines = ["MODEL 1\n"]
            for i in range(8):
                lines.append(f"ATOM  {i+1:5d}  C   UNL     1       0.000   0.000   0.000  1.00  0.00     0.05 C\n")
            lines.append("ENDMDL\n")
            Path(cmd[out_idx]).write_text("".join(lines))
            return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="Meeko ok", stderr="")
        elif "acpype" in cmd[0]:
            inp_path = Path(cmd[cmd.index("-i") + 1])
            stem = inp_path.stem
            ac_dir = cwd / f"{stem}.acpype"
            ac_dir.mkdir(parents=True, exist_ok=True)
            (ac_dir / f"{stem}_AC.prmtop").write_text("%FLAG POINTERS\n%FORMAT(10I8)\n       8\n")
            (ac_dir / f"{stem}_AC.inpcrd").write_text("Title\n 8\n")
            (ac_dir / f"{stem}_GMX.gro").write_text("Gro\n 8\n")
            (ac_dir / f"{stem}_GMX.itp").write_text(
                "[ atoms ]\n"
                " 1 c3 1 LIG C1 1 -0.50 12.01\n"
                " 2 o  1 LIG O1 2 -0.50 16.00\n"
                "[ bonds ]\n"
            )
            (ac_dir / "leap.log").write_text("Errors = 0, Warnings = 0\n")
            (ac_dir / "acpype.log").write_text("Finished successfully\n")
            return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="Acpype ok", stderr="")
        elif "gmx" in cmd[0]:
            if "grompp" in cmd:
                (cwd / "em.tpr").write_text("TPR")
            elif "mdrun" in cmd:
                (cwd / "em.gro").write_text("Gro\n 8\n")
                (cwd / "em.log").write_text("Maximum force = 350.0 kJ/(mol nm)\n")
            return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="Gromacs ok", stderr="")
        return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")

    engine = Stage3ExecutionEngine(runner_fn=mock_tool_runner)
    triad = engine.execute_system(
        pdb_id="8TEST",
        ccd_id="BEN",
        stratum="S1",
        output_dir=tmp_path / "output",
        reference_ccd_mol=mol,
        crystal_mol=mol,
    )

    assert isinstance(triad, SystemTriadResult)
    assert triad.pdb_id == "8TEST"
    assert triad.ccd_id == "BEN"
    assert triad.stratum == "S1"
    assert triad.arm1.arm_id == "arm1"
    assert triad.arm2.arm_id == "arm2"
    assert triad.arm3.arm_id == "arm3"

    # Verify coordinate identity was evaluated
    assert triad.coordinate_identity_verified is True
    assert triad.max_coord_delta_arm1_arm2 < 1e-4

    # Issue #201: every dispatched arm records its own wall time
    for arm in (triad.arm1, triad.arm2, triad.arm3):
        assert isinstance(arm.execution_time_s, float) and arm.execution_time_s > 0.0, arm.arm_id

    # Verify provenance JSON was created on disk
    prov_file = tmp_path / "output" / "8TEST_BEN" / "system_provenance.json"
    assert prov_file.exists()
    assert prov_file.stat().st_size > 0


# ==============================================================================
# 9. Coordinate Transfer & Arm 3 Geometry Perception Invariants
# ==============================================================================

def test_transfer_coordinates_strict_topological_success():
    """Asserts that _transfer_coordinates succeeds when topology is isomorphic."""
    mol1 = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1C(=O)O"))
    AllChem.EmbedMolecule(mol1, randomSeed=42)

    mol2 = Chem.Mol(mol1)
    # Shift conformer 2 so we know coordinates came from mol1
    conf2 = mol2.GetConformer()
    for i in range(mol2.GetNumAtoms()):
        conf2.SetAtomPosition(i, (99.0, 99.0, 99.0))

    engine = Stage3ExecutionEngine()
    transferred = engine._transfer_coordinates(crystal_mol=mol1, reference_ccd_mol=mol2)

    assert transferred is not None
    conf1 = mol1.GetConformer()
    conf_trans = transferred.GetConformer()
    for i in range(mol1.GetNumAtoms()):
        delta = (conf1.GetAtomPosition(i) - conf_trans.GetAtomPosition(i)).Length()
        assert delta < 1e-4


def test_transfer_coordinates_refuses_same_atom_count_different_topology():
    """
    Asserts that _transfer_coordinates strictly refuses transfer between molecules
    with identical atom count but non-isomorphic topologies (constitutional isomers).
    Proves that the dangerous positional atom-index fallback is eliminated.
    """
    # Cyclohexane (C6H12, 18 atoms) vs Hex-1-ene (C6H12, 18 atoms)
    mol_cyc = Chem.AddHs(Chem.MolFromSmiles("C1CCCCC1"))
    AllChem.EmbedMolecule(mol_cyc, randomSeed=42)

    mol_hex = Chem.AddHs(Chem.MolFromSmiles("CCCCC=C"))
    AllChem.EmbedMolecule(mol_hex, randomSeed=42)

    assert mol_cyc.GetNumAtoms() == mol_hex.GetNumAtoms() == 18

    engine = Stage3ExecutionEngine()
    with pytest.raises(CoordinateTransferError, match="Topological correspondence could not be established"):
        engine._transfer_coordinates(crystal_mol=mol_cyc, reference_ccd_mol=mol_hex)


def test_transfer_coordinates_refuses_missing_conformers():
    """Asserts that _transfer_coordinates refuses molecules lacking 3D conformers."""
    mol_no_conf = Chem.MolFromSmiles("c1ccccc1")
    mol_with_conf = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1"))
    AllChem.EmbedMolecule(mol_with_conf, randomSeed=42)

    engine = Stage3ExecutionEngine()
    with pytest.raises(CoordinateTransferError, match="contains no 3D conformer"):
        engine._transfer_coordinates(crystal_mol=mol_no_conf, reference_ccd_mol=mol_with_conf)
    with pytest.raises(CoordinateTransferError, match="contains no 3D conformer"):
        engine._transfer_coordinates(crystal_mol=mol_with_conf, reference_ccd_mol=mol_no_conf)


def test_transfer_coordinates_permuted_atom_order_topological_success():
    """
    Asserts that _transfer_coordinates succeeds strictly by topological correspondence
    when atom ordering between crystal_mol and reference_ccd_mol is completely permuted.
    Proves that no positional or atom-index assumptions are made.
    """
    import random

    # Case 1: Full isomorphism with permuted atom order (Cysteine with explicit Hs)
    mol1 = Chem.AddHs(Chem.MolFromSmiles("N[C@@H](C(=O)O)CS"))
    AllChem.EmbedMolecule(mol1, randomSeed=42)

    order = list(range(mol1.GetNumAtoms()))
    random.seed(42)
    random.shuffle(order)
    mol2 = Chem.RenumberAtoms(mol1, order)

    # Shift conformer 2 so we know coordinates came strictly from mol1
    conf2 = mol2.GetConformer()
    for i in range(mol2.GetNumAtoms()):
        conf2.SetAtomPosition(i, (999.0, 999.0, 999.0))

    engine = Stage3ExecutionEngine()
    transferred = engine._transfer_coordinates(crystal_mol=mol1, reference_ccd_mol=mol2)
    assert transferred is not None

    c_conf = mol1.GetConformer()
    t_conf = transferred.GetConformer()

    # In mol2 = RenumberAtoms(mol1, order), order[new_idx] = old_idx
    max_err = 0.0
    for new_idx in range(mol2.GetNumAtoms()):
        old_idx = order[new_idx]
        pos_old = c_conf.GetAtomPosition(old_idx)
        pos_new = t_conf.GetAtomPosition(new_idx)
        err = (pos_old - pos_new).Length()
        if err > max_err:
            max_err = err
    assert max_err < 1e-4

    # Case 2: Heavy-atom match with differing H-counts and scrambled atom orders
    cryst = Chem.RemoveHs(mol1)
    order_c = list(range(cryst.GetNumAtoms()))
    random.seed(99)
    random.shuffle(order_c)
    cryst_perm = Chem.RenumberAtoms(cryst, order_c)

    transferred_heavy = engine._transfer_coordinates(crystal_mol=cryst_perm, reference_ccd_mol=mol2)
    assert transferred_heavy is not None

    c_conf_h = cryst_perm.GetConformer()
    t_conf_h = transferred_heavy.GetConformer()
    c_heavy = [a.GetIdx() for a in cryst_perm.GetAtoms() if a.GetAtomicNum() > 1]
    r_heavy = [a.GetIdx() for a in transferred_heavy.GetAtoms() if a.GetAtomicNum() > 1]

    for c_idx in c_heavy:
        pos_c = c_conf_h.GetAtomPosition(c_idx)
        min_dist = min((pos_c - t_conf_h.GetAtomPosition(r_idx)).Length() for r_idx in r_heavy)
        assert min_dist < 1e-4


@pytest.mark.usefixtures("mock_docking_tool_discovery")
def test_dispatch_arm3_uses_obabel_geometry_perception(tmp_path):
    """
    Asserts that _dispatch_arm3 invokes genuine Open Babel coordinate perception
    at pH 7.4, preserves heavy-atom Cartesian coordinates within 1e-4 A, and does
    NOT merely clone crystal_mol.
    """
    mol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1C(=O)O"))
    AllChem.EmbedMolecule(mol, randomSeed=42)

    perceive_called = {}

    def mock_perceive(input_pdb, output_sdf, ph=7.4):
        perceive_called["input_pdb"] = input_pdb
        perceive_called["output_sdf"] = output_sdf
        perceive_called["ph"] = ph

        # Return perceived molecule from SDF write
        perceived = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1C(=O)O"))
        AllChem.EmbedMolecule(perceived, randomSeed=99)
        # Copy close coordinates (with slight rounding)
        p_conf = perceived.GetConformer()
        m_conf = mol.GetConformer()
        for i in range(mol.GetNumHeavyAtoms()):
            p = m_conf.GetAtomPosition(i)
            p_conf.SetAtomPosition(i, (round(p.x, 3), round(p.y, 3), round(p.z, 3)))

        rec = ToolExecutionRecord(
            tool_name="Open Babel",
            tool_version="3.1.1",
            command=["obabel"],
            cwd=str(output_sdf.parent),
            returncode=0,
            stdout="",
            stderr="",
            duration_seconds=0.1,
            success=True,
            artifacts={"ligand_arm3.sdf": output_sdf},
        )
        return rec, perceived

    def mock_runner(cmd, cwd, timeout):
        cmd_str = " ".join(cmd)
        if "mk_prepare_ligand.py" in cmd[0]:
            out_idx = cmd.index("-o") + 1
            # Write PDBQT with 8 heavy atoms
            lines = ["MODEL 1\n"]
            for i in range(8):
                lines.append(f"ATOM  {i+1:5d}  C   UNL     1       0.000   0.000   0.000  1.00  0.00     0.05 C\n")
            lines.append("ENDMDL\n")
            Path(cmd[out_idx]).write_text("".join(lines))
            return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="Meeko ok", stderr="")
        elif "vina" in cmd[0]:
            out_idx = cmd.index("--out") + 1
            Path(cmd[out_idx]).write_text(
                "MODEL 1\nREMARK VINA RESULT:    -6.500      0.000      0.000\n"
                "ATOM      1  C   LIG     1       0.000   0.000   0.000  1.00  0.00     0.05 C\nENDMDL\n"
            )
            return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="Vina ok", stderr="")
        elif "acpype" in cmd[0]:
            inp_path = Path(cmd[cmd.index("-i") + 1])
            stem = inp_path.stem
            ac_dir = cwd / f"{stem}.acpype"
            ac_dir.mkdir(parents=True, exist_ok=True)
            (ac_dir / f"{stem}_AC.prmtop").write_text("%FLAG POINTERS\n%FORMAT(10I8)\n       8\n")
            (ac_dir / f"{stem}_AC.inpcrd").write_text("Title\n 8\n")
            (ac_dir / f"{stem}_GMX.gro").write_text("Gro\n 8\n")
            (ac_dir / f"{stem}_GMX.itp").write_text(
                "[ atoms ]\n"
                " 1 c3 1 LIG C1 1 -0.50 12.01\n"
                " 2 o  1 LIG O1 2 -0.50 16.00\n"
                "[ bonds ]\n"
            )
            (ac_dir / "leap.log").write_text("Errors = 0, Warnings = 0\n")
            (ac_dir / "acpype.log").write_text("Finished successfully\n")
            return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="Acpype ok", stderr="")
        elif "gmx" in cmd[0]:
            if "grompp" in cmd:
                (cwd / "em.tpr").write_text("TPR")
            elif "mdrun" in cmd:
                (cwd / "em.gro").write_text("Gro\n 8\n")
                (cwd / "em.log").write_text("Maximum force = 300.0 kJ/(mol nm)\n")
            return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="Gromacs ok", stderr="")
        return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")

    engine = Stage3ExecutionEngine(runner_fn=mock_runner)
    engine.obabel.perceive_and_convert = mock_perceive

    arm3_dir = tmp_path / "system" / "arm3"
    arm3_dir.mkdir(parents=True, exist_ok=True)
    rec_pdbqt = tmp_path / "rec.pdbqt"
    rec_pdbqt.write_text("ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00     0.00 N\n")

    outcome, arm3_mol = engine._dispatch_arm3(
        pdb_id="8TEST",
        ccd_id="BEN",
        reference_ccd_mol=mol,
        crystal_mol=mol,
        receptor_pdbqt=rec_pdbqt,
        arm_dir=arm3_dir,
        center=(0.0, 0.0, 0.0),
        size=(15.0, 15.0, 15.0),
    )

    assert outcome.arm_id == "arm3"
    assert perceive_called["ph"] == 7.4
    assert perceive_called["input_pdb"].name == "crystal_raw.pdb"
    assert arm3_mol is not None

    # Assert Cartesian coordinate identity on heavy atoms (<= 1e-4 A)
    c_conf = mol.GetConformer()
    a_conf = arm3_mol.GetConformer()
    for c_idx in range(mol.GetNumHeavyAtoms()):
        pos_c = c_conf.GetAtomPosition(c_idx)
        # Verify exact re-anchoring
        min_dist = min(
            (pos_c - a_conf.GetAtomPosition(a_idx)).Length()
            for a_idx in range(arm3_mol.GetNumHeavyAtoms())
        )
        assert min_dist < 1e-4


def test_dispatch_arm3_handles_obabel_failure_as_tool_limit(tmp_path):
    """Asserts that Open Babel coordinate perception failure in Arm 3 is trapped as TOOL_LIMIT."""
    mol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1C(=O)O"))
    AllChem.EmbedMolecule(mol, randomSeed=42)

    def mock_perceive_fail(input_pdb, output_sdf, ph=7.4):
        rec = ToolExecutionRecord(
            tool_name="Open Babel",
            tool_version="3.1.1",
            command=["obabel"],
            cwd=str(output_sdf.parent),
            returncode=1,
            stdout="",
            stderr="Valence perception failed",
            duration_seconds=0.1,
            success=False,
            error_type="NON_ZERO_EXIT",
            error_message="Valence perception failed",
        )
        return rec, None

    engine = Stage3ExecutionEngine()
    engine.obabel.perceive_and_convert = mock_perceive_fail

    arm3_dir = tmp_path / "system" / "arm3"
    arm3_dir.mkdir(parents=True, exist_ok=True)
    rec_pdbqt = tmp_path / "rec.pdbqt"
    rec_pdbqt.write_text("ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00     0.00 N\n")

    outcome, arm3_mol = engine._dispatch_arm3(
        pdb_id="8TEST",
        ccd_id="BEN",
        reference_ccd_mol=mol,
        crystal_mol=mol,
        receptor_pdbqt=rec_pdbqt,
        arm_dir=arm3_dir,
        center=(0.0, 0.0, 0.0),
        size=(15.0, 15.0, 15.0),
    )

    assert outcome.arm_id == "arm3"
    assert outcome.param_status == Stage3FailureTaxonomy.TOOL_LIMIT.value
    assert "Coordinate-perception chemistry reconstruction failed" in outcome.detail
    assert arm3_mol is None


@pytest.mark.usefixtures("mock_docking_tool_discovery")
def test_dispatch_arm3_preserves_independently_perceived_chemical_graph(tmp_path, monkeypatch):
    """
    Asserts that _dispatch_arm3 genuinely preserves an independently perceived chemical
    graph (atoms, bonds, formal charges) returned by Open Babel rather than copying
    the reference CCD graph, while strictly preserving Cartesian coordinates on heavy atoms.
    Verifies that chemical divergence against reference CCD is detected as PARAM_CORRUPT.
    """
    # Reference CCD is neutral benzoic acid (formal charge 0, 9 heavy atoms)
    mol_ref = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1C(=O)O"))
    AllChem.EmbedMolecule(mol_ref, randomSeed=42)

    # Open Babel perceives deprotonated benzoate (formal charge -1)
    mol_perceived = Chem.MolFromSmiles("c1ccccc1C(=O)[O-]")
    AllChem.EmbedMolecule(mol_perceived, randomSeed=99)
    p_conf = mol_perceived.GetConformer()
    m_conf = mol_ref.GetConformer()
    for i in range(mol_ref.GetNumHeavyAtoms()):
        p = m_conf.GetAtomPosition(i)
        p_conf.SetAtomPosition(i, (round(p.x, 3), round(p.y, 3), round(p.z, 3)))

    def mock_perceive(input_pdb, output_sdf, ph=7.4):
        rec = ToolExecutionRecord(
            tool_name="Open Babel",
            tool_version="3.1.1",
            command=["obabel"],
            cwd=str(output_sdf.parent),
            returncode=0,
            stdout="1 molecule converted",
            stderr="",
            duration_seconds=0.1,
            success=True,
            artifacts={"ligand_arm3.sdf": output_sdf},
        )
        return rec, mol_perceived

    def mock_runner(cmd, cwd, timeout):
        if "mk_prepare_ligand.py" in cmd[0]:
            out_idx = cmd.index("-o") + 1
            lines = ["MODEL 1\n"]
            for i in range(9):
                lines.append(f"ATOM  {i+1:5d}  C   UNL     1       0.000   0.000   0.000  1.00  0.00     0.05 C\n")
            lines.append("ENDMDL\n")
            Path(cmd[out_idx]).write_text("".join(lines))
            return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="Meeko ok", stderr="")
        elif "vina" in cmd[0]:
            out_idx = cmd.index("--out") + 1
            Path(cmd[out_idx]).write_text(
                "MODEL 1\nREMARK VINA RESULT:    -6.500      0.000      0.000\n"
                "ATOM      1  C   LIG     1       0.000   0.000   0.000  1.00  0.00     0.05 C\nENDMDL\n"
            )
            return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="Vina ok", stderr="")
        elif "acpype" in cmd[0]:
            inp_path = Path(cmd[cmd.index("-i") + 1])
            stem = inp_path.stem
            ac_dir = cwd / f"{stem}.acpype"
            ac_dir.mkdir(parents=True, exist_ok=True)
            (ac_dir / f"{stem}_AC.prmtop").write_text("%FLAG POINTERS\n%FORMAT(10I8)\n       8\n")
            (ac_dir / f"{stem}_AC.inpcrd").write_text("Title\n 8\n")
            (ac_dir / f"{stem}_GMX.gro").write_text("Gro\n 8\n")
            (ac_dir / f"{stem}_GMX.itp").write_text("[ atoms ]\n 1 c3 1 LIG C1 1 -0.50 12.01\n 2 o 1 LIG O1 2 -0.50 16.00\n[ bonds ]\n")
            (ac_dir / "leap.log").write_text("Errors = 0, Warnings = 0\n")
            (ac_dir / "acpype.log").write_text("Finished successfully\n")
            return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="Acpype ok", stderr="")
        return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")

    arm3_dir = tmp_path / "system" / "arm3"
    arm3_dir.mkdir(parents=True, exist_ok=True)
    rec_pdbqt = tmp_path / "rec.pdbqt"
    rec_pdbqt.write_text("ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00     0.00 N\n")

    engine = Stage3ExecutionEngine(runner_fn=mock_runner)
    engine.obabel.perceive_and_convert = mock_perceive
    # Execution is synthetic; do not require or probe a host Vina binary.
    monkeypatch.setattr(engine.vina, "discover", lambda: "/mock/bin/vina")
    monkeypatch.setattr(engine.vina, "probe_version", lambda: "1.2.7")

    outcome, arm3_mol = engine._dispatch_arm3(
        pdb_id="8TEST",
        ccd_id="BEN",
        reference_ccd_mol=mol_ref,
        crystal_mol=mol_ref,
        receptor_pdbqt=rec_pdbqt,
        arm_dir=arm3_dir,
        center=(0.0, 0.0, 0.0),
        size=(15.0, 15.0, 15.0),
    )

    assert outcome.arm_id == "arm3"
    assert arm3_mol is not None
    # 1. Chemical graph is independently perceived: formal charge is -1, not reference 0
    assert Chem.GetFormalCharge(arm3_mol) == -1
    assert outcome.formal_charge_assigned == -1
    # 2. Cartesian coordinates are re-anchored to crystal coordinates (<= 1e-4 A)
    c_conf = mol_ref.GetConformer()
    a_conf = arm3_mol.GetConformer()
    for c_idx in range(mol_ref.GetNumHeavyAtoms()):
        pos_c = c_conf.GetAtomPosition(c_idx)
        min_dist = min(
            (pos_c - a_conf.GetAtomPosition(a_idx)).Length()
            for a_idx in range(arm3_mol.GetNumHeavyAtoms())
        )
        assert min_dist < 1e-4
    # 3. Chemical divergence against reference CCD is detected as PARAM_CORRUPT
    assert outcome.tier2_faithful is False
    assert outcome.param_status == Stage3FailureTaxonomy.PARAM_CORRUPT.value
    assert "Silent Chemical Error" in outcome.detail


# ==============================================================================
# DD-244: receptor alternate locations at the engine's call site
# ==============================================================================

def _pdb_atom(serial, name, altloc, resname, chain, resnum, x):
    return (f"ATOM  {serial:5d} {name:<4}{altloc}{resname:>3} {chain}{resnum:4d}    "
            f"{x:8.3f}{0.0:8.3f}{0.0:8.3f}  0.50 20.00           {name[0]}\n")


def _write_receptor(path, altlocs):
    """One residue; one CA per altloc code (a single ' ' means no altloc)."""
    path.write_text("".join(
        _pdb_atom(i + 1, "CA", code, "SER", "A", 155, float(i)) for i, code in enumerate(altlocs)
    ) + "END\n")
    return path


@pytest.mark.parametrize("altlocs, expected", [
    ([" "], None),          # no altloc at all
    (["A"], None),          # a single code: nothing to choose between
    (["A", "B"], "A"),      # DD-121 tie-break
    (["B", "C"], "B"),      # no 'A': first code in sorted order
])
def test_choose_receptor_default_altloc(tmp_path, altlocs, expected):
    rec = _write_receptor(tmp_path / "rec.pdb", altlocs)
    assert choose_receptor_default_altloc(rec) == expected


def _run_engine_with_receptor(tmp_path, receptor_pdb, meeko_stdout):
    """Run execute_system up to the shared receptor step, whose Meeko call fails."""
    mol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1C(=O)O"))
    AllChem.EmbedMolecule(mol, randomSeed=42)
    calls = []

    def runner(cmd, cwd, timeout):
        calls.append(list(cmd))
        return subprocess.CompletedProcess(args=cmd, returncode=1, stdout=meeko_stdout, stderr="")

    engine = Stage3ExecutionEngine(runner_fn=runner)
    triad = engine.execute_system(
        pdb_id="8ALT", ccd_id="BEN", stratum="S1", output_dir=tmp_path / "out",
        reference_ccd_mol=mol, crystal_mol=mol, receptor_pdb=receptor_pdb,
        center=(0.0, 0.0, 0.0), size=(20.0, 20.0, 20.0),
    )
    receptor_calls = [c for c in calls if "--read_pdb" in c]
    assert len(receptor_calls) == 1
    return triad, receptor_calls[0]


@pytest.mark.usefixtures("mock_docking_tool_discovery")
def test_engine_passes_default_altloc_for_altloc_receptor(tmp_path):
    """The call site, not just the method, must pass the altloc (the Stage 3 defect)."""
    rec = _write_receptor(tmp_path / "rec.pdb", ["A", "B"])
    meeko_says = ("Error: Creation of data structure for receptor failed.\n"
                  "- Residues with alternate location: ['A:155']\n")
    triad, cmd = _run_engine_with_receptor(tmp_path, rec, meeko_says)

    assert cmd[cmd.index("--default_altloc") + 1] == "A"
    # The tool's own words survive into the recorded failure.
    for arm in (triad.arm1, triad.arm2, triad.arm3):
        assert arm.param_status == Stage3FailureTaxonomy.TOOL_LIMIT.value
        assert "Residues with alternate location" in arm.detail


@pytest.mark.usefixtures("mock_docking_tool_discovery")
def test_engine_omits_default_altloc_without_altlocs(tmp_path):
    rec = _write_receptor(tmp_path / "rec.pdb", [" "])
    _, cmd = _run_engine_with_receptor(tmp_path, rec, "Error: something else\n")
    assert "--default_altloc" not in cmd



def test_an_arm_that_never_ran_records_no_time_rather_than_zero():
    """Issue #201: an unmeasured time must be None, never a 0.0 that reads as a value."""
    from validation.stage3_execution_harness import ArmOutcome

    assert ArmOutcome("arm1", "8TEST", "BEN").execution_time_s is None
