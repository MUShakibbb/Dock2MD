"""
test_md_cli_contract.py

`dock2md md ...` CLI contract tests -- real `python -m dock2md ...`
subprocess invocations, mirroring `test_cli_contract.py`'s own
established style for the docking CLI. Closes a real, confirmed gap: no
prior test exercised the `md` command group's own nested subcommand
help, its structured-error path, or a real end-to-end run through the
actual public entry point (every prior MD test called the underlying
engines/orchestrator directly in Python, never `python -m dock2md md
run ...` itself).

The real end-to-end tests here are genuinely slow (~20-25 real minutes
each, actual GROMACS em/nvt/npt/production against the bundled
`examples/` datasets) -- the same tradeoff `test_preparation_engine.py`
and `test_execution_policy_grompp.py` already make for real-binary
coverage elsewhere in this suite. Skipped automatically if `gmx`/
`acpype` aren't on PATH, exactly like every other real-binary
integration test in this project.
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys

import pytest


def _run_cli(repo_root, args: list[str], cwd=None) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, "-m", "dock2md", *args],
        cwd=cwd or repo_root, capture_output=True, text=True,
    )


# ==========================================================
# Nested subcommand help -- `_discover_subcommands` in
# test_cli_contract.py only walks the TOP-LEVEL parser, so `md run`'s
# own nested help was never exercised anywhere before this file.
# ==========================================================


def test_md_help_exits_zero(repo_root):
    result = _run_cli(repo_root, ["md", "--help"])
    assert result.returncode == 0, result.stderr


def test_md_run_help_exits_zero(repo_root):
    result = _run_cli(repo_root, ["md", "run", "--help"])
    assert result.returncode == 0, result.stderr


def test_md_init_help_exits_zero(repo_root):
    result = _run_cli(repo_root, ["md", "init", "--help"])
    assert result.returncode == 0, result.stderr


def test_md_init_real_invocation_copies_standard_template(repo_root, tmp_path):
    """
    Real, real `python -m dock2md md init` subprocess invocation --
    no GROMACS/RDKit needed, but the real public CLI entry point, not
    just the underlying `MDProjectInitializer` called directly in
    Python (the exact gap `test_md_cli_contract.py` exists to close
    for every MD subcommand). DD-177: md_standard.yaml is now the
    default template (md_basic.yaml removed).
    """

    result = _run_cli(repo_root, ["md", "init"], cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "md_standard.yaml").exists()
    assert "md_standard.yaml" in result.stdout


def test_md_run_help_references_the_real_examples_path(repo_root):
    """
    Regression pin: this help text used to say 'docs/examples/
    protein-ligand-basic/', a path that has never existed -- the real
    bundled examples live at 'examples/protein-ligand-basic/' (repo
    root, not under docs/). Never again.
    """

    result = _run_cli(repo_root, ["md", "run", "--help"])
    assert result.returncode == 0
    assert "examples/protein-ligand-basic/" in result.stdout
    assert "docs/examples/protein-ligand-basic/" not in result.stdout


# ==========================================================
# Structured-error path (DD-069/DD-060B: no raw traceback for any
# already-typed Dock2MD error, reached through the real CLI)
# ==========================================================


def test_md_run_missing_config_file_gives_structured_error(repo_root, tmp_path):
    missing = tmp_path / "does_not_exist.yaml"
    result = _run_cli(repo_root, ["md", "run", str(missing)])

    assert result.returncode != 0
    assert "Traceback (most recent call last)" not in result.stderr
    assert "Expected:" in result.stderr
    assert "Found:" in result.stderr


# ==========================================================
# Quick MD CLI (DD-077) -- real subprocess invocations of the
# argparse dispatch layer only (config-building logic itself is
# covered without a subprocess in test_md_quick_config.py).
# ==========================================================


def test_md_run_help_mentions_quick_md_cli(repo_root):
    result = _run_cli(repo_root, ["md", "run", "--help"])
    assert result.returncode == 0
    assert "--complex" in result.stdout
    assert "--forcefield" in result.stdout
    assert "Quick MD CLI" in result.stdout


def test_md_run_no_config_and_no_complex_gives_structured_error(repo_root):
    result = _run_cli(repo_root, ["md", "run"])

    assert result.returncode != 0
    assert "Traceback (most recent call last)" not in result.stderr
    assert "--complex" in result.stderr


def test_md_run_config_and_quick_flags_combined_is_rejected(repo_root, tmp_path):
    """
    Real requirement (DD-077, mirroring DD-075's own 'reject ambiguous
    configuration' discipline): a config file and Quick MD CLI flags
    can never be combined. Uses a nonexistent config path deliberately
    -- the mixing check must fire before any file-existence check.
    """

    missing = tmp_path / "does_not_exist.yaml"
    result = _run_cli(repo_root, ["md", "run", str(missing), "--complex", "complex.pdb"])

    assert result.returncode != 0
    assert "Cannot combine" in result.stderr
    assert "--complex" in result.stderr


def test_md_run_threads_and_nt_together_is_rejected(repo_root, tmp_path):
    """
    DD-085: --threads is the documented, engine-agnostic name; --nt is
    a deprecated backward-compatible alias for the exact same value.
    Both together is ambiguous -- uses a nonexistent config path
    deliberately, the same "fires before any file-existence check"
    pattern as the config/quick-flags conflict above.
    """

    missing = tmp_path / "does_not_exist.yaml"
    result = _run_cli(
        repo_root, ["md", "run", str(missing), "--threads", "16", "--nt", "8"],
    )

    assert result.returncode != 0
    assert "Cannot specify both --threads and --nt" in result.stderr


def test_md_run_charmm36_without_str_gives_structured_error(repo_root, tmp_path):
    complex_path = tmp_path / "complex.pdb"
    complex_path.write_text("ATOM      1  N   MET A   1       0.000   0.000   0.000  1.00  0.00           N  \n")
    ligand_path = tmp_path / "ligand.sdf"
    ligand_path.write_text("fake sdf\n")

    result = _run_cli(repo_root, [
        "md", "run", "--complex", str(complex_path), "--ligand", str(ligand_path), "--forcefield", "charmm36",
    ])

    assert result.returncode != 0
    assert "Traceback (most recent call last)" not in result.stderr
    assert "--str" in result.stderr


# ==========================================================
# Real, end-to-end smoke tests through the actual public CLI entry
# point -- the specific gap this file exists to close.
# ==========================================================


def _skip_unless_real_gromacs_stack(real_gmx_bin, real_acpype_bin):
    if real_gmx_bin is None:
        pytest.skip("real gmx binary not available")
    if real_acpype_bin is None:
        pytest.skip("real acpype binary not available")


@pytest.mark.slow
@pytest.mark.workstation_md
def test_md_run_real_gaff2_example_end_to_end(repo_root, real_gmx_bin, real_acpype_bin, tmp_path):
    """
    `dock2md md run examples/protein-ligand-basic/amber/project.yaml`,
    real GROMACS/ACPYPE, through the actual subprocess CLI entry point
    -- the exact command the README tells a new user to run. Copied to
    tmp_path first so this test never overwrites the repo's own
    committed, already-real `run_output/` under `examples/`.
    """

    _skip_unless_real_gromacs_stack(real_gmx_bin, real_acpype_bin)

    src = repo_root / "examples" / "protein-ligand-basic"
    dst = tmp_path / "protein-ligand-basic"
    shutil.copytree(src, dst, ignore=shutil.ignore_patterns("run_output"))

    result = _run_cli(repo_root, ["md", "run", "amber/project.yaml", "--nt", "8"], cwd=dst)
    assert result.returncode == 0, result.stderr

    workspace = dst / "amber" / "run_output"
    manifest_path = workspace / "run_manifest.json"
    assert manifest_path.exists()
    manifest = json.loads(manifest_path.read_text())
    assert manifest["command"] == "md_run"
    assert manifest["md_stage"]["stage_status"] == {
        "em": "completed", "nvt": "completed", "npt": "completed", "production": "completed",
    }
    assert (workspace / "analysis" / "report.md").exists()
    assert (workspace / "md.ledger.csv").exists()


@pytest.mark.slow
@pytest.mark.workstation_md
def test_md_run_device_gpu_refuses_cleanly_on_a_cpu_only_build(repo_root, real_gmx_bin, real_acpype_bin, tmp_path):
    """
    DD-085: real, decisive confirmation on this project's own actual
    development environment, whose GROMACS 2026.3 build is genuinely
    CPU-only (confirmed directly via 'gmx --version': 'GPU support:
    disabled', while designing DD-085) -- --device gpu must refuse
    cleanly through the real CLI, with no gmx mdrun subprocess ever
    invoked (parameterization/preparation still run for real -- the
    refusal happens at the MD stage boundary, exactly where DD-085
    put it, not earlier or later).
    """

    _skip_unless_real_gromacs_stack(real_gmx_bin, real_acpype_bin)

    src = repo_root / "examples" / "protein-ligand-basic"
    dst = tmp_path / "protein-ligand-basic"
    shutil.copytree(src, dst, ignore=shutil.ignore_patterns("run_output"))

    result = _run_cli(repo_root, ["md", "run", "amber/project.yaml", "--device", "gpu"], cwd=dst)

    assert result.returncode != 0
    assert "does not support GPU acceleration" in result.stderr
    workspace = dst / "amber" / "run_output"
    assert not (workspace / "sim").exists()


@pytest.mark.slow
@pytest.mark.workstation_md
def test_md_run_real_complex_only_input_mode_end_to_end(repo_root, real_gmx_bin, real_acpype_bin, tmp_path):
    """
    DD-075: the complex-only input mode ('complex:' as an alternative
    to 'receptor:'+'ligand.docked_complex:') through the real CLI --
    confirms the derived, protein-only receptor
    (`md_receptor_extraction.derive_protein_only_receptor`, proven
    byte-identical to the shipped `receptor.pdb` by
    `test_md_receptor_extraction.py`'s own real-example test) actually
    drives a real, complete simulation end-to-end, not just a
    schema-valid config.
    """

    _skip_unless_real_gromacs_stack(real_gmx_bin, real_acpype_bin)

    src = repo_root / "examples" / "protein-ligand-basic"
    dst = tmp_path / "protein-ligand-basic"
    shutil.copytree(src, dst, ignore=shutil.ignore_patterns("run_output"))

    complex_only_yaml = dst / "amber" / "complex_only_project.yaml"
    complex_only_yaml.write_text("""\
complex: ../docked_complex.pdb

ligand:
  identifier: JZ4
  reference: ../reference_ligand.sdf
  chemistry_basis: reference_chemistry
  ligand_source: docked

force_field:
  family: GAFF2

protocol:
  temperature_k: 300.0
  pressure_bar: 1.0
  timestep_fs: 2.0
  constraints: h-bonds
  tcoupl: v-rescale
  pcoupl: c-rescale
  pcoupltype: isotropic
  em_nsteps: 5000
  nvt_length_ps: 20.0
  npt_length_ps: 20.0
  production_length_ns: 0.05
  trajectory_interval_ps: 2.0

analysis:
  capabilities: [rmsd, rmsf, radius_of_gyration, sasa, interaction_persistence]

output:
  workspace: run_output

execution:
  resume: false
""")

    result = _run_cli(repo_root, ["md", "run", "amber/complex_only_project.yaml", "--nt", "8"], cwd=dst)
    assert result.returncode == 0, result.stderr

    workspace = dst / "amber" / "run_output"
    manifest_path = workspace / "run_manifest.json"
    assert manifest_path.exists()
    manifest = json.loads(manifest_path.read_text())
    assert manifest["command"] == "md_run"
    assert manifest["md_stage"]["stage_status"] == {
        "em": "completed", "nvt": "completed", "npt": "completed", "production": "completed",
    }
    assert (workspace / "prep" / "derived_receptor.pdb").exists()
    assert (workspace / "analysis" / "report.md").exists()


@pytest.mark.slow
@pytest.mark.workstation_md
def test_md_run_real_apo_example_end_to_end(repo_root, real_gmx_bin, tmp_path):
    """Same real end-to-end path, apo (protein-only) mode -- the other branch `run_md_workflow` can take."""

    if real_gmx_bin is None:
        pytest.skip("real gmx binary not available")

    src = repo_root / "examples" / "protein-only-apo"
    dst = tmp_path / "protein-only-apo"
    shutil.copytree(src, dst, ignore=shutil.ignore_patterns("run_output"))

    result = _run_cli(repo_root, ["md", "run", "project.yaml", "--nt", "8"], cwd=dst)
    assert result.returncode == 0, result.stderr

    workspace = dst / "run_output"
    manifest_path = workspace / "run_manifest.json"
    assert manifest_path.exists()
    manifest = json.loads(manifest_path.read_text())
    assert manifest["command"] == "md_run"
    assert manifest["md_stage"]["stage_status"] == {
        "em": "completed", "nvt": "completed", "npt": "completed", "production": "completed",
    }
    assert (workspace / "analysis" / "report.md").exists()
