#!/usr/bin/env python3
"""Real-tool verification on merged main 678f83cf: `dock2md run` and `dock2md dock` (DD-500 + DD-501)."""
from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

TREE = Path("/home/mushakibbb/Gromacs/wt-phase3-678f83cf")
OUT_ROOT = Path("/mnt/d/Research_works/Dock2MD/Claude/pre050_verify_678f83cf_2026-11-20")
PY = "/home/mushakibbb/miniconda3/envs/dock2md/bin/python"
REC = TREE / "examples/protein-ligand-basic/receptor.pdb"


def _env() -> dict[str, str]:
    e = dict(os.environ)
    e["PYTHONPATH"] = str(TREE / "src")
    e["PYTHONNOUSERSITE"] = "1"
    # Keep /usr/bin ahead of dock2md env's broken vina symlink
    e["PATH"] = "/usr/bin:/home/mushakibbb/miniconda3/envs/dock2md/bin:/usr/local/gromacs/bin:/bin"
    return e


def _sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def _read_csv(p: Path) -> list[dict]:
    with p.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def main() -> None:
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    smi = OUT_ROOT / "test_ligs.smi"
    smi.write_text("CC(F)Cl\tUNSPEC_CHIRAL\nC[C@H](F)Cl\tSPEC_CHIRAL\n", encoding="utf-8")

    rec_sha = _sha256(REC)
    smi_sha = _sha256(smi)

    dock2md_file = subprocess.check_output(
        [PY, "-c", "import dock2md; print(dock2md.__file__)"], env=_env(), text=True
    ).strip()
    git_sha = subprocess.check_output(
        ["git", "-C", str(TREE), "rev-parse", "HEAD"], text=True
    ).strip()

    results = {
        "dock2md_sha": git_sha,
        "dock2md_file": dock2md_file,
        "receptor_sha256": rec_sha,
        "ligands_sha256": smi_sha,
    }

    # 1. real_run (--undefined-stereo refuse)
    run_dir = OUT_ROOT / "real_run"
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True)
    cmd_run = [
        PY, "-m", "dock2md", "run",
        "-r", str(REC), "--ligands", str(smi),
        "--box-center", "20", "-15", "-10", "--box-size", "16", "16", "16",
        "--score-threshold", "0.0",
        "--n-conformers", "1",
        "--undefined-stereo", "refuse",
        "-o", str(run_dir / "interactions.csv"),
    ]
    p_run = subprocess.run(cmd_run, env=_env(), capture_output=True, text=True)
    assert p_run.returncode == 0, f"real_run failed: {p_run.stderr}"
    m_run = json.loads((run_dir / "run_manifest.json").read_text())
    prov_run = (run_dir / "PROVENANCE.md").read_text()
    sum_run = {r["identifier"]: r for r in _read_csv(run_dir / "interactions.summary.csv")}
    assert m_run["command"] == "run"
    assert m_run["run_stage"]["effective_configuration"]["undefined_stereo"] == "refuse"
    ui_run = m_run["run_stage"]["input_provenance"]["user_inputs"]
    assert ui_run["receptor"]["sha256"] == rec_sha
    assert ui_run["ligands"]["sha256"] == smi_sha
    assert rec_sha in prov_run and smi_sha in prov_run
    assert sum_run["UNSPEC_CHIRAL"]["status"] == "failed"
    assert sum_run["UNSPEC_CHIRAL"]["exception_type"] == "LigandPreparationError"
    assert sum_run["SPEC_CHIRAL"]["status"] == "ok"
    results["real_run"] = {
        "exit": p_run.returncode,
        "command": m_run["command"],
        "undefined_stereo": m_run["run_stage"]["effective_configuration"]["undefined_stereo"],
        "input_sha256_verified": True,
        "unspec_status": sum_run["UNSPEC_CHIRAL"]["status"],
        "unspec_exception": sum_run["UNSPEC_CHIRAL"]["exception_type"],
        "spec_status": sum_run["SPEC_CHIRAL"]["status"],
    }

    # 2. real_dock_refuse (--undefined-stereo refuse)
    dock_ref_dir = OUT_ROOT / "real_dock_refuse"
    if dock_ref_dir.exists():
        shutil.rmtree(dock_ref_dir)
    cmd_dock_ref = [
        PY, "-m", "dock2md", "dock",
        "-r", str(REC), "--ligands", str(smi),
        "--box-center", "20", "-15", "-10", "--box-size", "16", "16", "16",
        "--score-threshold", "0.0",
        "--n-conformers", "1",
        "--undefined-stereo", "refuse",
        "-o", str(dock_ref_dir),
    ]
    p_dr = subprocess.run(cmd_dock_ref, env=_env(), capture_output=True, text=True)
    assert p_dr.returncode == 0, f"real_dock_refuse failed: {p_dr.stderr}"
    m_dr = json.loads((dock_ref_dir / "run_manifest.json").read_text())
    prov_dr = (dock_ref_dir / "PROVENANCE.md").read_text()
    sum_dr = {r["identifier"]: r for r in _read_csv(dock_ref_dir / "docking_summary.summary.csv")}
    assert m_dr["command"] == "dock"
    assert m_dr["run_stage"]["effective_configuration"]["undefined_stereo"] == "refuse"
    ui_dr = m_dr["run_stage"]["input_provenance"]["user_inputs"]
    assert ui_dr["receptor"]["sha256"] == rec_sha
    assert ui_dr["ligands"]["sha256"] == smi_sha
    assert rec_sha in prov_dr and smi_sha in prov_dr
    assert sum_dr["UNSPEC_CHIRAL"]["status"] == "failed"
    assert sum_dr["UNSPEC_CHIRAL"]["exception_type"] == "LigandPreparationError"
    assert sum_dr["SPEC_CHIRAL"]["status"] == "docked"
    results["real_dock_refuse"] = {
        "exit": p_dr.returncode,
        "command": m_dr["command"],
        "undefined_stereo": m_dr["run_stage"]["effective_configuration"]["undefined_stereo"],
        "input_sha256_verified": True,
        "unspec_status": sum_dr["UNSPEC_CHIRAL"]["status"],
        "unspec_exception": sum_dr["UNSPEC_CHIRAL"]["exception_type"],
        "spec_status": sum_dr["SPEC_CHIRAL"]["status"],
    }

    # 3. real_dock_warn (--undefined-stereo warn, default)
    dock_warn_dir = OUT_ROOT / "real_dock_warn"
    if dock_warn_dir.exists():
        shutil.rmtree(dock_warn_dir)
    cmd_dock_warn = [
        PY, "-m", "dock2md", "dock",
        "-r", str(REC), "--ligands", str(smi),
        "--box-center", "20", "-15", "-10", "--box-size", "16", "16", "16",
        "--score-threshold", "0.0",
        "--n-conformers", "1",
        "--undefined-stereo", "warn",
        "-o", str(dock_warn_dir),
    ]
    p_dw = subprocess.run(cmd_dock_warn, env=_env(), capture_output=True, text=True)
    assert p_dw.returncode == 0, f"real_dock_warn failed: {p_dw.stderr}"
    m_dw = json.loads((dock_warn_dir / "run_manifest.json").read_text())
    prov_dw = (dock_warn_dir / "PROVENANCE.md").read_text()
    sum_dw = {r["identifier"]: r for r in _read_csv(dock_warn_dir / "docking_summary.summary.csv")}
    assert m_dw["command"] == "dock"
    assert m_dw["run_stage"]["effective_configuration"]["undefined_stereo"] == "warn"
    ui_dw = m_dw["run_stage"]["input_provenance"]["user_inputs"]
    assert ui_dw["receptor"]["sha256"] == rec_sha
    assert ui_dw["ligands"]["sha256"] == smi_sha
    assert rec_sha in prov_dw and smi_sha in prov_dw
    assert sum_dw["UNSPEC_CHIRAL"]["status"] == "docked"
    assert sum_dw["SPEC_CHIRAL"]["status"] == "docked"
    warn_text = p_dw.stderr + "\n" + p_dw.stdout
    warn_logged = "1 stereocentre(s) and 0 double bond(s) unspecified" in warn_text
    results["real_dock_warn"] = {
        "exit": p_dw.returncode,
        "command": m_dw["command"],
        "undefined_stereo": m_dw["run_stage"]["effective_configuration"]["undefined_stereo"],
        "input_sha256_verified": True,
        "dd480_warning_logged": warn_logged,
        "unspec_status": sum_dw["UNSPEC_CHIRAL"]["status"],
        "spec_status": sum_dw["SPEC_CHIRAL"]["status"],
    }

    (OUT_ROOT / "verify_summary.json").write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
