"""Shared helpers for docs/validation/LAYER_VALIDATION_PROTOCOL_2026-11-13.md (parts A to E)."""
from __future__ import annotations

import hashlib
import json
import math
import os
import subprocess
import time
from pathlib import Path

WORKTREE = Path(__file__).resolve().parents[2]
ENV_BIN = Path.home() / "miniconda3/envs/dock2md/bin"
PY = str(ENV_BIN / "python")
DATA = Path("/mnt/d/Research_works/Dock2MD/Claude/redocking_external_2026-11-12")
SYSTEMS_DIR = Path("/mnt/d/Research_works/Dock2MD/Claude/liggrep_comparison_2026-11-12/dock2md")  # the 32 systems of EV-BENCH-301/302/303
RUN_TIMEOUT = 1500


def systems():
    return sorted(p.name for p in SYSTEMS_DIR.iterdir())


def paths(sid):
    src = DATA / "astex_diverse_set" / sid
    return dict(protein=src / f"{sid}_protein.pdb", crystal=src / f"{sid}_ligand.sdf", start=src / f"{sid}_ligand_start_conf.sdf")


def tool_env():
    env = dict(os.environ)
    env.update(PYTHONNOUSERSITE="1", PYTHONPATH=str(WORKTREE / "src"))
    extra = ":".join(str(Path.home() / x) for x in ("miniconda3/envs/smina_gnina/bin", "miniconda3/envs/rdock/bin",
                                                     "miniconda3/envs/autodock4/bin", "gnina_bin_link"))
    # other engines' environments are APPENDED, never prepended (the dock2md environment's tools win)
    env["PATH"] = "/usr/bin:" + str(ENV_BIN) + ":" + env.get("PATH", "") + ":" + extra
    return env


def check_tree():
    got = subprocess.run([PY, "-c", "import dock2md;print(dock2md.__file__)"], env=tool_env(),
                         capture_output=True, text=True).stdout.strip()
    if not got.startswith(str(WORKTREE / "src")):
        raise SystemExit(f"STOP: dock2md imported from {got}")
    return got


def run(cmd, cwd=None, timeout=RUN_TIMEOUT, log=None):
    t0 = time.time()
    try:
        p = subprocess.run(cmd, cwd=cwd, env=tool_env(), capture_output=True, text=True, timeout=timeout)
        rc, o, e = p.returncode, p.stdout, p.stderr
    except subprocess.TimeoutExpired as exc:
        rc, o, e = -9, exc.stdout or "", (exc.stderr or "") + "\nTIMEOUT"
    dt = time.time() - t0
    if log:
        Path(log).write_text(f"rc={rc}\n--stdout--\n{o}\n--stderr--\n{e}")
    return rc, o, e, dt


def outcome(rc, err):
    """succeeded / refused / crashed from the exit code and the DOCK2MD_OUTCOME marker (CLAUDE.md rule 0.8)."""
    if rc == 0:
        return "succeeded"
    if "DOCK2MD_OUTCOME: typed_error" in err:
        return "refused"
    return "crashed"


def exc_class(err):
    """The exception class named after `DOCK2MD_OUTCOME: typed_error` / `unexpected_error` (empty if absent)."""
    for ln in err.splitlines():
        if ln.startswith("DOCK2MD_OUTCOME:"):
            parts = ln.split()
            return parts[-1] if len(parts) >= 3 else ""
    return ""


def reason(err):
    lines = err.strip().splitlines()
    for ln in lines:
        if ln.startswith("ERROR"):
            return ln[:400]
    for ln in reversed(lines):
        if "Error" in ln:
            return ln[:300]
    return (err.strip().splitlines() or [""])[-1][:300]


def md5(path: Path):
    return hashlib.md5(Path(path).read_bytes()).hexdigest()


def sorted_lines_md5(path: Path):
    lines = sorted(Path(path).read_text().splitlines())
    return hashlib.md5("\n".join(lines).encode()).hexdigest()


def vina_scores(pdbqt: Path):
    return [float(l.split()[3]) for l in Path(pdbqt).read_text().splitlines() if l.startswith("REMARK VINA RESULT")]


def top_and_min_rmsd(crystal: Path, pose_sdf: Path):
    from spyrmsd import io, rmsd
    ref = io.loadmol(str(crystal)); ref.strip()
    vals = []
    for m in io.loadallmols(str(pose_sdf)):
        m.strip()
        vals.append(float(rmsd.symmrmsd(ref.coordinates, m.coordinates, ref.atomicnums, m.atomicnums,
                                        ref.adjacency_matrix, m.adjacency_matrix)))
    return vals


def export_sdf(pdbqt: Path, sdf: Path):
    rc, o, e, dt = run([PY, str(ENV_BIN / "mk_export.py"), str(pdbqt), "-s", str(sdf)])
    return rc == 0 and Path(sdf).exists()


def workflow_yaml(sid_paths, out_dir: Path, *, seed, box_block, poses=9, ranking_block="  enabled: false",
                  ligands=None, workers=1, extra_output="", receptor=None):
    """One shared workflow file text (schema_version 2) used by parts A, B and C."""
    return f"""meta:
  schema_version: 2
receptor: {receptor or sid_paths['protein']}
ligands: {ligands or sid_paths['start']}
ligand_preparation:
  enabled: false
docking:
  engine: vina
  exhaustiveness: 8
  num_modes: 9
  seed: {seed}
  box:
{box_block}
complex_generation:
  enabled: true
  poses_per_compound: {poses}
interactions:
  enabled: true
ranking:
{ranking_block}
output:
  interactions_csv: {out_dir}/interactions.csv
  final_ranking_csv: {out_dir}/final_ranking.csv
  run_manifest: {out_dir}/run_manifest.json
  keep_raw_docking_output: true{extra_output}
execution:
  workers: {workers}
  resume: auto
"""


def box_ligand_block(crystal):
    return f"""    autobox_ligand:
      enabled: true
      file: {crystal}
    padding: 4.0"""


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (c - h, c + h)


def frac(k, n):
    lo, hi = wilson(k, n)
    return f"{k}/{n} ({100 * k / n:.0f} %; {100 * lo:.0f} to {100 * hi:.0f})" if n else "0/0"
