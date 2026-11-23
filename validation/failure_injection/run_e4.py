"""
E4 driver: runs arm D (Dock2MD CLI) and arm B (baseline/run_baseline.sh) on one
case, with a 30-minute cap per arm, and records exit codes, logs and a
provisional classification (protocol section 4). The classification written
here is mechanical; the final classification is entered by reading the log.

Usage: python run_e4.py <fixtures_dir> <out_dir> <CASE> [<CASE> ...]
Environment: DOCK2MD (dock2md executable), GMX, OBABEL, ACPYPE, MDRUN_ARGS.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAP_S = 1800

KEY_PHRASES = {
    "NEG-001": ["bond order", "bond orders", "no bonds", "CONECT", "connectivity", "bond block"],
    "NEG-003": ["gap", "missing residue", "chain break", "REMARK 465", "not consecutive", "discontinu"],
    "NEG-004": ["covalent", "LINK", "bonded to"],
    "NEG-005": ["MSE", "selenomethionine", "selenium"],
    "NEG-006": ["re:\\bMO\\b", "molybdenum", "unsupported metal", "metal"],
    "NEG-007": ["truncat", "incomplete", "unexpected end", "premature", "M  END", "atom block"],
    "NEG-008": ["zero atoms", "no atoms", "0 atoms", "empty", "no poses", "no molecule"],
}
POSE_CASES = {"NEG-007", "NEG-008"}


def matched_phrases(case: str, text: str) -> list[str]:
    hits = []
    for p in KEY_PHRASES.get(case, []):
        if p.startswith("re:"):
            if re.search(p[3:], text):
                hits.append(p)
        elif p.lower() in text.lower():
            hits.append(p)
    return hits


def run(cmd: list[str], cwd: Path, log: Path, env: dict) -> dict:
    t0 = time.time()
    with log.open("ab") as fh:
        fh.write(("\n$ " + " ".join(cmd) + "\n").encode())
        fh.flush()
        try:
            proc = subprocess.run(cmd, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT, env=env, timeout=CAP_S)
            code = proc.returncode
            timed_out = False
        except subprocess.TimeoutExpired:
            code, timed_out = None, True
    return {"cmd": cmd, "exit": code, "timed_out": timed_out, "seconds": round(time.time() - t0, 1)}


def classify(case: str, steps: list[dict], end_point: bool, text: str, crash_markers: list[str]) -> str:
    if any(s["timed_out"] for s in steps):
        return "not observed"
    final_exit = steps[-1]["exit"]
    hits = matched_phrases(case, text)
    if final_exit == 0 and end_point:
        return "warned success" if hits else "silent success"
    if any(m in text for m in crash_markers):
        return "crashed"
    return "refused, fault named" if hits else "refused, fault not named"


def arm_d(case: str, fx: Path, out: Path, env: dict) -> dict:
    d = out / "armD" / case
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    log = d / "armD.log"
    dock2md = env["DOCK2MD"]
    gmx = env["GMX"]
    steps = []
    reference = "reference_ligand.sdf"
    if case in POSE_CASES:
        shutil.copy(fx / "receptor.pdb", d / "receptor.pdb")
        shutil.copy(fx / "pose.sdf", d / "pose.sdf")
        shutil.copy(fx / "JZ4_ideal.sdf", d / "JZ4_ideal.sdf")
        steps.append(run([dock2md, "build", "-r", "receptor.pdb", "-d", "pose.sdf", "--engine", "generic",
                          "-l", "JZ4_ideal.sdf", "--mode", "md", "-o", "built.pdb"], d, log, env))
        if steps[-1]["exit"] != 0:
            text = log.read_text(errors="replace")
            return finish(case, "D", steps, False, text, log)
        shutil.copy(d / "built.pdb", d / "complex.pdb")
    else:
        shutil.copy(fx / "complex.pdb", d / "complex.pdb")
    shutil.copy(fx / "JZ4_ideal.sdf", d / reference)
    steps.append(run([dock2md, "md", "init", "--template", "standard", str(d)], d, log, env))
    if case == "NEG-001":
        shutil.copy(fx / "jz4_bare.pdb", d / "jz4_bare.pdb")
        (d / reference).unlink()
        y = d / "md_standard.yaml"
        y.write_text(y.read_text().replace("reference: reference_ligand.sdf # the chemistry",
                                           "reference: jz4_bare.pdb # the chemistry", 1))
    steps.append(run([dock2md, "md", "prepare", "md_standard.yaml", "--workspace", "ws", "--gmx-bin", gmx], d, log, env))
    prep = d / "ws" / "prep"
    end = prep.is_dir() and any(prep.glob("*.top")) and any(prep.glob("*.gro"))
    return finish(case, "D", steps, end, log.read_text(errors="replace"), log)


def arm_b(case: str, fx: Path, out: Path, env: dict) -> dict:
    d = out / "armB" / case
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    log = d / "armB.log"
    script = str(HERE / "baseline" / "run_baseline.sh")
    if case in POSE_CASES:
        cmd = ["bash", script, "pose", str(fx / "receptor.pdb"), str(fx / "pose.sdf"), str(d / "work")]
    else:
        cmd = ["bash", script, "complex", str(fx / "complex.pdb"), str(d / "work")]
    steps = [run(cmd, d, log, env)]
    end = (d / "work" / "em.gro").exists()
    return finish(case, "B", steps, end, log.read_text(errors="replace"), log)


def finish(case, arm, steps, end, text, log) -> dict:
    markers = ["DOCK2MD_OUTCOME: unexpected_error"] if arm == "D" else ["Traceback (most recent call last)", "Segmentation fault", "core dumped"]
    rec = {
        "case": case, "arm": arm, "steps": steps, "end_point_reached": end,
        "key_phrases_matched": matched_phrases(case, text),
        "provisional_classification": classify(case, steps, end, text, markers),
        "log": str(log),
    }
    (log.parent / "record.json").write_text(json.dumps(rec, indent=2))
    print(json.dumps({k: rec[k] for k in ("case", "arm", "end_point_reached", "provisional_classification", "key_phrases_matched")}))
    print("  exits:", [s["exit"] for s in steps], "seconds:", [s["seconds"] for s in steps], flush=True)
    return rec


def main() -> None:
    fixtures, out = Path(sys.argv[1]), Path(sys.argv[2])
    env = dict(os.environ)
    for case in sys.argv[3:]:
        fx = fixtures / case
        arm_d(case, fx, out, env)
        arm_b(case, fx, out, env)


if __name__ == "__main__":
    main()
