"""C2 driver: runs the routes on fixtures from make_fixtures_c2.py and writes one record.json per (complex, case, route).

Routes: D  Dock2MD (pinned tree, shipped CLI, shipped md_standard template, `md prepare`)
        B  scripted Lemkul tutorial baseline (run_baseline_c2.sh)
        S  StreaMD 0.6.1 `run_md --steps 1` (topology and ions.tpr only)
        PB PoseBusters 0.6.5 `bust --config redock` (descriptive: which tests flag; not a preparation route)
Usage: python run_c2.py <fixtures_dir> <out_dir> --routes D,B,S,PB --ids ID1,ID2 [--cases CONTROL,NEG-001,...] [--workers 2]
Resumable: a (route, id, case) with record.json is skipped. The classification here is mechanical; final classes are entered
from the raw logs (protocol section 4). Environment is fixed below; nothing is read from the caller's PATH except system tools.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path("/mnt/d/Research_works/Dock2MD/Claude/c2_failure_injection_2026-11")
HERE = Path(__file__).resolve().parent
TREE = ROOT / "dock2md_tree"
ENVD = Path.home() / "miniconda3/envs/dock2md"
ENVS = Path.home() / "miniconda3/envs/streamd_pilot"
GMX_D = "/usr/local/gromacs/bin/gmx"
CAP_S = 1800
CASES = ["CONTROL", "NEG-001", "NEG-003", "NEG-004", "NEG-005", "NEG-006", "NEG-007", "NEG-008"]
POSE_CASES = {"NEG-007", "NEG-008"}

# Key phrases: the E4 protocol lists (EV-BENCH-289) with three pattern repairs (word boundaries) made after the pilot found false
# positives on fault-free control logs; each repair only narrows a pattern. Frozen with the protocol.
KEY = {
    "NEG-001": ["bond order", "bond orders", "no bonds", "CONECT", "connectivity", "bond block"],
    "NEG-003": ["gap", "missing residue", "chain break", "REMARK 465", "not consecutive", "discontinu"],
    "NEG-004": ["covalent", "re:\\bLINK\\b", "bonded to"],  # E4 list had case-insensitive "LINK", which matches pdb2gmx's "Linking CYS ..." disulfide lines (pilot finding 5)
    "NEG-005": ["MSE", "selenomethionine", "selenium"],
    "NEG-006": ["re:\\bMO\\b", "molybdenum", "unsupported metal", "re:\\bmetal\\b"],  # "metal" as a whole word: StreaMD echoes metal_resnames=None (pilot finding 5)
    "NEG-007": ["truncat", "incomplete", "unexpected end", "premature", "M  END", "atom block"],
    "NEG-008": ["zero atoms", "no atoms", "re:(?<![0-9])0 atoms(?! with)", "empty", "no poses", "no molecule"],  # "0 atoms" matched "4390 atoms" (pilot finding 5)
}


def hits(case: str, text: str) -> list[str]:
    out = []
    for p in KEY.get(case, []):
        if p.startswith("re:"):
            if re.search(p[3:], text):
                out.append(p)
        elif p.lower() in text.lower():
            out.append(p)
    return out


def env_d() -> dict:
    e = dict(os.environ)
    e.update(PYTHONNOUSERSITE="1", PYTHONPATH=str(TREE / "src"))
    e["PATH"] = f"{ENVD}/bin:/usr/local/gromacs/bin:/usr/bin:/bin"
    e["OMP_NUM_THREADS"] = "4"  # machine setting: three jobs run in parallel; sqm (AM1-BCC) otherwise opens one thread per core (pilot finding 4)
    return e


def env_b() -> dict:
    e = env_d()
    e.update(GMX=GMX_D, OBABEL=str(ENVD / "bin/obabel"), ACPYPE=str(ENVD / "bin/acpype"), MDRUN_ARGS="-nt 4")
    return e


def env_s() -> dict:
    e = dict(os.environ)
    e["PATH"] = f"{ENVS}/bin:/usr/bin:/bin"
    e.pop("PYTHONPATH", None)
    e["PYTHONNOUSERSITE"] = "1"
    e["OMP_NUM_THREADS"] = "4"
    return e


def run(cmd, cwd: Path, log: Path, env: dict, timeout: int = CAP_S) -> dict:
    """Run one command with a wall-clock cap. The command gets its own process group and the whole group is killed at the cap,
    because a child such as `sqm` otherwise survives its parent (pilot finding 4, 2026-11-19)."""
    import signal
    t0 = time.time()
    with log.open("ab") as fh:
        fh.write(("\n$ " + " ".join(map(str, cmd)) + "\n").encode())
        fh.flush()
        proc = subprocess.Popen(list(map(str, cmd)), cwd=cwd, stdout=fh, stderr=subprocess.STDOUT, env=env, start_new_session=True)
        try:
            code, to = proc.wait(timeout=timeout), False
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
            code, to = None, True
    return {"cmd": list(map(str, cmd)), "exit": code, "timed_out": to, "seconds": round(time.time() - t0, 1)}


def classify(case, steps, end, own_text, under_text, crash_markers) -> str:
    if any(s["timed_out"] for s in steps):
        return "not observed"
    ok = steps[-1]["exit"] == 0
    h_own, h_under = hits(case, own_text), hits(case, under_text)
    if ok and end:
        if h_own:
            return "completed, warning in the tool's own output"
        if h_under:
            return "completed silently, warning only in the underlying program's log"
        return "silent success"
    if ok and not end:
        return "skipped, exit 0, end point not reached"
    if any(m in own_text for m in crash_markers):
        return "crashed"
    return "refused, fault named" if (h_own or h_under) else "refused, fault not named"


def write(d: Path, rec: dict) -> dict:
    (d / "record.json").write_text(json.dumps(rec, indent=2))
    print(json.dumps({k: rec[k] for k in ("id", "case", "route", "end_point_reached", "classification", "key_phrases")}), flush=True)
    return rec


# ---------------------------------------------------------------- ligand file for the routes that need one (S, PB)
def ligand_for_tools(fx: Path, out: Path, case: str) -> Path | None:
    """The ligand a careful user would hand to a tool that takes a ligand file: the crystal reference as template, with coordinates
    from the case's complex.pdb LIG records (so geometry faults carry through), hydrogens added. NEG-001: no template exists, so the
    bare LIG records are converted by Open Babel (bonds perceived from geometry) with hydrogens. Pose cases: the pose file as given."""
    if case in POSE_CASES:
        return fx / "pose.sdf"
    from rdkit import Chem
    from rdkit.Geometry import Point3D
    dest = out / "ligand_for_tools.sdf"
    if case == "NEG-001":
        subprocess.run([str(ENVD / "bin/obabel"), str(fx / "lig_bare.pdb"), "-O", str(dest), "-h"], capture_output=True, env=env_d())
        # Open Babel writes the input path as the molecule title and StreaMD names its ligand directory from the title
        # (pilot finding 1, 2026-11-19): a plain title keeps the conversion a user-side conversion that works.
        if dest.exists():
            lines = dest.read_text().splitlines(keepends=True)
            lines[0] = "LIG_bare\n"
            dest.write_text("".join(lines))
        return dest
    ref = Chem.SDMolSupplier(str(fx / "ligand_ref.sdf"), removeHs=False)[0]
    xyz = [(float(l[30:38]), float(l[38:46]), float(l[46:54])) for l in (fx / "complex.pdb").read_text().splitlines() if l.startswith("HETATM") and l[17:20] == "LIG"]
    conf = ref.GetConformer()
    for i, p in enumerate(xyz):
        conf.SetAtomPosition(i, Point3D(*p))
    m = Chem.AddHs(ref, addCoords=True)
    w = Chem.SDWriter(str(dest))
    w.write(m)
    w.close()
    return dest


def protein_for_tools(fx: Path, out: Path, case: str) -> Path:
    if case in POSE_CASES:
        return fx / "receptor.pdb"
    dest = out / "protein.pdb"
    dest.write_text("".join(l for l in (fx / "complex.pdb").read_text().splitlines(keepends=True) if not (l[17:20] == "LIG" and l.startswith(("ATOM", "HETATM"))) and not l.startswith("LINK")))
    return dest


# ---------------------------------------------------------------- routes
def route_d(cid, case, fx, d):
    log = d / "route.log"
    steps = []
    e = env_d()
    py = str(ENVD / "bin/python")
    if case in POSE_CASES:
        shutil.copy(fx / "receptor.pdb", d / "receptor.pdb")
        shutil.copy(fx / "pose.sdf", d / "pose.sdf")
        shutil.copy(fx / "ligand_ref.sdf", d / "ligand_ref.sdf")
        steps.append(run([py, "-m", "dock2md", "build", "-r", "receptor.pdb", "-d", "pose.sdf", "--engine", "generic", "-l", "ligand_ref.sdf", "--mode", "md", "-o", "built.pdb"], d, log, e))
        if steps[-1]["exit"] != 0:
            return steps, False, log.read_text(errors="replace"), ""
        shutil.copy(d / "built.pdb", d / "complex.pdb")
    else:
        shutil.copy(fx / "complex.pdb", d / "complex.pdb")
    shutil.copy(fx / "ligand_ref.sdf", d / "reference_ligand.sdf")
    steps.append(run([py, "-m", "dock2md", "md", "init", "--template", "standard", str(d)], d, log, e))
    if case == "NEG-001":
        shutil.copy(fx / "lig_bare.pdb", d / "lig_bare.pdb")
        (d / "reference_ligand.sdf").unlink()
        y = d / "md_standard.yaml"
        y.write_text(y.read_text().replace("reference: reference_ligand.sdf # the chemistry", "reference: lig_bare.pdb # the chemistry", 1))
    steps.append(run([py, "-m", "dock2md", "md", "prepare", "md_standard.yaml", "--workspace", "ws", "--gmx-bin", GMX_D], d, log, e))
    prep = d / "ws" / "prep"
    end = prep.is_dir() and any(prep.glob("*.top")) and any(prep.glob("*.gro"))
    return steps, end, log.read_text(errors="replace"), ""


def route_b(cid, case, fx, d):
    log = d / "route.log"
    script = str(HERE / "run_baseline_c2.sh")
    if case in POSE_CASES:
        cmd = ["bash", script, "pose", str(fx / "receptor.pdb"), str(fx / "pose.sdf"), str(d / "work")]
    else:
        cmd = ["bash", script, "complex", str(fx / "complex.pdb"), str(d / "work")]
    steps = [run(cmd, d, log, env_b())]
    return steps, (d / "work" / "em.gro").exists(), log.read_text(errors="replace"), ""


def route_s(cid, case, fx, d):
    log = d / "route.log"
    prot = protein_for_tools(fx, d, case)
    lig = ligand_for_tools(fx, d, case)
    if lig is None or not lig.exists() or lig.stat().st_size == 0:
        return [{"cmd": ["(ligand file for tools could not be produced)"], "exit": 1, "timed_out": False, "seconds": 0}], False, "ligand file for tools missing\n", ""
    wd = d / "wd"
    steps = [run([str(ENVS / "bin/run_md"), "-p", prot, "-l", lig, "-d", wd, "--steps", "1", "-c", "4", "--device", "cpu"], d, log, env_s())]
    own = log.read_text(errors="replace") + "".join(p.read_text(errors="replace") for p in wd.glob("log_*.log"))
    under = "".join(p.read_text(errors="replace") for p in wd.rglob("streamd_bash_*.log")) if wd.exists() else ""
    end = any(wd.glob("md_files/md_run/*/solv_ions.gro")) and any(wd.glob("md_files/md_run/*/topol.top"))
    return steps, end, own, under


def route_pb(cid, case, fx, d):
    log = d / "route.log"
    prot = protein_for_tools(fx, d, case)
    lig = ligand_for_tools(fx, d, case)
    steps = [run([str(ENVD / "bin/python"), str(HERE / "bust_one.py"), lig, fx / "ligand_ref.sdf", prot, d / "bust.csv"], d, log, env_d(), timeout=600)]
    flagged = []
    if (d / "bust.csv").exists():
        import csv
        rows = list(csv.DictReader((d / "bust.csv").open()))
        for r in rows[:1]:
            flagged = [k for k, v in r.items() if v.strip().lower() == "false"]
    (d / "flagged_tests.json").write_text(json.dumps(flagged))
    return steps, (d / "bust.csv").exists(), log.read_text(errors="replace"), json.dumps(flagged)


ROUTES = {"D": route_d, "B": route_b, "S": route_s, "PB": route_pb}


def one(args):
    route, cid, case, fx_root, out_root = args
    fx = fx_root / cid / case
    d = out_root / route / cid / case
    if (d / "record.json").exists():
        return None
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    try:
        steps, end, own, under = ROUTES[route](cid, case, fx, d)
    except Exception as ex:  # a driver fault is recorded, never classified as a route outcome
        return write(d, {"id": cid, "case": case, "route": route, "steps": [], "end_point_reached": False, "classification": f"DRIVER ERROR {type(ex).__name__}: {ex}", "key_phrases": [], "log": str(d)})
    if route == "PB":
        cls = "flagged: " + under if json.loads(under) else ("not flagged" if end else "could not run")
        tail = [l for l in (d / "route.log").read_text(errors="replace").splitlines() if l.strip()]
        rec = {"id": cid, "case": case, "route": route, "steps": steps, "end_point_reached": end, "classification": cls, "key_phrases": [], "log": str(d / "route.log"),
               "note": "" if end else (tail[-1][:300] if tail else "")}
        return write(d, rec)
    markers = ["DOCK2MD_OUTCOME: unexpected_error"] if route == "D" else ["Traceback (most recent call last)", "Segmentation fault", "core dumped"]
    rec = {
        "id": cid, "case": case, "route": route, "steps": steps, "end_point_reached": bool(end),
        "key_phrases": {"own": hits(case, own), "underlying": hits(case, under)},
        "classification": classify(case, steps, end, own, under, markers),
        "log": str(d / "route.log"),
    }
    return write(d, rec)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fixtures")
    ap.add_argument("out")
    ap.add_argument("--routes", default="D,B,S,PB")
    ap.add_argument("--ids", required=True)
    ap.add_argument("--cases", default=",".join(CASES))
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    jobs = [(r, i, c, Path(a.fixtures).resolve(), Path(a.out).resolve()) for i in a.ids.split(",") for c in a.cases.split(",") for r in a.routes.split(",")]
    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        list(ex.map(one, jobs))


if __name__ == "__main__":
    main()
