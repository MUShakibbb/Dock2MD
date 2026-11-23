"""Evidence gate for #569: how often does Meeko receptor preparation fail, on which receptors, and is every success identical?

Phase 1: one sequential run on each of the 85 Astex receptors (classify ok/fail, template warning, md5).
Phase 2: for receptors that printed the template warning and succeeded, repeat until 20 runs in total (sequential).
Output: JSON lines in OUT; progress in OUT/progress.log. Sequential on purpose (upstream #351 concerns parallel processes).
"""
import hashlib, json, os, re, subprocess, sys, tempfile, time
from pathlib import Path

OUT = Path("/mnt/d/Research_works/Dock2MD/Claude/meeko_gate_2026-11-13")
OUT.mkdir(parents=True, exist_ok=True)
ASTEX = Path("/mnt/d/Research_works/Dock2MD/Claude/redocking_external_2026-11-12/astex_diverse_set")
PY = str(Path.home() / "miniconda3/envs/dock2md/bin/python")
MK = str(Path.home() / "miniconda3/envs/dock2md/bin/mk_prepare_receptor.py")
ENV = dict(os.environ, PYTHONNOUSERSITE="1")


def one(pdb):
    d = Path(tempfile.mkdtemp())
    t0 = time.time()
    p = subprocess.run([PY, MK, "--read_pdb", str(pdb), "-o", str(d / "rec"), "-p"], capture_output=True, text=True, env=ENV)
    text = p.stdout + "\n" + p.stderr
    rec = d / "rec.pdbqt"
    md5 = hashlib.md5(rec.read_bytes()).hexdigest() if (p.returncode == 0 and rec.exists()) else None
    last = [l for l in text.strip().splitlines() if l.strip()][-1][:160] if text.strip() else ""
    for f in d.glob("*"):
        f.unlink()
    d.rmdir()
    return dict(rc=p.returncode, warn=bool(re.search(r"not in residue_templates", text)), md5=md5, last=last,
                hydrogen_error=("H positions but deleted" in text or "Range Error" in text), secs=round(time.time() - t0, 1))


def log(msg):
    with open(OUT / "progress.log", "a") as f:
        f.write(f"{time.strftime('%H:%M:%S')} {msg}\n")


ids = sorted(p.name for p in ASTEX.iterdir() if p.is_dir())
phase1 = {}
for sid in ids:
    r = one(ASTEX / sid / f"{sid}_protein.pdb")
    phase1[sid] = r
    log(f"p1 {sid} rc={r['rc']} warn={r['warn']} h_err={r['hydrogen_error']}")
(OUT / "phase1.json").write_text(json.dumps(phase1, indent=1))
cands = [s for s, r in phase1.items() if r["warn"] and r["rc"] == 0]
log(f"candidates (warning and success): {len(cands)}: {cands}")
phase2 = {}
for sid in cands:
    runs = [phase1[sid]]
    for _ in range(19):
        runs.append(one(ASTEX / sid / f"{sid}_protein.pdb"))
    phase2[sid] = runs
    fails = sum(1 for r in runs if r["rc"] != 0)
    md5s = {r["md5"] for r in runs if r["md5"]}
    log(f"p2 {sid}: {fails} failures of {len(runs)}; distinct md5 among successes: {len(md5s)}")
    (OUT / "phase2.json").write_text(json.dumps(phase2, indent=1))
log("done")
