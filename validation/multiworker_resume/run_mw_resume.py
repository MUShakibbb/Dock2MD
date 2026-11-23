"""Study N2 driver: Multi-worker, multi-cycle SIGKILL resume + DD-492 + DD-493 + DD-494.

Protocol: docs/validation/MULTIWORKER_RESUME_AND_PROVENANCE_PROTOCOL_2026-11-18.md

Usage:
    PYTHONNOUSERSITE=1 PYTHONPATH=<WT>/src python validation/multiworker_resume/run_mw_resume.py \
        --out-dir <new dir> [--n-lig 24]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import random
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
LAYER_DIR = REPO_ROOT / "validation" / "layer_validation"
sys.path.insert(0, str(LAYER_DIR))

import common as c  # noqa: E402
import run_B as rb  # noqa: E402

RECEPTOR_SID = "1TOW_CRZ"


def sha256_tree(root: Path) -> dict[str, str]:
    out = {}
    for p in sorted(root.rglob("*")):
        if p.is_file():
            h = hashlib.sha256()
            with open(p, "rb") as fh:
                for chunk in iter(lambda: fh.read(1 << 20), b""):
                    h.update(chunk)
            out[str(p.relative_to(root))] = h.hexdigest()
    return out


def tail_newline_ok(path: Path) -> bool | None:
    if not path.exists():
        return None
    data = path.read_bytes()
    if len(data) == 0:
        return True
    return data.endswith(b"\n")


def write_wf(d: Path, lib: Path, *, seed: int = 101, workers: int = 1, poses: int = 3, ranking: bool = True) -> Path:
    p = c.paths(RECEPTOR_SID)
    ranking_block = rb.RANKING_BLOCK.format(ref=p["crystal"]) if ranking else "  enabled: false"
    txt = c.workflow_yaml(
        p, d / "out", seed=seed, box_block=c.box_ligand_block(p["crystal"]),
        poses=poses, ranking_block=ranking_block, ligands=lib, workers=workers,
    )
    cfg = d / "workflow.yaml"
    cfg.write_text(txt)
    (d / "out").mkdir(parents=True, exist_ok=True)
    return cfg


def summary_rows(out_dir: Path) -> int:
    f = out_dir / "interactions.summary.csv"
    try:
        lines = f.read_text(encoding="utf-8", errors="replace").splitlines()
        return max(0, len(lines) - 1)
    except OSError:
        return 0


def run_cmd(cmd: list[str], cwd: Path, log_path: Path, timeout: int = 1200) -> dict:
    rc, o, e, dt = c.run(cmd, cwd=cwd, timeout=timeout, log=log_path)
    full = o + "\n" + e
    return {
        "cmd": " ".join(cmd),
        "rc": rc,
        "cls": c.outcome(rc, full),
        "exc_class": "" if rc == 0 else c.exc_class(full),
        "elapsed": round(dt, 2),
        "reason": "" if rc == 0 else c.reason(full),
    }


def kill_at_rows(
    cmd: list[str], cwd: Path, out_dir: Path, k: int, log_path: Path,
    timeout: int = 1200, *, wait_fresh_overwrite: bool = False,
) -> dict:
    launch_ts = time.time()
    saw_fresh = not wait_fresh_overwrite
    prov_file = out_dir / "interactions.run_provenance.json"
    log_f = open(log_path, "w", encoding="utf-8")
    p = subprocess.Popen(cmd, cwd=cwd, env=c.tool_env(), stdout=log_f, stderr=log_f, start_new_session=True)
    t0 = time.time()
    killed = False
    timed_out = False
    while p.poll() is None:
        if (time.time() - t0) >= timeout:
            os.killpg(os.getpgid(p.pid), signal.SIGKILL)
            timed_out = True
            killed = True
            break
        if wait_fresh_overwrite and not saw_fresh:
            if not (out_dir / "run_manifest.json").exists() and prov_file.exists() and prov_file.stat().st_mtime > launch_ts:
                saw_fresh = True
        if saw_fresh and summary_rows(out_dir) >= k:
            os.killpg(os.getpgid(p.pid), signal.SIGKILL)
            killed = True
            break
        time.sleep(0.05)
    rc = p.wait()
    log_f.close()
    rows = summary_rows(out_dir)
    return {
        "target_k": k,
        "killed": killed,
        "timed_out": timed_out,
        "saw_fresh_overwrite_start": saw_fresh,
        "proc_rc": rc,
        "elapsed_to_kill": round(time.time() - t0, 2),
        "rows_at_kill": rows,
        "manifest_present": (out_dir / "run_manifest.json").exists(),
        "summary_tail_newline": tail_newline_ok(out_dir / "interactions.summary.csv"),
        "interactions_tail_newline": tail_newline_ok(out_dir / "interactions.csv"),
        "coordinates_tail_newline": tail_newline_ok(out_dir / "interactions.coordinates.csv"),
        "ranking_state_tail_newline": tail_newline_ok(out_dir / "interactions.ranking_state.jsonl"),
    }


def run_multicycle(d: Path, lib: Path, *, workers: int, ks: list[int], tag: str) -> dict:
    d.mkdir(parents=True, exist_ok=True)
    cfg = write_wf(d, lib, seed=101, workers=workers, poses=3, ranking=True)
    base_cmd = [c.PY, "-m", "dock2md", "run", "--config", str(cfg)]
    cycles = []
    for idx, k in enumerate(ks, start=1):
        kill_rec = kill_at_rows(base_cmd, d, d / "out", k, d / f"kill_{idx}_k{k}.log")
        cycles.append({"cycle": idx, **kill_rec})
    final_res = run_cmd(base_cmd, d, d / "resume_final.log")
    return {
        "tag": tag,
        "workers": workers,
        "target_ks": ks,
        "cycles": cycles,
        "final": final_res,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--n-lig", type=int, default=24)
    ap.add_argument("--n-sub", type=int, default=6)
    a = ap.parse_args()

    if a.out_dir.exists() and any(a.out_dir.iterdir()):
        print(f"REFUSED: {a.out_dir} exists and is not empty; use a new directory.", file=sys.stderr)
        return 2

    dock2md_file = c.check_tree()
    src_diff = subprocess.run(
        ["git", "diff", "6d2b94f283eb90c2096c3a415abf8de9fab732ae", "--stat", "--", "src"],
        cwd=REPO_ROOT, capture_output=True, text=True,
    ).stdout.strip()
    if src_diff:
        print(f"REFUSED: src/ differs from 6d2b94f2:\n{src_diff}", file=sys.stderr)
        return 2
    a.out_dir.mkdir(parents=True, exist_ok=True)
    print("dock2md from:", dock2md_file, flush=True)

    def _save_rec():
        (a.out_dir / "mw_resume_record.json").write_text(json.dumps(record, indent=2))

    lib24, ids24 = rb.build_library(a.n_lig, a.out_dir)
    sub_dir = a.out_dir / "sub6"
    sub_dir.mkdir()
    lib6, ids6 = rb.build_library(a.n_sub, sub_dir)

    rng = random.Random(20261118)
    if a.n_lig >= 24:
        ks = [rng.randint(4, 6), rng.randint(10, 12), rng.randint(16, 18)]
    else:
        step = max(1, a.n_lig // 4)
        ks = [step, 2 * step, min(a.n_lig - 1, 3 * step)]

    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True).stdout.strip()
    dirty = bool(subprocess.run(["git", "status", "--porcelain", "--", "src"], cwd=REPO_ROOT, capture_output=True, text=True).stdout.strip())
    record: dict = {
        "study": "N2: multi-worker, multi-cycle SIGKILL resume + DD-492 + DD-493 + DD-494",
        "tree_sha": head,
        "src_dirty": dirty,
        "dock2md_file": dock2md_file,
        "python": sys.version.split()[0],
        "receptor": RECEPTOR_SID,
        "library_n": len(ids24),
        "library_ids": ids24,
        "sub_library_ids": ids6,
        "prng_seed": 20261118,
        "target_ks": ks,
        "arms": {},
    }

    # --- Arm N2-G: Uninterrupted baselines ---
    print("=== Arm N2-G: baselines (W1_U1, W1_U2, W4_U1, W4_U2)", flush=True)
    for tag, w in (("W1_U1", 1), ("W1_U2", 1), ("W4_U1", 4), ("W4_U2", 4)):
        d = a.out_dir / tag
        d.mkdir()
        cfg = write_wf(d, lib24, seed=101, workers=w, poses=3, ranking=True)
        res = run_cmd([c.PY, "-m", "dock2md", "run", "--config", str(cfg)], d, d / f"cmd_{tag}.log")
        record["arms"][tag] = res
        _save_rec()
        print(f"  {tag}: cls={res['cls']} rc={res['rc']} {res['elapsed']}s", flush=True)

    # --- Arm N2-A: Multi-cycle SIGKILL + resume ---
    print(f"=== Arm N2-A: multi-cycle SIGKILL (ks={ks})", flush=True)
    for tag, w in (("W4_MC_rep1", 4), ("W4_MC_rep2", 4), ("W1_MC", 1)):
        res = run_multicycle(a.out_dir / tag, lib24, workers=w, ks=ks, tag=tag)
        record["arms"][tag] = res
        _save_rec()
        print(f"  {tag}: kills={[x['rows_at_kill'] for x in res['cycles']]} final={res['final']['cls']} rc={res['final']['rc']}", flush=True)

    # --- Arm N2-B: Synthetic truncated-tail integrity (DD-492) ---
    print("=== Arm N2-B: synthetic truncated-tail checks (DD-492)", flush=True)

    def _base_intact(base_dir: Path) -> bool:
        od = base_dir / "out"
        req = (
            "interactions.summary.csv",
            "interactions.csv",
            "interactions.coordinates.csv",
            "interactions.ranking_state.jsonl",
        )
        if not all((od / fn).exists() and tail_newline_ok(od / fn) for fn in req):
            return False
        s_rows = summary_rows(od)
        r_lines = len((od / "interactions.ranking_state.jsonl").read_text(encoding="utf-8").splitlines())
        return s_rows > 0 and s_rows == r_lines

    k_base = ks[1]
    b_base = a.out_dir / "N2B_base"
    b_kill = {}
    for attempt in (1, 2):
        if b_base.exists():
            shutil.rmtree(b_base)
        b_base.mkdir()
        b_cfg = write_wf(b_base, lib24, seed=101, workers=4, poses=3, ranking=True)
        b_kill = kill_at_rows([c.PY, "-m", "dock2md", "run", "--config", str(b_cfg)], b_base, b_base / "out", k_base, b_base / f"kill_{attempt}.log")
        b_kill["attempt"] = attempt
        b_kill["base_intact"] = _base_intact(b_base)
        if b_kill["base_intact"]:
            break
    if not b_kill.get("base_intact"):
        raise RuntimeError(f"N2B_base failed intact-tail precondition after 2 attempts: {b_kill}")
    b_results = {"base_kill": b_kill, "cases": {}}
    trunc_specs = [
        ("B1_summary_midrow", "interactions.summary.csv", "midrow"),
        ("B2_summary_no_newline", "interactions.summary.csv", "no_newline"),
        ("B3_interactions_midrow", "interactions.csv", "midrow"),
        ("B4_coordinates_midrow", "interactions.coordinates.csv", "midrow"),
        ("B5_ranking_state_midline", "interactions.ranking_state.jsonl", "midrow"),
    ]
    for case_name, fname, mode in trunc_specs:
        cd = a.out_dir / case_name
        shutil.copytree(b_base, cd)
        target = cd / "out" / fname
        orig_lines = target.read_bytes().splitlines(keepends=True)
        if len(orig_lines) < 2:
            b_results["cases"][case_name] = {"skipped": f"too few lines in {fname}"}
            continue
        last = orig_lines[-1]
        if mode == "no_newline":
            assert last.endswith(b"\n")
            new_last = last.rstrip(b"\r\n")
        else:
            cut = max(1, len(last) // 2)
            new_last = last[:cut]
        target.write_bytes(b"".join(orig_lines[:-1]) + new_last)
        # Update workflow paths inside copied directory to point to `cd / "out"`
        case_cfg = write_wf(cd, lib24, seed=101, workers=4, poses=3, ranking=True)
        # Keep the copied run_provenance.json unchanged in owner path check: wait - run_provenance checks config only, NOT output_dir path, let's test!
        pre_sha = sha256_tree(cd / "out")
        res = run_cmd([c.PY, "-m", "dock2md", "run", "--config", str(case_cfg)], cd, cd / f"resume_{case_name}.log")
        post_sha = sha256_tree(cd / "out")
        b_results["cases"][case_name] = {
            "target_file": fname,
            "mode": mode,
            "res": res,
            "bytes_unchanged": pre_sha == post_sha,
            "changed_files": [k for k in set(pre_sha) | set(post_sha) if pre_sha.get(k) != post_sha.get(k)],
        }
        print(f"  {case_name}: cls={res['cls']} ({res['exc_class']}) bytes_unchanged={pre_sha == post_sha}", flush=True)
    record["arms"]["N2-B"] = b_results
    _save_rec()

    # --- Arm N2-C: Interrupted --overwrite recovery (DD-493) ---
    print("=== Arm N2-C: interrupted --overwrite recovery (DD-493)", flush=True)
    cd = a.out_dir / "N2C_overwrite"
    cd.mkdir()
    cfg6 = write_wf(cd, lib6, seed=101, workers=4, poses=3, ranking=True)
    cfg6_renamed = cd / "workflow_run1.yaml"
    cfg6.rename(cfg6_renamed)
    r1 = run_cmd([c.PY, "-m", "dock2md", "run", "--config", str(cfg6_renamed)], cd, cd / "run1.log")
    comp_files = ["run_manifest.json", "PROVENANCE.md", "CITATION.txt", "final_ranking.csv"]
    r1_artifacts = {f: (cd / "out" / f).exists() for f in comp_files}

    cfg24 = write_wf(cd, lib24, seed=101, workers=4, poses=3, ranking=True)
    kill_c = kill_at_rows(
        [c.PY, "-m", "dock2md", "run", "--config", str(cfg24), "--overwrite"],
        cd, cd / "out", ks[1], cd / "run2_overwrite_kill.log", wait_fresh_overwrite=True,
    )
    post_kill_artifacts = {f: (cd / "out" / f).exists() for f in comp_files}
    prov_json = cd / "out" / "interactions.run_provenance.json"
    post_kill_completed_at = json.loads(prov_json.read_text()).get("completed_at") if prov_json.exists() else "MISSING"
    r2_resume = run_cmd([c.PY, "-m", "dock2md", "run", "--config", str(cfg24)], cd, cd / "run2_resume.log")
    record["arms"]["N2-C"] = {
        "run1": r1,
        "run1_artifacts": r1_artifacts,
        "run2_kill": kill_c,
        "post_kill_artifacts": post_kill_artifacts,
        "post_kill_completed_at": post_kill_completed_at,
        "run2_resume": r2_resume,
    }
    _save_rec()
    print(f"  N2-C: post_kill_artifacts={post_kill_artifacts} resume={r2_resume['cls']}", flush=True)

    # --- Arm N2-D: dock stage-only provenance, dock --resume, & cross-mode refusals (DD-494) ---
    print("=== Arm N2-D: dock provenance, dock --resume, & cross-mode refusals (DD-494)", flush=True)
    d1 = a.out_dir / "N2D_dock_uninterrupted"
    d1.mkdir()
    d1_cfg = write_wf(d1, lib6, seed=101, workers=2, poses=1, ranking=False)
    d1_res = run_cmd([c.PY, "-m", "dock2md", "dock", "--config", str(d1_cfg), "--overwrite"], d1, d1 / "dock.log")

    d2 = a.out_dir / "N2D_dock_kill_resume"
    d2.mkdir()
    d2_cfg = write_wf(d2, lib6, seed=101, workers=2, poses=1, ranking=False)
    d2_kill = kill_at_rows(
        [c.PY, "-m", "dock2md", "dock", "--config", str(d2_cfg), "--overwrite"],
        d2, d2 / "out", max(1, min(2, a.n_sub - 1)), d2 / "dock_kill.log",
    )
    pre_cross_sha = sha256_tree(d2 / "out")
    d2_cross_run = run_cmd([c.PY, "-m", "dock2md", "run", "--config", str(d2_cfg)], d2, d2 / "cross_run_refusal.log")
    post_cross_sha = sha256_tree(d2 / "out")
    d2_resume = run_cmd([c.PY, "-m", "dock2md", "dock", "--config", str(d2_cfg), "--resume", "auto"], d2, d2 / "dock_resume.log")

    d3 = a.out_dir / "N2D_run_to_dock_refusal"
    d3.mkdir()
    d3_cfg = write_wf(d3, lib6, seed=101, workers=2, poses=1, ranking=False)
    d3_kill = kill_at_rows(
        [c.PY, "-m", "dock2md", "run", "--config", str(d3_cfg), "--overwrite"],
        d3, d3 / "out", max(1, min(2, a.n_sub - 1)), d3 / "run_kill.log",
    )
    pre_d3_sha = sha256_tree(d3 / "out")
    d3_cross_dock = run_cmd([c.PY, "-m", "dock2md", "dock", "--config", str(d3_cfg), "--resume", "auto"], d3, d3 / "cross_dock_refusal.log")
    post_d3_sha = sha256_tree(d3 / "out")

    record["arms"]["N2-D"] = {
        "D1_uninterrupted": d1_res,
        "D2_kill": d2_kill,
        "D2_cross_run_refusal": d2_cross_run,
        "D2_cross_bytes_unchanged": pre_cross_sha == post_cross_sha,
        "D2_dock_resume": d2_resume,
        "D3_run_kill": d3_kill,
        "D3_cross_dock_refusal": d3_cross_dock,
        "D3_cross_bytes_unchanged": pre_d3_sha == post_d3_sha,
    }
    print(f"  N2-D: D1={d1_res['cls']} D2_cross={d2_cross_run['cls']} D2_resume={d2_resume['cls']} D3_cross={d3_cross_dock['cls']}", flush=True)

    (a.out_dir / "mw_resume_record.json").write_text(json.dumps(record, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
