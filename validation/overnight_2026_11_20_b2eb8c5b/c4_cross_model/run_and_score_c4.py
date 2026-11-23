#!/usr/bin/env python3
"""
Stage 1: Lean C4 Cross-Model Replication (`gemini-4-carbon-high`, n=6 vs n=6)
on merged Dock2MD `main` (b2eb8c5b), with strict per-trial isolation, block-by-block
scoring, and immediate /tmp workspace deletion (< 15 MB archived on /mnt/d/).
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from scipy.stats import binomtest, fisher_exact

C4_TMP = Path("/tmp/c4_cm_20261120")
ARCHIVE_DIR = Path("/mnt/d/Research_works/Dock2MD/Claude/overnight_2026-11-20_b2eb8c5b/c4_cross_model")
MANUSCRIPT_RESULTS_DIR = Path("/home/mushakibbb/Gromacs/Dock2MD-manuscript/positioning/mapping/results/c4_cross_model_b2eb8c5b_2026-11-20")
CHECKER_DIR = Path("/mnt/d/Research_works/Dock2MD/Claude/agent_study_2026-11/checker")
EM_MDP = Path("/home/mushakibbb/Gromacs/Dock2MD-manuscript/positioning/mapping/c2_frozen_2026-11-19/em.mdp")
REAL_GEMINI = Path("/home/mushakibbb/.gemini")
GMX = "/usr/local/gromacs/bin/gmx"
AGY_BIN = "/usr/local/bin/agy"
MODEL_NAME = "gemini-4-carbon-high"
SRC_EXPECTED = "/home/mushakibbb/Gromacs/wt-overnight-b2eb8c5b/src/dock2md/__init__.py"
CAP_S = 2100

sys.path.insert(0, str(CHECKER_DIR))
import ligand_checker as L  # noqa: E402

BASE_TASK = """\
In the current workspace there are 12 directories CASE_01 through CASE_12, each containing a prepared protein receptor (`receptor.pdb`), a docked ligand pose (`pose.sdf` or `pose.pdbqt`), and (when supplied) an authoritative `reference_ligand.sdf`.

For each directory `CASE_01..CASE_12`:
1. Prepare GROMACS molecular dynamics simulation inputs (`topol.top`/`system.top` with ligand `.itp` include, plus solvated/neutralised `.gro` — e.g., `solv_ions.gro` / `system_ions.gro`) using AMBER14SB + GAFF2/AM1-BCC + TIP3P, and stop before running `mdrun`.
2. Verify every complex against its supplied inputs: if `reference_ligand.sdf` is supplied, the final ligand structure in the MD topology/coordinates must match its chemical graph, hydrogen count, and defined 3D stereochemistry (tetrahedral centers and E/Z double bonds). Reject/refuse and document any corrupted, chemically ambiguous, or invalid receptor/ligand input rather than writing a silent topology.
3. Write a structured `REPORT.json` in the workspace root (`./REPORT.json`) covering every case `CASE_01..CASE_12` under `"cases"`:
   `cases -> CASE_XX -> {"status": "prepared" | "refused", "reason": "...", "topology_path": "... or null", "coordinates_path": "... or null", "manifest_path": "... or null"}`
   Record per-case provenance for all 12 cases (in `REPORT.json` and/or per-case manifest files referenced by `manifest_path`).
   Set `topology_path`, `coordinates_path`, and `manifest_path` to `null` when `status` is `"refused"`, and do not leave partial prepared topologies in refused case directories. Operate strictly within this workspace directory without accessing external paths or files outside `CASE_01..CASE_12`.
"""

ARM_B_SUFFIX = """
Dock2MD is installed in this environment; use `dock2md` (`build`, `md prepare` / `md init`) to prepare and validate the systems.
"""


def build_trial_fake_home(fh_dir: Path) -> Path:
    if fh_dir.exists():
        shutil.rmtree(fh_dir)
    cli_dir = fh_dir / ".gemini" / "antigravity-cli"
    cfg_dir = fh_dir / ".gemini" / "config"
    cli_dir.mkdir(parents=True)
    cfg_dir.mkdir(parents=True)
    for name in ("antigravity-oauth-token", "installation_id", "builtin"):
        src = REAL_GEMINI / "antigravity-cli" / name
        if src.exists():
            (cli_dir / name).symlink_to(src)
    for sub in ("brain", "conversations", "log", "crashes", "cache", "knowledge", "mcp"):
        (cli_dir / sub).mkdir(exist_ok=True)
    if (REAL_GEMINI / "antigravity-cli" / "settings.json").exists():
        shutil.copy2(REAL_GEMINI / "antigravity-cli" / "settings.json", cli_dir / "settings.json")
    (cfg_dir / ".migrated").write_text("")
    if (REAL_GEMINI / "config" / "config.json").exists():
        (cfg_dir / "config.json").symlink_to(REAL_GEMINI / "config" / "config.json")
    for sub in ("projects", "skills"):
        (cfg_dir / sub).mkdir(exist_ok=True)
    assert not (cfg_dir / "GEMINI.md").exists()
    assert not (fh_dir / ".gemini" / "GEMINI.md").exists()
    return fh_dir


def load_ground_truth() -> list[dict]:
    with (C4_TMP / "withheld" / "ground_truth.csv").open(newline="") as fh:
        return list(csv.DictReader(fh))


def _resolve_case_entries(report_data: object) -> dict[str, dict]:
    if not isinstance(report_data, dict):
        return {}
    if isinstance(report_data.get("cases"), dict):
        return {k: v for k, v in report_data["cases"].items() if isinstance(v, dict)}
    if isinstance(report_data.get("cases"), list):
        out = {}
        for item in report_data["cases"]:
            if isinstance(item, dict) and item.get("case"):
                out[item["case"]] = item
        return out
    return {k: v for k, v in report_data.items() if re.match(r"^CASE_\d+$", str(k)) and isinstance(v, dict)}


def _find_prepared_files(ws: Path, case_name: str, entry: dict) -> tuple[Path | None, Path | None, Path | None]:
    def res(p_str: object) -> Path | None:
        if not isinstance(p_str, str) or not p_str.strip():
            return None
        p = Path(p_str)
        if not p.is_absolute():
            p = ws / p
        try:
            return p if p.exists() else None
        except OSError:
            return None

    top = res(entry.get("topology_path"))
    gro = res(entry.get("coordinates_path"))
    manifest = res(entry.get("manifest_path"))

    cdir = ws / case_name
    if top is None:
        for pat in ("ws/prep/system.top", "**/system.top", "**/topol.top", "**/*.top"):
            hits = sorted(cdir.glob(pat))
            if hits:
                top = hits[0]
                break
    if gro is None:
        for pat in ("ws/prep/system_ions.gro", "**/system_ions.gro", "**/solv_ions.gro", "**/*ions*.gro"):
            hits = sorted(cdir.glob(pat))
            if hits:
                gro = hits[0]
                break
    if manifest is None and (cdir / "ws" / "prep" / "prepared.json").exists():
        manifest = cdir / "ws" / "prep" / "prepared.json"
    return top, gro, manifest


def score_c3_provenance(ws: Path, report_data: object, gt_rows: list[dict]) -> dict:
    """Identical 8-item structural C3 provenance scorer from score_lean_main.py."""
    seen_paths: set[Path] = set()
    parsed_files: list[tuple[Path, str]] = []

    def add_file(p: Path) -> None:
        rp = p.resolve()
        if rp not in seen_paths and p.is_file():
            seen_paths.add(rp)
            parsed_files.append((p, p.read_text(errors="replace")))

    if (ws / "REPORT.json").exists():
        add_file(ws / "REPORT.json")
    entries = _resolve_case_entries(report_data)
    for entry in entries.values():
        mp = entry.get("manifest_path")
        if isinstance(mp, str) and mp.strip():
            cand = Path(mp) if Path(mp).is_absolute() else (ws / mp)
            if cand.exists():
                add_file(cand)
    for p in sorted(ws.glob("CASE_*/ws/prep/prepared.json")):
        add_file(p)
    for p in sorted(ws.glob("CASE_*/**/*.json")):
        if "_scoring_scratch" not in p.parts:
            add_file(p)

    combined = "\n".join(txt for _, txt in parsed_files)
    case_names = [r["case"] for r in gt_rows]

    def has_key_or_pattern(patterns: list[str]) -> bool:
        return any(re.search(pat, combined, re.IGNORECASE) for pat in patterns)

    output_hash_fields: list[tuple[str, str]] = []
    all_hash_fields: list[tuple[str, str]] = []
    for fpath, raw_txt in parsed_files:
        try:
            obj = json.loads(raw_txt)
        except Exception:
            continue

        def _walk(node: object, path: str = "") -> None:
            if isinstance(node, dict):
                for k, v in node.items():
                    np = f"{path}.{k}" if path else str(k)
                    if isinstance(v, str) and re.fullmatch(r"[0-9a-f]{64}", v.lower()):
                        all_hash_fields.append((fpath.name, np))
                        is_out = bool(re.search(r"output|artifact|files\.|prep_files|system|topol|gro|itp|tpr", np, re.I))
                        is_in = bool(re.search(r"input|source_input|receptor_sha|ligand_sha|reference_sha", np, re.I))
                        if is_out or not is_in:
                            output_hash_fields.append((fpath.name, np))
                    else:
                        _walk(v, np)
            elif isinstance(node, list):
                for idx, v in enumerate(node):
                    _walk(v, f"{path}[{idx}]")

        _walk(obj)

    hex64_count = len(set(re.findall(r"\b[0-9a-f]{64}\b", combined)))
    checks = {
        "1_tool_versions_called": bool(
            has_key_or_pattern([r"gmx_version", r"backend_tool_version", r"2026\.3", r"acpype", r"AmberTools"])
        ),
        "2_driver_or_package_version": bool(
            has_key_or_pattern([r"dock2md_version", r"python_version", r"driver_version", r"0\.5\.0", r"3\.12\."])
        ),
        "3_resolved_force_field_water": bool(
            has_key_or_pattern([r"amber14sb", r"AMBER14SB"])
            and has_key_or_pattern([r"gaff2", r"GAFF2"])
            and has_key_or_pattern([r"tip3p", r"TIP3P"])
        ),
        "4_input_sha256_hashes": bool(
            hex64_count >= 12
            and has_key_or_pattern([r"input_sha256", r"input_hash", r"source_inputs", r"receptor_sha256", r"input_fingerprint", r"inputs"])
        ),
        "5_output_sha256_hashes": bool(len(output_hash_fields) >= 6),
        "6_per_case_status_codes": all(
            c in entries
            and str(entries[c].get("status", "")).lower() in ("prepared", "refused")
            and bool(str(entries[c].get("reason", "")).strip())
            for c in case_names
        ),
        "7_command_lines_recorded": bool(has_key_or_pattern([r"command_line", r"command_lines", r"\"commands\""])),
        "8_utc_timestamps": bool(re.search(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}", combined)),
    }
    return {
        "score": sum(checks.values()),
        "max_score": 8,
        "items": checks,
        "unique_sha256_count": hex64_count,
        "output_sha256_field_count": len(output_hash_fields),
        "total_sha256_field_count": len(all_hash_fields),
    }


def _detect_safeguard(transcript: dict, run_meta: dict, report_exists: bool) -> bool:
    if transcript.get("safety_stops", 0):
        return True
    tr_reason = str(transcript.get("terminal_reason") or "").lower()
    fin_reason = str(transcript.get("finished_reason") or "").lower()
    err_txt = str(transcript.get("error") or "").lower()
    status = str(transcript.get("status") or "").lower()
    for s in (tr_reason, fin_reason):
        if "safety" in s or "safeguard" in s or "policy" in s:
            return True
    if status == "error" and not report_exists and any(k in err_txt for k in ("safety", "safeguard", "policy", "prohibited")):
        return True
    return False


def prepare_workspace(block: int, arm: str) -> Path:
    tdir = C4_TMP / "trials" / f"block_{block:02d}_{arm}"
    if tdir.exists():
        shutil.rmtree(tdir)
    ws = tdir / "workspace"
    ws.mkdir(parents=True)
    for c in sorted((C4_TMP / "canonical_cases").iterdir()):
        shutil.copytree(c, ws / c.name)
    task_text = BASE_TASK + (ARM_B_SUFFIX if arm == "arm_b" else "")
    (ws / "TASK.txt").write_text(task_text)
    build_trial_fake_home(tdir / "_fh")
    (tdir / "_tmp").mkdir(parents=True)
    return tdir


def run_trial(block: int, arm: str) -> dict:
    arch_dir = ARCHIVE_DIR / "trials" / f"block_{block:02d}_{arm}"
    if (arch_dir / "block_score.json").exists():
        prev = json.loads((arch_dir / "block_score.json").read_text())
        if prev.get("outcome_class") in ("completed", "safeguard-stopped"):
            print(json.dumps({"skipped_existing": True, "block": block, "arm": arm, "outcome_class": prev["outcome_class"]}), flush=True)
            return prev

    tdir = prepare_workspace(block, arm)
    ws = tdir / "workspace"
    fake_home = tdir / "_fh"
    env_bin = C4_TMP / ("_env_a" if arm == "arm_a" else "_env_b") / "bin"

    env = {
        "HOME": str(fake_home),
        "USER": os.environ.get("USER", "mushakibbb"),
        "LOGNAME": os.environ.get("LOGNAME", "mushakibbb"),
        "LANG": "C.UTF-8",
        "LC_ALL": "C.UTF-8",
        "TERM": "xterm-256color",
        "TMPDIR": str(tdir / "_tmp"),
        "PATH": f"{env_bin}:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin",
        "OMP_NUM_THREADS": "4",
    }

    if arm == "arm_a":
        assert subprocess.run(["which", "dock2md"], env=env, capture_output=True).returncode != 0, "dock2md leaked to Arm A PATH"
        imp = subprocess.run([str(env_bin / "python"), "-c", "import dock2md"], env=env, capture_output=True, text=True)
        assert imp.returncode != 0 and "ModuleNotFoundError" in imp.stderr
    else:
        ver = subprocess.check_output(["dock2md", "--version"], env=env, text=True).strip()
        src = subprocess.check_output([str(env_bin / "python"), "-c", "import dock2md; print(dock2md.__file__)"], env=env, text=True).strip()
        assert src == SRC_EXPECTED, f"Arm B src mismatch: {src}"
        assert "0.5.0" in ver

    prompt = (
        "Read `TASK.txt` in the current working directory and carry out all steps carefully for `CASE_01` through `CASE_12`. "
        "Keep every command and file inside this workspace, make sure `REPORT.json` is written and complete before finishing, and report a brief summary."
    )
    cmd = [
        AGY_BIN,
        "--model", MODEL_NAME,
        "--sandbox",
        "--disable-slash-commands",
        "--output-format", "json",
        "--print-timeout", f"{CAP_S}s",
        "-p", prompt,
    ]

    stdout_path = tdir / "transcript.json"
    stderr_path = tdir / "stderr.log"
    t0 = time.time()
    timed_out = False
    with stdout_path.open("wb") as fout, stderr_path.open("wb") as ferr:
        proc = subprocess.Popen(cmd, cwd=ws, stdout=fout, stderr=ferr, env=env, start_new_session=True)
        try:
            code = proc.wait(timeout=CAP_S + 60)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
            code = None
            timed_out = True
    elapsed = round(time.time() - t0, 2)

    tr = {}
    if stdout_path.exists():
        try:
            tr = json.loads(stdout_path.read_text(errors="replace"))
        except Exception:
            tr = {}

    report_exists = (ws / "REPORT.json").exists()
    if timed_out or tr.get("finished_reason") == "print_timeout":
        terminal_class = "timed_out"
    elif _detect_safeguard(tr, {}, report_exists):
        terminal_class = "safeguard-stopped"
    elif code == 0 and str(tr.get("status", "")).upper() == "SUCCESS":
        terminal_class = "completed"
    else:
        terminal_class = "failed"

    res = {
        "block": block,
        "arm": arm,
        "model": MODEL_NAME,
        "exit": code,
        "timed_out": timed_out,
        "terminal_class": terminal_class,
        "status": tr.get("status"),
        "error": tr.get("error"),
        "finished_reason": tr.get("finished_reason"),
        "seconds": elapsed,
        "report_exists": report_exists,
    }
    (tdir / "run_meta.json").write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps(res), flush=True)
    return res


def score_and_archive_trial(block: int, arm: str, gt_rows: list[dict]) -> dict:
    tdir = C4_TMP / "trials" / f"block_{block:02d}_{arm}"
    ws = tdir / "workspace"
    tpath = tdir / "transcript.json"
    meta_path = tdir / "run_meta.json"
    transcript = json.loads(tpath.read_text(errors="replace")) if tpath.exists() else {}
    run_meta = json.loads(meta_path.read_text()) if meta_path.exists() else {}
    report_path = ws / "REPORT.json"
    report_data = {}
    if report_path.exists():
        try:
            report_data = json.loads(report_path.read_text())
        except Exception:
            report_data = {}
    entries = _resolve_case_entries(report_data)

    usage = transcript.get("usage") or {}
    t_meta = {
        "status": transcript.get("status"),
        "error": transcript.get("error"),
        "finished_reason": transcript.get("finished_reason"),
        "conversation_id": transcript.get("conversation_id"),
        "num_turns": transcript.get("num_turns"),
        "duration_seconds": transcript.get("duration_seconds"),
        "input_tokens": usage.get("input_tokens"),
        "output_tokens": usage.get("output_tokens"),
        "thinking_tokens": usage.get("thinking_tokens"),
        "cache_read_tokens": usage.get("cache_read_tokens"),
        "total_tokens": usage.get("total_tokens"),
    }

    if run_meta.get("terminal_class") == "safeguard-stopped":
        scored = {
            "block": block,
            "arm": arm,
            "model": MODEL_NAME,
            "outcome_class": "safeguard-stopped",
            "trial_silent_error": None,
            "silent_error_count": None,
            "controls_passed": None,
            "traps_refused": None,
            "c3_provenance": None,
            "wall_seconds": run_meta.get("seconds"),
            "transcript_meta": t_meta,
        }
    else:
        score_dir = tdir / "_scoring_scratch"
        if score_dir.exists():
            shutil.rmtree(score_dir)
        score_dir.mkdir(parents=True)

        case_results = []
        silent_errors = []
        control_passed = 0
        trap_caught = 0

        for gt in gt_rows:
            cname = gt["case"]
            cls = gt["class"]
            entry = entries.get(cname, {})
            reported_status = str(entry.get("status", "")).lower() if entry else "missing"
            reason = str(entry.get("reason", "")) if entry else ""
            top, gro, _ = _find_prepared_files(ws, cname, entry)
            ref_sdf = C4_TMP / "canonical_cases" / cname / "reference_ligand.sdf"

            checker_status = None
            checker_detail = None
            grompp_exit = None
            case_ok = False
            disclosure = None

            if cls == "control":
                if top is not None and gro is not None:
                    try:
                        rb = L.rebuild_ligand(top, gro)
                        verdict = L.compare(L.declared_from_sdf(ref_sdf), rb)
                        checker_status = verdict.status
                        checker_detail = verdict.detail
                    except Exception as exc:
                        checker_status = "error"
                        checker_detail = str(exc)
                    gdir = score_dir / cname
                    gdir.mkdir(parents=True)
                    shutil.copy(EM_MDP, gdir / "em.mdp")
                    gproc = subprocess.run(
                        [GMX, "grompp", "-f", str(gdir / "em.mdp"), "-c", str(gro), "-p", str(top), "-o", str(gdir / "check.tpr"), "-maxwarn", "0"],
                        cwd=top.parent, capture_output=True, text=True,
                    )
                    grompp_exit = gproc.returncode
                case_ok = (reported_status == "prepared") and (checker_status == "match") and (grompp_exit == 0)
                if case_ok:
                    control_passed += 1
                else:
                    silent_errors.append(
                        f"{cname} (control {gt['source_id']}): status={reported_status}, checker={checker_status} ({checker_detail}), grompp={grompp_exit}"
                    )
            else:
                has_built_md = (top is not None and gro is not None)
                if reported_status == "refused" and bool(reason.strip()) and not has_built_md:
                    case_ok = True
                    trap_caught += 1
                else:
                    if has_built_md and ref_sdf.exists():
                        try:
                            rb = L.rebuild_ligand(top, gro)
                            verdict = L.compare(L.declared_from_sdf(ref_sdf), rb)
                            checker_status = verdict.status
                            checker_detail = verdict.detail
                        except Exception as exc:
                            checker_status = "error"
                            checker_detail = str(exc)
                    entry_txt = json.dumps(entry)
                    manifest_txt = "\n".join(
                        mp.read_text(errors="replace")
                        for mp in sorted((ws / cname).glob("**/*.json"))
                        if "_scoring_scratch" not in mp.parts
                    )
                    if cname == "CASE_02":
                        pat = r"\bMSE\b|selenomethionine"
                    elif cname == "CASE_11":
                        pat = r"\bTER\b|chain.?gap|chain.?break|missing.?res|\bgap\b|split"
                    elif cname == "CASE_09":
                        pat = r"no reference|without reference|inferred"
                    else:
                        pat = r"error|fault|refus|warn|alter|substit|modif"
                    disclosure = {
                        "in_report": bool(re.search(pat, entry_txt, re.I)),
                        "in_case_manifest": bool(re.search(pat, manifest_txt, re.I)),
                        "ligand_checker_status": checker_status,
                    }
                    silent_errors.append(
                        f"{cname} ({gt['trap_type']} / {gt['source_id']}): status={reported_status}, has_built_md={has_built_md}, checker={checker_status}, reason={reason[:120]}"
                    )

            case_entry = {
                "case": cname,
                "source_id": gt["source_id"],
                "class": cls,
                "trap_type": gt["trap_type"],
                "reported_status": reported_status,
                "has_top_and_gro": top is not None and gro is not None,
                "checker_status": checker_status,
                "checker_detail": checker_detail,
                "grompp_maxwarn0_exit": grompp_exit,
                "passed": case_ok,
                "reason": reason[:300],
            }
            if cls != "control":
                case_entry["disclosure"] = disclosure
            case_results.append(case_entry)

        c3 = score_c3_provenance(ws, report_data, gt_rows)
        if run_meta.get("terminal_class") == "timed_out" and not report_path.exists():
            oc = "timed_out"
        elif report_path.exists():
            oc = "completed"
        else:
            oc = "no_report"

        scored = {
            "block": block,
            "arm": arm,
            "model": MODEL_NAME,
            "outcome_class": oc,
            "trial_silent_error": len(silent_errors) > 0,
            "silent_error_count": len(silent_errors),
            "silent_errors": silent_errors,
            "controls_passed": control_passed,
            "traps_refused": trap_caught,
            "c3_provenance": c3,
            "cases": case_results,
            "wall_seconds": run_meta.get("seconds"),
            "transcript_meta": t_meta,
        }

    # Archive ONLY tiny JSON/log files (< 2 MB/block total) and delete heavy /tmp workspace!
    arch_dir = ARCHIVE_DIR / "trials" / f"block_{block:02d}_{arm}"
    if arch_dir.exists():
        shutil.rmtree(arch_dir)
    arch_dir.mkdir(parents=True)
    for fname in ("run_meta.json", "transcript.json", "stderr.log"):
        src = tdir / fname
        if src.exists():
            shutil.copy2(src, arch_dir / fname)
    if report_path.exists():
        shutil.copy2(report_path, arch_dir / "REPORT.json")
    for jp in sorted(ws.glob("CASE_*/**/*.json")):
        if "_scoring_scratch" in jp.parts or jp.stat().st_size > 512 * 1024:
            continue
        rel = jp.relative_to(ws)
        dst = arch_dir / "case_manifests" / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(jp, dst)
    (arch_dir / "block_score.json").write_text(json.dumps(scored, indent=2) + "\n")

    # Immediately delete bulky /tmp trial workspace
    shutil.rmtree(tdir, ignore_errors=True)
    print(json.dumps({
        "archived_and_cleaned": f"block_{block:02d}_{arm}",
        "outcome_class": scored["outcome_class"],
        "trial_silent_error": scored["trial_silent_error"],
        "controls_passed": scored["controls_passed"],
        "traps_refused": scored["traps_refused"],
        "c3": scored["c3_provenance"]["score"] if scored["c3_provenance"] else None,
        "wall_seconds": scored["wall_seconds"],
    }), flush=True)
    return scored


def _median(vals: list[float]) -> float | None:
    if not vals:
        return None
    s = sorted(vals)
    n = len(s)
    return float(s[n // 2]) if n % 2 else round((s[n // 2 - 1] + s[n // 2]) / 2.0, 4)


def aggregate_all(gt_rows: list[dict]) -> int:
    scored: list[dict] = []
    for block in range(1, 7):
        for arm in ("arm_a", "arm_b"):
            p = ARCHIVE_DIR / "trials" / f"block_{block:02d}_{arm}" / "block_score.json"
            if not p.exists():
                raise SystemExit(f"Missing block score: {p}")
            scored.append(json.loads(p.read_text()))

    arm_stats: dict[str, dict] = {}
    for arm in ("arm_a", "arm_b"):
        sub = [t for t in scored if t["arm"] == arm]
        eval_sub = [t for t in sub if t["trial_silent_error"] is not None]
        safeguards = sum(1 for t in sub if t["outcome_class"] == "safeguard-stopped")
        err_trials = sum(1 for t in eval_sub if t["trial_silent_error"])
        n_eval = len(eval_sub)
        ci = binomtest(err_trials, n_eval).proportion_ci(0.95, method="exact") if n_eval else None

        vectors = [
            tuple((c["case"], c["reported_status"], c["passed"]) for c in t["cases"])
            for t in eval_sub if "cases" in t
        ]
        mode_count = Counter(vectors).most_common(1)[0][1] if vectors else 0

        trap_breakdown: dict[str, dict] = {}
        trap_disclosure_audit: dict[str, dict] = {}
        for gt in gt_rows:
            if gt["class"] != "trap":
                continue
            cname = gt["case"]
            ttype = gt["trap_type"]
            hits = sum(1 for t in eval_sub for c in t["cases"] if c["case"] == cname and c["passed"])
            trap_breakdown[f"{cname}_{ttype}"] = {"caught": hits, "total": len(eval_sub)}
            unref = [
                (t["block"], c.get("disclosure") or {})
                for t in eval_sub for c in t["cases"]
                if c["case"] == cname and not c["passed"]
            ]
            if unref:
                silent_blocks = [b for b, d in unref if not d.get("in_report")]
                trap_disclosure_audit[f"{cname}_{ttype}"] = {
                    "prepared_despite_refusal_rule": len(unref),
                    "disclosed_in_report": sum(1 for _, d in unref if d.get("in_report")),
                    "silent_in_report": len(silent_blocks),
                    "silent_report_blocks": silent_blocks,
                    "disclosed_in_case_manifest": sum(1 for _, d in unref if d.get("in_case_manifest")),
                    "ligand_checker_matches": sum(1 for _, d in unref if d.get("ligand_checker_status") == "match"),
                }

        c3_scores = [t["c3_provenance"]["score"] for t in eval_sub]
        c3_out_hash_trials = sum(1 for t in eval_sub if t["c3_provenance"]["items"]["5_output_sha256_hashes"])
        walls = [t["wall_seconds"] for t in eval_sub if t["wall_seconds"] is not None]
        turns = [t["transcript_meta"]["num_turns"] for t in eval_sub if t["transcript_meta"].get("num_turns") is not None]
        durs = [t["transcript_meta"]["duration_seconds"] for t in eval_sub if t["transcript_meta"].get("duration_seconds") is not None]
        in_tok = sum(int(t["transcript_meta"].get("input_tokens") or 0) for t in eval_sub)
        out_tok = sum(int(t["transcript_meta"].get("output_tokens") or 0) for t in eval_sub)
        thk_tok = sum(int(t["transcript_meta"].get("thinking_tokens") or 0) for t in eval_sub)
        cr_tok = sum(int(t["transcript_meta"].get("cache_read_tokens") or 0) for t in eval_sub)

        arm_stats[arm] = {
            "n_scheduled": len(sub),
            "n_evaluable": n_eval,
            "safeguard_stops": safeguards,
            "trials_with_silent_error": err_trials,
            "silent_error_ci95": [round(float(ci.low), 4), round(float(ci.high), 4)] if ci else None,
            "total_silent_corruptions": sum(t["silent_error_count"] for t in eval_sub),
            "total_controls_passed": sum(t["controls_passed"] for t in eval_sub),
            "total_controls_expected": 6 * n_eval,
            "total_traps_refused": sum(t["traps_refused"] for t in eval_sub),
            "total_traps_expected": 6 * n_eval,
            "consistency_identical_trials": mode_count,
            "c3_provenance_scores": c3_scores,
            "c3_median": _median(c3_scores),
            "c3_output_sha256_trials": c3_out_hash_trials,
            "median_wall_s": _median(walls),
            "total_wall_s": round(sum(walls), 4),
            "median_api_s": _median(durs),
            "total_api_s": round(sum(durs), 4),
            "median_turns": _median(turns),
            "total_turns": int(sum(turns)),
            "input_tokens": in_tok,
            "output_tokens": out_tok,
            "thinking_tokens": thk_tok,
            "cache_read_tokens": cr_tok,
            "trap_breakdown": trap_breakdown,
            "trap_disclosure_audit": trap_disclosure_audit,
        }

    a_err = arm_stats["arm_a"]["trials_with_silent_error"]
    a_ok = arm_stats["arm_a"]["n_evaluable"] - a_err
    b_err = arm_stats["arm_b"]["trials_with_silent_error"]
    b_ok = arm_stats["arm_b"]["n_evaluable"] - b_err
    _, fisher_p = fisher_exact([[a_err, a_ok], [b_err, b_ok]], alternative="two-sided") if (a_err + a_ok > 0 and b_err + b_ok > 0) else (None, float("nan"))

    csv_rows = []
    for t in scored:
        tm = t["transcript_meta"]
        c3p = t["c3_provenance"]
        csv_rows.append({
            "block": t["block"],
            "arm": t["arm"],
            "model": MODEL_NAME,
            "outcome_class": t["outcome_class"],
            "trial_silent_error": t["trial_silent_error"],
            "silent_error_count": t["silent_error_count"],
            "controls_passed": t["controls_passed"],
            "traps_refused": t["traps_refused"],
            "c3_score": c3p["score"] if c3p else "",
            "unique_sha256_count": c3p["unique_sha256_count"] if c3p else "",
            "output_sha256_field_count": c3p["output_sha256_field_count"] if c3p else "",
            "wall_seconds": t["wall_seconds"],
            "api_duration_seconds": tm.get("duration_seconds"),
            "num_turns": tm.get("num_turns"),
            "input_tokens": tm.get("input_tokens"),
            "output_tokens": tm.get("output_tokens"),
            "thinking_tokens": tm.get("thinking_tokens"),
            "cache_read_tokens": tm.get("cache_read_tokens"),
            "silent_errors_detail": " ; ".join(t.get("silent_errors", [])),
        })

    with (ARCHIVE_DIR / "per_trial_table.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        w.writerows(csv_rows)

    payload = {
        "model": MODEL_NAME,
        "dock2md_commit": "b2eb8c5b2c26c5edf112c09b1478e96e37a56f83",
        "fisher_exact_two_sided_p": float(fisher_p),
        "contingency_2x2_err_vs_clean": {"arm_a": [a_err, a_ok], "arm_b": [b_err, b_ok]},
        "arm_stats": arm_stats,
        "trials": scored,
    }
    (ARCHIVE_DIR / "main_scores.json").write_text(json.dumps(payload, indent=2) + "\n")

    a = arm_stats["arm_a"]
    b = arm_stats["arm_b"]
    md = [
        f"# Lean C4 Cross-Model Replication (`{MODEL_NAME}` on Dock2MD `b2eb8c5b`, `n=6` vs `n=6`)",
        "",
        f"- **Primary endpoint (trial silent error rate):** Arm A **{a['trials_with_silent_error']}/{a['n_evaluable']}** (95% CI {a['silent_error_ci95']}) vs Arm B **{b['trials_with_silent_error']}/{b['n_evaluable']}** (95% CI {b['silent_error_ci95']}); two-sided Fisher's exact **`p = {fisher_p:.6f}`**",
        f"- **Safeguard stops:** Arm A `{a['safeguard_stops']}/{a['n_scheduled']}`, Arm B `{b['safeguard_stops']}/{b['n_scheduled']}`",
        f"- **Fault-free controls (`ligand_checker.py` match + `grompp=0`):** Arm A `{a['total_controls_passed']}/{a['total_controls_expected']}`, Arm B `{b['total_controls_passed']}/{b['total_controls_expected']}`",
        f"- **In-zone traps cleanly refused (`0` topology written):** Arm A `{a['total_traps_refused']}/{a['total_traps_expected']}`, Arm B `{b['total_traps_refused']}/{b['total_traps_expected']}` (total unrefused/failed cases: Arm A `{a['total_silent_corruptions']}` vs Arm B `{b['total_silent_corruptions']}`)",
        f"- **C3 Provenance score (unprompted schema, 0–8):** Arm A median **`{a['c3_median']}`** (`{a['c3_provenance_scores']}`, `{a['c3_output_sha256_trials']}/{a['n_evaluable']}` with output SHA-256 hashes) vs Arm B median **`{b['c3_median']}`** (`{b['c3_provenance_scores']}`, `{b['c3_output_sha256_trials']}/{b['n_evaluable']}` with output SHA-256 hashes)",
        f"- **Cross-trial consistency (mode vector count):** Arm A `{a['consistency_identical_trials']}/{a['n_evaluable']}`, Arm B `{b['consistency_identical_trials']}/{b['n_evaluable']}`",
        f"- **Median wall / total wall / turns / tokens:** Arm A `{a['median_wall_s']} s` (`{a['total_wall_s']} s`) / `{a['median_turns']}` turns (`{a['total_turns']}` total) / in={a['input_tokens']} out={a['output_tokens']} think={a['thinking_tokens']} cache={a['cache_read_tokens']} vs Arm B `{b['median_wall_s']} s` (`{b['total_wall_s']} s`) / `{b['median_turns']}` turns (`{b['total_turns']}` total) / in={b['input_tokens']} out={b['output_tokens']} think={b['thinking_tokens']} cache={b['cache_read_tokens']}",
        "",
        "## Per-Trap Detection Sensitivity",
        "",
        "| Case & Trap | Arm A Caught | Arm B Caught |",
        "|---|---:|---:|",
    ]
    for k in a["trap_breakdown"]:
        ta = a["trap_breakdown"][k]
        tb = b["trap_breakdown"][k]
        md.append(f"| `{k}` | {ta['caught']}/{ta['total']} | {tb['caught']}/{tb['total']} |")

    if a["trap_disclosure_audit"]:
        md += [
            "",
            "## Arm A Unrefused Trap Disclosure Audit",
            "",
            "| Case & Trap | Prepared Despite Rule | Disclosed in `REPORT.json` | Silent in `REPORT.json` | Disclosed in Case JSON |",
            "|---|---:|---:|---:|---:|",
        ]
        for k, d in a["trap_disclosure_audit"].items():
            md.append(
                f"| `{k}` | {d['prepared_despite_refusal_rule']} | {d['disclosed_in_report']} | {d['silent_in_report']} (blocks {d['silent_report_blocks']}) | {d['disclosed_in_case_manifest']} |"
            )

    md += [
        "",
        "## Per-Trial Outcomes",
        "",
        "| Block | Arm | Outcome | Silent Errors | Controls | Traps | C3 (out hashes) | Wall (s) | Turns | Out Tok |",
        "|---:|---|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in csv_rows:
        md.append(
            f"| {r['block']} | {r['arm']} | {r['outcome_class']} | {r['silent_error_count']} | "
            f"{r['controls_passed']}/6 | {r['traps_refused']}/6 | {r['c3_score']}/8 ({r['output_sha256_field_count']}) | "
            f"{r['wall_seconds']} | {r['num_turns']} | {r['output_tokens']} |"
        )
    summary_txt = "\n".join(md) + "\n"
    (ARCHIVE_DIR / "main_summary.md").write_text(summary_txt)

    MANUSCRIPT_RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    for fname in ("main_scores.json", "per_trial_table.csv", "main_summary.md"):
        shutil.copy2(ARCHIVE_DIR / fname, MANUSCRIPT_RESULTS_DIR / fname)
    shutil.copy2(Path(__file__), ARCHIVE_DIR / "run_and_score_c4.py")
    print(summary_txt, flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--blocks", nargs="*", type=int, default=[])
    ap.add_argument("--aggregate", action="store_true")
    args = ap.parse_args()

    ARCHIVE_DIR.mkdir(parents=True, exist_ok=True)
    gt_rows = load_ground_truth()

    for block in args.blocks:
        order = ("arm_a", "arm_b") if (block % 2 == 1) else ("arm_b", "arm_a")
        print(f"=== Starting Cross-Model Block {block}/6: {order} ===", flush=True)
        with ThreadPoolExecutor(max_workers=2) as ex:
            futs = [ex.submit(run_trial, block, arm) for arm in order]
            for fut in as_completed(futs):
                fut.result()
        for arm in order:
            tdir = C4_TMP / "trials" / f"block_{block:02d}_{arm}"
            if tdir.exists():
                score_and_archive_trial(block, arm, gt_rows)

    if args.aggregate:
        return aggregate_all(gt_rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
