"""Validation F Population C: single unblinded pass of the shipped CLI.

    PYTHONPATH=<tree>/src python validation/run_population_c.py \
        --manifest validation/data/manifests/validation_f_population_c_manifest.yaml \
        --expect-manifest-sha256 <sha> [--workers 4] [--timeout 900] [--limit N]

For each manifest entry: extract protein PDB + deposited ligand SDF from the
cached mmCIF (Population B's ``extract_inputs_from_cif``, imported lazily from
validation/run_population_b_confirmatory.py), then run

    dock2md build -r <protein.pdb> -d <ligand.sdf> -l <CCD>_ideal.sdf \
        --engine generic --mode md --include-hetatm --overwrite -o <out>/<sid>/build

(the argument pattern of validation/rerun_population_b_f0_cli.py).

Outcomes are EXACTLY four: ``success`` (exit 0), ``refused`` (a typed
Dock2MDError with a recognised or generic typed message; the typed reason is
kept), ``crashed`` (any other nonzero exit, input extraction/parse failure, or
timeout) -- and ``pending`` for systems not yet run (never a final outcome).

This is a single pass. A system is never retried, repaired or replaced: once a
system has a record in the checkpoint (including ``crashed``) it is skipped on
resume. A system interrupted before its record was written is simply run when
the driver restarts (its first attempt produced no outcome).

Refuses to start when the manifest sha256 differs from --expect-manifest-sha256
or when ``git status --porcelain`` shows tracked changes under src/ or
validation/ (``--allow-dirty`` exists for tests only).
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import os
import re
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Callable

import yaml

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_ROOT = Path(os.environ.get("DOCK2MD_DATA_ROOT", "/mnt/d/Research_works/Dock2MD"))
DEFAULT_MANIFEST = REPO_ROOT / "validation" / "data" / "manifests" / "validation_f_population_c_manifest.yaml"
DEFAULT_CACHE_DIR = DATA_ROOT / "benchmark_data" / "validation_f_c"
DEFAULT_OUT_DIR = DATA_ROOT / "validation_f_c" / "population_c_production"

STATUSES = ("success", "refused", "crashed")

_INPUT_FAULT_RE = re.compile(
    r"not found|No ligand|could not find|Could not parse|FileMissing|No such file", re.I)


class PreflightError(RuntimeError):
    pass


# --------------------------------------------------------------------------
# classification
# --------------------------------------------------------------------------

def first_error_line(text: str) -> str:
    lines = [l.strip() for l in text.splitlines() if l.strip()]
    for l in lines:
        if "Dock2MD failed" in l or re.search(r"\b(ERROR|Error)\b", l):
            return l[:300]
    return (lines[-1] if lines else "")[:300]


def classify_outcome(rc: int | None, text: str, timed_out: bool = False) -> tuple[str, str]:
    """(status, reason). Pattern basis: rerun_population_b_f0_cli.classify."""
    if timed_out:
        return "crashed", "timeout"
    if rc == 0:
        return "success", ""
    for cls in ("ChiralInversionError", "StereochemicalAmbiguityError"):
        if cls in text:
            return "refused", cls
    if re.search(r"invert \d+ stereocentre", text):
        return "refused", "ChiralInversionError"
    if "near-planar" in text or "ambiguous geometry" in text:
        return "refused", "StereochemicalAmbiguityError"
    if "DD-040" in text:
        return "refused", "DD-040_metal"
    if "Traceback (most recent call last)" in text:
        return "crashed", "unhandled_exception"
    if _INPUT_FAULT_RE.search(text):
        return "crashed", "input_fault"
    # The CLI logs a typed Dock2MDError as "Dock2MD failed: ..." without a traceback
    # (src/dock2md/cli/__init__.py); an unexpected exception carries one.
    if "Dock2MD failed" in text:
        return "refused", "other_typed_refusal"
    return "crashed", f"nonzero_exit_{rc}"


# --------------------------------------------------------------------------
# preflight
# --------------------------------------------------------------------------

def file_sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def tracked_changes(repo: Path = REPO_ROOT) -> list[str]:
    r = subprocess.run(["git", "status", "--porcelain", "--untracked-files=no", "--", "src", "validation"],
                       cwd=repo, capture_output=True, text=True)
    if r.returncode != 0:
        raise PreflightError(f"git status failed: {r.stderr.strip()[:200]}")
    return [l for l in r.stdout.splitlines() if l.strip()]


def preflight(manifest: Path, expect_sha: str, allow_dirty: bool = False,
              git_changes: Callable[[], list[str]] = tracked_changes) -> str:
    actual = file_sha256(manifest)
    if actual != expect_sha.strip().lower():
        raise PreflightError(f"manifest sha256 mismatch: expected {expect_sha}, got {actual}")
    if not allow_dirty:
        dirty = git_changes()
        if dirty:
            raise PreflightError("tracked changes under src/ or validation/: " + "; ".join(dirty[:5]))
    return actual


def tool_provenance() -> dict:
    prov = {"repo_git_commit": subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT,
                                              capture_output=True, text=True).stdout.strip()}
    try:
        import dock2md
        prov["dock2md_version"] = getattr(dock2md, "__version__", "unknown")
        prov["dock2md_source"] = str(Path(dock2md.__file__).resolve())
    except Exception as exc:  # noqa: BLE001
        prov["dock2md_version"] = f"unavailable: {exc}"
    try:
        r = subprocess.run(["dock2md", "--version"], capture_output=True, text=True, timeout=60)
        prov["dock2md_cli_version"] = (r.stdout + r.stderr).strip()[:200]
    except Exception as exc:  # noqa: BLE001
        prov["dock2md_cli_version"] = f"unavailable: {exc}"
    return prov


# --------------------------------------------------------------------------
# checkpoint
# --------------------------------------------------------------------------

def load_checkpoint(path: Path) -> dict:
    if Path(path).exists():
        return json.loads(Path(path).read_text())
    return {"meta": {}, "results": {}}


def save_checkpoint(path: Path, ck: dict) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + f".tmp{os.getpid()}")
    tmp.write_text(json.dumps(ck, indent=1, sort_keys=True))
    os.replace(tmp, path)


# --------------------------------------------------------------------------
# per-system work
# --------------------------------------------------------------------------

def _extract(entry: dict, cache_dir: Path, sys_dir: Path):
    """Population B's extraction, reused unchanged (lazy import: it pulls in dock2md)."""
    sys.path.insert(0, str(REPO_ROOT))
    from validation.run_population_b_confirmatory import extract_inputs_from_cif
    return extract_inputs_from_cif(entry["pdb_id"], entry["ccd_id"], cache_dir / "cif_cache",
                                   cache_dir / "ccd" / "cache", sys_dir)


def build_command(protein: Path, ligand: Path, ccd_ideal: Path, out: Path) -> list[str]:
    return ["dock2md", "build", "-r", str(protein), "-d", str(ligand), "-l", str(ccd_ideal),
            "--engine", "generic", "--mode", "md", "--include-hetatm", "--overwrite", "-o", str(out)]


def run_command(cmd: list[str], timeout: int) -> tuple[int | None, str, bool]:
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        return r.returncode, r.stdout + r.stderr, False
    except subprocess.TimeoutExpired as exc:
        out = (exc.stdout or b"") if not isinstance(exc.stdout, str) else exc.stdout
        err = (exc.stderr or b"") if not isinstance(exc.stderr, str) else exc.stderr
        text = (out.decode(errors="replace") if isinstance(out, bytes) else out) + \
               (err.decode(errors="replace") if isinstance(err, bytes) else err)
        return None, text, True


def run_system(entry: dict, out_dir: str, cache_dir: str, timeout: int,
               extract: Callable | None = None, runner: Callable | None = None) -> dict:
    """One attempt, no retry. Never raises: every failure becomes a record."""
    sid = f"{entry['pdb_id']}_{entry['ccd_id']}"
    sys_dir = Path(out_dir) / sid
    rec = {"system": sid, "stratum": entry.get("stratum"), "exit_code": None, "first_error": ""}
    try:
        sys_dir.mkdir(parents=True, exist_ok=True)
        extracted = (extract or _extract)(entry, Path(cache_dir), sys_dir)
    except Exception as exc:  # noqa: BLE001
        return {**rec, "status": "crashed", "reason": "extraction_exception",
                "first_error": f"{type(exc).__name__}: {exc}"[:300]}
    if not extracted:
        return {**rec, "status": "crashed", "reason": "input_extraction_failed",
                "first_error": "extract_inputs_from_cif returned None (CIF/CCD missing, ligand "
                               "residue not found, or bond-order assignment failed)"}
    protein, ligand, ccd_ideal = extracted[0], extracted[1], extracted[2]
    cmd = build_command(Path(protein), Path(ligand), Path(ccd_ideal), sys_dir / "build")
    try:
        rc, text, timed_out = (runner or run_command)(cmd, timeout)
    except Exception as exc:  # noqa: BLE001
        return {**rec, "status": "crashed", "reason": "launch_failure",
                "first_error": f"{type(exc).__name__}: {exc}"[:300]}
    status, reason = classify_outcome(rc, text, timed_out)
    return {**rec, "status": status, "reason": reason, "exit_code": rc,
            "first_error": "" if status == "success" else first_error_line(text)}


# --------------------------------------------------------------------------
# orchestration
# --------------------------------------------------------------------------

def execute(entries: list[dict], out_dir: Path, cache_dir: Path, checkpoint: Path,
            workers: int, timeout: int, meta: dict, worker_fn: Callable = run_system) -> dict:
    ck = load_checkpoint(checkpoint)
    ck["meta"] = {**ck.get("meta", {}), **meta}
    todo = [e for e in entries if f"{e['pdb_id']}_{e['ccd_id']}" not in ck["results"]]
    print(f"{len(entries) - len(todo)} already recorded (never re-run); {len(todo)} to run")

    def record(rec: dict) -> None:
        ck["results"][rec["system"]] = rec
        save_checkpoint(checkpoint, ck)
        print(f"{rec['system']}: {rec['status']} {rec.get('reason', '')}", flush=True)

    if workers <= 1:
        for e in todo:
            record(worker_fn(e, str(out_dir), str(cache_dir), timeout))
    else:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            futs = {ex.submit(worker_fn, e, str(out_dir), str(cache_dir), timeout): e for e in todo}
            for f in as_completed(futs):
                e = futs[f]
                try:
                    rec = f.result()
                except Exception as exc:  # noqa: BLE001  (worker process died)
                    rec = {"system": f"{e['pdb_id']}_{e['ccd_id']}", "stratum": e.get("stratum"),
                           "status": "crashed", "reason": "worker_process_failure",
                           "exit_code": None, "first_error": f"{type(exc).__name__}: {exc}"[:300]}
                record(rec)
    return ck


def summarize(ck: dict) -> dict:
    tally = {s: 0 for s in STATUSES}
    reasons: dict[str, int] = {}
    for r in ck["results"].values():
        tally[r["status"]] += 1
        if r["status"] != "success":
            key = f"{r['status']}:{r.get('reason', '')}"
            reasons[key] = reasons.get(key, 0) + 1
    return {"tally": tally, "non_success_reasons": reasons}


def run_stereo_checks(ck: dict, manifest: Path, out_dir: Path, cache_dir: Path) -> dict:
    """Separate and simple: only successful builds are checked.

    * InChI check: validation/check_deposit_stereo_inchi.py on the build output.
    * RDKit check: validation/check_deposit_stereoisomer.py run as a subprocess
      (it executes at import, so it cannot be imported). It reads CCD ideals from
      a Population-B-specific hard-coded directory; a failure there is recorded
      verbatim, not worked around.
    """
    sys.path.insert(0, str(REPO_ROOT))
    from validation import check_deposit_stereo_inchi as inchi
    ok = {s for s, r in ck["results"].items() if r["status"] == "success"}
    entries = [e for e in yaml.safe_load(Path(manifest).read_text())["entries"]
               if f"{e['pdb_id']}_{e['ccd_id']}" in ok]
    out: dict = {"inchi": {}, "rdkit": {}}
    for e in entries:
        sid = f"{e['pdb_id']}_{e['ccd_id']}"
        hits = sorted(Path(out_dir).glob(inchi.DEFAULT_SDF_GLOB.format(system_id=sid)))
        out["inchi"][sid] = inchi.check_system(e["ccd_id"], hits[0] if hits else None,
                                               cache_dir / "ccd" / "cif")
        r = subprocess.run([sys.executable, str(REPO_ROOT / "validation" / "check_deposit_stereoisomer.py"), sid],
                           capture_output=True, text=True, env={**os.environ, "CASEDIR": str(out_dir),
                                "CCD_CACHE": str(cache_dir / "ccd" / "cache")})
        out["rdkit"][sid] = (r.stdout + r.stderr).strip()[-400:]
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    ap.add_argument("--expect-manifest-sha256", required=True)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    ap.add_argument("--checkpoint", type=Path, default=None)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--timeout", type=int, default=900)
    ap.add_argument("--limit", type=int, default=None, help="dry run: first N manifest entries only")
    ap.add_argument("--allow-dirty", action="store_true", help="tests only")
    ap.add_argument("--stereo-checks", action="store_true")
    a = ap.parse_args(argv)

    try:
        sha = preflight(a.manifest, a.expect_manifest_sha256, a.allow_dirty)
    except PreflightError as exc:
        print(f"REFUSING TO START: {exc}", file=sys.stderr)
        return 2
    entries = yaml.safe_load(a.manifest.read_text())["entries"]
    if a.limit is not None:
        entries = entries[:a.limit]
    checkpoint = a.checkpoint or (a.out_dir / "population_c_checkpoint.json")
    meta = {"manifest": str(a.manifest), "manifest_sha256": sha, "timeout_s": a.timeout,
            "started": dt.datetime.now(dt.timezone.utc).isoformat(), **tool_provenance()}
    ck = execute(entries, a.out_dir, a.cache_dir, checkpoint, a.workers, a.timeout, meta)
    summ = summarize(ck)
    print(json.dumps(summ, indent=1))
    if a.stereo_checks:
        sc = run_stereo_checks(ck, a.manifest, a.out_dir, a.cache_dir)
        (a.out_dir / "population_c_stereo_checks.json").write_text(json.dumps(sc, indent=1, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
