"""Re-run S4 on VAL-005/VAL-006 frames under this build; compare to its own first run.

Persistence note (added 2026-09-29, AFTER the original 2026-09-29 determinism run): the original
script compared in memory and only printed ``{"build","rechecked","differs_from_own_first_run"}``,
so the 202-frame determinism claim of EV-BENCH-232 has no retained per-run artifact. This script
now additionally writes, under ``<results>/determinism/<build>/plip_s4/``, the re-run interaction
sets, the first-run sets they were compared against, and a summary JSON (versions, binary sha256).
That is a change for FUTURE checks only; it does not create artifacts for the original run. The
comparison, the frames rechecked and the printed JSON are unchanged. Persistence is best-effort:
a failure there is reported on stderr and never alters the comparison result or the exit status.
"""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent  # was a hardcoded canonical-checkout path; runnable from any checkout
sys.path.insert(0, str(HERE))
from run_plip_build import analyze
from concurrent.futures import ProcessPoolExecutor
R = Path("/mnt/d/Research_works/Dock2MD/dn014_option_a/results")
build = Path(sys.prefix).name
F = json.loads((HERE.parent / "data" / "manifests" / "dn014_option_a_c3b_frames.json").read_text())
first = {r["key"]: r for r in json.loads((R / build / "plip_results.json").read_text())["results"]}
tasks = [(f"C3b/{e['system']}/{e['frame']}", e["path"], e["sha256"], "MOL") for e in F["frames"]
         if e["system"] in ("VAL-005_1CIL", "VAL-006_1HXW")]


def _sha256(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _obabel_sha256_by_build():
    """obabel binary sha256 per build: live binary if the env still exists, else the recorded file."""
    out = {}
    for name in ("dn014-bdecl", "dn014-bcand"):
        entry = {}
        live = Path(sys.prefix).parent / name / "bin" / "obabel"
        if live.is_file():
            entry["live_sha256"] = _sha256(live)
        rec = R.parent / "envs" / f"{name}.binaries.sha256"
        if rec.is_file():
            for line in rec.read_text().splitlines():
                digest, _, path = line.partition("  ")
                if path.endswith("/bin/obabel"):
                    entry["recorded_sha256"] = digest
        out[name] = entry
    return out


def _persist(again, first_run, diff):
    """Best-effort: write re-run sets, first-run sets and a summary; never overwrite, never raise."""
    try:
        from datetime import datetime, timezone
        from importlib.metadata import version
        from openbabel import openbabel as ob
        d = R / "determinism" / build / "plip_s4"
        d.mkdir(parents=True, exist_ok=True)
        stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")

        def write(name, obj):
            target = d / name
            if target.exists():  # never overwrite an earlier determinism record
                target = d / f"{target.stem}.{stamp}{target.suffix}"
            with open(target, "x") as fh:
                json.dump(obj, fh, indent=1)
            return target.name

        keys = [r["key"] for r in again]
        files = {
            "rerun_sets": write("rerun_sets.json", {r["key"]: r for r in again}),
            "first_run_sets": write("first_run_sets.json", {k: first_run[k] for k in keys}),
        }
        write("plip_determinism.json", {
            "build": build, "rechecked": len(tasks), "differs_from_own_first_run": diff,
            "generated_utc": stamp, "files": files,
            "versions": {"OBReleaseVersion": ob.OBReleaseVersion(), "plip": version("plip"),
                         "python": sys.version.split()[0], "prefix": sys.prefix},
            "obabel_sha256": _obabel_sha256_by_build(),
            "note": "persistence added after the 2026-09-29 run; see module docstring",
        })
    except Exception as exc:  # noqa: BLE001 - persistence must not turn the check into a crash
        print(f"WARNING: determinism artifacts not persisted: {type(exc).__name__}: {exc}", file=sys.stderr)


if __name__ == "__main__":
    with ProcessPoolExecutor(8) as p:
        again = list(p.map(analyze, tasks, chunksize=4))
    norm = lambda x: sorted(tuple(y) for y in (x or []))
    diff = [r["key"] for r in again if norm(r.get("interactions")) != norm(first[r["key"]].get("interactions"))]
    print(json.dumps({"build": build, "rechecked": len(tasks), "differs_from_own_first_run": diff}))
    _persist(again, first, diff)
