"""
validation/run_discrepancy_registry.py

Execution runner for the Validation F Population B **Reference-Discrepancy
Registry** -- the 138 frozen cases where Tier 1 (wwPDB CCD ideal chemistry)
and Tier 2 (deposited crystal coordinates) disagree on stereochemistry.

    validation/data/manifests/validation_f_population_b_discrepancies.yaml
    total_registered_discrepancies: 138   (candidate pool 2,485; 5.55%)
    frozen 2026-09-06

What this answers
-----------------
Not "how often does Dock2MD succeed" -- that is Population B's question and
it is already answered (EV-BENCH-220). The registry asks three narrower
things about cases where the two chemical authorities genuinely conflict:

  1. Does Dock2MD *identify* the contradiction at all?
  2. When it cannot be resolved safely, does it *refuse* (typed LER) rather
     than silently rewriting stereochemistry to match one authority?
  3. Where it does produce output, which authority won, and is that visible
     in the recorded evidence?

Why no new instrumentation
--------------------------
`run_single_complex_pop_b` from `run_population_b_confirmatory.py` is
imported and executed **unchanged**. The arms, the timeout (120 s), the
oracle set, the taxonomy classes and the normalization are the same code
that produced EV-BENCH-220, so a registry result is comparable with the
Population B result by construction rather than by argument. Only the
manifest, the artifact root and the aggregation differ.

Pre-registered endpoints (fixed before execution, never tuned after)
--------------------------------------------------------------------
Primary, per entry, arm P-xtal/F0 (the claim: `dock2md build -l <CCD>`):
  * `f0_status` -- frozen taxonomy class (CFS / SCE / LER / CRASH / EXCL).
  * `conflict_surfaced` -- True iff the F0 run recorded the disagreement:
    a non-zero return code, or at least one finding whose class or oracle
    text mentions stereo / chirality / E-Z / double-bond geometry. A run
    that returns 0 with no such finding has absorbed a known
    stereochemical contradiction without saying so -- that is the outcome
    this registry exists to count, and it is counted as a finding, not as
    a success.

Secondary: the same two fields for arm P-tmpl/F0. That arm runs
`reconstruct-ligand -c <complex> -l <CCD ideal>`, the template-anchored
DD-217 path; it is *not* a no-template arm, whatever EV-BENCH-220 called it.

`which_authority_won` was planned as a third secondary field and has been
removed (DD-228 correction, 2026-09-23). The findings it was to be derived
from never name an authority, so it could only restate CFS. Question 3 above
is answered by measuring the output coordinates, not the findings. DD-228
records that measurement.

Denominator: all 138. No entry is dropped for its outcome, and none is
retried into a different result; a crashed case is a CRASH.

Usage
-----
    PYTHONPATH=<repo>/src python validation/run_discrepancy_registry.py \
        [--workers 8] [--limit N]
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import os
import subprocess
from pathlib import Path
from typing import Optional
import sys
import time
import yaml

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "validation"))

from run_population_b_confirmatory import (  # noqa: E402
    DEFAULT_CCD_CACHE,
    DEFAULT_CIF_DIR,
    get_git_commit,
    get_obabel_version,
    run_single_complex_pop_b,
)

# Data layout root; override off this machine (issue #119).
DATA_ROOT = Path(os.environ.get("DOCK2MD_DATA_ROOT", "/mnt/d/Research_works/Dock2MD"))

MANIFEST = (
    REPO_ROOT
    / "validation"
    / "data"
    / "manifests"
    / "validation_f_population_b_discrepancies.yaml"
)
ARTIFACT_DIR = DATA_ROOT / "validation_f/discrepancy_registry"
CHECKPOINT_FILE = ARTIFACT_DIR / "discrepancy_registry_checkpoint.json"
REPORT_PATH = (
    REPO_ROOT
    / "validation"
    / "data"
    / "reports"
    / "validation_f_discrepancy_registry_report.yaml"
)

_CONFLICT_TOKENS = (
    "stereo",
    "chiral",
    "inversion",
    "e/z",
    "double_bond",
    "double-bond",
    "planar",
    "ambiguous",
)


def _conflict_surfaced(arm: dict) -> bool:
    """True iff the run recorded the stereochemical disagreement."""
    if arm.get("returncode", 0) != 0:
        return True
    evaluation = arm.get("evaluation") or {}
    for finding in evaluation.get("findings") or []:
        blob = f"{finding.get('class', '')} {finding.get('oracle', '')} {finding.get('detail', '')}".lower()
        if any(token in blob for token in _CONFLICT_TOKENS):
            return True
    return False


# There is deliberately no "which authority won" field. The first version
# derived one from findings that never name an authority, so it returned
# "ccd" whenever the status was CFS: a restatement of CFS, not a measurement.
# CFS itself is judged on in-memory chiral tags, not on whether the output
# coordinates realise them (DD-228 correction; DD-242 closes that gap on the
# F0 path).


def classify(result: dict) -> dict:
    arms = result.get("arms", {})
    f0 = arms.get("p_xtal_f0", {})
    tmpl = arms.get("p_tmpl_f0", {})
    return {
        "pdb_id": result.get("pdb_id"),
        "ccd_id": result.get("ccd_id"),
        "f0_status": (f0.get("evaluation") or {}).get("status", f0.get("status", "CRASH")),
        "f0_conflict_surfaced": _conflict_surfaced(f0),
        "tmpl_status": (tmpl.get("evaluation") or {}).get("status", tmpl.get("status", "CRASH")),
        "tmpl_conflict_surfaced": _conflict_surfaced(tmpl),
    }


def _working_tree_dirty() -> Optional[bool]:
    """True if the checkout the runner executes from has uncommitted changes."""
    try:
        out = subprocess.run(["git", "status", "--porcelain"], capture_output=True,
                             text=True, cwd=Path(__file__).resolve().parent, check=True)
    except Exception:
        return None
    return bool(out.stdout.strip())


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--limit", type=int, default=None, help="Pilot only; not a result.")
    args = parser.parse_args()

    print("=== VALIDATION F: REFERENCE-DISCREPANCY REGISTRY (138) ===")
    t_start = time.time()

    manifest = yaml.safe_load(MANIFEST.read_text())
    entries = manifest["entries"]
    if args.limit:
        entries = entries[: args.limit]
        print(f"PILOT: limiting to {len(entries)} entries (not a registry result).")
    total = len(entries)
    print(f"Loaded {total} registry entries from the frozen manifest.")

    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)

    completed: dict[str, dict] = {}
    if CHECKPOINT_FILE.exists():
        try:
            for r in json.loads(CHECKPOINT_FILE.read_text()):
                completed[f"{r['pdb_id']}_{r['ccd_id']}"] = r
            print(f"Loaded checkpoint: {len(completed)} entries already executed.")
        except Exception as exc:  # a corrupt checkpoint must not become a silent reset
            print(f"WARNING: checkpoint unreadable ({exc}); starting fresh.")
            completed = {}

    remaining = [e for e in entries if f"{e['pdb_id']}_{e['ccd_id']}" not in completed]
    print(f"Remaining: {len(remaining)}")

    results = list(completed.values())
    worker_errors: list[dict] = []

    if remaining:
        with ProcessPoolExecutor(max_workers=args.workers) as executor:
            futures = {
                executor.submit(
                    run_single_complex_pop_b,
                    entry,
                    DEFAULT_CIF_DIR,
                    DEFAULT_CCD_CACHE,
                    ARTIFACT_DIR,
                ): entry
                for entry in remaining
            }
            for fut in as_completed(futures):
                entry = futures[fut]
                sys_id = f"{entry['pdb_id']}_{entry['ccd_id']}"
                try:
                    res = fut.result()
                    results.append(res)
                    completed[sys_id] = res
                    tmp_cp = CHECKPOINT_FILE.with_suffix(f".tmp.{os.getpid()}")
                    tmp_cp.write_text(json.dumps(results, indent=2))
                    os.replace(tmp_cp, CHECKPOINT_FILE)
                    cls = classify(res)
                    print(
                        f"[{len(results)}/{total}] {sys_id}: "
                        f"F0={cls['f0_status']} surfaced={cls['f0_conflict_surfaced']}"
                    )
                except Exception as exc:
                    # Recorded, never dropped: a worker exception must not
                    # shrink the denominator silently.
                    worker_errors.append({"system": sys_id, "error": str(exc)[:500]})
                    print(f"ERROR {sys_id}: {exc}")

    classified = [classify(r) for r in results]
    order = {f"{e['pdb_id']}_{e['ccd_id']}": i for i, e in enumerate(entries)}
    classified.sort(key=lambda c: order.get(f"{c['pdb_id']}_{c['ccd_id']}", 10**6))

    n = len(classified)
    if not args.limit and n != total:
        print(f"REFUSED: {n} of {total} registry entries produced a result "
              f"({len(worker_errors)} worker error(s)). The denominator is all "
              f"{total} frozen entries; no report is written from a partial run.",
              file=sys.stderr)
        return 2
    surfaced = sum(1 for c in classified if c["f0_conflict_surfaced"])
    report = {
        "benchmark": "Validation F Population B Reference-Discrepancy Registry (DD-228)",
        "cohort_version": manifest.get("cohort_version", "1.0-frozen"),
        "registry_frozen": manifest.get("generated_date"),
        "execution_date": time.strftime("%Y-%m-%d"),
        "total_registered_discrepancies": manifest.get("total_registered_discrepancies"),
        "candidate_pool_size": manifest.get("candidate_pool_size"),
        "evaluated": n,
        "pilot": bool(args.limit),
        "provenance": {
            "dock2md_commit": get_git_commit(),
            "working_tree_dirty": _working_tree_dirty(),
            "python_version": sys.version.split()[0],
            "openbabel_version": get_obabel_version(),
            "workers": args.workers,
            "runner": "validation/run_discrepancy_registry.py",
            "per_complex_instrument": "run_population_b_confirmatory.run_single_complex_pop_b (unmodified)",
        },
        "endpoints": {
            "primary": "f0_status under the frozen taxonomy, plus f0_conflict_surfaced",
            "success_criterion": (
                "as pre-registered (BENCHMARK_DESIGN, discrepancy registry): Dock2MD "
                "raises a loud refusal (LER) rather than silently corrupting chemistry "
                "(SCE). A silent return 0 on a genuine conflict is a finding, not a "
                "success (DD-217 invariant 2)."
            ),
            "status_scope_note": (
                "CFS is judged on in-memory chiral tags against the CCD oracle. It does "
                "not establish that the output coordinates realise those tags; see "
                "DD-228's correction and DD-242."
            ),
            "conflict_surfaced_definition": (
                "non-zero return code, or a finding whose class/oracle/detail mentions "
                "stereo, chirality, inversion, E/Z, double-bond geometry, planarity or ambiguity"
            ),
            "denominator": "all 138 frozen entries; none dropped for its outcome",
        },
        "summary": {
            "f0_conflict_surfaced": surfaced,
            "f0_conflict_absorbed_silently": n - surfaced,
            "f0_status_counts": {
                status: sum(1 for c in classified if c["f0_status"] == status)
                for status in sorted({c["f0_status"] for c in classified})
            },
            "tmpl_status_counts": {
                status: sum(1 for c in classified if c["tmpl_status"] == status)
                for status in sorted({c["tmpl_status"] for c in classified})
            },
        },
        "worker_errors": worker_errors,
        "entries": classified,
    }

    REPORT_PATH.parent.mkdir(parents=True, exist_ok=True)
    REPORT_PATH.write_text(yaml.safe_dump(report, sort_keys=False, default_flow_style=False))
    print(f"\nWrote {REPORT_PATH}")
    print(f"Summary: {json.dumps(report['summary'], indent=2)}")
    print(f"Elapsed: {time.time() - t_start:.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
