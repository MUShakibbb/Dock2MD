"""
Post-run analysis of the Validation G Stage 3 corrected re-run (DD-244).

Implements the rules frozen in docs/validation/VAL_G_STAGE3_RERUN_FREEZE.md
before execution, and nothing else:

- §3.2  the shared-step-evaluable set E, derived mechanically;
- §3.4  a cause category for every system outside E (first matching rule);
- §4    every endpoint on the 120 and on E, with the per-arm outcome
        breakdown, and the original run (EV-BENCH-221) restricted to its own E
        as the labelled sensitivity comparison;
- §5.1  run-to-run reproducibility on systems in E of both runs;
- §5.2  Arm 1 ligand identity (SDF bodies, Open Babel header line excluded).

It also reconstructs per-arm wall time from artifact modification times,
because the harness never assigns ArmOutcome.execution_time_s (issue #201).
Those figures are labelled reconstructed and are not harness measurements.

Statistics come from the harness's own generate_benchmark_summary, applied
to subsets of the recorded triads, so the tests are exactly the frozen ones.

Usage:
    python -m validation.analyze_val_g_stage3_rerun_dd244 \
        --rerun-report <val_g_stage3_rerun_dd244_report.json> \
        --rerun-runs <.../stage3_rerun_dd244/runs> \
        --original-report validation/data/reports/val_g_stage3_report.json \
        --original-runs <.../stage3/runs> \
        --output validation/data/reports/val_g_stage3_rerun_dd244_analysis.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import statistics
from collections import Counter
from pathlib import Path
from typing import Any

import yaml

from validation.stage3_execution_harness import SystemTriadResult, generate_benchmark_summary

ARMS = ("arm1", "arm2", "arm3")

# §3.2 -- a system is outside E exactly when all three arms carry TOOL_LIMIT
# with the identical detail, and that detail begins with one of these.
SHARED_STEP_PREFIXES = (
    "Failed to retrieve mmCIF coordinates",
    "Failed to resolve CCD ideal template",
    "Failed to extract crystallographic ligand",
    "Receptor preparation failed",
)

MANIFEST_SHA256_PREFIX = "87740c5f"  # §1: the cohort is unchanged


def system_key(t: dict[str, Any]) -> str:
    return f"{t['pdb_id']}_{t['ccd_id']}"


def in_e(t: dict[str, Any]) -> bool:
    arms = [t[a] for a in ARMS]
    if not all(a["param_status"] == "TOOL_LIMIT" for a in arms):
        return True
    details = {a.get("detail") or "" for a in arms}
    if len(details) != 1:
        return True
    return not details.pop().startswith(SHARED_STEP_PREFIXES)


def exclusion_cause(output: str) -> str:
    """§3.4: the first matching rule, applied to the recorded output."""
    if output.startswith(("Failed to retrieve", "Failed to resolve")):
        return "MMCIF_OR_CCD_RETRIEVAL"
    if "Failed to extract crystallographic ligand" in output:
        return "LIGAND_EXTRACTION"
    if any(all(h in line for h in ("HIE", "HID", "HIP")) for line in output.splitlines()):
        return "HIS_TAUTOMER_TIE"
    if "wanted_altloc" in output or "alternate location" in output:
        return "ALTLOC_PER_RESIDUE"
    if "unknown residues" in output or "chemical templates" in output:
        return "UNKNOWN_RESIDUE"
    if "Template matching failed" in output:
        return "TEMPLATE_MATCH"
    return "OTHER"


def recorded_output(t: dict[str, Any]) -> str:
    a = t["arm1"]
    return "\n".join(x for x in (a.get("detail"), a.get("error_log")) if x)


def outcome_breakdown(triads: list[dict[str, Any]]) -> dict[str, dict[str, int]]:
    return {a: dict(sorted(Counter(t[a]["param_status"] for t in triads).items())) for a in ARMS}


def summarise(triads: list[dict[str, Any]], manifest: dict[str, Any]) -> dict[str, Any]:
    objs = [SystemTriadResult.from_dict(t) for t in triads]
    return {
        "n": len(triads),
        "outcome_breakdown": outcome_breakdown(triads),
        "summary": generate_benchmark_summary(objs, manifest),
    }


def reproducibility(orig: dict[str, dict], rerun: dict[str, dict]) -> dict[str, Any]:
    """§5.1: every inconsistency is reported; none is resolved by choosing a run."""
    fields = ("param_status", "valid", "tier2_faithful", "formal_charge_assigned", "best_rmsd", "top_rmsd")
    common = sorted(set(orig) & set(rerun))
    findings = []
    for key in common:
        for arm in ARMS:
            for f in fields:
                a, b = orig[key][arm].get(f), rerun[key][arm].get(f)
                if a != b:
                    findings.append({"system": key, "arm": arm, "field": f, "original": a, "rerun": b})
    by_field = Counter(f"{x['arm']}.{x['field']}" for x in findings)
    return {
        "n_common_systems": len(common),
        "n_systems_with_any_difference": len({x["system"] for x in findings}),
        "differences_by_arm_field": dict(sorted(by_field.items())),
        "differences": findings,
    }


def sdf_body(path: Path) -> str:
    """As frozen (§5.2): the SDF with each record's line 2 (program/timestamp) removed.

    Line 1 is the title, which Open Babel fills with the input file's path, so
    it names the run directory and differs between any two runs; it is
    removed as well, since it carries no chemistry.
    """
    kept = []
    for rec in path.read_text(encoding="utf-8").split("$$$$"):
        lines = rec.lstrip("\n").splitlines()
        kept.append("\n".join(lines[2:]))
    return "$$$$".join(kept)


def sdf_connection_table(path: Path) -> str:
    """Supplementary: atoms and bonds only (header and property blocks removed)."""
    kept = []
    for rec in path.read_text(encoding="utf-8").split("$$$$"):
        lines = rec.lstrip("\n").splitlines()
        body = []
        for line in lines[3:]:
            if line.startswith("M  END"):
                break
            body.append(line)
        kept.append("\n".join(body))
    return "$$$$".join(kept)


def arm1_ligand_identity(common: list[str], orig_runs: Path, rerun_runs: Path) -> dict[str, Any]:
    """§5.2: identical bodies support, without proving, the same Open Babel build."""
    body_same, body_diff, ct_same, ct_diff, missing = [], [], [], [], []
    for key in common:
        a = orig_runs / key / "arm1" / "ligand_arm1.sdf"
        b = rerun_runs / key / "arm1" / "ligand_arm1.sdf"
        if not (a.exists() and b.exists()):
            missing.append({"system": key, "original": a.exists(), "rerun": b.exists()})
            continue
        (body_same if sdf_body(a) == sdf_body(b) else body_diff).append(key)
        (ct_same if sdf_connection_table(a) == sdf_connection_table(b) else ct_diff).append(key)
    return {
        "as_frozen_body": {"n_compared": len(body_same) + len(body_diff),
                           "identical": len(body_same), "different": body_diff},
        "supplementary_connection_table_only": {
            "label": "atoms and bonds only; added post hoc because the frozen comparison is "
                     "confounded by an input difference (the original crystal_ligand.pdb carries "
                     "a COMPND record that Open Babel copies into an SDF property)",
            "n_compared": len(ct_same) + len(ct_diff), "identical": len(ct_same), "different": ct_diff},
        "missing": missing,
    }


def _last_mtime(d: Path) -> float | None:
    times = [p.stat().st_mtime for p in d.rglob("*") if p.is_file()]
    return max(times) if times else None


def reconstructed_times(rerun_runs: Path, keys: list[str]) -> dict[str, Any]:
    """
    Arms run sequentially (common -> arm1 -> arm2 -> arm3, stage3_dispatchers
    execute_system). An arm's reconstructed time is the gap between the last
    artifact written by the preceding stage and its own last artifact. That
    includes harness overhead between stages and cannot see time spent before
    the preceding stage's last write, so it is an approximation, not a
    measurement.
    """
    per_arm: dict[str, list[float]] = {a: [] for a in ARMS}
    per_system = {}
    for key in keys:
        d = rerun_runs / key
        prev = _last_mtime(d / "common")
        row = {}
        for arm in ARMS:
            end = _last_mtime(d / arm)
            if prev is None or end is None or end < prev:
                row[arm] = None
            else:
                row[arm] = round(end - prev, 1)
                per_arm[arm].append(end - prev)
                prev = end
        per_system[key] = row
    def stats(v: list[float]) -> dict[str, Any]:
        if not v:
            return {"n": 0}
        return {"n": len(v), "median_s": round(statistics.median(v), 1),
                "mean_s": round(statistics.fmean(v), 1), "max_s": round(max(v), 1),
                "total_h": round(sum(v) / 3600, 2)}
    return {
        "label": "RECONSTRUCTED from artifact modification times, not harness-measured (issue #201)",
        "method": reconstructed_times.__doc__.strip(),
        "per_arm": {a: stats(v) for a, v in per_arm.items()},
        "per_system": per_system,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--rerun-report", type=Path, required=True)
    ap.add_argument("--rerun-runs", type=Path, required=True)
    ap.add_argument("--original-report", type=Path, required=True)
    ap.add_argument("--original-runs", type=Path, required=True)
    ap.add_argument("--manifest", type=Path, default=Path("validation/data/manifests/val_g_stage3.yaml"))
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()

    manifest_bytes = args.manifest.read_bytes()
    manifest_sha = hashlib.sha256(manifest_bytes).hexdigest()
    if not manifest_sha.startswith(MANIFEST_SHA256_PREFIX):
        raise SystemExit(f"manifest SHA-256 {manifest_sha[:12]}... is not the frozen cohort ({MANIFEST_SHA256_PREFIX}...)")
    manifest = yaml.safe_load(manifest_bytes)

    rerun = json.loads(args.rerun_report.read_text(encoding="utf-8"))["triads"]
    orig = json.loads(args.original_report.read_text(encoding="utf-8"))["triads"]
    for name, triads in (("re-run", rerun), ("original", orig)):
        if len(triads) != 120:
            raise SystemExit(f"{name} report has {len(triads)} triads, expected 120")

    rerun_e = [t for t in rerun if in_e(t)]
    orig_e = [t for t in orig if in_e(t)]
    excluded = [
        {"system": system_key(t), "stratum": t.get("stratum"),
         "cause": exclusion_cause(recorded_output(t)), "recorded_output": recorded_output(t)}
        for t in rerun if not in_e(t)
    ]
    common_e = sorted({system_key(t) for t in rerun_e} & {system_key(t) for t in orig_e})

    result = {
        "freeze": "docs/validation/VAL_G_STAGE3_RERUN_FREEZE.md",
        "manifest_sha256": manifest_sha,
        "rerun": {
            "all_120_primary": summarise(rerun, manifest),
            "E_companion": summarise(rerun_e, manifest),
            "E_size": len(rerun_e),
            "E_size_predicted": 109,
            "excluded": excluded,
            "excluded_by_cause": dict(sorted(Counter(x["cause"] for x in excluded).items())),
        },
        "sensitivity_original_run_restricted_to_its_E": {
            "label": "original run, defective receptor step (DD-244); "
                     f"{len(orig_e)}/120 reached the comparison",
            **summarise(orig_e, manifest),
        },
        "reproducibility_5_1": reproducibility(
            {system_key(t): t for t in orig_e}, {system_key(t): t for t in rerun_e}),
        "arm1_ligand_identity_5_2": arm1_ligand_identity(common_e, args.original_runs, args.rerun_runs),
        "execution_time_reconstructed": reconstructed_times(args.rerun_runs, [system_key(t) for t in rerun_e]),
    }
    args.output.write_text(json.dumps(result, indent=1, default=str) + "\n", encoding="utf-8")
    r = result["rerun"]
    print(f"E = {r['E_size']} (predicted ~{r['E_size_predicted']}); excluded by cause: {r['excluded_by_cause']}")
    print(f"original E = {len(orig_e)}; common = {len(common_e)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
