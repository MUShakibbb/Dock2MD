"""Re-score Validation G's stored ligand outputs under pre-specified oracle variants (DD-446).

No arm is re-run. The inputs are the stored arm SDFs and the CCD ideal SDFs; the
definitions of the variants, the gate and the reading of every outcome are frozen in
``docs/validation/VAL_G_ORACLE_RESCORE_FREEZE.md`` before this script is run on them.

Variants (V0 is the primary of record and is unchanged):

* V0   the executed oracle ``evaluate_tier2_fidelity``, called unchanged.
* V1   protonation-insensitive: the executed oracle with step 4 (per-atom formal charge) switched
       off and nothing else changed. Hydrogens are removed by the oracle, so H counts do not matter.
       Where a charged group is drawn in a different resonance form, step 3 can still disagree;
       such systems are listed by reason, not hidden.
* V2a  V1 and the arm's net formal charge equals the frozen manifest ``properties.formal_charge``.
* V2b  as V2a, with the target corrected only for the two named defects of DD-447.

Run with ``python -m validation.rescore_val_g_oracle_variants``.
"""
from __future__ import annotations

import argparse
import hashlib
import inspect
import json
import sys
import textwrap
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import yaml
from rdkit import Chem
from scipy.stats import binomtest

from validation.stage3_execution_harness import evaluate_tier2_fidelity

REPO = Path(__file__).resolve().parent.parent
VARIANTS = ("v0", "v1", "v2a", "v2b")

# DD-447: the only corrections V2b applies, fixed before any arm outcome is computed.
# Three neutral nitro compounds labelled +1, and 8K5J_AVJ (a betaine whose raw +1 the function
# returns early), both physiologically net 0.
V2B_TARGET_CORRECTIONS = {
    "9JVI_A1EDG": 0,
    "9JR6_A1L38": 0,
    "9JW4_A1EDH": 0,
    "8K5J_AVJ": 0,
}


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _load(path: Path, sanitize: bool) -> Chem.Mol | None:
    return next(Chem.SDMolSupplier(str(path), removeHs=False, sanitize=sanitize), None)


def net_charge(mol: Chem.Mol) -> int:
    """Net formal charge as the stage-3 dispatchers take it (sum of atom formal charges)."""
    return sum(a.GetFormalCharge() for a in mol.GetAtoms())


def _build_v1_oracle():
    """The executed oracle with step 4 (per-atom formal charge) disabled and nothing else changed.

    Derived from the harness source so that steps 1-3 and 5 stay byte-identical to the executed
    oracle, which a copy of the logic could not guarantee. ``stage3_execution_harness.py`` is pinned
    by the template-comparator freeze, so it is not edited. Exactly one replacement must occur.
    """
    src = textwrap.dedent(inspect.getsource(evaluate_tier2_fidelity))
    marker = "if r_atom.GetFormalCharge() != p_atom.GetFormalCharge():"
    if src.count(marker) != 1:
        raise RuntimeError("harness step 4 changed; V1 must be re-derived and re-frozen")
    namespace: dict[str, Any] = {}
    exec(compile(src.replace(marker, "if False:").replace(
        "def evaluate_tier2_fidelity(", "def evaluate_tier2_fidelity_v1("), "<v1>", "exec"),
        vars(inspect.getmodule(evaluate_tier2_fidelity)), namespace)
    return namespace["evaluate_tier2_fidelity_v1"]


_V1_ORACLE = _build_v1_oracle()


def evaluate_v1(arm_mol: Chem.Mol, ref_mol: Chem.Mol) -> tuple[bool, str]:
    ok, reason, _ = _V1_ORACLE(arm_mol, ref_mol)
    return bool(ok), reason


def score_arm(arm_sdf: Path, ref_mol: Chem.Mol, target_a: int, target_b: int) -> dict[str, Any]:
    arm_mol = _load(arm_sdf, sanitize=False)
    if arm_mol is None:
        return {"scored": False, "reason": "unparseable arm SDF"}
    v0, v0_reason, _ = evaluate_tier2_fidelity(arm_mol, ref_mol)
    v1, v1_reason = evaluate_v1(arm_mol, ref_mol)
    if v0 and not v1:
        raise RuntimeError("V1 stricter than V0: the derived oracle is broken")
    q = net_charge(arm_mol)
    return {
        "scored": True,
        "net_charge": q,
        "v0": bool(v0),
        "v1": bool(v1),
        "v2a": bool(v1 and q == target_a),
        "v2b": bool(v1 and q == target_b),
        "v0_reason": v0_reason,
        "v1_reason": v1_reason,
    }


def mcnemar_exact(a_ok: list[bool], b_ok: list[bool]) -> dict[str, Any]:
    n10 = sum(1 for a, b in zip(a_ok, b_ok) if a and not b)
    n01 = sum(1 for a, b in zip(a_ok, b_ok) if b and not a)
    n = n10 + n01
    p = 1.0 if n == 0 else float(binomtest(n10, n, 0.5).pvalue)
    return {"n": len(a_ok), "a_only": n10, "b_only": n01,
            "both": sum(1 for a, b in zip(a_ok, b_ok) if a and b),
            "neither": sum(1 for a, b in zip(a_ok, b_ok) if not a and not b),
            "exact_p_two_sided": round(p, 6)}


def rows_for(systems: list[dict], arm: str, variant: str, only: set[str] | None = None) -> list[bool]:
    out = []
    for s in systems:
        if only is not None and s["id"] not in only:
            continue
        rec = s["arms"].get(arm, {})
        out.append(bool(rec.get("t1") and rec.get("scored") and rec.get(variant)))
    return out


def build(args: argparse.Namespace) -> dict[str, Any]:
    manifest = yaml.safe_load(args.manifest.read_text())
    entries = {f"{e['pdb_id']}_{e['ccd_id']}": e for e in manifest["entries"]}
    rep208 = json.loads(args.report_208.read_text())
    repcmp = json.loads(args.report_comparator.read_text())

    systems: dict[str, dict[str, Any]] = {}
    gate_fail: list[str] = []
    ref_hash_fail: list[str] = []

    def ensure(sid: str, stratum: str) -> dict[str, Any] | None:
        if sid in systems:
            return systems[sid]
        e = entries[sid]
        ref_path = args.runs_208 / sid / "common" / f"{e['ccd_id']}_ideal.sdf"
        if not ref_path.exists():
            return None
        if _sha256(ref_path) != e["provenance"]["ccd_sha256"]:
            ref_hash_fail.append(sid)
        ref = _load(ref_path, sanitize=True)
        target_a = int(e["properties"]["formal_charge"])
        systems[sid] = {"id": sid, "stratum": stratum, "ref": ref, "target_a": target_a,
                        "target_b": V2B_TARGET_CORRECTIONS.get(sid, target_a), "arms": {}}
        return systems[sid]

    def add(sid: str, stratum: str, arm: str, rec: dict, arm_sdf: Path) -> None:
        s = ensure(sid, stratum)
        if s is None or rec["param_status"] == "TOOL_LIMIT" or not arm_sdf.exists() or s["ref"] is None:
            (systems.setdefault(sid, {"id": sid, "stratum": stratum, "arms": {}}))["arms"].setdefault(
                arm, {"t1": False, "scored": False, "status": rec["param_status"]})
            return
        scored = score_arm(arm_sdf, s["ref"], s["target_a"], s["target_b"])
        scored.update({"t1": bool(rec["tier1_feasible"]), "status": rec["param_status"],
                       "recorded_tier2": bool(rec["tier2_faithful"])})
        if scored["scored"] and scored["v0"] != scored["recorded_tier2"]:
            gate_fail.append(f"{sid}:{arm}")
        s["arms"][arm] = scored

    for t in rep208["triads"]:
        sid = f"{t['pdb_id']}_{t['ccd_id']}"
        for arm in ("arm1", "arm2", "arm3"):
            if t.get(arm):
                add(sid, t["stratum"], arm, t[arm], args.runs_208 / sid / arm / f"ligand_{arm}.sdf")
    comparator_ids: set[str] = set()
    for s in repcmp["systems"]:
        sid = f"{s['pdb_id']}_{s['ccd_id']}"
        comparator_ids.add(sid)
        for arm in ("arm2", "arm4", "arm5"):
            if arm == "arm2":
                continue  # arm 2 of the comparator run is reported separately below
            if s["arms"].get(arm):
                add(sid, s["stratum"], f"cmp_{arm}", s["arms"][arm],
                    args.runs_cmp / sid / arm / f"ligand_{arm}.sdf")
        if s["arms"].get("arm2"):
            add(sid, s["stratum"], "cmp_arm2", s["arms"]["arm2"],
                args.runs_cmp / sid / "arm2" / "ligand_arm2.sdf")

    if gate_fail:
        raise SystemExit(f"GATE 0 FAILED: V0 does not reproduce the recorded verdict for {gate_fail[:10]}")

    rows = [s for s in systems.values() if s["arms"]]
    evaluable = {s["id"] for s in rows
                 if s["arms"].get("arm1", {}).get("status") != "TOOL_LIMIT" and "arm1" in s["arms"]}

    summary: dict[str, Any] = {}
    for variant in VARIANTS:
        block: dict[str, Any] = {"counts": {}, "contrasts": {}, "by_stratum": {}}
        for arm in ("arm1", "arm2", "arm3", "cmp_arm2", "cmp_arm4", "cmp_arm5"):
            pool = [s for s in rows if arm in s["arms"]]
            block["counts"][arm] = {
                "n_systems": len(pool),
                "p_md": sum(rows_for(pool, arm, variant)),
                "t2_only_all_stored": sum(1 for s in pool
                                          if s["arms"][arm].get("scored") and s["arms"][arm].get(variant)),
            }
        main = [s for s in rows if "arm1" in s["arms"]]
        for other in ("arm1", "arm3"):
            a, b = rows_for(main, "arm2", variant), rows_for(main, other, variant)
            block["contrasts"][f"arm2_vs_{other}_n120"] = mcnemar_exact(a, b)
            ev = [s for s in main if s["id"] in evaluable]
            block["contrasts"][f"arm2_vs_{other}_E108"] = mcnemar_exact(
                rows_for(ev, "arm2", variant), rows_for(ev, other, variant))
        cmp_pool = [s for s in rows if "cmp_arm2" in s["arms"]]
        for other in ("cmp_arm4", "cmp_arm5"):
            block["contrasts"][f"cmp_arm2_vs_{other}"] = mcnemar_exact(
                rows_for(cmp_pool, "cmp_arm2", variant), rows_for(cmp_pool, other, variant))
        for st in sorted({s["stratum"] for s in main}):
            sp = [s for s in main if s["stratum"] == st]
            block["by_stratum"][st] = {"n": len(sp),
                                       "arm1": sum(rows_for(sp, "arm1", variant)),
                                       "arm2": sum(rows_for(sp, "arm2", variant))}
        summary[variant] = block

    detail = [{"id": s["id"], "stratum": s["stratum"], "target_manifest": s.get("target_a"),
               "target_v2b": s.get("target_b"),
               "arms": {a: {k: v for k, v in r.items()} for a, r in s["arms"].items()}} for s in rows]
    return {
        "study": "Validation G oracle re-score (DD-446)",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S"),
        "script_sha256": _sha256(Path(__file__)),
        "inputs_sha256": {"manifest": _sha256(args.manifest), "report_208": _sha256(args.report_208),
                          "report_comparator": _sha256(args.report_comparator)},
        "gate0": {"v0_reproduces_recorded_tier2": True,
                  "n_arm_systems_checked": sum(1 for s in rows for r in s["arms"].values() if r.get("scored")),
                  "reference_sha256_mismatches": ref_hash_fail},
        "n_systems": len(rows), "n_evaluable_E": len(evaluable),
        "v2b_target_corrections": V2B_TARGET_CORRECTIONS,
        "status_counts": {a: dict(Counter(s["arms"][a]["status"] for s in rows if a in s["arms"]))
                          for a in ("arm1", "arm2", "arm3", "cmp_arm2", "cmp_arm4", "cmp_arm5")},
        "summary": summary,
        "systems": detail,
    }


def main(argv: list[str] | None = None) -> int:
    d = "/mnt/d/Research_works/Dock2MD/validation_g"
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--runs-208", type=Path, default=Path(f"{d}/stage3_rerun_208/runs"))
    p.add_argument("--runs-cmp", type=Path, default=Path(f"{d}/template_comparator/runs"))
    p.add_argument("--manifest", type=Path, default=REPO / "validation/data/manifests/val_g_stage3.yaml")
    p.add_argument("--report-208", type=Path,
                   default=REPO / "validation/data/reports/val_g_stage3_rerun_208_report.json")
    p.add_argument("--report-comparator", type=Path,
                   default=REPO / "validation/data/reports/val_g_template_comparator_report.json")
    p.add_argument("--out", type=Path,
                   default=REPO / "validation/data/reports/val_g_oracle_rescore_dd446.json")
    args = p.parse_args(argv)
    result = build(args)
    args.out.write_text(json.dumps(result, indent=1, sort_keys=False) + "\n")
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
