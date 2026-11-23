"""Extended release analysis for docs/validation/REDOCKING_EXTERNAL_RELEASE_PROTOCOL_2026-11-17.md.

Implements all pre-specified descriptive analyses (sections 6.1-6.6):
  6.1 Outcome accounting (succeeded/refused/crashed), top-1 (<=2.0 A, <=1.0 A),
      and best-of-9 sampling (<=2.0 A) vs ranking failures.
  6.2 Wrapper fidelity (A vs B, A vs B25, A vs C), independent spyrmsd check,
      autobox check, and seed-by-seed delta vs frozen EV-BENCH-300 Arm A.
  6.3 PoseBusters 0.6.5 (config="redock") validity at Seed 101 (Arm A top-scored
      + all-reconstructed poses vs frozen Arm B top-scored pose) and
      complex_all_poses.pdb structural deliverable checks.
  6.4 Static input-receptor compositional & active-site proximity (<5.0 A)
      stratification across all 85 Astex inputs, plus diagnostic pocket (<5.0 A)
      vs distal (>=5.0 A) audit of refused explicit-receptor targets.
  6.5 Seed consistency, DD-489 intermittent H-placement retry count audit, and
      refusal-message root-cause audit (#568/#586/#592).
  6.6 Descriptive per-run wall times.

Usage:
  python analyse_release.py \
      --data <astex_parent_dir> \
      --runs-a <release_runs_dir> \
      --runs-b <frozen_2026_11_12_runs_dir> \
      --out-md <analysis.md> \
      --out-json <analysis_summary.json>
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

THRESH = 2.0
THRESH_STRICT = 1.0
POCKET_CONTACT_A = 5.0

STD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "HID",
    "HIE", "HIP", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR",
    "TRP", "TYR", "VAL",
}
DIVALENT_METALS = {"ZN", "MG", "CA", "MN", "FE", "CU", "CO", "NI"}
ALKALI_METALS = {"NA", "K", "LI", "RB", "CS"}

PB_CHEM_COLS = (
    "mol_pred_loaded",
    "sanitization",
    "inchi_convertible",
    "all_atoms_connected",
    "no_radicals",
    "molecular_formula",
    "molecular_bonds",
    "double_bond_stereochemistry",
    "tetrahedral_chirality",
)
PB_INTRA_COLS = (
    "bond_lengths",
    "bond_angles",
    "internal_steric_clash",
    "aromatic_ring_flatness",
    "non-aromatic_ring_non-flatness",
    "double_bond_flatness",
    "internal_energy",
)
PB_INTER_COLS = (
    "protein-ligand_maximum_distance",
    "minimum_distance_to_protein",
    "minimum_distance_to_organic_cofactors",
    "minimum_distance_to_inorganic_cofactors",
    "minimum_distance_to_waters",
    "volume_overlap_with_protein",
    "volume_overlap_with_organic_cofactors",
    "volume_overlap_with_inorganic_cofactors",
    "volume_overlap_with_waters",
)
PB_VALID_COLS = PB_CHEM_COLS + PB_INTRA_COLS + PB_INTER_COLS


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1.0 + z * z / n
    c = (p + z * z / (2.0 * n)) / d
    h = z * math.sqrt(p * (1.0 - p) / n + z * z / (4.0 * n * n)) / d
    return (c - h, c + h)


def mcnemar_exact(b: int, c: int) -> float:
    from scipy.stats import binomtest

    n = b + c
    return 1.0 if n == 0 else float(binomtest(min(b, c), n, 0.5).pvalue)


def load_arm_runs(
    runs_dir: Path,
    arms: tuple[str, ...],
    allowed_ids: set[str] | None = None,
) -> dict[tuple[str, int, str], dict[str, Any]]:
    rows: dict[tuple[str, int, str], dict[str, Any]] = {}
    for arm in arms:
        arm_dir = runs_dir / arm
        if not arm_dir.exists():
            continue
        for f in arm_dir.glob("seed*/*/result.json"):
            r = json.loads(f.read_text(encoding="utf-8"))
            if allowed_ids is not None and r["id"] not in allowed_ids:
                continue
            if r["arm"] == "A":
                log_path = f.parent / "cmd.log"
                text = log_path.read_text(encoding="utf-8", errors="replace") if log_path.exists() else ""
                if r["cls"] != "succeeded":
                    r["cls_driver"] = r["cls"]
                    r["cls"] = "refused" if "DOCK2MD_OUTCOME: typed_error" in text else "crashed"
                else:
                    rep = f.parent / "out" / "validation_report.json"
                    if not rep.exists():
                        r["cls"] = "crashed"
                        r["note"] = "exit 0 without validation_report.json"
            rows[(r["arm"], int(r["seed"]), r["id"])] = r
    return rows


def published_vina(data: Path) -> dict[str, float]:
    pub: dict[str, float] = {}
    with (data / "posebusters_paper_results.csv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row["method"] == "vina" and row["dataset"] == "astex":
                key = f"{row['pdb_id'].upper()}_{row['ccd_id'].upper()}"
                try:
                    pub[key] = float(row["rmsd"])
                except ValueError:
                    pub[key] = float("nan")
    return pub


def classify_a_reason(log_text: str) -> tuple[str, str, list[str]]:
    """Return (coarse_category, error_line, cited_tokens) using DD-489/#568/#586/#592 text."""
    err_lines = [ln for ln in log_text.splitlines() if ln.startswith("ERROR: Dock2MD failed:")]
    err_line = err_lines[-1] if err_lines else (
        next((ln for ln in reversed(log_text.splitlines()) if "ERROR:" in ln), "")
    )
    if (
        "rcsb.org does not know" in err_line
        or "not available from rcsb.org" in err_line
        or "could not download" in err_line.lower()
    ):
        m_rc = re.search(r"residue\s+([A-Z0-9]{1,4})\b", err_line)
        toks = [m_rc.group(1).upper()] if m_rc else []
        return ("receptor: rcsb.org network/lookup failure", err_line, toks)
    if (
        "placing hydrogens on a template-built residue" in err_line
        or "placing hydrogens on a residue" in err_line
        or "H positions but deleted" in log_text
        or "Range Error" in log_text
    ):
        toks = sorted(set(re.findall(r"\b([A-Z0-9]{1,4})\s*\(", err_line)))
        if not toks:
            m_unk = re.search(r"Input residues \{([^}]*)\} not in residue_templates", log_text)
            if m_unk:
                toks = sorted(set(re.findall(r"'[^']+':\s*'([^']+)'", m_unk.group(1))))
        return ("receptor: Meeko H-placement intermittent failure (#569)", err_line, toks)
    m = re.search(
        r"the receptor contains residue\(s\) Meeko has no template for:\s*(.+?)(?:\.\s*Meeko could not|\.\s*These are|\.$|$)",
        err_line,
    )
    if m:
        names = sorted(set(re.findall(r"\b([A-Z0-9]{1,4})\s*\(", m.group(1))))
        label = ",".join(names) if names else m.group(1)[:60]
        return (f"receptor: no template for {label}", err_line, names)
    m = re.search(r"Meeko failed while building templates for residue\(s\) it has no stored template for \((.+?)\):", err_line)
    if m:
        names = sorted(set(re.findall(r"\b([A-Z0-9]{1,4})\s*\(", m.group(1))))
        label = ",".join(names) if names else "template_build"
        return (f"receptor: template-build failure ({label})", err_line, names)
    m = re.search(r"contains the element (\w+), which has no covalent radius", err_line)
    if m:
        el = m.group(1).upper()
        return (f"receptor: unsupported element {m.group(1)} (no covalent radius)", err_line, [el])
    m = re.search(r"Element (\w+) doesn't have an implemented covalent radius", log_text)
    if m:
        el = m.group(1).upper()
        return (f"receptor: unsupported element {m.group(1)} (no covalent radius)", err_line, [el])
    if "hydrogen(s) are misplaced" in log_text:
        return ("crystal ligand hydrogen guard (F-C1)", err_line, [])
    m = re.search(r"DOCK2MD_OUTCOME:\s*(\S+\s+\S+)", log_text)
    return (m.group(1) if m else "unclassified", err_line, [])


def read_arm_a_metrics(runs_a: Path, data: Path, r: dict[str, Any]) -> dict[str, Any] | None:
    d = runs_a / "A" / f"seed{r['seed']}" / r["id"] / "out"
    rep = d / "validation_report.json"
    if not rep.exists():
        return None
    j = json.loads(rep.read_text(encoding="utf-8"))
    top_pose = int(j["top_scored_pose"])
    out: dict[str, Any] = {
        "rmsd_top": float(j["top_scored_rmsd"]),
        "best": float(j["best_rmsd"]),
        "top_pose": top_pose,
        "best_pose": int(j["best_rmsd_pose"]),
        "score": float(j["top_scored_score"]),
        "num_poses": int(j["num_poses"]),
        "failed_poses_count": len(j.get("failed_poses", [])),
        "pose_numbers": [int(p["pose"]) for p in j.get("poses", [])],
        "basis": j.get("top_scored_rmsd_basis"),
        "status": j.get("status"),
        "sampling_status": j.get("sampling_status"),
        "ranking_status": j.get("ranking_status"),
    }
    try:
        from rdkit import Chem
        from spyrmsd import io, rmsd

        crystal = data / "astex_diverse_set" / r["id"] / f"{r['id']}_ligand.sdf"
        sdf_path = d / "docking_results.sdf"
        names = [
            m.GetProp("_Name") if m is not None and m.HasProp("_Name") else ""
            for m in Chem.SDMolSupplier(str(sdf_path), removeHs=False, sanitize=False)
        ]
        target_name = f"pose_{top_pose}"
        if target_name not in names:
            out["indep_error"] = f"Missing '{target_name}' in {sdf_path.name} (names={names})"
            return out
        idx = names.index(target_name)

        ref = io.loadmol(str(crystal))
        ref.strip()
        mols = io.loadallmols(str(sdf_path))
        m = mols[idx]
        m.strip()
        val = rmsd.symmrmsd(
            ref.coordinates, m.coordinates, ref.atomicnums, m.atomicnums,
            ref.adjacency_matrix, m.adjacency_matrix,
        )
        out["rmsd_indep"] = float(val)
    except Exception as exc:
        out["indep_error"] = f"{type(exc).__name__}: {exc}"
    return out


def compute_static_input_profile(data: Path, ids: list[str]) -> dict[str, dict[str, Any]]:
    """Static PDB + crystal ligand geometry/composition profile (fixed independently of runs)."""
    from rdkit import Chem

    profiles: dict[str, dict[str, Any]] = {}
    for sid in ids:
        mol = Chem.SDMolSupplier(
            str(data / "astex_diverse_set" / sid / f"{sid}_ligand.sdf"),
            removeHs=True, sanitize=False,
        )[0]
        conf = mol.GetConformer()
        lig_xyz = [
            tuple(conf.GetAtomPosition(i))
            for i in range(mol.GetNumAtoms())
            if mol.GetAtomWithIdx(i).GetAtomicNum() > 1
        ]
        prot_path = data / "astex_diverse_set" / sid / f"{sid}_protein.pdb"
        res_min_dist: dict[str, float] = {}
        elem_min_dist: dict[str, float] = {}
        altloc_present = False
        for ln in prot_path.read_text(encoding="utf-8", errors="replace").splitlines():
            rec = ln[:6].strip()
            if rec not in ("ATOM", "HETATM"):
                continue
            if len(ln) > 16 and ln[16] not in (" ", ""):
                altloc_present = True
            res = ln[17:20].strip().upper()
            elem = (ln[76:78].strip().upper() if len(ln) >= 78 else "")
            if res in STD_AA or elem == "H":
                continue
            xyz = (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))
            d = min(math.dist(xyz, lx) for lx in lig_xyz)
            if res not in res_min_dist or d < res_min_dist[res]:
                res_min_dist[res] = d
            if elem and (elem not in elem_min_dist or d < elem_min_dist[elem]):
                elem_min_dist[elem] = d

        div_present = {k: v for k, v in res_min_dist.items() if k in DIVALENT_METALS}
        alk_present = {k: v for k, v in res_min_dist.items() if k in ALKALI_METALS}
        org_present = {
            k: v for k, v in res_min_dist.items()
            if k not in DIVALENT_METALS and k not in ALKALI_METALS and k not in {"CL", "HG", "VO4"}
        }
        any_nonstd = bool(res_min_dist)
        profiles[sid] = {
            "pure_standard_protein": not any_nonstd,
            "altloc_present": altloc_present,
            "nonstd_residues": sorted(res_min_dist),
            "res_min_dist": {k: round(v, 3) for k, v in sorted(res_min_dist.items())},
            "elem_min_dist": {k: round(v, 3) for k, v in sorted(elem_min_dist.items())},
            "has_divalent_metal": bool(div_present),
            "has_divalent_metal_lt5": any(v < POCKET_CONTACT_A for v in div_present.values()),
            "has_alkali_metal": bool(alk_present),
            "has_organic_or_buffer": bool(org_present),
            "has_organic_or_buffer_lt5": any(v < POCKET_CONTACT_A for v in org_present.values()),
            "has_unsupported_element_hg_v": bool({"HG", "V"} & set(elem_min_dist)),
        }
    return profiles


def audit_complex_pdb(out_dir: Path, pose_numbers: list[int]) -> dict[str, Any]:
    """Verify invariants of write_multi_pose_complex's complex_all_poses.pdb."""
    pdb = out_dir / "complex_all_poses.pdb"
    if not pdb.exists() or pdb.stat().st_size == 0:
        return {"ok": False, "reason": "missing_or_empty"}
    lines = pdb.read_text(encoding="utf-8", errors="replace").splitlines()
    prot_chains: set[str] = set()
    ref_chains: set[str] = set()
    pose_chains: set[str] = set()
    het_res: set[str] = set()
    expected_pose_res = {f"P{n:02d}" for n in pose_numbers}
    blank_elem = 0
    atom_count = 0
    for ln in lines:
        rec = ln[:6].strip()
        if rec not in ("ATOM", "HETATM"):
            continue
        atom_count += 1
        elem = ln[76:78].strip() if len(ln) >= 78 else ""
        if not elem:
            blank_elem += 1
        ch = ln[21] if len(ln) > 21 else " "
        res = ln[17:20].strip()
        if rec == "ATOM":
            prot_chains.add(ch)
        else:
            het_res.add(res)
            if res == "REF":
                ref_chains.add(ch)
            elif res in expected_pose_res:
                pose_chains.add(ch)
    ok = (
        atom_count > 0
        and len(prot_chains) > 0
        and blank_elem == 0
        and "REF" in het_res
        and expected_pose_res.issubset(het_res)
        and len(ref_chains) == 1
        and len(pose_chains) == 1
        and not (ref_chains & prot_chains)
        and not (pose_chains & prot_chains)
        and not (ref_chains & pose_chains)
    )
    reasons = []
    if blank_elem:
        reasons.append(f"blank_elem={blank_elem}")
    if "REF" not in het_res:
        reasons.append("missing_REF")
    missing_p = sorted(expected_pose_res - het_res)
    if missing_p:
        reasons.append(f"missing_poses={missing_p}")
    if (ref_chains & prot_chains) or (pose_chains & prot_chains) or (ref_chains & pose_chains):
        reasons.append("chain_collision")
    return {"ok": ok, "reason": "; ".join(reasons) if reasons else "ok"}


def run_posebusters_seed(
    data: Path,
    runs_dir: Path,
    arm: str,
    seed: int,
    sids: list[str],
    metrics_a: dict[tuple[str, int, str], dict[str, Any]],
) -> dict[str, Any]:
    """Run PoseBusters 0.6.5 (config='redock') for one arm at seed=101."""
    import pandas as pd
    import posebusters

    buster = posebusters.PoseBusters(config="redock")
    per_system: dict[str, dict[str, Any]] = {}
    all_pose_chem_total = 0
    all_pose_chem_pass = 0
    col_verified = False

    for sid in sids:
        true_sdf = data / "astex_diverse_set" / sid / f"{sid}_ligand.sdf"
        cond_pdb = data / "astex_diverse_set" / sid / f"{sid}_protein.pdb"
        if arm == "A":
            m = metrics_a.get(("A", seed, sid))
            if not m:
                continue
            pred_sdf = runs_dir / "A" / f"seed{seed}" / sid / "out" / "docking_results.sdf"
            target_mol_name = f"pose_{m['top_pose']}"
        else:
            pred_sdf = runs_dir / arm / f"seed{seed}" / sid / "out.sdf"
            if not pred_sdf.exists():
                continue
            target_mol_name = None

        try:
            df = buster.bust([pred_sdf], true_sdf, cond_pdb)
        except Exception as exc:
            per_system[sid] = {
                "pb_chem": False,
                "pb_intra": False,
                "pb_inter": False,
                "pb_valid": False,
                "pb_rmsd_le2": None,
                "failed_checks": [f"posebusters_error:{type(exc).__name__}"],
            }
            continue

        if not col_verified:
            missing_cols = [c for c in PB_VALID_COLS if c not in df.columns]
            if missing_cols:
                raise RuntimeError(f"PoseBusters missing expected columns: {missing_cols}")
            col_verified = True

        if arm == "A":
            # Evaluate chemical identity across ALL reconstructed poses in docking_results.sdf
            for _, prow in df.iterrows():
                all_pose_chem_total += 1
                if all(pd.notna(prow[c]) and bool(prow[c]) for c in PB_CHEM_COLS):
                    all_pose_chem_pass += 1
            mol_names = df.index.get_level_values("molecule") if "molecule" in df.index.names else df.index.get_level_values(1)
            matches = [i for i, nm in enumerate(mol_names) if str(nm) == target_mol_name]
            if not matches:
                per_system[sid] = {
                    "pb_chem": False,
                    "pb_intra": False,
                    "pb_inter": False,
                    "pb_valid": False,
                    "pb_rmsd_le2": None,
                    "failed_checks": [f"missing_{target_mol_name}"],
                }
                continue
            top_row = df.iloc[matches[0]]
        else:
            if df.empty:
                per_system[sid] = {
                    "pb_chem": False,
                    "pb_intra": False,
                    "pb_inter": False,
                    "pb_valid": False,
                    "pb_rmsd_le2": None,
                    "failed_checks": ["empty_posebusters_table"],
                }
                continue
            top_row = df.iloc[0]

        rmsd_cols = [c for c in df.columns if c.startswith("rmsd")]
        pb_rmsd_pass = bool(top_row[rmsd_cols[0]]) if rmsd_cols and pd.notna(top_row[rmsd_cols[0]]) else None

        def _group_pass(cols: tuple[str, ...]) -> tuple[bool, list[str]]:
            failed = [c for c in cols if not (pd.notna(top_row[c]) and bool(top_row[c]))]
            return (len(failed) == 0, failed)

        chem_ok, chem_fail = _group_pass(PB_CHEM_COLS)
        intra_ok, intra_fail = _group_pass(PB_INTRA_COLS)
        inter_ok, inter_fail = _group_pass(PB_INTER_COLS)
        valid_ok = chem_ok and intra_ok and inter_ok
        per_system[sid] = {
            "pb_chem": chem_ok,
            "pb_intra": intra_ok,
            "pb_inter": inter_ok,
            "pb_valid": valid_ok,
            "pb_rmsd_le2": pb_rmsd_pass,
            "failed_checks": chem_fail + intra_fail + inter_fail,
        }

    return {
        "per_system": per_system,
        "n_evaluated": len(per_system),
        "n_pb_chem": sum(1 for v in per_system.values() if v["pb_chem"]),
        "n_pb_intra": sum(1 for v in per_system.values() if v["pb_intra"]),
        "n_pb_inter": sum(1 for v in per_system.values() if v["pb_inter"]),
        "n_pb_valid": sum(1 for v in per_system.values() if v["pb_valid"]),
        "all_pose_chem_total": all_pose_chem_total,
        "all_pose_chem_pass": all_pose_chem_pass,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", type=Path, required=True)
    ap.add_argument("--runs-a", type=Path, required=True)
    ap.add_argument("--runs-b", type=Path, required=True)
    ap.add_argument("--out-md", type=Path, required=True)
    ap.add_argument("--out-json", type=Path, required=True)
    ap.add_argument("--only", default="", help="Optional comma-separated IDs (smoke check only)")
    args = ap.parse_args()

    data = args.data
    runs_a = args.runs_a
    runs_b = args.runs_b
    ids = (data / "astex_diverse_set_ids.txt").read_text(encoding="utf-8").split()
    if args.only:
        allow = {x.strip() for x in args.only.split(",") if x.strip()}
        ids = [sid for sid in ids if sid in allow]
    n_total = len(ids)

    id_set = set(ids)
    rows_new_a = load_arm_runs(runs_a, ("A",), id_set)
    rows_old_b = load_arm_runs(runs_b, ("B", "B25"), id_set)
    rows_old_a = load_arm_runs(runs_b, ("A",), id_set)
    rows = {**rows_old_b, **rows_new_a}
    pub = published_vina(data)

    seeds_a = sorted({k[1] for k in rows_new_a})
    seeds_b = sorted({k[1] for k in rows_old_b})
    if not args.only:
        expected_seeds = [101, 202, 303]
        if seeds_a != expected_seeds:
            raise RuntimeError(f"Incomplete Arm A seeds: got {seeds_a}, expected {expected_seeds}")
        if seeds_b != expected_seeds:
            raise RuntimeError(f"Incomplete frozen B/B25 seeds: got {seeds_b}, expected {expected_seeds}")
        for arm_tag, subset_rows in (("A", rows_new_a), ("B", rows_old_b), ("B25", rows_old_b)):
            for sd in expected_seeds:
                got_ids = {k[2] for k in subset_rows if k[0] == arm_tag and k[1] == sd}
                missing = set(ids) - got_ids
                if missing:
                    raise RuntimeError(
                        f"Incomplete ({arm_tag}, seed={sd}): missing {len(missing)}/{len(ids)} systems: {sorted(missing)[:5]}"
                    )
    all_seeds = sorted(set(seeds_a) | set(seeds_b))
    primary_seed = 101 if 101 in seeds_a else (seeds_a[0] if seeds_a else 101)

    metrics_a: dict[tuple[str, int, str], dict[str, Any]] = {}
    succ_top2: dict[tuple[str, int], dict[str, bool | None]] = defaultdict(dict)
    succ_top1: dict[tuple[str, int], dict[str, bool | None]] = defaultdict(dict)
    succ_best2: dict[tuple[str, int], dict[str, bool | None]] = defaultdict(dict)
    cls_counts: dict[tuple[str, int], Counter[str]] = defaultdict(Counter)
    b_scores_unchecked: list[tuple[str, int, str]] = []

    for (arm, seed, sid), r in rows.items():
        cls_counts[(arm, seed)][r["cls"]] += 1
        if arm == "A":
            m = read_arm_a_metrics(runs_a, data, r) if r["cls"] == "succeeded" else None
            metrics_a[(arm, seed, sid)] = m
            rm_top = None if m is None else m["rmsd_top"]
            rm_best = None if m is None else m["best"]
        else:
            if r["cls"] == "succeeded":
                scores = r.get("scores") or []
                if not scores or scores[0] != min(scores):
                    b_scores_unchecked.append((arm, seed, sid))
                rm_top = r.get("rmsd_top")
                rm_best = r.get("rmsd_min")
            else:
                rm_top = None
                rm_best = None
        succ_top2[(arm, seed)][sid] = None if rm_top is None else (rm_top <= THRESH)
        succ_top1[(arm, seed)][sid] = None if rm_top is None else (rm_top <= THRESH_STRICT)
        succ_best2[(arm, seed)][sid] = None if rm_best is None else (rm_best <= THRESH)

    lines: list[str] = [
        "# Redocking on the Astex Diverse Set (Release v0.5.0 Candidate): Results Analysis",
        "",
        "Generated by `validation/redocking_external/analyse_release.py` under `docs/validation/REDOCKING_EXTERNAL_RELEASE_PROTOCOL_2026-11-17.md` (descriptive only).",
        "",
        "## 6.1 Outcome Accounting, Top-1 Accuracy, and Sampling vs. Scoring Separation",
        "",
        f"| Arm | Seed | Total | Succeeded | Refused | Crashed | Top-1 <=2.0 A | of {n_total} (Wilson 95%) | of eval | Top-1 <=1.0 A | Best-of-9 <=2.0 A (eval) |",
        "|---|---|---|---|---|---|---|---|---|---|---|",
    ]

    summary_table: list[dict[str, Any]] = []
    for arm in ("A", "B", "B25"):
        for seed in all_seeds:
            if (arm, seed) not in succ_top2:
                continue
            flags2 = succ_top2[(arm, seed)]
            flags1 = succ_top1[(arm, seed)]
            flagsb = succ_best2[(arm, seed)]
            ev = sum(1 for v in flags2.values() if v is not None)
            k2 = sum(1 for v in flags2.values() if v)
            k1 = sum(1 for v in flags1.values() if v)
            kb = sum(1 for v in flagsb.values() if v)
            lo, hi = wilson(k2, n_total)
            c = cls_counts[(arm, seed)]
            lines.append(
                f"| {arm}{' (release)' if arm == 'A' else ' (frozen)'} | {seed} | {len(flags2)} | "
                f"{c['succeeded']} | {c['refused']} | {c['crashed']} | {k2} | "
                f"{k2 / n_total:.3f} ({lo:.3f}, {hi:.3f}) | {k2}/{ev} ({k2 / ev if ev else 0:.1%}) | "
                f"{k1}/{ev} | {kb}/{ev} ({kb / ev if ev else 0:.1%}) |"
            )
            summary_table.append({
                "arm": arm,
                "seed": seed,
                "ran_records": len(flags2),
                "succeeded": c["succeeded"],
                "refused": c["refused"],
                "crashed": c["crashed"],
                "top1_le2": k2,
                "top1_le2_rate_85": round(k2 / n_total, 4),
                "wilson_95_85": [round(lo, 4), round(hi, 4)],
                "top1_le2_rate_eval": round(k2 / ev, 4) if ev else None,
                "top1_le1": k1,
                "best_of_9_le2": kb,
                "best_of_9_le2_rate_eval": round(kb / ev, 4) if ev else None,
            })

    pk2 = sum(1 for sid in ids if pub.get(sid, 9e9) <= THRESH)
    pk1 = sum(1 for sid in ids if pub.get(sid, 9e9) <= THRESH_STRICT)
    plo, phi = wilson(pk2, n_total)
    lines.append(
        f"| C (published Vina) | n/a | {n_total} | n/a | n/a | n/a | {pk2} | "
        f"{pk2 / n_total:.3f} ({plo:.3f}, {phi:.3f}) | {pk2}/{n_total} ({pk2 / n_total:.1%}) | {pk1}/{n_total} | n/a |"
    )

    # List scoring-only failures in Arm A (best_rmsd <= 2.0 < top_scored_rmsd) and DD-444 excluded poses
    lines += ["", "### Scoring-only failures in Arm A (`best_rmsd <= 2.0 A` while `top_scored_rmsd > 2.0 A`) & DD-444 pose exclusions", ""]
    scoring_failures: dict[int, list[dict[str, Any]]] = {}
    dd444_failed_poses: dict[int, list[dict[str, Any]]] = {}
    for seed in seeds_a:
        sf = []
        fp = []
        for sid in ids:
            m = metrics_a.get(("A", seed, sid))
            if not m:
                continue
            if m["failed_poses_count"] > 0:
                fp.append({"id": sid, "failed_poses_count": m["failed_poses_count"], "num_poses": m["num_poses"]})
            if m["best"] <= THRESH and m["rmsd_top"] > THRESH:
                sf.append({
                    "id": sid,
                    "top_rmsd": round(m["rmsd_top"], 4),
                    "best_rmsd": round(m["best"], 4),
                    "best_pose": m["best_pose"],
                })
        scoring_failures[seed] = sf
        dd444_failed_poses[seed] = fp
        lines.append(
            f"- Seed {seed}: {len(sf)} scoring-only failures ({', '.join(f'{x['id']} [top={x['top_rmsd']:.2f}A, best={x['best_rmsd']:.2f}A @ pose {x['best_pose']}]' for x in sf) or 'none'}); "
            f"DD-444 excluded non-top poses in {len(fp)} systems ({fp or 'none'})"
        )

    # Exact boundary audit near 2.0 A
    boundary = []
    for seed in seeds_a:
        for sid in ids:
            m = metrics_a.get(("A", seed, sid))
            if m and 1.98 <= m["rmsd_top"] <= 2.02:
                boundary.append((seed, sid, m["rmsd_top"], m["status"]))
    lines += ["", f"- Boundary poses (1.98 <= top_scored_rmsd <= 2.02 A): {boundary or 'none'}", ""]

    # Section 6.2
    lines += ["## 6.2 Wrapper Fidelity, Independent RMSD Check, Box Check, and Delta vs. Frozen `EV-BENCH-300`", ""]
    lines.append(f"- Frozen Arms B/B25 pose-1 min-score verification: non-minimum-score pose-1 anomalies = {len(b_scores_unchecked)} ({b_scores_unchecked or 'none'}).")
    paired_stats: list[dict[str, Any]] = []
    for seed in seeds_a:
        for x, y in (("A", "B"), ("A", "B25")):
            fx, fy = succ_top2.get((x, seed), {}), succ_top2.get((y, seed), {})
            common = [s for s in ids if s in fx and s in fy and fx[s] is not None and fy[s] is not None]
            if not common:
                continue
            both = sum(1 for s in common if fx[s] and fy[s])
            nx = sum(1 for s in common if fx[s] and not fy[s])
            ny = sum(1 for s in common if (not fx[s]) and fy[s])
            none = len(common) - both - nx - ny
            p = mcnemar_exact(nx, ny)
            dis = [s for s in common if fx[s] != fy[s]]
            lines.append(
                f"- Seed {seed}, A (release) vs {y} (frozen) ({len(common)} paired): both {both}, only A {nx}, "
                f"only {y} {ny}, neither {none}; McNemar p = {p:.3g} (descriptive, conditioned on both completing); discordant: {', '.join(dis) or 'none'}."
            )
            paired_stats.append(dict(seed=seed, a=x, b=y, n=len(common), both=both, only_a=nx, only_b=ny, neither=none, discordant=dis))

    for seed in seeds_a:
        fa = succ_top2.get(("A", seed), {})
        ran_sids = [s for s in ids if fa.get(s) is not None]
        if not ran_sids:
            continue
        agree_c = sum(1 for s in ran_sids if fa[s] == (pub.get(s, 9e9) <= THRESH))
        ka_sub = sum(1 for s in ran_sids if fa[s])
        kc_sub = sum(1 for s in ran_sids if pub.get(s, 9e9) <= THRESH)
        k_ref_c = sum(1 for s in ids if s not in ran_sids and pub.get(s, 9e9) <= THRESH)
        lines.append(
            f"- Seed {seed}, A vs published Vina (C): outcome agrees on {agree_c}/{len(ran_sids)} completed systems "
            f"(on those {len(ran_sids)}: A={ka_sub}, C={kc_sub}; on the {n_total - len(ran_sids)} refused systems: C={k_ref_c})."
        )

    diffs = [
        (abs(m["rmsd_top"] - m["rmsd_indep"]), sid, sd)
        for (_, sd, sid), m in metrics_a.items()
        if m and m.get("rmsd_indep") is not None
    ]
    indep_errs = [(sid, sd, m["indep_error"]) for (_, sd, sid), m in metrics_a.items() if m and m.get("indep_error")]
    max_rmsd_diff = max(diffs)[0] if diffs else None
    lines.append(
        f"- Independent `spyrmsd` check across all {len(diffs)} completed Arm A runs: "
        f"max |reported - independent| = {max_rmsd_diff:.4f} A ({max(diffs)[1]}, seed {max(diffs)[2]}); "
        f"errors = {len(indep_errs)}."
        if diffs else "- Independent `spyrmsd` check: no comparisons."
    )

    worst_box = None
    for sid in ids:
        rb = rows_old_b.get(("B", primary_seed, sid))
        rep = runs_a / "A" / f"seed{primary_seed}" / sid / "out" / "validation_report.txt"
        if not rb or "box" not in rb or not rep.exists():
            continue
        m = re.search(
            r"Autobox:\s+center=\(([-\d.]+), ([-\d.]+), ([-\d.]+)\)\s+size=\(([-\d.]+), ([-\d.]+), ([-\d.]+)\)",
            rep.read_text(encoding="utf-8"),
        )
        if not m:
            continue
        c = [float(x) for x in m.groups()[:3]]
        sz = [float(x) for x in m.groups()[3:]]
        d = max(max(abs(u - v) for u, v in zip(c, rb["box"]["center"])),
                max(abs(u - v) for u, v in zip(sz, rb["box"]["size"])))
        if worst_box is None or d > worst_box[0]:
            worst_box = (d, sid)
    lines.append(
        f"- Autobox check (Arm A vs frozen Arm B at Seed {primary_seed}): max |diff| = {worst_box[0]:.4f} A ({worst_box[1]})."
        if worst_box else "- Autobox check: not available."
    )

    # Delta vs frozen 2026-11-12 Arm A
    delta_vs_ev300: dict[int, list[dict[str, Any]]] = {}
    for seed in seeds_a:
        deltas = []
        for sid in ids:
            r_new = rows_new_a.get(("A", seed, sid))
            r_old = rows_old_a.get(("A", seed, sid))
            if not r_new or not r_old:
                continue
            c_new, c_old = r_new["cls"], r_old["cls"]
            m_new = metrics_a.get(("A", seed, sid))
            rep_old = runs_b / "A" / f"seed{seed}" / sid / "out" / "validation_report.json"
            top_old = json.loads(rep_old.read_text(encoding="utf-8"))["top_scored_rmsd"] if rep_old.exists() else None
            if c_new != c_old or (m_new and top_old is not None and abs(m_new["rmsd_top"] - top_old) > 0.01):
                deltas.append({
                    "id": sid,
                    "old_cls": c_old,
                    "new_cls": c_new,
                    "old_rmsd": round(top_old, 4) if top_old is not None else None,
                    "new_rmsd": round(m_new["rmsd_top"], 4) if m_new else None,
                    "new_best": round(m_new["best"], 4) if m_new else None,
                })
        delta_vs_ev300[seed] = deltas
        lines.append(
            f"- Delta vs frozen EV-BENCH-300 Arm A (seed {seed}): {len(deltas)} changes -> "
            + (", ".join(f"{x['id']} ({x['old_cls']}->{x['new_cls']}, rmsd={x['new_rmsd']})" for x in deltas) or "none")
        )

    # Section 6.3 PoseBusters & complex_all_poses.pdb at Seed 101
    lines += ["", f"## 6.3 PoseBusters 0.6.5 (`config=\"redock\"`) & Complex-Assembly Deliverable Checks (Seed {primary_seed})", ""]
    pb_a = run_posebusters_seed(data, runs_a, "A", primary_seed, ids, metrics_a)
    pb_b = run_posebusters_seed(data, runs_b, "B", primary_seed, ids, metrics_a)

    # Complex deliverable checks on Arm A Seed 101
    complex_checks: dict[str, dict[str, Any]] = {}
    for sid in ids:
        m = metrics_a.get(("A", primary_seed, sid))
        if m:
            complex_checks[sid] = audit_complex_pdb(runs_a / "A" / f"seed{primary_seed}" / sid / "out", m["pose_numbers"])
    c_ok = sum(1 for v in complex_checks.values() if v["ok"])
    c_bad = {k: v["reason"] for k, v in complex_checks.items() if not v["ok"]}

    # Composite metrics: PB-valid AND rmsd <= 2.0
    a_eval_pb = pb_a["n_evaluated"]
    a_pb_rmsd2 = sum(
        1 for sid, pv in pb_a["per_system"].items()
        if pv["pb_valid"] and succ_top2[("A", primary_seed)].get(sid)
    )
    b_eval_pb = pb_b["n_evaluated"]
    b_pb_rmsd2 = sum(
        1 for sid, pv in pb_b["per_system"].items()
        if pv["pb_valid"] and succ_top2[("B", primary_seed)].get(sid)
    )
    both_ab_sids = sorted(set(pb_a["per_system"]) & set(pb_b["per_system"]))
    a_on_ab_pb = sum(1 for sid in both_ab_sids if pb_a["per_system"][sid]["pb_valid"])
    b_on_ab_pb = sum(1 for sid in both_ab_sids if pb_b["per_system"][sid]["pb_valid"])

    lo_pb, hi_pb = wilson(a_pb_rmsd2, n_total)
    lines.extend([
        f"- **Arm A top-scored poses (`n={a_eval_pb}` evaluable at Seed {primary_seed}):**",
        f"  - Chemical & stereochemical identity (`PB-chem`, 9 checks): **{pb_a['n_pb_chem']}/{a_eval_pb}**",
        f"  - Across **all reconstructed poses** in `docking_results.sdf`: **{pb_a['all_pose_chem_pass']}/{pb_a['all_pose_chem_total']}** poses pass all 9 chemical identity checks",
        f"  - Intramolecular geometry & energy (`PB-intra`, 7 checks): **{pb_a['n_pb_intra']}/{a_eval_pb}**",
        f"  - Intermolecular pocket/cofactor/water checks (`PB-inter`, 9 checks): **{pb_a['n_pb_inter']}/{a_eval_pb}**",
        f"  - Full `PB-valid` (all 25 non-RMSD checks): **{pb_a['n_pb_valid']}/{a_eval_pb} ({(pb_a['n_pb_valid']/a_eval_pb) if a_eval_pb else 0.0:.1%})**",
        f"  - **`PB-valid AND RMSD <= 2.0 A`:** **{a_pb_rmsd2}/{a_eval_pb} ({(a_pb_rmsd2/a_eval_pb) if a_eval_pb else 0.0:.1%})**; of all {n_total}: **{a_pb_rmsd2}/{n_total} ({(a_pb_rmsd2/n_total) if n_total else 0.0:.3f}, Wilson 95% {lo_pb:.3f} to {hi_pb:.3f})**",
        f"- **Arm A multi-pose complex PDB (`complex_all_poses.pdb`) verification (Seed {primary_seed}):** **{c_ok}/{len(complex_checks)}** valid (protein ATOM chains, zero blank element columns, disjoint `REF` chain, disjoint `P01..PN` poses chain). Failures: {c_bad or 'none'}.",
        f"- **Frozen Arm B top-scored poses (`n={b_eval_pb}` evaluable at Seed {primary_seed}, ligand-only `out.sdf`, no complex PDB):**",
        f"  - `PB-chem`: {pb_b['n_pb_chem']}/{b_eval_pb}; `PB-intra`: {pb_b['n_pb_intra']}/{b_eval_pb}; `PB-inter`: {pb_b['n_pb_inter']}/{b_eval_pb}; `PB-valid`: {pb_b['n_pb_valid']}/{b_eval_pb}; `PB-valid AND RMSD <= 2.0 A`: {b_pb_rmsd2}/{b_eval_pb}",
        f"  - Shared paired intersection (`n={len(both_ab_sids)}`): Arm A `PB-valid` = {a_on_ab_pb}/{len(both_ab_sids)}, Arm B `PB-valid` = {b_on_ab_pb}/{len(both_ab_sids)}.",
    ])
    a_pb_fails = {sid: v["failed_checks"] for sid, v in pb_a["per_system"].items() if not v["pb_valid"]}
    b_pb_fails = {sid: v["failed_checks"] for sid, v in pb_b["per_system"].items() if not v["pb_valid"]}
    pb_rmsd_discord_a = [
        (sid, pv["pb_rmsd_le2"], succ_top2[("A", primary_seed)].get(sid))
        for sid, pv in pb_a["per_system"].items()
        if pv["pb_rmsd_le2"] is not None and pv["pb_rmsd_le2"] != succ_top2[("A", primary_seed)].get(sid)
    ]
    pb_rmsd_discord_b = [
        (sid, pv["pb_rmsd_le2"], succ_top2[("B", primary_seed)].get(sid))
        for sid, pv in pb_b["per_system"].items()
        if pv["pb_rmsd_le2"] is not None and pv["pb_rmsd_le2"] != succ_top2[("B", primary_seed)].get(sid)
    ]
    lines.append(f"- PoseBusters `rmsd_<=_2A` cross-check vs symmetry-corrected top-1 RMSD `<= 2.0 A`: Arm A discordances = {pb_rmsd_discord_a or 'none'}; Arm B discordances = {pb_rmsd_discord_b or 'none'}.")
    lines.append(f"- Arm A `PB-valid` failures itemized: {a_pb_fails or 'none'}")
    lines.append(f"- Arm B `PB-valid` failures itemized: {b_pb_fails or 'none'}")

    # Section 6.4 Static input-receptor stratification & proximity audit
    lines += ["", f"## 6.4 Input-Receptor Composition & Pocket-Proximity (< {POCKET_CONTACT_A} A) Stratification (Seed {primary_seed})", ""]
    profiles = compute_static_input_profile(data, ids)

    # Pre-extract refused reasons and exact cited-token pocket distances at primary_seed
    refused_detail: list[dict[str, Any]] = []
    refused_cited_bucket: dict[str, str] = {}
    for sid in ids:
        r = rows_new_a.get(("A", primary_seed, sid))
        if not r or r["cls"] == "succeeded":
            continue
        log_path = runs_a / "A" / f"seed{primary_seed}" / sid / "cmd.log"
        log_txt = log_path.read_text(encoding="utf-8", errors="replace") if log_path.exists() else ""
        reason, err_line, cited_tokens = classify_a_reason(log_txt)
        prof = profiles[sid]
        cited_distances: dict[str, float] = {}
        for tok in cited_tokens:
            if tok in prof["res_min_dist"]:
                cited_distances[tok] = prof["res_min_dist"][tok]
            elif tok in prof["elem_min_dist"]:
                cited_distances[tok] = prof["elem_min_dist"][tok]
        cited_min_dist = min(cited_distances.values()) if cited_distances else None
        if cited_min_dist is None:
            refused_cited_bucket[sid] = "uncited"
        elif cited_min_dist < POCKET_CONTACT_A:
            refused_cited_bucket[sid] = "lt5"
        else:
            refused_cited_bucket[sid] = "ge5"
        refused_detail.append({
            "id": sid,
            "cls": r["cls"],
            "reason": reason,
            "pub_vina_rmsd": round(pub.get(sid, float("nan")), 2),
            "cited_tokens": cited_tokens,
            "cited_distances": cited_distances,
            "cited_min_dist": cited_min_dist,
            "cited_bucket": refused_cited_bucket[sid],
            "res_min_dist": prof["res_min_dist"],
            "error_line": err_line[:240],
        })

    def _stratum_summary(label: str, subset_ids: list[str]) -> dict[str, Any]:
        ran = [s for s in subset_ids if rows_new_a.get(("A", primary_seed, s), {}).get("cls") == "succeeded"]
        ref = [s for s in subset_ids if rows_new_a.get(("A", primary_seed, s), {}).get("cls") == "refused"]
        cra = [s for s in subset_ids if rows_new_a.get(("A", primary_seed, s), {}).get("cls") == "crashed"]
        ka = sum(1 for s in ran if succ_top2[("A", primary_seed)][s])
        kc = sum(1 for s in subset_ids if pub.get(s, 9e9) <= THRESH)
        kc_ran = sum(1 for s in ran if pub.get(s, 9e9) <= THRESH)
        pbv = sum(1 for s in ran if pb_a["per_system"].get(s, {}).get("pb_valid"))
        return dict(
            label=label, n=len(subset_ids), ran=len(ran), refused=len(ref), crashed=len(cra),
            a_top2=ka, a_pb_valid=pbv, c_top2=kc, c_top2_on_ran=kc_ran,
        )

    strata_defs = [
        ("All Astex systems (full denominator)", ids),
        ("Pure standard amino-acid receptors (no HETATM)", [s for s in ids if profiles[s]["pure_standard_protein"]]),
        ("Receptors with divalent/transition metal (ZN/MG/CA/MN/FE/CU/CO/NI)", [s for s in ids if profiles[s]["has_divalent_metal"]]),
        (f"Metalloproteins with catalytic metal < {POCKET_CONTACT_A} A from ligand", [s for s in ids if profiles[s]["has_divalent_metal_lt5"]]),
        ("Spectator alkali-ion receptors (NA/K/LI/RB/CS, auto-stripped by Dock2MD)", [s for s in ids if profiles[s]["has_alkali_metal"]]),
        ("Receptors with unsupported metal element Hg or V", [s for s in ids if profiles[s]["has_unsupported_element_hg_v"]]),
        (f"Active-site (< {POCKET_CONTACT_A} A) organic cofactor/modified-res/buffer", [s for s in ids if profiles[s]["has_organic_or_buffer_lt5"]]),
        ("In-scope / completed explicit-receptor runs (post-hoc descriptive boundary)", [s for s in ids if rows_new_a.get(("A", primary_seed, s), {}).get("cls") == "succeeded"]),
        ("Explicit-receptor typed refusals total", [s for s in ids if rows_new_a.get(("A", primary_seed, s), {}).get("cls") == "refused"]),
        (f"Refused receptors where cited offending residue/element is < {POCKET_CONTACT_A} A from ligand", [s for s in ids if rows_new_a.get(("A", primary_seed, s), {}).get("cls") == "refused" and refused_cited_bucket.get(s) == "lt5"]),
        (f"Refused receptors where all cited offending residues/elements are >= {POCKET_CONTACT_A} A", [s for s in ids if rows_new_a.get(("A", primary_seed, s), {}).get("cls") == "refused" and refused_cited_bucket.get(s) == "ge5"]),
        ("Refused receptors with uncited/unparsed offending residue or element distance", [s for s in ids if rows_new_a.get(("A", primary_seed, s), {}).get("cls") == "refused" and refused_cited_bucket.get(s) == "uncited"]),
    ]
    lines += [
        "| Structural / Input Stratum | N | Arm A Ran | Refused | Crashed | A Top-1 <=2 A | A PB-valid | Pub Vina <=2 A (all N / on A ran) |",
        "|---|---|---|---|---|---|---|---|",
    ]
    strata_rows = []
    for label, sub in strata_defs:
        st = _stratum_summary(label, sub)
        strata_rows.append(st)
        lines.append(
            f"| {label} | {st['n']} | {st['ran']} | {st['refused']} | {st['crashed']} | "
            f"{st['a_top2']}/{st['ran'] if st['ran'] else 0} | {st['a_pb_valid']}/{st['ran'] if st['ran'] else 0} | "
            f"{st['c_top2']}/{st['n']} ({st['c_top2_on_ran']}/{st['ran']}) |"
        )

    # Itemize refused targets + pocket distances
    lines += ["", f"### Explicit-receptor refusals at Seed {primary_seed} with crystal ligand distance", ""]
    for item in refused_detail:
        lines.append(
            f"- `{item['id']}` (`{item['cls']}`, Pub Vina={item['pub_vina_rmsd']:.2f} A): {item['reason']} | "
            f"cited_dist={item['cited_distances']} | all_nonstd_dist={item['res_min_dist']}"
        )

    # Section 6.5 Multi-seed consistency, DD-489 retries, and refusal-message audit
    lines += ["", "## 6.5 Multi-Seed Consistency, `DD-489` Retry Audit, and Refusal-Message Audit (`#568/#586/#592`)", ""]
    by_id_outcomes: dict[str, set[bool]] = defaultdict(set)
    for seed in seeds_a:
        for sid, flag in succ_top2.get(("A", seed), {}).items():
            if flag is not None:
                by_id_outcomes[sid].add(flag)
    flips = sorted(sid for sid, vals in by_id_outcomes.items() if len(vals) > 1)
    by_id_cls = {
        sid: {seed: rows_new_a[("A", seed, sid)]["cls"] for seed in seeds_a if ("A", seed, sid) in rows_new_a}
        for sid in ids
    }
    cls_flips = sorted(sid for sid, d in by_id_cls.items() if len(set(d.values())) > 1)

    retry_events = []
    typed_error_ok = 0
    total_non_ok = 0
    named_cause_ok = 0
    for (arm, seed, sid), r in sorted(rows_new_a.items()):
        log_path = runs_a / "A" / f"seed{seed}" / sid / "cmd.log"
        log_txt = log_path.read_text(encoding="utf-8", errors="replace") if log_path.exists() else ""
        for ln in log_txt.splitlines():
            if "failed with Meeko's intermittent hydrogen-placement error" in ln:
                retry_events.append({"seed": seed, "id": sid, "final_cls": r["cls"], "line": ln.strip()[:240]})
        if r["cls"] != "succeeded":
            total_non_ok += 1
            if "DOCK2MD_OUTCOME: typed_error" in log_txt:
                typed_error_ok += 1
            reason, err_line, cited_tokens = classify_a_reason(log_txt)
            # Check explicit cause naming + specific residue/element token in ERROR line
            if cited_tokens and any(
                tok in err_line for tok in ("no template for", "covalent radius", "while building templates for", "placing hydrogens", "rcsb.org")
            ):
                named_cause_ok += 1

    lines.extend([
        f"- Seed completion flips across `{seeds_a}`: **{len(cls_flips)}** systems (`{cls_flips or 'none'}`); `1SG0_STL`: {by_id_cls.get('1SG0_STL')}; `1T9B_1CS`: {by_id_cls.get('1T9B_1CS')}.",
        f"- Top-1 `<= 2.0 A` outcome flips across `{seeds_a}`: **{len(flips)}/{len(by_id_outcomes)}** systems (`{', '.join(flips) or 'none'}`).",
        f"- `DD-489` intermittent Meeko H-placement retries observed across all `{len(rows_new_a)}` Arm A runs: **{len(retry_events)}** retry log events ({retry_events or 'none'}).",
        f"- Refusal-message root-cause audit across all `{total_non_ok}` non-succeeded Arm A runs: `DOCK2MD_OUTCOME: typed_error` present on **{typed_error_ok}/{total_non_ok}**; explicit root-cause residue/element line on **{named_cause_ok}/{total_non_ok}**.",
    ])

    # Section 6.6 Runtimes
    lines += ["", "## 6.6 Wall-Clock Run Times (Descriptive Only, Not a Performance Claim)", ""]
    runtimes: list[dict[str, Any]] = []
    for arm, seed_list in (("A", seeds_a), ("B", seeds_b), ("B25", seeds_b)):
        for seed in seed_list:
            ts = sorted(r["wall"] for (ar, sd, _), r in rows.items() if ar == arm and sd == seed and r.get("wall") is not None)
            if ts:
                row_rt = {
                    "arm": arm, "seed": seed, "n": len(ts),
                    "total_min": round(sum(ts) / 60.0, 2),
                    "median_s": round(ts[len(ts) // 2], 1),
                    "min_s": round(ts[0], 1), "max_s": round(ts[-1], 1),
                }
                runtimes.append(row_rt)
                lines.append(
                    f"- Arm {arm} (`seed={seed}`, `n={len(ts)}`): total {row_rt['total_min']:.1f} min, "
                    f"median {row_rt['median_s']:.1f} s (range {row_rt['min_s']:.1f}-{row_rt['max_s']:.1f} s)"
                )

    args.out_md.parent.mkdir(parents=True, exist_ok=True)
    args.out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")

    summary_doc = {
        "n_total": n_total,
        "primary_seed": primary_seed,
        "summary_table": summary_table,
        "published_vina": {"n": n_total, "le2": pk2, "le1": pk1},
        "scoring_failures": scoring_failures,
        "dd444_failed_poses": dd444_failed_poses,
        "boundary_poses": boundary,
        "b_scores_unchecked": b_scores_unchecked,
        "paired_comparisons": paired_stats,
        "independent_spyrmsd": {"n": len(diffs), "max_abs_diff": max_rmsd_diff, "errors": indep_errs},
        "autobox_max_diff": worst_box[0] if worst_box else None,
        "delta_vs_ev300": delta_vs_ev300,
        "posebusters_seed101": {
            "arm_a": {k: v for k, v in pb_a.items() if k != "per_system"} | {"pb_valid_and_le2": a_pb_rmsd2, "failures": a_pb_fails, "rmsd_discordances": pb_rmsd_discord_a},
            "arm_b": {k: v for k, v in pb_b.items() if k != "per_system"} | {"pb_valid_and_le2": b_pb_rmsd2, "failures": b_pb_fails, "rmsd_discordances": pb_rmsd_discord_b},
            "paired_intersection": {"n": len(both_ab_sids), "a_pb_valid": a_on_ab_pb, "b_pb_valid": b_on_ab_pb},
        },
        "complex_all_poses_seed101": {"checked": len(complex_checks), "passed": c_ok, "failures": c_bad},
        "strata_seed101": strata_rows,
        "refused_detail_seed101": refused_detail,
        "seed_consistency": {"cls_flips": cls_flips, "top2_flips": flips, "by_id_cls": by_id_cls},
        "dd489_retries": retry_events,
        "refusal_audit": {"total": total_non_ok, "typed_error": typed_error_ok, "named_cause": named_cause_ok},
        "runtimes": runtimes,
    }
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(summary_doc, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {args.out_md} and {args.out_json}")


if __name__ == "__main__":
    main()
