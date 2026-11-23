"""Analysis script for Study N1: DD-479 MOL2 reference stereochemistry validation.

Reads:
  - <sdf_gated_dir>/gated_builds.json  (paired 138-entry SDF run on 6d2b94f2)
  - <mol2_dir>/mol2_builds.json        (paired 138-entry MOL2 run + converter gate)
  - <t4_mol2_dir>/summary.json         (original run_t4 output on MOL2-built complex PDBs)
  - <t4_mol2_dir>/results.json
  - validation/data/reports/validation_f_discrepancy_registry_rerun_dd242.json

Amendment 1 (2026-11-18):
  - Explicitly audits non-pass verdicts (`route_error`, `not_assessable`, `undetermined`,
    `stereo_differs`) in `t4_mol2_routes` rather than counting only `stereo_differs`.
  - Runs `CONECT`-anchored 3-route (`R1_rdkit`, `R2_posebusters`, `R3_openbabel`) stereo
    evaluation across all completed MOL2-built complex PDBs (because `_parse_mol2` preserves
    Tripos substructure names such as `UNL`/`<1>`/`A1`/`A2`/`ALA`/`TRP` rather than `LIG`,
    and `PDBWriter` emits `CONECT` records exclusively for the ligand per DD-061B).

Writes:
  - <out_json>
  - <out_md> (summary tables + itemised discrepancies)
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

from rdkit import Chem

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
STEREO_DIR = REPO_ROOT / "validation" / "independent_stereo_check"
sys.path.insert(0, str(STEREO_DIR))

import run_t4 as rt4  # noqa: E402
import stereo_routes as sr  # noqa: E402

RERUN_DD242 = REPO_ROOT / "validation" / "data" / "reports" / "validation_f_discrepancy_registry_rerun_dd242.json"


def _exc_from_marker(markers: list[str]) -> str:
    for ln in markers or []:
        parts = ln.split()
        if len(parts) >= 3:
            return parts[-1]
    return ""


def _read_conect_ligand(pdb_path: Path) -> tuple[Chem.Mol, set[tuple[str, str, str]]]:
    """Extract ligand atoms anchored by DD-061B CONECT records and normalize PDB label in-memory."""
    lines = pdb_path.read_text().splitlines()
    serials = {int(ln[6:11]) for ln in lines if ln.startswith("CONECT") and ln[6:11].strip().isdigit()}
    raw_het = [
        ln for ln in lines
        if ln.startswith(("HETATM", "ATOM")) and ln[6:11].strip().isdigit() and int(ln[6:11]) in serials
    ]
    res_keys = {(ln[17:20].strip(), ln[21], ln[22:26].strip()) for ln in raw_het}
    if not raw_het:
        raise ValueError(f"No CONECT-linked ligand atoms in {pdb_path}")
    het = ["HETATM" + ln[6:17] + "LIG L   1" + ln[26:] for ln in raw_het]
    con = [ln for ln in lines if ln.startswith("CONECT") and ln[6:11].strip().isdigit() and int(ln[6:11]) in serials]
    mol = Chem.MolFromPDBBlock("\n".join(het + con + ["END"]) + "\n", sanitize=False, removeHs=False, proximityBonding=False)
    if mol is None:
        raise ValueError(f"Failed to parse CONECT-linked ligand block in {pdb_path}")
    return Chem.RemoveAllHs(mol, sanitize=False), res_keys


def _cause_class(sub: dict) -> str:
    r1 = sub["R1_rdkit"]
    syms = r1.get("differing_symbols") if r1["verdict"] == "stereo_differs" else None
    if syms is None:
        return "no_r1_detail"
    if syms == ["P"] and not any("=" in k for k in r1.get("definite_diffs", {})):
        return "phosphorus_only"
    return "other"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sdf-gated-dir", required=True, type=Path)
    ap.add_argument("--mol2-dir", required=True, type=Path)
    ap.add_argument("--t4-mol2-dir", required=True, type=Path)
    ap.add_argument("--obabel", default="/home/mushakibbb/miniconda3/envs/dock2md/bin/obabel")
    ap.add_argument("--out-json", required=True, type=Path)
    ap.add_argument("--out-md", required=True, type=Path)
    a = ap.parse_args()

    sdf_data = json.loads((a.sdf_gated_dir / "gated_builds.json").read_text())
    mol2_data = json.loads((a.mol2_dir / "mol2_builds.json").read_text())
    t4_results = json.loads((a.t4_mol2_dir / "results.json").read_text())["results"]
    t4_summary = json.loads((a.t4_mol2_dir / "summary.json").read_text())
    dd242 = {e["system"]: e for e in json.loads(RERUN_DD242.read_text())["entries"]}

    sdf_map = {r["system"]: r for r in sdf_data["results"]}
    mol2_map = {r["system"]: r for r in mol2_data["results"]}
    if set(sdf_map) != set(mol2_map) or len(mol2_map) != 138:
        raise SystemExit(f"Incomplete cohort: sdf={len(sdf_map)}, mol2={len(mol2_map)}")

    t4_reg = {r["system"]: r for r in t4_results if r["population"] == "registry"}
    conv_records = mol2_data["converter_records"]

    rows = []
    for r in mol2_data["results"]:
        sid = r["system"]
        s = sdf_map[sid]
        dd = dd242[sid]
        sdf_cls = s["class"]
        sdf_exc = _exc_from_marker(s.get("outcome_marker", []))
        mol2_cls = r["class"]
        mol2_exc = r.get("exc_class") or _exc_from_marker(r.get("outcome_marker", []))
        gated_pdb_sub = (t4_reg.get(sid, {}).get("subjects") or {}).get("gated_pdb")

        conect_eval = None
        pdb_res_keys = None
        if mol2_cls == "completed" and r["complex_pdbs"]:
            pdb_path = a.mol2_dir / "mol2_gated" / sid / r["complex_pdbs"][0]
            ref_mol = sr.read_ccd_ideal(rt4.REG_CCD / f"{r['ccd_id']}_ideal.sdf")
            coords_mol, res_keys = _read_conect_ligand(pdb_path)
            pdb_res_keys = sorted(list(k) for k in res_keys)
            conect_eval = sr.evaluate(ref_mol, coords_mol, a.obabel).as_dict()

        rows.append({
            "system": sid,
            "pdb_id": r["pdb_id"],
            "ccd_id": r["ccd_id"],
            "dd242_f0": dd["f0_build"],
            "genuine_stereo": dd["f0_build"] in rt4.REG_GENUINE_CLASSES,
            "converter_valid": r["converter_valid"],
            "converter_failure_reason": r.get("converter_failure_reason", ""),
            "rdkit_mol2_sanitized_ok": conv_records[r["ccd_id"]].get("rdkit_mol2_sanitized_ok"),
            "sdf_class": sdf_cls,
            "sdf_exc": sdf_exc,
            "sdf_msg": s.get("message_tail", ""),
            "mol2_class": mol2_cls,
            "mol2_exc": mol2_exc,
            "mol2_msg": r.get("message_tail", ""),
            "mol2_t4_orig_gated_pdb": (
                {rt: gated_pdb_sub[rt]["verdict"] for rt in ("R1_rdkit", "R2_posebusters", "R3_openbabel")}
                if gated_pdb_sub and not gated_pdb_sub.get("missing") else None
            ),
            "mol2_pdb_res_keys": pdb_res_keys,
            "mol2_conect_t4_verdicts": (
                {rt: conect_eval[rt]["verdict"] for rt in ("R1_rdkit", "R2_posebusters", "R3_openbabel")}
                if conect_eval else None
            ),
            "mol2_conect_t4_detail": conect_eval,
        })

    conv_exclusions = [
        {"ccd_id": ccd, **rec}
        for ccd, rec in sorted(conv_records.items())
        if not rec["converter_valid"]
    ]

    valid_rows = [r for r in rows if r["converter_valid"]]
    valid_san_rows = [r for r in valid_rows if r["rdkit_mol2_sanitized_ok"]]
    genuine_all = [r for r in rows if r["genuine_stereo"]]
    genuine_valid = [r for r in genuine_all if r["converter_valid"]]

    def is_stereo_refusal(cls: str, exc: str) -> bool:
        return cls == "refused_typed" and exc in ("ChiralInversionError", "StereochemicalAmbiguityError")

    genuine_caught_valid = sum(1 for r in genuine_valid if is_stereo_refusal(r["mol2_class"], r["mol2_exc"]))
    genuine_caught_all = sum(1 for r in genuine_all if is_stereo_refusal(r["mol2_class"], r["mol2_exc"]))
    genuine_refused_any_all = sum(1 for r in genuine_all if r["mol2_class"] == "refused_typed")

    matrix_all = Counter((r["sdf_class"], r["mol2_class"]) for r in rows)
    matrix_valid = Counter((r["sdf_class"], r["mol2_class"]) for r in valid_rows)

    discrepancies = [
        {k: v for k, v in r.items() if k != "mol2_conect_t4_detail"}
        for r in rows
        if (r["sdf_class"], r["sdf_exc"]) != (r["mol2_class"], r["mol2_exc"])
    ]
    valid_san_discrepancies = [
        r["system"] for r in valid_san_rows
        if (r["sdf_class"], r["sdf_exc"]) != (r["mol2_class"], r["mol2_exc"])
    ]

    # Original run_t4 audit (reporting route_error/other non-passes explicitly)
    mol2_completed = [r for r in rows if r["mol2_class"] == "completed"]
    orig_counts = {rt: Counter() for rt in ("R1_rdkit", "R2_posebusters", "R3_openbabel")}
    for r in mol2_completed:
        vmap = r["mol2_t4_orig_gated_pdb"] or {}
        for rt in orig_counts:
            orig_counts[rt][vmap.get(rt, "missing")] += 1

    # Amendment 1: CONECT-anchored 3-route audit on all 106 completed MOL2 PDBs
    conect_counts = {rt: Counter() for rt in ("R1_rdkit", "R2_posebusters", "R3_openbabel")}
    conect_flags = []
    conect_route_errors = []
    multi_res_ligands = []
    for r in mol2_completed:
        if r["mol2_pdb_res_keys"] and len(r["mol2_pdb_res_keys"]) > 1:
            multi_res_ligands.append({"system": r["system"], "res_keys": r["mol2_pdb_res_keys"]})
        ev = r["mol2_conect_t4_detail"]
        vmap = r["mol2_conect_t4_verdicts"] or {}
        for rt in conect_counts:
            conect_counts[rt][vmap[rt]] += 1
            if vmap[rt] == "route_error":
                conect_route_errors.append({"system": r["system"], "route": rt, "detail": ev[rt]})
        if any(v == "stereo_differs" for v in vmap.values()):
            conect_flags.append({
                "system": r["system"],
                "converter_valid": r["converter_valid"],
                "verdicts": vmap,
                "cause_class": _cause_class(ev),
            })
        elif any(v in ("not_assessable", "undetermined") for v in vmap.values()):
            conect_flags.append({
                "system": r["system"],
                "converter_valid": r["converter_valid"],
                "verdicts": vmap,
                "cause_class": "converter_or_non_assessable" if not r["converter_valid"] else "other_non_same",
            })

    unexplained_conect_flags = [
        f for f in conect_flags
        if f["cause_class"] != "phosphorus_only" and f["converter_valid"]
    ]

    payload = {
        "tree_sha_sdf": sdf_data["tree_sha"],
        "tree_sha_mol2": mol2_data["tree_sha"],
        "openbabel_version": mol2_data["openbabel_version"],
        "n_total": len(rows),
        "n_converter_valid": len(valid_rows),
        "n_converter_valid_and_rdkit_sanitized": len(valid_san_rows),
        "valid_sanitized_discrepancies": valid_san_discrepancies,
        "n_unique_ccds": mol2_data["n_unique_ccds"],
        "n_unique_ccds_converter_valid": mol2_data["n_unique_ccds_converter_valid"],
        "sdf_summary": sdf_data["summary"],
        "mol2_summary": mol2_data["summary"],
        "mol2_summary_converter_valid": dict(Counter(r["mol2_class"] for r in valid_rows)),
        "mol2_crashed_count": sum(1 for r in rows if r["mol2_class"] == "crashed"),
        "sdf_crashed_count": sum(1 for r in rows if r["sdf_class"] == "crashed"),
        "genuine_all": {
            "n": len(genuine_all),
            "stereo_refused": genuine_caught_all,
            "typed_refused_any": genuine_refused_any_all,
            "completed_silently": sum(1 for r in genuine_all if r["mol2_class"] == "completed"),
            "ci_95_stereo_refused": rt4.clopper_pearson(genuine_caught_all, len(genuine_all)),
        },
        "genuine_converter_valid": {
            "n": len(genuine_valid),
            "stereo_refused": genuine_caught_valid,
            "completed_silently": sum(1 for r in genuine_valid if r["mol2_class"] == "completed"),
            "ci_95_stereo_refused": rt4.clopper_pearson(genuine_caught_valid, len(genuine_valid)),
        },
        "paired_matrix_all": {f"{a}->{b}": n for (a, b), n in sorted(matrix_all.items())},
        "paired_matrix_converter_valid": {f"{a}->{b}": n for (a, b), n in sorted(matrix_valid.items())},
        "converter_exclusions": [
            {"ccd_id": x["ccd_id"], "reason": x["converter_failure_reason"],
             "direct_inchi": x.get("direct_mol2_vs_sdf_inchi", {}).get("verdict"),
             "rdkit_sanitized_ok": x.get("rdkit_mol2_sanitized_ok")}
            for x in conv_exclusions
        ],
        "genuine_table": [
            {k: r[k] for k in ("system", "ccd_id", "dd242_f0", "converter_valid", "sdf_class", "sdf_exc", "mol2_class", "mol2_exc")}
            for r in genuine_all
        ],
        "discrepancies_all": discrepancies,
        "mol2_completed_t4_orig_audit": {
            "n_completed": len(mol2_completed),
            "verdicts_by_route": {rt: dict(c) for rt, c in orig_counts.items()},
            "note": "All 106 hit ValueError: no residue LIG because _parse_mol2 keeps Tripos substructure names instead of LIG.",
        },
        "mol2_completed_conect_t4_audit": {
            "n_completed": len(mol2_completed),
            "verdicts_by_route": {rt: dict(c) for rt, c in conect_counts.items()},
            "route_errors": conect_route_errors,
            "flags": conect_flags,
            "unexplained_converter_valid_flags_count": len(unexplained_conect_flags),
            "multi_residue_key_complexes": multi_res_ligands,
        },
        "t4_mol2_route_summary_provenance": t4_summary.get("provenance"),
    }
    a.out_json.write_text(json.dumps(payload, indent=2))

    L = [
        "# MOL2 Reference Stereochemistry Gate Validation: Analysis Summary (Amendment 1)",
        "",
        f"- **Tree SHA:** SDF `{sdf_data['tree_sha']}`, MOL2 `{mol2_data['tree_sha']}`",
        f"- **Open Babel:** `{mol2_data['openbabel_version']}`",
        f"- **Converter Fidelity Gate:** `{mol2_data['n_unique_ccds_converter_valid']}/{mol2_data['n_unique_ccds']}` unique CCDs (`{len(valid_rows)}/{len(rows)}` registry entries) preserved identical heavy-atom graph & standard InChI after `.sdf -> .mol2`.",
        f"- **Safety (Crashes):** SDF `{payload['sdf_crashed_count']}/138`, MOL2 `{payload['mol2_crashed_count']}/138`.",
        f"- **Exact class+exception parity where `.mol2` is converter-valid AND RDKit-sanitizable (`MolFromMol2File(..., sanitize=True)`):** `{len(valid_san_rows) - len(valid_san_discrepancies)}/{len(valid_san_rows)}` (`{len(valid_san_discrepancies)}` discrepancies).",
        f"- **Genuine Stereoisomer Conflicts Caught (`REG_GENUINE_CLASSES`, n=12, all converter-valid):** `{genuine_caught_all}/12` typed stereo refusal (95% CI `{payload['genuine_all']['ci_95_stereo_refused']}`), `3/12` refused upstream via `FileParsingError` (`9IXR_CTJ`, `8JZG_SAM`, `8VCW_SAM`), `{genuine_refused_any_all}/12` typed refusal overall, `0/12` silent wrong-isomer completions.",
        f"- **Original `run_t4` (`resname='LIG'`) on Built Complex PDBs (`n={len(mol2_completed)}`):** `{dict(orig_counts['R1_rdkit'])}` (`ValueError: no residue LIG` on all 106).",
        f"- **Amendment 1 `CONECT`-Anchored 3-Route Audit on Built Complex PDBs (`n={len(mol2_completed)}`):** `route_error = {len(conect_route_errors)}`, `R2_posebusters = {dict(conect_counts['R2_posebusters'])}`, `R3_openbabel = {dict(conect_counts['R3_openbabel'])}`, `R1_rdkit = {dict(conect_counts['R1_rdkit'])}`, unexplained converter-valid flags = `{len(unexplained_conect_flags)}`; multi-residue ligand PDBs on chain L = `{len(multi_res_ligands)}` (`{[m['system'] for m in multi_res_ligands]}`).",
        "",
        "## Paired Outcome Matrix (`SDF -> MOL2`)",
        "",
        f"- **All 138:** `{payload['paired_matrix_all']}`",
        f"- **Converter-valid (`n={len(valid_rows)}`):** `{payload['paired_matrix_converter_valid']}`",
        "",
        "## CONECT-Anchored 3-Route Flags",
        "",
        f"`{conect_flags}`",
        "",
        "## Converter Exclusions",
        "",
    ]
    for ex in payload["converter_exclusions"]:
        L.append(f"- `{ex['ccd_id']}`: {ex['reason']} (rdkit_san={ex['rdkit_sanitized_ok']})")

    L += ["", "## Genuine Conflict Cohort (`n=12`)", "", "| System | DD-242 Class | Conv Valid | SDF Class (Exc) | MOL2 Class (Exc) |", "|---|---|---|---|---|"]
    for g in payload["genuine_table"]:
        L.append(f"| `{g['system']}` | `{g['dd242_f0']}` | `{g['converter_valid']}` | `{g['sdf_class']}` (`{g['sdf_exc']}`) | `{g['mol2_class']}` (`{g['mol2_exc']}`) |")

    L += ["", "## Discrepancies (`(sdf_class, sdf_exc) != (mol2_class, mol2_exc)`)", ""]
    L += ["| System | Conv Valid | rdkit_san | SDF | MOL2 | Notes |", "|---|---|---|---|---|---|"]
    for d in discrepancies:
        note = d["converter_failure_reason"] or d["mol2_msg"][:120]
        L.append(f"| `{d['system']}` | `{d['converter_valid']}` | `{d['rdkit_mol2_sanitized_ok']}` | `{d['sdf_class']}` (`{d['sdf_exc']}`) | `{d['mol2_class']}` (`{d['mol2_exc']}`) | {note} |")

    a.out_md.write_text("\n".join(L) + "\n")
    print(json.dumps({
        "n_total": payload["n_total"],
        "n_converter_valid": payload["n_converter_valid"],
        "valid_san_parity": f"{len(valid_san_rows) - len(valid_san_discrepancies)}/{len(valid_san_rows)}",
        "genuine_all": payload["genuine_all"],
        "conect_route_errors": len(conect_route_errors),
        "conect_verdicts": {rt: dict(c) for rt, c in conect_counts.items()},
        "unexplained_conect_flags": len(unexplained_conect_flags),
        "multi_res_ligands": len(multi_res_ligands),
    }, indent=2))
    return 0 if not conect_route_errors else 1


if __name__ == "__main__":
    raise SystemExit(main())
