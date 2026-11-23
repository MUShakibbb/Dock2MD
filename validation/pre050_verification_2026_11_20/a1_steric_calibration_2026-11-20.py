"""Read-only calibration of non-covalent ligand-protein heavy-atom vdW ratios for A1 (DD-498)."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

from rdkit import Chem

PT = Chem.GetPeriodicTable()
W_SRC = Path("/home/mushakibbb/Gromacs/wt-pre050-fixes/src")
sys.path.insert(0, str(W_SRC))

from dock2md.md_receptor_extraction import derive_protein_only_receptor  # noqa: E402


def r_vdw(el: str) -> float:
    return PT.GetRvdw(el)


def r_cov(el: str) -> float:
    return PT.GetRcovalent(el)


def protein_heavy_atoms_from_pdb(pdb_path: Path, exclude_resnames: set[str] | None = None):
    atoms = []
    for ln in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not ln.startswith("ATOM  "):
            continue
        alt = ln[16] if len(ln) > 16 else " "
        if alt not in (" ", "A"):
            continue
        resn = ln[17:20].strip()
        if exclude_resnames and resn in exclude_resnames:
            continue
        el = ln[76:78].strip() if len(ln) >= 78 else ""
        if not el:
            el = "".join(ch for ch in ln[12:16] if ch.isalpha())[:1]
        el = el.capitalize()
        if el in ("", "H", "D"):
            continue
        try:
            xyz = (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))
        except ValueError:
            continue
        label = f"{resn} {ln[21].strip() or '-'} {ln[22:27].strip()} {ln[12:16].strip()}"
        atoms.append((el, label, xyz))
    return atoms


def ligand_heavy_atoms_from_sdf(sdf_path: Path):
    sup = Chem.SDMolSupplier(str(sdf_path), removeHs=False, sanitize=False)
    mol = next((m for m in sup if m is not None), None)
    if mol is None or mol.GetNumConformers() == 0:
        return []
    conf = mol.GetConformer()
    out = []
    for a in mol.GetAtoms():
        if a.GetAtomicNum() <= 1:
            continue
        p = conf.GetAtomPosition(a.GetIdx())
        sym = a.GetSymbol().capitalize()
        out.append((sym, f"{sym}{a.GetIdx() + 1}", (p.x, p.y, p.z)))
    return out


def ligand_heavy_atoms_from_pdb_hetatm(pdb_path: Path, resname: str = "LIG"):
    out = []
    for ln in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not (ln.startswith("HETATM") or ln.startswith("ATOM  ")):
            continue
        if ln[17:20].strip() != resname:
            continue
        el = ln[76:78].strip() if len(ln) >= 78 else ""
        if not el:
            el = "".join(ch for ch in ln[12:16] if ch.isalpha())[:1]
        el = el.capitalize()
        if el in ("", "H", "D"):
            continue
        xyz = (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))
        out.append((el, f"{resname} {ln[12:16].strip()}", xyz))
    return out


def min_contact(prot_atoms, lig_atoms):
    best_vdw = None
    best_dist = None
    for le, ll, lxyz in lig_atoms:
        l_v = r_vdw(le)
        l_c = r_cov(le)
        for pe, pl, pxyz in prot_atoms:
            if abs(lxyz[0] - pxyz[0]) > 4.5 or abs(lxyz[1] - pxyz[1]) > 4.5 or abs(lxyz[2] - pxyz[2]) > 4.5:
                continue
            d = math.dist(lxyz, pxyz)
            vsum = l_v + r_vdw(pe)
            csum = l_c + r_cov(pe)
            vr = d / vsum
            cr = d / csum
            if best_vdw is None or vr < best_vdw["vdw_ratio"]:
                best_vdw = {
                    "lig": ll, "lig_el": le, "prot": pl, "prot_el": pe,
                    "dist": round(d, 4), "vdw_sum": round(vsum, 4),
                    "vdw_ratio": round(vr, 4), "cov_ratio": round(cr, 4),
                }
            if best_dist is None or d < best_dist["dist"]:
                best_dist = {
                    "lig": ll, "lig_el": le, "prot": pl, "prot_el": pe,
                    "dist": round(d, 4), "vdw_sum": round(vsum, 4),
                    "vdw_ratio": round(vr, 4), "cov_ratio": round(cr, 4),
                }
    return best_vdw, best_dist


def main():
    summary = {}

    # 1. C2 CONTROL vs X1 (26 pairs in fixtures_main)
    fx_main = Path("/mnt/d/Research_works/Dock2MD/Claude/c2_failure_injection_2026-11/work/fixtures_main")
    c2_ctrl, c2_x1 = [], []
    for cid_dir in sorted(fx_main.iterdir()):
        if not cid_dir.is_dir():
            continue
        for case, bucket in (("CONTROL", c2_ctrl), ("X1", c2_x1)):
            cdir = cid_dir / case
            if not (cdir / "complex.pdb").exists():
                continue
            pa = protein_heavy_atoms_from_pdb(cdir / "complex.pdb", exclude_resnames={"LIG"})
            la = ligand_heavy_atoms_from_pdb_hetatm(cdir / "complex.pdb", "LIG")
            bv, bd = min_contact(pa, la)
            bucket.append({"id": cid_dir.name, **(bv or {})})
    c2_ctrl.sort(key=lambda x: x.get("vdw_ratio", 99))
    c2_x1.sort(key=lambda x: x.get("vdw_ratio", 99), reverse=True)
    summary["c2_control"] = {"n": len(c2_ctrl), "min_vdw_ratio": c2_ctrl[0], "lowest_5": c2_ctrl[:5]}
    summary["c2_x1"] = {"n": len(c2_x1), "max_vdw_ratio": c2_x1[0], "highest_5": c2_x1[:5], "lowest_3": c2_x1[-3:]}

    # 2. All 85 Astex Diverse Set native complexes
    astex_root = Path("/mnt/d/Research_works/Dock2MD/Claude/redocking_external_2026-11-12/astex_diverse_set")
    astex_rows = []
    for adir in sorted(astex_root.iterdir()):
        if not adir.is_dir():
            continue
        cid = adir.name
        prot_p = adir / f"{cid}_protein.pdb"
        lig_p = adir / f"{cid}_ligand.sdf"
        if not (prot_p.exists() and lig_p.exists()):
            continue
        pa = protein_heavy_atoms_from_pdb(prot_p)
        la = ligand_heavy_atoms_from_sdf(lig_p)
        bv, _ = min_contact(pa, la)
        if bv:
            astex_rows.append({"id": cid, **bv})
    astex_rows.sort(key=lambda x: x["vdw_ratio"])
    summary["astex_85"] = {"n": len(astex_rows), "lowest_10": astex_rows[:10]}

    # 3. All 505 Docked Pose Handover (P1 + P2 R1 reconstructed ligands vs Astex protein)
    handover_root = Path("/mnt/d/Research_works/Dock2MD/Claude/docked_pose_handover_2026-11-12")
    ho_rows = []
    for arm in ("P1", "P2"):
        for sdir in sorted((handover_root / arm).iterdir()):
            if not sdir.is_dir():
                continue
            cid = sdir.name
            pa = protein_heavy_atoms_from_pdb(astex_root / cid / f"{cid}_protein.pdb")
            for sdf in sorted((sdir / "r1").glob("lig_*.sdf")):
                la = ligand_heavy_atoms_from_sdf(sdf)
                bv, _ = min_contact(pa, la)
                if bv:
                    ho_rows.append({"arm": arm, "id": cid, "pose": sdf.stem, **bv})
    ho_rows.sort(key=lambda x: x["vdw_ratio"])
    summary["handover_505"] = {
        "n": len(ho_rows),
        "lowest_15": ho_rows[:15],
        "counts_below_threshold": {
            str(t): sum(1 for r in ho_rows if r["vdw_ratio"] < t)
            for t in (0.66, 0.68, 0.70, 0.72, 0.74, 0.75)
        },
    }

    # 4. Validation corpus MD complexes (experiments/VAL-*)
    exp_root = Path("/home/mushakibbb/Gromacs/claude/experiments")
    import tempfile
    val_rows = []
    cases = [
        ("VAL-002", exp_root / "VAL-002_3HTB_JZ4/complex_generic.pdb", "JZ4"),
        ("VAL-003", exp_root / "VAL-003_1IEP/reconstructed_complex.pdb/docked_sti_pose1_complex.pdb", "LIG"),
        ("VAL-004", exp_root / "VAL-004_1RA2/prepared_complex.pdb", "FOL"),
        ("VAL-005", exp_root / "VAL-005_1CIL/prepared_complex.pdb", "ETS"),
        ("VAL-006", exp_root / "VAL-006_1HXW/prepared_complex.pdb", "RIT"),
        ("VAL-010", exp_root / "VAL-010_4EY7/complex_generic.pdb", "E20"),
        ("VAL-011", exp_root / "VAL-011_1OYT/complex_generic.pdb", "FSN"),
        ("VAL-012", exp_root / "VAL-012_1FKB/complex_generic.pdb", "RAP"),
        ("VAL-013", exp_root / "VAL-013_1MRQ/complex_generic.pdb", "STR"),
        ("VAL-015", exp_root / "VAL-015_3HTB_REDO/complex_generic.pdb", "JZ4"),
    ]
    with tempfile.TemporaryDirectory() as td:
        for vid, cpath, resn in cases:
            if not cpath.is_file():
                continue
            rpath = Path(td) / f"{vid}_rec.pdb"
            derive_protein_only_receptor(cpath, rpath, ligand_resname=resn)
            pa = protein_heavy_atoms_from_pdb(rpath)
            la = ligand_heavy_atoms_from_pdb_hetatm(cpath, resn)
            bv, _ = min_contact(pa, la)
            if bv:
                val_rows.append({"id": vid, "resn": resn, **bv})
    val_rows.sort(key=lambda x: x["vdw_ratio"])
    summary["corpus_val"] = {"n": len(val_rows), "all": val_rows}

    out = Path("/home/mushakibbb/.gemini/antigravity-cli/brain/0e1a23aa-a0e2-42e7-86a0-c8cb3c9d88ea/scratch/a1_steric_calibration.json")
    out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
