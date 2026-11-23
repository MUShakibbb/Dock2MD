#!/usr/bin/env python
"""Runnable demonstration: ligands whose coordinates carry the other stereoisomer, and the gate.

For each case in cases.yaml this script

  1. downloads the PDB entry (mmCIF) and the wwPDB Chemical Component Dictionary ideal SDF of the
     ligand from files.rcsb.org (hashes are written to downloads.json),
  2. extracts the deposited ligand with the CCD bond orders (the rule of validation/run_population_b_confirmatory.py:
     the first residue with the ligand's code and the full heavy-atom count),
  3. applies a COORDINATE-BASED test: is the stereochemistry perceived from the heavy-atom coordinates the one the
     CCD declares? (RDKit, hydrogens removed),
  4. runs the shipped command `dock2md build ... -l <CCD>_ideal.sdf --mode md` and reports whether the current
     geometry gate refuses it, with the typed error.

Usage:  python run_example.py --work-dir <NEW empty directory> [--dock2md "python -m dock2md"]

Needs: network access, rdkit, gemmi, pyyaml, and dock2md on PATH (or --dock2md). Not run offline.
Exit code 0 when the observed refusals match cases.yaml, 1 when they do not (the table is printed either way).
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import shlex
import subprocess
import sys
import urllib.request
from pathlib import Path

import gemmi
import yaml
from rdkit import Chem
from rdkit.Chem import AllChem

HERE = Path(__file__).resolve().parent
CIF_URL = "https://files.rcsb.org/download/{pdb}.cif.gz"
CCD_URL = "https://files.rcsb.org/ligands/download/{ccd}_ideal.sdf"


def fetch(url: str, dest: Path, record: dict) -> None:
    if not dest.exists():
        req = urllib.request.Request(url, headers={"User-Agent": "dock2md-example"})
        with urllib.request.urlopen(req, timeout=120) as r:
            dest.write_bytes(r.read())
    record[dest.name] = {"url": url, "sha256": hashlib.sha256(dest.read_bytes()).hexdigest(), "bytes": dest.stat().st_size}


def extract(pdb: str, ccd: str, cif: Path, ideal: Path, out: Path):
    """Protein PDB, deposited ligand SDF (CCD bond orders) and the CCD ideal molecule, or None with a reason."""
    st = gemmi.make_structure_from_block(gemmi.cif.read_string(gzip.decompress(cif.read_bytes()).decode()).sole_block())
    ref = next(Chem.SDMolSupplier(str(ideal), removeHs=False), None)
    if ref is None:
        return None, "CCD ideal unreadable"
    ref_heavy = Chem.RemoveHs(ref)
    lig_st, lig_chain, found = gemmi.Structure(), gemmi.Chain("L"), None
    lig_model = gemmi.Model("1")
    for m in st:
        for c in m:
            for r in c:
                if r.name != ccd:
                    continue
                atoms, seen = [], set()
                for a in r:
                    if not a.element.is_hydrogen and a.altloc in ("\x00", "", "A") and a.name not in seen:
                        seen.add(a.name)
                        atoms.append(a)
                if len(atoms) == ref_heavy.GetNumAtoms():
                    nr = gemmi.Residue()
                    nr.name, nr.seqid = ccd, r.seqid
                    for a in atoms:
                        nr.add_atom(a)
                    lig_chain.add_residue(nr)
                    lig_model.add_chain(lig_chain)
                    lig_st.add_model(lig_model)
                    found = r
                    break
            if found:
                break
        if found:
            break
    if not found:
        return None, "no ligand residue with the full heavy-atom count"
    raw = Chem.MolFromPDBBlock(lig_st.make_pdb_string(), sanitize=False, removeHs=False)
    dep = AllChem.AssignBondOrdersFromTemplate(ref_heavy, raw)
    Chem.SanitizeMol(dep)
    Chem.MolToMolFile(dep, str(out / f"{pdb}_{ccd}_ligand.sdf"))
    prot = st.clone()
    while len(prot) > 1:
        del prot[1]
    for c in prot[0]:
        for i in range(len(c) - 1, -1, -1):
            r = c[i]
            if (r.name == ccd and r.seqid == found.seqid) or r.name in ("HOH", "WAT"):
                del c[i]
    prot.shorten_chain_names()
    (out / f"{pdb}_protein.pdb").write_text(prot.make_pdb_string())
    return (dep, ref), ""


def _skeleton(mol: Chem.Mol) -> Chem.Mol:
    g = Chem.RWMol(mol)
    for at in g.GetAtoms():
        at.SetFormalCharge(0)
        at.SetIsAromatic(False)
        at.SetNoImplicit(True)
        at.SetNumExplicitHs(0)
        at.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    for bd in g.GetBonds():
        bd.SetBondType(Chem.BondType.SINGLE)
        bd.SetIsAromatic(False)
        bd.SetStereo(Chem.BondStereo.STEREONONE)
    out = g.GetMol()
    out.UpdatePropertyCache(strict=False)
    return out


def place_on_coordinates(ref: Chem.Mol, dep: Chem.Mol) -> Chem.Mol | None:
    """The CCD graph (declared bond orders and charges) carrying the heavy-atom coordinates of the deposit."""
    ref_h, dep_h = Chem.RemoveAllHs(ref, sanitize=True), Chem.RemoveAllHs(dep, sanitize=False)
    match = _skeleton(dep_h).GetSubstructMatch(_skeleton(ref_h))
    if not match or ref_h.GetNumAtoms() != dep_h.GetNumAtoms():
        return None
    placed = Chem.Mol(ref_h)
    conf, dconf = placed.GetConformer(), dep_h.GetConformer()
    for ri, di in enumerate(match):
        conf.SetAtomPosition(ri, dconf.GetAtomPosition(di))
    return placed


def perceived_smiles(mol: Chem.Mol) -> str:
    """Isomeric SMILES from the 3D coordinates; symmetric phosphorus is excluded (DD-217 invariant 4)."""
    m = Chem.Mol(mol)
    Chem.AssignStereochemistryFrom3D(m)
    for at in m.GetAtoms():
        if at.GetSymbol() == "P":
            at.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    return Chem.MolToSmiles(m, isomericSmiles=True)


def run_build(cmd: list[str], case: Path, pdb: str, ccd: str) -> tuple[str, str]:
    out = case / "build"
    out.mkdir(exist_ok=True)
    full = cmd + ["build", "-r", str(case / f"{pdb}_protein.pdb"), "-d", str(case / f"{pdb}_{ccd}_ligand.sdf"),
                  "-l", str(case / f"{ccd}_ideal.sdf"), "--engine", "generic", "--mode", "md", "--include-hetatm",
                  "--overwrite", "-o", str(out)]
    try:
        r = subprocess.run(full, capture_output=True, text=True, timeout=300)
    except subprocess.TimeoutExpired:
        return "timed_out", ""
    text = r.stdout + "\n" + r.stderr
    (case / "build.log").write_text(text)
    marker = next((ln for ln in text.splitlines() if ln.startswith("DOCK2MD_OUTCOME")), "")
    err = next((ln for ln in text.splitlines() if ln.startswith("ERROR:")), "")
    if r.returncode == 0:
        return "completed", ""
    if "typed_error" in marker or "reported_failure" in marker:
        return "refused (" + marker.split("typed_error ")[-1] + ")", err[:200]
    return "crashed", err[:200]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work-dir", required=True, type=Path)
    ap.add_argument("--dock2md", default="dock2md", help='command prefix, e.g. "python -m dock2md"')
    a = ap.parse_args()
    if a.work_dir.exists() and any(a.work_dir.iterdir()):
        print(f"REFUSED: {a.work_dir} exists and is not empty; use a new directory.", file=sys.stderr)
        return 2
    a.work_dir.mkdir(parents=True, exist_ok=True)
    cfg = yaml.safe_load((HERE / "cases.yaml").read_text())
    cmd = shlex.split(a.dock2md)
    downloads: dict = {}
    rows, mismatches = [], 0
    for case in cfg["cases"] + cfg["controls"]:
        pdb, ccd, kind = case["pdb"], case["ccd"], case["kind"]
        d = a.work_dir / f"{pdb}_{ccd}"
        d.mkdir()
        try:
            fetch(CIF_URL.format(pdb=pdb), d / f"{pdb}.cif.gz", downloads)
            fetch(CCD_URL.format(ccd=ccd), d / f"{ccd}_ideal.sdf", downloads)
            got, why = extract(pdb, ccd, d / f"{pdb}.cif.gz", d / f"{ccd}_ideal.sdf", d)
        except Exception as exc:
            got, why = None, f"{type(exc).__name__}: {str(exc)[:100]}"
        if got is None:
            rows.append((f"{pdb}_{ccd}", kind, "-", f"not run: {why}"))
            mismatches += 1
            continue
        dep, ref = got
        placed = place_on_coordinates(ref, dep)
        if placed is None:
            coord = "not assessable"
        else:
            coord = "other stereoisomer" if perceived_smiles(placed) != perceived_smiles(Chem.RemoveAllHs(ref, sanitize=True)) else "as declared"
        build, msg = run_build(cmd, d, pdb, ccd)
        expect_refused = kind != "control"
        observed_refused = build.startswith("refused")
        if observed_refused != expect_refused:
            mismatches += 1
        rows.append((f"{pdb}_{ccd}", kind, coord, build + (f" | {msg}" if msg else "")))
    (a.work_dir / "downloads.json").write_text(json.dumps(downloads, indent=1))
    w = [max(len(r[i]) for r in rows + [("case", "kind", "coordinate test", "current build")]) for i in range(3)]
    print(f"{'case':<{w[0]}}  {'kind':<{w[1]}}  {'coordinate test':<{w[2]}}  current build")
    for r in rows:
        print(f"{r[0]:<{w[0]}}  {r[1]:<{w[1]}}  {r[2]:<{w[2]}}  {r[3]}")
    print(f"\nrefusals differing from cases.yaml: {mismatches}")
    print("Coordinate test: RDKit stereo from the heavy-atom coordinates against the CCD ideal, phosphorus excluded."
          " 'ambiguous' cases (8YP5) are twisted double bonds that RDKit may still read as a definite flip.")
    return 0 if mismatches == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
