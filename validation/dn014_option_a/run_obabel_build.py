"""
DN-014 option (a): run the Open Babel surfaces S1, S2, S3, C4 and the positive
control under ONE build (the Python environment this script runs in), and
record the raw, parsed outputs. Comparison happens separately, in compare.py.

Run with each build's own interpreter, e.g.
    ~/miniconda3/envs/dn014-bdecl/bin/python run_obabel_build.py MANIFEST OUT_DIR
Commands are exactly those DN-014's signed-off plan fixes (commit 72a00a7).
"""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

OBABEL = str(Path(sys.prefix) / "bin" / "obabel")
# Never inherit another environment's Open Babel plugin paths (DD-245, #172).
ENV = {k: v for k, v in os.environ.items() if not k.startswith("BABEL")}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(cmd: list[str]) -> dict:
    p = subprocess.run(cmd, capture_output=True, text=True, env=ENV, timeout=300)
    return {"cmd": cmd, "returncode": p.returncode, "stderr_tail": p.stderr[-400:]}


def parse_sdf(path: Path) -> list[dict]:
    """Every record, read the way Stage 3 read Arm 1 (removeHs=False, sanitize=False)."""
    out = []
    if not path.exists():
        return out
    for mol in Chem.SDMolSupplier(str(path), removeHs=False, sanitize=False):
        if mol is None:
            out.append({"parse_error": True})
            continue
        conf = mol.GetConformer() if mol.GetNumConformers() else None
        atoms = []
        for a in mol.GetAtoms():
            if a.GetAtomicNum() == 1:
                continue
            pos = conf.GetAtomPosition(a.GetIdx()) if conf else None
            atoms.append({
                "idx": a.GetIdx(),
                "el": a.GetSymbol(),
                "q": a.GetFormalCharge(),
                "nH": sum(1 for n in a.GetNeighbors() if n.GetAtomicNum() == 1),
                "xyz": [round(pos.x, 3), round(pos.y, 3), round(pos.z, 3)] if pos else None,
            })
        heavy = {a["idx"] for a in atoms}
        bonds_raw = sorted(
            [min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
             b.GetBondTypeAsDouble()]
            for b in mol.GetBonds()
            if b.GetBeginAtomIdx() in heavy and b.GetEndAtomIdx() in heavy
        )
        rec = {
            "n_atoms": mol.GetNumAtoms(), "n_heavy": len(atoms), "net_charge": Chem.GetFormalCharge(mol),
            "atoms": atoms, "bonds_raw": bonds_raw,
        }
        # Chemistry-level view: aromaticity perceived, so two Kekule forms of one
        # structure compare equal. A sanitize failure is recorded, not hidden.
        try:
            m2 = Chem.Mol(mol)
            Chem.SanitizeMol(m2)
            rec["bonds_arom"] = sorted(
                [min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                 b.GetBondTypeAsDouble()]
                for b in m2.GetBonds()
                if b.GetBeginAtomIdx() in heavy and b.GetEndAtomIdx() in heavy
            )
            rec["inchi"] = Chem.MolToInchi(m2) or None
            rec["smiles"] = Chem.MolToSmiles(Chem.RemoveHs(m2))
        except Exception as exc:  # noqa: BLE001 - recorded as data
            rec["sanitize_error"] = str(exc)[:200]
        out.append(rec)
    return out


def parse_mol2(path: Path) -> list[dict]:
    """Record-level view of a MOL2 file: atom count, bond count, SYBYL types."""
    recs, cur, section = [], None, None
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("@<TRIPOS>"):
            section = line.strip()
            if section == "@<TRIPOS>MOLECULE":
                cur = {"types": [], "n_bonds": 0}
                recs.append(cur)
            continue
        if cur is None or not line.strip():
            continue
        if section == "@<TRIPOS>ATOM":
            f = line.split()
            if len(f) >= 6:
                cur["types"].append(f[5])
        elif section == "@<TRIPOS>BOND":
            cur["n_bonds"] += 1
    for r in recs:
        r["n_atoms"] = len(r["types"])
    return recs


def main() -> None:
    manifest = json.loads(Path(sys.argv[1]).read_text())
    out = Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)

    from openbabel import openbabel as ob

    build = {
        "obabel": OBABEL,
        "obabel_sha256": sha256(Path(OBABEL)),
        "obabel_V": subprocess.run([OBABEL, "-V"], capture_output=True, text=True, env=ENV).stdout.strip(),
        "OBReleaseVersion": ob.OBReleaseVersion(),
        "python": sys.version.split()[0],
        "prefix": sys.prefix,
    }

    def verify(entry: dict) -> Path:
        p = Path(entry["path"])
        if sha256(p) != entry["sha256"]:
            raise SystemExit(f"INVALID RUN: manifest hash mismatch for {p}")
        return p

    tasks = []  # (surface, key, cmd, output_path, kind)
    for e in manifest["C1"]["valF_popA_f2geom_coord_only_pdb"]:
        p = verify(e)
        key = f"valF/{p.parent.name}"
        o = out / "S1" / f"{key.replace('/', '__')}.sdf"
        tasks.append(("S1", key, [OBABEL, str(p), "-O", str(o), "-h"], o, "sdf"))
    for e in manifest["C1"]["valG_stage3_crystal_ligand_pdb"]:
        p = verify(e)
        key = f"valG/{p.parent.parent.name}"
        o = out / "S1" / f"{key.replace('/', '__')}.sdf"
        tasks.append(("S1", key, [OBABEL, str(p), "-O", str(o), "-h"], o, "sdf"))
        o4 = out / "C4" / f"{p.parent.parent.name}.sdf"
        tasks.append(("C4", p.parent.parent.name,
                      [OBABEL, "-ipdb", str(p), "-osdf", "-O", str(o4), "-p", "7.4"], o4, "sdf"))
    for e in manifest["positive_control"]:
        p = verify(e)
        o = out / "control" / "aza_p74.sdf"
        tasks.append(("control", "AZA", [OBABEL, str(p), "-O", str(o), "-p", "7.4"], o, "sdf"))

    for d in (out / "S1", out / "C4", out / "control", out / "S2", out / "S3"):
        d.mkdir(parents=True, exist_ok=True)

    def do(task):
        surface, key, cmd, o, kind = task
        r = run(cmd)
        r.update({"surface": surface, "key": key, "records": parse_sdf(o)})
        return r

    with ThreadPoolExecutor(max_workers=8) as pool:
        results = list(pool.map(do, tasks))

    # S2: multi-record MOL2 splitting, exactly `obabel <in> -O <prefix>.mol2 -m`.
    for e in manifest["C2"]:
        p = verify(e)
        if p.suffix != ".mol2":
            continue
        d = out / "S2" / p.stem
        d.mkdir(parents=True, exist_ok=True)
        r = run([OBABEL, str(p.resolve()), "-O", str(d / f"{p.stem}.mol2"), "-m"])
        files = sorted(d.glob("*.mol2"))
        r.update({"surface": "S2", "key": p.name,
                  "files": [{"name": f.name, "records": parse_mol2(f)} for f in files]})
        results.append(r)

    # S3: rdock_runner's three conversions, same argument shapes.
    rec = next(Path(e["path"]) for e in manifest["C2"] if e["path"].endswith("1YET_receptor.pdb"))
    ref = next(Path(e["path"]) for e in manifest["C2"] if e["path"].endswith("1YET_reference_ligand.sd"))
    verify(next(e for e in manifest["C2"] if e["path"].endswith("1YET_receptor.pdb")))
    verify(next(e for e in manifest["C2"] if e["path"].endswith("1YET_reference_ligand.sd")))
    s3 = out / "S3"
    r = run([OBABEL, str(rec.resolve()), "-O", str(s3 / "receptor.mol2")])
    r.update({"surface": "S3", "key": "receptor_to_mol2", "records": parse_mol2(s3 / "receptor.mol2")})
    results.append(r)
    r = run([OBABEL, str(ref.resolve()), "-O", str(s3 / "ref.sd")])
    r.update({"surface": "S3", "key": "reference_to_sd", "records": parse_sdf(s3 / "ref.sd")})
    results.append(r)
    r = run([OBABEL, str(s3 / "ref.sd"), "-O", str(s3 / "probe.sd"), "-d"])
    r.update({"surface": "S3", "key": "reference_probe_d", "records": parse_sdf(s3 / "probe.sd")})
    results.append(r)

    (out / "obabel_results.json").write_text(json.dumps({"build": build, "results": results}) + "\n")
    print(json.dumps({"build": build, "n_results": len(results)}))


if __name__ == "__main__":
    main()
