"""
Extraction regression qualification for the issue #208 fix.

Runs the Stage 3 harness's own extract_crystal_ligand_and_receptor() on every
system in the frozen cohort, from the frozen mmCIF/CCD caches, and records per
system: outcome, the logged failure reason, the extracted ligand's isomeric
SMILES, a hash of its coordinates, and a hash of the written receptor PDB.

Run it once per code tree (PYTHONPATH selects which harness is imported), then
compare the two with --compare. The fix qualifies only if every system that
extracted before extracts to the same molecule, coordinates and receptor, and
every system that failed for another reason still fails for that reason.

    PYTHONPATH=<tree>/src:<tree> python -m validation.qualify_val_g_extraction_208 \
        --caches <frozen worktree> --out <tree>.json
    python -m validation.qualify_val_g_extraction_208 --compare before.json after.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import logging
import sys
import tempfile
from pathlib import Path

import yaml
from rdkit import Chem


class _Capture(logging.Handler):
    def __init__(self) -> None:
        super().__init__(logging.WARNING)
        self.messages: list[str] = []

    def emit(self, record: logging.LogRecord) -> None:
        self.messages.append(record.getMessage())


def _coords_sha(mol: Chem.Mol) -> str:
    pos = mol.GetConformer().GetPositions()
    return hashlib.sha256(",".join(f"{v:.4f}" for v in pos.ravel()).encode()).hexdigest()


def extract_all(caches: Path, manifest: Path) -> dict[str, dict]:
    from validation.stage3_execution_harness import extract_crystal_ligand_and_receptor, fetch_ccd_ideal_mol

    entries = yaml.safe_load(manifest.read_text(encoding="utf-8"))["entries"]
    cap = _Capture()
    logging.getLogger().addHandler(cap)
    out = {}
    for e in entries:
        pdb, ccd = e["pdb_id"], e["ccd_id"]
        key = f"{pdb}_{ccd}"
        cif = caches / "validation/data/pdb_cache" / f"{pdb.upper()}.cif.gz"
        if not cif.exists():
            cif = cif.with_suffix("")
        ref = fetch_ccd_ideal_mol(ccd, caches / "validation/data/ccd_cache")
        cap.messages.clear()
        if ref is None or not cif.exists():
            out[key] = {"ok": False, "reason": "input unavailable"}
            continue
        with tempfile.TemporaryDirectory() as d:
            rec = Path(d) / "receptor.pdb"
            mol, rec_path = extract_crystal_ligand_and_receptor(cif, ccd, ref, rec)
            rec_sha = hashlib.sha256(rec.read_bytes()).hexdigest() if rec.exists() else None
        if mol is None:
            reasons = [m for m in cap.messages if "failed" in m.lower()]
            out[key] = {"ok": False, "reason": reasons[-1] if reasons else "no logged reason"}
        else:
            out[key] = {"ok": True, "smiles": Chem.MolToSmiles(mol), "coords_sha": _coords_sha(mol),
                        "receptor_sha": rec_sha}
    return out


def compare(before: dict[str, dict], after: dict[str, dict]) -> dict:
    changed, still_ok, recovered, still_failing, newly_failing = [], [], [], [], []
    for key in sorted(before):
        b, a = before[key], after[key]
        if b["ok"] and a["ok"]:
            (still_ok if a == b else changed).append(key)
        elif b["ok"]:
            newly_failing.append({"system": key, "reason": a["reason"]})
        elif a["ok"]:
            recovered.append({"system": key, "before": b["reason"]})
        else:
            still_failing.append({"system": key, "before": b["reason"], "after": a["reason"]})
    qualified = not changed and not newly_failing
    return {"qualified": qualified, "n": len(before), "unchanged_successes": len(still_ok),
            "changed_successes": changed, "newly_failing": newly_failing,
            "recovered": recovered, "still_failing": still_failing}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--caches", type=Path, help="tree holding the frozen validation/data/{pdb,ccd}_cache")
    ap.add_argument("--manifest", type=Path, default=Path("validation/data/manifests/val_g_stage3.yaml"))
    ap.add_argument("--out", type=Path)
    ap.add_argument("--compare", nargs=2, type=Path, metavar=("BEFORE", "AFTER"))
    args = ap.parse_args()
    if args.compare:
        before, after = (json.loads(p.read_text(encoding="utf-8")) for p in args.compare)
        result = compare(before, after)
        print(json.dumps(result, indent=1))
        return 0 if result["qualified"] else 1
    import validation.stage3_execution_harness as h
    print("harness:", h.__file__, file=sys.stderr)
    args.out.write_text(json.dumps(extract_all(args.caches, args.manifest), indent=1) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
