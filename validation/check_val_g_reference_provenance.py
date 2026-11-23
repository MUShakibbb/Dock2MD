"""Check the CCD references behind Validation G's stored arm outputs (DD-446).

``validation/rescore_val_g_oracle_variants.py`` compared the manifest's ``ccd_sha256`` with
``runs/<system>/common/<CCD>_ideal.sdf``. That file is rewritten through RDKit by the stage-3
dispatcher, so its bytes can never equal the originally downloaded file the manifest hashed, and the
check flagged every system. This script makes the check that was meant:

1. the originally cached ``<CCD>_ideal.sdf`` hashes to the manifest's ``ccd_sha256``;
2. the rewritten copy the oracle read is the same molecule (canonical SMILES and net charge).

Run with ``python -m validation.check_val_g_reference_provenance``.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import yaml
from rdkit import Chem, RDLogger

REPO = Path(__file__).resolve().parent.parent
D = Path("/mnt/d/Research_works/Dock2MD/validation_g")


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--manifest", type=Path, default=REPO / "validation/data/manifests/val_g_stage3.yaml")
    p.add_argument("--ccd-cache", type=Path, default=D / "frozen_inputs_stage3/ccd_cache")
    p.add_argument("--runs", type=Path, default=D / "stage3_rerun_208/runs")
    p.add_argument("--out", type=Path, default=None)
    args = p.parse_args(argv)
    RDLogger.DisableLog("rdApp.*")

    entries = yaml.safe_load(args.manifest.read_text())["entries"]
    checked, hash_ok, same_mol, missing = 0, 0, 0, []
    bad_hash: list[str] = []
    bad_mol: list[str] = []
    for e in entries:
        sid = f"{e['pdb_id']}_{e['ccd_id']}"
        cached = args.ccd_cache / f"{e['ccd_id']}_ideal.sdf"
        rewritten = args.runs / sid / "common" / f"{e['ccd_id']}_ideal.sdf"
        if not (cached.exists() and rewritten.exists()):
            missing.append(sid)
            continue
        checked += 1
        if hashlib.sha256(cached.read_bytes()).hexdigest() == e["provenance"]["ccd_sha256"]:
            hash_ok += 1
        else:
            bad_hash.append(sid)
        a = next(Chem.SDMolSupplier(str(cached), removeHs=False), None)
        b = next(Chem.SDMolSupplier(str(rewritten), removeHs=False), None)
        if (a is not None and b is not None and Chem.MolToSmiles(a) == Chem.MolToSmiles(b)
                and Chem.GetFormalCharge(a) == Chem.GetFormalCharge(b)):
            same_mol += 1
        else:
            bad_mol.append(sid)
    result = {"n_manifest": len(entries), "checked": checked, "missing_either_file": missing,
              "cache_sha256_equals_manifest": hash_ok, "cache_hash_mismatch": bad_hash,
              "rewritten_copy_same_molecule": same_mol, "rewritten_copy_differs": bad_mol}
    text = json.dumps(result, indent=1)
    if args.out:
        args.out.write_text(text + "\n")
    print(text)
    return 0 if not (bad_hash or bad_mol) else 1


if __name__ == "__main__":
    sys.exit(main())
