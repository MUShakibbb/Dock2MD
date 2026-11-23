"""
build_curated_sites.py -- resolve exact "{chain}:{resname}{resnum}" residue
keys for every D4 curated-site residue, for all 20 defensible targets, from
REAL data only (interactions.csv first, real receptor complex coordinates
as fallback for residues with zero real contacts). No residue NUMBER is
changed here -- this only resolves chain/resname for numbers already frozen
in D4_design_proposal.md Parts 1/1a/1b.
"""
from __future__ import annotations

import csv
import json
import os

BASE = "/mnt/d/Research_works/Dock2MD/benchmark_data/campaign/DEKOIS"

# Frozen residue NUMBERS per target (Parts 1, 1a, 1b -- unchanged from the
# design document). mdm2 included for completeness even though excluded
# from the statistical contrast by gate 5.
RESIDUE_NUMS = {
    "cox2": [33, 118, 356, 386, 389, 531, 607],
    "hiv1pr": [25],
    "itk": [369, 391, 482],  # corrected 2026-08-26 (Part 1d): zinc-finger residues removed
    "pde5": [613, 617, 653, 654, 764, 817],
    "rock-1": [82, 105, 198],
    "pygl-out": [43, 44, 45, 76, 310],
    "thrombin": [57, 102, 195],
    "p38-alpha": [30, 53, 71, 109, 168],
    "erbb2": [726, 753, 845],
    "hmgr": [559, 565, 626, 653, 691, 720, 767, 865, 866, 870],
    "igf1r": [1005, 1033, 1135],
    "pnp": [33, 64, 84, 88, 116, 201, 219, 220, 243, 257],
    "prkcq": [386, 409, 504],
    "parp-1": [201, 210, 217, 243, 327],
    "mdm2": [38, 41, 42, 45, 46, 51, 56, 57, 77, 80, 83, 84],
    "bcl2": [112, 111, 146, 108, 143, 153, 136],
    "er-beta": [305, 346, 475],
    "gr": [570, 611, 564, 642, 739],
    "alr2": [20, 43, 48, 77, 79, 110, 111, 122, 219, 298],
    "vegfr1": [861, 1022, 1040, 1041],
}


def _from_interactions_csv(target: str, resnums: set) -> dict:
    path = os.path.join(BASE, target, "gnina_screen_out", "interactions.csv")
    found = {}
    if not os.path.isfile(path):
        return found
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            try:
                rn = int(row["protein_resnum"])
            except (KeyError, ValueError):
                continue
            if rn in resnums and rn not in found:
                found[rn] = (row["protein_chain"], row["protein_resname"])
    return found


def _from_complex_pdb(target: str, resnums: set) -> dict:
    cdir = os.path.join(BASE, target, "gnina_screen_out", "complexes")
    found = {}
    if not os.path.isdir(cdir):
        return found
    files = sorted(os.listdir(cdir))
    if not files:
        return found
    path = os.path.join(cdir, files[0])
    with open(path) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            chain = line[21]
            try:
                rn = int(line[22:26])
            except ValueError:
                continue
            if rn in resnums and rn not in found:
                found[rn] = (chain, line[17:20].strip())
    return found


def build_curated_site(target: str) -> dict:
    resnums = set(RESIDUE_NUMS[target])
    resolved = _from_interactions_csv(target, resnums)
    missing = resnums - set(resolved)
    if missing:
        resolved.update(_from_complex_pdb(target, missing))
    still_missing = sorted(resnums - set(resolved))
    residue_keys = sorted(
        f"{chain}:{resname}{rn}" for rn, (chain, resname) in resolved.items()
    )
    return {
        "target": target,
        "n_curated": len(resnums),
        "n_resolved": len(resolved),
        "residue_keys": residue_keys,
        "unresolved_resnums": still_missing,
    }


if __name__ == "__main__":
    out = {}
    for target in RESIDUE_NUMS:
        result = build_curated_site(target)
        out[target] = result
        flag = " *** UNRESOLVED ***" if result["unresolved_resnums"] else ""
        print(f"{target:<12}{result['n_resolved']:>3}/{result['n_curated']:<3}{flag}")
        if result["unresolved_resnums"]:
            print(f"    unresolved resnums: {result['unresolved_resnums']}")

    out_path = os.path.join(os.path.dirname(__file__), "curated_sites_resolved.json")
    with open(out_path, "w") as fh:
        json.dump(out, fh, indent=2)
    print(f"\nWritten: {out_path}")
