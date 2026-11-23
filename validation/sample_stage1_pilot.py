"""
sample_stage1_pilot.py

Deterministic sampling script for Validation F (DD-213) Stage 1 Pilot (n=20).

The procedure is deterministically reproducible from the frozen canonical manifest
(validation_f_combined_manifest.yaml, excluding prior corpus member 1OYT), fixed
seed 20260905, and pinned NumPy/PCG64 implementation:
1. Canonical population sort by (pdb_id, ccd_id).
2. Initialize numpy.random.default_rng(20260905).
3. Repeated rng.choice(N, size=20, replace=False).
4. Accept the first sample satisfying all five pre-registered stratum quotas:
   - >= 3 charged ligands (net formal charge != 0)
   - >= 3 multi-stereocentre ligands (>= 2 centres)
   - >= 3 symmetric ligands (automorphism count > 1, Challenge A6)
   - >= 3 metal-proximal complexes (<= 3.5 A to receptor/site metal)
   - >= 2 macrocyclic ligands (>= 12-membered ring)

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import os
import argparse
from importlib.metadata import version as get_version
import json
import logging
from pathlib import Path
import subprocess
import sys
import time
import zipfile
import yaml

import numpy as np
import rdkit
from rdkit import Chem

from dock2md.constants import METALS
from dock2md.symmetry_rmsd import automorphism_count

# Data layout root; override off this machine (issue #119).
DATA_ROOT = Path(os.environ.get("DOCK2MD_DATA_ROOT", "/mnt/d/Research_works/Dock2MD"))

logger = logging.getLogger(__name__)

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_MANIFEST = REPO_ROOT / "validation" / "data" / "manifests" / "validation_f_combined_manifest.yaml"
DEFAULT_ZIP_PATH = DATA_ROOT / "benchmark_data/validation_f/datasets/posebusters_paper_data.zip"
DEFAULT_OUTPUT = REPO_ROOT / "validation" / "data" / "manifests" / "validation_f_stage1_pilot.yaml"
PRNG_SEED = 20260905
PILOT_SIZE = 20

# Cofactors known to contain transition/coordination metals
COFACTOR_METALS = {
    "HEM": "FE",
    "HEC": "FE",
    "CLA": "MG",
    "B12": "CO",
    "FES": "FE",
    "F3S": "FE",
    "SF4": "FE",
}


def get_git_commit() -> str:
    try:
        res = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            check=True,
        )
        return res.stdout.strip()
    except Exception:
        return "unknown"


def parse_metal_coords_from_pdb_lines(lines: list[str]) -> list[tuple[str, str, list[float]]]:
    """Extract metal atom coordinates from PDB HETATM lines.

    Returns list of tuples: (resname, element, [x, y, z])
    """
    metal_coords = []
    for line in lines:
        if not line.startswith("HETATM"):
            continue
        resname = line[17:20].strip().upper()
        atomname = line[12:16].strip().upper()
        elem = line[76:78].strip().upper() if len(line) >= 78 else ""

        is_metal = False
        metal_elem = ""
        if resname in METALS:
            is_metal = True
            metal_elem = elem or resname
        elif elem in METALS:
            is_metal = True
            metal_elem = elem
        elif resname in COFACTOR_METALS and atomname.startswith(COFACTOR_METALS[resname]):
            is_metal = True
            metal_elem = COFACTOR_METALS[resname]

        if is_metal:
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            metal_coords.append((resname, metal_elem, [x, y, z]))
    return metal_coords


def annotate_candidate(
    pdb_id: str,
    ccd_id: str,
    dataset: str,
    lig_content: str,
    prot_content: str,
) -> dict:
    """Perceive chemistry and structure strata for a single complex."""
    mol = Chem.MolFromMolBlock(lig_content, removeHs=False)
    if mol is None:
        raise ValueError(f"Failed to parse ligand SDF for {pdb_id}_{ccd_id}")

    Chem.AssignStereochemistryFrom3D(mol)

    # 1. Formal charge
    fc = Chem.GetFormalCharge(mol)
    is_charged = (fc != 0)

    # 2. Multi-stereocentre
    chiral_centers = Chem.FindMolChiralCenters(mol, includeUnassigned=False)
    n_stereo = len(chiral_centers)
    is_multi_stereo = (n_stereo >= 2)

    # 3. Symmetry / automorphisms
    n_automorphisms = automorphism_count(mol)
    is_symmetric = (n_automorphisms > 1)

    # 4. Macrocycle (ring size >= 12, using AtomRings() for safety against SSSR non-uniqueness)
    rings = mol.GetRingInfo().AtomRings()
    max_ring = max([len(r) for r in rings]) if rings else 0
    is_macrocycle = (max_ring >= 12)

    # 5. Metal proximity (<= 3.5 A)
    prot_lines = prot_content.splitlines()
    metal_coords = parse_metal_coords_from_pdb_lines(prot_lines)

    min_metal_dist = None
    metal_elem = None
    metal_res = None
    if metal_coords:
        conf = mol.GetConformer()
        lig_coords = np.array([
            list(conf.GetAtomPosition(i))
            for i in range(mol.GetNumAtoms())
            if mol.GetAtomWithIdx(i).GetAtomicNum() > 1
        ])
        m_coords = np.array([m[2] for m in metal_coords])
        dists = np.linalg.norm(lig_coords[:, None, :] - m_coords[None, :, :], axis=-1)
        min_metal_dist = float(np.min(dists))
        min_idx = int(np.argmin(np.min(dists, axis=0)))
        metal_res = metal_coords[min_idx][0]
        metal_elem = metal_coords[min_idx][1]

    is_metal_proximal = (min_metal_dist is not None and min_metal_dist <= 3.5)

    return {
        "pdb_id": pdb_id,
        "ccd_id": ccd_id,
        "dataset": dataset,
        "strata": {
            "charged": bool(is_charged),
            "multi_stereo": bool(is_multi_stereo),
            "symmetric": bool(is_symmetric),
            "macrocycle": bool(is_macrocycle),
            "metal_proximal": bool(is_metal_proximal),
        },
        "properties": {
            "formal_charge": int(fc),
            "stereocentre_count": int(n_stereo),
            "automorphism_count": int(n_automorphisms),
            "max_ring_size": int(max_ring),
            "min_metal_dist_a": round(min_metal_dist, 3) if min_metal_dist is not None else None,
            "metal_element": metal_elem,
            "metal_resname": metal_res,
        },
    }


def sample_stage1_pilot(
    manifest_path: Path = DEFAULT_MANIFEST,
    zip_path: Path = DEFAULT_ZIP_PATH,
    output_path: Path = DEFAULT_OUTPUT,
    seed: int = PRNG_SEED,
    pilot_size: int = PILOT_SIZE,
) -> dict:
    with open(manifest_path) as f:
        manifest_data = yaml.safe_load(f)

    all_entries = manifest_data.get("astex_entries", []) + manifest_data.get("posebusters_entries", [])

    # Filter out prior corpus members
    candidates = [e for e in all_entries if not e.get("prior_corpus_member", False)]
    # Deterministic canonical sort by (pdb_id, ccd_id)
    candidates = sorted(candidates, key=lambda x: (x["pdb_id"], x["ccd_id"]))

    logger.info(f"Loaded {len(candidates)} independent candidates from {manifest_path}")

    annotated = []
    with zipfile.ZipFile(zip_path) as z:
        namelist = set(z.namelist())
        for e in candidates:
            pdb = e["pdb_id"]
            ccd = e["ccd_id"]
            p1 = f"astex_diverse_set/{pdb}_{ccd}/{pdb}_{ccd}"
            p2 = f"posebusters_benchmark_set/{pdb}_{ccd}/{pdb}_{ccd}"
            if f"{p1}_ligand.sdf" in namelist:
                lig_path = f"{p1}_ligand.sdf"
                prot_path = f"{p1}_protein.pdb"
                dataset = "astex"
            elif f"{p2}_ligand.sdf" in namelist:
                lig_path = f"{p2}_ligand.sdf"
                prot_path = f"{p2}_protein.pdb"
                dataset = "posebusters"
            else:
                raise FileNotFoundError(f"Missing {pdb}_{ccd} in {zip_path}")

            lig_content = z.read(lig_path).decode("utf-8")
            prot_content = z.read(prot_path).decode("utf-8", errors="ignore")
            rec = annotate_candidate(pdb, ccd, dataset, lig_content, prot_content)
            annotated.append(rec)

    # Seeded uniform rejection sampling with numpy default_rng (PCG64)
    rng = np.random.default_rng(seed)
    trials = 0
    selected_indices = None
    t0 = time.time()
    n_total = len(annotated)

    while trials < 500000:
        trials += 1
        idx = rng.choice(n_total, size=pilot_size, replace=False)
        sample = [annotated[i] for i in idx]

        c_charged = sum(1 for x in sample if x["strata"]["charged"])
        c_stereo = sum(1 for x in sample if x["strata"]["multi_stereo"])
        c_sym = sum(1 for x in sample if x["strata"]["symmetric"])
        c_macro = sum(1 for x in sample if x["strata"]["macrocycle"])
        c_metal = sum(1 for x in sample if x["strata"]["metal_proximal"])

        if c_charged >= 3 and c_stereo >= 3 and c_sym >= 3 and c_macro >= 2 and c_metal >= 3:
            selected_indices = idx
            break

    elapsed = time.time() - t0
    if selected_indices is None:
        raise RuntimeError(f"Rejection sampling failed to converge in {trials} trials")

    selected_entries = [annotated[i] for i in selected_indices]

    summary = {
        "sample_size": pilot_size,
        "charged_count": sum(1 for x in selected_entries if x["strata"]["charged"]),
        "multi_stereo_count": sum(1 for x in selected_entries if x["strata"]["multi_stereo"]),
        "symmetric_count": sum(1 for x in selected_entries if x["strata"]["symmetric"]),
        "macrocycle_count": sum(1 for x in selected_entries if x["strata"]["macrocycle"]),
        "metal_proximal_count": sum(1 for x in selected_entries if x["strata"]["metal_proximal"]),
        "astex_count": sum(1 for x in selected_entries if x["dataset"] == "astex"),
        "posebusters_count": sum(1 for x in selected_entries if x["dataset"] == "posebusters"),
    }

    manifest_output = {
        "benchmark": "Validation F (DD-213) Stage 1 Pilot Manifest",
        "generated_date": time.strftime("%Y-%m-%d"),
        "prng_seed": seed,
        "rng_algorithm": "numpy.random.default_rng (PCG64)",
        "rejection_sampling_trials": trials,
        "elapsed_seconds": round(elapsed, 4),
        "source_candidate_count": n_total,
        "environment": {
            "python_version": sys.version.split()[0],
            "numpy_version": np.__version__,
            "rdkit_version": rdkit.__version__,
            "dock2md_commit": get_git_commit(),
        },
        "sampling_procedure": {
            "step_1": "Canonical population sort by (pdb_id, ccd_id)",
            "step_2": "Initialize numpy.random.default_rng(20260905)",
            "step_3": "Repeated rng.choice(N, size=20, replace=False)",
            "step_4": "Accept first sample satisfying all five preregistered quotas simultaneously",
        },
        "stratum_quotas": {
            "charged": ">= 3",
            "multi_stereo": ">= 3",
            "symmetric": ">= 3",
            "metal_proximal": ">= 3",
            "macrocyclic": ">= 2",
        },
        "stratum_achieved": summary,
        "entries": selected_entries,
    }

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w") as f:
        yaml.dump(manifest_output, f, sort_keys=False, default_flow_style=False)

    logger.info(f"Wrote {pilot_size}-entry pilot manifest to {output_path} after {trials} trials.")
    return manifest_output


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
    sample_stage1_pilot()
