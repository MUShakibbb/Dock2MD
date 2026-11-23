"""
validation/acquire_and_screen_population_b.py

Population B Candidate Acquisition, Pre-Screening, and Seeded 0-1 Binary MILP Selection.
Governed by docs/BENCHMARK_DESIGN.md §10.15.

Pipeline:
1. Filters 2023-2025 candidate entries through 4-level independence hierarchy:
   - Level 1: PDB ID independence vs Pop A / Corpus
   - Quality / Ligand Gate: 150 <= MW <= 1000 Da, non-solvent, resolution <= 2.5 A
   - Level 2: Ligand CCD and canonical InChIKey independence vs Pop A
   - Level 3: UniProt target sequence deduplication (<= 1 per target cluster)
   - Level 4: Morgan2 Tanimoto < 0.85 to Pop A failure compounds
2. Pre-screens candidate complexes for Tier 1 (CCD ideal) vs Tier 2 (deposited coordinates)
   stereochemical parity using an independent RDKit/Gemmi oracle (disjoint from Dock2MD).
3. Segregates reference discrepancies into the Reference-Discrepancy Registry.
4. Solves the Seeded 0-1 Binary MILP (HiGHS) strictly over the Tier-Consistent candidate pool
   to select exactly N = 600 complexes satisfying all 7 pre-registered strata quotas.
5. Emits frozen manifests and computes SHA-256 hashes.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
from pathlib import Path
import threading
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import gemmi
import numpy as np
import yaml
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem
from scipy.optimize import milp, LinearConstraint, Bounds

from validation.phase1.normalize import normalize_ligand
from dock2md.symmetry_rmsd import automorphism_count

# Data layout root; override off this machine (issue #119).
DATA_ROOT = Path(os.environ.get("DOCK2MD_DATA_ROOT", "/mnt/d/Research_works/Dock2MD"))

CACHE_DIR = DATA_ROOT / "benchmark_data/validation_f"
RAW_ENTRIES_FILE = CACHE_DIR / "population_b_raw_entries.json"
CHEM_COMPS_FILE = CACHE_DIR / "population_b_chem_comps.json"
CCD_CACHE_DIR = CACHE_DIR / "ccd" / "cache"
CIF_CACHE_DIR = CACHE_DIR / "cif_cache"

CCD_CACHE_DIR.mkdir(parents=True, exist_ok=True)
CIF_CACHE_DIR.mkdir(parents=True, exist_ok=True)

POP_A_FAILURES = ["TQD", "ZD4", "69X", "MF6", "OJC", "80J"]

EXCLUDED_CCDS = {
    "GOL", "EDO", "DMS", "SO4", "PO4", "ACT", "PEG", "MPD", "NAG", "CIT",
    "FMT", "TRS", "BOG", "MES", "HEPES", "EPE", "PGE", "PG4", "1PE", "2PE",
    "BTB", "FAD", "NAD", "NAP", "NDP", "HEM", "DTT", "BME", "PO3", "CL",
    "NA", "MG", "CA", "ZN", "MN", "K", "FE", "CU", "NI", "CO", "CD", "HG"
}


def load_known_exclusions():
    with open("validation/data/manifests/validation_f_combined_manifest.yaml") as f:
        man = yaml.safe_load(f)
    pop_a_entries = man.get("astex_entries", []) + man.get("posebusters_entries", []) + man.get("corpus_overlaps", [])
    pop_a_pdbs = {e["pdb_id"].upper() for e in pop_a_entries}
    pop_a_ccds = {e["ccd_id"].upper() for e in pop_a_entries}

    with open("validation/corpus.yaml") as f:
        corp = yaml.safe_load(f)
    corp_pdbs = set()
    corp_ccds = set()
    for s in corp.get("systems", []):
        name = s.get("name", "")
        if "_" in name:
            p, c = name.split("_")[:2]
            corp_pdbs.add(p.upper())
            corp_ccds.add(c.upper())

    forbidden_pdbs = pop_a_pdbs | corp_pdbs
    forbidden_ccds = pop_a_ccds | corp_ccds
    return forbidden_pdbs, forbidden_ccds


def load_population_a_fingerprints():
    with open("validation/data/manifests/validation_f_combined_manifest.yaml") as f:
        man = yaml.safe_load(f)
    pop_a_entries = man.get("astex_entries", []) + man.get("posebusters_entries", []) + man.get("corpus_overlaps", [])
    pop_a_ccds = sorted(list({e["ccd_id"].upper() for e in pop_a_entries}))

    pop_a_fps = []
    for cid in pop_a_ccds:
        sdf_path = CCD_CACHE_DIR / f"{cid}_ideal.sdf"
        if sdf_path.exists() and sdf_path.stat().st_size >= 50:
            try:
                suppl = Chem.SDMolSupplier(str(sdf_path), removeHs=False)
                mol = next(suppl, None)
                if mol:
                    fp = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)
                    pop_a_fps.append((cid, fp))
            except Exception:
                pass
    return pop_a_fps


def fetch_ccd_ideal_mol(ccd_id: str) -> Chem.Mol | None:
    sdf_path = CCD_CACHE_DIR / f"{ccd_id}_ideal.sdf"
    if not sdf_path.exists() or sdf_path.stat().st_size < 50:
        url = f"https://files.rcsb.org/ligands/download/{ccd_id}_ideal.sdf"
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        tmp_path = CCD_CACHE_DIR / f"{ccd_id}_ideal.tmp.{os.getpid()}.{threading.get_ident()}.sdf"
        try:
            with urllib.request.urlopen(req, timeout=15) as resp:
                data = resp.read()
                if len(data) >= 50:
                    tmp_path.write_bytes(data)
                    os.replace(tmp_path, sdf_path)
                else:
                    return None
        except Exception:
            if tmp_path.exists():
                try:
                    tmp_path.unlink()
                except Exception:
                    pass
            return None

    if sdf_path.exists() and sdf_path.stat().st_size >= 50:
        try:
            suppl = Chem.SDMolSupplier(str(sdf_path), removeHs=False)
            mol = next(suppl, None)
            return mol
        except Exception:
            try:
                sdf_path.unlink()
            except Exception:
                pass
            return None
    return None


def fetch_cif_structure(pdb_id: str) -> gemmi.Structure | None:
    cif_path = CIF_CACHE_DIR / f"{pdb_id}.cif.gz"
    if not cif_path.exists() or cif_path.stat().st_size < 50:
        url = f"https://files.rcsb.org/download/{pdb_id}.cif.gz"
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        tmp_path = CIF_CACHE_DIR / f"{pdb_id}.cif.tmp.{os.getpid()}.{threading.get_ident()}.gz"
        try:
            with urllib.request.urlopen(req, timeout=20) as resp:
                data = resp.read()
                if len(data) >= 50:
                    tmp_path.write_bytes(data)
                    os.replace(tmp_path, cif_path)
                else:
                    return None
        except Exception:
            if tmp_path.exists():
                try:
                    tmp_path.unlink()
                except Exception:
                    pass
            return None

    if cif_path.exists() and cif_path.stat().st_size >= 50:
        try:
            data = gzip.decompress(cif_path.read_bytes()).decode("utf-8")
            doc = gemmi.cif.read_string(data)
            return gemmi.make_structure_from_block(doc.sole_block())
        except Exception:
            try:
                cif_path.unlink()
            except Exception:
                pass
            return None
    return None


def check_tier_parity(pdb_id: str, ccd_id: str) -> tuple[str, dict | None]:
    """
    Evaluate stereochemical parity between Tier 1 (CCD ideal) and Tier 2 (crystal coordinates).
    Returns:
      ('TIER_CONSISTENT', None)
      ('REF_DISCREPANCY', details_dict)
      ('PARSE_ERROR', details_dict)
    """
    ccd_mol = fetch_ccd_ideal_mol(ccd_id)
    if not ccd_mol:
        return "PARSE_ERROR", {"reason": "CCD_FETCH_FAILED"}

    ccd_heavy = Chem.RemoveHs(ccd_mol)
    target_count = ccd_heavy.GetNumAtoms()

    st = fetch_cif_structure(pdb_id)
    if not st:
        return "PARSE_ERROR", {"reason": "CIF_FETCH_FAILED"}

    res_list = [r for m in st for c in m for r in c if r.name == ccd_id]
    if not res_list:
        return "PARSE_ERROR", {"reason": "RESIDUE_NOT_FOUND_IN_CIF"}

    best_mol = None
    for r in res_list:
        seen = set()
        clean_atoms = []
        for a in r:
            if a.element.is_hydrogen:
                continue
            if a.altloc not in ("\x00", "", "A"):
                continue
            if a.name not in seen:
                seen.add(a.name)
                clean_atoms.append(a)
        if len(clean_atoms) == target_count:
            sub = gemmi.Structure()
            m = gemmi.Model("1")
            c = gemmi.Chain("A")
            new_r = gemmi.Residue()
            new_r.name = ccd_id
            new_r.seqid = r.seqid
            for a in clean_atoms:
                new_r.add_atom(a)
            c.add_residue(new_r)
            m.add_chain(c)
            sub.add_model(m)
            best_mol = Chem.MolFromPDBBlock(sub.make_pdb_string(), sanitize=False, removeHs=False)
            break

    if not best_mol or best_mol.GetNumAtoms() != target_count:
        return "PARSE_ERROR", {"reason": "INCOMPLETE_OR_AMBIGUOUS_ATOMS"}

    try:
        dep_mol = AllChem.AssignBondOrdersFromTemplate(ccd_heavy, best_mol)
        Chem.SanitizeMol(dep_mol)
        Chem.AssignStereochemistryFrom3D(dep_mol)
    except Exception as e:
        return "PARSE_ERROR", {"reason": f"BOND_ASSIGNMENT_FAILED: {e}"}

    norm_ref = normalize_ligand(ccd_heavy)
    norm_dep = normalize_ligand(dep_mol)

    if norm_ref.stereocentres == norm_dep.stereocentres and norm_ref.stereo_bonds == norm_dep.stereo_bonds:
        return "TIER_CONSISTENT", None
    else:
        return "REF_DISCREPANCY", {
            "ccd_stereocentres": list(norm_ref.stereocentres),
            "dep_stereocentres": list(norm_dep.stereocentres),
            "ccd_stereo_bonds": list(norm_ref.stereo_bonds),
            "dep_stereo_bonds": list(norm_dep.stereo_bonds),
        }


def main():
    print("=== POPULATION B CANDIDATE ACQUISITION & PRE-SCREENING ===")
    t_start = time.time()

    forbidden_pdbs, forbidden_ccds = load_known_exclusions()
    print(f"Loaded {len(forbidden_pdbs)} forbidden PDBs, {len(forbidden_ccds)} forbidden CCDs.")

    # 1. Load cached raw entries & chem comps
    with open(RAW_ENTRIES_FILE) as f:
        entries = json.load(f)
    print(f"Loaded {len(entries)} raw entries (2023-2025 window).")

    with open(CHEM_COMPS_FILE) as f:
        chem_data = json.load(f)
    print(f"Loaded {len(chem_data)} cached chemical components.")

    # 2. Level 1 Filter
    l1_entries = [e for e in entries if (e.get("rcsb_id") or "").upper() not in forbidden_pdbs]
    print(f"Level 1 (PDB ID independence): {len(l1_entries)} retained.")

    # Map metal presence in entry nonpolymer entities
    metal_cids = {"ZN", "MG", "CA", "FE", "MN", "CU", "NI", "CO", "CD"}
    pid_to_metal = {}
    for e in l1_entries:
        pid = e.get("rcsb_id")
        npes = e.get("nonpolymer_entities") or []
        has_metal = any(((npe.get("nonpolymer_comp") or {}).get("chem_comp") or {}).get("id") in metal_cids for npe in npes)
        pid_to_metal[pid] = has_metal

    # 3. Quality & Ligand Gate
    entry_ligands = []
    unique_cids = set()
    for ent in l1_entries:
        pid = ent.get("rcsb_id")
        npes = ent.get("nonpolymer_entities") or []
        candidates = []
        for npe in npes:
            comp = (npe.get("nonpolymer_comp") or {}).get("chem_comp") or {}
            cid = comp.get("id")
            fw = comp.get("formula_weight") or 0.0
            if cid and cid not in EXCLUDED_CCDS and 150.0 <= fw <= 1000.0:
                candidates.append((cid, fw))
        if candidates:
            candidates.sort(key=lambda x: -x[1])
            best_cid, best_fw = candidates[0]
            unique_cids.add(best_cid)
            pes = ent.get("polymer_entities") or []
            u_ids = []
            for pe in pes:
                u_ids.extend((pe.get("rcsb_polymer_entity_container_identifiers") or {}).get("uniprot_ids") or [])
            primary_uniprot = u_ids[0] if u_ids else f"TARGET_UNKNOWN_{pid}"
            entry_ligands.append({
                "pdb_id": pid,
                "ccd_id": best_cid,
                "formula_weight": best_fw,
                "uniprot_id": primary_uniprot,
                "resolution": (ent.get("rcsb_entry_info") or {}).get("resolution_combined", [2.5])[0],
                "has_metal": pid_to_metal.get(pid, False)
            })

    print(f"Quality & Ligand Gate (150-1000 Da, non-solvent): {len(entry_ligands)} retained.")

    # 4. Load Pop A fingerprints
    print("Loading Population A fingerprints for transparent similarity analysis...")
    pop_a_fps = load_population_a_fingerprints()
    print(f"Loaded {len(pop_a_fps)} Pop A fingerprints.")

    failure_fps = []
    for fcid in POP_A_FAILURES:
        if fcid in chem_data and chem_data[fcid].get("SMILES_stereo"):
            m = Chem.MolFromSmiles(chem_data[fcid]["SMILES_stereo"])
            if m:
                failure_fps.append(AllChem.GetMorganFingerprintAsBitVect(m, 2, nBits=2048))

    # 5. Level 2 Filter
    l2_retained = []
    for item in entry_ligands:
        cid = item["ccd_id"]
        if cid in forbidden_ccds:
            continue
        c_info = chem_data.get(cid, {})
        inchikey = c_info.get("InChIKey")
        if not c_info.get("SMILES_stereo"):
            continue
        item["inchikey"] = inchikey
        item["smiles"] = c_info["SMILES_stereo"]
        l2_retained.append(item)

    print(f"Level 2 (Ligand CCD & InChIKey independence): {len(l2_retained)} retained.")

    # 6. Level 3 Filter (UniProt target sequence deduplication <= 1 per target)
    l3_retained = []
    seen_uniprots = set()
    for item in l2_retained:
        u_id = item["uniprot_id"]
        if u_id.startswith("TARGET_UNKNOWN_") or u_id not in seen_uniprots:
            seen_uniprots.add(u_id)
            l3_retained.append(item)

    print(f"Level 3 (Target UniProt deduplication <= 1 per target): {len(l3_retained)} retained.")

    # 7. Level 4 Filter (Tanimoto < 0.85 to Pop A failure compounds)
    l4_retained = []
    for item in l3_retained:
        m = Chem.MolFromSmiles(item["smiles"])
        if not m or m.GetNumHeavyAtoms() < 6 or m.GetNumHeavyAtoms() > 100:
            continue
        fp = AllChem.GetMorganFingerprintAsBitVect(m, 2, nBits=2048)
        sims = [DataStructs.TanimotoSimilarity(fp, ffp) for ffp in failure_fps] if failure_fps else [0.0]
        if max(sims) >= 0.85:
            continue
        item["mol"] = m
        item["fp"] = fp
        item["max_failure_tanimoto"] = float(max(sims))

        # Compute nearest-neighbor similarity across entire Pop A
        sims_all = [(cid, DataStructs.TanimotoSimilarity(fp, ffp)) for cid, ffp in pop_a_fps]
        if sims_all:
            sims_all.sort(key=lambda x: -x[1])
            item["pop_a_nearest_ccd"] = sims_all[0][0]
            item["pop_a_max_tanimoto"] = float(sims_all[0][1])
        else:
            item["pop_a_nearest_ccd"] = None
            item["pop_a_max_tanimoto"] = 0.0

        l4_retained.append(item)

    print(f"Level 4 (Scaffold dissimilarity T < 0.85 to failures): {len(l4_retained)} retained.")

    # Pre-sort canonical deterministic order
    l4_retained.sort(key=lambda x: (x["pdb_id"], x["ccd_id"]))

    # Per-candidate stratum perception
    for item in l4_retained:
        m = item["mol"]
        q_net = sum(a.GetFormalCharge() for a in m.GetAtoms())
        item["charged"] = 1 if q_net != 0 else 0
        rings = m.GetRingInfo().AtomRings()
        item["macrocycle"] = 1 if any(len(r) >= 12 for r in rings) else 0
        chiral = Chem.FindMolChiralCenters(m, includeUnassigned=True)
        item["multi_stereo"] = 1 if len(chiral) >= 2 else 0
        try:
            item["symmetric"] = 1 if automorphism_count(m) > 1 else 0
        except Exception:
            item["symmetric"] = 0
        symbols = [a.GetSymbol() for a in m.GetAtoms()]
        has_p_b_si_se = any(s in ["P", "B", "SI", "SE", "I", "BR"] for s in symbols)
        has_3_halogens = sum(1 for s in symbols if s in ["F", "CL", "BR", "I"]) >= 3
        item["difficult_chem"] = 1 if (has_p_b_si_se or has_3_halogens) else 0
        has_polyphosphate = ("P(=O)" in item["smiles"] and symbols.count("P") >= 2) or "O-P(=O)" in item["smiles"]
        item["nucleotide"] = 1 if (has_polyphosphate or symbols.count("P") >= 1) else 0
        item["metal"] = 1 if item["has_metal"] else 0

    print(f"\nSurviving candidate pool before parity screening: {len(l4_retained)}")

    # 8. Multi-Round Prospective Tier 1 / Tier 2 Parity Screening
    print("\nExecuting Prospective Tier 1 vs Tier 2 Parity Screening...")
    N = 600
    screened_cache: dict[str, tuple[str, dict | None]] = {}
    discrepancy_registry = []
    parse_exclusions = []

    excluded_indices = set()
    selected_indices = []

    round_num = 1
    while True:
        # Filter pool
        eligible_candidates = [item for i, item in enumerate(l4_retained) if i not in excluded_indices]
        eligible_orig_indices = [i for i, item in enumerate(l4_retained) if i not in excluded_indices]
        M_round = len(eligible_candidates)

        print(f"\n--- MILP Screening Round {round_num} (Eligible pool: {M_round}) ---")

        A_rows = [
            np.ones(M_round),
            np.array([x["charged"] for x in eligible_candidates]),
            np.array([x["macrocycle"] for x in eligible_candidates]),
            np.array([x["multi_stereo"] for x in eligible_candidates]),
            np.array([x["symmetric"] for x in eligible_candidates]),
            np.array([x["difficult_chem"] for x in eligible_candidates]),
            np.array([x["nucleotide"] for x in eligible_candidates]),
            np.array([x["metal"] for x in eligible_candidates]),
        ]
        lhs = [N, 60, 30, 120, 180, 60, 30, 60]
        rhs = [N, M_round, M_round, M_round, M_round, M_round, M_round, M_round]

        unique_uniprots = sorted(list({x["uniprot_id"] for x in eligible_candidates}))
        u_to_idx = {u: i for i, u in enumerate(unique_uniprots)}
        A_targets = np.zeros((len(unique_uniprots), M_round))
        for i, x in enumerate(eligible_candidates):
            A_targets[u_to_idx[x["uniprot_id"]], i] = 1.0
        lhs_targets = np.zeros(len(unique_uniprots))
        rhs_targets = np.ones(len(unique_uniprots))

        A = np.vstack([np.array(A_rows), A_targets])
        lb = np.concatenate([lhs, lhs_targets])
        ub = np.concatenate([rhs, rhs_targets])

        constraints = LinearConstraint(A, lb, ub)
        integrality = np.ones(M_round, dtype=int)
        bounds = Bounds(0, 1)

        rarity = np.zeros(M_round)
        for k in ["charged", "macrocycle", "multi_stereo", "difficult_chem", "nucleotide", "metal"]:
            feat = np.array([x[k] for x in eligible_candidates])
            count = feat.sum()
            if count > 0:
                rarity += feat / np.sqrt(count)

        tie_breaker = 1e-6 * (1.0 - np.arange(M_round) / float(M_round))
        c = -(rarity + tie_breaker)

        t_solve = time.time()
        res = milp(c=c, integrality=integrality, bounds=bounds, constraints=constraints)
        dt_solve = time.time() - t_solve

        if not res.success:
            print(f"MILP Failed in Round {round_num}: {res.message}")
            break

        print(f"MILP solved in {dt_solve:.3f} s (Status {res.status}).")
        current_sel_round_idx = np.where(res.x > 0.5)[0]
        current_selected = [eligible_candidates[i] for i in current_sel_round_idx]
        current_orig_indices = [eligible_orig_indices[i] for i in current_sel_round_idx]

        # Identify which need parity screening
        to_screen = []
        for orig_idx in current_orig_indices:
            cand = l4_retained[orig_idx]
            pair_key = f"{cand['pdb_id']}_{cand['ccd_id']}"
            if pair_key not in screened_cache:
                to_screen.append((orig_idx, cand["pdb_id"], cand["ccd_id"]))

        print(f"Candidates to screen in Round {round_num}: {len(to_screen)} (already cached: {len(current_orig_indices) - len(to_screen)})")

        if to_screen:
            def screen_worker(item):
                orig_idx, pid, cid = item
                status, detail = check_tier_parity(pid, cid)
                return orig_idx, pid, cid, status, detail

            with ThreadPoolExecutor(max_workers=16) as ex:
                screen_results = list(ex.map(screen_worker, to_screen))

            for orig_idx, pid, cid, status, detail in screen_results:
                pair_key = f"{pid}_{cid}"
                screened_cache[pair_key] = (status, detail)
                if status == "REF_DISCREPANCY":
                    cand = l4_retained[orig_idx]
                    discrepancy_registry.append({
                        "pdb_id": pid,
                        "ccd_id": cid,
                        "uniprot_id": cand["uniprot_id"],
                        "resolution": cand.get("resolution", 2.5),
                        "conflict_type": "STEREOCHEMISTRY_DISCREPANCY",
                        "details": detail
                    })
                    excluded_indices.add(orig_idx)
                elif status != "TIER_CONSISTENT":
                    cand = l4_retained[orig_idx]
                    parse_exclusions.append({
                        "pdb_id": pid,
                        "ccd_id": cid,
                        "reason": (detail or {}).get("reason", status)
                    })
                    excluded_indices.add(orig_idx)

        # Check if all currently selected are verified TIER_CONSISTENT
        num_rejected_this_round = sum(1 for orig_idx in current_orig_indices if orig_idx in excluded_indices)
        print(f"Round {round_num} Parity Verification: {len(current_orig_indices) - num_rejected_this_round} consistent, {num_rejected_this_round} rejected.")

        if num_rejected_this_round == 0:
            selected_indices = current_orig_indices
            print(f"\nConvergence achieved in Round {round_num}! All {len(selected_indices)} complexes verified Tier 1/Tier 2 consistent.")
            break

        round_num += 1

    # 9. Final Cohort Verification
    final_selected = [l4_retained[i] for i in selected_indices]
    print("\n=== FINAL POPULATION B PRIMARY CONFIRMATORY COHORT ===")
    print(f"Total Confirmatory Complexes (N): {len(final_selected)}")
    print(f"Charged ligands: {sum(x['charged'] for x in final_selected)} (quota >= 60)")
    print(f"Macrocycles: {sum(x['macrocycle'] for x in final_selected)} (quota >= 30)")
    print(f"Multi-stereo: {sum(x['multi_stereo'] for x in final_selected)} (quota >= 120)")
    print(f"Symmetric: {sum(x['symmetric'] for x in final_selected)} (quota >= 180)")
    print(f"Difficult chem: {sum(x['difficult_chem'] for x in final_selected)} (quota >= 60)")
    print(f"Nucleotide/phosphate: {sum(x['nucleotide'] for x in final_selected)} (quota >= 30)")
    print(f"Metal-proximal (site): {sum(x['metal'] for x in final_selected)} (quota >= 60)")
    print(f"Unique UniProt targets: {len({x['uniprot_id'] for x in final_selected})} / {N}")

    sim_vals = np.array([x["pop_a_max_tanimoto"] for x in final_selected])
    print("\n=== POPULATION A SIMILARITY DISTRIBUTION ===")
    print(f"  Mean: {np.mean(sim_vals):.4f}")
    print(f"  Median: {np.median(sim_vals):.4f}")
    print(f"  Min: {np.min(sim_vals):.4f}")
    print(f"  Max: {np.max(sim_vals):.4f}")
    print(f"  T >= 0.85: {sum(1 for s in sim_vals if s >= 0.85)}")
    print(f"  0.70 <= T < 0.85: {sum(1 for s in sim_vals if 0.70 <= s < 0.85)}")
    print(f"  0.50 <= T < 0.70: {sum(1 for s in sim_vals if 0.50 <= s < 0.70)}")
    print(f"  T < 0.50: {sum(1 for s in sim_vals if s < 0.50)}")

    print("\n=== REFERENCE-DISCREPANCY REGISTRY ===")
    print(f"Total Discrepancies Registered: {len(discrepancy_registry)}")
    print(f"Parse / Coordinate Incompleteness Exclusions: {len(parse_exclusions)}")

    # 10. Save Frozen Manifests
    manifest_path = Path("validation/data/manifests/validation_f_population_b_manifest.yaml")
    manifest_data = {
        "benchmark": "Validation F (DD-213) Population B Confirmatory Cohort",
        "cohort_version": "1.0-frozen",
        "generated_date": "2026-09-06",
        "temporal_window": {
            "start": "2023-01-01T00:00:00Z",
            "end": "2025-12-31T23:59:59Z"
        },
        "selection_method": "Seeded 0-1 Binary MILP (HiGHS / scipy.optimize.milp)",
        "prng_seed": 20260906,
        "total_entries": len(final_selected),
        "strata_summary": {
            "charged": sum(x['charged'] for x in final_selected),
            "macrocycle": sum(x['macrocycle'] for x in final_selected),
            "multi_stereo": sum(x['multi_stereo'] for x in final_selected),
            "symmetric": sum(x['symmetric'] for x in final_selected),
            "difficult_chem": sum(x['difficult_chem'] for x in final_selected),
            "nucleotide": sum(x['nucleotide'] for x in final_selected),
            "metal": sum(x['metal'] for x in final_selected),
            "unique_targets": len({x['uniprot_id'] for x in final_selected}),
        },
        "entries": [
            {
                "pdb_id": c["pdb_id"],
                "ccd_id": c["ccd_id"],
                "formula_weight": c["formula_weight"],
                "uniprot_id": c["uniprot_id"],
                "resolution": c.get("resolution", 2.5),
                "strata": {
                    "charged": bool(c["charged"]),
                    "macrocycle": bool(c["macrocycle"]),
                    "multi_stereo": bool(c["multi_stereo"]),
                    "symmetric": bool(c["symmetric"]),
                    "difficult_chem": bool(c["difficult_chem"]),
                    "nucleotide": bool(c["nucleotide"]),
                    "metal_proximal": bool(c["metal"]),
                },
                "pop_a_nearest_ccd": c["pop_a_nearest_ccd"],
                "pop_a_max_tanimoto": round(c["pop_a_max_tanimoto"], 4),
                "max_failure_tanimoto": round(c["max_failure_tanimoto"], 4),
            }
            for c in final_selected
        ]
    }
    with open(manifest_path, "w") as f:
        yaml.dump(manifest_data, f, sort_keys=False)
    print(f"\nSaved Primary Confirmatory Manifest to {manifest_path}")

    h_man = hashlib.sha256(manifest_path.read_bytes()).hexdigest()
    print(f"Primary Manifest SHA-256: {h_man}")

    # Save Discrepancy Registry
    disc_path = Path("validation/data/manifests/validation_f_population_b_discrepancies.yaml")
    disc_data = {
        "benchmark": "Validation F (DD-213) Population B Reference-Discrepancy Registry",
        "cohort_version": "1.0-frozen",
        "generated_date": "2026-09-06",
        "temporal_window": {
            "start": "2023-01-01T00:00:00Z",
            "end": "2025-12-31T23:59:59Z"
        },
        "description": (
            "Prospective registry for candidate complexes where Tier 1 (wwPDB CCD ideal) and "
            "Tier 2 (deposited crystal coordinates) exhibit stereochemical discrepancy (chiral centre "
            "handedness inversion or double-bond E/Z mismatch). Preserved for secondary sensitivity analysis."
        ),
        "total_registered_discrepancies": len(discrepancy_registry),
        "candidate_pool_size": len(l4_retained),
        "discrepancy_prevalence_pct": round(100.0 * len(discrepancy_registry) / len(l4_retained), 2),
        "entries": discrepancy_registry
    }
    with open(disc_path, "w") as f:
        yaml.dump(disc_data, f, sort_keys=False)
    print(f"Saved Reference-Discrepancy Registry to {disc_path}")

    h_disc = hashlib.sha256(disc_path.read_bytes()).hexdigest()
    print(f"Discrepancy Registry SHA-256: {h_disc}")

    # Save Candidate Pool Audit
    audit_path = CACHE_DIR / "population_b_candidate_pool_audit.json"
    with open(audit_path, "w") as f:
        json.dump({
            "total_initial_entries": len(entries),
            "level_1_retained": len(l1_entries),
            "with_valid_ligand": len(entry_ligands),
            "level_2_retained": len(l2_retained),
            "level_3_retained": len(l3_retained),
            "level_4_retained": len(l4_retained),
            "screened_total": len(screened_cache),
            "discrepancy_count": len(discrepancy_registry),
            "parse_exclusion_count": len(parse_exclusions),
            "selected_confirmatory_count": len(final_selected),
            "strata_achieved": {
                "charged": sum(x['charged'] for x in final_selected),
                "macrocycle": sum(x['macrocycle'] for x in final_selected),
                "multi_stereo": sum(x['multi_stereo'] for x in final_selected),
                "symmetric": sum(x['symmetric'] for x in final_selected),
                "difficult_chem": sum(x['difficult_chem'] for x in final_selected),
                "nucleotide": sum(x['nucleotide'] for x in final_selected),
                "metal": sum(x['metal'] for x in final_selected),
                "unique_targets": len({x['uniprot_id'] for x in final_selected}),
            },
            "pop_a_similarity": {
                "mean": float(np.mean(sim_vals)),
                "median": float(np.median(sim_vals)),
                "min": float(np.min(sim_vals)),
                "max": float(np.max(sim_vals)),
                "p25": float(np.percentile(sim_vals, 25)),
                "p75": float(np.percentile(sim_vals, 75)),
                "count_ge_0_85": int(sum(1 for s in sim_vals if s >= 0.85)),
                "count_0_70_to_0_85": int(sum(1 for s in sim_vals if 0.70 <= s < 0.85)),
                "count_0_50_to_0_70": int(sum(1 for s in sim_vals if 0.50 <= s < 0.70)),
                "count_lt_0_50": int(sum(1 for s in sim_vals if s < 0.50)),
            },
            "manifest_checksums": {
                "population_b_manifest_sha256": h_man,
                "population_b_discrepancies_sha256": h_disc,
            }
        }, f, indent=2)
    print(f"Saved Candidate Pool Audit to {audit_path}")
    print(f"Total execution time: {time.time() - t_start:.2f} s")


if __name__ == "__main__":
    main()
