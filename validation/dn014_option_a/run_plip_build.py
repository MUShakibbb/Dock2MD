"""
DN-014 option (a), surface S4: PLIP interaction perception under ONE Open Babel
build (the environment this script runs in), through Dock2MD's own
`PLIPRunner.analyze()`, `_ligand_own_sites()` and `normalize_interactions()`
with their settings unchanged. Needs PYTHONPATH=<Dock2MD tree>/src.

    python run_plip_build.py MANIFEST FRAMES_JSON OUT_DIR

C3a: the 8 crystal complexes in the manifest (ligand residue names below).
C3b: the 909 frame PDBs listed (with SHA256) in FRAMES_JSON -- the frames
Dock2MD's trajectory analyzer wrote for each run_output_v1 (101 frames each).
Every input is copied into a per-task scratch dir so PLIP's own output files
never land next to the frozen inputs.
"""

from __future__ import annotations

import hashlib
import json
import shutil
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

C3A_LIGAND = {
    "VAL-002_3HTB_JZ4": "JZ4", "VAL-004_1RA2_FOL": "FOL", "VAL-005_1CIL_ETS": "ETS",
    "VAL-006_1HXW_RIT": "RIT", "VAL-010_4EY7_E20": "E20", "VAL-012_1FKB_RAP": "RAP",
    "VAL-013_1MRQ_STR": "STR", "VAL-015_3HTB_REDO": "JZ4",
}
FRAME_LIGAND = "MOL"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def analyze(task: tuple[str, str, str, str]) -> dict:
    key, path, want_sha, resname = task
    from dock2md.plip_runner import PLIPRunner, normalize_interactions
    from dock2md.trajectory_interactions import _ligand_own_sites

    src = Path(path)
    if sha256(src) != want_sha:
        return {"key": key, "status": "INVALID_hash_mismatch"}
    with tempfile.TemporaryDirectory(prefix="dn014_") as td:
        work = Path(td)
        pdb = work / "complex.pdb"
        shutil.copyfile(src, pdb)
        try:
            sets = PLIPRunner(work_dir=work).analyze(pdb)
        except Exception as exc:  # noqa: BLE001 - a crash is data, kept apart from discordance
            return {"key": key, "status": "crash", "error": f"{type(exc).__name__}: {exc}"[:300]}
        sites = _ligand_own_sites(sets, resname)
        if sets and not sites:
            return {"key": key, "status": "no_ligand_site", "sites": sorted(sets)[:8]}
        recs = normalize_interactions(sites, identifier=key, pose=0, docking_score=None,
                                      ligand_source="dn014", chemistry_basis="dn014")
        rows = sorted({(r.interaction_type, r.protein_chain, r.protein_resname, int(r.protein_resnum),
                        r.ligand_atom_ids) for r in recs})
        return {"key": key, "status": "ok", "n_sites": len(sets), "interactions": rows}


def main() -> None:
    manifest = json.loads(Path(sys.argv[1]).read_text())
    frames = json.loads(Path(sys.argv[2]).read_text())
    out = Path(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)

    from openbabel import openbabel as ob

    tasks = []
    for e in manifest["C3a_crystal_complexes"]:
        sysid = Path(e["path"]).parent.parent.name
        tasks.append((f"C3a/{sysid}", e["path"], e["sha256"], C3A_LIGAND[sysid]))
    for e in frames["frames"]:
        tasks.append((f"C3b/{e['system']}/{e['frame']}", e["path"], e["sha256"], FRAME_LIGAND))

    with ProcessPoolExecutor(max_workers=8) as pool:
        results = list(pool.map(analyze, tasks, chunksize=4))

    import plip  # noqa: F401
    from importlib.metadata import version
    build = {"OBReleaseVersion": ob.OBReleaseVersion(), "plip": version("plip"),
             "python": sys.version.split()[0], "prefix": sys.prefix}
    (out / "plip_results.json").write_text(json.dumps({"build": build, "results": results}) + "\n")
    status = {}
    for r in results:
        status[r["status"]] = status.get(r["status"], 0) + 1
    print(json.dumps({"build": build, "n": len(results), "status": status}))


if __name__ == "__main__":
    main()
