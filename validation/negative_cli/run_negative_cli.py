#!/usr/bin/env python3
"""The eleven registered negative controls through the shipped command line (see PROTOCOL.md).

Inputs come from the writers in `validation/negative/cases.py`, unchanged. Each sub-run is one `python -m dock2md ...`
process, classified as the protocol says: refused-intended / refused-other / crashed / succeeded / no-route.
Usage:  python validation/negative_cli/run_negative_cli.py --out-dir DIR [--only NEG-003]
Run with PYTHONPATH=<tree>/src:<tree>/validation and GROMACS on PATH (NEG-005 and NEG-011 need it).
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "validation"))

import dock2md  # noqa: E402
from negative import cases as C  # noqa: E402

GMX = "/usr/local/gromacs/bin/gmx"
TIMEOUT_S = 300

# Intended refusal per case: (exception class(es) the existing probe observed, phrase the message must contain or None).
# NEG-005 and NEG-006 accept UnsupportedResidueError too (PROTOCOL.md, amendment 2026-11-11).
INTENDED = {
    "NEG-001": ("LigandDetectionError", None),
    "NEG-002": ("LigandDetectionError", "--ligand-resname"),
    "NEG-003": ("PreparationError", "gap"),
    "NEG-004": ("LigandAdmissibilityError", "covalently"),
    "NEG-005": ("PreparationError|UnsupportedResidueError", "MSE"),
    "NEG-006": ("UnsupportedMetalError|UnsupportedResidueError", "MO (no entry"),
    "NEG-007": ("PDBQTParseError", "truncated"),
    "NEG-008": ("FileParsingError", "Pose 1 not found"),
    "NEG-009": ("ChainIDExhaustionError", "chain ID"),
    "NEG-010": ("CoordinateFieldOverflowError", "coordinate"),
    "NEG-011": ("UnsupportedResidueError", "DT"),
}
ORDER = ["succeeded", "crashed", "refused-other", "refused-intended"]  # worst first; "no-route" is separate

APO_YAML = """system:
  mode: apo
  identifier: {ident}
receptor: {receptor}
force_field:
  family: GAFF2
protocol:
  temperature_k: 300.0
  pressure_bar: 1.0
  timestep_fs: 2.0
  constraints: h-bonds
  tcoupl: v-rescale
  pcoupl: c-rescale
  pcoupltype: isotropic
  em_nsteps: 5000
  nvt_length_ps: 20.0
  npt_length_ps: 20.0
  production_length_ns: 0.05
  trajectory_interval_ps: 2.0
analysis:
  capabilities: [rmsd, rmsf, radius_of_gyration]
output:
  workspace: {workspace}
execution:
  resume: false
"""


def dock2md_cmd(*args: str) -> list[str]:
    return [sys.executable, "-m", "dock2md", *args]


def apo_config(directory: Path, receptor: Path, ident: str) -> Path:
    cfg = directory / f"{ident}.yaml"
    cfg.write_text(APO_YAML.format(ident=ident, receptor=receptor.resolve(), workspace=(directory / f"ws_{ident}").resolve()))
    return cfg


def receptor_for_build(directory: Path) -> Path:
    path = directory / "receptor.pdb"
    path.write_text(C._PROTEIN_ATOMS + "END\n")
    return path


def full_pose(directory: Path) -> Path:
    path = directory / "full_pose.pdbqt"
    path.write_text(C._POSE_HEADER + C._POSE_ATOMS + "ENDMDL\n")
    return path


def many_chain_receptor(directory: Path) -> Path:
    import string

    ids = string.ascii_uppercase + string.ascii_lowercase + string.digits
    lines = []
    for i, chain in enumerate(ids, start=1):
        lines.append(f"ATOM  {i:5d}  CA  GLY {chain}   1    {float(i):8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00           C\n")
    path = directory / "receptor_62_chains.pdb"
    path.write_text("".join(lines) + "END\n")
    return path


def far_pose_and_reference(directory: Path) -> tuple[Path, Path, Path]:
    """Benzene at the origin as the reference, the same benzene 10000 A away as a generic pose, and a receptor."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1"))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    ref = directory / "far_reference.sdf"
    w = Chem.SDWriter(str(ref)); w.write(mol); w.close()
    moved = Chem.Mol(mol)
    conf = moved.GetConformer()
    for i in range(moved.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, (p.x + 10000.0, p.y, p.z))
    pose = directory / "far_pose.sdf"
    w = Chem.SDWriter(str(pose)); w.write(moved); w.close()
    return pose, ref, receptor_for_build(directory)


def plan(work: Path) -> list[dict]:
    """The sub-runs. Each: case, label, argv, cwd. Inputs are written under work/<case>/."""
    runs = []

    def case_dir(case: str) -> Path:
        d = work / case
        d.mkdir(parents=True, exist_ok=True)
        return d

    d = case_dir("NEG-001")
    cx, pdb_ref, sdf_ref = C.write_bond_order_cases(d)
    runs += [
        dict(case="NEG-001", label="PDB reference without CONECT", cwd=d,
             argv=dock2md_cmd("prepare-complex", "-c", str(cx), "-l", str(pdb_ref), "-o", str(d / "out_pdbref.pdb"))),
        dict(case="NEG-001", label="SDF reference with an empty bond block", cwd=d,
             argv=dock2md_cmd("prepare-complex", "-c", str(cx), "-l", str(sdf_ref), "-o", str(d / "out_sdfref.pdb"))),
    ]

    d = case_dir("NEG-002")
    two = C.write_two_ligand_complex(d)
    _, _, ref_for_detect = C.write_bond_order_cases(d)
    runs.append(dict(case="NEG-002", label="two ligands, no --ligand-resname", cwd=d,
                     argv=dock2md_cmd("prepare-complex", "-c", str(two), "-l", str(ref_for_detect), "-o", str(d / "out.pdb"))))

    d = case_dir("NEG-003")
    gap = C.write_gapped_receptor(d)
    runs.append(dict(case="NEG-003", label="apo receptor with a chain gap", cwd=d,
                     argv=dock2md_cmd("md", "prepare", str(apo_config(d, gap, "neg003")), "--engine", "gromacs", "--gmx-bin", GMX)))

    d = case_dir("NEG-004")
    linked, unlinked, reference = C.write_covalent_cases(d)
    runs += [
        dict(case="NEG-004", label="LINK record, ligand named COV", cwd=d,
             argv=dock2md_cmd("md", "prepare", "--complex", str(linked), "--ligand", str(reference), "--ligand-resname", "COV",
                              "--forcefield", "gaff2", "--workspace", str(d / "ws_linked"), "--engine", "gromacs", "--gmx-bin", GMX)),
        dict(case="NEG-004", label="no LINK record, ligand auto-detected", cwd=d,
             argv=dock2md_cmd("md", "prepare", "--complex", str(unlinked), "--ligand", str(reference),
                              "--forcefield", "gaff2", "--workspace", str(d / "ws_unlinked"), "--engine", "gromacs", "--gmx-bin", GMX)),
    ]

    d = case_dir("NEG-005")
    mid, nterm = C.write_full_selenomethionine_complexes(d)
    runs += [
        dict(case="NEG-005", label="selenomethionine mid-chain", cwd=d,
             argv=dock2md_cmd("md", "prepare", str(apo_config(d, mid, "neg005_mid")), "--engine", "gromacs", "--gmx-bin", GMX)),
        dict(case="NEG-005", label="selenomethionine at the N-terminus", cwd=d,
             argv=dock2md_cmd("md", "prepare", str(apo_config(d, nterm, "neg005_nterm")), "--engine", "gromacs", "--gmx-bin", GMX)),
    ]

    d = case_dir("NEG-006")
    mo = C.write_unparameterized_metal_complex(d)
    runs.append(dict(case="NEG-006", label="molybdenum ion with no parameters", cwd=d,
                     argv=dock2md_cmd("md", "prepare", str(apo_config(d, mo, "neg006")), "--engine", "gromacs", "--gmx-bin", GMX)))

    d = case_dir("NEG-007")
    trunc = C.write_truncated_pose(d)
    recv = receptor_for_build(d)
    runs.append(dict(case="NEG-007", label="truncated docking output", cwd=d,
                     argv=dock2md_cmd("build", "-r", str(recv), "-d", str(trunc), "--engine", "vina", "--mode", "visualization",
                                      "-o", str(d / "out"))))

    d = case_dir("NEG-008")
    zero = C.write_zero_pose(d)
    recv = receptor_for_build(d)
    runs.append(dict(case="NEG-008", label="docking output with zero poses", cwd=d,
                     argv=dock2md_cmd("build", "-r", str(recv), "-d", str(zero), "--engine", "vina", "--mode", "visualization",
                                      "-o", str(d / "out"))))

    d = case_dir("NEG-009")
    recv62 = many_chain_receptor(d)
    pose = full_pose(d)
    runs.append(dict(case="NEG-009", label="receptor that uses every chain identifier", cwd=d,
                     argv=dock2md_cmd("build", "-r", str(recv62), "-d", str(pose), "--engine", "vina", "--mode", "visualization",
                                      "-o", str(d / "out"))))

    d = case_dir("NEG-010")
    fpose, fref, frecv = far_pose_and_reference(d)
    runs.append(dict(case="NEG-010", label="generic SDF pose 10000 A from the origin", cwd=d,
                     argv=dock2md_cmd("build", "-r", str(frecv), "-d", str(fpose), "-l", str(fref), "--engine", "generic",
                                      "--mode", "md", "-o", str(d / "out"))))

    d = case_dir("NEG-011")
    na = C.write_nucleic_acid_complex(d)
    runs.append(dict(case="NEG-011", label="protein plus DNA", cwd=d,
                     argv=dock2md_cmd("md", "prepare", str(apo_config(d, na, "neg011")), "--engine", "gromacs", "--gmx-bin", GMX)))
    return runs


def classify(case: str, returncode: int, text: str) -> tuple[str, str, str]:
    m = re.search(r"DOCK2MD_OUTCOME:\s*(typed_error|unexpected_error)\s+(\w+)", text)
    marker, cls = (m.group(1), m.group(2)) if m else (None, None)
    want_cls, phrase = INTENDED[case]
    if returncode == 0:
        return "succeeded", marker or "", cls or ""
    if marker == "typed_error":
        if cls in want_cls.split("|") and (phrase is None or phrase in text):
            return "refused-intended", marker, cls
        return "refused-other", marker, cls
    return "crashed", marker or "no outcome marker", cls or ""


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--only", default=None, help="run one case, e.g. NEG-003 (route finding only; the official run is the whole set)")
    args = ap.parse_args()
    out = args.out_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    work = out / "inputs"
    env = {**os.environ, "PYTHONNOUSERSITE": "1"}
    prov = {"dock2md_file": dock2md.__file__, "python": sys.version.split()[0], "started": time.strftime("%FT%TZ", time.gmtime()),
            "script": str(Path(__file__).resolve())}
    if not str(Path(dock2md.__file__).resolve()).startswith(str(REPO / "src")):
        print(f"REFUSED: dock2md imported from {dock2md.__file__}, not {REPO / 'src'}", file=sys.stderr)
        return 3
    results = []
    for r in plan(work):
        if args.only and r["case"] != args.only:
            continue
        t0 = time.time()
        try:
            p = subprocess.run(r["argv"], cwd=r["cwd"], capture_output=True, text=True, timeout=TIMEOUT_S, env=env)
            rc, text = p.returncode, (p.stdout + "\n" + p.stderr)
        except subprocess.TimeoutExpired as exc:
            rc, text = 124, f"TIMEOUT after {TIMEOUT_S}s\n{(exc.stdout or b'')[-500:]!r}"
        cls_, marker, exc_cls = classify(r["case"], rc, text)
        row = dict(case=r["case"], label=r["label"], command=" ".join(r["argv"][2:]), returncode=rc, outcome=cls_, marker=marker,
                   exception_class=exc_cls, expected_class=INTENDED[r["case"]][0], seconds=round(time.time() - t0, 1),
                   message=next((l for l in text.splitlines() if l.startswith("ERROR")), text.strip()[-300:])[:400])
        results.append(row)
        print(f"{r['case']}  {cls_:17s} rc={rc} {exc_cls or '-'} | {r['label']}", flush=True)
    summary = {}
    for case in sorted({x["case"] for x in results}):
        outs = [x["outcome"] for x in results if x["case"] == case]
        summary[case] = next((o for o in ORDER if o in outs), "no-route")
    doc = {"provenance": prov, "results": results, "worst_per_case": summary,
           "counts": {k: sum(v == k for v in summary.values()) for k in ORDER}}
    (out / "negative_cli_results.json").write_text(json.dumps(doc, indent=1))
    print(json.dumps(doc["counts"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
