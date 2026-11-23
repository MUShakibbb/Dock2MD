#!/usr/bin/env python3
"""Build the CHARMM-GUI package in the shape `md_charmm.yaml` Option 4 wants.

`charmm_gui_split` (DD-174) takes TWO INDEPENDENT CHARMM-GUI jobs -- a
receptor-only "PDB Reader & Manipulator" run and a separate "Ligand Reader
& Modeler" run -- plus a real complex `pose:` supplied locally, because
neither job carries the ligand's position relative to the receptor.

So the deliverable is not "a complex plus a ligand". It is:

  UPLOAD  1x receptor PDB   -> PDB Reader        -> receptor_directory
          2x ligand mol2    -> Ligand Reader     -> ligand_directory (per arm)
  LOCAL   2x pose PDB       -> `pose:` in the config

**One receptor job, shared by both arms.** That is the important part and
it is not merely convenient: it makes the receptor identical between arms
*by construction* rather than by an assertion that two separately-built
receptors match. Pre-registration §3.1 requires the receptor to be
identical; running it once is the strongest available guarantee.

Both arms then run through `dock2md md run md_charmm_arm*.yaml`. Running
MD is a package feature, so BOTH arms use it -- only the conventional
arm's ligand *preparation* is external, because that is the baseline the
package is measured against.
"""
from __future__ import annotations

import shutil
import sys
from pathlib import Path

ARMS = {
    "arm1_reference_monoanion": ("AZ1", -1, "monoanion"),
    "arm2_conventional_neutral": ("AZ0", 0, "neutral"),
}

CONFIG = """\
# UOX chemistry-fidelity benchmark -- {arm}
# Ligand {resname}, formal charge {charge:+d}.
#
# Generated from the shipped md_charmm.yaml template. Both arms run
# through THIS template: only `input.charmm_gui_split.ligand_directory`
# and the pose's ligand name differ. The receptor job is the SAME
# directory for both arms, so the receptor is identical by construction.

engine: gromacs

force_field:
  charmm36:
    enabled: true
    ff_dir: {ff_dir}
# `ligand_name`, `cgenff_charmm2gmx_script` and `err_path` are DELIBERATELY
# absent: with a CHARMM-GUI input mode the job directory already supplies
# the ligand parameters and its own residue name, and the loader REFUSES
# them here rather than silently ignoring them. Found by running the
# generated config through the package's own validator.

input:
  charmm_gui:
    enabled: false
  complex_cgenff:
    enabled: false
  receptor_and_pose_cgenff:
    enabled: false
  charmm_gui_split:
    enabled: true
    receptor_directory: ../charmm_gui_jobs/receptor_pdbreader/
    ligand_directory: ../charmm_gui_jobs/ligand_{tag}/
    pose: pose.pdb
    reference: reference_ligand.mol2
    ligand_mol2: null
    ligand_resname: {resname}

solvation:
  box:
    type: cubic
    distance_nm: 1.2
  ions:
    concentration_m: 0.0            # neutralise only, matching the precedent
    positive: K                     # McGregor 2021 used K+ counterions
    negative: CL

protocol:
  temperature_k: 300.0
  timestep_fs: 2.0
  production_length_ns: {production_ns}
  trajectory_interval_ps: 10.0
  version: v1

analysis:
  capabilities:
    - rmsd
    - rmsf
    - radius_of_gyration
    - sasa
    - interaction_persistence
    - thermodynamics
    - ligand_com
    - ligand_rmsd
    - dssp
    - reference_interactions       # DD-204: score against the pre-registered set
  expected_interactions: ../expected_interactions.yaml

output:
  workspace: run_output

execution:
  replicas: {replicas}
  gmx_bin: null
  nt: null
"""


def main(build: Path, upload: Path, out: Path, production_ns: str,
         replicas: str, ff_dir: str) -> None:
    out.mkdir(parents=True, exist_ok=True)
    jobs = out / "charmm_gui_jobs"
    jobs.mkdir(exist_ok=True)

    # --- 1. the ONE receptor upload, shared by both arms ---------------
    receptor = build / "receptor_ready.pdb"
    if not receptor.is_file():
        raise SystemExit(f"missing receptor: {receptor}")
    shutil.copy(receptor, out / "01_UPLOAD_receptor_for_pdb_reader.pdb")
    (jobs / "receptor_pdbreader").mkdir(exist_ok=True)
    (jobs / "receptor_pdbreader" / "PUT_RECEPTOR_JOB_HERE.txt").write_text(
        "Unzip the receptor-only 'PDB Reader & Manipulator' job here.\n"
        "It must contain step1_pdbreader.pdb and toppar/.\n"
        "ONE job, shared by BOTH arms -- do not run it twice.\n",
        encoding="utf-8",
    )

    # --- 2. per-arm ligand uploads and local pose ---------------------
    for arm_dir, (resname, charge, tag) in ARMS.items():
        arm = out / arm_dir
        arm.mkdir(exist_ok=True)
        mol2 = upload / f"reference_ligand_{tag}.mol2"
        pose = upload / f"complex_{tag}.pdb"
        for src, dst in (
            (mol2, arm / "reference_ligand.mol2"),
            (pose, arm / "pose.pdb"),
        ):
            if not src.is_file():
                raise SystemExit(f"missing {src}")
            shutil.copy(src, dst)
        shutil.copy(mol2, out / f"02_UPLOAD_ligand_{tag}.mol2")

        (jobs / f"ligand_{tag}").mkdir(exist_ok=True)
        (jobs / f"ligand_{tag}" / "PUT_LIGAND_JOB_HERE.txt").write_text(
            f"Unzip the 'Ligand Reader & Modeler' job for {resname} "
            f"(formal charge {charge:+d}) here.\n"
            "One job PER ARM -- these must never be shared or reused.\n",
            encoding="utf-8",
        )

        (arm / "md_charmm.yaml").write_text(
            CONFIG.format(
                arm=arm_dir, resname=resname, charge=charge, tag=tag,
                ff_dir=ff_dir,
                production_ns=production_ns, replicas=replicas,
            ),
            encoding="utf-8",
        )

    # The receptor must be one file, used once.
    print(f"  receptor upload (SHARED, one job): "
          f"01_UPLOAD_receptor_for_pdb_reader.pdb")
    for arm_dir, (resname, charge, tag) in ARMS.items():
        print(f"  {arm_dir:<26} ligand upload 02_UPLOAD_ligand_{tag}.mol2 "
              f"({resname}, {charge:+d}); local pose.pdb + md_charmm.yaml")


if __name__ == "__main__":
    args = sys.argv[1:]
    main(Path(args[0]), Path(args[1]), Path(args[2]),
         args[3] if len(args) > 3 else "25.0",
         args[4] if len(args) > 4 else "1",
         args[5] if len(args) > 5 else
         "/home/mushakibbb/Gromacs/claude/charmm36-feb2026_cgenff-5.0.ff")
