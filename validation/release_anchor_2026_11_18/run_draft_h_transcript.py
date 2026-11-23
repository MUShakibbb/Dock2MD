"""Capture fresh verbatim v0.5.0 CLI transcript for DRAFT_H (Steps 1-5) into a scratch dir.

Protocol: docs/validation/RELEASE_ANCHOR_RERUN_PROTOCOL_2026-11-18.md

Usage:
    PYTHONNOUSERSITE=1 PYTHONPATH=<WT>/src python validation/release_anchor_2026_11_18/run_draft_h_transcript.py \
        --wt <WT> --out-dir <new dir>
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run_step(label: str, cmd: list[str], cwd: Path, env: dict[str, str], timeout: int = 120) -> dict:
    t0 = time.time()
    try:
        p = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True, timeout=timeout)
        rc, out, err, to = p.returncode, p.stdout, p.stderr, False
    except subprocess.TimeoutExpired as exc:
        out = (exc.stdout or b"").decode(errors="replace") if isinstance(exc.stdout, bytes) else (exc.stdout or "")
        err = (exc.stderr or b"").decode(errors="replace") if isinstance(exc.stderr, bytes) else (exc.stderr or "")
        rc, to = -9, True
    return {
        "label": label,
        "cmd": " ".join(cmd),
        "cwd": str(cwd),
        "returncode": rc,
        "timed_out": to,
        "elapsed_s": round(time.time() - t0, 3),
        "stdout": out,
        "stderr": err,
    }


def make_3d_sdf(smiles: str, path: Path) -> None:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if AllChem.EmbedMolecule(mol, randomSeed=7) != 0:
        raise RuntimeError(f"Failed 3D embedding for {smiles}")
    w = Chem.SDWriter(str(path))
    w.write(mol)
    w.close()


def _path_without_gmx(path_str: str) -> str:
    kept = []
    for entry in path_str.split(os.pathsep):
        if not entry:
            continue
        if (Path(entry) / "gmx").exists():
            continue
        kept.append(entry)
    return os.pathsep.join(kept)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--wt", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    a = ap.parse_args()

    wt = a.wt.resolve()
    sys.path.insert(0, str(wt / "src"))
    import dock2md

    if not str(Path(dock2md.__file__).resolve()).startswith(str(wt / "src")):
        print(f"REFUSED: dock2md imported from {dock2md.__file__}, not {wt / 'src'}.", file=sys.stderr)
        return 2

    if a.out_dir.exists() and any(a.out_dir.iterdir()):
        print(f"REFUSED: {a.out_dir} exists and is not empty; use a new directory.", file=sys.stderr)
        return 2

    a.out_dir.mkdir(parents=True, exist_ok=True)
    ex = a.out_dir / "ex"
    shutil.copytree(wt / "examples" / "protein-ligand-basic", ex)

    # Separate copy for Step 5 missing-gmx md run test so `ex` stays pristine
    step5_ex = a.out_dir / "step5_nogmx"
    shutil.copytree(wt / "examples" / "protein-ligand-basic", step5_ex)

    py = sys.executable
    env_bin = str(Path(py).parent)

    base_env = dict(os.environ)
    base_env["PYTHONNOUSERSITE"] = "1"
    base_env["PYTHONPATH"] = str(wt / "src")
    base_env["PATH"] = f"{env_bin}{os.pathsep}/usr/bin{os.pathsep}{base_env.get('PATH', '')}{os.pathsep}/usr/local/gromacs/bin"

    nogmx_env = {k: v for k, v in base_env.items() if not k.startswith(("GMX", "GROMACS"))}
    nogmx_env["PATH"] = _path_without_gmx(f"{env_bin}{os.pathsep}/usr/bin{os.pathsep}/bin")

    neg_env = dict(base_env)
    neg_env["PYTHONPATH"] = f"{wt / 'src'}{os.pathsep}{wt / 'validation'}{os.pathsep}{wt}"

    # Wrong references & empty pdb inside a.out_dir
    phenol_sdf = a.out_dir / "wrong_reference_phenol.sdf"
    aniline_sdf = a.out_dir / "wrong_reference_aniline.sdf"
    empty_pdb = a.out_dir / "empty.pdb"
    make_3d_sdf("Oc1ccccc1", phenol_sdf)
    make_3d_sdf("CCCc1ccccc1N", aniline_sdf)
    empty_pdb.write_bytes(b"")

    input_sha = {
        "receptor.pdb": sha256(ex / "receptor.pdb"),
        "docked_complex.pdb": sha256(ex / "docked_complex.pdb"),
        "reference_ligand.sdf": sha256(ex / "reference_ligand.sdf"),
    }

    steps = []
    d2m = [py, "-m", "dock2md"]

    # Step 1
    steps.append(run_step("step1_version", d2m + ["--version"], a.out_dir, base_env))
    steps.append(run_step("step1_doctor_with_gmx", d2m + ["doctor", "--profile", "md-gromacs"], a.out_dir, base_env))
    steps.append(run_step("step1_doctor_nogmx", d2m + ["doctor", "--profile", "md-gromacs"], a.out_dir, nogmx_env))

    # Step 2
    steps.append(run_step("step2_detect_ligand", d2m + ["detect-ligand", "ex/docked_complex.pdb"], a.out_dir, base_env))

    # Step 3
    steps.append(run_step(
        "step3_reconstruct_ligand",
        d2m + ["reconstruct-ligand", "-c", "ex/docked_complex.pdb", "-l", "ex/reference_ligand.sdf", "-o", "jz4_ligand.sdf"],
        a.out_dir, base_env,
    ))
    steps.append(run_step(
        "step3_prepare_complex",
        d2m + ["prepare-complex", "-c", "ex/docked_complex.pdb", "-l", "ex/reference_ligand.sdf", "-o", "prepared_complex.pdb", "--write-ligand", "jz4_ligand2.sdf"],
        a.out_dir, base_env,
    ))

    # Step 4 refusals
    steps.append(run_step(
        "step4_phenol_refusal",
        d2m + ["reconstruct-ligand", "-c", "ex/docked_complex.pdb", "-l", "wrong_reference_phenol.sdf", "-o", "bad_phenol.sdf"],
        a.out_dir, base_env,
    ))
    steps.append(run_step(
        "step4_aniline_refusal",
        d2m + ["reconstruct-ligand", "-c", "ex/docked_complex.pdb", "-l", "wrong_reference_aniline.sdf", "-o", "bad_aniline.sdf"],
        a.out_dir, base_env,
    ))
    steps.append(run_step(
        "step4_empty_pdb_refusal",
        d2m + ["reconstruct-ligand", "-c", "empty.pdb", "-l", "ex/reference_ligand.sdf", "-o", "bad_empty.sdf"],
        a.out_dir, base_env,
    ))
    steps.append(run_step(
        "step4_missing_ref_refusal",
        d2m + ["reconstruct-ligand", "-c", "ex/docked_complex.pdb", "-l", "nonexistent.sdf", "-o", "bad_missing.sdf"],
        a.out_dir, base_env,
    ))
    neg_out = a.out_dir / "negrep"
    steps.append(run_step(
        "step4_neg001",
        [py, "-m", "negative.runner", "--case", "NEG-001", "--output-dir", str(neg_out)],
        wt / "validation", neg_env,
    ))

    # Step 5
    steps.append(run_step("step5_validate_config", d2m + ["validate-config", "ex/amber/project.yaml"], a.out_dir, base_env))
    steps.append(run_step("step5_md_run_nogmx", d2m + ["md", "run", "amber/project.yaml", "--threads", "8"], step5_ex, nogmx_env, timeout=180))

    # Verify prepared_complex.pdb ligand HETATM count & checks
    prep_pdb = a.out_dir / "prepared_complex.pdb"
    het_lines = [ln for ln in prep_pdb.read_text().splitlines() if ln.startswith("HETATM")] if prep_pdb.exists() else []
    bad_outputs = [fn for fn in ("bad_phenol.sdf", "bad_aniline.sdf", "bad_empty.sdf", "bad_missing.sdf") if (a.out_dir / fn).exists()]

    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=wt, capture_output=True, text=True).stdout.strip()
    rec = {
        "tree_sha": head,
        "dock2md_file": dock2md.__file__,
        "dock2md_version": getattr(dock2md, "__version__", None),
        "input_sha256": input_sha,
        "prepared_complex_hetatm_count": len(het_lines),
        "unexpected_bad_outputs": bad_outputs,
        "steps": steps,
    }
    (a.out_dir / "draft_h_transcript.json").write_text(json.dumps(rec, indent=2))

    md_lines = [
        f"# DRAFT H Fresh CLI Transcript (`v0.5.0`, `{head}`)",
        "",
        f"- **dock2md_file:** `{dock2md.__file__}`",
        f"- **input_sha256:** `{input_sha}`",
        f"- **prepared_complex.pdb HETATM count:** `{len(het_lines)}`",
        f"- **unexpected refusal outputs written:** `{bad_outputs}`",
        "",
    ]
    for s in steps:
        md_lines += [
            f"## `{s['label']}` (`rc={s['returncode']}`, `{s['elapsed_s']}s`)",
            "",
            "```text",
            f"$ {s['cmd']}",
            (s["stdout"] + ("\n--- stderr ---\n" + s["stderr"] if s["stderr"].strip() else "")).rstrip(),
            "```",
            "",
        ]
    (a.out_dir / "draft_h_transcript.md").write_text("\n".join(md_lines))
    print(json.dumps({
        "tree_sha": head,
        "steps": [(s["label"], s["returncode"]) for s in steps],
        "prepared_complex_hetatm_count": len(het_lines),
        "unexpected_bad_outputs": bad_outputs,
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
