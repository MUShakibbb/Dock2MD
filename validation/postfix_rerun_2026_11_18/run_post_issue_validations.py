#!/usr/bin/env python3
"""Post-fix empirical validation runner for Issues #596, #599, #600, #602 (EV-BENCH-311).

Runs sequentially on a clean committed tree:
  1. Part N1: 138 Discrepancy Registry entries with MOL2 references (`dock2md build`),
     paired `dock2md build` SDF reference run on the same tree, unamended `run_t4.py`,
     `analyse_mol2_check.py`, multi-substructure `detect-ligand` checks, and
     `reconstruct-ligand` checks on anionic/zwitterionic/cationic `.mol2` references.
  2. Part SIGINT: `#596` multi-worker (`workers=4`) Ctrl-C/SIGINT latency & surviving
     descendant comparison (`pre-fix fdd4786c` vs `post-fix HEAD`) + `--resume` parity
     against `W4_U1` baseline.
  3. Part T3: Shipped `examples/protein-ligand-basic/amber/project.yaml --threads 8`
     end-to-end check verifying `#602` (`ACPYPE -- 2023.10.27` and `AmberTools -- 24.8`
     in `CITATION.txt` and `PROVENANCE.md`).
  4. Part NEG: `NEG-001..011` Python probe harness and CLI sub-runs in both `dock2md`
     and `dock2md-ci` environments with `GROMACS 2026.3` on `PATH`.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]

sys.path.insert(0, str(REPO_ROOT / "src"))
sys.path.insert(0, str(REPO_ROOT / "validation" / "mol2_reference_check"))
sys.path.insert(0, str(REPO_ROOT / "validation" / "independent_stereo_check"))
sys.path.insert(0, str(REPO_ROOT / "validation" / "layer_validation"))
sys.path.insert(0, str(REPO_ROOT / "validation" / "multiworker_resume"))

import yaml  # noqa: E402
from rdkit import Chem  # noqa: E402

DOCK2MD_PY = "/home/mushakibbb/miniconda3/envs/dock2md/bin/python"
CI_PY = "/home/mushakibbb/miniconda3/envs/dock2md-ci/bin/python"
OBABEL_BIN = "/home/mushakibbb/miniconda3/envs/dock2md/bin/obabel"
PREFIX_ENV_BIN = "/home/mushakibbb/miniconda3/envs/dock2md/bin"
CI_ENV_BIN = "/home/mushakibbb/miniconda3/envs/dock2md-ci/bin"
GMX_BIN = "/usr/local/gromacs/bin"

PRE_FIX_WORKTREE = Path("/home/mushakibbb/Gromacs/claude/.claude/worktrees/pre-050-manuscript-validations")
BASELINE_W4_U1_OUT = Path("/mnt/d/Research_works/Dock2MD/Claude/release_050_validations_2026-11-18/n2_mw_resume/W4_U1/out")


def _base_env(repo_root: Path, *, py_env_bin: str = PREFIX_ENV_BIN, extra_pypath: tuple[Path, ...] = ()) -> dict[str, str]:
    env = dict(os.environ)
    env["PYTHONNOUSERSITE"] = "1"
    env["PYTHONPATH"] = os.pathsep.join(str(p) for p in (repo_root / "src", *extra_pypath))
    env["PATH"] = f"/usr/bin:{py_env_bin}:{GMX_BIN}:{env.get('PATH', '')}"
    return env


def _git_info(repo_root: Path) -> tuple[str, bool]:
    head = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=repo_root, capture_output=True, text=True, check=True,
    ).stdout.strip()
    dirty = bool(subprocess.run(
        ["git", "status", "--porcelain", "--", "src"], cwd=repo_root, capture_output=True, text=True, check=True,
    ).stdout.strip())
    return head, dirty


def _verify_clean_repo() -> str:
    import dock2md

    got = str(Path(dock2md.__file__).resolve())
    expected = str((REPO_ROOT / "src").resolve())
    if not got.startswith(expected):
        raise SystemExit(f"REFUSED: dock2md imported from {got}, expected under {expected}")
    head, dirty = _git_info(REPO_ROOT)
    if dirty:
        raise SystemExit("REFUSED: uncommitted changes under src/ -- commit first so EV record matches exact SHA")
    return head


def run_part_n1(out_dir: Path, workers: int) -> dict:
    import run_mol2_check as rmc  # noqa: E402
    import run_gated_builds as rgb  # noqa: E402
    from dock2md.ligand_chemistry_restoration import detect_ligand_residue, load_reference_chemistry  # noqa: E402

    part_dir = out_dir / "n1_mol2"
    if part_dir.exists():
        shutil.rmtree(part_dir)
    part_dir.mkdir(parents=True, exist_ok=True)

    sdf_dir = part_dir / "t4_gated_sdf"
    subprocess.run(
        [DOCK2MD_PY, str(REPO_ROOT / "validation" / "independent_stereo_check" / "run_gated_builds.py"),
         "--out-dir", str(sdf_dir), "--workers", str(workers)],
        cwd=REPO_ROOT, env=_base_env(REPO_ROOT), check=True,
    )

    mol2_root = part_dir / "mol2"
    mol2_refs = mol2_root / "mol2_refs"
    mol2_gated = mol2_root / "mol2_gated"
    mol2_refs.mkdir(parents=True, exist_ok=True)
    mol2_gated.mkdir(parents=True, exist_ok=True)

    entries = yaml.safe_load(rmc.MANIFEST.read_text())["entries"]
    unique_ccds = sorted({e["ccd_id"] for e in entries})
    converter_records: dict[str, dict] = {}
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(rmc.convert_and_gate_ccd, ccd, mol2_refs, OBABEL_BIN): ccd for ccd in unique_ccds}
        for fut in as_completed(futs):
            ccd = futs[fut]
            converter_records[ccd] = fut.result()

    results = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = {
            ex.submit(rmc.run_case, entry, mol2_refs, mol2_gated, converter_records[entry["ccd_id"]]): entry
            for entry in entries
        }
        for fut in as_completed(futs):
            results.append(fut.result())

    order = {f"{e['pdb_id']}_{e['ccd_id']}": i for i, e in enumerate(entries)}
    results.sort(key=lambda r: order[r["system"]])
    head, dirty = _git_info(REPO_ROOT)
    summary = {c: sum(1 for r in results if r["class"] == c) for c in sorted({r["class"] for r in results})}
    mol2_payload = {
        "study": "EV-BENCH-311 N1 post-fix: DD-495 MOL2 reference stereochemistry & residue normalization",
        "tree_sha": head,
        "src_dirty": dirty,
        "openbabel_version": subprocess.run([OBABEL_BIN, "-V"], capture_output=True, text=True).stdout.strip(),
        "wall_s": round(time.time() - t0, 1),
        "n_unique_ccds": len(unique_ccds),
        "n_unique_ccds_converter_valid": sum(1 for r in converter_records.values() if r["converter_valid"]),
        "n_entries": len(entries),
        "n_entries_converter_valid": sum(1 for r in results if r["converter_valid"]),
        "summary": summary,
        "converter_records": converter_records,
        "results": results,
    }
    (mol2_gated / "gated_builds.json").write_text(json.dumps(mol2_payload, indent=2))
    (mol2_root / "mol2_builds.json").write_text(json.dumps(mol2_payload, indent=2))

    # Run UN-AMENDED run_t4.py (checks default resname="LIG")
    t4_dir = part_dir / "t4_mol2_routes"
    subprocess.run(
        [DOCK2MD_PY, str(REPO_ROOT / "validation" / "independent_stereo_check" / "run_t4.py"),
         "--out-dir", str(t4_dir), "--gated-dir", str(mol2_gated), "--obabel", OBABEL_BIN, "--workers", str(workers)],
        cwd=REPO_ROOT, env=_base_env(REPO_ROOT), check=True,
    )

    # Analyse paired outcomes + CONECT 3-route cross-check
    an_json = part_dir / "analysis.json"
    an_md = part_dir / "analysis.md"
    subprocess.run(
        [DOCK2MD_PY, str(REPO_ROOT / "validation" / "mol2_reference_check" / "analyse_mol2_check.py"),
         "--sdf-gated-dir", str(sdf_dir), "--mol2-dir", str(mol2_root),
         "--t4-mol2-dir", str(t4_dir), "--obabel", OBABEL_BIN,
         "--out-json", str(an_json), "--out-md", str(an_md)],
        cwd=REPO_ROOT, env=_base_env(REPO_ROOT), check=True,
    )

    # Check detect-ligand via CLI and Python on the 5 previously multi-substructure complexes
    detect_checks = []
    no_het_root = part_dir / "detect_no_hetatm"
    no_het_root.mkdir(parents=True, exist_ok=True)
    for sid in ("7YKV_IXK", "8QPL_F42", "8V2K_PLI", "9FPP_F42", "9KN2_RDF"):
        pdb_id, ccd = sid.split("_", 1)
        pdb_files = sorted((mol2_gated / sid / "build").glob("*complex.pdb"))
        res = {"system": sid, "pdb_exists": bool(pdb_files)}
        if pdb_files:
            chain_l_keys = sorted({
                (ln[17:20].strip(), ln[21].strip(), ln[22:26].strip())
                for ln in pdb_files[0].read_text(encoding="utf-8", errors="replace").splitlines()
                if ln.startswith("HETATM") and ln[21].strip() == "L"
            })
            res["chain_l_hetatm_keys"] = [list(k) for k in chain_l_keys]
            res["single_lig_chain_l"] = chain_l_keys == [("LIG", "L", "1")]
            try:
                het_det = detect_ligand_residue(pdb_files[0])
                res["with_hetatm_detect"] = list(het_det)
            except Exception as exc:
                res["with_hetatm_detect_error"] = f"{type(exc).__name__}: {exc}"

        # Build without --include-hetatm so receptor cofactors do not mask detect-ligand
        no_het_out = no_het_root / sid
        no_het_out.mkdir(parents=True, exist_ok=True)
        b_nohet = subprocess.run(
            [DOCK2MD_PY, "-m", "dock2md", "build",
             "-r", str(mol2_gated / sid / f"{pdb_id}_protein.pdb"),
             "-d", str(mol2_gated / sid / f"{sid}_ligand.sdf"),
             "-l", str(mol2_gated / sid / f"{ccd}_ideal.mol2"),
             "--engine", "generic", "--mode", "md", "--overwrite",
             "-o", str(no_het_out)],
            cwd=REPO_ROOT, env=_base_env(REPO_ROOT), capture_output=True, text=True,
        )
        res["no_hetatm_build_rc"] = b_nohet.returncode
        no_het_pdbs = sorted(no_het_out.glob("*complex.pdb"))
        if no_het_pdbs:
            resname, chain, resnum = detect_ligand_residue(no_het_pdbs[0])
            cli_r = subprocess.run(
                [DOCK2MD_PY, "-m", "dock2md", "detect-ligand", str(no_het_pdbs[0])],
                cwd=REPO_ROOT, env=_base_env(REPO_ROOT), capture_output=True, text=True,
            )
            res.update(
                resname=resname, chain=chain, resnum=resnum,
                cli_rc=cli_r.returncode, cli_out=cli_r.stdout.strip(),
            )
        detect_checks.append(res)

    # Check reconstruct-ligand CLI and load_reference_chemistry with UNITY_ATOM_ATTR .mol2 refs
    recon_checks = []
    for sid, ccd in (
        ("7Y9G_POP", "POP"),
        ("8JE4_PIS", "PIS"),
        ("8ELF_XP4", "XP4"),
        ("8G2L_NAJ", "NAJ"),
        ("8WDQ_IPD", "IPD"),
        ("8VCW_SAM", "SAM"),
    ):
        case_dir = part_dir / "reconstruct_checks" / sid
        case_dir.mkdir(parents=True, exist_ok=True)
        mol2_ref = mol2_refs / f"{ccd}_ideal.mol2"
        sdf_ref = mol2_refs / f"{ccd}_ideal.sdf"
        ref_mol_mol2 = load_reference_chemistry(mol2_ref)
        ref_mol_sdf = Chem.MolFromMolFile(str(sdf_ref), sanitize=True, removeHs=False)
        cpx_input = rmc.REGISTRY_DIR / sid / f"{sid}_complex_input.pdb"
        rec = {
            "system": sid,
            "ccd_id": ccd,
            "ref_q_mol2": Chem.GetFormalCharge(ref_mol_mol2),
            "ref_q_sdf": Chem.GetFormalCharge(ref_mol_sdf),
            "ref_inchi_match": Chem.MolToInchi(ref_mol_mol2) == Chem.MolToInchi(ref_mol_sdf),
            "ref_imp_h": sum(a.GetNumImplicitHs() for a in ref_mol_mol2.GetAtoms()),
        }
        if cpx_input.exists():
            out_sdf = case_dir / f"{sid}_reconstructed.sdf"
            r = subprocess.run(
                [DOCK2MD_PY, "-m", "dock2md", "reconstruct-ligand",
                 "-c", str(cpx_input), "-l", str(mol2_ref), "--ligand-resname", f"Z:{ccd}:1",
                 "-o", str(out_sdf)],
                cwd=REPO_ROOT, env=_base_env(REPO_ROOT), capture_output=True, text=True,
            )
            full_msg = r.stdout + "\n" + r.stderr
            out_q = out_inchi_ok = None
            if r.returncode == 0 and out_sdf.exists():
                out_mol = next(Chem.SDMolSupplier(str(out_sdf), removeHs=False))
                out_q = Chem.GetFormalCharge(out_mol)
                out_inchi_ok = Chem.MolToInchi(out_mol) == Chem.MolToInchi(ref_mol_sdf)
            rec.update(
                rc=r.returncode,
                exc_class=rmc._exc_class(full_msg) if r.returncode != 0 else "",
                out_q=out_q,
                out_inchi_match=out_inchi_ok,
            )
        recon_checks.append(rec)

    extra = {
        "analysis": json.loads(an_json.read_text()),
        "detect_ligand_checks": detect_checks,
        "reconstruct_ligand_checks": recon_checks,
    }
    (part_dir / "post_fix_n1_summary.json").write_text(json.dumps({
        "tree_sha": head,
        "summary_mol2": summary,
        "detect_ligand_checks": detect_checks,
        "reconstruct_ligand_checks": recon_checks,
        "n1_analysis_headlines": {
            "n_total": extra["analysis"]["n_total"],
            "n_converter_valid": extra["analysis"]["n_converter_valid"],
            "mol2_summary": extra["analysis"]["mol2_summary"],
            "mol2_summary_converter_valid": extra["analysis"]["mol2_summary_converter_valid"],
            "mol2_crashed_count": extra["analysis"]["mol2_crashed_count"],
            "sdf_crashed_count": extra["analysis"]["sdf_crashed_count"],
            "genuine_all": extra["analysis"]["genuine_all"],
            "paired_matrix_all": extra["analysis"]["paired_matrix_all"],
            "paired_matrix_converter_valid": extra["analysis"]["paired_matrix_converter_valid"],
            "discrepancies_count": len(extra["analysis"]["discrepancies_all"]),
            "discrepancies_converter_valid_count": sum(1 for d in extra["analysis"]["discrepancies_all"] if d["converter_valid"]),
            "mol2_completed_t4_orig_audit": extra["analysis"]["mol2_completed_t4_orig_audit"],
            "mol2_completed_conect_t4_audit": {
                k: v for k, v in extra["analysis"]["mol2_completed_conect_t4_audit"].items() if k != "flags"
            },
        },
    }, indent=2))
    return extra


def _descendants_from_ps(root_pid: int) -> list[int]:
    out = subprocess.run(["ps", "-A", "-o", "pid=,ppid="], capture_output=True, text=True, check=False).stdout
    children: dict[int, list[int]] = {}
    for ln in out.splitlines():
        parts = ln.split()
        if len(parts) == 2 and parts[0].isdigit() and parts[1].isdigit():
            children.setdefault(int(parts[1]), []).append(int(parts[0]))
    found, stack = [], list(children.get(root_pid, []))
    while stack:
        pid = stack.pop()
        found.append(pid)
        stack.extend(children.get(pid, []))
    return found


def _sigint_probe(worktree: Path, arm_dir: Path, lib: Path, *, workers: int = 4, timeout_wait: float = 120.0) -> dict:
    import run_mw_resume as rmw  # noqa: E402

    arm_dir.mkdir(parents=True, exist_ok=True)
    cfg = rmw.write_wf(arm_dir, lib, seed=101, workers=workers, poses=3, ranking=True)
    log_path = arm_dir / "sigint_run.log"
    log_f = open(log_path, "w", encoding="utf-8")
    t_launch = time.time()
    p = subprocess.Popen(
        [DOCK2MD_PY, "-m", "dock2md", "run", "--config", str(cfg)],
        cwd=arm_dir, env=_base_env(worktree), stdout=log_f, stderr=log_f, start_new_session=True,
    )
    rows_now = 0
    deadline = time.monotonic() + 300.0
    while p.poll() is None and time.monotonic() < deadline:
        rows_now = rmw.summary_rows(arm_dir / "out")
        if rows_now >= 1:
            break
        time.sleep(0.1)

    t_sig = time.monotonic()
    os.kill(p.pid, signal.SIGINT)
    timed_out = False
    try:
        rc = p.wait(timeout=timeout_wait)
    except subprocess.TimeoutExpired:
        timed_out = True
        rc = -999
    elapsed_after_sigint = round(time.monotonic() - t_sig, 2)
    survivors_before_cleanup = _descendants_from_ps(p.pid)
    # Also scan ps for any lingering dock2md/vina child started in this arm_dir workspace
    ps_all = subprocess.run(["ps", "-A", "-o", "pid=,ppid=,args="], capture_output=True, text=True).stdout
    lingering_vina_or_worker = [
        ln.strip() for ln in ps_all.splitlines()
        if str(arm_dir) in ln and not ln.strip().startswith(str(os.getpid()))
    ]
    if timed_out:
        try:
            os.killpg(os.getpgid(p.pid), signal.SIGKILL)
        except OSError:
            pass
        p.wait()
    log_f.close()
    rows_at_exit = rmw.summary_rows(arm_dir / "out")
    log_txt = log_path.read_text(encoding="utf-8", errors="replace")
    return {
        "worktree": str(worktree),
        "tree_sha": _git_info(worktree)[0],
        "workers": workers,
        "rows_when_sigint_sent": rows_now,
        "rows_at_exit": rows_at_exit,
        "elapsed_before_sigint_s": round(time.time() - t_launch, 2),
        "elapsed_after_sigint_s": elapsed_after_sigint,
        "timed_out_waiting_for_exit": timed_out,
        "returncode": rc,
        "outcome_interrupted": "DOCK2MD_OUTCOME: interrupted" in log_txt,
        "survivors_under_parent": survivors_before_cleanup,
        "lingering_workspace_procs": lingering_vina_or_worker,
    }


def run_part_sigint(out_dir: Path) -> dict:
    import run_B as rb  # noqa: E402
    import analyse_mw_resume as amw  # noqa: E402

    part_dir = out_dir / "sigint_resume"
    if part_dir.exists():
        shutil.rmtree(part_dir)
    part_dir.mkdir(parents=True, exist_ok=True)
    lib24, ids24 = rb.build_library(24, part_dir)

    pre = _sigint_probe(PRE_FIX_WORKTREE, part_dir / "pre_fix_fdd4786c", lib24, workers=4, timeout_wait=90.0)
    post = _sigint_probe(REPO_ROOT, part_dir / "post_fix_head", lib24, workers=4, timeout_wait=90.0)

    # Resume the post-fix SIGINT-interrupted workspace to completion and compare against W4_U1
    post_dir = part_dir / "post_fix_head"
    cfg = post_dir / "workflow.yaml"
    res_log = post_dir / "resume_after_sigint.log"
    t0 = time.time()
    r = subprocess.run(
        [DOCK2MD_PY, "-m", "dock2md", "run", "--config", str(cfg)],
        cwd=post_dir, env=_base_env(REPO_ROOT), capture_output=True, text=True, timeout=600,
    )
    res_log.write_text(r.stdout + "\n" + r.stderr)
    resume_wall = round(time.time() - t0, 2)
    cmp_w4 = amw.compare_run_outputs(BASELINE_W4_U1_OUT, post_dir / "out", len(ids24), include_ranking=True)
    prov_chk = amw.check_manifest_and_prov(post_dir / "out", expect_resume=True, expect_dock_only=False)

    payload = {
        "tree_sha": _git_info(REPO_ROOT)[0],
        "n_ligands": len(ids24),
        "pre_fix": pre,
        "post_fix": post,
        "post_fix_resume": {
            "rc": r.returncode,
            "wall_s": resume_wall,
            "compare_vs_w4_u1": cmp_w4,
            "manifest_and_provenance": prov_chk,
        },
    }
    (part_dir / "sigint_summary.json").write_text(json.dumps(payload, indent=2))
    return payload


def run_part_t3(out_dir: Path) -> dict:
    part_dir = out_dir / "t3_worked_example"
    ex_dir = part_dir / "protein-ligand-basic"
    if ex_dir.exists():
        shutil.rmtree(ex_dir)
    part_dir.mkdir(parents=True, exist_ok=True)
    shutil.copytree(REPO_ROOT / "examples" / "protein-ligand-basic", ex_dir)

    t0 = time.time()
    r = subprocess.run(
        [DOCK2MD_PY, "-m", "dock2md", "md", "run", "amber/project.yaml", "--threads", "8"],
        cwd=ex_dir, env=_base_env(REPO_ROOT), capture_output=True, text=True, timeout=3600,
    )
    (part_dir / "t3.log").write_text(r.stdout + "\n" + r.stderr)
    wall_s = round(time.time() - t0, 1)

    ws = ex_dir / "amber" / "run_output"
    cit_text = (ws / "CITATION.txt").read_text() if (ws / "CITATION.txt").exists() else ""
    prov_text = (ws / "PROVENANCE.md").read_text() if (ws / "PROVENANCE.md").exists() else ""
    mf = json.loads((ws / "run_manifest.json").read_text()) if (ws / "run_manifest.json").exists() else {}

    payload = {
        "tree_sha": _git_info(REPO_ROOT)[0],
        "rc": r.returncode,
        "wall_s": wall_s,
        "citation_txt": cit_text,
        "has_acpype_2023_10_27": "ACPYPE -- 2023.10.27" in cit_text,
        "has_ambertools_24_8": "AmberTools -- 24.8" in cit_text,
        "has_wrong_acpype_24_8": "ACPYPE -- 24.8" in cit_text,
        "has_meeko": "Meeko" in cit_text,
        "ligand_parameterization": ((mf.get("md_stage") or {}).get("ligand_parameterization")),
        "provenance_contains_ambertools_24_8": "AmberTools 24.8" in prov_text,
    }
    (part_dir / "t3_summary.json").write_text(json.dumps(payload, indent=2))
    return payload


def run_part_neg(out_dir: Path) -> dict:
    part_dir = out_dir / "neg_controls"
    if part_dir.exists():
        shutil.rmtree(part_dir)
    part_dir.mkdir(parents=True, exist_ok=True)
    out = {}
    for label, py, env_bin in (
        ("dock2md_rdkit2026", DOCK2MD_PY, PREFIX_ENV_BIN),
        ("dock2md_ci_rdkit2025", CI_PY, CI_ENV_BIN),
    ):
        sub = part_dir / label
        sub.mkdir(parents=True, exist_ok=True)
        env = _base_env(REPO_ROOT, py_env_bin=env_bin, extra_pypath=(REPO_ROOT / "validation", REPO_ROOT))
        r_py = subprocess.run(
            [py, "-m", "negative.runner", "--output-dir", str(sub / "py")],
            cwd=REPO_ROOT / "validation", env=env, capture_output=True, text=True, timeout=600,
        )
        (sub / "py.log").write_text(r_py.stdout + "\n" + r_py.stderr)
        r_cli = subprocess.run(
            [py, str(REPO_ROOT / "validation" / "negative_cli" / "run_negative_cli.py"),
             "--out-dir", str(sub / "cli")],
            cwd=REPO_ROOT, env=env, capture_output=True, text=True, timeout=600,
        )
        (sub / "cli.log").write_text(r_cli.stdout + "\n" + r_cli.stderr)
        out[label] = {
            "py_rc": r_py.returncode,
            "py_summary": json.loads((sub / "py" / "aggregate.json").read_text()) if (sub / "py" / "aggregate.json").exists() else None,
            "cli_rc": r_cli.returncode,
            "cli_summary": json.loads((sub / "cli" / "negative_cli_results.json").read_text()) if (sub / "cli" / "negative_cli_results.json").exists() else None,
        }
    (part_dir / "neg_summary.json").write_text(json.dumps(out, indent=2))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--part", choices=("all", "n1", "sigint", "t3", "neg"), default="all")
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()

    head = _verify_clean_repo()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    summary = {"tree_sha": head, "part": args.part}
    if args.part in ("all", "n1"):
        summary["n1"] = run_part_n1(args.out_dir, args.workers)["detect_ligand_checks"]
    if args.part in ("all", "sigint"):
        summary["sigint"] = run_part_sigint(args.out_dir)
    if args.part in ("all", "neg"):
        summary["neg"] = run_part_neg(args.out_dir)
    if args.part in ("all", "t3"):
        summary["t3"] = run_part_t3(args.out_dir)
    print(json.dumps({"tree_sha": head, "completed_part": args.part}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
