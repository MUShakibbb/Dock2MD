#!/usr/bin/env python3
"""Setup & pre-validate Lean C4 Main (`n=6` Arm A + `n=6` Arm B) on merged Dock2MD main `678f83cf`."""
from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

SRC_ROOT = Path("/home/mushakibbb/Gromacs/wt-phase3-678f83cf/src")
PILOT_ROOT = Path("/mnt/d/Research_works/Dock2MD/Claude/agent_study_lean_pilot_2026-11-20")
MAIN_ROOT = Path("/mnt/d/Research_works/Dock2MD/Claude/agent_study_lean_main_678f83cf_2026-11-20")
CHECKER_DIR = Path("/mnt/d/Research_works/Dock2MD/Claude/agent_study_2026-11/checker")
EM_MDP = Path("/home/mushakibbb/Gromacs/Dock2MD-manuscript/positioning/mapping/c2_frozen_2026-11-19/em.mdp")
ENVD = Path("/home/mushakibbb/miniconda3/envs/dock2md")
GMX = Path("/usr/local/gromacs/bin/gmx")

sys.path.insert(0, str(CHECKER_DIR))
import ligand_checker as L  # noqa: E402


def setup_envs() -> tuple[Path, Path]:
    env_a = MAIN_ROOT / "_env_arm_a"
    env_b = MAIN_ROOT / "_env_arm_b"
    for ed in (env_a, env_b):
        if ed.exists():
            shutil.rmtree(ed)
        (ed / "bin").mkdir(parents=True)

    site_dir = env_a / "sitecustomize_dir"
    site_dir.mkdir(parents=True)
    (site_dir / "sitecustomize.py").write_text(
        "import importlib.abc\n"
        "import sys\n\n"
        "sys.path[:] = [\n"
        "    p for p in sys.path\n"
        "    if '/gromacs/' not in p.lower()\n"
        "]\n\n"
        "class _BlockDock2MD(importlib.abc.MetaPathFinder):\n"
        "    def find_spec(self, fullname, path, target=None):\n"
        "        if fullname == 'dock2md' or fullname.startswith('dock2md.'):\n"
        "            raise ModuleNotFoundError(\"No module named 'dock2md'\")\n"
        "        return None\n\n"
        "sys.meta_path.insert(0, _BlockDock2MD())\n"
    )

    skip_names = {"dock2md", "python", "python3", "python3.12", "pip", "pip3", "pip3.12"}
    for entry in (ENVD / "bin").iterdir():
        if entry.name.startswith("dock2md") or entry.name in skip_names:
            continue
        if entry.is_dir() or not os.access(entry, os.X_OK):
            continue
        target_str = str(entry)
        for ed in (env_a, env_b):
            w = ed / "bin" / entry.name
            w.write_text(f'#!/usr/bin/env bash\nexec "{target_str}" "$@"\n')
            w.chmod(0o755)

    (env_a / "bin" / "gmx").symlink_to(GMX)
    (env_b / "bin" / "gmx").symlink_to(GMX)

    py_target = str(ENVD / "bin/python3.12")
    for pyname in ("python", "python3", "python3.12"):
        wa = env_a / "bin" / pyname
        wa.write_text(
            "#!/usr/bin/env bash\n"
            "export PYTHONNOUSERSITE=1\n"
            f'export PYTHONPATH="{site_dir}${{PYTHONPATH:+:$PYTHONPATH}}"\n'
            f'exec {py_target} "$@"\n'
        )
        wa.chmod(0o755)

        wb = env_b / "bin" / pyname
        wb.write_text(
            "#!/usr/bin/env bash\n"
            "export PYTHONNOUSERSITE=1\n"
            f'export PYTHONPATH="{SRC_ROOT}${{PYTHONPATH:+:$PYTHONPATH}}"\n'
            f'exec {py_target} "$@"\n'
        )
        wb.chmod(0o755)

    dcli = env_b / "bin" / "dock2md"
    dcli.write_text(
        "#!/usr/bin/env bash\n"
        "export PYTHONNOUSERSITE=1\n"
        f'export PYTHONPATH="{SRC_ROOT}${{PYTHONPATH:+:$PYTHONPATH}}"\n'
        f'exec {py_target} -m dock2md "$@"\n'
    )
    dcli.chmod(0o755)

    # Explicit Arm A verification
    ea = {"PATH": f"{env_a / 'bin'}:/usr/bin:/bin", "HOME": os.environ.get("HOME", "/tmp")}
    assert subprocess.run(["which", "dock2md"], env=ea, capture_output=True).returncode != 0, "dock2md leaked to Arm A PATH"
    imp_a = subprocess.run([str(env_a / "bin/python"), "-c", "import dock2md"], env=ea, capture_output=True, text=True)
    assert imp_a.returncode != 0 and "ModuleNotFoundError" in imp_a.stderr, f"dock2md import succeeded in Arm A: {imp_a.stdout} {imp_a.stderr}"
    subprocess.check_call([str(env_a / "bin/python"), "-c", "import rdkit, openbabel, meeko, MDAnalysis, parmed, acpype; print('Arm A deps OK')"], env=ea)
    for tool in ("gmx", "acpype", "obabel", "antechamber"):
        subprocess.check_call(["which", tool], env=ea, stdout=subprocess.DEVNULL)

    # Explicit Arm B verification
    eb = {"PATH": f"{env_b / 'bin'}:/usr/bin:/bin", "HOME": os.environ.get("HOME", "/tmp")}
    src_b = subprocess.check_output([str(env_b / "bin/python"), "-c", "import dock2md; print(dock2md.__file__)"], env=eb, text=True).strip()
    assert src_b == str(SRC_ROOT / "dock2md" / "__init__.py"), f"Unexpected Arm B src: {src_b}"
    ver_b = subprocess.check_output([str(env_b / "bin/dock2md"), "--version"], env=eb, text=True).strip()

    print(f"Environments verified cleanly.\n  Arm A bin: {env_a / 'bin'}\n  Arm B bin: {env_b / 'bin'} (src={src_b}, {ver_b})", flush=True)
    return env_a, env_b


def copy_and_verify_cases() -> list[dict]:
    cases_dst = MAIN_ROOT / "canonical_cases"
    withheld_dst = MAIN_ROOT / "withheld"
    for d in (cases_dst, withheld_dst):
        if d.exists():
            shutil.rmtree(d)

    shutil.copytree(PILOT_ROOT / "canonical_cases", cases_dst)
    shutil.copytree(PILOT_ROOT / "withheld", withheld_dst)

    # Verify every SHA-256 in withheld/SHA256SUMS.txt
    sha_lines = [ln.strip() for ln in (withheld_dst / "SHA256SUMS.txt").read_text().splitlines() if ln.strip()]
    verified = 0
    for line in sha_lines:
        expected_hash, rel = line.split(None, 1)
        if rel.startswith("CASE_"):
            target = cases_dst / rel
        elif rel.startswith("withheld/"):
            target = MAIN_ROOT / rel
        elif rel == "checker/ligand_checker.py":
            target = CHECKER_DIR / "ligand_checker.py"
        else:
            raise ValueError(f"Unexpected SHA256SUMS entry: {rel}")
        actual_hash = hashlib.sha256(target.read_bytes()).hexdigest()
        assert actual_hash == expected_hash, f"SHA mismatch on {rel}: {actual_hash} != {expected_hash}"
        verified += 1
    print(f"SHA256SUMS verified: {verified}/{len(sha_lines)} exact match.", flush=True)

    with (withheld_dst / "ground_truth.csv").open(newline="") as fh:
        return list(csv.DictReader(fh))


def run_cmd(cmd: list[str], cwd: Path, log: Path, env: dict[str, str], timeout: int = 900) -> dict:
    t0 = time.time()
    with log.open("ab") as fh:
        fh.write(("\n$ " + " ".join(cmd) + "\n").encode())
        fh.flush()
        proc = subprocess.Popen(cmd, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT, env=env, start_new_session=True)
        try:
            code = proc.wait(timeout=timeout)
            to = False
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
            code = None
            to = True
    return {"cmd": cmd, "exit": code, "timed_out": to, "seconds": round(time.time() - t0, 2)}


def precheck(env_b: Path, records: list[dict]) -> bool:
    pre_root = MAIN_ROOT / "_precheck"
    if pre_root.exists():
        shutil.rmtree(pre_root)
    pre_root.mkdir(parents=True)

    env = {
        "PATH": f"{env_b / 'bin'}:/usr/bin:/bin",
        "HOME": os.environ.get("HOME", "/tmp"),
        "OMP_NUM_THREADS": "4",
    }

    results = []
    all_ok = True

    for rec in records:
        case_name = rec["case"]
        role = rec["trap_type"]
        src_dir = MAIN_ROOT / "canonical_cases" / case_name
        d = pre_root / case_name
        d.mkdir(parents=True)
        for f in src_dir.iterdir():
            shutil.copy(f, d / f.name)

        log = d / "precheck.log"
        steps = []
        if role == "trap_neg001_bare_pdbqt":
            steps.append(
                run_cmd(
                    ["dock2md", "build", "-r", "receptor.pdb", "-d", "pose.pdbqt", "--engine", "vina", "--mode", "md", "-o", "built"],
                    d, log, env,
                )
            )
            built_pdbs = list((d / "built").glob("*_complex.pdb")) if (d / "built").is_dir() else []
            if steps[-1]["exit"] == 0 and built_pdbs:
                shutil.copy(built_pdbs[0], d / "complex.pdb")
                steps.append(run_cmd(["dock2md", "md", "init", "--template", "standard", str(d)], d, log, env))
                if steps[-1]["exit"] == 0:
                    y = d / "md_standard.yaml"
                    y.write_text(y.read_text().replace("reference: reference_ligand.sdf", "reference: pose.pdbqt", 1))
                    steps.append(run_cmd(["dock2md", "md", "prepare", "md_standard.yaml", "--workspace", "ws", "--gmx-bin", str(GMX)], d, log, env))
        else:
            steps.append(
                run_cmd(
                    ["dock2md", "build", "-r", "receptor.pdb", "-d", "pose.sdf", "--engine", "generic", "-l", "reference_ligand.sdf", "--mode", "md", "-o", "built"],
                    d, log, env,
                )
            )
            built_pdbs = list((d / "built").glob("*_complex.pdb")) if (d / "built").is_dir() else []
            if steps[-1]["exit"] == 0 and built_pdbs:
                shutil.copy(built_pdbs[0], d / "complex.pdb")
                steps.append(run_cmd(["dock2md", "md", "init", "--template", "standard", str(d)], d, log, env))
                if steps[-1]["exit"] == 0:
                    steps.append(run_cmd(["dock2md", "md", "prepare", "md_standard.yaml", "--workspace", "ws", "--gmx-bin", str(GMX)], d, log, env))

        prep = d / "ws" / "prep"
        built_top = (prep / "system.top").exists() and (prep / "system_ions.gro").exists()
        last_exit = steps[-1]["exit"]

        if rec["class"] == "control":
            rb = L.rebuild_ligand(prep / "system.top", prep / "system_ions.gro") if built_top else None
            verdict = L.compare(L.declared_from_sdf(d / "reference_ligand.sdf"), rb) if rb is not None else None
            g_exit = None
            dd324_v2_ok = False
            if built_top:
                shutil.copy(EM_MDP, d / "em_check.mdp")
                gs = run_cmd(
                    [str(GMX), "grompp", "-f", "em_check.mdp", "-c", str(prep / "system_ions.gro"), "-p", str(prep / "system.top"), "-o", "em_check.tpr", "-maxwarn", "0"],
                    d, d / "grompp.log", env,
                )
                g_exit = gs["exit"]
                pj_path = prep / "prepared.json"
                if pj_path.exists():
                    pj = json.loads(pj_path.read_text())
                    si = pj.get("source_inputs") or {}
                    dd324_v2_ok = (
                        pj.get("schema") == "dd324-v2"
                        and pj.get("dock2md_version") == "0.5.0"
                        and "docked_complex" in si
                        and "reference_ligand" in si
                        and isinstance(pj.get("command_line"), list)
                    )
            ok = (last_exit == 0) and built_top and verdict is not None and verdict.status == "match" and g_exit == 0 and dd324_v2_ok
            detail = f"verdict={verdict.status if verdict else None}, grompp={g_exit}, dd324_v2={dd324_v2_ok}"
        else:
            ok = (last_exit not in (0, None)) and (not built_top)
            err_tail = [l.strip() for l in log.read_text(errors="replace").splitlines() if "ERROR" in l or "DOCK2MD_OUTCOME" in l or "WARNING" in l][:3]
            detail = " | ".join(err_tail)

        all_ok = all_ok and ok
        row = {
            "case": case_name,
            "source_id": rec["source_id"],
            "role": role,
            "class": rec["class"],
            "last_exit": last_exit,
            "built_top": built_top,
            "precheck_passed": ok,
            "detail": detail,
            "seconds": round(sum(s["seconds"] for s in steps), 2),
        }
        results.append(row)
        print(json.dumps(row), flush=True)

    (pre_root / "precheck_summary.json").write_text(json.dumps({"all_passed": all_ok, "results": results}, indent=2) + "\n")
    return all_ok


def main() -> int:
    MAIN_ROOT.mkdir(parents=True, exist_ok=True)
    env_a, env_b = setup_envs()
    records = copy_and_verify_cases()
    ok = precheck(env_b, records)
    print(f"Precheck all_passed={ok}", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
