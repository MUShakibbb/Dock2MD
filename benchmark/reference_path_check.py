"""
benchmark/reference_path_check.py

DD-232's reference-path consistency check (issue #174), the prerequisite
`run_experiment_b.py --evaluate` refuses to run without.

For each frozen target, the crystal reference pose is processed twice:

  A. as the REFERENCE: `dock2md rank` resolves the production config's
     `reference_compound.pose` (the crystal SDF) against the target's
     receptor through `reference_resolution` -- exactly as the real run will;
  B. as a LIBRARY MEMBER: the same pose is written the way the library's own
     poses are (a Vina-output PDBQT prepared by the package's Meeko step, with
     the library's REFLIG chemistry companion) and put through the target's
     own recorded `dock2md screen` invocation, with only --docking,
     --ligand-dir and -o substituted.

`rank` then reports that member's `fingerprint_similarity` against the
reference -- the same Jaccard the evaluator uses. DD-232 requires 1.0
exactly: the two paths are given identical coordinates, so anything else is
a pipeline fault and voids the target. The threshold is not configurable.

    python benchmark/reference_path_check.py [--targets thrombin ...] \\
        --out reference_path_check.json [--work-dir DIR]

Writes the flat {target: jaccard} JSON that --reference-path-check reads,
plus `<out>.details.json` with every command, return code and row. A target
whose check cannot be completed is recorded with jaccard null and a reason,
and is absent from the flat JSON, so --evaluate refuses it rather than
assuming it passed.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


B = _load("run_experiment_b")
A = B.A

PRODUCTION_TEMPLATE = REPO / "benchmark" / "configs" / "experiment_b" / "dock2md_production.yaml"
MEMBER_ID = B.REFERENCE_ID  # "REFLIG": the member carries the library's own identity


def _git_commit() -> str | None:
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True,
                              cwd=REPO, check=True).stdout.strip()
    except Exception:
        return None


def recorded_screen_argv(target_dir: Path) -> list[str]:
    """The target's own `screen` invocation, from the frozen run manifest."""
    from dock2md.run_manifest import split_command_line

    manifest = json.loads((target_dir / "screen_out" / "run_manifest.json").read_text(encoding="utf-8"))
    parts = split_command_line(manifest["provenance"]["command_line"])
    if "screen" not in parts:
        raise RuntimeError(f"{target_dir}: recorded command line is not a screen run: {parts!r}")
    return parts[parts.index("screen"):]


def substitute(argv: list[str], replacements: dict[str, str]) -> list[str]:
    """Replace the value of each named flag; every flag must be present."""
    out = list(argv)
    for flag, value in replacements.items():
        if flag not in out:
            raise RuntimeError(f"recorded screen command has no {flag}: {argv!r}")
        out[out.index(flag) + 1] = value
    return out


def write_member_pose(crystal_sdf: Path, out_pdbqt: Path) -> None:
    """
    The crystal pose in the library's pose format: the package's own Meeko
    preparation (the step that produced every library ligand's PDBQT), framed
    as Vina output. The score is 0.0 and marked as such; similarity does not
    read it.
    """
    from dock2md.docking_runner import _meeko_prepare_ligand_pdbqt

    prepared = out_pdbqt.with_suffix(".meeko.pdbqt")
    _meeko_prepare_ligand_pdbqt(crystal_sdf, prepared)
    body = prepared.read_text(encoding="utf-8")
    out_pdbqt.write_text(
        "MODEL 1\n"
        "REMARK VINA RESULT:     0.000      0.000      0.000\n"
        "REMARK DD-232 reference-path check: crystal pose, not docked; score is a placeholder\n"
        + body.rstrip("\n") + "\nENDMDL\n",
        encoding="utf-8",
    )
    prepared.unlink()


def _run(cmd: list[str], log: list) -> subprocess.CompletedProcess:
    r = subprocess.run(cmd, capture_output=True, text=True)
    log.append({"cmd": cmd, "returncode": r.returncode,
                "stderr_tail": (r.stderr or "")[-1500:]})
    return r


def check_target(campaign_root: Path, target: str, work: Path) -> dict:
    td = campaign_root / target
    log: list = []
    result = {"target": target, "jaccard": None, "reason": None, "commands": log}
    try:
        crystal = td / f"{target}_ref.sdf"
        companion = td / "ligands" / f"{MEMBER_ID}.sdf"
        receptor = A.extract_receptor_path(td)
        for p in (crystal, companion):
            if not p.exists():
                raise RuntimeError(f"missing {p}")

        docking = work / "docking"; ligands = work / "ligands"; screen_out = work / "screen_out"
        docking.mkdir(parents=True); ligands.mkdir()
        write_member_pose(crystal, docking / f"{MEMBER_ID}.pdbqt")
        shutil.copy(companion, ligands / f"{MEMBER_ID}.sdf")

        argv = substitute(recorded_screen_argv(td), {
            "--docking": str(docking), "--ligand-dir": str(ligands), "-o": str(screen_out),
        })
        r = _run(["dock2md", *argv], log)
        interactions = screen_out / "interactions.csv"
        if r.returncode != 0 or not interactions.exists():
            raise RuntimeError("library-path screen of the crystal pose failed")

        cfg = work / "dock2md_production.yaml"
        B.instantiate_config(PRODUCTION_TEMPLATE, crystal, cfg)
        ranking = work / "final_ranking.csv"
        r = _run(B.rank_command(cfg, interactions, ranking, receptor), log)
        if r.returncode != 0 or not ranking.exists():
            raise RuntimeError("rank against the resolved reference failed")

        with ranking.open(newline="", encoding="utf-8") as fh:
            rows = [row for row in csv.DictReader(fh) if row.get("compound_id") == MEMBER_ID]
        if len(rows) != 1:
            raise RuntimeError(f"expected one {MEMBER_ID} row in {ranking}, found {len(rows)}")
        result["row"] = rows[0]
        result["jaccard"] = float(rows[0]["fingerprint_similarity"])
        result["receptor"] = str(receptor)
    except Exception as exc:  # recorded, never assumed to pass
        result["reason"] = f"{type(exc).__name__}: {exc}"
    result["void"] = result["jaccard"] != 1.0
    return result


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--campaign-root", type=Path, default=B.DEFAULT_CAMPAIGN_ROOT)
    p.add_argument("--targets", nargs="*", default=None,
                   help="default: the frozen full_screen_pool, as run_experiment_b.py uses")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--work-dir", type=Path, default=None,
                   help="kept for inspection when given; a temporary directory otherwise")
    args = p.parse_args(argv)

    root = args.campaign_root.resolve()
    # Same default as run_experiment_b.py: the frozen pool, not "whatever
    # directories are complete", so the two cover the same targets.
    requested = tuple(args.targets) if args.targets else tuple(A.load_default_targets(root))
    targets = A.discover_targets(root, requested)
    if not targets:
        print("REFUSED: no target with a complete frozen set.", file=sys.stderr)
        return 2

    base = args.work_dir or Path(tempfile.mkdtemp(prefix="dd232_refpath_"))
    details = []
    for t in targets:
        res = check_target(root, t, base / t)
        details.append(res)
        status = "PASS" if res["jaccard"] == 1.0 else ("VOID" if res["jaccard"] is not None else "ERROR")
        print(f"{t}: {status} jaccard={res['jaccard']}" + (f" ({res['reason']})" if res["reason"] else ""))

    flat = {d["target"]: d["jaccard"] for d in details if d["jaccard"] is not None}
    args.out.write_text(json.dumps(flat, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    Path(str(args.out) + ".details.json").write_text(json.dumps({
        "check": "DD-232 reference-path consistency", "threshold": 1.0,
        "dock2md_commit": _git_commit(), "campaign_root": str(root),
        "production_template": str(PRODUCTION_TEMPLATE), "targets": details,
    }, indent=1, default=str) + "\n", encoding="utf-8")
    n_pass = sum(1 for d in details if d["jaccard"] == 1.0)
    print(f"{n_pass}/{len(details)} targets pass; wrote {args.out}")
    return 0 if n_pass == len(details) else 1


if __name__ == "__main__":
    raise SystemExit(main())
