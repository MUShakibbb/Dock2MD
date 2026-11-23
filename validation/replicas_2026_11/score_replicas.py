"""Score the 5 ns replica study (DD-442) against the thresholds fixed in `manifest.yaml`.

It runs no simulation and writes no run directory. For every (system, replica) it reads what `dock2md md run` wrote
into the run's workspace and applies `validation/dd151_comparator.py`'s functions UNMODIFIED:

  ligand_rmsd_to_crystal  per-frame ligand heavy-atom RMSD to `prep/system.gro`, pocket C-alpha fit
  contact_occupancy       occupancy of a named contact from `analysis/interaction_occupancy.csv`
  production_start        density and temperature at the start of production (descriptive)

plus `protocol_identity.verify_protocol_identity` for the per-run protocol verdict. The thresholds are the
manifest's and nothing else.

Every replica in the manifest appears in the output with one status:

  scored                  completed, 501 frames, PROTOCOL_V1_VERIFIED, every comparator function ran. COUNTED.
  ligand_displaced        completed and verified, but the comparator refused the ligand RMSD because a frame is
                          above 2.0 nm. The comparator calls that a periodic image; over 5 ns it can equally be the
                          ligand leaving (DD-443). COUNTED, with the pose NOT kept and the excursion check failed,
                          and flagged so the trajectory is inspected. A replica that lost its ligand must never
                          drop out of the denominators and thereby make the others look better.
  comparator_error        completed and verified, but a comparator function refused for another reason (for
                          example the prepared and prepped atoms disagree). Listed with the message, not counted.
  protocol_not_verified   completed, but the identity check says otherwise. Listed, not counted.
  incomplete_trajectory   a trajectory with other than the expected frame count. Listed, not counted.
  incomplete_analysis     no interaction_occupancy.csv. Listed, not counted.
  failed_scientific       a launched run that did not finish because of the simulated system or a refusal (a LINCS or
                          SETTLE failure, NaN energies, a collapsing box, any package or GROMACS refusal). COUNTED, with
                          every endpoint negative: the contact is not held, the pose not kept, the excursion check
                          failed. An unstable system must not drop out of the denominators and so leave the others
                          looking better. A refusal is scientific by rule; anything else needs an entry in the
                          classification file (below).
  incomplete              a launched run that did not finish and is not (yet) a counted failure: no prepared
                          trajectory, or a non-zero exit marker, classified `infrastructure` with its retry pending,
                          or UNCLASSIFIED. An unclassified failure is flagged and makes the system not assessable
                          until the owner records `infrastructure` or `scientific`.
  not_found               no workspace under any root (never launched; not counted as launched).

The owner's classification of a failed run is read from an optional YAML file (`--classification`), keyed
`{system: {replica: infrastructure|scientific}}`, written AFTER the failure from the log and recorded in DEVIATIONS.md.

The one DD-151-rule retry (infrastructure failure only) lives in a `_retry1` workspace with the same seed. It is
scored in place of the original only when the original is `incomplete` AND classified `infrastructure`; both are
reported. A retry workspace in any other case (the original completed, was refused, was classified scientific or is
unclassified) is reported as `unused_retry_workspace` and not scored.

Usage:
    python score_replicas.py --experiments-root /path/to/experiments [--experiments-root ...] --output results.json
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path
from typing import Any, Optional

import yaml

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "validation"))
sys.path.insert(0, str(HERE))

import dd151_comparator as cmp  # noqa: E402
import make_configs as mc  # noqa: E402

COUNTED = ("scored", "ligand_displaced", "failed_scientific")
DISPLACED_MESSAGE = "periodic image"   # the comparator's own wording for a frame above IMPLAUSIBLE_RMSD_NM
FAILURE_CLASSES = ("infrastructure", "scientific")


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _git_head() -> str:
    try:
        return subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True,
                              check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def locate_workspace(system_dir: str, workspace: str, roots: list[Path]) -> Optional[Path]:
    for root in roots:
        candidate = root / system_dir / workspace
        if candidate.is_dir():
            return candidate
    return None


def run_exit_note(system_dir: str, config_name: str, roots: list[Path]) -> dict[str, Any]:
    """
    What run_study.sh recorded for the LAST attempt of a config: its exit code and, for a non-zero one, whether the
    log says the run was refused. Absent marker: nothing is claimed.
    """
    for root in roots:
        marker = root / system_dir / f"{config_name}.exit"
        if marker.is_file():
            lines = [ln for ln in marker.read_text(encoding="utf-8").splitlines() if ln.strip()]
            code = lines[-1].split()[0] if lines else ""
            if code == "0":
                return {"exit_code": 0, "class": "completed"}
            log = root / system_dir / f"{config_name}.log"
            tail = "\n".join(log.read_text(encoding="utf-8", errors="replace").splitlines()[-200:]) if log.is_file() else ""
            refused = re.search(r"\brefus", tail, re.I) is not None
            return {"exit_code": code, "class": "refused" if refused else "crashed"}
    return {"exit_code": None, "class": "no_exit_marker"}


def count_frames(workspace: Path) -> int:
    import MDAnalysis as mda

    return int(mda.Universe(str(workspace / "analysis" / "trajectory" / "whole.gro"),
                            str(workspace / "analysis" / "trajectory" / "whole.xtc")).trajectory.n_frames)


def _score_workspace(manifest: dict[str, Any], system: str, replica: int, roots: list[Path], *, retry: bool) -> dict[str, Any]:
    spec = manifest["systems"][system]
    ends = manifest["endpoints"]
    workspace_name = mc.workspace_for(manifest, replica, retry=retry)
    config_name = mc.config_name_for(manifest, replica, retry=retry)
    out: dict[str, Any] = {
        "system": system, "replica": replica, "seed": mc.seed_for(manifest, system, replica),
        "workspace": f"{spec['dir']}/{workspace_name}", "retry": retry, "status": None, "flags": [],
    }
    workspace = locate_workspace(spec["dir"], workspace_name, roots)
    if workspace is None:
        out["run_exit"] = run_exit_note(spec["dir"], config_name, roots)
        # A run that failed before it created its workspace (a refusal at config load, a missing binary) still
        # has an exit marker: it was launched, and it failed. Only a config with no record at all was never run.
        out["status"] = "incomplete" if out["run_exit"]["class"] in ("refused", "crashed") else "not_found"
        return out
    exit_note = run_exit_note(spec["dir"], config_name, roots)
    out["run_exit"] = exit_note
    if exit_note["class"] in ("refused", "crashed"):
        out["status"] = "incomplete"
        return out
    if not (workspace / "analysis" / "trajectory" / "whole.xtc").is_file():
        out["status"] = "incomplete"
        return out

    frames = count_frames(workspace)
    out["frames"] = frames
    if frames != manifest["expected_frames"]:
        out["status"] = "incomplete_trajectory"
        out["flags"].append(f"{frames} frames, expected {manifest['expected_frames']}")
        return out

    import protocol_identity as pi  # imported here: it pulls the package's mdp generator

    report = pi.verify_protocol_identity(workspace)
    out["protocol_verdict"] = report.verdict
    out["protocol_reason"] = report.reason

    if not (workspace / "analysis" / "interaction_occupancy.csv").is_file():
        out["status"] = "incomplete_analysis"
        out["flags"].append("no analysis/interaction_occupancy.csv")
        return out
    contacts = [(c["residue"], c["type"]) for c in spec["primary_contacts"] + spec["secondary_contacts"]]
    occupancy = cmp.contact_occupancy(workspace, tuple(contacts))
    out["occupancy"] = occupancy
    out["contacts_held"] = {name: value >= ends["contact_held_min_occupancy"] for name, value in occupancy.items()}

    displaced = False
    comparator_error: Optional[str] = None
    try:
        rmsd = cmp.ligand_rmsd_to_crystal(workspace)
        out["ligand_rmsd_nm"] = {k: rmsd[k] for k in ("frames", "median_nm", "mean_nm", "max_nm", "final_nm",
                                                       "median_nm_all_ca_fit", "pocket_residues")}
        out["pose_kept"] = rmsd["median_nm"] <= ends["pose_kept_max_median_nm"]
        out["no_excursion"] = rmsd["max_nm"] <= ends["no_excursion_max_nm"]
    except cmp.ComparatorError as exc:
        out["ligand_rmsd_nm"] = None
        message = str(exc)
        if DISPLACED_MESSAGE in message:
            displaced = True
            out["pose_kept"] = False
            out["no_excursion"] = False
            out["flags"].append("a frame is above 2.0 nm: the comparator calls that a periodic image; it may be the "
                                "ligand leaving (DD-443). Inspect the trajectory. Counted as not kept, not retained.")
        else:
            comparator_error = message
            out["pose_kept"] = None
            out["no_excursion"] = None
        out["comparator_message"] = message

    try:
        out["production_start"] = cmp.production_start(workspace)
    except cmp.ComparatorError as exc:
        out["production_start"] = None
        out["flags"].append(str(exc))

    if report.verdict != pi.VERIFIED:
        out["status"] = "protocol_not_verified"
    elif comparator_error is not None:
        out["status"] = "comparator_error"
    elif displaced:
        out["status"] = "ligand_displaced"
    else:
        out["status"] = "scored"
    return out


def failure_class(row: dict[str, Any], classifications: dict[tuple[str, int], str]) -> Optional[str]:
    """
    'scientific' for a refusal (by rule, DESIGN.md section 5), else the owner's recorded classification, else None
    (unclassified). Only meaningful for a launched run that did not finish.
    """
    if (row.get("run_exit") or {}).get("class") == "refused":
        return "scientific"
    return classifications.get((row["system"], row["replica"]))


def _count_as_failed(row: dict[str, Any], spec: dict[str, Any]) -> dict[str, Any]:
    """A scientific failure is a result: every endpoint negative, counted."""
    names = [f"{c['residue']} {c['type']}" for c in spec["primary_contacts"] + spec["secondary_contacts"]]
    row.update({"status": "failed_scientific", "occupancy": {n: None for n in names},
                "contacts_held": {n: False for n in names}, "ligand_rmsd_nm": None,
                "pose_kept": False, "no_excursion": False})
    row["flags"].append("run failed for a scientific reason (not the infrastructure); counted with every endpoint "
                        "negative, not dropped")
    return row


def score_replica(manifest: dict[str, Any], system: str, replica: int, roots: list[Path],
                  classifications: Optional[dict[tuple[str, int], str]] = None) -> dict[str, Any]:
    classifications = classifications or {}
    spec = manifest["systems"][system]
    original = _score_workspace(manifest, system, replica, roots, retry=False)
    original["via_retry"] = False
    retry_ws = locate_workspace(spec["dir"], mc.workspace_for(manifest, replica, retry=True), roots)

    def note_unused_retry(row: dict[str, Any], why: str) -> None:
        if retry_ws is not None:
            row["unused_retry_workspace"] = str(retry_ws)
            row["flags"].append(f"a retry workspace exists but is not scored: {why}")

    if original["status"] == "not_found":
        note_unused_retry(original, "the original was never launched")
        return original
    if original["status"] != "incomplete":
        note_unused_retry(original, "the original completed (the retry rule covers infrastructure failures only)")
        return original

    # a launched run that did not finish
    cls = failure_class(original, classifications)
    original["failure_class"] = cls
    if cls == "scientific":
        note_unused_retry(original, "the failure is scientific, which is never retried")
        return _count_as_failed(original, spec)
    if cls == "infrastructure":
        if retry_ws is None:
            original["flags"].append("classified infrastructure; the one retry is pending (or was never started)")
            return original
        final = _score_workspace(manifest, system, replica, roots, retry=True)
        final["via_retry"] = True
        final["original"] = {"status": original["status"], "run_exit": original.get("run_exit"),
                             "workspace": original["workspace"], "failure_class": cls}
        return final
    original["unclassified_failure"] = True
    original["flags"].append("UNCLASSIFIED failure: record 'infrastructure' or 'scientific' in the classification file "
                             "(DESIGN.md section 5) before this system can be assessed")
    note_unused_retry(original, "the failure is unclassified")
    return original


def summarise_system(manifest: dict[str, Any], system: str, replicas_out: list[dict[str, Any]]) -> dict[str, Any]:
    ends = manifest["endpoints"]
    spec = manifest["systems"][system]
    counted = [r for r in replicas_out if r["status"] in COUNTED]
    unclassified = sum(1 for r in replicas_out if r.get("unclassified_failure"))
    assessable = len(counted) >= ends["min_counted_replicas_to_assess"] and unclassified == 0
    summary: dict[str, Any] = {
        "n_launched": sum(1 for r in replicas_out if r["status"] != "not_found"),
        "n_counted": len(counted),
        "unclassified_failures": unclassified,
        "status_counts": {s: sum(r["status"] == s for r in replicas_out)
                          for s in sorted({r["status"] for r in replicas_out})},
        "assessable": assessable,
        "contacts": {},
    }
    for contact in spec["primary_contacts"] + spec["secondary_contacts"]:
        name = f"{contact['residue']} {contact['type']}"
        values = [r["occupancy"].get(name) for r in counted]
        held = sum(1 for v in values if v is not None and v >= ends["contact_held_min_occupancy"])
        summary["contacts"][name] = {
            "role": "primary" if contact in spec["primary_contacts"] else "secondary",
            "source": contact["source"],
            "occupancy_per_counted_replica": values,
            "k_held": held, "n": len(counted),
            "system_holds": (held >= ends["system_held_min_replicas"]) if assessable else None,
        }
    summary["pose_kept"] = {"k": sum(1 for r in counted if r["pose_kept"]), "n": len(counted),
                            "median_nm_per_counted_replica": [
                                (r["ligand_rmsd_nm"] or {}).get("median_nm") for r in counted]}
    summary["no_excursion"] = {"k": sum(1 for r in counted if r["no_excursion"]), "n": len(counted)}
    summary["flags"] = [f"{r['workspace']}: {f}" for r in replicas_out for f in r.get("flags", [])]
    return summary


def load_classifications(path: Optional[Path]) -> dict[tuple[str, int], str]:
    """{(system, replica): class} from `{system: {replica: infrastructure|scientific}}`; empty if no file."""
    if path is None or not path.is_file():
        return {}
    data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    out: dict[tuple[str, int], str] = {}
    for system, replicas_ in data.items():
        for replica, cls in (replicas_ or {}).items():
            if cls not in FAILURE_CLASSES:
                raise ValueError(f"{path}: {system} replica {replica}: {cls!r} is not one of {FAILURE_CLASSES}")
            out[(str(system), int(replica))] = str(cls)
    return out


def evaluate(manifest: dict[str, Any], roots: list[Path],
             classifications: Optional[dict[tuple[str, int], str]] = None) -> dict[str, Any]:
    per_system: dict[str, Any] = {}
    for system in manifest["systems"]:
        rows = [score_replica(manifest, system, r, roots, classifications) for r in mc.replicas(manifest)]
        per_system[system] = {"replicas": rows, "summary": summarise_system(manifest, system, rows)}
    return {
        "study": manifest["study"],
        "scorer_tree_head": _git_head(),
        "manifest_sha256": _sha256(mc.MANIFEST),
        "comparator_sha256": _sha256(REPO / "validation" / "dd151_comparator.py"),
        "thresholds": manifest["endpoints"],
        "n_expected_runs": len(manifest["systems"]) * int(manifest["replicas_per_system"]),
        "systems": per_system,
    }


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--experiments-root", type=Path, action="append", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--classification", type=Path, default=None,
                        help="YAML {system: {replica: infrastructure|scientific}} recording the owner's classification "
                             "of each failed run (written after the failure, mirrored in DEVIATIONS.md)")
    args = parser.parse_args(argv)
    manifest = mc.load_manifest()
    problems = mc.validate_manifest(manifest)
    if problems:
        for p in problems:
            print(f"STOP: {p}", file=sys.stderr)
        return 1
    result = evaluate(manifest, args.experiments_root, load_classifications(args.classification))
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {args.output}")
    for system, block in result["systems"].items():
        s = block["summary"]
        print(f"{system}: launched {s['n_launched']}, counted {s['n_counted']} {s['status_counts']}; "
              f"pose kept {s['pose_kept']['k']}/{s['pose_kept']['n']}; no excursion {s['no_excursion']['k']}/{s['no_excursion']['n']}")
        for name, c in s["contacts"].items():
            print(f"    {name} [{c['role']}]: held {c['k_held']}/{c['n']}  {c['occupancy_per_counted_replica']}")
        for flag in s["flags"]:
            print(f"    FLAG {flag}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
