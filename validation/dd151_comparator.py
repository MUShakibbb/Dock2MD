"""
dd151_comparator.py

The v1-versus-v2 comparator DD-157 names as "tooling needed (new, in
`validation/`)" and that was never built: it reads the 50 runs of the
DD-151 campaign and computes DD-151's three endpoints, per system and per
protocol arm, with the cross-replica summaries the hypotheses are about.

It runs no simulation and edits no run. Everything it reads was written by
`dock2md md run` into each run's own workspace:

  primary     `analysis/trajectory/whole.gro` + `whole.xtc` (the package's
              PBC-corrected complex trajectory) against `prep/system.gro`
              (the complex as prepared, before any minimisation: the crystal
              pose)
  secondary   `analysis/interaction_occupancy.csv`
  mechanistic `analysis/thermodynamics.csv` (density and temperature from
              the production `.edr`)

The numeric meaning of DD-157's decision rule ("materially lower",
"equal-or-lower", "worse", "clearly improves") is fixed in DD-348 and in the
constants below. Those thresholds were written before any v1-versus-v2
comparison was computed, and after the runs had finished; the report prints
every per-run value so a reader can apply different ones.

Which runs form each arm is not decided here: it is read from the campaign's
frozen manifest, `experiments/dd151_v1_v2_experiment_manifest.yaml`.

Usage
-----
    python validation/dd151_comparator.py \
        --experiments-root /path/to/experiments [--experiments-root ...] \
        --output experiments/dd151_v1_v2_evaluation.json

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
import sys
from pathlib import Path
from typing import Any, Optional

REPO = Path(__file__).resolve().parent.parent
DEFAULT_MANIFEST = REPO / "experiments" / "dd151_v1_v2_experiment_manifest.yaml"

# --------------------------------------------------------------- DD-348
# Primary endpoint.
POCKET_CUTOFF_NM = 0.8            # pocket = residues with a heavy atom this close to the ligand, in the reference
MEDIAN_TOLERANCE_NM = 0.02        # v2 median may exceed v1's by this much and still be "equal-or-lower"
MEDIAN_WORSE_NM = 0.05            # v2 median above v1's by more than this is "worse"
SPREAD_RATIO_MATERIAL = 0.5       # SD(v2) / SD(v1) at or below this is "materially lower"
IMPLAUSIBLE_RMSD_NM = 2.0         # a frame above this is a broken image, not a pose; the run is reported, not scored
# Secondary endpoint.
OCCUPANCY_CEILING_SD = 0.02       # both arms below this: the contact cannot show a difference
# Mechanistic endpoint.
START_WINDOW_PS = 100.0           # "the start of production"
SETTLED_FROM_PS = 500.0           # the run's own settled reference
TARGET_TEMPERATURE_K = 300.0
DENSITY_RATIO_CLEAR = 0.5         # density drift ratio v2 / v1 at or below this is "clearly improves"
# Across systems.
SYSTEMS_REQUIRED = 4              # of 5

# The literature contact each system is scored on (DD-151, DD-157 and the
# campaign manifest's `known_contact`), as `interaction_occupancy.csv` names
# them: residue name + number, interaction type.
KNOWN_CONTACTS: dict[str, tuple[tuple[str, str], ...]] = {
    "VAL-002": (("GLN102", "hydrogen_bond"),),
    "VAL-013": (("HIS222", "hydrogen_bond"),),
    "VAL-004": (("ASP27", "salt_bridge"),),
    "VAL-005": (("HIS94", "metal_coordination"), ("HIS96", "metal_coordination"),
                ("HIS119", "metal_coordination")),
    "VAL-010": (("PHE295", "hydrogen_bond"), ("TYR337", "hydrogen_bond")),
}
LIGAND_RESNAME = "MOL"            # what the GAFF2 route names the ligand residue in every run


class ComparatorError(RuntimeError):
    """A run cannot be scored, with the reason. Never a silent skip."""


# ------------------------------------------------------------- the arms


def arms_from_manifest(manifest: dict) -> dict[str, dict[str, list[dict]]]:
    """
    {system: {"v1": [run, ...], "v2": [run, ...]}} with each run's label,
    seed, relative run directory and whether it pre-dates the campaign.
    """
    arms: dict[str, dict[str, list[dict]]] = {}
    for system, spec in manifest["systems"].items():
        base = spec["dir"]
        v1 = [
            {"label": r["label"], "seed": r["seed"], "pre_existing": True,
             "run_dir": f"{base}/{r['run_dir']}"}
            for r in spec.get("v1_existing", [])
        ] + [
            {"label": r["label"], "seed": r["seed"], "pre_existing": False,
             "run_dir": f"{base}/run_output_v1_dd151_{r['label']}"}
            for r in spec.get("v1_new", [])
        ]
        v2 = [
            {"label": r["label"], "seed": r["seed"], "pre_existing": False,
             "run_dir": f"{base}/run_output_v2_dd151_{r['label']}"}
            for r in spec.get("v2_new", [])
        ]
        arms[system] = {"v1": v1, "v2": v2}
    return arms


def locate(run_dir: str, roots: list[Path]) -> Path:
    """The first root under which this run has a prepared trajectory."""
    for root in roots:
        candidate = root / run_dir
        if (candidate / "analysis" / "trajectory" / "whole.xtc").is_file():
            return candidate
    raise ComparatorError(
        f"no root holds {run_dir}/analysis/trajectory/whole.xtc "
        f"(looked under: {', '.join(str(r) for r in roots)})"
    )


def shared_file(run_path: Path, relative: str) -> Path:
    """
    A file of this run that a multi-replica run keeps once, for all its
    replicas, one level up: `execution.replicas` writes `run_manifest.json`
    and `prep/` beside the `replica_NN/` directories, not inside them.
    """
    for base in (run_path, run_path.parent):
        if (base / relative).is_file():
            return base / relative
    raise ComparatorError(f"{run_path}: no {relative} in the run or in its parent")


def check_protocol(run_path: Path, arm: str) -> None:
    """A v2 run says so in its manifest; a v1 run carries no protocol_version."""
    manifest_path = shared_file(run_path, "run_manifest.json")
    md_stage = json.loads(manifest_path.read_text(encoding="utf-8")).get("md_stage") or {}
    recorded = md_stage.get("protocol_version")
    if arm == "v2" and recorded != "v2":
        raise ComparatorError(f"{run_path}: expected a v2 run, manifest says {recorded!r}")
    if arm == "v1" and recorded not in (None, "v1"):
        raise ComparatorError(f"{run_path}: expected a v1 run, manifest says {recorded!r}")


# ------------------------------------------------------ primary endpoint


def ligand_rmsd_to_crystal(run_path: Path) -> dict[str, Any]:
    """
    Per-frame ligand heavy-atom RMSD (nm) to the crystal pose.

    Each frame is superposed on the reference by the pocket's C-alpha atoms
    and the ligand's RMSD is then taken without fitting the ligand, so the
    number is displacement and distortion of the ligand in the pocket's own
    frame. A second series superposes on every C-alpha, as a sensitivity
    check on the choice of pocket.

    The ligand's heavy atoms and the protein's C-alpha atoms are selected
    separately in the reference and in the trajectory and must agree in
    residue name and atom name, in order (and, for the protein, residue
    number). Whole-file atom
    counts need not agree: the prepared trajectory may omit an atom the
    prepared system has (a metal ion).
    """
    import MDAnalysis as mda
    import numpy as np
    from MDAnalysis.analysis import align
    from MDAnalysis.lib.distances import distance_array

    reference = mda.Universe(str(shared_file(run_path, "prep/system.gro")))
    trajectory = mda.Universe(
        str(run_path / "analysis" / "trajectory" / "whole.gro"),
        str(run_path / "analysis" / "trajectory" / "whole.xtc"),
    )

    ref_ligand = reference.select_atoms(f"resname {LIGAND_RESNAME} and not name H*")
    if len(ref_ligand) == 0:
        raise ComparatorError(f"{run_path}: no heavy atoms in residue {LIGAND_RESNAME} of prep/system.gro")
    if len(ref_ligand.residues) != 1:
        raise ComparatorError(f"{run_path}: {len(ref_ligand.residues)} {LIGAND_RESNAME} residues, expected one")

    ref_protein_heavy = reference.select_atoms("protein and not name H*")
    close = distance_array(ref_protein_heavy.positions, ref_ligand.positions).min(axis=1) <= POCKET_CUTOFF_NM * 10.0
    pocket_resindices = sorted({int(a.resindex) for a in ref_protein_heavy[close]})
    ref_ca_all = reference.select_atoms("protein and name CA")
    ref_ca_pocket = ref_ca_all[[i for i, a in enumerate(ref_ca_all) if int(a.resindex) in set(pocket_resindices)]]
    if len(ref_ca_pocket) < 4:
        raise ComparatorError(f"{run_path}: only {len(ref_ca_pocket)} pocket C-alpha atoms, cannot superpose")

    def same_atoms(ref_group, trj_group, what: str, *, with_resid: bool):
        # GROMACS renumbers the ligand residue when it writes the run input,
        # so the ligand is compared on names alone; the protein keeps its
        # numbering and is compared on it.
        def ids(group):
            return [((int(a.resid),) if with_resid else ()) + (str(a.resname), str(a.name)) for a in group]
        ref_ids, trj_ids = ids(ref_group), ids(trj_group)
        if ref_ids != trj_ids:
            first = next((i for i, (r, t) in enumerate(zip(ref_ids, trj_ids)) if r != t), min(len(ref_ids), len(trj_ids)))
            raise ComparatorError(
                f"{run_path}: the {what} atoms of prep/system.gro and whole.gro differ "
                f"({len(ref_ids)} against {len(trj_ids)}, first difference at position {first}), "
                f"so they cannot be compared atom for atom"
            )
        return trj_group

    trj_ligand = same_atoms(ref_ligand, trajectory.select_atoms(f"resname {LIGAND_RESNAME} and not name H*"),
                            "ligand heavy", with_resid=False)
    trj_ca_all = same_atoms(ref_ca_all, trajectory.select_atoms("protein and name CA"), "C-alpha", with_resid=True)
    pocket_positions = [i for i, a in enumerate(ref_ca_all) if int(a.resindex) in set(pocket_resindices)]
    trj_ca_pocket = trj_ca_all[pocket_positions]

    def series(ref_fit, trj_fit) -> list[float]:
        ref_fit_xyz = ref_fit.positions.astype(np.float64)
        ref_centre = ref_fit_xyz.mean(axis=0)
        ref_lig_xyz = ref_ligand.positions.astype(np.float64)
        values = []
        for _ in trajectory.trajectory:
            mob = trj_fit.positions.astype(np.float64)
            mob_centre = mob.mean(axis=0)
            rotation, _ = align.rotation_matrix(mob - mob_centre, ref_fit_xyz - ref_centre)
            placed = (trj_ligand.positions.astype(np.float64) - mob_centre) @ rotation.T + ref_centre
            values.append(float(np.sqrt(((placed - ref_lig_xyz) ** 2).sum(axis=1).mean())) / 10.0)
        return values

    pocket_series = series(ref_ca_pocket, trj_ca_pocket)
    all_ca_series = series(ref_ca_all, trj_ca_all)
    result = {
        "frames": len(pocket_series),
        "ligand_heavy_atoms": len(ref_ligand),
        "pocket_residues": len(ref_ca_pocket),
        "median_nm": statistics.median(pocket_series),
        "mean_nm": statistics.fmean(pocket_series),
        "max_nm": max(pocket_series),
        "final_nm": pocket_series[-1],
        "median_nm_all_ca_fit": statistics.median(all_ca_series),
    }
    if result["max_nm"] > IMPLAUSIBLE_RMSD_NM:
        raise ComparatorError(
            f"{run_path}: a frame has ligand RMSD {result['max_nm']:.2f} nm (> {IMPLAUSIBLE_RMSD_NM}); "
            f"that is a periodic image, not a pose"
        )
    return result


# ---------------------------------------------------- secondary endpoint


def contact_occupancy(run_path: Path, contacts: tuple[tuple[str, str], ...]) -> dict[str, Optional[float]]:
    """
    Occupancy fraction of each named contact, read from the package's own
    `interaction_occupancy.csv`. A contact with no row was observed in no
    frame and is 0.0; a run with no file is None for every contact.
    """
    path = run_path / "analysis" / "interaction_occupancy.csv"
    if not path.is_file():
        return {f"{res} {kind}": None for res, kind in contacts}
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    out: dict[str, Optional[float]] = {}
    for residue, kind in contacts:
        hits = [float(r["occupancy_fraction"]) for r in rows
                if r["residue"].split(":")[-1] == residue and r["interaction_type"] == kind]
        # More than one chain carrying the residue: the best-populated one.
        out[f"{residue} {kind}"] = max(hits) if hits else 0.0
    return out


# -------------------------------------------------- mechanistic endpoint


def production_start(run_path: Path) -> dict[str, float]:
    """
    How far density and temperature at the start of production are from
    where the same run settles, from the package's `thermodynamics.csv`.
    """
    path = run_path / "analysis" / "thermodynamics.csv"
    if not path.is_file():
        raise ComparatorError(f"{run_path}: no analysis/thermodynamics.csv")
    with path.open(newline="", encoding="utf-8") as handle:
        rows = [(float(r["time_ps"]), float(r["Density"]), float(r["Temperature"]))
                for r in csv.DictReader(handle)]
    start = [r for r in rows if r[0] <= START_WINDOW_PS]
    settled = [r for r in rows if r[0] >= SETTLED_FROM_PS]
    if len(start) < 5 or len(settled) < 5:
        raise ComparatorError(f"{run_path}: thermodynamics.csv does not cover the start and settled windows")
    density_start = statistics.fmean(r[1] for r in start)
    density_settled = statistics.fmean(r[1] for r in settled)
    temperature_start = statistics.fmean(r[2] for r in start)
    return {
        "density_start_kg_m3": density_start,
        "density_settled_kg_m3": density_settled,
        "density_drift_kg_m3": abs(density_start - density_settled),
        "density_sd_start_kg_m3": statistics.stdev(r[1] for r in start),
        "temperature_start_k": temperature_start,
        "temperature_offset_k": abs(temperature_start - TARGET_TEMPERATURE_K),
        "temperature_sd_start_k": statistics.stdev(r[2] for r in start),
    }


# ------------------------------------------------------------- verdicts


def arm_summary(values: list[float]) -> dict[str, Any]:
    return {
        "n": len(values),
        "values": values,
        "median": statistics.median(values),
        "mean": statistics.fmean(values),
        "sd": statistics.stdev(values) if len(values) > 1 else None,
        "min": min(values),
        "max": max(values),
    }


def primary_verdict(v1: dict, v2: dict) -> dict[str, Any]:
    """DD-348's reading of "equal-or-lower median and materially lower cross-replica variance"."""
    median_difference = v2["median"] - v1["median"]
    ratio = None if not v1["sd"] else v2["sd"] / v1["sd"]
    equal_or_lower = median_difference <= MEDIAN_TOLERANCE_NM
    worse = median_difference > MEDIAN_WORSE_NM
    materially_lower = ratio is not None and ratio <= SPREAD_RATIO_MATERIAL
    if worse:
        verdict = "worse"
    elif equal_or_lower and materially_lower:
        verdict = "supports"
    else:
        verdict = "not_shown"
    return {"median_difference_nm": median_difference, "sd_ratio_v2_over_v1": ratio,
            "equal_or_lower_median": equal_or_lower, "materially_lower_spread": materially_lower,
            "worse": worse, "verdict": verdict}


def secondary_verdict(v1: dict, v2: dict) -> dict[str, Any]:
    """"Occupancies move less between replicas under v2", with the ceiling case named."""
    if max(v1["values"]) == 0.0 and max(v2["values"]) == 0.0:
        verdict = "not_assessable"       # the package output never reports this contact
    elif v1["sd"] < OCCUPANCY_CEILING_SD and v2["sd"] < OCCUPANCY_CEILING_SD:
        verdict = "ceiling"              # neither arm varies: nothing to reduce
    elif v2["sd"] < v1["sd"]:
        verdict = "moves_less"
    else:
        verdict = "does_not_move_less"
    return {"sd_v1": v1["sd"], "sd_v2": v2["sd"], "verdict": verdict}


def mechanistic_verdict(drift_v1: dict, drift_v2: dict, offset_v1: dict, offset_v2: dict) -> dict[str, Any]:
    """"Reaches both earlier and holds them tighter", on arm medians."""
    ratio = None if not drift_v1["median"] else drift_v2["median"] / drift_v1["median"]
    density_clear = ratio is not None and ratio <= DENSITY_RATIO_CLEAR
    temperature_not_worse = offset_v2["median"] <= offset_v1["median"]
    return {"density_drift_ratio_v2_over_v1": ratio, "density_clearly_better": density_clear,
            "temperature_offset_not_worse": temperature_not_worse,
            "verdict": "clearly_improves" if (density_clear and temperature_not_worse) else "not_shown"}


def sign_test_one_sided(successes: int, n: int) -> float:
    """P(at least `successes` of n) under a fair coin: the exact one-sided sign test."""
    return sum(math.comb(n, k) for k in range(successes, n + 1)) / 2 ** n


def overall(per_system: dict[str, dict]) -> dict[str, Any]:
    primary = [s["primary"]["verdict"] for s in per_system.values() if "primary" in s]
    mechanistic = [s["mechanistic"]["verdict"] for s in per_system.values() if "mechanistic" in s]
    ratios = [s["primary"]["sd_ratio_v2_over_v1"] for s in per_system.values()
              if "primary" in s and s["primary"]["sd_ratio_v2_over_v1"] is not None]
    lower = sum(1 for r in ratios if r < 1.0)
    primary_supported = primary.count("supports") >= SYSTEMS_REQUIRED and "worse" not in primary
    mechanistic_clear = mechanistic.count("clearly_improves") >= SYSTEMS_REQUIRED
    if "worse" in primary:
        rule = "primary is worse under v2 in at least one system: DD-157's rejection branch applies to that system"
    elif primary_supported or mechanistic_clear:
        rule = "DD-157's adoption condition is met on these thresholds"
    else:
        rule = "DD-157's adoption condition is not met on these thresholds"
    return {
        "systems_scored_primary": len(primary),
        "primary_supports": primary.count("supports"),
        "primary_worse": primary.count("worse"),
        "primary_supported_overall": primary_supported,
        "mechanistic_clearly_improves": mechanistic.count("clearly_improves"),
        "mechanistic_clear_overall": mechanistic_clear,
        "spread_lower_under_v2_systems": lower,
        "spread_sign_test_one_sided_p": sign_test_one_sided(lower, len(ratios)) if ratios else None,
        "dd157_rule_reading": rule,
    }


# ----------------------------------------------------------------- main


def evaluate(manifest: dict, roots: list[Path]) -> dict[str, Any]:
    arms = arms_from_manifest(manifest)
    runs: dict[str, dict] = {}
    per_system: dict[str, dict] = {}
    unscored: list[str] = []

    for system, by_arm in arms.items():
        runs[system] = {"v1": [], "v2": []}
        for arm, members in by_arm.items():
            for member in members:
                record = dict(member)
                try:
                    run_path = locate(member["run_dir"], roots)
                    record["path"] = str(run_path)
                    check_protocol(run_path, arm)
                    record["rmsd"] = ligand_rmsd_to_crystal(run_path)
                    record["contacts"] = contact_occupancy(run_path, KNOWN_CONTACTS[system])
                    record["production_start"] = production_start(run_path)
                except ComparatorError as exc:
                    record["error"] = str(exc)
                    unscored.append(f"{system} {arm} {member['label']}: {exc}")
                runs[system][arm].append(record)
                print(f"  {system} {arm} {member['label']}: "
                      + (record.get("error") or f"median {record['rmsd']['median_nm']:.3f} nm"),
                      file=sys.stderr, flush=True)

        scored = {arm: [r for r in runs[system][arm] if "error" not in r] for arm in ("v1", "v2")}
        summary: dict[str, Any] = {"n_scored": {arm: len(scored[arm]) for arm in scored}}
        if all(len(scored[arm]) >= 3 for arm in scored):
            rmsd = {arm: arm_summary([r["rmsd"]["median_nm"] for r in scored[arm]]) for arm in scored}
            rmsd_all_ca = {arm: arm_summary([r["rmsd"]["median_nm_all_ca_fit"] for r in scored[arm]]) for arm in scored}
            summary["rmsd_nm"] = rmsd
            summary["primary"] = primary_verdict(rmsd["v1"], rmsd["v2"])
            summary["primary_all_ca_fit"] = primary_verdict(rmsd_all_ca["v1"], rmsd_all_ca["v2"])
            summary["contacts"] = {}
            for residue, kind in KNOWN_CONTACTS[system]:
                name = f"{residue} {kind}"
                observed = {arm: [r["contacts"][name] for r in scored[arm] if r["contacts"][name] is not None]
                            for arm in scored}
                if any(len(v) < 3 for v in observed.values()):
                    summary["contacts"][name] = {"verdict": "not_assessable", "reason": "occupancy file missing"}
                    continue
                occ = {arm: arm_summary(observed[arm]) for arm in scored}
                summary["contacts"][name] = {"occupancy": occ, **secondary_verdict(occ["v1"], occ["v2"])}
            drift = {arm: arm_summary([r["production_start"]["density_drift_kg_m3"] for r in scored[arm]]) for arm in scored}
            offset = {arm: arm_summary([r["production_start"]["temperature_offset_k"] for r in scored[arm]]) for arm in scored}
            t_sd = {arm: arm_summary([r["production_start"]["temperature_sd_start_k"] for r in scored[arm]]) for arm in scored}
            summary["density_drift_kg_m3"] = drift
            summary["temperature_offset_k"] = offset
            summary["temperature_sd_start_k"] = t_sd
            summary["mechanistic"] = mechanistic_verdict(drift["v1"], drift["v2"], offset["v1"], offset["v2"])
        else:
            summary["not_scored"] = "fewer than three scored runs in an arm"
        per_system[system] = summary

    return {
        "thresholds": {
            "pocket_cutoff_nm": POCKET_CUTOFF_NM, "median_tolerance_nm": MEDIAN_TOLERANCE_NM,
            "median_worse_nm": MEDIAN_WORSE_NM, "spread_ratio_material": SPREAD_RATIO_MATERIAL,
            "occupancy_ceiling_sd": OCCUPANCY_CEILING_SD, "start_window_ps": START_WINDOW_PS,
            "settled_from_ps": SETTLED_FROM_PS, "density_ratio_clear": DENSITY_RATIO_CLEAR,
            "systems_required": SYSTEMS_REQUIRED,
        },
        "roots": [str(r) for r in roots],
        "per_system": per_system,
        "overall": overall(per_system),
        "unscored_runs": unscored,
        "runs": runs,
    }


def main(argv: Optional[list[str]] = None) -> int:
    import yaml

    parser = argparse.ArgumentParser(description="DD-151 v1-versus-v2 comparator (DD-348).")
    parser.add_argument("--experiments-root", type=Path, action="append", required=True,
                        help="directory holding the VAL-*/run_output* workspaces; repeatable, searched in order")
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)

    manifest = yaml.safe_load(args.manifest.read_text(encoding="utf-8"))
    result = evaluate(manifest, args.experiments_root)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    for system, s in result["per_system"].items():
        if "primary" not in s:
            print(f"{system}: {s['not_scored']} ({s['n_scored']})")
            continue
        r, p, m = s["rmsd_nm"], s["primary"], s["mechanistic"]
        print(f"{system}: RMSD median v1 {r['v1']['median']:.3f} / v2 {r['v2']['median']:.3f} nm, "
              f"SD v1 {r['v1']['sd']:.3f} / v2 {r['v2']['sd']:.3f} -> {p['verdict']}; "
              f"mechanistic -> {m['verdict']}")
        for name, c in s["contacts"].items():
            print(f"    {name}: {c['verdict']}")
    print("overall:", json.dumps(result["overall"], sort_keys=True))
    if result["unscored_runs"]:
        print(f"{len(result['unscored_runs'])} run(s) not scored; see `unscored_runs` in the output")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
