"""
md_occupancy_join.py

DD-384: join MD interaction occupancy to a docking interaction dataset for
`dock2md export-dataset --md-runs`.

A `dock2md md run` workspace records how often each (residue, interaction
type) contact was present over the analysed trajectory frames, but nothing
in it says which docked compound and pose it simulated. The join is
therefore the user's explicit assertion, one row per simulated pose in a
small CSV (`identifier,pose,workspace`), and this module checks everything
about that assertion that the files can check.

Responsibilities
----------------
* Read each workspace's own outputs (`analysis/interaction_occupancy.csv`,
  `analysis/retention.csv`, the analysed reference frame's `complex.pdb`,
  `md.ledger.csv`, `run_manifest.json`). Nothing is re-analysed.
* Keep "not measurable" apart from "absent" (DD-204): a residue that is not
  in the simulated system gets no occupancy, never 0.
* Refuse a mapping the files contradict instead of writing zeros.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
import hashlib
import json
import logging
import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from .exceptions import ModelDatasetError
from .fingerprint import BLANK_CHAIN_PLACEHOLDER, normalize_residue_number

logger = logging.getLogger(__name__)


RUNS_FIELDNAMES = ("identifier", "pose", "workspace")
OCCUPANCY_HEADER = ("residue", "interaction_type", "frame_count", "occupancy_fraction")

LONG_FIELDNAMES = (
    "identifier", "pose", "replica", "workspace", "feature_key",
    "in_docked_pose", "in_schema", "residue_in_md_system",
    "frames_present", "frames_analysed", "occupancy_fraction",
    "time_start_ps", "time_end_ps",
)

# `occupancy_fraction` is written with 4 decimals (interaction_occupancy.py).
_FRACTION_TOLERANCE = 0.00005 + 1e-9
_FRAME_DIR = re.compile(r"^frame_(\d+)$")
_REPLICA_DIR = re.compile(r"^replica_\d+$")

# Below these, occupancy is reported with a warning, never refused (DD-384
# addendum 2026-10-17). Published MD re-scoring of docked poses ran three
# 100 ns replicas per complex, and 10 ns already gave most of the gain
# (Guterres & Im, J. Chem. Inf. Model. 2020, 60, 2189). EV-BENCH-267: a pose
# 8.8 A off the crystal pose kept its contacts for a single 1 ns run.
GUIDANCE_MIN_TRAJECTORY_NS = 10.0
GUIDANCE_MIN_REPLICAS = 3


@dataclass
class MdRun:
    """One row of the user's runs file, read back from its workspace."""

    identifier: str
    pose: int
    workspace: Path
    replica: int = 1
    frames_analysed: int = 0
    frames_present: dict[str, int] = field(default_factory=dict)  # feature_key -> frames
    system_residues: frozenset = frozenset()
    reference_frame_features: Optional[frozenset] = None  # None: frame_interactions.csv absent
    time_start_ps: Optional[float] = None
    time_end_ps: Optional[float] = None
    recorded_identifiers: tuple = ()
    identity: str = ""
    checksums: dict[str, str] = field(default_factory=dict)
    engine_record: dict = field(default_factory=dict)

    def occupancy(self, feature_key: str) -> Optional[float]:
        """Fraction of analysed frames with the feature; `None` when its
        residue is not in the simulated system (not measurable)."""

        if residue_of(feature_key) not in self.system_residues:
            return None
        return self.frames_present.get(feature_key, 0) / self.frames_analysed


def residue_of(feature_key: str) -> str:
    """`A:PHE295:hydrogen_bond` -> `A:PHE295`."""

    return feature_key.rsplit(":", 1)[0]


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


# ==========================================================
# The runs file
# ==========================================================


def read_md_runs(path: Path) -> list[MdRun]:
    path = Path(path)
    if not path.exists():
        raise ModelDatasetError(f"'{path}' does not exist.")
    with path.open("r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is not None:
            reader.fieldnames = [col.strip() for col in reader.fieldnames]
        missing = [name for name in RUNS_FIELDNAMES if name not in (reader.fieldnames or ())]
        if missing:
            raise ModelDatasetError(
                f"'{path}' lacks the column(s) {', '.join(missing)}.",
                expected=", ".join(RUNS_FIELDNAMES),
                found=", ".join(reader.fieldnames or ()),
            )
        rows = list(reader)
    if not rows:
        raise ModelDatasetError(f"'{path}' lists no MD run.")

    runs, seen_workspaces = [], {}
    replicas: dict[tuple[str, int], int] = {}
    for line, row in enumerate(rows, start=2):
        identifier = (row["identifier"] or "").strip()
        try:
            pose = int(str(row["pose"]).strip())
        except ValueError:
            raise ModelDatasetError(
                f"'{path}' line {line}: pose {row['pose']!r} is not an integer."
            ) from None
        raw = (row["workspace"] or "").strip()
        if not identifier or not raw:
            raise ModelDatasetError(f"'{path}' line {line}: identifier and workspace are required.")
        workspace = Path(raw)
        if not workspace.is_absolute():
            workspace = path.parent / workspace
        workspace = workspace.resolve()
        if workspace in seen_workspaces:
            raise ModelDatasetError(
                f"'{path}' line {line}: workspace '{workspace}' is already listed "
                f"on line {seen_workspaces[workspace]}; one trajectory cannot count twice."
            )
        seen_workspaces[workspace] = line
        key = (identifier, pose)
        replicas[key] = replicas.get(key, 0) + 1
        runs.append(MdRun(identifier=identifier, pose=pose, workspace=workspace, replica=replicas[key]))
    return runs


# ==========================================================
# One workspace
# ==========================================================


def _analysis_file(run: MdRun, name: str) -> Path:
    path = run.workspace / "analysis" / name
    if path.exists():
        return path
    replica_dirs = sorted(p.name for p in run.workspace.glob("replica_*") if p.is_dir())
    if replica_dirs:
        raise ModelDatasetError(
            f"'{run.workspace}' has no analysis/ but holds replica folders "
            f"({', '.join(replica_dirs)}): list each replica as its own row of "
            "the runs file, pointing at the replica folder.",
        )
    raise ModelDatasetError(
        f"'{path}' does not exist: the MD workspace for '{run.identifier}' pose "
        f"{run.pose} has no interaction-persistence analysis.",
        fix_suggestion=(
            "Run `dock2md md run` with the `interaction_persistence` analysis "
            "capability (it is on in the shipped templates), or remove the row."
        ),
    )


def _residues_in_pdb(path: Path) -> frozenset:
    """Residues as `canonical_feature_key` names them, blank chain included
    (`BLANK_CHAIN_PLACEHOLDER`), so they compare with occupancy keys."""

    residues = set()
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            chain = line[21:22].strip().upper() or BLANK_CHAIN_PLACEHOLDER
            resname = line[17:20].strip().upper()
            number = (line[22:26].strip() + line[26:27].strip())
            try:
                residues.add(f"{chain}:{resname}{normalize_residue_number(number)}")
            except Exception:
                continue
    return frozenset(residues)


def load_md_run(run: MdRun) -> MdRun:
    occupancy_path = _analysis_file(run, "interaction_occupancy.csv")
    retention_path = _analysis_file(run, "retention.csv")

    with retention_path.open("r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is not None:
            reader.fieldnames = [col.strip() for col in reader.fieldnames]
        frames = list(reader)
    if not frames:
        raise ModelDatasetError(f"'{retention_path}' lists no analysed frame.")
    if "frame_index" not in (frames[0] or {}):
        raise ModelDatasetError(f"'{retention_path}' lacks required column 'frame_index'.")
    run.frames_analysed = len(frames)
    times: list[float] = []
    for idx, f in enumerate(frames, start=2):
        raw_time = f.get("time_ps")
        if raw_time not in (None, ""):
            try:
                t_val = float(raw_time)
            except (TypeError, ValueError) as exc:
                raise ModelDatasetError(
                    f"'{retention_path}' line {idx}: time_ps {raw_time!r} is not a number."
                ) from exc
            if not math.isfinite(t_val):
                raise ModelDatasetError(
                    f"'{retention_path}' line {idx}: time_ps {raw_time!r} is not finite."
                )
            times.append(t_val)
    if times:
        run.time_start_ps, run.time_end_ps = min(times), max(times)
    first_frame = frames[0]["frame_index"]

    with occupancy_path.open("r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is not None:
            reader.fieldnames = [col.strip() for col in reader.fieldnames]
        if tuple(reader.fieldnames or ()) != OCCUPANCY_HEADER:
            raise ModelDatasetError(
                f"'{occupancy_path}' does not have the expected columns.",
                expected=", ".join(OCCUPANCY_HEADER),
                found=", ".join(reader.fieldnames or ()),
            )
        for line, row in enumerate(reader, start=2):
            key = f"{(row.get('residue') or '').strip().upper()}:{(row.get('interaction_type') or '').strip()}"
            try:
                count = int(row["frame_count"])
                occ_frac = float(row["occupancy_fraction"])
            except (KeyError, TypeError, ValueError) as exc:
                raise ModelDatasetError(
                    f"'{occupancy_path}' line {line}: invalid integer/float cell ({exc})."
                ) from exc
            if not math.isfinite(occ_frac):
                raise ModelDatasetError(
                    f"'{occupancy_path}' line {line}: occupancy_fraction {row['occupancy_fraction']!r} is not finite."
                )
            if count < 0:
                raise ModelDatasetError(
                    f"'{occupancy_path}' line {line}: negative frame_count {count} for '{key}'."
                )
            if count > run.frames_analysed:
                raise ModelDatasetError(
                    f"'{occupancy_path}' line {line}: {count} frames for '{key}' but "
                    f"'{retention_path.name}' lists {run.frames_analysed} analysed frames; "
                    "the two files are not from one analysis.",
                )
            if abs(count / run.frames_analysed - occ_frac) > _FRACTION_TOLERANCE:
                raise ModelDatasetError(
                    f"'{occupancy_path}' line {line}: {count}/{run.frames_analysed} frames "
                    f"does not give the written fraction {row['occupancy_fraction']}; the "
                    f"occupancy and '{retention_path.name}' files are not from one analysis.",
                )
            run.frames_present[key] = count

    # Which residues the simulated system has: the reference frame's PDB,
    # the file PLIP itself was given (DD-204: absent is not measurable).
    frame_dirs = {}
    interactions_dir = run.workspace / "analysis" / "interactions"
    if interactions_dir.is_dir():
        for child in interactions_dir.iterdir():
            match = _FRAME_DIR.match(child.name)
            if match and (child / "complex.pdb").exists():
                frame_dirs[int(match.group(1))] = child / "complex.pdb"
    if not frame_dirs:
        raise ModelDatasetError(
            f"'{interactions_dir}' holds no frame_N/complex.pdb, so which residues "
            "the simulated system contains cannot be read, and an absent contact "
            "could not be told from a residue that is not there.",
        )
    try:
        ref_idx = int(first_frame)
    except (TypeError, ValueError) as exc:
        raise ModelDatasetError(
            f"'{retention_path}': invalid first frame_index {first_frame!r}."
        ) from exc
    reference_pdb = frame_dirs.get(ref_idx, frame_dirs[min(frame_dirs)])
    run.system_residues = _residues_in_pdb(reference_pdb)

    frame_features_path = run.workspace / "analysis" / "frame_interactions.csv"
    if frame_features_path.exists():
        with frame_features_path.open("r", newline="", encoding="utf-8") as handle:
            run.reference_frame_features = frozenset(
                row["feature"].strip() for row in csv.DictReader(handle)
                if row["frame_index"] == first_frame
            )

    ledger = run.workspace / "md.ledger.csv"
    if ledger.exists():
        with ledger.open("r", newline="", encoding="utf-8") as handle:
            run.recorded_identifiers = tuple(sorted(
                {row["compound_id"] for row in csv.DictReader(handle) if row.get("compound_id")}
            ))
    # A replicated run keeps one run_manifest.json beside its replica_NN/
    # folders, not inside each one.
    manifest_path = run.workspace / "run_manifest.json"
    if not manifest_path.exists() and _REPLICA_DIR.match(run.workspace.name):
        manifest_path = run.workspace.parent / "run_manifest.json"
    if manifest_path.exists():
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except ValueError:
            manifest = {}
        stage = manifest.get("md_stage") or {}
        run.engine_record = {
            "dock2md_version": manifest.get("dock2md_version"),
            "force_field_family": stage.get("force_field_family"),
            "gromacs_version": stage.get("gromacs_version"),
            "receptor_force_field": (stage.get("input_provenance") or {}).get("receptor_force_field"),
        }

    run.checksums = {
        "interaction_occupancy.csv": _sha256(occupancy_path),
        "retention.csv": _sha256(retention_path),
        "reference_frame_pdb": _sha256(reference_pdb),
    }
    return run


# ==========================================================
# The join
# ==========================================================


@dataclass
class MdJoin:
    runs: list[MdRun]
    long_rows: list[dict]
    matrix: dict[tuple[str, int], dict[str, Optional[float]]]
    manifest: dict
    warnings: list[str]

    def occupancy(self, identifier: str, pose: int, feature_key: str) -> Optional[float]:
        """Mean over this pose's replicas whose system has the residue;
        `None` when no replica can measure it, or the pose was not simulated."""

        values = [
            run.occupancy(feature_key) for run in self.runs
            if run.identifier == identifier and run.pose == pose
        ]
        values = [v for v in values if v is not None]
        return sum(values) / len(values) if values else None


def join_md_runs(runs_csv: Path, fingerprints, vocabulary: list[str], dataset_identifiers: set[str]) -> MdJoin:
    runs = read_md_runs(runs_csv)
    by_key = {(fp.identifier, int(fp.pose)): fp for fp in fingerprints}
    schema = set(vocabulary)
    warnings: list[str] = []

    for run in runs:
        if (run.identifier, run.pose) not in by_key:
            raise ModelDatasetError(
                f"'{runs_csv}' maps '{run.identifier}' pose {run.pose}, which is not a "
                "row of this dataset's feature matrix (not docked, failed, or another dataset).",
            )
        load_md_run(run)
        docked = set(by_key[(run.identifier, run.pose)].features)

        # Identity: the workspace's own name for what it simulated.
        recorded = set(run.recorded_identifiers)
        if not recorded:
            run.identity = "unrecorded"
        elif recorded == {run.identifier}:
            run.identity = "matches"
        elif recorded & (dataset_identifiers - {run.identifier}):
            raise ModelDatasetError(
                f"'{run.workspace}' records that it simulated "
                f"{', '.join(sorted(recorded))}, another compound of this dataset, but "
                f"'{runs_csv}' maps it to '{run.identifier}'.",
            )
        else:
            run.identity = "not_verified"
            warnings.append(
                f"'{run.workspace}' names its ligand {', '.join(sorted(recorded))!s}, not "
                f"'{run.identifier}'; the mapping is taken as given (set "
                "input.*.identifier in the MD config to make it checkable)."
            )

        # The pose's residues must exist in the simulated system, or the
        # mapping (or the residue naming) is wrong.
        docked_residues = {residue_of(key) for key in docked}
        if docked_residues and not (docked_residues & run.system_residues):
            md_chains = sorted({r.split(":", 1)[0] for r in run.system_residues})
            docked_chains = sorted({r.split(":", 1)[0] for r in docked_residues})
            raise ModelDatasetError(
                f"None of the {len(docked_residues)} residues '{run.identifier}' pose "
                f"{run.pose} contacts when docked is in the system simulated in "
                f"'{run.workspace}' (docked chains {docked_chains}, MD chains {md_chains}), "
                "so its occupancy cannot be compared with the docked features.",
                fix_suggestion=(
                    "Check the runs file maps the right workspace. An MD workspace "
                    "analysed before Dock2MD restored receptor chain ids (DD-238) names "
                    "every residue chain X: re-run its analysis with the current version."
                ),
            )
        if docked and run.reference_frame_features is not None and not (docked & run.reference_frame_features):
            warnings.append(
                f"'{run.identifier}' pose {run.pose}: the first analysed MD frame of "
                f"'{run.workspace}' shares no feature with the docked pose; check the mapping."
            )

    long_rows = []
    for run in runs:
        docked = set(by_key[(run.identifier, run.pose)].features)
        for key in sorted(docked | set(run.frames_present)):
            measurable = residue_of(key) in run.system_residues
            present = run.frames_present.get(key, 0)
            long_rows.append({
                "identifier": run.identifier,
                "pose": run.pose,
                "replica": run.replica,
                "workspace": str(run.workspace),
                "feature_key": key,
                "in_docked_pose": 1 if key in docked else 0,
                "in_schema": 1 if key in schema else 0,
                "residue_in_md_system": 1 if measurable else 0,
                "frames_present": present if measurable else "",
                "frames_analysed": run.frames_analysed,
                "occupancy_fraction": f"{present / run.frames_analysed:.4f}" if measurable else "",
                "time_start_ps": "" if run.time_start_ps is None else run.time_start_ps,
                "time_end_ps": "" if run.time_end_ps is None else run.time_end_ps,
            })

    join = MdJoin(runs=runs, long_rows=long_rows, matrix={}, manifest={}, warnings=warnings)
    for identifier, pose in sorted({(r.identifier, r.pose) for r in runs}):
        join.matrix[(identifier, pose)] = {
            feature: join.occupancy(identifier, pose, feature) for feature in vocabulary
        }

    families = sorted({str(r.engine_record.get("force_field_family")) for r in runs if r.engine_record})
    if len(families) > 1:
        warnings.append(
            f"The MD runs use different force fields ({', '.join(families)}); their "
            "occupancies are compared in one matrix."
        )
    spans = sorted(
        {(r.time_start_ps, r.time_end_ps) for r in runs},
        key=lambda span: tuple(float("-inf") if t is None else t for t in span),
    )
    if len(spans) > 1:
        warnings.append(
            "The MD runs cover different time spans "
            f"({', '.join(f'{a}-{b} ps' for a, b in spans)}); occupancy over different "
            "lengths is not directly comparable."
        )
    lengths_ns = [
        (r.time_end_ps - r.time_start_ps) / 1000.0 for r in runs
        if r.time_start_ps is not None and r.time_end_ps is not None
    ]
    per_pose = [
        sum(1 for r in runs if (r.identifier, r.pose) == key) for key in sorted(join.matrix)
    ]
    short = sum(1 for length in lengths_ns if length < GUIDANCE_MIN_TRAJECTORY_NS)
    few = sum(1 for n in per_pose if n < GUIDANCE_MIN_REPLICAS)
    if short or few:
        warnings.append(
            f"{short} of {len(lengths_ns)} trajectories are shorter than "
            f"{GUIDANCE_MIN_TRAJECTORY_NS:g} ns and {few} of {len(per_pose)} simulated poses "
            f"have fewer than {GUIDANCE_MIN_REPLICAS} trajectories. Read their occupancy "
            "as a smoke test: a stable wrong pose keeps its contacts over a short run."
        )

    outside =sorted({row["feature_key"] for row in long_rows if row["in_schema"] == 0})
    join.manifest = {
        "decision": "DD-384",
        "runs_file": {"path": str(runs_csv), "sha256": _sha256(Path(runs_csv))},
        "simulated_compound_poses": len(join.matrix),
        "runs": [
            {
                "identifier": r.identifier, "pose": r.pose, "replica": r.replica,
                "workspace": str(r.workspace), "frames_analysed": r.frames_analysed,
                "time_start_ps": r.time_start_ps, "time_end_ps": r.time_end_ps,
                "identity_check": r.identity, "recorded_identifiers": list(r.recorded_identifiers),
                "docked_vs_first_frame_jaccard": None if r.reference_frame_features is None else _jaccard(
                    set(by_key[(r.identifier, r.pose)].features), set(r.reference_frame_features)
                ),
                "engine": r.engine_record, "sha256": r.checksums,
            }
            for r in runs
        ],
        "md_features_outside_schema": outside,
        "trajectory_length_ns": (
            {"min": round(min(lengths_ns), 3), "max": round(max(lengths_ns), 3)} if lengths_ns else None
        ),
        "trajectories_per_pose": {"min": min(per_pose), "max": max(per_pose)} if per_pose else None,
        "guidance": {
            "min_trajectory_ns": GUIDANCE_MIN_TRAJECTORY_NS,
            "min_trajectories_per_pose": GUIDANCE_MIN_REPLICAS,
            "below_guidance": bool(short or few),
        },
    }
    for message in warnings:
        logger.warning(message)
    return join


def _jaccard(a: set, b: set) -> Optional[float]:
    if not a and not b:
        return None
    return round(len(a & b) / len(a | b), 4)


def write_md_outputs(join: MdJoin, long_path: Path, matrix_path: Path, vocabulary: list[str]) -> None:
    with long_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=LONG_FIELDNAMES)
        writer.writeheader()
        writer.writerows(join.long_rows)
    with matrix_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["identifier", "pose", "n_replicas", *vocabulary])
        for (identifier, pose), values in join.matrix.items():
            n = sum(1 for r in join.runs if r.identifier == identifier and r.pose == pose)
            writer.writerow([
                identifier, pose, n,
                *("" if values[f] is None else f"{values[f]:.4f}" for f in vocabulary),
            ])
