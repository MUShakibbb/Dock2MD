"""
md_runs_discovery.py

DD-401: build the `export-dataset --md-runs` mapping from a folder of MD runs
instead of a hand-written CSV.

An MD run started from a docked complex records that file's SHA-256
(`run_manifest.json` -> `md_stage.input_provenance.user_inputs.complex`,
DD-393). The docking run kept its complexes as
`complexes/<stem>_pose<N>_complex.pdb` (DD-297). Hashing the kept complexes
and matching the two digests names, for every MD run, the exact docked file
it started from -- a check, not the user's statement. The pose is read from
that file's name, and the identifier from the dataset compound whose file
stem it is.

Responsibilities
----------------
* Find every MD run under the folder: a directory with a `run_manifest.json`
  that has an `md_stage`. A replicated run is one row per `replica_NN/`.
* Refuse, never guess: a run that records no complex digest (run before
  DD-393), a digest that is none of the kept complexes, a file name whose
  stem names no compound of the dataset, or names more than one.
* Skip, with a warning, a folder that holds an MD ledger but no manifest:
  an unfinished or failed run has no analysis to join.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import hashlib
import json
import re
from dataclasses import dataclass
from pathlib import Path

from .exceptions import ModelDatasetError
from .writer import sanitize_identifier_for_filesystem

_COMPLEX_NAME = re.compile(r"^(?P<stem>.+)_pose(?P<pose>\d+)_complex\.pdb$")
_REPLICA_DIR = re.compile(r"^replica_\d+$")


@dataclass(frozen=True)
class DiscoveredRun:
    identifier: str
    pose: int
    workspace: Path
    complex_file: Path
    complex_sha256: str


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _identifier_for_stem(stem: str, summary_rows: list[dict]) -> list[str]:
    """Dataset identifiers whose kept-file stem is `stem` (DD-297: `run`'s
    case-preserving stem, with `__<candidate_index>` when names collided;
    other writers' lowercased sanitised identifier)."""

    found = set()
    for row in summary_rows:
        identifier = row["identifier"]
        exact = sanitize_identifier_for_filesystem(identifier, lowercase=False)
        names = {exact, sanitize_identifier_for_filesystem(identifier)}
        index = str(row.get("candidate_index") or "").strip()
        if index:
            names.add(f"{exact}__{index}")
        if stem in names:
            found.add(identifier)
    return sorted(found)


def discover_md_runs(md_folder: Path, complexes_dir: Path, summary_rows: list[dict]) -> tuple[list[DiscoveredRun], list[str]]:
    md_folder, complexes_dir = Path(md_folder).resolve(), Path(complexes_dir)
    if not complexes_dir.is_dir():
        raise ModelDatasetError(
            f"--md-runs was given a folder, which is matched to the docked poses through "
            f"the docking run's kept complexes, and '{complexes_dir}' does not exist.",
            fix_suggestion=(
                "Dock with --keep-complexes (output.keep_complexes) so the complexes the MD "
                "runs started from are kept, or list the runs in a CSV "
                "(identifier,pose,workspace)."
            ),
        )
    kept_by_sha: dict[str, list[Path]] = {}
    for path in sorted(complexes_dir.rglob("*_complex.pdb")):
        kept_by_sha.setdefault(_sha256(path), []).append(path)

    runs, warnings, unfinished = [], [], []
    for manifest_path in sorted(md_folder.rglob("run_manifest.json")):
        workspace = manifest_path.parent
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except ValueError:
            raise ModelDatasetError(f"'{manifest_path}' is not valid JSON.") from None
        stage = manifest.get("md_stage")
        if not stage:
            continue  # a docking run's manifest, not an MD run
        record = ((stage.get("input_provenance") or {}).get("user_inputs") or {}).get("complex") or {}
        digest = record.get("sha256")
        if not digest:
            raise ModelDatasetError(
                f"'{workspace}' records no SHA-256 of the complex it started from (it ran "
                "before Dock2MD recorded input digests, DD-393, or did not start from a "
                "complex), so it cannot be matched to a docked pose.",
                fix_suggestion="List it in a runs CSV (identifier,pose,workspace) instead.",
            )
        if digest not in kept_by_sha:
            raise ModelDatasetError(
                f"'{workspace}' started from '{record.get('path', '?')}', whose SHA-256 is "
                f"none of the complexes kept in '{complexes_dir}'. It did not start from "
                "one of this docking run's poses, or the file was changed.",
                fix_suggestion=(
                    "Point --md-runs at the MD runs of this docking run only, or list the "
                    "runs in a CSV and state the mapping yourself."
                ),
            )
        matches = kept_by_sha[digest]
        if len(matches) == 1:
            complex_file = matches[0]
        else:
            recorded_name = Path(str(record.get("path") or "")).name
            by_name = [p for p in matches if recorded_name and p.name == recorded_name]
            if len(by_name) == 1:
                complex_file = by_name[0]
            else:
                raise ModelDatasetError(
                    f"'{workspace}' started from SHA-256 '{digest}', which matches "
                    f"{len(matches)} kept complexes in '{complexes_dir}' "
                    f"({', '.join(p.name for p in matches)}) -- ambiguous compound identity.",
                    fix_suggestion="List the runs in a CSV (identifier,pose,workspace) instead.",
                )
        match = _COMPLEX_NAME.match(complex_file.name)
        if not match:
            raise ModelDatasetError(f"'{complex_file}' is not named <stem>_pose<N>_complex.pdb.")
        identifiers = _identifier_for_stem(match["stem"], summary_rows)
        if len(identifiers) != 1:
            raise ModelDatasetError(
                f"'{complex_file.name}' names "
                + (f"{len(identifiers)} compounds of this dataset ({', '.join(identifiers)})"
                   if identifiers else "no compound of this dataset")
                + f", so '{workspace}' cannot be mapped.",
                fix_suggestion="List the runs in a CSV (identifier,pose,workspace) instead.",
            )
        replicas = sorted(p for p in workspace.iterdir() if p.is_dir() and _REPLICA_DIR.match(p.name))
        for target in replicas or [workspace]:
            runs.append(DiscoveredRun(identifiers[0], int(match["pose"]), target, complex_file, digest))

    with_manifest = {p.parent for p in md_folder.rglob("run_manifest.json")}
    for ledger in sorted(md_folder.rglob("md.ledger.csv")):
        owner = ledger.parent
        if owner not in with_manifest and owner.parent not in with_manifest:
            unfinished.append(owner)
    if unfinished:
        warnings.append(
            f"{len(unfinished)} folder(s) under '{md_folder}' hold an MD ledger but no "
            f"run_manifest.json (an unfinished or failed run) and were skipped: "
            + ", ".join(str(p) for p in unfinished[:5]) + (" ..." if len(unfinished) > 5 else "")
        )
    if not runs:
        raise ModelDatasetError(f"No finished MD run (a run_manifest.json with an md_stage) under '{md_folder}'.")
    return runs, warnings
