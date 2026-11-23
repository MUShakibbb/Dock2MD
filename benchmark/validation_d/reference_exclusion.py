"""
reference_exclusion.py -- explicit reference handling and run provenance for
the Validation D scripts (DD-357).

Why this exists. Spec §3.0 excludes the co-crystal reference ligand from the
enrichment population. The evaluator (`evaluate_enrichment_reference.py`)
does that only when it is TOLD which compound is the reference. The Validation
D scripts used to learn the reference solely from the `is_reference_compound`
column of the ranking CSVs; rankings made by a tree without DD-183, and every
D0/D1/D4 ranking, mark none, so `REFLIG` (labelled active in every DEKOIS
`labels.csv`) was silently scored as an ordinary active (DD-355).

Here the reference is DECLARED (default `REFLIG`, as Experiment A/B do) and
three things are refused, never warned about:

1. A ranking marks a different compound as the reference than the one
   declared (the arms or the declaration are wrong; neither may silently win).
2. The declared reference is labelled active but no ranking contains it, or
   it appears in neither the labels nor any ranking (a wrong
   `--reference-id` would otherwise exclude nothing).
3. After evaluation, the evaluated population still contains the reference,
   or its size / active count disagrees with an independent recomputation of
   "finite in every arm, minus the reference".

`collect_provenance` records, never refuses, what produced a report: the
source tree `dock2md` was actually imported from (its git commit and dirty
state), the scripts' own tree, script checksums, interpreter and package
versions, and the reference id.
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import importlib.metadata as _md
import json
import platform
import subprocess
import sys
from pathlib import Path
from typing import Mapping, Optional

DEFAULT_REFERENCE_ID = "REFLIG"
HERE = Path(__file__).resolve().parent
DEFAULT_REPO_ROOT = HERE.parents[1]  # the repository that contains these scripts


class ReferenceExclusionError(Exception):
    """The reference compound could not be excluded with certainty."""


# --------------------------------------------------------------------------
# Pre-evaluation: resolve the declared reference against labels and rankings
# --------------------------------------------------------------------------

def resolve_reference(
    target: str,
    reference_id: str,
    labels: Mapping[str, int],
    arm_scores: Mapping[str, Mapping[str, float]],
    marked_references: Mapping[str, str],
) -> str:
    """Return `reference_id` after checking it against what the inputs say.

    `marked_references` maps arm -> the identifier that arm's ranking marked
    `is_reference_compound` (arms that mark none are absent).
    """
    if not reference_id:
        raise ReferenceExclusionError(
            f"{target}: no reference id declared. Spec §3.0 requires the "
            f"reference excluded from enrichment; an empty declaration would "
            f"score it as an ordinary compound.")

    disagreeing = {arm: ref for arm, ref in marked_references.items() if ref != reference_id}
    if disagreeing:
        raise ReferenceExclusionError(
            f"{target}: declared reference {reference_id!r} but the rankings "
            f"mark {disagreeing} as `is_reference_compound`. Resolve which is "
            f"correct rather than letting one silently win.")

    in_any_ranking = any(reference_id in scores for scores in arm_scores.values())
    label = labels.get(reference_id)
    if label == 1 and not in_any_ranking:
        raise ReferenceExclusionError(
            f"{target}: the labels mark the declared reference {reference_id!r} "
            f"active, but no ranking ({sorted(arm_scores)}) contains it. The "
            f"reference is not resolved; check --reference-id and the ranking "
            f"inputs before evaluating.")
    if label is None and not in_any_ranking:
        raise ReferenceExclusionError(
            f"{target}: the declared reference {reference_id!r} appears in "
            f"neither the labels nor any ranking. A wrong --reference-id "
            f"excludes nothing, which is exactly how the reference ends up "
            f"counted as an active (DD-355).")
    return reference_id


# --------------------------------------------------------------------------
# Post-evaluation: the evaluated population must not contain the reference
# --------------------------------------------------------------------------

def _finite_ids(scores: Mapping[str, float]) -> set[str]:
    return {i for i, s in scores.items()
            if s is not None and s == s and s not in (float("inf"), float("-inf"))}


def expected_population(arm_scores: Mapping[str, Mapping[str, float]],
                        reference_id: str) -> set[str]:
    """Independent of the evaluator: finite in every arm, minus the reference."""
    sets = [_finite_ids(s) for s in arm_scores.values()]
    common = set.intersection(*sets) if sets else set()
    return common - {reference_id}


def assert_reference_excluded(
    target: str,
    reference_id: str,
    labels: Mapping[str, int],
    arm_scores: Mapping[str, Mapping[str, float]],
    evaluable: set[str],
    per_target_result: Mapping,
) -> None:
    """Refuse if the evaluator's population still contains the reference or
    disagrees with the independent recomputation."""
    if reference_id in evaluable:
        raise ReferenceExclusionError(
            f"{target}: the evaluated population contains the declared "
            f"reference {reference_id!r} (label {labels.get(reference_id)!r}). "
            f"The evaluator did not drop it; refusing to report enrichment "
            f"with the reference counted.")
    expected = expected_population(arm_scores, reference_id)
    n_eval = per_target_result.get("n_evaluable")
    n_act = per_target_result.get("n_actives")
    exp_act = sum(labels.get(i, 0) for i in expected)
    if n_eval != len(expected) or n_act != exp_act:
        raise ReferenceExclusionError(
            f"{target}: evaluator reports n_evaluable={n_eval}, "
            f"n_actives={n_act}; recomputed with {reference_id!r} excluded: "
            f"{len(expected)} and {exp_act}. The evaluated population is not "
            f"the reference-excluded one.")


# --------------------------------------------------------------------------
# Provenance (recorded, never refused on)
# --------------------------------------------------------------------------

def sha256_file(path: Path) -> Optional[str]:
    try:
        return hashlib.sha256(Path(path).read_bytes()).hexdigest()
    except OSError:
        return None


def _git(cwd: Path, *args: str) -> Optional[str]:
    try:
        r = subprocess.run(["git", "-C", str(cwd), *args],
                           capture_output=True, text=True, timeout=30)
    except (OSError, subprocess.SubprocessError):
        return None
    return r.stdout.strip() if r.returncode == 0 else None


def git_tree_info(path: Path) -> dict:
    """Commit, top level and dirty state of the git tree containing `path`."""
    d = Path(path)
    d = d if d.is_dir() else d.parent
    top = _git(d, "rev-parse", "--show-toplevel")
    if top is None:
        return {"path": str(path), "git_toplevel": None, "git_commit": None,
                "git_dirty": None, "git_branch": None}
    status = _git(Path(top), "status", "--porcelain", "--untracked-files=no")
    return {
        "path": str(path),
        "git_toplevel": top,
        "git_commit": _git(Path(top), "rev-parse", "HEAD"),
        "git_branch": _git(Path(top), "rev-parse", "--abbrev-ref", "HEAD"),
        "git_dirty": None if status is None else bool(status),
    }


def probe_dock2md(env: Optional[Mapping[str, str]], python: str) -> dict:
    """Ask the interpreter that will actually run (or ran) `dock2md` which
    file it imports. With `env=None` the current process's import is used."""
    if env is None:
        try:
            import dock2md  # noqa: PLC0415
            return {"file": dock2md.__file__,
                    "version": getattr(dock2md, "__version__", None)}
        except Exception as exc:  # recorded, not refused
            return {"file": None, "version": None, "error": repr(exc)}
    code = ("import json, dock2md; print(json.dumps({'file': dock2md.__file__, "
            "'version': getattr(dock2md, '__version__', None)}))")
    try:
        r = subprocess.run([python, "-c", code], capture_output=True, text=True,
                           env=dict(env), timeout=120)
        if r.returncode == 0:
            return json.loads(r.stdout.strip().splitlines()[-1])
        return {"file": None, "version": None, "error": r.stderr[-300:]}
    except Exception as exc:  # recorded, not refused
        return {"file": None, "version": None, "error": repr(exc)}


def _pkg_version(name: str) -> Optional[str]:
    try:
        return _md.version(name)
    except _md.PackageNotFoundError:
        return None


def collect_provenance(
    *,
    reference_id: str,
    repo_root: Path,
    scripts: list[Path],
    dock2md_env: Optional[Mapping[str, str]] = None,
    dock2md_python: str = sys.executable,
    argv: Optional[list[str]] = None,
) -> dict:
    """Build the report's `provenance` block. Never raises for missing info."""
    imported = probe_dock2md(dock2md_env, dock2md_python)
    imported_tree = git_tree_info(Path(imported["file"])) if imported.get("file") else None
    return {
        "reference_id": reference_id,
        "reference_excluded_by_construction": True,
        "utc_time": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
        "argv": list(sys.argv if argv is None else argv),
        "repo_root_arg": str(Path(repo_root).resolve()),
        "dock2md_imported": imported,
        "dock2md_source_tree": imported_tree,
        "scripts_tree": git_tree_info(HERE),
        "scripts_sha256": {Path(s).name: sha256_file(s) for s in scripts},
        "python": {"executable": sys.executable, "version": platform.python_version()},
        "packages": {n: _pkg_version(n) for n in ("numpy", "scipy", "rdkit", "pandas")},
    }
