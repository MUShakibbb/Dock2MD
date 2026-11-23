"""Are two analysis runs of the SAME trajectory scientifically equivalent?

Purpose. Before the 100 ns production campaign splits GPU MD from CPU
analysis, the CPU path has to be shown to produce the same science as
the GPU box -- not argued to. This compares one trajectory's analysis
output produced on two platforms.

Why not `diff`. Byte-identity is the wrong test and actively harmful
here: CSVs carry timestamps, absolute paths and float formatting that
differ between hosts, so a byte-diff fails on runs that are perfectly
equivalent. Worse, once people learn the byte-diff "always fails a
little", a genuine numeric difference gets waved through as formatting.

So this compares CONTENT, with tolerance, and reports the MAGNITUDE of
every deviation rather than a bare pass/fail. A human decides whether
1e-12 is rounding and 1e-3 is a defect; the tool's job is to make the
number visible.

What it checks, per analysis directory pair:
  * which capabilities produced output at all (a silently missing
    analyzer is the failure this catches that a value check cannot)
  * every shared CSV: shape, column names, exact match on non-numeric
    columns, and max absolute/relative deviation on numeric ones
  * the PLIP interactions tree: frame count, and the per-frame
    interaction records themselves

Usage:
    python compare_analysis_equivalence.py REFERENCE_DIR CANDIDATE_DIR
        [--rtol 1e-6] [--atol 1e-9]

Exit status is 0 only when nothing exceeded tolerance and no capability
was missing on either side.
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path

# Columns whose difference is expected and carries no science.
IGNORED_COLUMNS = {"timestamp", "time_utc", "generated", "path", "source_path"}


def read_csv(path: Path) -> tuple[list[str], list[list[str]]]:
    with path.open(newline="", encoding="utf-8", errors="ignore") as fh:
        rows = list(csv.reader(fh))
    if not rows:
        return [], []
    return rows[0], rows[1:]


def as_float(text: str):
    try:
        v = float(text)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def compare_csv(ref: Path, cand: Path, rtol: float, atol: float) -> list[str]:
    problems: list[str] = []
    rhead, rrows = read_csv(ref)
    chead, crows = read_csv(cand)

    if rhead != chead:
        only_r = [c for c in rhead if c not in chead]
        only_c = [c for c in chead if c not in rhead]
        problems.append(f"header differs (ref-only={only_r} cand-only={only_c})")
        return problems
    if len(rrows) != len(crows):
        problems.append(f"row count {len(rrows)} vs {len(crows)}")
        return problems

    worst_abs, worst_rel, worst_at = 0.0, 0.0, ""
    mismatched_text = 0
    for i, (rr, cr) in enumerate(zip(rrows, crows)):
        for j, name in enumerate(rhead):
            if name.strip().lower() in IGNORED_COLUMNS:
                continue
            if j >= len(rr) or j >= len(cr):
                continue
            a, b = rr[j], cr[j]
            fa, fb = as_float(a), as_float(b)
            if fa is None or fb is None:
                # Non-numeric: must match exactly. Residue names and
                # interaction types are science, not formatting.
                if a != b:
                    mismatched_text += 1
                    if mismatched_text <= 3:
                        problems.append(f"row {i} col '{name}': '{a}' vs '{b}'")
                continue
            d = abs(fa - fb)
            rel = d / max(abs(fa), abs(fb)) if max(abs(fa), abs(fb)) else 0.0
            if d > worst_abs:
                worst_abs, worst_rel, worst_at = d, rel, f"row {i} col '{name}'"

    if mismatched_text > 3:
        problems.append(f"... and {mismatched_text - 3} more text mismatches")
    if worst_abs and (worst_abs > atol and worst_rel > rtol):
        problems.append(
            f"max numeric deviation {worst_abs:.3e} (rel {worst_rel:.3e}) at {worst_at}"
        )
    elif worst_abs:
        problems.append(
            f"  [within tolerance] max deviation {worst_abs:.3e} (rel {worst_rel:.3e})"
        )
    return problems


def compare_interactions(ref: Path, cand: Path) -> list[str]:
    """PLIP output: frame count first, then the records themselves."""
    problems: list[str] = []
    rframes = sorted(p.name for p in ref.iterdir()) if ref.is_dir() else []
    cframes = sorted(p.name for p in cand.iterdir()) if cand.is_dir() else []
    if len(rframes) != len(cframes):
        problems.append(f"PLIP frame count {len(rframes)} vs {len(cframes)}")
        return problems
    if rframes != cframes:
        problems.append("PLIP frame NAMES differ")
        return problems

    differing = 0
    for name in rframes:
        rf, cf = ref / name, cand / name
        for f in sorted(rf.rglob("*")) if rf.is_dir() else []:
            if not f.is_file():
                continue
            other = cf / f.relative_to(rf)
            if not other.is_file():
                differing += 1
                break
            if f.read_bytes() != other.read_bytes():
                # PLIP reports embed no host state, so a content
                # difference here IS a scientific difference.
                differing += 1
                break
    if differing:
        problems.append(f"{differing}/{len(rframes)} PLIP frames differ in content")
    return problems


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("reference", type=Path, help="analysis dir produced on the reference host")
    ap.add_argument("candidate", type=Path, help="analysis dir produced on the candidate host")
    ap.add_argument("--rtol", type=float, default=1e-6)
    ap.add_argument("--atol", type=float, default=1e-9)
    args = ap.parse_args()

    ref, cand = args.reference, args.candidate
    for d in (ref, cand):
        if not d.is_dir():
            print(f"not a directory: {d}")
            return 2

    rset = {p.name for p in ref.iterdir()}
    cset = {p.name for p in cand.iterdir()}
    failed = False

    print(f"reference: {ref}\ncandidate: {cand}\n")

    missing_c, missing_r = sorted(rset - cset), sorted(cset - rset)
    if missing_c or missing_r:
        failed = True
        print("CAPABILITY SET DIFFERS -- an analyzer produced nothing on one host")
        if missing_c:
            print(f"  absent from candidate: {missing_c}")
        if missing_r:
            print(f"  absent from reference: {missing_r}")
        print()
    else:
        print(f"capability set: identical ({len(rset)} entries)\n")

    for name in sorted(rset & cset):
        r, c = ref / name, cand / name
        if name == "interactions":
            probs = compare_interactions(r, c)
        elif r.is_file() and name.endswith(".csv"):
            probs = compare_csv(r, c, args.rtol, args.atol)
        else:
            continue
        real = [p for p in probs if not p.strip().startswith("[within tolerance]")]
        status = "DIFFERS" if real else "ok"
        if real:
            failed = True
        print(f"  {status:<8} {name}")
        for p in probs:
            print(f"           {p}")

    print()
    print("VERDICT:", "NOT EQUIVALENT -- investigate before production"
          if failed else "EQUIVALENT within tolerance")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
