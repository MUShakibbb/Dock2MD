"""Labelled re-analysis of EV-BENCH-302's saved outputs (it is not edited).

EV-BENCH-302's parser recorded poses that LigGrep could not read ("Could not create RDKit molecule object")
as LigGrep rejections. This script finds every system whose LigGrep output contains that message, sets the
LigGrep result of its rows to missing in a COPY of results.jsonl, and leaves the original untouched.
The existing analysis script then excludes those rows and reports the count.

Usage: python reanalyse_ev302_excluding_unreadable.py --study <EV-302 dir> --out <new dir>
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--study", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    study, out = Path(a.study), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    bad = set()
    for f in (study / "liggrep").rglob("o_*.txt"):
        if "Could not create RDKit molecule object" in f.read_text():
            bad.add(f.parent.name)
    n = 0
    with open(study / "results.jsonl") as src, open(out / "results.jsonl", "w") as dst:
        for line in src:
            r = json.loads(line)
            if r["sid"] in bad:
                r["L35"] = r["L41"] = None
                n += 1
            dst.write(json.dumps(r) + "\n")
    for name in ("done", "poses", "dock2md"):
        link = out / name
        if not link.exists():
            os.symlink(study / name, link)
    (out / "unreadable_systems.json").write_text(json.dumps(dict(systems=sorted(bad), rows_set_missing=n)))
    print("systems with unreadable LigGrep input:", sorted(bad), "rows set missing:", n)


if __name__ == "__main__":
    main()
