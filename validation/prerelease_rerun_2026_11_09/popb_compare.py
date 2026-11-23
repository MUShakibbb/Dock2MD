"""Population B: new tree vs the 2026-11-02 reruns (EV-BENCH-222 instrument), per system. Read-only."""
import json
import sys
from collections import Counter
from pathlib import Path

base = Path("/mnt/d/Research_works/Dock2MD")
tag = sys.argv[1] if len(sys.argv) > 1 else "t2"
new_root = base / "Claude/prerelease_rerun_2026-11-09"


def records(obj):
    if isinstance(obj, dict):
        for k in ("results", "records", "rows"):
            if k in obj:
                return obj[k]
        return [dict(v, system=k) if isinstance(v, dict) else {"system": k, "v": v} for k, v in obj.items()]
    return obj


def load_f0_old():
    out = []
    for f in sorted((base / "validation_f/population_b_rerun_f0_2026-11-02").glob("out_*/rerun.json")):
        out += records(json.load(open(f)))
    return out


arms = (
    ("P-xtal/F0", load_f0_old(), records(json.load(open(new_root / f"{tag}_popb_f0/rerun.json")))),
    ("P-tmpl/F0", records(json.load(open(base / "validation_f/population_b_rerun_ptmpl_2026-11-02/ptmpl_rerun.json"))),
     records(json.load(open(new_root / f"{tag}_popb_ptmpl/ptmpl_rerun.json")))),
)
for arm, ro, rn in arms:
    io = {r["system"]: r for r in ro}
    inn = {r["system"]: r for r in rn}
    print("\n==", arm, "| systems old/new:", len(io), len(inn), "| same ids:", set(io) == set(inn))
    sample = next(iter(io.values()))
    print("fields:", sorted(k for k in sample if k != "system"))
    of = next(k for k in ("f0", "outcome", "status", "class", "result") if k in sample)
    print("outcome field:", of, "| old:", dict(Counter(str(r[of]) for r in io.values())), "| new:", dict(Counter(str(r[of]) for r in inn.values())))
    ch = [(k, io[k][of], inn[k][of]) for k in io if k in inn and io[k][of] != inn[k][of]]
    print("outcome changes:", len(ch), ch[:10])
