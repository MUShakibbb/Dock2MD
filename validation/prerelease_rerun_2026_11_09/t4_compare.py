"""Compare the T4 results (new tree) with the 2026-11-08 run 2, subject by subject. Read-only."""
import json
from collections import Counter
from pathlib import Path

old = Path("/mnt/d/Research_works/Dock2MD/validation_f/t4_independent_stereo_2026-11-08_run2")
new = Path("/mnt/d/Research_works/Dock2MD/Claude/prerelease_rerun_2026-11-09/t4")
for name in ("summary.json", "results.json"):
    print(name, (old / name).exists(), (new / name).exists())
so = json.load(open(old / "summary.json"))
sn = json.load(open(new / "summary.json"))
print("old wall", so["provenance"].get("wall_s"), "n_results", so["provenance"].get("n_results"), "tree", so["provenance"].get("tree_sha_of_scripts", "")[:8])
print("summary sections equal:", so["summary"] == sn["summary"])
ro = json.load(open(old / "results.json"))
rn = json.load(open(new / "results.json"))
print("results types", type(ro).__name__, len(ro), len(rn))


def key(r):
    return json.dumps({k: r[k] for k in ("subject", "population", "route", "bucket") if k in r}, sort_keys=True)


if isinstance(ro, list):
    print("record keys:", sorted(ro[0].keys()))
    do = {key(r): r for r in ro}
    dn = {key(r): r for r in rn}
    diff = [k for k in do if k in dn and do[k] != dn[k]]
    print("same keys:", set(do) == set(dn), "records that differ:", len(diff))
    for k in diff[:8]:
        a, b = do[k], dn[k]
        print(" ", k, {f: (a.get(f), b.get(f)) for f in a if a.get(f) != b.get(f)})
