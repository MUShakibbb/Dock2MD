"""Population C: new tree vs the frozen production pass (EV-BENCH-279) and the 2026-11-02 rerun. Read-only."""
import hashlib
import json
from collections import Counter
from pathlib import Path

new_dir = Path("/mnt/d/Research_works/Dock2MD/Claude/prerelease_rerun_2026-11-09/t2_popc")
frozen_dir = Path("/mnt/d/Research_works/Dock2MD/validation_f_c/population_c_production")
rerun_dir = Path("/mnt/d/Research_works/Dock2MD/validation_f_c/population_c_rerun_2026-11-02")


def load(d):
    data = json.load(open(d / "population_c_checkpoint.json"))
    return data


n = load(new_dir)
print("checkpoint top-level keys:", sorted(n.keys()) if isinstance(n, dict) else type(n).__name__)
recs = n.get("records") or n.get("results") or n
sample = next(iter(recs.values())) if isinstance(recs, dict) else recs[0]
print("record keys:", sorted(sample.keys()))


def table(d):
    c = load(d)
    r = c.get("records") or c.get("results") or c
    return r if isinstance(r, dict) else {x["system_id"] if "system_id" in x else x["id"]: x for x in r}


tn, tf, tr = table(new_dir), table(frozen_dir), table(rerun_dir)
print("systems new/frozen/rerun:", len(tn), len(tf), len(tr), "| same ids:", set(tn) == set(tf))


def outcome(r):
    return r.get("outcome") or r.get("status") or r.get("class")


for label, other in (("frozen EV-BENCH-279", tf), ("2026-11-02 rerun", tr)):
    ch = [(k, outcome(other.get(k, {})), outcome(tn[k])) for k in tn if outcome(other.get(k, {})) != outcome(tn[k])]
    print(f"\nvs {label}: outcome changes = {len(ch)}")
    for k, a, b in ch:
        print("  ", k, a, "->", b, "|", str(tn[k].get("reason") or tn[k].get("typed_reason") or tn[k].get("message") or "")[:120])
print("\nnew tally:", dict(Counter(outcome(r) for r in tn.values())))
print("frozen tally:", dict(Counter(outcome(r) for r in tf.values())))
