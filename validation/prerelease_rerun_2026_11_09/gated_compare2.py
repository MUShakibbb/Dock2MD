import hashlib
import json
from collections import Counter
from pathlib import Path

base = Path("/mnt/d/Research_works/Dock2MD/Claude/prerelease_rerun_2026-11-09")
a = {r["system"]: r for r in json.load(open(base / "t4_gated/gated_builds.json"))["results"]}
b = {r["system"]: r for r in json.load(open(base / "ci_rdkit2025/t4_gated/gated_builds.json"))["results"]}
print("2026.03.6 class:", dict(Counter(r["class"] for r in a.values())), "marker:", dict(Counter(str(r["outcome_marker"])[:40] for r in a.values())))
print("2025.09.5 class:", dict(Counter(r["class"] for r in b.values())))
diff = [k for k in a if (a[k]["class"], a[k]["returncode"], a[k]["outcome_marker"]) != (b[k]["class"], b[k]["returncode"], b[k]["outcome_marker"])]
print("subjects with a different class/returncode/marker:", len(diff), diff[:10])
print("complex_pdbs sample:", next(r["complex_pdbs"] for r in a.values() if r["complex_pdbs"]))


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest() if Path(path).exists() else None


same = differ = absent = 0
differing = []
for k in a:
    for p in a[k]["complex_pdbs"]:
        rel = f"{k}/{p}"
        pa, pb = base / "t4_gated" / rel, base / "ci_rdkit2025/t4_gated" / rel
        da, db = digest(pa), digest(pb)
        if da is None or db is None:
            absent += 1
        elif da == db:
            same += 1
        else:
            differ += 1
            differing.append(rel)
print("built complexes byte-identical:", same, "differ:", differ, "absent:", absent)
print("first differing:", differing[:5])
