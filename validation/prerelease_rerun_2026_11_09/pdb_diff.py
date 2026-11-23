"""For the 47 built complexes that differ between RDKit 2026.03.6 and 2025.09.5: what exactly differs? Read-only."""
import json
import math
from collections import Counter
from pathlib import Path

base = Path("/mnt/d/Research_works/Dock2MD/Claude/prerelease_rerun_2026-11-09")
a = {r["system"]: r for r in json.load(open(base / "t4_gated/gated_builds.json"))["results"]}


def atoms(path):
    rows = []
    for line in Path(path).read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            rows.append((line[:6].strip(), line[6:11], line[12:16].strip(), line[17:20].strip(), line[21], line[22:26],
                         (line[76:78].strip() or line[12:16].strip()[:1]), float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return rows


cats = Counter()
worst_heavy, worst_h = 0.0, 0.0
examples = []
n_diff = 0
for k, r in a.items():
    for p in r["complex_pdbs"]:
        pa, pb = base / "t4_gated" / k / p, base / "ci_rdkit2025/t4_gated" / k / p
        if pa.read_bytes() == pb.read_bytes():
            continue
        n_diff += 1
        A, B = atoms(pa), atoms(pb)
        if len(A) != len(B):
            cats["different atom count"] += 1
            examples.append((k, len(A), len(B)))
            continue
        ident = all(x[:7] == y[:7] for x, y in zip(A, B))
        if not ident:
            cats["same count, different names/order/elements"] += 1
            examples.append((k, "names"))
            continue
        dh = dv = 0.0
        for x, y in zip(A, B):
            d = math.dist(x[7:], y[7:])
            if x[6] == "H":
                dh = max(dh, d)
            else:
                dv = max(dv, d)
        worst_heavy, worst_h = max(worst_heavy, dv), max(worst_h, dh)
        cats["same atoms; heavy max shift %s" % ("0.000" if dv < 0.0005 else "<=0.01" if dv <= 0.01 else ">0.01")] += 1
        if dv > 0.01:
            examples.append((k, round(dv, 3), round(dh, 3)))
print("differing complexes:", n_diff)
for c, n in cats.most_common():
    print(" ", n, c)
print("worst heavy-atom shift (A):", round(worst_heavy, 4), " worst hydrogen shift (A):", round(worst_h, 3))
print("examples:", examples[:8])
