import json, math, statistics
from collections import Counter
from pathlib import Path

D = Path("/mnt/d/Research_works/Dock2MD/Claude/meeko_gate_2026-11-13")
p1 = json.loads((D / "phase1.json").read_text())
p2 = json.loads((D / "phase2.json").read_text())


def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


tot = sum(len(v) for v in p2.values())
fails = [(s, i, r) for s, v in p2.items() for i, r in enumerate(v) if r["rc"] != 0]
print(f"phase 2: {len(p2)} receptors, {tot} runs, {len(fails)} failures ({100 * len(fails) / tot:.1f} %; Wilson 95 % {100 * wilson(len(fails), tot)[0]:.1f} to {100 * wilson(len(fails), tot)[1]:.1f})")
print("failure types:", dict(Counter(("hydrogen-placement" if r["hydrogen_error"] else r["last"][:70]) for _, _, r in fails)))
by = Counter(s for s, _, _ in fails)
for s, k in by.items():
    n = len(p2[s]); lo, hi = wilson(k, n)
    print(f"  {s}: {k}/{n} ({100 * k / n:.0f} %; {100 * lo:.0f} to {100 * hi:.0f})")
print("receptors with at least one failure:", len(by), "of", len(p2))
print("distinct md5 among successes, per receptor:", Counter(len({r['md5'] for r in v if r['md5']}) for v in p2.values()))
ok_secs = [r["secs"] for v in p2.values() for r in v if r["rc"] == 0]
bad_secs = [r["secs"] for _, _, r in fails]
print(f"seconds per run: successes median {statistics.median(ok_secs):.1f}; failures median {statistics.median(bad_secs):.1f}")
# position of failures within each receptor's sequence of 20 (load drifted over time)
print("failure run indices:", {s: [i for ss, i, _ in fails if ss == s] for s in by})
# phase 1 refusals among warning receptors (not repeated)
ref = [s for s, r in p1.items() if r["rc"] != 0]
print("phase 1: refused once:", len(ref), "of", len(p1), "| of those with the template warning:", sum(1 for s in ref if p1[s]["warn"]), "| hydrogen-placement:", [s for s in ref if p1[s]["hydrogen_error"]])
# second attempt after a first failure (adjacent runs in sequence), where a failure is followed by another run
pairs = [(v[i]["rc"], v[i + 1]["rc"]) for v in p2.values() for i in range(len(v) - 1) if v[i]["rc"] != 0]
print("run after a failure: failed again", sum(1 for _, b in pairs if b != 0), "of", len(pairs))
