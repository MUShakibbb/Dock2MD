"""Byte identity of Population C built outputs: new tree vs 2026-11-02 rerun. Read-only."""
import hashlib
from collections import Counter
from pathlib import Path

new = Path("/mnt/d/Research_works/Dock2MD/Claude/prerelease_rerun_2026-11-09/t2_popc")
old = Path("/mnt/d/Research_works/Dock2MD/validation_f_c/population_c_rerun_2026-11-02")
print("old dir sample:", sorted(p.name for p in old.iterdir())[:4])
sid = "10DJ_H8H"
print("new files:", sorted(str(p.relative_to(new / sid)) for p in (new / sid).rglob("*") if p.is_file())[:8])
print("old files:", sorted(str(p.relative_to(old / sid)) for p in (old / sid).rglob("*") if p.is_file())[:8] if (old / sid).exists() else "no such dir")
same = differ = missing = 0
kinds = Counter()
diff_ex = []
for d in sorted(p for p in new.iterdir() if p.is_dir()):
    for f in d.rglob("*.pdb"):
        rel = f.relative_to(new)
        g = old / rel
        if not g.exists():
            missing += 1
            continue
        if hashlib.sha256(f.read_bytes()).hexdigest() == hashlib.sha256(g.read_bytes()).hexdigest():
            same += 1
        else:
            differ += 1
            if len(diff_ex) < 5:
                diff_ex.append(str(rel))
print("built .pdb files: identical", same, "| differ", differ, "| no counterpart in old", missing)
print("differing examples:", diff_ex)
