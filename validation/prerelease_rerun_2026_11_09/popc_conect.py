"""Are the 492 differing Population C PDBs different only in CONECT neighbor ORDER? Read-only."""
from collections import Counter
from pathlib import Path

new = Path("/mnt/d/Research_works/Dock2MD/Claude/prerelease_rerun_2026-11-09/t2_popc")
old = Path("/mnt/d/Research_works/Dock2MD/validation_f_c/population_c_rerun_2026-11-02")


def parts(path):
    atoms, conect, other = [], {}, []
    for line in path.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            atoms.append(line)
        elif line.startswith("CONECT"):
            nums = line[6:].split()
            conect.setdefault(nums[0], []).extend(nums[1:])
        else:
            other.append(line)
    return atoms, {k: sorted(v) for k, v in conect.items()}, other


cat = Counter()
examples = []
for d in sorted(p for p in new.iterdir() if p.is_dir()):
    for f in d.rglob("*.pdb"):
        g = old / f.relative_to(new)
        if f.read_bytes() == g.read_bytes():
            continue
        a1, c1, o1 = parts(f)
        a2, c2, o2 = parts(g)
        if a1 != a2:
            cat["ATOM/HETATM lines differ"] += 1
            examples.append(str(f.relative_to(new)))
        elif o1 != o2:
            cat["other records differ"] += 1
            examples.append(str(f.relative_to(new)))
        elif c1 != c2:
            cat["CONECT content differs (multiset)"] += 1
            examples.append(str(f.relative_to(new)))
        else:
            cat["only CONECT neighbor order differs"] += 1
for k, v in cat.most_common():
    print(v, k)
print("examples of non-order differences:", examples[:6])
