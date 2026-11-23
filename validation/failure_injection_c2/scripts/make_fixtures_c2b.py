"""C2 block 2 (amendment 2): three fault classes Dock2MD is NOT specifically designed around (its negative-control registry
produced the seven classes of block 1). Writes <out_dir>/<ID>/<CASE>/ for CASE in X1, X2, X3 beside the block-1 fixtures, reusing
complex.pdb (CONTROL of the same ID) and sites.json. No tool is run. Usage: python make_fixtures_c2b.py <out_dir> <ID> [<ID> ...]
 X1 steric overlap: the whole ligand is moved rigidly along the line from its atom nearest to the protein to that protein heavy atom,
    until that pair is 2.0 A apart (pilot repair: at 1.0 A Dock2MD's covalent-contact check, built for NEG-004, fired; 2.0 A is a severe steric clash that lies outside that check's range). No bond record, no covalent claim.
 X2 stretched bond: the first terminal heavy atom of the ligand (degree 1, lowest index) is moved 0.8 A further from its neighbour
    along the bond, so a single bond is about 0.8 A too long. Ligand otherwise unchanged.
 X3 missing side-chain atoms: for the MET residue chosen as the MSE site in block 1, every atom beyond CB is deleted
    (the residue keeps N, CA, C, O, CB)."""
import json, math, shutil, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_fixtures_c2 as M

out = Path(sys.argv[1])
for cid in sys.argv[2:]:
    base = out / cid / "CONTROL"
    lines = (base / "complex.pdb").read_text().splitlines(keepends=True)
    sites = json.loads((out / cid / "sites.json").read_text())
    prot = [l for l in lines if l.startswith("ATOM")]
    lig = [l for l in lines if l.startswith("HETATM") and l[17:20] == "LIG"]
    lx = [M.xyz(l) for l in lig]
    # X1
    best = min(((math.dist(M.xyz(p), q), i, p) for p in prot for i, q in enumerate(lx)), key=lambda t: t[0])
    d, i, p = best
    px = M.xyz(p)
    u = M.unit(lx[i], px)
    shift = [u[k] * (d - 2.0) for k in range(3)]
    x1 = []
    for l in lines:
        if l.startswith("HETATM") and l[17:20] == "LIG":
            x, y, z = M.xyz(l)
            l = M.with_xyz(l, (x + shift[0], y + shift[1], z + shift[2]))
        x1.append(l)
    # X2 (bonds from the reference SDF; atom order of the SDF equals the LIG record order by construction)
    _, atoms, bonds = M.read_sdf(M.A / cid / f"{cid}_ligand.sdf")
    nb = {k: [] for k in range(len(atoms))}
    for a, b in bonds:
        nb[a].append(b); nb[b].append(a)
    t = next(k for k in range(len(atoms)) if len(nb[k]) == 1)
    nbr = nb[t][0]
    ux = M.unit(lx[nbr], lx[t])
    newp = [lx[t][k] + 0.8 * ux[k] for k in range(3)]
    x2, n = [], -1
    for l in lines:
        if l.startswith("HETATM") and l[17:20] == "LIG":
            n += 1
            if n == t:
                l = M.with_xyz(l, newp)
        x2.append(l)
    # X3
    km = tuple(sites["met_site"])
    keep = {" N  ", " CA ", " C  ", " O  ", " CB "}
    x3 = [l for l in lines if not (l.startswith("ATOM") and (l[21], int(l[22:26]), l[26]) == km and l[12:16] not in keep)]
    for case, txt in (("X1", x1), ("X2", x2), ("X3", x3)):
        d_ = out / cid / case
        d_.mkdir(parents=True, exist_ok=True)
        (d_ / "complex.pdb").write_text("".join(txt))
        shutil.copyfile(base / "ligand_ref.sdf", d_ / "ligand_ref.sdf")
    print(cid, "X1 min dist before", round(d, 2), "| X2 moved atom index", t, "| X3 residue", km)
