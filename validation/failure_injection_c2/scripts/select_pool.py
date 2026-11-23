"""C2 pool screen (structure only; no tool is run). Input: Astex Diverse Set (85) from EV-BENCH-300 download.
A complex is ELIGIBLE iff all of:
 E1 protein ATOM records contain only the 20 standard residues (HETATM, waters, cofactors, ions are dropped before injection);
 E2 >=1 CYS with SG and >=1 MET with SD;
 E3 no chain break: consecutive residues (same chain, file order) have C(i)-N(i+1) <= 2.0 A;
 E4 protein heavy atoms (ATOM records) <= 5000;
 E5 the ligand SDF holds exactly one molecule of 8 to 50 heavy atoms with 3D coordinates;
 E6 a gap site exists: three consecutive residues with every atom >= 8 A from every ligand atom, not at a chain end (3 residues from either end).
Output: pool.json (eligible ids in sorted order, excluded ids with reasons, per-id sites)."""
import json, math, os, sys
from collections import defaultdict
A = "/mnt/d/Research_works/Dock2MD/Claude/redocking_external_2026-11-12/astex_diverse_set"
STD = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
def d(a, b): return math.dist(a, b)
def read_sdf(p):
    L = open(p).read().split("$$$$")
    mols = [m for m in L if m.strip()]
    out = []
    for m in mols:
        t = m.strip("\n").split("\n")
        n = int(t[3][0:3]); atoms = []
        for l in t[4:4 + n]:
            atoms.append((float(l[0:10]), float(l[10:20]), float(l[20:30]), l[31:34].strip()))
        out.append(atoms)
    return out
res = {}
ids = sorted(os.listdir(A))
for s in ids:
    why = []
    prot = []
    for l in open(f"{A}/{s}/{s}_protein.pdb"):
        if l.startswith("ATOM"):
            prot.append(l)
    if any(l[17:20].strip() not in STD for l in prot): why.append("E1 nonstandard residue in ATOM records")
    heavy = [l for l in prot if l[76:78].strip() != "H"]
    keyres = defaultdict(list)  # (chain,resnum,icode)->atoms
    order = []
    for l in prot:
        k = (l[21], int(l[22:26]), l[26])
        if k not in keyres: order.append(k)
        keyres[k].append(l)
    cys = [k for k in order if keyres[k][0][17:20] == "CYS" and any(a[12:16] == " SG " for a in keyres[k])]
    met = [k for k in order if keyres[k][0][17:20] == "MET" and any(a[12:16] == " SD " for a in keyres[k])]
    if not cys or not met: why.append("E2 no CYS SG or no MET SD")
    brk = 0
    for a, b in zip(order, order[1:]):
        if a[0] != b[0]: continue
        c = [x for x in keyres[a] if x[12:16] == " C  "]; n = [x for x in keyres[b] if x[12:16] == " N  "]
        if not c or not n: brk += 1; continue
        pc = (float(c[0][30:38]), float(c[0][38:46]), float(c[0][46:54])); pn = (float(n[0][30:38]), float(n[0][38:46]), float(n[0][46:54]))
        if d(pc, pn) > 2.0: brk += 1
    if brk: why.append(f"E3 {brk} chain break(s)")
    if len(heavy) > 5000: why.append(f"E4 {len(heavy)} protein heavy atoms")
    try:
        mols = read_sdf(f"{A}/{s}/{s}_ligand.sdf")
    except Exception as e:
        mols = []; why.append("E5 ligand unreadable")
    lig = None
    if len(mols) != 1: why.append(f"E5 {len(mols)} ligand molecules")
    else:
        lig = [a for a in mols[0] if a[3] != "H"]
        if not 8 <= len(lig) <= 50: why.append(f"E5 {len(lig)} ligand heavy atoms")
    site = None
    if lig and not why:
        lxyz = [a[:3] for a in lig]
        chains = defaultdict(list)
        for k in order: chains[k[0]].append(k)
        far = {}
        for k in order:
            far[k] = min(d((float(x[30:38]), float(x[38:46]), float(x[46:54])), q) for x in keyres[k] for q in lxyz) >= 8.0
        # choose the longest chain; first window of 3 from 40 percent of the chain length stepping +1
        ch = max(chains, key=lambda c: len(chains[c])); rr = chains[ch]
        start = int(0.4 * len(rr))
        for i in list(range(start, len(rr) - 3)) + list(range(3, start)):
            w = rr[i:i + 3]
            if len(w) == 3 and 3 <= i <= len(rr) - 6 and all(far[k] for k in w):
                site = [list(k) for k in w]; break
        if site is None: why.append("E6 no gap site")
    res[s] = {"why": why, "site_gap": site}
elig = [s for s in ids if not res[s]["why"]]
json.dump({"eligible": elig, "all": res}, open(sys.argv[1], "w"), indent=1)
print(len(ids), "complexes;", len(elig), "eligible")
from collections import Counter
print(Counter(w.split()[0] for s in ids for w in res[s]["why"]))
print(elig)
