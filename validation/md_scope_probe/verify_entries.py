import gzip, sys, urllib.request
from pathlib import Path
import gemmi

d = Path(sys.argv[1])
std = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}
for pid in sys.argv[2:]:
    p = d / f"{pid}.cif.gz"
    if not p.exists():
        p.write_bytes(urllib.request.urlopen(urllib.request.Request(f"https://files.rcsb.org/download/{pid}.cif.gz", headers={"User-Agent": "t8"}), timeout=120).read())
    st = gemmi.make_structure_from_block(gemmi.cif.read_string(gzip.decompress(p.read_bytes()).decode()).sole_block())
    c = {}
    for ch in st[0]:
        for r in ch:
            c[r.name] = c.get(r.name, 0) + 1
    cov = [(cn.partner1.res_id.name, cn.partner1.atom_name, cn.partner2.res_id.name, cn.partner2.atom_name) for cn in st.connections if cn.type == gemmi.ConnectionType.Covale]
    print(pid, round(st.resolution, 2), len(st[0]), "chains", {k: v for k, v in c.items() if k not in std and k != "HOH"}, "covale:", cov[:4], flush=True)
