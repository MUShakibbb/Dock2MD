"""Read-only candidate search for the T8 scope probe. Selection rule (fixed before looking):
for each feature class, take RCSB full-text hits (X-ray, resolution <= 2.5, released before 2020-01-01,
sorted by release date ascending, first 40), download each mmCIF into <out>/<id>.cif.gz, and keep the first
entry for which the stated mmCIF test holds. Fixed named entries are checked the same way.

Usage: python -I t8_candidates.py <NEW empty out dir>
"""
import gzip, json, sys, urllib.request
from pathlib import Path
import gemmi

out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=False)


def search(text: str, extra=None, rows=40):
    nodes = [
        {"type": "terminal", "service": "full_text", "parameters": {"value": text}},
        {"type": "terminal", "service": "text", "parameters": {"attribute": "exptl.method", "operator": "exact_match", "value": "X-RAY DIFFRACTION"}},
        {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.resolution_combined", "operator": "less_or_equal", "value": 2.5}},
        {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_accession_info.initial_release_date", "operator": "less", "value": "2020-01-01"}},
    ] + (extra or [])
    q = {"query": {"type": "group", "logical_operator": "and", "nodes": nodes}, "return_type": "entry",
         "request_options": {"paginate": {"start": 0, "rows": rows}, "sort": [{"sort_by": "rcsb_accession_info.initial_release_date", "direction": "asc"}]}}
    req = urllib.request.Request("https://search.rcsb.org/rcsbsearch/v2/query", data=json.dumps(q).encode(), headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as r:
        data = json.load(r) if r.status == 200 else {}
    return [x["identifier"] for x in data.get("result_set", [])]


def fetch(pid: str) -> gemmi.Structure | None:
    p = out / f"{pid}.cif.gz"
    try:
        if not p.exists():
            req = urllib.request.Request(f"https://files.rcsb.org/download/{pid}.cif.gz", headers={"User-Agent": "dock2md-t8"})
            p.write_bytes(urllib.request.urlopen(req, timeout=120).read())
        return gemmi.make_structure_from_block(gemmi.cif.read_string(gzip.decompress(p.read_bytes()).decode()).sole_block())
    except Exception:
        return None


def comps(st):
    c = {}
    for m in [st[0]]:
        for ch in m:
            for r in ch:
                c[r.name] = c.get(r.name, 0) + 1
    return c


def n_chains(st):
    return len(st[0])


TESTS = {
    "apo_protein": ("lysozyme", lambda c, st: not any(k for k in c if k not in gemmi_std and k not in ("HOH",)) ),
    "selenomethionine": ("selenomethionine SeMet", lambda c, st: c.get("MSE", 0) >= 2),
    "glycoprotein": ("glycoprotein N-glycosylation N-acetylglucosamine", lambda c, st: c.get("NAG", 0) >= 1 and sum(1 for k in c if k in ("NAG", "BMA", "MAN", "FUC", "GAL")) >= 3),
    "fes_cluster": ("iron-sulfur cluster ferredoxin 4Fe-4S", lambda c, st: c.get("SF4", 0) >= 1 or c.get("FES", 0) >= 1),
    "covalent_inhibitor": ("covalent inhibitor cysteine kinase", lambda c, st: len(st.connections) > 0 and any(cn.type == gemmi.ConnectionType.Covale and ({cn.partner1.res_id.name, cn.partner2.res_id.name} & {"CYS"}) and not ({cn.partner1.res_id.name, cn.partner2.res_id.name} <= {"CYS"}) and not ({cn.partner1.res_id.name, cn.partner2.res_id.name} & {"HOH"}) for cn in st.connections)),
    "phospho_residue": ("phosphoserine phosphorylated kinase", lambda c, st: c.get("SEP", 0) + c.get("TPO", 0) + c.get("PTR", 0) >= 1),
    "membrane_protein": ("G protein-coupled receptor membrane", lambda c, st: True),
}
gemmi_std = set(gemmi.find_tabulated_residue(n).name for n in ["ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"])
res = {}
for klass, (text, test) in TESTS.items():
    if klass in ("membrane_protein",):
        continue
    ids = search(text)
    chosen, tried = None, 0
    for pid in ids:
        st = fetch(pid); tried += 1
        if st is None:
            continue
        c = comps(st)
        try:
            ok = test(c, st)
        except Exception:
            ok = False
        if ok:
            chosen = (pid, st.resolution, len(st[0]), {k: v for k, v in c.items() if k not in gemmi_std and k != "HOH"})
            break
    res[klass] = {"first_passing": chosen, "tried": tried, "n_hits": len(ids)}
    print(klass, json.dumps(res[klass], default=str)[:700], flush=True)
# fixed named entries: report features only
for pid in ["1AKI", "1A6M", "1RX2", "1ATP", "1TUP", "2RH1", "2J5F", "2FDN", "3KS3", "1CIL"]:
    st = fetch(pid)
    if st is None:
        print(pid, "MISSING"); continue
    c = comps(st)
    print(pid, f"{st.resolution:.2f}", len(st[0]), "chains", {k: v for k, v in c.items() if k not in gemmi_std and k != "HOH"}, "connections", len(st.connections), flush=True)
