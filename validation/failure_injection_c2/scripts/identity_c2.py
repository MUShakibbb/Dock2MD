"""C2 addition (pre-specified in protocol section 14): ligand identity in the topology each route produced from the fault-free
CONTROL input, checked by ligand_checker.py against the declared reference ligand. Descriptive; k of n per route.
Usage: python identity_c2.py <main_out> <fixtures> <ids_comma> <out_csv>"""
import csv, glob, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import ligand_checker as L

out, fx, ids, dest = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3].split(","), Path(sys.argv[4])
rows = []
for cid in ids:
    ref = L.declared_from_sdf(fx / cid / "CONTROL" / "ligand_ref.sdf")
    pairs = {
        "D": (out / "D" / cid / "CONTROL" / "ws" / "prep" / "system.top", out / "D" / cid / "CONTROL" / "ws" / "prep" / "system_ions.gro"),
        "B": (out / "B" / cid / "CONTROL" / "work" / "topol.top", out / "B" / cid / "CONTROL" / "work" / "solv_ions.gro"),
    }
    s = sorted(glob.glob(str(out / "S" / cid / "CONTROL" / "wd" / "md_files" / "md_run" / "*" / "topol.top")))
    if s:
        pairs["S"] = (Path(s[0]), Path(s[0]).with_name("solv_ions.gro"))
    for route in ("D", "B", "S"):
        if route not in pairs or not all(p.exists() for p in pairs[route]):
            rows.append({"id": cid, "route": route, "status": "no output", "detail": ""})
            continue
        v = L.compare(ref, L.rebuild_ligand(*pairs[route]))
        rows.append({"id": cid, "route": route, "status": v.status, "detail": v.detail})
with dest.open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["id", "route", "status", "detail"])
    w.writeheader()
    w.writerows(rows)
for route in ("D", "B", "S"):
    sel = [r for r in rows if r["route"] == route]
    print(route, {st: sum(1 for r in sel if r["status"] == st) for st in ("match", "mismatch", "unknown", "no output")})
