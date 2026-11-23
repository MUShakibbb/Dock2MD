"""POST HOC analysis of T4 (not pre-specified; labelled post hoc wherever reported).

For every subject on which R1 returned ``mapping_dependent``, recompute R1 on all placements
and record which atoms carry the definite differences across placements. The question: is the
placement-dependence confined to symmetric phosphorus centres (and similar symmetric groups
where bond orders, not geometry, distinguish the atoms), or does it hide other centres?

    python -I validation/independent_stereo_check/posthoc_t4.py --results <run results.json> --out <new file.json>
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA_ROOT = Path(os.environ.get("DOCK2MD_DATA_ROOT", "/mnt/d/Research_works/Dock2MD"))
sys.path.insert(0, str(HERE))
import stereo_routes as sr  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    a = ap.parse_args()
    if a.out.exists():
        print(f"REFUSED: {a.out} exists", file=sys.stderr)
        return 2
    data = json.loads(a.results.read_text())["results"]
    rows = []
    for r in data:
        for subj, s in r["subjects"].items():
            if s.get("missing") or s["R1_rdkit"]["verdict"] != "mapping_dependent":
                continue
            cache = ("validation_f" if r["population"] == "registry" else "validation_f_c")
            ref = sr.read_ccd_ideal(DATA_ROOT / "benchmark_data" / cache / "ccd" / "cache" / f"{r['system'].split('_', 1)[1]}_ideal.sdf")
            path = Path(s["file"])
            coords = sr.read_pdb_ligand(path) if path.suffix.lower() == ".pdb" else sr.read_coordinates(path)
            placed_all, status, cap = sr.place_ccd_graph(ref, coords)
            verdicts, atoms = Counter(), Counter()
            for p in placed_all:
                r1 = sr.route_rdkit(ref, p)
                verdicts[r1["verdict"]] += 1
                for k in r1.get("definite_diffs", {}):
                    atoms[k] += 1
            symbols = sorted({k.rstrip("0123456789") for k in atoms})
            rows.append({"system": r["system"], "subject": subj, "n_matches": len(placed_all), "cap_hit": cap,
                         "verdicts_over_all_placements": dict(verdicts), "atoms_with_definite_diffs": dict(atoms),
                         "symbols": symbols, "class": "phosphorus_or_symmetric_only" if symbols and set(symbols) <= {"P"} else ("other_or_mixed" if symbols else "no_definite_diff")})
    summ = Counter((x["subject"], x["class"]) for x in rows)
    a.out.write_text(json.dumps({"POST_HOC": True, "n": len(rows), "summary": {f"{k[0]}|{k[1]}": v for k, v in summ.items()}, "rows": rows}, indent=1))
    print(json.dumps({f"{k[0]}|{k[1]}": v for k, v in summ.items()}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
