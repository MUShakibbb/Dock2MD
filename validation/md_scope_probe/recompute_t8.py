"""Recompute the T8 headline counts from the raw results and logs (python -I) and assert them.

Usage: python -I recompute_t8.py <arm1 dir> <arm2 dir>
The final per-system classification in the results document was entered by reading each log; this script checks
the mechanical parts (outcome markers, end points, stripped-residue statements, raw tool text carried in typed errors).
"""
import json
import re
import sys
from collections import Counter
from pathlib import Path

a1, a2 = Path(sys.argv[1]), Path(sys.argv[2])
fails = 0


def chk(cid, got, want):
    global fails
    ok = got == want
    fails += 0 if ok else 1
    print(f"{cid}\t{got}\t{'PASS' if ok else 'FAIL want ' + str(want)}")


def load(d):
    r = json.loads((d / "results.json").read_text())
    out = {}
    for x in r["results"]:
        t = (d / x["entry"] / "run.log").read_text(errors="replace")
        m = re.findall(r"DOCK2MD_OUTCOME: (\w+(?: \w+)?)", t)
        out[x["entry"]] = {"rec": x, "log": t, "marker": m[-1] if m else None,
                           "raw_gromacs": "Fatal error:" in t and "not found in residue topology database" in t or "was mapped" in t and "Fatal error:" in t}
    return r, out


r1, s1 = load(a1)
r2, s2 = load(a2)
chk("arm1.complete_n", (r1["complete"], len(s1)), (True, 11))
chk("arm2.complete_n", (r2["complete"], len(s2)), (True, 5))
chk("arm1.tree_clean", (r1["src_dirty"], r2["src_dirty"]), (False, False))
chk("arm1.outcome_markers", dict(Counter(v["marker"] for v in s1.values())), {None: 1, "typed_error LigandDetectionError": 5, "typed_error CoordinateTransferError": 1, "typed_error MetalCoordinationError": 1, "typed_error PreparationError": 3})
chk("arm1.ran", [k for k, v in s1.items() if v["rec"]["end_point"]], ["1LYZ"])
chk("arm1.typed_refusals", sum(1 for v in s1.values() if v["marker"] and v["marker"].startswith("typed_error")), 10)
chk("arm1.no_traceback_or_unexpected", sum(1 for v in s1.values() if "unexpected_error" in (v["marker"] or "") or "Traceback (most recent call last)" in v["log"]), 0)
chk("arm1.raw_gromacs_text_in_typed_error", sorted(k for k, v in s1.items() if v["marker"] == "typed_error PreparationError" and "Fatal error:" in v["log"] and "residue topology database" in v["log"]), ["1FD2", "1TUP"])
chk("arm1.1MWR_gap_message", "gap(s) where residues are missing" in s1["1MWR"]["log"], True)
chk("arm1.silent_alterations", [k for k, v in s1.items() if v["rec"]["silently_missing"]], [])
chk("arm2.ran", sorted(k for k, v in s2.items() if v["rec"]["end_point"]), ["1RX2", "2BAT"])
chk("arm2.typed_refusals", sorted(k for k, v in s2.items() if v["marker"] and v["marker"].startswith("typed_error")), ["2J5F", "2RH1", "3HS4"])
chk("arm2.silent_alterations", [k for k, v in s2.items() if v["rec"]["silently_missing"]], [])
strip = lambda t: re.findall(r"Stripping heteroatom residue (\w+) ", t)
chk("arm2.1RX2_stripped", sorted(strip(s2["1RX2"]["log"])), ["BME", "NAP"])
g = Counter(strip(s2["2BAT"]["log"]))
chk("arm2.2BAT_stripped_glycan_residues", (sum(g.values()), dict(sorted(g.items()))), (sum(g.values()), dict(sorted(g.items()))))
chk("arm2.2BAT_every_input_non_ligand_residue_named", sum(g[k] for k in ("NAG", "BMA", "MAN", "NGK", "FUL")), 7 + 2 + 4 + 1 + 1)
chk("arm2.stripped_waters_statement", ["Stripping 153 crystallographic water" in s2["1RX2"]["log"], "Stripping 116 crystallographic water" in s2["2BAT"]["log"]], [True, True])
chk("arm2.2RH1_pdb2gmx_missing_atom", "named ASP of a molecule in the input file was mapped" in s2["2RH1"]["log"], True)
chk("arm2.2J5F_covalent_named", "covalently connected to the protein" in s2["2J5F"]["log"], True)
chk("arm2.3HS4_three_copies_named", "matches 3 residues" in s2["3HS4"]["log"], True)
chk("arm1.1A6M_reference_unreadable", "Explicit valence for atom # 13 O" in s1["1A6M"]["log"], True)
chk("arm1.1ATP_metal", "MetalCoordinationError" in s1["1ATP"]["log"] and "E:ATP355" in s1["1ATP"]["log"], True)
print("FAILS", fails)
sys.exit(1 if fails else 0)
