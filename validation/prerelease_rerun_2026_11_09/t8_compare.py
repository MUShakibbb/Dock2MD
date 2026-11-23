"""T8 arm 1: new tree vs 2026-11-08 results, entry by entry. Read-only."""
import json
import re

old = json.load(open("/mnt/d/Research_works/Dock2MD/validation_f/t8_md_scope_probe_2026-11-08/results.json"))
new = json.load(open("/mnt/d/Research_works/Dock2MD/Claude/prerelease_rerun_2026-11-09/t8_arm1/results.json"))
print("old tree", old["tree_sha"][:8], "new tree", new["tree_sha"][:8], "| new complete:", new["complete"], "src_dirty:", new["src_dirty"])
ro = {e["entry"]: e for e in old["entries"]} if "entries" in old else None
rn = {e["entry"]: e for e in new["entries"]} if "entries" in new else None
if ro is None:
    key = [k for k, v in old.items() if isinstance(v, list)][0]
    ro = {e["entry"]: e for e in old[key]}
    rn = {e["entry"]: e for e in new[key]}


def last(e):
    ll = e.get("last_lines") or []
    text = " ".join(ll) if isinstance(ll, list) else str(ll)
    m = re.search(r"DOCK2MD_OUTCOME:[^\n]*", text)
    return (m.group(0) if m else text[-110:]).strip()


diff_class = diff_msg = 0
for k in ro:
    a, b = ro[k], rn.get(k)
    same_class = a["classification_provisional"] == b["classification_provisional"]
    same_msg = last(a) == last(b)
    diff_class += not same_class
    diff_msg += not same_msg
    flag = "" if same_class else "   <== CLASS CHANGED"
    print(f"{k:5s} {a['classification_provisional']:20s} -> {b['classification_provisional']:20s}{flag}")
    if not same_msg:
        print("      old outcome:", last(a)[:150])
        print("      new outcome:", last(b)[:150])
print("entries", len(ro), "| class changes", diff_class, "| outcome-line changes", diff_msg)
