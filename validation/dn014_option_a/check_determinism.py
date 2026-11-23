"""Re-run S1 on selected inputs under this build; compare each SDF to the first run's (ignoring the timestamp line)."""
import json, os, subprocess, sys
from pathlib import Path
R = Path("/mnt/d/Research_works/Dock2MD/dn014_option_a/results")
build = Path(sys.prefix).name
obabel = str(Path(sys.prefix) / "bin" / "obabel")
env = {k: v for k, v in os.environ.items() if not k.startswith("BABEL")}
cmp = json.loads((R / "obabel_comparison.json").read_text())["S1"]
first = json.loads((R / build / "obabel_results.json").read_text())["results"]
cmds = {r["key"]: r["cmd"] for r in first if r["surface"] == "S1"}
keys = list(cmp["discordant"]) + [k for k in sorted(cmds) if k not in cmp["discordant"]][:20]
tmp = R / "determinism" / build
tmp.mkdir(parents=True, exist_ok=True)
def body(p):
    lines = Path(p).read_text().splitlines()
    return [l for i, l in enumerate(lines) if i != 1]  # line 2 of a molfile is the program/timestamp line
diff = []
for k in keys:
    c = list(cmds[k]); orig = c[c.index("-O") + 1]
    new = str(tmp / Path(orig).name); c[c.index("-O") + 1] = new
    subprocess.run(c, capture_output=True, env=env)
    if body(orig) != body(new):
        diff.append(k)
print(json.dumps({"build": build, "rechecked": len(keys), "differs_from_own_first_run": diff}))
