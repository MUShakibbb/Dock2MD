"""Do md_standard's explicit protocol values reproduce the defaults the md_basic-era runs relied on?

Both arms go through the shipped path (ExecutionPolicy -> resolve_stage_settings -> generate_mdp)
via validation/protocol_identity._generate_all, for each force-field family the template supports.
"""
import difflib
import sys
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "validation"))
from protocol_identity import _generate_all  # noqa: E402

tmpl_dir = REPO / "src" / "dock2md" / "templates"
rc = 0
for name, family in (("md_standard.yaml", "GAFF2"), ("md_charmm.yaml", "CHARMM")):
    std = yaml.safe_load((tmpl_dir / name).read_text(encoding="utf-8"))["protocol"]
    explicit = {k: v for k, v in std.items() if k not in ("advanced", "v2", "version")}
    explicit["production_length_ns"] = 1.0
    minimal = {"temperature_k": explicit["temperature_k"], "production_length_ns": 1.0}
    a = _generate_all(family, minimal)
    b = _generate_all(family, explicit)
    n_diff = 0
    for stage in a:
        if a[stage] != b[stage]:
            n_diff += 1
            print(f"{name} [{family}] {stage}: DIFFERS")
            for line in difflib.unified_diff(a[stage].splitlines(), b[stage].splitlines(), "defaults", "explicit", lineterm="", n=0):
                print("   ", line)
    print(f"{name} [{family}]: explicit-protocol keys = {sorted(explicit)}; stages differing = {n_diff}/{len(a)}")
    rc |= n_diff > 0
sys.exit(rc)
