"""EV-BENCH-222: re-run Validation F Population B's P-xtal/F0 arm through the
real CLI (`dock2md build --mode md -l <CCD ideal>`) on the extracted inputs
the confirmatory run left in its artifact directory.

    PYTHONPATH=<tree>/src python validation/rerun_population_b_f0_cli.py \
        <out_dir> /mnt/d/Research_works/Dock2MD/validation_f/population_b_production

Classifies each case from the exit code and the typed refusal text. The
geometry of every build is guaranteed by DD-242 and was cross-checked with
`check_deposit_stereoisomer.py`.
"""
import os
import json, re, subprocess, sys
from pathlib import Path

# Data layout root; override off this machine (issue #119).
DATA_ROOT = Path(os.environ.get("DOCK2MD_DATA_ROOT", "/mnt/d/Research_works/Dock2MD"))

C = DATA_ROOT / "benchmark_data/validation_f/ccd/cache"


def classify(rc, text):
    for cls in ("ChiralInversionError", "StereochemicalAmbiguityError"):
        if cls in text:
            return cls
    if re.search(r"invert \d+ stereocentre", text):
        return "ChiralInversionError"
    if "near-planar" in text or "ambiguous geometry" in text:
        return "StereochemicalAmbiguityError"
    if rc == 0:
        return "OK"
    if re.search(r"not found|No ligand|could not find|Could not parse", text, re.I):
        return "input/identifier"
    return "other_error"


def main(out: Path, cases: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    OUT, R = out, cases
    rows = []
    for d in sorted(p for p in R.iterdir() if p.is_dir()):
        sid = d.name; pdb, ccd = sid.split("_", 1)
        r = subprocess.run(["dock2md", "build", "-r", str(d / f"{pdb}_protein.pdb"),
            "-d", str(d / f"{sid}_ligand.sdf"), "-l", str(C / f"{ccd}_ideal.sdf"),
            "--engine", "generic", "--mode", "md", "--include-hetatm", "--overwrite",
            "-o", str(OUT / sid / "f0")], capture_output=True, text=True, timeout=300)
        t = r.stdout + r.stderr
        row = {"system": sid, "f0_rc": r.returncode, "f0": classify(r.returncode, t),
               "f0_msg": next((l for l in t.splitlines() if l.startswith("ERROR: Dock2MD failed")), "")[:300]}
        rows.append(row); print(json.dumps(row), flush=True)
    (OUT / "rerun.json").write_text(json.dumps(rows, indent=1))


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
