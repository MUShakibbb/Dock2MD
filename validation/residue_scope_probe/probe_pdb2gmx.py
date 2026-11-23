"""
Real-`pdb2gmx` probe of the DD-471 / DD-474 residue-scope check.

The check (`dock2md.md_residue_scope`) must never refuse a receptor that `gmx pdb2gmx`
builds. This script measures that property: it mutates a small protein (`examples/
protein-only-apo/receptor.pdb`) into one case per residue name of interest, runs the
check and then the real `gmx pdb2gmx` on each, and reports

* VIOLATION: the check refused and `pdb2gmx` exited 0 (the property is false; exit status 1);
* gain: the check refused and `pdb2gmx` also failed (the intended direction);
* left over: `pdb2gmx` failed and the check passed (not caught, `pdb2gmx` gives its own text).

Needs GROMACS. The CHARMM36 port is optional and is driven through the package's own `-ter`
selection (`preparation_engine._select_charmm_termini`), as a real run would be.

    python validation/residue_scope_probe/probe_pdb2gmx.py \
        --gmx /usr/local/gromacs/bin/gmx --top /usr/local/gromacs/share/gromacs/top \
        --charmm-ff /path/to/charmm36-feb2026_cgenff-5.0.ff --out /path/to/scratch

Run from the repository root with `PYTHONPATH=<tree>/src` and `PYTHONNOUSERSITE=1`. Case
names, outcomes and the summary go to stdout; the per-case directories stay under `--out`.
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path

from dock2md import md_residue_scope as scope
from dock2md.preparation_engine import _select_charmm_termini

REPO = Path(__file__).resolve().parents[2]
BASE = REPO / "examples" / "protein-only-apo" / "receptor.pdb"


def _setname(line: str, name: str) -> str:
    if len(name) == 4:
        return line[:17] + name + line[21:]
    return line[:17] + name.rjust(3) + line[20:]


def _resid(line: str) -> tuple[str, str]:
    return (line[21], line[22:27])


def _hetatm(serial, atom, res, chain, num, x, y, z, elem) -> str:
    name = atom if len(atom) == 4 else " " + atom.ljust(3)
    rn = res if len(res) == 4 else res.rjust(3) + " "
    return f"HETATM{serial:5d} {name} {rn}{chain}{num:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {elem:>2s}"


def cases(base: list[str]):
    first, last = _resid(base[0]), _resid(base[-1])

    def rename_all(old, new):
        return [_setname(l, new) if l[17:20] == old else l for l in base]

    def rename_res(key, new):
        return [_setname(l, new) if _resid(l) == key else l for l in base]

    yield "base", base
    for n in ["HIS", "HID", "HIE", "HIP", "HISD", "HISE", "HISH", "HSD", "HSE", "HSP", "HISA", "HISB", "HIS1", "HISP"]:
        yield "his_" + n, rename_all("HIS", n)
    for src, news in [("LYS", ["LYN", "LYSN", "LYSH", "LSN", "LYP"]), ("GLU", ["GLH", "GLUH", "GLUP", "GLUD"]),
                      ("ASP", ["ASH", "ASPH", "ASPP", "ASPD"]), ("CYS", ["CYM", "CYX", "CYS2", "CYSH", "CYSD", "CYN"]),
                      ("ARG", ["ARGN", "ARN"]), ("GLN", ["QLN", "GLNH"]), ("TYR", ["TYM", "TYRN"])]:
        for n in news:
            yield f"{src}_{n}", rename_all(src, n)
    for n in ["NMET", "MET", "NASN", "ACE"]:
        yield "first_" + n, rename_res(first, n)
    for n in ["CASN", "CASP", "ASN", "NME", "CALA"]:
        yield "last_" + n, rename_res(last, n)
    for n in ["MSE", "HYP", "DAB", "ABU", "AIB", "ORN", "SEP", "TPO", "PTR", "NLE", "CSO", "KCX", "PCA", "DPR",
              "DAL", "NVA", "CYSH"]:
        yield "first_" + n, rename_res(first, n)
    nitrogen = next(l for l in base if _resid(l) == first and l[12:16].strip() == "N")
    x, y, z = float(nitrogen[30:38]), float(nitrogen[38:46]), float(nitrogen[46:54])
    ace = [_hetatm(1, "CH3", "ACE", "A", 0, x - 2.4, y, z, "C"), _hetatm(2, "C", "ACE", "A", 0, x - 1.3, y, z, "C"),
           _hetatm(3, "O", "ACE", "A", 0, x - 1.3, y + 1.2, z, "O")]
    body = [l for l in base if not (_resid(l) == last and l[12:16].strip() == "OXT")]
    carbon = next(l for l in base if _resid(l) == last and l[12:16].strip() == "C")
    x, y, z = float(carbon[30:38]), float(carbon[38:46]), float(carbon[46:54])
    for cap, atoms in [("NME", ["N", "C"]), ("NHE", ["N"]), ("NH2", ["N"]), ("NMA", ["N", "C"])]:
        tail = [_hetatm(3000 + i, a, cap, "A", 164, x + 1.3 + 1.4 * i, y, z, a[0]) for i, a in enumerate(atoms)]
        yield "cap_ACE_" + cap, ace + body + tail
    for ion in ["NA", "CL", "K", "MG", "CA", "ZN", "NA+", "CL-", "K+", "SOD", "CLA", "POT"]:
        a = ion.rstrip("+-")
        yield "B_ion_" + ion.replace("+", "p").replace("-", "m"), base + ["TER", _hetatm(2000, a, ion, "B", 1, 40, 40, 40, a[:2])]
    for w in ["HOH", "WAT", "SOL", "TIP3", "DOD", "TIP", "SPC", "T3P"]:
        yield "B_wat_" + w, base + ["TER", _hetatm(2000, "O", w, "B", 1, 40, 40, 40, "O")]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--gmx", required=True, help="path to the gmx binary")
    parser.add_argument("--top", required=True, type=Path, help="GROMACS share/gromacs/top directory")
    parser.add_argument("--charmm-ff", type=Path, default=None, help="a CHARMM36 port directory (optional)")
    parser.add_argument("--out", required=True, type=Path, help="scratch directory for the per-case runs")
    args = parser.parse_args()

    families = {"amber": ("amber14sb", args.top / "amber14sb.ff")}
    if args.charmm_ff is not None:
        families["charmm"] = (args.charmm_ff.name.removesuffix(".ff"), args.charmm_ff)

    base = [l for l in BASE.read_text().splitlines() if l.startswith(("ATOM", "HETATM"))]
    rows = []
    for family, (ff_name, ff_dir) in families.items():
        types = scope.load_residuetypes(ff_dir, [args.top])
        for label, lines in cases(base):
            workdir = args.out / family / label
            shutil.rmtree(workdir, ignore_errors=True)
            workdir.mkdir(parents=True)
            pdb = workdir / "in.pdb"
            pdb.write_text("\n".join(lines) + "\nEND\n")
            refused = sorted(r.name for r in scope.find_unsupported_residues(pdb, ff_dir, types))
            command = [args.gmx, "pdb2gmx", "-f", "in.pdb", "-o", "o.gro", "-p", "t.top", "-ff", ff_name,
                       "-water", "tip3p", "-ignh"]
            stdin = ""
            returncode = None
            if family == "charmm":
                try:
                    chosen = _select_charmm_termini(args.gmx, pdb, ff_name, "tip3p", workdir, 120)
                    command.append("-ter")
                    stdin = "".join(f"{i}\n" for i in chosen)
                except Exception:  # the package's own terminus probe refused: pdb2gmx fails here too
                    returncode = 99
            if returncode is None:
                returncode = subprocess.run(command, cwd=workdir, capture_output=True, text=True, input=stdin).returncode
            violation = bool(refused) and returncode == 0
            rows.append((family, label, refused, returncode, violation))
            print(f"{family:6s} {label:18s} refused={','.join(refused) or '-':10s} pdb2gmx={returncode}"
                  f"{'  <<< VIOLATION' if violation else ''}", flush=True)

    violations = [r for r in rows if r[4]]
    gains = [r for r in rows if r[2] and r[3] != 0]
    left = [r for r in rows if not r[2] and r[3] != 0]
    print(f"\ncases={len(rows)} violations={len(violations)} refused-and-rejected={len(gains)} "
          f"rejected-but-not-refused={len(left)}")
    for r in violations:
        print("VIOLATION", r[0], r[1], r[2])
    return 1 if violations else 0


if __name__ == "__main__":
    sys.exit(main())
