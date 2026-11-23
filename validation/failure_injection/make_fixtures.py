"""
E4 failure-injection fixtures (protocol: docs/validation/E4_FAILURE_INJECTION_PROTOCOL_2026-11-07.md,
Amendment 1). Each case is the real 3HTB/JZ4 complex (corpus VAL-002) with exactly one edit.

Usage: python make_fixtures.py <out_dir>

Writes <out_dir>/<CASE>/ with the files both arms read. Deterministic; no Dock2MD import.
"""

from __future__ import annotations

import math
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
VAL002 = HERE.parent / "systems" / "VAL-002_3HTB_JZ4"
COMPLEX = VAL002 / "inputs" / "complex_generic.pdb"
POSES = VAL002 / "inputs" / "docked_smina.sdf"
REFERENCE = VAL002 / "reference" / "JZ4_ideal.sdf"


def _is_atom(line: str) -> bool:
    return line.startswith(("ATOM  ", "HETATM"))


def _resname(line: str) -> str:
    return line[17:20].strip()


def _resnum(line: str) -> int:
    return int(line[22:26])


def _xyz(line: str) -> tuple[float, float, float]:
    return float(line[30:38]), float(line[38:46]), float(line[46:54])


def _with_xyz(line: str, x: float, y: float, z: float) -> str:
    return f"{line[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{line[54:]}"


def _atom(lines: list[str], resname: str, resnum: int, name: str) -> str:
    for line in lines:
        if _is_atom(line) and _resname(line) == resname and _resnum(line) == resnum and line[12:16].strip() == name:
            return line
    raise KeyError(f"{resname} {resnum} {name} not found")


def _unit(a, b):
    d = [b[i] - a[i] for i in range(3)]
    n = math.sqrt(sum(c * c for c in d))
    return [c / n for c in d]


def _receptor(lines: list[str]) -> list[str]:
    return [line for line in lines if not (_is_atom(line) and _resname(line) == "JZ4")]


def main(out: Path) -> None:
    lines = COMPLEX.read_text().splitlines(keepends=True)
    cases: dict[str, dict[str, str]] = {}

    cases["CONTROL"] = {"complex.pdb": "".join(lines)}

    bare = "".join(line for line in lines if _is_atom(line) and _resname(line) == "JZ4") + "END\n"
    cases["NEG-001"] = {"complex.pdb": "".join(lines), "jz4_bare.pdb": bare}

    gap = [line for line in lines if not (line.startswith("ATOM  ") and _resnum(line) in (60, 61, 62))]
    cases["NEG-003"] = {"complex.pdb": "".join(gap)}

    cb = _xyz(_atom(lines, "CYS", 97, "CB"))
    sg = _xyz(_atom(lines, "CYS", 97, "SG"))
    u = _unit(cb, sg)
    target = [sg[i] + 1.82 * u[i] for i in range(3)]
    c4 = _xyz(_atom(lines, "JZ4", 167, "C4"))
    shift = [target[i] - c4[i] for i in range(3)]
    moved = []
    for line in lines:
        if _is_atom(line) and _resname(line) == "JZ4":
            x, y, z = _xyz(line)
            line = _with_xyz(line, x + shift[0], y + shift[1], z + shift[2])
        moved.append(line)
    link = "LINK         SG  CYS A  97                 C4  JZ4 A 167     1555   1555  1.82  \n"
    head = [l for l in moved if l.startswith("CRYST1")]
    rest = [l for l in moved if not l.startswith("CRYST1")]
    cases["NEG-004"] = {"complex.pdb": "".join(head + [link] + rest)}

    mse = []
    for line in lines:
        if line.startswith("ATOM  ") and _resname(line) == "MET" and _resnum(line) == 106:
            line = "HETATM" + line[6:17] + "MSE" + line[20:]
            if line[12:16] == " SD ":
                line = line[:12] + "SE  " + line[16:76] + "SE" + line[78:]
        mse.append(line)
    cases["NEG-005"] = {"complex.pdb": "".join(mse)}

    cb = _xyz(_atom(lines, "CYS", 54, "CB"))
    sg = _xyz(_atom(lines, "CYS", 54, "SG"))
    u = _unit(cb, sg)
    mo = [sg[i] + 2.4 * u[i] for i in range(3)]
    mo_line = f"HETATM 9001 MO    MO A 201    {mo[0]:8.3f}{mo[1]:8.3f}{mo[2]:8.3f}  1.00 20.00          MO  \n"
    out_lines = []
    for line in lines:
        if _is_atom(line) and _resname(line) == "JZ4" and mo_line not in out_lines:
            out_lines.append(mo_line)
        out_lines.append(line)
    cases["NEG-006"] = {"complex.pdb": "".join(out_lines)}

    receptor = "".join(_receptor(lines))
    sdf = POSES.read_text().splitlines(keepends=True)
    # header (3 lines) + counts line + 5 full atom records + half of the sixth
    truncated = "".join(sdf[:9]) + sdf[9][: len(sdf[9]) // 2]
    cases["NEG-007"] = {"receptor.pdb": receptor, "pose.sdf": truncated}
    zero = "".join(sdf[:3]) + "  0  0  0  0  0  0  0  0  0  0999 V2000\nM  END\n$$$$\n"
    cases["NEG-008"] = {"receptor.pdb": receptor, "pose.sdf": zero}

    for case, files in cases.items():
        d = out / case
        d.mkdir(parents=True, exist_ok=True)
        for name, text in files.items():
            (d / name).write_text(text)
        shutil.copyfile(REFERENCE, d / "JZ4_ideal.sdf")
        print(case, sorted(p.name for p in d.iterdir()))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
