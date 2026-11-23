"""§6.1 gate diagnostic: per-arm block statistics, no cross-arm comparison.

Scope is set by the pre-registration's §6.1 amendment and is deliberately
narrow. The gate exists to answer ONE question: is a 100 ns production
trajectory likely to sample stably and interpretably? It is not evidence
for or against the benchmark hypothesis, in either direction.

DELIBERATELY NOT READ -- these are the pre-registered endpoint
quantities, and reading them at the gate is what §6.1 forbids:
    interaction_occupancy.csv
    frame_interactions.csv
Nothing in this file opens them. Every quantity below is a stability
diagnostic.

The per-arm rule matters more than which observable is used: reading a
quantity WITHIN one arm to judge whether that trajectory behaves is
diagnostics; comparing it BETWEEN arms is scoring the hypothesis. So
this prints each arm separately and never differences them -- including
ligand_rmsd, which is primary endpoint 2 and permitted here per arm
only.

Blocks are 0-5, 5-10, 10-15, 15-20, 20-25 ns per the amendment. The
question asked of each block is whether the observable is approaching a
plateau or still drifting systematically, so both the block means and a
linear drift over the final 15 ns are reported.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

BLOCKS = [(0, 5000), (5000, 10000), (10000, 15000), (15000, 20000), (20000, 25000)]


def load(path: Path) -> tuple[list[str], list[list[float]]]:
    if not path.is_file():
        return [], []
    with path.open(newline="") as fh:
        rows = list(csv.reader(fh))
    head, out = rows[0], []
    for r in rows[1:]:
        vals = []
        for x in r:
            try:
                vals.append(float(x))
            except ValueError:
                vals.append(float("nan"))
        out.append(vals)
    return head, out


def stats(vals: list[float]) -> tuple[float, float]:
    vals = [v for v in vals if v == v]
    if not vals:
        return float("nan"), float("nan")
    m = sum(vals) / len(vals)
    sd = (sum((v - m) ** 2 for v in vals) / len(vals)) ** 0.5
    return m, sd


def drift(times: list[float], vals: list[float], t_from: float) -> float:
    """Least-squares slope over the tail, per ns -- 'still moving?'"""
    pts = [(t, v) for t, v in zip(times, vals) if t >= t_from and v == v]
    if len(pts) < 3:
        return float("nan")
    n = len(pts)
    mt = sum(p[0] for p in pts) / n
    mv = sum(p[1] for p in pts) / n
    num = sum((p[0] - mt) * (p[1] - mv) for p in pts)
    den = sum((p[0] - mt) ** 2 for p in pts)
    return (num / den) * 1000.0 if den else float("nan")  # per ns


def column(head: list[str], rows: list[list[float]], name: str):
    if name not in head:
        return [], []
    i = head.index(name)
    t = [r[0] for r in rows if len(r) > i]
    v = [r[i] for r in rows if len(r) > i]
    return t, v


def report_series(label: str, t: list[float], v: list[float], unit: str, fmt="%.4f"):
    if not v:
        print(f"  {label:<28} (not available)")
        return
    print(f"  {label}  [{unit}]")
    for lo, hi in BLOCKS:
        sel = [x for tt, x in zip(t, v) if lo <= tt < hi]
        m, sd = stats(sel)
        bar = f"{lo//1000:>2}-{hi//1000:<2} ns"
        print(f"      {bar}   mean {fmt % m}   sd {fmt % sd}   n={len(sel)}")
    d = drift(t, v, 10000.0)
    print(f"      drift over final 15 ns: {d:+.5f} {unit}/ns")


def main(arm_dir: Path, arm_name: str) -> None:
    a = arm_dir / "run_output" / "analysis"
    print("=" * 68)
    print(f"ARM: {arm_name}")
    print("=" * 68)

    h, r = load(a / "rmsd.csv")
    t, v = column(h, r, "rmsd_nm")
    report_series("protein backbone RMSD", t, v, "nm")

    h, r = load(a / "ligand_rmsd.csv")
    t, v = column(h, r, "rmsd_nm")
    report_series("ligand RMSD to crystal pose", t, v, "nm")

    h, r = load(a / "radius_of_gyration.csv")
    if h:
        col = [c for c in h if c != "time_ps"][0]
        t, v = column(h, r, col)
        report_series(f"radius of gyration ({col})", t, v, "nm")

    h, r = load(a / "sasa.csv")
    for col in ("complex_sasa_nm2", "ligand_sasa_nm2"):
        t, v = column(h, r, col)
        report_series(col, t, v, "nm2", "%.2f")

    h, r = load(a / "thermodynamics.csv")
    for col, unit, f in (("Temperature", "K", "%.3f"),
                         ("Pressure", "bar", "%.2f"),
                         ("Density", "kg/m3", "%.2f"),
                         ("Potential", "kJ/mol", "%.1f")):
        t, v = column(h, r, col)
        report_series(col, t, v, unit, f)

    h, r = load(a / "ligand_com.csv")
    if h:
        cols = [c for c in h if c != "time_ps"][:3]
        if len(cols) == 3:
            xs = [column(h, r, c)[1] for c in cols]
            t = [row[0] for row in r]
            x0 = [s[0] for s in xs]
            disp = [sum((s[i] - x0[k]) ** 2 for k, s in enumerate(xs)) ** 0.5
                    for i in range(len(t))]
            report_series("ligand COM displacement from t=0", t, disp, "nm")
    print()


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2])
