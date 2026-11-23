"""Screen existing trajectories for the DD-223 PBC imaging defect.

READ-ONLY. Opens trajectories, writes nothing, changes nothing, and
declares no result invalid.

WHY THIS EXISTS

DD-223 established that `trajectory_preparation.py`'s single
`-pbc mol` pass does not place separate molecules in a common periodic
image, so an analysed group spanning more than one molecule -- i.e.
every protein-ligand complex -- can be reassembled piecewise across
images. DD-223 also established that the defect leaves "no error, no
warning, and no signal in the output files", so no prior result can be
cleared by reading its CSVs.

The owner's disposition (DD-223 addendum, 2026-09-07) attached a
condition to this: **no historical result is casually declared invalid;
the backbone-extent diagnostic identifies which trajectories are
affected first.** "Produced before the fix" is not a finding. "This
trajectory has frames whose backbone extent exceeds its box" is.

THE MEASUREMENT

Backbone spatial extent per frame -- max minus min coordinate along each
axis -- compared against the box vector. DD-223 chose it because it
"requires no reference structure and no superposition, so it cannot
itself be confounded" by the artefact it detects.

A connected object cannot be larger than its periodic box. A frame whose
extent exceeds the box is therefore torn, with certainty rather than
suspicion. The converse is weaker and is reported as such: an extent
under the box does not prove a frame is untorn, only that this test
does not detect tearing. A complex split across a face can, in
principle, still fit. The test is a POSITIVE detector, and it is read
that way.

WHAT IT MEASURES ON

The trajectory the analyzers actually read -- `analysis/trajectory/
whole.{gro,xtc}` -- not the raw production output. That is where the
defect manifests and what every recorded number was computed from.

VALIDATION OF THE INSTRUMENT ITSELF (2026-09-07)

Before any result from this tool was recorded, the tool was run on a
positive control: the UOX 25 ns gate's arm-1 raw trajectory, prepared
through a faithful reproduction of the pre-fix code path (`make_ndx`
merged Protein|MOL group, then a single `gmx trjconv -pbc mol -center`
pass). DD-223's own evidence, measured independently on that run,
records 148/2501 frames over an 11.48 nm box, max extent 16.579 nm.
This tool returned exactly that: 148/2501 frames over, 16.579 nm
max extent. The raw (wrapped) trajectory under the same test shows
only 2/2501 barely over -- the tearing the defect causes lives in the
PREPARED trajectory, which is what this tool and the screen both
measure.

THE SINGLE-CHAIN BLIND SPOT, AND THE ALL-ATOM EXTENT

The backbone extent cannot fire for a single-chain protein: `-pbc mol`
makes each *molecule* whole, a single-chain protein is one molecule,
and its backbone can therefore never exceed the box -- even when the
ligand sits in a different image, which is exactly the silent failure
mode DD-223 flags for `interaction_persistence`. Most corpus systems
are single-chain, so the backbone test alone would have almost no power
over the population that matters.

`whole.gro`/`whole.xtc` contain exactly the analysed group -- protein
AND ligand -- so the ALL-ATOM extent (every atom of the prepared
trajectory, not just backbone) does detect protein-vs-ligand tearing:
the analysed group spans two molecules, and a frame where the ligand
is reassembled in another image has an all-atom extent exceeding the
box. This tool therefore computes BOTH extents per frame and reports
torn frames if EITHER exceeds the box. The backbone extent remains
reported separately because it is DD-223's original instrument and the
positive control validates against it.

Usage:
    python validation/screen_pbc_impact.py <run-dir> [<run-dir> ...]
    python validation/screen_pbc_impact.py --json <run-dir> ...

Exit code is 1 if any screened trajectory has affected frames, so this
is usable as a gate.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""
from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Optional


@dataclass
class ScreenResult:
    run: str
    status: str          # affected | not_detected | unscreenable
    frames: int = 0
    frames_over_box: int = 0
    max_extent_nm: Optional[float] = None
    max_all_atom_extent_nm: Optional[float] = None
    box_min_nm: Optional[float] = None
    note: str = ""

    @property
    def affected(self) -> bool:
        return self.status == "affected"


def _find_prepared(run: Path) -> Optional[tuple[Path, Path]]:
    """Locate the trajectory the analyzers read, if it was retained."""
    for base in (run / "analysis" / "trajectory",
                 run / "run_output" / "analysis" / "trajectory"):
        gro, xtc = base / "whole.gro", base / "whole.xtc"
        if gro.is_file() and xtc.is_file():
            return gro, xtc
    return None


def screen(run: Path) -> ScreenResult:
    found = _find_prepared(run)
    if found is None:
        return ScreenResult(
            run=str(run), status="unscreenable",
            note="no analysis/trajectory/whole.{gro,xtc}; the prepared "
                 "trajectory was not retained. This is NOT evidence the run "
                 "is unaffected -- it is absence of evidence, and must be "
                 "reported as such.",
        )
    try:
        import MDAnalysis as mda
    except ImportError:
        return ScreenResult(run=str(run), status="unscreenable",
                            note="MDAnalysis unavailable")

    gro, xtc = found
    try:
        u = mda.Universe(str(gro), str(xtc))
        # The prepared trajectory contains exactly the analysed group
        # (protein and ligand -- see `trajectory_preparation.py`), so
        # all atoms of the Universe ARE the analysed group. The backbone
        # subset is DD-223's original instrument; the all-atom extent is
        # the single-chain-hardened one (see module docstring).
        bb = u.select_atoms("backbone")
        if not bb:
            return ScreenResult(run=str(run), status="unscreenable",
                                note="no backbone atoms selected")
        all_atoms = u.atoms
        n = over = 0
        over_bb = over_all = 0
        max_extent = max_all_extent = 0.0
        box_min = None
        for ts in u.trajectory:
            n += 1
            pos = bb.positions
            extent = float((pos.max(axis=0) - pos.min(axis=0)).max()) / 10.0
            pos_a = all_atoms.positions
            extent_a = float((pos_a.max(axis=0) - pos_a.min(axis=0)).max()) / 10.0
            max_extent = max(max_extent, extent)
            max_all_extent = max(max_all_extent, extent_a)
            box = ts.dimensions
            if box is None or box[0] <= 0:
                continue
            b = float(min(box[:3])) / 10.0
            box_min = b if box_min is None else min(box_min, b)
            over_bb += extent > b
            over_all += extent_a > b
        over = over_bb + over_all
    except Exception as exc:  # pragma: no cover - depends on real files
        return ScreenResult(run=str(run), status="unscreenable",
                            note=f"{type(exc).__name__}: {exc}")

    if over:
        note = (f"frames exceed the box: this trajectory IS torn in those "
                f"frames (backbone: {over_bb}, all-atom: {over_all})")
    else:
        note = ("no frame exceeds the box on either extent. This test did "
                "not detect tearing; it is a positive detector and does "
                "not prove absence.")

    return ScreenResult(
        run=str(run),
        status="affected" if over else "not_detected",
        frames=n, frames_over_box=over,
        max_extent_nm=round(max_extent, 3),
        max_all_atom_extent_nm=round(max_all_extent, 3),
        box_min_nm=round(box_min, 3) if box_min is not None else None,
        note=note,
    )


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("runs", nargs="+", type=Path)
    ap.add_argument("--json", action="store_true", help="machine-readable output")
    args = ap.parse_args(argv)

    results = [screen(r) for r in args.runs]

    if args.json:
        print(json.dumps([asdict(r) for r in results], indent=2))
    else:
        print(f"{'run':<52}{'status':<15}{'over/frames':>14}{'bb ext':>9}{'all ext':>9}{'box':>8}")
        for r in results:
            ext = f"{r.max_extent_nm:.3f}" if r.max_extent_nm is not None else "-"
            ext_a = (f"{r.max_all_atom_extent_nm:.3f}"
                     if r.max_all_atom_extent_nm is not None else "-")
            box = f"{r.box_min_nm:.3f}" if r.box_min_nm is not None else "-"
            print(f"{Path(r.run).name[:50]:<52}{r.status:<15}"
                  f"{f'{r.frames_over_box}/{r.frames}':>14}{ext:>9}{ext_a:>9}{box:>8}")
        aff = [r for r in results if r.affected]
        uns = [r for r in results if r.status == "unscreenable"]
        print()
        print(f"  affected:      {len(aff)}")
        print(f"  not detected:  {len(results) - len(aff) - len(uns)}")
        print(f"  unscreenable:  {len(uns)}   (absence of evidence, not evidence of absence)")
        if aff:
            print("\nAFFECTED -- these have torn frames, with certainty:")
            for r in aff:
                print(f"  {r.run}  ({r.frames_over_box}/{r.frames} frames)")
        if uns:
            print("\nUNSCREENABLE -- report as unknown, never as clean:")
            for r in uns:
                print(f"  {r.run}: {r.note}")

    return 1 if any(r.affected for r in results) else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
