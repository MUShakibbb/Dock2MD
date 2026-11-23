"""
F-2b (DD-274): PLIP atom ids on a verbatim file with a serial hole, pinned by
EXACT id, through the real `dock2md interactions --complex-dir` entry point.

`interactions --complex-dir` (DD-183 item 7) hands each user file to PLIP
unchanged. PLIP 3.0.0's `fix_pdbline` rewrites any ATOM/HETATM whose serial
is not the previous one + 1 to the next consecutive number, and every id PLIP
reports is in that renumbered space. `plip_runner` copies those ids into
`protein_atom_ids`/`ligand_atom_ids` as if they were the file's serials, so
every id after a hole is off by the hole's size.

VAL-011's `complex_generic.pdb` has `TER 2243` followed by `ATOM 2251`:
serials 2244-2250 are absent. Measured 2026-09-28: every id after the hole
comes back 7 low, and every id before it is exact. A TER that carries its
own serial (223, 2243, 2295 here) causes no drift; only the true hole does.

The oracle is PLIP's own coordinate columns. Each recorded id must be the
serial of the atom at the coordinates PLIP reports for that contact. The
checks are equality, not direction, so an over-correction fails exactly as
the current -7 does. A residue-level check cannot see this.

The file goes through the real CLI rather than `PLIPRunner` +
`normalize_interactions` called directly, because two of DD-274's options
fix this in the `complex_directory` caller (normalising the file first, or
mapping ids back by coordinates). A direct call would never see such a fix,
and the strict xfail below would stay silently "xfailed" after a real fix.
If DD-274's refusal option is taken instead, the CLI writes no records,
`test_the_run_exercises_ids_on_both_sides_of_the_hole` fails, and this module
must be rewritten to assert the refusal.

Fixed by DD-274 (contract A, option 2): the caller maps PLIP's ids back to
this file's serials by coordinates. This pin caught the fix as a strict XPASS
through the real CLI, as designed, and its marker was removed; the
assertions are unchanged.

The pin encodes one design stance: a recorded id is a serial of the file the
USER supplied, since that is the only file they have. DD-274's option 1
(normalise through the serializer) must therefore also map ids back. If the
owner decides that ids refer to a normalised copy instead, rewrite the oracle
here.

Only hydrogen-bond and hydrophobic rows are pinned. Metal rows are left out
on purpose: which column carries the metal id is DD-271's subject (#239),
and this pin must not depend on that.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
import hashlib
import math
import os
import subprocess
import sys
from pathlib import Path

import pytest

# RDKit before PLIP/OpenBabel: the reverse import order segfaults here.
pytest.importorskip("rdkit.Chem")
pytest.importorskip("plip")

from dock2md.plip_runner import PLIPRunner  # noqa: E402


_REPO_ROOT = Path(__file__).resolve().parent.parent.parent
_COMPLEX = _REPO_ROOT / "validation" / "systems" / "VAL-011_1OYT_FSN" / "inputs" / "complex_generic.pdb"
# sha256 pinned in validation/systems/VAL-011_1OYT_FSN/assets.yaml
_SHA256 = "27b39407b774436cfa86a883c73870a1b6c02a49a1c4f117ce4ad2c4f3187d6b"

_LAST_BEFORE_HOLE = 2243   # the TER's serial; 2244-2250 are absent
_HOLE = range(2244, 2251)


def _serials_by_coordinate(pdb: Path) -> dict[tuple, int]:
    out = {}
    for line in pdb.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            out[xyz] = int(line[6:11])
    return out


def _true_serial(by_xyz: dict, coords):
    hits = [s for xyz, s in by_xyz.items() if math.dist(xyz, tuple(coords)) < 0.01]
    return hits[0] if len(hits) == 1 else None


@pytest.fixture(scope="module")
def cli_run(tmp_path_factory):
    """
    The real CLI on the pinned file, plus PLIP's own coordinates for the same
    contacts. No assertions here: a guard that raises inside a fixture would
    make the strict xfail below read as "xfailed" for the wrong reason.
    """

    from plip.exchange.report import BindingSiteReport

    if not _COMPLEX.is_file():
        pytest.skip(f"fixture missing: {_COMPLEX}")

    work = tmp_path_factory.mktemp("f2b")
    in_dir = work / "in"
    in_dir.mkdir()
    pdb = in_dir / "val011.pdb"
    pdb.write_bytes(_COMPLEX.read_bytes())
    out = work / "interactions.csv"

    # Measure THIS checkout's source, not whatever an editable install points at.
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join(
        [str(_REPO_ROOT / "src")] + [p for p in [env.get("PYTHONPATH")] if p]
    )
    proc = subprocess.run(
        [sys.executable, "-m", "dock2md", "interactions",
         "--complex-dir", str(in_dir), "--output", str(out), "--quiet"],
        capture_output=True, text=True, env=env, timeout=900,
    )
    rows = []
    if proc.returncode == 0 and out.is_file():
        with out.open(newline="") as handle:
            rows = [r for r in csv.DictReader(handle)
                    if r["interaction_type"] in ("hydrogen_bond", "hydrophobic")]

    # PLIP's own coordinates for each contact, keyed the way a CSV row can be
    # matched: type, protein residue, ligand residue, recorded distance.
    by_xyz = _serials_by_coordinate(pdb)
    truth = {}
    for interaction in PLIPRunner(work / "oracle").analyze(pdb).values():
        report = BindingSiteReport(interaction)
        for kind, feats, info, dist_key in (
            ("hydrogen_bond", report.hbond_features, report.hbond_info, "DIST_H-A"),
            ("hydrophobic", report.hydrophobic_features, report.hydrophobic_info, "DIST"),
        ):
            for row in info:
                r = dict(zip(feats, row))
                key = (kind, r["RESCHAIN"], str(r["RESNR"]), r["RESTYPE_LIG"],
                       str(r["RESNR_LIG"]), f"{float(r[dist_key]):.2f}")
                truth.setdefault(key, []).append((
                    _true_serial(by_xyz, r["LIGCOO"]),
                    _true_serial(by_xyz, r["PROTCOO"]),
                ))

    pairs, unmatched = [], []   # (reported id, true serial)
    for row in rows:
        key = (row["interaction_type"], row["protein_chain"], row["protein_resnum"],
               row["ligand_resname"], row["ligand_resnum"], f"{float(row['distance']):.2f}")
        candidates = truth.get(key, [])
        if len(candidates) != 1 or None in candidates[0]:
            unmatched.append(key)
            continue
        true_lig, true_prot = candidates[0]
        pairs.append((int(row["ligand_atom_ids"]), true_lig))
        pairs.append((int(row["protein_atom_ids"]), true_prot))

    return proc, pdb, pairs, unmatched


def test_the_pinned_file_has_the_serial_hole(cli_run):
    _, pdb, _, _ = cli_run
    assert hashlib.sha256(pdb.read_bytes()).hexdigest() == _SHA256
    serials = set(_serials_by_coordinate(pdb).values())
    assert not serials & set(_HOLE)
    assert _LAST_BEFORE_HOLE - 1 in serials and _HOLE.stop in serials


def test_the_run_exercises_ids_on_both_sides_of_the_hole(cli_run):
    proc, _, pairs, unmatched = cli_run
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert unmatched == [], f"CSV rows with no unique PLIP counterpart: {unmatched}"
    before = [p for p in pairs if p[1] <= _LAST_BEFORE_HOLE]
    after = [p for p in pairs if p[1] >= _HOLE.stop]
    assert len(before) >= 3 and len(after) >= 3, (
        "too few ids on one side of the hole for the exact-id checks to mean anything"
    )


def test_ids_before_the_hole_are_exact_serials(cli_run):
    """Holds today; a fix for F-2b must not shift these."""

    _, _, pairs, _ = cli_run
    before = [p for p in pairs if p[1] <= _LAST_BEFORE_HOLE]
    assert before and [p for p in before if p[0] != p[1]] == []


def test_ids_after_the_hole_are_exact_serials(cli_run):
    _, _, pairs, _ = cli_run
    after = [p for p in pairs if p[1] >= _HOLE.stop]
    assert after and [p for p in after if p[0] != p[1]] == []
