"""
F-2a: PLIP atom ids on files written by `serialize_complex_for_plip`, pinned
by EXACT id.

`plip_runner` treats every PLIP `*_orig_idx`/`*IDX` value as the PDB serial
of the file PLIP was handed. PLIP 3.0.0 does not read that serial: its
`PDBParser.parse_pdb` rebuilds the "original" id by counting atoms and adding
2 at every `TER`, on the assumption that a `TER` consumes a serial.
`serialize_complex_for_plip` writes a bare `TER` (no serial), so every atom
after it -- every ligand atom -- comes back one higher than its serial.
Measured on this complex: 5/5 ligand-side ids off by exactly +1, every
protein-side id exact.

The oracle is PLIP's own coordinate columns: each atom id Dock2MD RECORDS
(`InteractionRecord.protein_atom_ids`/`ligand_atom_ids`) must be the serial
of the atom sitting at the coordinates PLIP reports for it in the same row,
so the check holds wherever a fix lands. The checks are equality, not
direction. An off-by-one is the whole risk here, so
a fix that over-corrects to -1, or shifts the protein side too, fails
exactly as the current +1 does. A residue-level check (the DD-204 test's)
cannot see any of this, because the shifted id usually stays inside the
ligand residue.

DD-274 fixed F-2a: the serializer's `TER` now takes a serial, so the
ligand-side test is the regression guard (it was a strict xfail). The
protein-side test must keep passing, which rules out a fix that shifts
everything.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import hashlib
import math
from pathlib import Path

import pytest

# RDKit before PLIP/OpenBabel: the reverse import order segfaults here.
pytest.importorskip("rdkit.Chem")
pytest.importorskip("plip")

from dock2md.engine import BuildEngine  # noqa: E402
from dock2md.plip_runner import (  # noqa: E402
    PLIPRunner,
    normalize_interactions,
    serialize_complex_for_plip,
)
from dock2md.utils import BuildConfig  # noqa: E402


_REPO_ROOT = Path(__file__).resolve().parent.parent.parent
_SYSTEM = _REPO_ROOT / "validation" / "systems" / "VAL-005_1CIL_ETS"

# sha256 pinned in validation/systems/VAL-005_1CIL_ETS/assets.yaml
_PINNED = {
    _SYSTEM / "inputs" / "1CIL.pdb":
        "c4af75f00eee53c5ab4b7773a53047f71e4f7f7759bbce16b461e8fb6b2b09bf",
    _SYSTEM / "inputs" / "docked_smina.sdf":
        "ee09c82368efb1fb7f7a72cd10287784decba21aa11b229589fbd0619fd6d28d",
}


def _serials_by_coordinate(pdb: Path) -> dict[tuple, int]:
    out = {}
    for line in pdb.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            out[xyz] = int(line[6:11])
    return out


def _true_serial(by_xyz: dict, coords) -> int:
    hits = [s for xyz, s in by_xyz.items() if math.dist(xyz, tuple(coords)) < 0.01]
    assert len(hits) == 1, f"{len(hits)} atoms at PLIP's coordinates {coords}"
    return hits[0]


@pytest.fixture(scope="module")
def serialized_run(tmp_path_factory):
    """VAL-005 pose 1 through BuildEngine -> serializer -> real PLIP."""

    from plip.exchange.report import BindingSiteReport

    for path, sha in _PINNED.items():
        if not path.is_file():
            pytest.skip(f"fixture missing: {path}")
        assert hashlib.sha256(path.read_bytes()).hexdigest() == sha, path

    work = tmp_path_factory.mktemp("f2a")
    receptor = work / "receptor.pdb"
    receptor.write_text("".join(
        line for line in (_SYSTEM / "inputs" / "1CIL.pdb").read_text().splitlines(True)
        if line.startswith(("ATOM  ", "TER", "END"))
    ))

    complex_obj = BuildEngine(BuildConfig(
        receptor=receptor,
        docking=_SYSTEM / "inputs" / "docked_smina.sdf",
        ligand=None,
        output_directory=work / "build",
        poses="1",
        engine="generic",
        quiet=True,
    )).reconstruct(1)

    pdb = serialize_complex_for_plip(complex_obj, work / "plip")
    sets = PLIPRunner(work / "plip").analyze(pdb)

    #
    # The true serial of each contact atom, from PLIP's own coordinate
    # columns, in the order `normalize_interactions` emits records (per
    # site: hydrogen bonds, then hydrophobic contacts).
    #
    by_xyz = _serials_by_coordinate(pdb)
    expected = []   # (interaction_type, true ligand serial, true protein serial)
    for interaction in sets.values():
        report = BindingSiteReport(interaction)
        for row in report.hbond_info:
            r = dict(zip(report.hbond_features, row))
            expected.append(("hydrogen_bond", _true_serial(by_xyz, r["LIGCOO"]),
                             _true_serial(by_xyz, r["PROTCOO"])))
        for row in report.hydrophobic_info:
            r = dict(zip(report.hydrophobic_features, row))
            expected.append(("hydrophobic", _true_serial(by_xyz, r["LIGCOO"]),
                             _true_serial(by_xyz, r["PROTCOO"])))

    #
    # What Dock2MD actually emits -- so the check holds whether a fix lands
    # in the serializer or in the id normalization.
    #
    records = [
        r for r in normalize_interactions(
            sets, identifier="VAL-005", pose=1, docking_score=None,
            ligand_source="docking_pose",
            chemistry_basis="docking_engine_native_chemistry",
        )
        if r.interaction_type in ("hydrogen_bond", "hydrophobic")
    ]
    assert [r.interaction_type for r in records] == [e[0] for e in expected]

    ligand_pairs = [(r.ligand_atom_ids, str(e[1])) for r, e in zip(records, expected)]
    protein_pairs = [(r.protein_atom_ids, str(e[2])) for r, e in zip(records, expected)]
    return ligand_pairs, protein_pairs, records


def test_the_run_exercises_both_sides(serialized_run):
    ligand_pairs, protein_pairs, records = serialized_run
    assert len(ligand_pairs) >= 3 and len(protein_pairs) >= 3, (
        "too few contacts for the exact-id checks below to mean anything"
    )
    assert records


def test_protein_side_ids_are_exact_serials(serialized_run):
    """Holds today; a fix for F-2a must not shift the protein side."""

    _, protein_pairs, _ = serialized_run
    assert [(rep, true) for rep, true in protein_pairs if rep != true] == []


def test_ligand_side_ids_are_exact_serials(serialized_run):
    """Was a strict xfail (+1 on every ligand id) until DD-274 numbered the TER."""

    ligand_pairs, _, _ = serialized_run
    assert [(rep, true) for rep, true in ligand_pairs if rep != true] == []
