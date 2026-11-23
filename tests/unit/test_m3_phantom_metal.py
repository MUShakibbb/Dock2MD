"""M3 regression: a metal PLIP reports as coordinated to something OTHER
than this protein-ligand pair must never become an InteractionRecord, let
alone a fingerprint feature.

Drives `normalize_interactions` with a stubbed BindingSiteReport (unit
level -- no PLIP binary needed). F-3 / DD-275: the stub rows are the shapes
real PLIP 3.0.0 produces, measured in
tests/integration/test_r4_plip_metal_ownership_real.py -- the earlier stub
used one HIS/LIG row for every location, including a `ligand` row PLIP
cannot produce and a bare `protein` location PLIP never emits, so it passed
under either R-4 orientation and was no oracle. In a real row `RESNR/RESTYPE`
are the TARGET's residue, the `*_LIG` fields the METAL's, and `LOCATION` is
where the target sits:

* `protein.sidechain` -- Zn262 to HIS94 NE2 (1CIL): kept;
* `protein.mainchain` -- Ca701 to LYS169 O (1OYT): kept;
* `water`             -- Ca701 to a water O (1OYT): skipped (M3);
* `ligand`            -- heme Fe to its own pyrrole N (2CPP): skipped
  (DD-275, the ligand's own coordination sphere, not a contact).
"""

from __future__ import annotations

from types import SimpleNamespace

from dock2md.plip_runner import normalize_interactions


# location -> (resnr, restype, reschain, resnr_l, restype_l, reschain_l,
#              metal_idx, metal_type, target_idx, target_type)
_REAL_SHAPES = {
    "protein.sidechain": (94, "HIS", "A", 262, "ZN", "A", 2041, "Zn", 732, "N"),
    "protein.mainchain": (169, "LYS", "H", 701, "CA", "H", 2297, "Ca", 1562, "O"),
    "water": (743, "HOH", "H", 701, "CA", "H", 2297, "Ca", 2419, "O"),
    "ligand": (417, "HEM", "A", 417, "HEM", "A", 657, "Fe", 653, "N"),
}


def _metal_row(location: str) -> tuple:
    # BindingSiteReport.metal_info row layout (plip_runner.py unpacks 18
    # fields positionally).
    return (
        *_REAL_SHAPES[location],
        4, "2.10", location,                 # coordination, dist, location
        "0.50", "tetrahedral", "1",          # rms, geometry, complexnum
        (0.0, 0.0, 0.0), (1.0, 1.0, 1.0),    # _metalcoo, _targetcoo
    )


def _normalize(monkeypatch, *locations: str) -> list:
    """Run normalize_interactions over stubbed metal_info rows only."""
    rows = [_metal_row(location) for location in locations]

    class _StubReport:
        hbond_info = []
        hydrophobic_info = []
        pistacking_info = []
        pication_info = []
        saltbridge_info = []
        halogen_info = []
        waterbridge_info = []
        metal_info = rows

    monkeypatch.setattr(
        "plip.exchange.report.BindingSiteReport", lambda interaction: _StubReport()
    )
    return normalize_interactions(
        {"site": SimpleNamespace()}, identifier="M3", pose=1,
        docking_score=None, ligand_source="explicit_ligand",
        chemistry_basis="reference_chemistry",
    )


def test_only_protein_located_rows_become_records(monkeypatch, caplog):
    records = _normalize(monkeypatch, "ligand", "protein.sidechain", "protein.mainchain", "water")
    assert [(r.protein_resname, r.protein_resnum) for r in records] == [("HIS", 94), ("LYS", 169)]
    assert "'water'" in caplog.text
    assert "'ligand'" in caplog.text


def test_water_only_metal_report_yields_zero_records(monkeypatch):
    # A coordination PLIP attributes entirely to water leaves no record
    # at all -- downstream this compound is honestly `zero_interactions`,
    # never a phantom `metal_complex` fingerprint feature.
    assert _normalize(monkeypatch, "water") == []


def test_ligand_located_row_is_skipped_not_named_as_a_protein_residue(monkeypatch):
    # DD-275: emitting it named HEM417 as the PROTEIN residue.
    assert _normalize(monkeypatch, "ligand") == []


def test_kept_metal_rows_carry_the_coordinating_atom_on_the_protein_side(monkeypatch):
    # Every surviving record carries a real id on both sides (the pre-M3
    # defect signature was EMPTY id lists), and, per DD-271, the protein
    # side is the coordinating atom and the ligand side the metal.
    records = _normalize(monkeypatch, "protein.sidechain", "protein.mainchain")
    assert [(r.protein_atom_ids, r.ligand_atom_ids) for r in records] == [
        ("732", "2041"), ("1562", "2297"),
    ]
    assert [(r.ligand_resname, r.ligand_resnum) for r in records] == [("ZN", 262), ("CA", 701)]
