"""
R-4: PLIP metal-contact atom ownership, measured on genuine PLIP output.

Every other metal test in this repository drives `normalize_interactions`
through a stubbed `BindingSiteReport`, so none of them could ever say what
PLIP 3.0.0 actually puts in a `metal_info` row -- which is why the R-4 audit
item ("metal-contact atom ownership reversed") stayed PLAUSIBLE and
unreproduced. This module runs real PLIP on real structures and checks the
converter against oracles that do not come from PLIP or from Dock2MD:

* 1CIL's own deposited `LINK` records (Zn262 to HIS94 NE2, HIS96 NE2 and
  HIS119 ND1), for WHICH atoms coordinate the metal;
* the coordinates PLIP itself reports in every row, for whether each id
  PLIP reports really is the serial of the atom it describes in the file
  it was given (a residue-level check cannot see a shift that stays inside
  one residue; a coordinate check can).

What the measurements establish:

* In a `metal_info` row, `METAL_IDX` is the metal and `TARGET_IDX` the
  coordinating atom; `RESNR/RESTYPE/RESCHAIN` are the TARGET's residue and
  the `*_LIG` fields the METAL's residue; `LOCATION` is where the TARGET is.
* For `protein.*` locations the converter used to write the metal id into
  `protein_atom_ids` and the protein donor atom into `ligand_atom_ids` --
  the opposite of the residues the same record names (protein = HIS94,
  ligand = ZN262). Observed on every such row: 3/3 on 1CIL, 2/2 on 1OYT
  (`protein.mainchain`), 1/1 on 2CPP. Corrected by DD-271; the two tests
  under "DD-271" below are its regression guard, and each fails if the
  `protein.*` assignment in `normalize_interactions` is reverted
  (mutation-checked).
* For `location == "ligand"` both atoms are in the ligand (heme Fe to its own
  pyrrole N), and the record used to name the ligand itself as the PROTEIN
  residue. That was a SEPARATE defect DD-271 did not touch. DD-275 now skips
  such rows (the ligand's own coordination is not a protein-ligand contact),
  and the two tests under "DD-275" below are its regression guard.

The residue attribution that fingerprints key on was already correct for
`protein.*` rows; only the atom ids were reversed.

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

#
# RDKit must be loaded before PLIP pulls in OpenBabel: the reverse import
# order segfaults in this environment (measured while building this test).
#
pytest.importorskip("rdkit.Chem")
pytest.importorskip("plip")

from dock2md.plip_runner import PLIPRunner, normalize_interactions  # noqa: E402


_REPO_ROOT = Path(__file__).resolve().parent.parent.parent

# (path, sha256 pinned in the system's assets.yaml / the fixture README)
_1CIL = (
    "validation/systems/VAL-005_1CIL_ETS/inputs/complex_generic.pdb",
    "fb59482dda90c4eb8d21f6bb80b3bb3f2c06fad7cd8970d5dd97dd9a9b5f942b",
)
_1CIL_DEPOSIT = (
    "validation/systems/VAL-005_1CIL_ETS/inputs/1CIL.pdb",
    "c4af75f00eee53c5ab4b7773a53047f71e4f7f7759bbce16b461e8fb6b2b09bf",
)
_1OYT = (
    "validation/systems/VAL-011_1OYT_FSN/inputs/1OYT.pdb",
    "22d343aef7a42d7b355c05d0cae878ff579ff5a0d79162f7cd6e5053f18879bd",
)
_2CPP = (
    "tests/fixtures/plip_metal_real/2CPP_heme_site.pdb",
    "5cfa6baf5321f3e762ab9ef3f925b5d69cf6d6279939e9b12834330d47dcf89a",
)

_PLIP_LOCATIONS = {"ligand", "protein.sidechain", "protein.mainchain", "water"}



def _pinned(entry) -> Path:
    rel, sha = entry
    path = _REPO_ROOT / rel
    if not path.is_file():
        pytest.skip(f"fixture missing: {rel}")
    assert hashlib.sha256(path.read_bytes()).hexdigest() == sha, (
        f"{rel} is not the pinned file; the oracles below were measured on it"
    )
    return path


def _atoms(path: Path) -> dict[int, tuple]:
    """serial -> (chain, resname, resnum, atom name, xyz)"""
    out = {}
    for line in path.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            out[int(line[6:11])] = (
                line[21], line[17:20].strip(), int(line[22:26]), line[12:16].strip(),
                (float(line[30:38]), float(line[38:46]), float(line[46:54])),
            )
    return out


@pytest.fixture(scope="module")
def real_plip(tmp_path_factory):
    """Real PLIP once per structure: raw metal rows + normalized records."""

    from plip.exchange.report import BindingSiteReport

    results = {}
    for name, entry in (("1CIL", _1CIL), ("1OYT", _1OYT), ("2CPP", _2CPP)):
        path = _pinned(entry)
        work = tmp_path_factory.mktemp(f"r4_{name}")
        sets = PLIPRunner(work).analyze(path)
        raw = []
        for site, interaction in sets.items():
            report = BindingSiteReport(interaction)
            raw += [
                dict(zip(report.metal_features, row), SITE=site)
                for row in report.metal_info
            ]
        records = [
            r for r in normalize_interactions(
                sets, identifier=name, pose=1, docking_score=None,
                ligand_source="explicit_ligand", chemistry_basis="reference_chemistry",
            )
            if r.interaction_type == "metal_complex"
        ]
        results[name] = (_atoms(path), raw, records)
    return results


def _atom(index, serial):
    entry = index.get(int(serial))
    assert entry is not None, f"id {serial} is not a serial in the file PLIP was given"
    return entry


# ----------------------------------------------------------------------
# What PLIP reports (oracle facts -- these hold today and must keep holding)
# ----------------------------------------------------------------------


@pytest.mark.parametrize("name", ["1CIL", "1OYT", "2CPP"])
def test_every_metal_id_is_the_atom_plip_describes(real_plip, name):
    """Coordinate cross-check: each id resolves to the atom at PLIP's coords."""

    index, raw, _ = real_plip[name]
    assert raw, f"real PLIP reported no metal rows for {name}"
    for row in raw:
        for idx_key, coo_key in (("METAL_IDX", "METALCOO"), ("TARGET_IDX", "TARGETCOO")):
            atom = _atom(index, row[idx_key])
            assert math.dist(atom[4], tuple(row[coo_key])) < 0.01, (
                f"{name}: {idx_key}={row[idx_key]} resolves to {atom[:4]}, "
                f"not to the atom PLIP reports at {row[coo_key]}"
            )


def test_1cil_metal_rows_are_the_deposited_zn_his_links(real_plip):
    """PLIP's rows reproduce 1CIL's own LINK records, atom for atom."""

    deposit = _pinned(_1CIL_DEPOSIT)
    links = {}
    for line in deposit.read_text().splitlines():
        if line.startswith("LINK") and line[17:20] == "HIS" and line[47:50] == " ZN":
            links[(int(line[22:26]), line[12:16].strip())] = float(line[73:78])
    assert links == {(94, "NE2"): 2.01, (96, "NE2"): 2.08, (119, "ND1"): 1.98}

    index, raw, _ = real_plip["1CIL"]
    observed = {}
    for row in raw:
        metal, target = _atom(index, row["METAL_IDX"]), _atom(index, row["TARGET_IDX"])
        assert metal[1:4] == ("ZN", 262, "ZN")
        assert target[1] == "HIS" == row["RESTYPE"] and target[2] == row["RESNR"]
        assert (row["RESTYPE_LIG"], row["RESNR_LIG"]) == ("ZN", 262)
        assert row["LOCATION"] == "protein.sidechain"
        observed[(target[2], target[3])] = float(row["DIST"])

    assert observed.keys() == links.keys()
    for key, dist in links.items():
        assert abs(observed[key] - dist) <= 0.015, (key, observed[key], dist)


def test_1cil_metal_rows_come_from_the_zinc_site_not_the_ligand_site(real_plip):
    """
    PLIP only looks for coordination partners of metals that belong to the
    same PLIP ligand. Zn262 is its own site, so all three rows are Zn-His
    rows of the RECEPTOR, and the deposited ETS N13-Zn bond (LINK, 1.95 A)
    is not reported at all.
    """

    _, raw, _ = real_plip["1CIL"]
    assert {row["SITE"] for row in raw} == {"ZN:A:262"}
    assert not any(row["RESTYPE"] == "ETS" for row in raw)


def test_observed_locations_are_within_plip_contract(real_plip):
    """All four PLIP 3.0.0 locations are exercised; a bare 'protein' never is."""

    seen = {row["LOCATION"] for _, raw, _ in real_plip.values() for row in raw}
    assert seen == _PLIP_LOCATIONS
    assert "protein" not in seen


def test_water_located_rows_never_become_records(real_plip):
    """M3 on real output: 1OYT's Ca-water rows are skipped, backbone rows kept."""

    _, raw, records = real_plip["1OYT"]
    assert sum(row["LOCATION"] == "water" for row in raw) == 3
    assert {(r.protein_resname, r.protein_resnum) for r in records} == {
        ("LYS", 169), ("THR", 172),
    }
    assert all("location=water" not in r.details for r in records)


@pytest.mark.parametrize("name", ["1CIL", "1OYT", "2CPP"])
def test_protein_located_records_name_the_coordinating_residue(real_plip, name):
    """The residue fields fingerprints key on are the target's (correct today)."""

    index, raw, records = real_plip[name]
    expected = {
        (_atom(index, row["TARGET_IDX"])[1], _atom(index, row["TARGET_IDX"])[2],
         row["RESTYPE_LIG"], row["RESNR_LIG"])
        for row in raw if row["LOCATION"].startswith("protein")
    }
    got = {
        (r.protein_resname, r.protein_resnum, r.ligand_resname, r.ligand_resnum)
        for r in records if r.details and "location=protein" in r.details
    }
    assert expected and got == expected


def test_ligand_location_means_the_metal_and_target_share_one_ligand(real_plip):
    """2CPP: the four `ligand` rows are heme Fe to its own pyrrole nitrogens."""

    index, raw, _ = real_plip["2CPP"]
    ligand_rows = [row for row in raw if row["LOCATION"] == "ligand"]
    assert len(ligand_rows) == 4
    assert {_atom(index, row["TARGET_IDX"])[1:4] for row in ligand_rows} == {
        ("HEM", 417, name) for name in ("NA", "NB", "NC", "ND")
    }
    for row in ligand_rows:
        assert _atom(index, row["METAL_IDX"])[1:4] == ("HEM", 417, "FE")
        assert (row["RESTYPE"], row["RESNR"]) == ("HEM", 417)

    cys = [row for row in raw if row["LOCATION"] == "protein.sidechain"]
    assert [_atom(index, row["TARGET_IDX"])[1:4] for row in cys] == [("CYS", 357, "SG")]


# ----------------------------------------------------------------------
# DD-271 -- protein.* metal records carry their atoms on the right side
# ----------------------------------------------------------------------


def test_1cil_metal_records_carry_the_exact_deposited_atoms(real_plip):
    """
    Pinned by exact serial, not by side: in complex_generic.pdb the Zn is
    2041 and HIS94 NE2 / HIS96 NE2 / HIS119 ND1 are 732 / 753 / 930 (the
    atoms of 1CIL's LINK records). A swap, or an off-by-one on either side,
    fails here even where a residue-level check would still pass.
    """

    _, _, records = real_plip["1CIL"]
    assert {
        (r.protein_resname, r.protein_resnum, r.protein_atom_ids, r.ligand_atom_ids)
        for r in records
    } == {
        ("HIS", 94, "732", "2041"),
        ("HIS", 96, "753", "2041"),
        ("HIS", 119, "930", "2041"),
    }


@pytest.mark.parametrize("name", ["1CIL", "1OYT", "2CPP"])
def test_metal_record_atom_ids_resolve_into_the_residues_the_record_names(
    real_plip, name,
):
    """
    The invariant `test_dd204_plip_serial_resolution` states for every other
    interaction type ("a protein/ligand mix-up would silently invert every
    expected match"), applied to protein-coordinated metal records -- which
    that test's fixture never contained.
    """

    index, _, records = real_plip[name]
    protein_located = [r for r in records if "location=protein" in r.details]
    assert protein_located
    for r in protein_located:
        for ids, resname, resnum in (
            (r.protein_atom_ids, r.protein_resname, r.protein_resnum),
            (r.ligand_atom_ids, r.ligand_resname, r.ligand_resnum),
        ):
            for token in ids.split(";"):
                atom = _atom(index, token)
                assert (atom[1], atom[2]) == (resname, resnum), (
                    f"{name}: id {token} is {atom[:4]}, but the record names "
                    f"{resname}{resnum} on that side"
                )


# ----------------------------------------------------------------------
# DD-275 -- `ligand`-located rows are the ligand's own coordination
# ----------------------------------------------------------------------


def test_ligand_located_rows_do_not_name_the_ligand_as_a_protein_residue(real_plip):
    """Was a strict xfail until DD-275; now the regression guard."""

    _, _, records = real_plip["2CPP"]
    assert not [
        r for r in records
        if (r.protein_resname, r.protein_resnum) == (r.ligand_resname, r.ligand_resnum)
    ]


def test_ligand_located_rows_are_skipped_and_the_protein_row_kept(real_plip):
    """
    2CPP: PLIP reports 4 `ligand` rows (Fe to its own pyrrole N) and 1
    `protein.sidechain` row (Fe to CYS357 SG). Only the protein contact is a
    record; an over-correction that also dropped it fails here.
    """

    _, raw, records = real_plip["2CPP"]
    assert sorted(row["LOCATION"] for row in raw) == ["ligand"] * 4 + ["protein.sidechain"]
    assert [(r.protein_resname, r.protein_resnum) for r in records] == [("CYS", 357)]
    assert all("location=ligand" not in r.details for r in records)
