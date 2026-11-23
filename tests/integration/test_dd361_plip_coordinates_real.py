"""
DD-361: the interaction coordinates kept from PLIP, measured on genuine
PLIP output.

`normalize_interactions` used to discard the two points PLIP reports for
every interaction. They are now kept on the record. This module runs real
PLIP on three real structures and checks the kept points against oracles
that come from the input file, not from PLIP:

* for a single-atom contact (hydrogen bond, hydrophobic contact, water
  bridge, metal complex) the point on each side must be the position, in
  the file PLIP was given, of the atom the record's own atom id names;
* for a group contact (salt bridge, pi-stacking, pi-cation) the point must
  be the centroid of the atoms the record names;
* a water bridge's third point must be the position of the water atom the
  record names;
* the separation of the two points must reproduce the distance the record
  already carries (the donor-acceptor distance for a hydrogen bond, since
  its `distance` column is the hydrogen-acceptor distance).

Together these say the points are in the frame of the input file and are
attached to the right side of the right record.

Sites: the 2CPP heme (hydrogen bond, hydrophobic, salt bridge, metal),
4EY7 donepezil (water bridge, pi-stacking) and 1HXW ritonavir (water
bridge, pi-cation). No structure in the repository gives PLIP a halogen
bond, so that branch is not covered here.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import math
from pathlib import Path

import pytest

#
# RDKit must be loaded before PLIP pulls in OpenBabel: the reverse import
# order segfaults in this environment (see test_r4_plip_metal_ownership_real).
#
pytest.importorskip("rdkit.Chem")
pytest.importorskip("plip")

from dock2md.plip_runner import (  # noqa: E402
    PLIPRunner,
    normalize_interactions,
    plip_id_to_file_serial,
    remap_atom_ids,
    select_site,
)


_REPO_ROOT = Path(__file__).resolve().parent.parent.parent

# (file, ligand resname, chain, resnum)
_SITES = {
    "2CPP_heme": ("tests/fixtures/plip_metal_real/2CPP_heme_site.pdb", "HEM", "A", 417),
    "4EY7_donepezil": ("validation/systems/VAL-010_4EY7_E20/inputs/4EY7_ACD.pdb", "E20", "A", 604),
    "1HXW_ritonavir": ("validation/systems/VAL-006_1HXW_RIT/inputs/1HXW.pdb", "RIT", "B", 301),
}

# PDB coordinates carry three decimals; a centroid is rounded to the same.
_POSITION_TOLERANCE = 1.5e-3
# PLIP reports distances to two decimals.
_DISTANCE_TOLERANCE = 1.0e-2


def _file_positions(pdb_path: Path) -> dict[int, tuple[float, float, float]]:
    positions = {}
    for line in pdb_path.read_text(encoding="utf-8").splitlines():
        if line.startswith(("ATOM", "HETATM")):
            positions[int(line[6:11])] = (
                float(line[30:38]), float(line[38:46]), float(line[46:54]),
            )
    return positions


def _centroid(ids: str, positions) -> tuple[float, float, float]:
    points = [positions[int(token)] for token in ids.split(";")]
    return tuple(sum(axis) / len(points) for axis in zip(*points))


def _detail(record, key: str) -> str:
    return dict(item.split("=", 1) for item in record.details.split(";"))[key]


def _analyze(name: str, work_dir: Path):
    relative, resname, chain, resnum = _SITES[name]
    pdb_path = _REPO_ROOT / relative
    sets = PLIPRunner(work_dir).analyze(pdb_path)
    selected = select_site(sets, resname=resname, chain=chain, resnum=resnum, context="test")
    records = normalize_interactions(
        selected, identifier=name, pose=1, docking_score=None,
        ligand_source="crystal", chemistry_basis="test",
    )
    return pdb_path, records


@pytest.fixture(scope="module", params=sorted(_SITES))
def site(request, tmp_path_factory):
    """(records with atom ids as serials of the input file, file positions, PLIP id map)."""
    pdb_path, records = _analyze(request.param, tmp_path_factory.mktemp("plip"))
    # A deposited file's PLIP ids are not its serials (DD-274); the records'
    # ids are mapped to serials by the package's own function before they
    # are used to look positions up in the file.
    id_map = plip_id_to_file_serial(pdb_path)
    records = remap_atom_ids(records, id_map, context="test")
    return records, _file_positions(pdb_path), id_map


def test_the_three_sites_cover_seven_of_the_eight_interaction_types(tmp_path_factory):
    seen = set()
    for name in _SITES:
        _pdb_path, records = _analyze(name, tmp_path_factory.mktemp("plip"))
        seen |= {record.interaction_type for record in records}
    assert seen == {
        "hydrogen_bond", "hydrophobic", "water_bridge", "salt_bridge",
        "pi_stacking", "pi_cation", "metal_complex",
    }


def test_every_record_carries_a_point_on_both_sides(site):
    records, _positions, _id_map = site
    assert records
    for record in records:
        assert record.ligand_coords is not None, record
        assert record.protein_coords is not None, record
        # Only a water bridge has a bridging water.
        assert (record.water_coords is not None) == (
            record.interaction_type == "water_bridge"
        ), record


def test_each_point_is_where_the_file_puts_the_atoms_the_record_names(site):
    records, positions, _id_map = site
    for record in records:
        for side in ("ligand", "protein"):
            expected = _centroid(getattr(record, f"{side}_atom_ids"), positions)
            assert math.dist(getattr(record, f"{side}_coords"), expected) < _POSITION_TOLERANCE, (
                side, record,
            )


def test_the_water_point_is_the_water_the_record_names(site):
    records, positions, id_map = site
    for record in records:
        if record.interaction_type != "water_bridge":
            continue
        water_serial = id_map[int(_detail(record, "water_atom_id"))]
        assert math.dist(record.water_coords, positions[water_serial]) < _POSITION_TOLERANCE, record


def test_the_two_points_reproduce_the_recorded_distance(site):
    records, _positions, _id_map = site
    for record in records:
        if record.interaction_type == "water_bridge":
            # Its distances are each side to the water, not side to side.
            continue
        if record.interaction_type == "hydrogen_bond":
            # `distance` is hydrogen...acceptor; the points are the donor
            # and acceptor heavy atoms.
            expected = float(_detail(record, "dist_d_a"))
        else:
            expected = record.distance
        separation = math.dist(record.ligand_coords, record.protein_coords)
        assert abs(separation - expected) < _DISTANCE_TOLERANCE, record


def test_the_ligand_role_matches_what_the_chemistry_of_each_site_allows(tmp_path_factory):
    """
    `ligand_feature` comes from PLIP's own flags, so the check is against
    chemistry that does not come from PLIP: the heme's propionates can only
    be the anion of a salt bridge; donepezil's and ritonavir's rings are
    the aromatic partner (ritonavir is neutral, so in its pi-cation contact
    the cation must be the protein's).
    """

    def roles(name, interaction_type):
        _pdb_path, records = _analyze(name, tmp_path_factory.mktemp("plip"))
        found = {r.ligand_feature for r in records if r.interaction_type == interaction_type}
        assert found, (name, interaction_type)
        return found

    assert roles("2CPP_heme", "salt_bridge") == {"negative"}
    assert roles("2CPP_heme", "metal_complex") == {"metal"}
    assert roles("2CPP_heme", "hydrophobic") == {"hydrophobic"}
    assert roles("4EY7_donepezil", "pi_stacking") == {"aromatic"}
    assert roles("1HXW_ritonavir", "pi_cation") == {"aromatic"}
    for name in _SITES:
        assert roles(name, "hydrogen_bond") <= {"donor", "acceptor"}
    assert roles("4EY7_donepezil", "water_bridge") <= {"donor", "acceptor"}


def test_points_are_plain_floats_at_file_precision(site):
    records, _positions, _id_map = site
    for record in records:
        for point in (record.ligand_coords, record.protein_coords, record.water_coords):
            if point is None:
                continue
            assert all(type(component) is float for component in point)
            assert point == tuple(round(component, 3) for component in point)
