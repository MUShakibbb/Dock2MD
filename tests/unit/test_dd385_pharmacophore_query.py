"""
DD-385: `export-dataset --pharmacophore` writes a consensus Pharmit query
from the docked poses' interaction points. `build_pharmacophore` is tested
on `pharmacophore_points.csv`-shaped rows; the export path on a dataset
written by the package's own `InteractionDatasetWriter`.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
import json
import math

import pytest

from dock2md.exceptions import ModelDatasetError
from dock2md.interaction_dataset import (
    InteractionDatasetWriter,
    InteractionRecord,
    ProcessingSummaryRecord,
)
from dock2md.model_dataset import export_model_dataset
from dock2md.pharmacophore_query import PHARMIT_CLASS, build_pharmacophore, pharmit_query


def _point(identifier, feature_type, xyz, *, pose=1, partner=None, interaction="hydrophobic",
           resname="TRP", resnum=86):
    partner = partner if partner is not None else (xyz[0] + 3.0, xyz[1], xyz[2])
    return {
        "identifier": identifier, "pose": str(pose), "feature_type": feature_type,
        "x": xyz[0], "y": xyz[1], "z": xyz[2],
        "partner_x": partner[0], "partner_y": partner[1], "partner_z": partner[2],
        "interaction_type": interaction,
        "feature_key": f"A:{resname}{resnum}:{interaction}",
        "protein_chain": "A", "protein_resname": resname, "protein_resnum": str(resnum),
    }


def _build(points, population, **kw):
    kw.setdefault("min_support", 0.5)
    kw.setdefault("max_enabled", 5)
    return build_pharmacophore(points, set(population), "test", **kw)


def test_points_shared_across_compounds_become_one_feature_with_support():
    points = [_point(c, "hydrophobic", (0.1 * i, 0.0, 0.0)) for i, c in enumerate("ABC")]
    points.append(_point("D", "hydrophobic", (10.0, 0.0, 0.0)))  # alone, far away

    result = _build(points, "ABCD")

    assert len(result.features) == 1
    feature = result.features[0]
    assert feature.pharmit == "Hydrophobic" and feature.compounds == ("A", "B", "C")
    assert feature.support_fraction == 0.75
    assert result.below_support == 1


def test_classes_never_mix():
    points = [_point(c, "hydrophobic", (0.0, 0.0, 0.0)) for c in "AB"]
    points += [_point(c, "acceptor", (0.2, 0.0, 0.0), interaction="hydrogen_bond") for c in "AB"]

    result = _build(points, "AB")

    assert sorted(f.pharmit for f in result.features) == ["HydrogenAcceptor", "Hydrophobic"]


def test_each_compound_is_averaged_before_the_centre():
    # A has five points at x=1, B one point at x=0: the centre is 0.5, not 0.83.
    points = [_point("A", "hydrophobic", (1.0, 0.0, 0.0)) for _ in range(5)]
    points.append(_point("B", "hydrophobic", (0.0, 0.0, 0.0)))

    feature = _build(points, "AB").features[0]

    assert math.isclose(feature.centre[0], 0.5)


def test_only_pose_one_of_the_population_is_used():
    points = [_point("A", "hydrophobic", (0.0, 0.0, 0.0)),
              _point("A", "hydrophobic", (5.0, 0.0, 0.0), pose=2),
              _point("Z", "hydrophobic", (5.0, 0.0, 0.0))]  # not in the population

    result = _build(points, "A", min_support=1.0)

    assert [f.centre for f in result.features] == [(0.0, 0.0, 0.0)]


def test_halogen_and_metal_have_no_pharmit_class_and_are_counted():
    points = [_point("A", "halogen", (0.0, 0.0, 0.0), interaction="halogen_bond"),
              _point("A", "metal", (0.0, 0.0, 0.0), interaction="metal_complex"),
              _point("A", "hydrophobic", (0.0, 0.0, 0.0))]

    result = _build(points, "A", min_support=1.0)

    assert result.points_without_class == {"halogen": 1, "metal": 1}
    assert {"halogen", "metal"}.isdisjoint(PHARMIT_CLASS)


def test_donor_direction_points_to_the_partner_and_skips_water_bridges():
    points = [
        _point("A", "donor", (0.0, 0.0, 0.0), partner=(0.0, 0.0, 3.0), interaction="hydrogen_bond"),
        _point("B", "donor", (0.1, 0.0, 0.0), partner=(0.1, 0.0, 3.0), interaction="hydrogen_bond"),
        # through a water, the partner is the protein atom beyond it
        _point("B", "donor", (0.0, 0.1, 0.0), partner=(9.0, 0.0, 0.0), interaction="water_bridge"),
    ]

    feature = _build(points, "AB").features[0]

    assert feature.svector == pytest.approx((0.0, 0.0, 1.0))


def test_hydrophobic_and_aromatic_carry_no_direction():
    points = [_point(c, "aromatic", (0.0, 0.0, 0.0), interaction="pi_stacking") for c in "AB"]

    assert _build(points, "AB").features[0].svector is None


def test_overlapping_features_of_one_class_are_not_both_written():
    # Two dense groups 1.2 A apart: the clustering may split them, the
    # written query must not hold two same-class spheres that overlap.
    points = [_point(c, "hydrophobic", (0.0, 0.0, 0.0)) for c in "ABCD"]
    points += [_point(c, "hydrophobic", (1.2, 1.2, 0.0)) for c in "ABC"]

    result = _build(points, "ABCD", min_support=0.25)

    centres = [f.centre for f in result.features if f.pharmit == "Hydrophobic"]
    assert all(math.dist(a, b) >= 1.5 for i, a in enumerate(centres) for b in centres[i + 1:])


def test_only_the_best_supported_features_are_switched_on():
    points = []
    for k in range(4):
        members = "ABCD"[: 4 - k]  # supports 4, 3, 2, 1 compounds
        points += [_point(c, "hydrophobic", (5.0 * k, 0.0, 0.0)) for c in members]

    result = _build(points, "ABCD", min_support=0.25, max_enabled=2)

    assert [(len(f.compounds), f.enabled) for f in result.features] == [
        (4, True), (3, True), (2, False), (1, False)
    ]


def test_the_result_does_not_depend_on_point_order():
    points = [_point(c, "hydrophobic", (0.3 * i, 0.2 * (i % 2), 0.0)) for i, c in enumerate("ABCDEFG")]

    forward = pharmit_query(_build(points, "ABCDEFG", min_support=0.1))
    backward = pharmit_query(_build(list(reversed(points)), "ABCDEFG", min_support=0.1))

    assert forward == backward


def _brute_force_clusters(members):
    """The clustering rule written out directly: recompute every point's
    support among the unassigned points before each seed."""

    neighbours = {p.index: [q for q in members if math.dist(p.xyz, q.xyz) <= 1.5] for p in members}
    remaining = {p.index: p for p in members}
    clusters = []
    while remaining:
        def order(p):
            support = len({q.identifier for q in neighbours[p.index] if q.index in remaining})
            return (-support, p.xyz, p.identifier, p.feature_key, p.index)
        seed = min(remaining.values(), key=order)
        cluster = [q for q in neighbours[seed.index] if q.index in remaining]
        for q in cluster:
            del remaining[q.index]
        clusters.append([q.index for q in cluster])
    return clusters


@pytest.mark.parametrize("seed", range(20))
def test_the_fast_clustering_equals_the_rule_written_out(seed):
    import random

    from dock2md.pharmacophore_query import _cluster, _Point

    rng = random.Random(seed)
    step = rng.choice([None, 0.5, 1.5])  # snapped coordinates make ties and exact 1.5 A pairs
    members = []
    for i in range(rng.randrange(1, 150)):
        xyz = tuple(
            round(rng.uniform(-6, 6) / step) * step if step else round(rng.uniform(-6, 6), 3)
            for _ in range(3)
        )
        members.append(_Point(
            index=i, identifier=f"C{rng.randrange(12)}", pharmit="Hydrophobic",
            feature_type="hydrophobic", xyz=xyz, partner=None,
            feature_key=f"A:LEU{rng.randrange(9)}:hydrophobic", residue="A:LEU1", water_bridge=False,
        ))

    assert [[q.index for q in c] for c in _cluster(members)] == _brute_force_clusters(members)


def test_nothing_reaching_the_threshold_is_refused():
    points = [_point("A", "hydrophobic", (0.0, 0.0, 0.0)), _point("B", "hydrophobic", (9.0, 0.0, 0.0))]

    with pytest.raises(ModelDatasetError, match="No pharmacophore feature"):
        _build(points, "AB", min_support=1.0)


def test_pharmit_query_has_only_keys_pharmit_reads():
    points = [_point(c, "acceptor", (0.0, 0.0, 0.0), interaction="hydrogen_bond") for c in "AB"]

    query = pharmit_query(_build(points, "AB"))

    assert list(query) == ["points"]
    point = query["points"][0]
    assert point["name"] == "HydrogenAcceptor"
    assert set(point) == {"name", "hasvec", "x", "y", "z", "radius", "enabled", "vector_on",
                          "svector", "minsize", "maxsize", "selected"}
    assert point["radius"] >= 0.5 and point["vector_on"] == 0 and point["hasvec"] is True


# ---- through export_model_dataset ----------------------------------------


def _record(identifier, resnum, *, x, feature="hydrophobic", kind="hydrophobic"):
    return InteractionRecord(
        identifier=identifier, pose=1,
        docking_engine="vina", score_name="vina_affinity", score_value=-9.0,
        score_direction="lower_is_better", score_units="kcal/mol",
        protein_chain="A", protein_resname="TRP", protein_resnum=resnum,
        ligand_chain="L", ligand_resname="LIG", ligand_resnum=1,
        interaction_type=kind, protein_atom_ids="12", ligand_atom_ids="900",
        distance=3.6, angle=None, details="", chemistry_basis="test", ligand_source="test",
        ligand_coords=(x, 0.0, 0.0), protein_coords=(x + 3.5, 0.0, 0.0), ligand_feature=feature,
    )


@pytest.fixture
def dataset(tmp_path):
    path = tmp_path / "dock" / "interactions.csv"
    path.parent.mkdir()
    with InteractionDatasetWriter(path) as writer:
        for i, identifier in enumerate(["CHEMBL1", "CHEMBL2", "CHEMBL3", "CHEMBL4"]):
            writer.write_records([_record(identifier, 86, x=0.1 * i)])
            writer.write_summary(ProcessingSummaryRecord(
                identifier=identifier, pose=1, cid=None, ligand_source="test",
                status="ok", interaction_count=1, chemistry_basis="test",
            ))
    return path


def _labels(path, actives):
    path.write_text(
        "molecule_chembl_id,canonical_smiles,activity_type,pchembl_value,assay_chembl_id,document_chembl_id\n"
        + "".join(f"{i},C,IC50,8.0,A1,D1\n" for i in actives)
    )
    return path


def test_export_writes_the_query_from_the_actives(tmp_path, dataset):
    actives = _labels(tmp_path / "act.csv", ["CHEMBL1", "CHEMBL2", "CHEMBL3"])

    result = export_model_dataset(dataset, tmp_path / "out", actives=actives, pharmacophore=True)

    query = json.loads((tmp_path / "out" / "pharmacophore.json").read_text())
    assert [p["name"] for p in query["points"]] == ["Hydrophobic"]
    rows = list(csv.DictReader((tmp_path / "out" / "pharmacophore_features.csv").open()))
    assert rows[0]["support_compounds"] == "3" and rows[0]["support_fraction"] == "1.0"
    assert rows[0]["residues"] == "A:TRP86"
    manifest = json.loads((tmp_path / "out" / "dataset_manifest.json").read_text())
    assert manifest["pharmacophore_query"]["population_rule"] == "pose 1 of every compound labelled active"
    assert result.pharmacophore_features == 1 and result.pharmacophore_enabled == 1
    assert "not been validated by screening" in (tmp_path / "out" / "DATASET_CARD.md").read_text()


def test_the_card_states_the_known_pharmit_class_mismatches(tmp_path, dataset):
    """DD-428: DD-420 and DD-422 are measured limits of the query; the card says so.

    DD-424's correction of both was evaluated and failed (`EV-BENCH-272`), so the card
    says that too: a reader must not go looking for a fix that was never shipped.
    """
    export_model_dataset(dataset, tmp_path / "out", pharmacophore=True)

    card = (tmp_path / "out" / "DATASET_CARD.md").read_text()
    assert "DD-420, DD-422" in card and "13 of 85" in card
    assert "DD-409" in card and "EV-BENCH-269" in card
    assert "DD-424" in card and "EV-BENCH-272" in card
    assert "not shipped" in card


def test_export_without_labels_uses_every_compound_and_says_so(tmp_path, dataset):
    export_model_dataset(dataset, tmp_path / "out", pharmacophore=True)

    manifest = json.loads((tmp_path / "out" / "dataset_manifest.json").read_text())
    assert manifest["pharmacophore_query"]["population"] == 4
    assert "no activity labels given" in manifest["pharmacophore_query"]["population_rule"]


def test_export_without_the_flag_writes_no_query(tmp_path, dataset):
    export_model_dataset(dataset, tmp_path / "out")

    assert not (tmp_path / "out" / "pharmacophore.json").exists()


@pytest.mark.parametrize("kwargs, message", [
    ({"pharmacophore_min_support": 0.0}, "min-support"),
    ({"pharmacophore_min_support": 1.5}, "min-support"),
    ({"pharmacophore_max_enabled": 0}, "max-enabled"),
])
def test_out_of_range_settings_are_refused(tmp_path, dataset, kwargs, message):
    with pytest.raises(ModelDatasetError, match=message):
        export_model_dataset(dataset, tmp_path / "out", pharmacophore=True, **kwargs)


def test_a_small_population_is_flagged_in_the_card(tmp_path, dataset):
    actives = _labels(tmp_path / "act.csv", ["CHEMBL1", "CHEMBL2"])

    export_model_dataset(dataset, tmp_path / "out", actives=actives, pharmacophore=True)

    assert "Built from only 2 compound(s)" in (tmp_path / "out" / "DATASET_CARD.md").read_text()
