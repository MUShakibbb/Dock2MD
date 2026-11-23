"""
DD-362: `export-dataset` on an interaction dataset the package itself
produced from real docking output (three Vina poses of CID 3152), with
real PLIP. The unit tests cover the export's own rules on written
datasets; this covers the path a user actually takes.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
import math

import pytest

pytest.importorskip("rdkit.Chem")
pytest.importorskip("plip")

from dock2md.interactions_engine import InteractionsConfig, InteractionsEngine  # noqa: E402
from dock2md.model_dataset import export_model_dataset  # noqa: E402


def _rows(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


@pytest.fixture(scope="module")
def bundle(tmp_path_factory, request):
    fixtures = request.config.rootpath / "tests" / "fixtures" / "cid3152"
    work = tmp_path_factory.mktemp("dd362")
    interactions_csv = work / "run" / "interactions.csv"
    InteractionsEngine(InteractionsConfig(
        csv_output=interactions_csv,
        receptor=fixtures / "receptor.pdbqt",
        docking=fixtures / "cid3152_docking.pdbqt",
        ligand=fixtures / "cid3152_ligand.sdf",
        poses="1-3",
        quiet=True,
    )).run()

    actives = work / "actives.csv"
    actives.write_text(
        "molecule_chembl_id,canonical_smiles,activity_type,pchembl_value,"
        "assay_chembl_id,document_chembl_id\n"
        "3152,CCO,IC50,8.0,A1,D1\n3152,CCO,Ki,7.0,A2,D2\n",
        encoding="utf-8",
    )
    result = export_model_dataset(interactions_csv, work / "bundle", actives=actives)
    return result, interactions_csv, fixtures / "cid3152_docking.pdbqt"


def test_three_poses_become_three_labelled_rows_with_their_own_scores(bundle):
    result, _interactions_csv, _docking = bundle
    compounds = _rows(result.files["compounds"])
    assert [(row["identifier"], row["pose"], row["status"]) for row in compounds] == [
        ("3152", "1", "ok"), ("3152", "2", "ok"), ("3152", "3", "ok"),
    ]
    assert {row["docking_engine"] for row in compounds} == {"vina"}
    scores = [float(row["score_value"]) for row in compounds]
    assert scores == sorted(scores) and all(score < 0 for score in scores)
    assert {row["activity_class"] for row in compounds} == {"active"}
    assert {row["pchembl_median"] for row in compounds} == {"7.5"}


def test_the_matrix_agrees_with_the_interaction_rows_it_was_built_from(bundle):
    result, interactions_csv, _docking = bundle
    expected: dict[tuple[str, str], set[str]] = {}
    for row in _rows(interactions_csv):
        key = f"{row['protein_chain']}:{row['protein_resname']}{row['protein_resnum']}:{row['interaction_type']}"
        expected.setdefault((row["identifier"], row["pose"]), set()).add(key)

    for row in _rows(result.files["features_binary"]):
        present = {column for column, value in row.items()
                   if column not in ("identifier", "pose") and value == "1"}
        assert present == expected[(row["identifier"], row["pose"])]

    for binary, quality in zip(_rows(result.files["features_binary"]),
                               _rows(result.files["features_quality"])):
        for column, value in binary.items():
            if column in ("identifier", "pose"):
                continue
            grade = float(quality[column])
            assert 0.0 <= grade <= 1.0
            if value == "0":
                assert grade == 0.0


def test_every_point_sits_on_a_ligand_atom_or_inside_the_docked_pose(bundle):
    """
    The points must be in the frame of the docking output. Oracle: the
    pose's own heavy-atom coordinates in the Vina file. A single-atom
    feature lies on one of them; a ring centre lies within a ring radius
    of several.
    """

    result, _interactions_csv, docking = bundle
    poses: dict[int, list[tuple[float, float, float]]] = {}
    model = 0
    for line in docking.read_text().splitlines():
        if line.startswith("MODEL"):
            model = int(line.split()[1])
        elif line.startswith(("ATOM", "HETATM")):
            poses.setdefault(model, []).append(
                (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            )

    points = _rows(result.files["pharmacophore_points"])
    assert points
    for point in points:
        position = (float(point["x"]), float(point["y"]), float(point["z"]))
        nearest = min(math.dist(position, atom) for atom in poses[int(point["pose"])])
        limit = 1.6 if point["feature_type"] == "aromatic" else 0.01
        assert nearest < limit, point
        assert point["feature_type"] in {
            "donor", "acceptor", "hydrophobic", "aromatic", "positive", "negative",
        }
