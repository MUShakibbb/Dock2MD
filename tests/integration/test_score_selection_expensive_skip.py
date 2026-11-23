"""
Integration test: an active --score-cutoff must prevent
reconstruction (and PubChem retrieval) for every rejected pose,
verified via monkeypatching BuildEngine.reconstruct /
resolve_pubchem_sdf on the real CID 3152 fixture (9 poses: -11.8,
-11.8, -11.5, -11.2, -11.2, -11.1, -11.1, -10.8, -10.4). A cutoff of
-11.3 selects exactly poses 1, 2, 3.
"""

from __future__ import annotations

from dock2md import interactions_engine as ie
from dock2md.utils import InteractionsConfig


def test_rejected_poses_never_reach_reconstruction_or_pubchem(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path, monkeypatch,
):
    reconstructed_poses: list[int] = []
    pubchem_calls: list[object] = []

    real_reconstruct = ie.BuildEngine.reconstruct

    def tracked_reconstruct(self, pose_number):
        reconstructed_poses.append(pose_number)
        return real_reconstruct(self, pose_number)

    def tracked_pubchem(*args, **kwargs):
        pubchem_calls.append(args)
        raise AssertionError("PubChem must never be called when an explicit ligand is supplied")

    monkeypatch.setattr(ie.BuildEngine, "reconstruct", tracked_reconstruct)
    monkeypatch.setattr(ie, "resolve_pubchem_sdf", tracked_pubchem)

    config = InteractionsConfig(
        receptor=cid3152_receptor,
        docking=cid3152_docking,
        csv_output=tmp_path / "interactions.csv",
        ligand=cid3152_ligand,
        poses="all",
        score_cutoff=-11.3,
        selection_unit="pose",
        scores_output=tmp_path / "scores.csv",
    )
    ie.InteractionsEngine(config).run()

    assert sorted(reconstructed_poses) == [1, 2, 3]
    assert pubchem_calls == []
