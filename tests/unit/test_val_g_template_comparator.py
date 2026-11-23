"""
Validation G template-aware comparator: the pieces that run without the
external tools. The real run's evidence is its report, not these tests.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from validation import val_g_template_comparator as comp


def _embedded(smiles: str) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=11)
    return mol


def test_connectivity_only_removes_all_chemistry():
    probe = comp.connectivity_only(_embedded("[NH3+][C@@H](Cc1ccccc1)C(=O)[O-]"))
    assert all(b.GetBondType() == Chem.BondType.SINGLE for b in probe.GetBonds())
    assert not any(a.GetIsAromatic() or a.GetFormalCharge() for a in probe.GetAtoms())
    assert all(a.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED for a in probe.GetAtoms())
    assert all(a.GetAtomicNum() > 1 for a in probe.GetAtoms())


@pytest.mark.parametrize("smiles", [
    "[NH3+][C@@H](Cc1ccccc1)C(=O)[O-]",
    "C/C=C/c1cc[nH+]cc1",
    "O=c1[nH]cnc2[nH]cnc12",
])
def test_template_recipe_recovers_the_template_chemistry(smiles):
    reference = _embedded(smiles)
    ligand = comp.rdkit_template_ligand(reference, reference)
    assert Chem.MolToSmiles(Chem.RemoveHs(ligand)) == Chem.MolToSmiles(Chem.RemoveHs(reference))
    assert Chem.GetFormalCharge(ligand) == Chem.GetFormalCharge(reference)


def test_template_recipe_keeps_heavy_atom_coordinates():
    reference = _embedded("CC(=O)Nc1ccc(O)cc1")
    ligand = comp.rdkit_template_ligand(reference, reference)
    before = Chem.RemoveHs(reference).GetConformer().GetPositions()
    after = Chem.RemoveHs(ligand).GetConformer().GetPositions()
    assert abs(before - after).max() < 1e-6


def test_arm5_uses_h_and_no_ph_model(monkeypatch):
    dispatcher = comp.OpenBabelHydrogenDispatcher()
    monkeypatch.setattr(dispatcher, "discover", lambda: "obabel")
    cmd = dispatcher.construct_command(Path("in.pdb"), Path("out.sdf"))
    assert cmd == ["obabel", "-ipdb", "in.pdb", "-osdf", "-O", "out.sdf", "-h"]


def test_refuses_without_authorization(monkeypatch):
    monkeypatch.delenv(comp.AUTHORIZATION_ENV, raising=False)
    engine = comp.TemplateComparatorEngine()
    with pytest.raises(comp.ComparatorRefusal, match="authorized"):
        comp.check_preconditions(True, engine)


def test_refuses_an_unpinned_open_babel(monkeypatch):
    monkeypatch.setenv(comp.AUTHORIZATION_ENV, "1")
    engine = comp.TemplateComparatorEngine()
    monkeypatch.setattr(engine.obabel, "probe_version", lambda: "3.1.0")
    with pytest.raises(comp.ComparatorRefusal, match="pins 3.2.1"):
        comp.check_preconditions(True, engine)


def test_refuses_when_a_frozen_file_changed(tmp_path):
    (tmp_path / "a.py").write_text("frozen\n")
    freeze = tmp_path / "freeze.json"
    freeze.write_text('{"files_sha256": {"a.py": "' + comp._sha256(tmp_path / "a.py") + '"}}')
    assert comp.verify_frozen_files(freeze, tmp_path) == {"a.py": comp._sha256(tmp_path / "a.py")}
    (tmp_path / "a.py").write_text("edited\n")
    with pytest.raises(comp.ComparatorRefusal, match="differ from the freeze"):
        comp.verify_frozen_files(freeze, tmp_path)


def test_committed_freeze_matches_the_committed_files():
    comp.verify_frozen_files()


def _result(arm2: bool, arm4: bool, arm5: bool) -> dict:
    def arm(valid):
        return {"valid": valid, "ranking_success": valid, "sampling_success": valid,
                "param_status": "VALID" if valid else "PARAM_CORRUPT"}
    return {"pdb_id": "X", "ccd_id": "Y", "arms": {"arm2": arm(arm2), "arm4": arm(arm4), "arm5": arm(arm5)}}


def test_summary_counts_and_pairs():
    results = [_result(True, True, False)] * 5 + [_result(True, False, False)] * 3 + [_result(False, True, True)]
    summary = comp.summarise(results, n_cohort=120)
    assert summary["arms"]["arm2"]["p_md_valid"] == 8
    assert summary["arms"]["arm4"]["p_md_valid"] == 6
    assert summary["arms"]["arm5"]["status_counts"] == {"PARAM_CORRUPT": 8, "VALID": 1}
    assert set(summary["contrasts"]) == {"arm2_vs_arm4", "arm2_vs_arm5"}


def test_evaluable_set_is_the_systems_with_a_frozen_receptor(tmp_path):
    manifest = tmp_path / "m.yaml"
    manifest.write_text(
        "entries:\n"
        "  - {pdb_id: 1AAA, ccd_id: L1, stratum: S1}\n"
        "  - {pdb_id: 2BBB, ccd_id: L2, stratum: S2}\n"
    )
    (tmp_path / "runs/1AAA_L1/common").mkdir(parents=True)
    (tmp_path / "runs/1AAA_L1/common/receptor.pdbqt").write_text("x")
    n, entries = comp.evaluable_entries(manifest, tmp_path / "runs")
    assert n == 2
    assert [e["pdb_id"] for e in entries] == ["1AAA"]
