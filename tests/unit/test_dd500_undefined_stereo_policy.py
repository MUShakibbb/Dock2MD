"""DD-500: opt-in refusal policy for unspecified stereocentres and E/Z double bonds."""
from __future__ import annotations

import logging
from pathlib import Path
from unittest.mock import patch

import pytest
import yaml
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.chembl_config import ChemblConfigError, load_chembl_config
from dock2md.chembl_curation import curate_activities, format_funnel_summary
from dock2md.chembl_provenance import capture_chembl_retrieval_provenance
from dock2md.cli import CLI
from dock2md.exceptions import LigandPreparationError, WriterError
from dock2md.ligand_preparer import (
    VALID_UNDEFINED_STEREO_POLICIES,
    LigandCandidate,
    LigandPreparer,
    validate_undefined_stereo_policy,
)
from dock2md.resume import RunProvenance, _snapshot_effective_config
from dock2md.run_manifest import build_effective_configuration
from dock2md.utils import RunConfig
from dock2md.workflow_config import WorkflowConfigError, load_workflow_config

_REPO = Path(__file__).resolve().parents[2]
_EXAMPLE = _REPO / "examples" / "protein-ligand-basic"


def _candidate(smiles: str, ident: str = "LIG1") -> LigandCandidate:
    return LigandCandidate(
        identifier=ident,
        id_source="user",
        original_format="smiles",
        smiles=smiles,
    )


def _sdf_3d_candidate(smiles: str, ident: str = "LIG3D") -> LigandCandidate:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    assert AllChem.EmbedMolecule(mol, params) == 0
    return LigandCandidate(
        identifier=ident,
        id_source="user",
        original_format="sdf",
        sdf_block=Chem.MolToMolBlock(mol),
    )


def _base_workflow_doc(**prep_extra) -> dict:
    doc = {
        "receptor": str(_EXAMPLE / "receptor.pdb"),
        "ligands": str(_EXAMPLE / "reference_ligand.sdf"),
        "output": {"interactions_csv": "out.csv"},
        "docking": {"engine": "vina", "box": {"center": [0.0, 0.0, 0.0]}},
    }
    if prep_extra:
        doc["ligand_preparation"] = prep_extra
    return doc


def test_validate_undefined_stereo_policy_accepts_only_warn_and_refuse():
    assert VALID_UNDEFINED_STEREO_POLICIES == ("warn", "refuse")
    assert validate_undefined_stereo_policy("warn") == "warn"
    assert validate_undefined_stereo_policy("refuse") == "refuse"
    for bad in ("error", "ignore", "", True, False, None, 1):
        with pytest.raises(ValueError, match="undefined_stereo"):
            validate_undefined_stereo_policy(bad)


def test_default_warn_preserves_dd480_embedding_and_warning(caplog):
    preparer = LigandPreparer(n_conformers=1, seed=42)
    with caplog.at_level(logging.WARNING, logger="dock2md.ligand_preparer"):
        prepared = preparer.prepare(_candidate("CC(F)Cl", "CHIRAL_UNSPEC"))
    assert prepared.provenance.stereochemistry_source == "arbitrarily_assigned_during_embedding"
    assert any("1 stereocentre(s) and 0 double bond(s) unspecified" in r.message for r in caplog.records)


def test_refuse_rejects_unspecified_tetrahedral_center_before_embedding():
    preparer = LigandPreparer(n_conformers=1, seed=42, undefined_stereo="refuse")
    with patch.object(LigandPreparer, "_embed_and_optimize", side_effect=AssertionError("must refuse before ETKDG")):
        with pytest.raises(LigandPreparationError) as exc_info:
            preparer.prepare(_candidate("CC(F)Cl", "CHIRAL_UNSPEC"))
    err = exc_info.value
    assert err.undefined_stereo_rejection is True
    assert err.salt_rejection is False
    assert "CHIRAL_UNSPEC" in str(err)
    assert "1 stereocentre(s) and 0 double bond(s) unspecified" in str(err)
    assert err.fix_suggestion and "undefined_stereo='warn'" in err.fix_suggestion


def test_refuse_rejects_unspecified_ez_double_bond_before_embedding():
    preparer = LigandPreparer(n_conformers=1, seed=42, undefined_stereo="refuse")
    with patch.object(LigandPreparer, "_embed_and_optimize", side_effect=AssertionError("must refuse before ETKDG")):
        with pytest.raises(LigandPreparationError) as exc_info:
            preparer.prepare(_candidate("FC=CF", "EZ_UNSPEC"))
    err = exc_info.value
    assert err.undefined_stereo_rejection is True
    assert "0 stereocentre(s) and 1 double bond(s) unspecified" in str(err)


def test_refuse_accepts_fully_specified_isomeric_and_achiral_smiles():
    preparer = LigandPreparer(n_conformers=1, seed=42, undefined_stereo="refuse")
    p_chiral = preparer.prepare(_candidate("C[C@H](F)Cl", "CHIRAL_SPEC"))
    p_ez = preparer.prepare(_candidate("F/C=C/F", "EZ_SPEC"))
    p_achiral = preparer.prepare(_candidate("c1ccccc1", "BENZENE"))
    assert p_chiral.provenance.stereochemistry_source == "input"
    assert p_ez.provenance.stereochemistry_source == "input"
    assert p_achiral.provenance.stereochemistry_source == "input"


def test_refuse_does_not_reject_valid_3d_input():
    preparer = LigandPreparer(n_conformers=1, seed=42, undefined_stereo="refuse")
    # 3-D SDF already realizes a concrete geometry; no arbitrary embedding occurs.
    prepared = preparer.prepare(_sdf_3d_candidate("CC(F)Cl", "ALREADY_3D"))
    assert prepared.provenance.source_3d == "input"
    assert prepared.provenance.stereochemistry_source == "input"


def _sdf_2d_candidate(smiles: str, ident: str, *, wavy_bond: tuple[int, int] | None = None) -> LigandCandidate:
    mol = Chem.MolFromSmiles(smiles)
    AllChem.Compute2DCoords(mol)
    if wavy_bond is not None:
        mol.GetBondBetweenAtoms(*wavy_bond).SetBondDir(Chem.BondDir.UNKNOWN)
    return LigandCandidate(
        identifier=ident,
        id_source="user",
        original_format="sdf",
        sdf_block=Chem.MolToMolBlock(mol),
    )


def test_2d_sdf_crossed_ez_and_wavy_chiral_refused_and_flagged(caplog):
    # MDL V2000 2-D SDF encodes unspecified E/Z as crossed cfg=3 (StereoSpecified.Unknown)
    # and wavy tetrahedral bonds as cfg=4 (FindMolChiralCenters CIP == 'NoValue').
    ez_2d = _sdf_2d_candidate("FC=CF", "EZ_2D_CROSSED")
    wavy_2d = _sdf_2d_candidate("CC(F)Cl", "CHIRAL_2D_WAVY", wavy_bond=(1, 2))
    ez_spec_2d = _sdf_2d_candidate("F/C=C/F", "EZ_2D_SPEC")

    refuser = LigandPreparer(n_conformers=1, seed=42, undefined_stereo="refuse")
    with patch.object(LigandPreparer, "_embed_and_optimize", side_effect=AssertionError("must refuse before ETKDG")):
        with pytest.raises(LigandPreparationError) as ez_err:
            refuser.prepare(ez_2d)
        assert ez_err.value.undefined_stereo_rejection is True
        assert "0 stereocentre(s) and 1 double bond(s) unspecified" in str(ez_err.value)

        with pytest.raises(LigandPreparationError) as wavy_err:
            refuser.prepare(wavy_2d)
        assert wavy_err.value.undefined_stereo_rejection is True
        assert "1 stereocentre(s) and 0 double bond(s) unspecified" in str(wavy_err.value)

    # Specified 2-D E/Z SDF still passes refuse mode cleanly
    prepared_spec = refuser.prepare(ez_spec_2d)
    assert prepared_spec.provenance.stereochemistry_source == "input"

    # Under default warn mode, both 2-D SDF unspecified stereo cases are also flagged and warned
    warner = LigandPreparer(n_conformers=1, seed=42, undefined_stereo="warn")
    with caplog.at_level(logging.WARNING, logger="dock2md.ligand_preparer"):
        p_ez = warner.prepare(ez_2d)
        p_wavy = warner.prepare(wavy_2d)
    assert p_ez.provenance.stereochemistry_source == "arbitrarily_assigned_during_embedding"
    assert p_wavy.provenance.stereochemistry_source == "arbitrarily_assigned_during_embedding"
    assert any("EZ_2D_CROSSED" in r.message and "1 double bond(s)" in r.message for r in caplog.records)
    assert any("CHIRAL_2D_WAVY" in r.message and "1 stereocentre(s)" in r.message for r in caplog.records)


def test_run_config_and_effective_configuration_validate_and_record_policy(tmp_path):
    rc_default = RunConfig(
        receptor=_EXAMPLE / "receptor.pdb",
        ligands="CCO",
        csv_output=tmp_path / "out.csv",
        score_threshold=-5.0,
        box_center=(0.0, 0.0, 0.0),
    )
    assert rc_default.undefined_stereo == "warn"
    assert build_effective_configuration(rc_default)["undefined_stereo"] == "warn"

    rc_refuse = RunConfig(
        receptor=_EXAMPLE / "receptor.pdb",
        ligands="CCO",
        csv_output=tmp_path / "out.csv",
        score_threshold=-5.0,
        box_center=(0.0, 0.0, 0.0),
        undefined_stereo="refuse",
    )
    assert rc_refuse.undefined_stereo == "refuse"
    assert build_effective_configuration(rc_refuse)["undefined_stereo"] == "refuse"

    with pytest.raises(ValueError, match="undefined_stereo"):
        RunConfig(
            receptor=_EXAMPLE / "receptor.pdb",
            ligands="CCO",
            csv_output=tmp_path / "out.csv",
            score_threshold=-5.0,
            box_center=(0.0, 0.0, 0.0),
            undefined_stereo="drop",
        )


def test_workflow_yaml_and_cli_override_precedence(tmp_path):
    wf_path = tmp_path / "wf.yaml"
    wf_path.write_text(yaml.safe_dump(_base_workflow_doc(undefined_stereo="refuse")))
    wf = load_workflow_config(wf_path)
    assert wf.run_config.undefined_stereo == "refuse"
    assert wf.effective_configuration["undefined_stereo"] == "refuse"

    # CLI override wins over YAML
    wf_over = load_workflow_config(wf_path, cli_overrides={"undefined_stereo": "warn"})
    assert wf_over.run_config.undefined_stereo == "warn"
    assert wf_over.effective_configuration["undefined_stereo"] == "warn"

    # Invalid YAML value raises WorkflowConfigError
    bad_path = tmp_path / "bad.yaml"
    bad_path.write_text(yaml.safe_dump(_base_workflow_doc(undefined_stereo="strict")))
    with pytest.raises(WorkflowConfigError, match="ligand_preparation.undefined_stereo"):
        load_workflow_config(bad_path)


def test_cli_parses_undefined_stereo_on_run_and_dock():
    cli = CLI()
    run_args = cli.parser.parse_args([
        "run", "-r", "rec.pdb", "--ligands", "ligs.smi", "-o", "out.csv",
        "--box-center", "0", "0", "0", "--undefined-stereo", "refuse",
    ])
    assert run_args.undefined_stereo == "refuse"
    assert cli._collect_workflow_overrides(run_args)["undefined_stereo"] == "refuse"

    dock_args = cli.parser.parse_args([
        "dock", "-r", "rec.pdb", "--ligands", "ligs.smi", "-o", "out_dir",
        "--box-center", "0", "0", "0", "--undefined-stereo", "warn",
    ])
    assert dock_args.undefined_stereo == "warn"
    assert cli._collect_workflow_overrides(dock_args)["undefined_stereo"] == "warn"


def test_resume_compatibility_handles_legacy_and_changed_policy(tmp_path):
    def _cfg(policy: str = "warn") -> RunConfig:
        return RunConfig(
            receptor=_EXAMPLE / "receptor.pdb",
            ligands="CCO",
            csv_output=tmp_path / "out.csv",
            score_threshold=-5.0,
            box_center=(0.0, 0.0, 0.0),
            undefined_stereo=policy,
        )

    assert _snapshot_effective_config(_cfg("refuse"))["undefined_stereo"] == "refuse"

    # Same policy resumes cleanly
    prov_refuse = RunProvenance.capture(_cfg("refuse"), "0.5.0")
    prov_refuse.check_compatible(_cfg("refuse"), "0.5.0")

    # Different policy refuses
    with pytest.raises(WriterError, match="undefined_stereo"):
        prov_refuse.check_compatible(_cfg("warn"), "0.5.0")

    # Legacy checkpoint (without `undefined_stereo` key) resumes under default 'warn'
    legacy_eff = {k: v for k, v in _snapshot_effective_config(_cfg("warn")).items() if k != "undefined_stereo"}
    legacy_prov = RunProvenance(dock2md_version="0.5.0", effective_config=legacy_eff)
    legacy_prov.check_compatible(_cfg("warn"), "0.5.0")

    # Legacy checkpoint refuses under opt-in 'refuse'
    with pytest.raises(WriterError, match="undefined_stereo"):
        legacy_prov.check_compatible(_cfg("refuse"), "0.5.0")


def test_chembl_config_curation_and_provenance_support_undefined_stereo(tmp_path):
    base_doc = {
        "meta": {"version": 1},
        "target": {"chembl_id": "CHEMBL203"},
        "activity": {
            "types": ["IC50"],
            "relation": {"allowed": ["="]},
            "threshold": {"value": 1000, "unit": "nM"},
        },
        "structure": {"require_structure": True, "undefined_stereo": "refuse"},
        "output": {"format": ["sdf", "csv"], "directory": str(tmp_path / "out")},
    }
    cfg_path = tmp_path / "chembl.yaml"
    cfg_path.write_text(yaml.safe_dump(base_doc))
    cfg = load_chembl_config(cfg_path)
    assert cfg.undefined_stereo == "refuse"

    bad_doc = dict(base_doc, structure={"require_structure": True, "undefined_stereo": "bad"})
    bad_path = tmp_path / "chembl_bad.yaml"
    bad_path.write_text(yaml.safe_dump(bad_doc))
    with pytest.raises(ChemblConfigError, match="structure.undefined_stereo"):
        load_chembl_config(bad_path)

    target_record = {
        "target_chembl_id": "CHEMBL203",
        "pref_name": "EGFR",
        "organism": "Homo sapiens",
        "target_type": "SINGLE PROTEIN",
    }
    activities = [
        {
            "activity_id": 1,
            "molecule_chembl_id": "CHEMBL_UNSPEC",
            "standard_type": "IC50",
            "standard_relation": "=",
            "standard_value": "100",
            "standard_units": "nM",
            "pchembl_value": "7.0",
            "data_validity_comment": None,
            "potential_duplicate": 0,
            "standard_flag": 1,
            "assay_chembl_id": "CHEMBL_A1",
            "assay_type": "B",
        },
        {
            "activity_id": 2,
            "molecule_chembl_id": "CHEMBL_SPEC",
            "standard_type": "IC50",
            "standard_relation": "=",
            "standard_value": "100",
            "standard_units": "nM",
            "pchembl_value": "7.0",
            "data_validity_comment": None,
            "potential_duplicate": 0,
            "standard_flag": 1,
            "assay_chembl_id": "CHEMBL_A1",
            "assay_type": "B",
        },
    ]
    structures = {
        "CHEMBL_UNSPEC": "CC(F)Cl",
        "CHEMBL_SPEC": "C[C@H](F)Cl",
    }
    curation = curate_activities(activities, target_record, cfg, structures)
    prepared_ids = [cid for cid, _ in curation.prepared_ligands]
    assert prepared_ids == ["CHEMBL_SPEC"]
    assert curation.funnel.molecules_missing_sdf_by_reason.get("structure_preparation_failed") == 1
    assert curation.funnel.molecules_undefined_stereo_rejected == 1

    summary_text = "\n".join(
        format_funnel_summary(curation.funnel, cfg.allow_salts, undefined_stereo=cfg.undefined_stereo)
    )
    assert "undefined stereo: 1" in summary_text
    assert "structure.undefined_stereo: warn" in summary_text

    prov = capture_chembl_retrieval_provenance(
        cfg,
        target_record,
        {"chembl_db_version": "ChEMBL_34", "chembl_release_date": "2024-03"},
        curation.funnel,
    )
    assert prov.undefined_stereo == "refuse"
    assert prov.molecules_undefined_stereo_rejected == 1


def test_worker_init_forwards_undefined_stereo_policy(tmp_path):
    import queue
    from dock2md.run_engine import workers as workers_mod
    from dock2md.docking_runner import DockingBox

    root_logger = logging.getLogger()
    orig_handlers = list(root_logger.handlers)
    orig_preparer = workers_mod._worker_ligand_preparer
    try:
        workers_mod._init_worker(
            engine_name="vina",
            runner_kwargs={},
            gnina_score="cnnscore",
            n_conformers=1,
            embedding_seed=42,
            optimize_existing_3d=False,
            allow_salts=False,
            build_config_kwargs={
                "receptor": _EXAMPLE / "receptor.pdb",
                "docking": _EXAMPLE / "reference_ligand.sdf",
                "include_hetatm": False,
                "validate": True,
            },
            receptor=None,
            box=DockingBox(center=(0.0, 0.0, 0.0), size=(20.0, 20.0, 20.0)),
            score_threshold=-5.0,
            ranking_active=False,
            ranking_primary_metric=None,
            eligibility_expression=None,
            keep_complexes=None,
            keep_raw_docking_output=None,
            keep_prepared_inputs=None,
            dock_only=False,
            poses_per_compound=1,
            log_queue=queue.Queue(),
            undefined_stereo="refuse",
        )
        assert workers_mod._worker_ligand_preparer is not None
        assert workers_mod._worker_ligand_preparer.undefined_stereo == "refuse"
    finally:
        root_logger.handlers = orig_handlers
        workers_mod._worker_ligand_preparer = orig_preparer
