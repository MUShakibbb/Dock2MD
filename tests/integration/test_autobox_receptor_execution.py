"""
test_autobox_receptor_execution.py

Real end-to-end execution of DD-054D's receptor-embedded autobox mode
(`--autobox-receptor`): automatic ligand detection, autobox computation,
cleaned-receptor generation, real Meeko receptor preparation, and real
Vina docking -- against `tests/fixtures/cid3152/receptor_with_ligand.pdb`,
the real, already-Meeko-validated `cid3152` receptor with a small
synthetic ligand (chain L, resname ZZZ, resnum 1) injected at the
real, established `cid3152` box center. Skips cleanly when the real
Vina binary is unavailable.

Also directly re-validates against the real `Minimized_4ey7.pdb`
receptor the checkpoint was designed against (a real, un-cleaned
Discovery-Studio-exported acetylcholinesterase/donepezil structure),
confirming automatic detection alone (no docking) on that real file.

Also verifies two follow-up review points: `receptor_autobox_cleaned.pdb`
is exclusive to `autobox_receptor` mode (never written by explicit-box
or external-file `autobox_ligand` runs), and that its presence does not
change the pre-existing `keep_prepared_inputs` retention policy for the
separate, system-tempdir prepared-receptor workspace.
"""

from __future__ import annotations

from pathlib import Path

import pytest

import dock2md.run_engine as run_engine_module
from dock2md.ligand_preparer import LigandCandidate
from dock2md.receptor_ligand_extraction import identify_receptor_bound_ligand
from dock2md.run_engine import RunEngine
from dock2md.utils import RunConfig

# DD-086: real docking-execution (vina/smina/gnina/autodock4)
# tests -- real wall time, excluded from the fast, every-push CI job.
pytestmark = pytest.mark.slow

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"
REPO_ROOT = Path(__file__).parent.parent.parent


@pytest.fixture
def receptor_with_ligand() -> Path:
    return FIXTURES_DIR / "cid3152" / "receptor_with_ligand.pdb"


@pytest.fixture
def cid3152_receptor_pdbqt() -> Path:
    return FIXTURES_DIR / "cid3152" / "receptor.pdbqt"


def _single_candidate(identifier: str, smiles: str = "CCO"):
    def _fake(*args, **kwargs):
        return [LigandCandidate(
            identifier=identifier, id_source="synthetic_row_index",
            original_format="smiles", smiles=smiles,
        )]
    return _fake


def test_real_minimized_4ey7_automatic_detection():
    """
    Real, un-cleaned, Discovery-Studio-exported receptor (the exact
    file this checkpoint was designed against) -- automatic detection
    alone, no docking (this file's ATOM records carry no element
    column, a real, pre-existing, unrelated data-quality issue that
    blocks Meeko receptor preparation regardless of autobox mode; see
    DD-054D's implementation report).
    """
    receptor = REPO_ROOT / "Minimized_4ey7.pdb"
    if not receptor.exists():
        pytest.skip("Minimized_4ey7.pdb not present in the working directory")

    candidate, audit = identify_receptor_bound_ligand(receptor)
    assert candidate.canonical_id == "A:E20:604"
    assert candidate.heavy_atom_count == 28
    assert audit == ()


def test_real_vina_autobox_receptor_execution(
    tmp_path, real_vina_bin, receptor_with_ligand, monkeypatch,
):
    if real_vina_bin is None:
        pytest.skip("real vina binary not available")

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", _single_candidate("autobox_receptor_vina"))
    config = RunConfig(
        receptor=receptor_with_ligand, ligands="unused",
        csv_output=tmp_path / "interactions.csv", score_threshold=0.0,
        autobox_receptor=True, engine="vina", n_conformers=5,
        runner_kwargs={"vina_bin": str(real_vina_bin), "exhaustiveness": 4},
        overwrite=True,
    )
    engine = RunEngine(config)
    # Real gap this test guards: with autobox_receptor, self._box is
    # deferred (None) until run() -- NOT resolved at construction time,
    # unlike every other box mode (see test_autobox_execution.py's own
    # pre-run() ._box assertions for the modes that ARE resolved early).
    assert engine._box is None

    engine.run()

    assert engine._box is not None
    assert engine._box.provenance.mode == "reference_ligand"
    assert engine._box.provenance.receptor_ligand_id == "L:ZZZ:1"

    cleaned = tmp_path / "receptor_autobox_cleaned.pdb"
    assert cleaned.exists()
    assert "ZZZ" not in cleaned.read_text()
    # every real protein ATOM line preserved (cid3152's own real atom count)
    original_atom_count = sum(
        1 for line in receptor_with_ligand.read_text().splitlines() if line.startswith("ATOM")
    )
    cleaned_atom_count = sum(
        1 for line in cleaned.read_text().splitlines() if line.startswith("ATOM")
    )
    assert cleaned_atom_count == original_atom_count

    # the original fixture file must never be modified
    assert "ZZZ" in receptor_with_ligand.read_text()

    summary = (tmp_path / "interactions.summary.csv").read_text()
    assert "autobox_receptor_vina" in summary
    assert ",failed," not in summary


def test_real_vina_autobox_receptor_retention_independent_of_prepared_workspace(
    tmp_path, real_vina_bin, receptor_with_ligand, monkeypatch,
):
    """
    receptor_autobox_cleaned.pdb is written directly to the output
    directory -- structurally independent of the separate, system
    tempdir `prepare_receptor` writes the prepared receptor PDBQT into
    (removed per the pre-existing `keep_prepared_inputs` retention
    policy). Verifies introducing the cleaned receptor did not change
    that pre-existing policy: with `keep_prepared_inputs` unset
    (default), the prepared-receptor workspace is still removed, while
    the cleaned receptor -- a reproducibility artifact, not a docking
    scratch file -- always survives regardless.
    """
    if real_vina_bin is None:
        pytest.skip("real vina binary not available")

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", _single_candidate("autobox_receptor_retention"))

    real_mkdtemp = run_engine_module.tempfile.mkdtemp
    captured = {}

    def _capturing_mkdtemp(*args, **kwargs):
        path = real_mkdtemp(*args, **kwargs)
        if kwargs.get("prefix") == "dock2md_run_receptor_":
            captured["receptor_workspace"] = path
        return path

    monkeypatch.setattr(run_engine_module.tempfile, "mkdtemp", _capturing_mkdtemp)

    config = RunConfig(
        receptor=receptor_with_ligand, ligands="unused",
        csv_output=tmp_path / "interactions.csv", score_threshold=0.0,
        autobox_receptor=True, engine="vina", n_conformers=5,
        runner_kwargs={"vina_bin": str(real_vina_bin), "exhaustiveness": 4},
        overwrite=True, keep_prepared_inputs=None,
    )
    RunEngine(config).run()

    assert "receptor_workspace" in captured
    assert not Path(captured["receptor_workspace"]).exists(), (
        "keep_prepared_inputs=None must still remove the prepared-receptor "
        "workspace exactly as before DD-054D"
    )

    cleaned = tmp_path / "receptor_autobox_cleaned.pdb"
    assert cleaned.exists(), "the cleaned receptor must survive regardless of keep_prepared_inputs"


def test_real_vina_autobox_receptor_run_manifest_provenance(
    tmp_path, real_vina_bin, receptor_with_ligand, monkeypatch,
):
    """Real --config path: run_manifest.json records receptor_ligand_id and cleaned_receptor."""
    if real_vina_bin is None:
        pytest.skip("real vina binary not available")

    import json

    import yaml

    from dock2md.workflow_config import load_workflow_config

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", _single_candidate("autobox_receptor_manifest"))

    doc = {
        "meta": {"schema_version": 1},
        "receptor": str(receptor_with_ligand),
        "ligands": "unused",
        "output": {
            "interactions_csv": str(tmp_path / "interactions.csv"),
            "run_manifest": str(tmp_path / "run_manifest.json"),
        },
        "docking": {
            "engine": "vina", "exhaustiveness": 4,
            "box": {"autobox_receptor": True},
        },
        "score_gate": {"threshold": 0.0},
    }
    config_path = tmp_path / "wf.yaml"
    config_path.write_text(yaml.safe_dump(doc))
    workflow = load_workflow_config(config_path)
    workflow.run_config.runner_kwargs = {"vina_bin": str(real_vina_bin)}
    workflow.run_config.n_conformers = 5
    workflow.run_config.overwrite = True

    RunEngine(workflow.run_config, workflow=workflow).run()

    manifest = json.loads((tmp_path / "run_manifest.json").read_text())
    provenance = manifest["run_stage"]["box_provenance"]
    assert provenance["receptor_ligand_id"] == "L:ZZZ:1"
    assert provenance["mode"] == "reference_ligand"
    assert manifest["run_stage"]["output_paths"]["cleaned_receptor"] == str(
        tmp_path / "receptor_autobox_cleaned.pdb"
    )


# ==========================================================
# receptor_autobox_cleaned.pdb must be exclusive to autobox_receptor mode
# ==========================================================


def test_real_vina_explicit_box_never_writes_cleaned_receptor(
    tmp_path, real_vina_bin, cid3152_receptor_pdbqt, monkeypatch,
):
    if real_vina_bin is None:
        pytest.skip("real vina binary not available")

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", _single_candidate("explicit_box_vina"))
    config = RunConfig(
        receptor=cid3152_receptor_pdbqt, ligands="unused",
        csv_output=tmp_path / "interactions.csv", score_threshold=0.0,
        box_center=(-13.856281746031746, -43.586503968253965, 27.946428571428573),
        box_size=(22.0, 22.0, 22.0),
        engine="vina", n_conformers=5,
        runner_kwargs={"vina_bin": str(real_vina_bin), "exhaustiveness": 4},
        overwrite=True,
    )
    RunEngine(config).run()

    assert not (tmp_path / "receptor_autobox_cleaned.pdb").exists()


def test_real_vina_external_autobox_ligand_never_writes_cleaned_receptor(
    tmp_path, real_vina_bin, cid3152_receptor_pdbqt, cid3152_positioned_reference, monkeypatch,
):
    if real_vina_bin is None:
        pytest.skip("real vina binary not available")

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", _single_candidate("autobox_ligand_vina"))
    config = RunConfig(
        receptor=cid3152_receptor_pdbqt, ligands="unused",
        csv_output=tmp_path / "interactions.csv", score_threshold=0.0,
        autobox_ligand=cid3152_positioned_reference, engine="vina", n_conformers=5,
        runner_kwargs={"vina_bin": str(real_vina_bin), "exhaustiveness": 4},
        overwrite=True,
    )
    RunEngine(config).run()

    assert not (tmp_path / "receptor_autobox_cleaned.pdb").exists()
