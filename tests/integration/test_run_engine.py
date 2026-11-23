"""
test_run_engine.py

Real end-to-end `RunEngine` validation: the absolute-threshold
streaming gate (DD-024) and per-candidate failure isolation
(extending EV-FAIL-001/002), both against the real, committed CID 3152
receptor fixture and the real `~/E7/vina` binary (skipped if
unavailable). See EV-RUN-007/008.

Also covers the `--keep-complexes` persistence-lifecycle correction:
`RunEngine` had never called its own, already-correctly-configured
`ComplexWriter` (see the `--keep-complexes` tests below).
"""

from __future__ import annotations

import tempfile
from pathlib import Path

import pytest

from dock2md.exceptions import DockingRunnerError

import dock2md.run_engine as run_engine_module
import dock2md.run_engine.pipeline as pipeline_module
from dock2md.ligand_preparer import LigandCandidate
from dock2md.models import Atom, Ligand, Protein
from dock2md.run_engine import RunEngine
from dock2md.utils import RunConfig
from dock2md.writer import ComplexWriter

# DD-086: real docking-execution (vina/smina/gnina/autodock4)
# tests -- real wall time, excluded from the fast, every-push CI job.
pytestmark = pytest.mark.slow

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"


@pytest.fixture
def cid3152_receptor() -> Path:
    return FIXTURES_DIR / "cid3152" / "receptor.pdbqt"


def _require_vina(real_vina_bin):
    if real_vina_bin is None:
        pytest.skip("real vina binary not available")
    return real_vina_bin


def test_real_run_engine_end_to_end_library(tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor):
    vina_bin = _require_vina(real_vina_bin)
    config = RunConfig(
        receptor=cid3152_receptor,
        ligands=str(FIXTURES_DIR / "ligand_library" / "smiles_library.csv"),
        csv_output=tmp_path / "interactions.csv",
        score_threshold=0.0,  # lenient -- every real Vina score is negative and passes
        box_center=cid3152_docking_box.center,
        box_size=cid3152_docking_box.size,
        engine="vina",
        n_conformers=5,
        runner_kwargs={"vina_bin": str(vina_bin), "exhaustiveness": 4},
        overwrite=True,
    )

    #
    # Restrict to the first 2 real rows for test speed -- real
    # execution, not mocked, just a smaller real batch.
    #
    original = run_engine_module.discover_ligand_candidates

    def _sliced(*args, **kwargs):
        return original(*args, **kwargs)[:2]

    run_engine_module.discover_ligand_candidates = _sliced
    try:
        RunEngine(config).run()
    finally:
        run_engine_module.discover_ligand_candidates = original

    summary_path = tmp_path / "interactions.summary.csv"
    assert summary_path.exists()
    summary_text = summary_path.read_text()
    assert "CMPD1" in summary_text
    assert "CMPD2" in summary_text
    assert ",ok," in summary_text  # at least one real successful reconstruction+PLIP


def test_real_absolute_threshold_gate(tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor):
    """DD-024: an unreachable real threshold gates out a real candidate before reconstruction/PLIP."""

    vina_bin = _require_vina(real_vina_bin)
    config = RunConfig(
        receptor=cid3152_receptor,
        ligands="unused",
        csv_output=tmp_path / "gated.csv",
        score_threshold=-100.0,  # no real Vina score gets anywhere near this
        box_center=cid3152_docking_box.center,
        box_size=cid3152_docking_box.size,
        engine="vina",
        n_conformers=5,
        runner_kwargs={"vina_bin": str(vina_bin), "exhaustiveness": 4},
        overwrite=True,
    )

    def _fake_candidates(*args, **kwargs):
        return [LigandCandidate(
            identifier="ethanol_gate_test", id_source="synthetic_row_index",
            original_format="smiles", smiles="CCO",
        )]

    original = run_engine_module.discover_ligand_candidates
    run_engine_module.discover_ligand_candidates = _fake_candidates
    try:
        RunEngine(config).run()
    finally:
        run_engine_module.discover_ligand_candidates = original

    summary_text = (tmp_path / "gated.summary.csv").read_text()
    assert "ethanol_gate_test" in summary_text
    assert ",gated," in summary_text
    assert "score_threshold" in summary_text


def test_real_per_candidate_failure_isolation(tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor):
    """One invalid candidate must not abort real execution of the others (extends EV-FAIL-001/002)."""

    vina_bin = _require_vina(real_vina_bin)
    config = RunConfig(
        receptor=cid3152_receptor,
        ligands="unused",
        csv_output=tmp_path / "isolation.csv",
        score_threshold=0.0,
        box_center=cid3152_docking_box.center,
        box_size=cid3152_docking_box.size,
        engine="vina",
        n_conformers=5,
        runner_kwargs={"vina_bin": str(vina_bin), "exhaustiveness": 4},
        overwrite=True,
    )

    def _mixed_candidates(*args, **kwargs):
        return [
            LigandCandidate(identifier="good1", id_source="synthetic_row_index", original_format="smiles", smiles="CCO"),
            LigandCandidate(identifier="broken", id_source="synthetic_row_index", original_format="smiles", smiles="not_a_smiles((("),
            LigandCandidate(identifier="good2", id_source="synthetic_row_index", original_format="smiles", smiles="CCC"),
        ]

    original = run_engine_module.discover_ligand_candidates
    run_engine_module.discover_ligand_candidates = _mixed_candidates
    try:
        RunEngine(config).run()
    finally:
        run_engine_module.discover_ligand_candidates = original

    summary_text = (tmp_path / "isolation.summary.csv").read_text()
    lines = {row.split(",")[0]: row for row in summary_text.splitlines()[1:]}
    assert "broken" in lines and ",failed," in lines["broken"]
    assert "ligand_preparation" in lines["broken"]
    #
    # The two valid, real-executing candidates were unaffected by the
    # broken one -- both completed real Vina execution (ok or gated,
    # never "failed" for a reason connected to the broken candidate).
    #
    assert "good1" in lines and ",failed," not in lines["good1"]
    assert "good2" in lines and ",failed," not in lines["good2"]


# ==========================================================
# --keep-complexes persistence-lifecycle correction
# ==========================================================


def test_real_keep_complexes_writes_complex_and_still_deletes_temp_workspace(
    tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor,
):
    """
    A + G: the --keep-complexes correction. Must fail against baseline
    2838d74 (no complex file would ever exist -- RunEngine never called
    ComplexWriter.write). Also proves the per-ligand temporary docking
    workspace is still deleted (DD-047 streaming cleanup unaffected by
    this correction) -- the retained complex lives outside it, in the
    user-chosen --keep-complexes directory.
    """
    vina_bin = _require_vina(real_vina_bin)
    complexes_dir = tmp_path / "complexes"
    config = RunConfig(
        receptor=cid3152_receptor,
        ligands="unused",
        csv_output=tmp_path / "keep.csv",
        score_threshold=0.0,
        box_center=cid3152_docking_box.center,
        box_size=cid3152_docking_box.size,
        engine="vina",
        n_conformers=5,
        runner_kwargs={"vina_bin": str(vina_bin), "exhaustiveness": 4},
        overwrite=True,
        keep_complexes=complexes_dir,
    )

    def _fake_candidates(*args, **kwargs):
        return [LigandCandidate(
            identifier="keep_complexes_test", id_source="synthetic_row_index",
            original_format="smiles", smiles="CCO",
        )]

    workspace_glob = "dock2md_run_ligand_*"
    before = {p.name for p in Path(tempfile.gettempdir()).glob(workspace_glob)}

    original = run_engine_module.discover_ligand_candidates
    run_engine_module.discover_ligand_candidates = _fake_candidates
    try:
        RunEngine(config).run()
    finally:
        run_engine_module.discover_ligand_candidates = original

    # A: the deterministic complex file exists, with real protein AND
    # ligand records (not merely a copy of the raw docking output).
    # DD-058F2: retained output now lives inside a candidate_index-
    # sharded subdirectory ({bucket}/{index}_{identifier}/), not flat
    # in complexes_dir -- glob recursively.
    matches = list(complexes_dir.glob("**/keep_complexes_test_pose*_complex.pdb"))
    assert len(matches) == 1
    text = matches[0].read_text()
    assert "ATOM" in text  # real receptor/protein records
    assert "HETATM" in text  # real reconstructed ligand records
    assert "END" in text

    # G: no NEW per-ligand workspace directory from this run remains.
    after = {p.name for p in Path(tempfile.gettempdir()).glob(workspace_glob)}
    assert after - before == set()


def test_real_keep_complexes_score_gate_fail_writes_no_complex(
    tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor,
):
    """B: a compound gated out by the DD-024 absolute threshold never reaches reconstruction, so no complex is written."""
    vina_bin = _require_vina(real_vina_bin)
    complexes_dir = tmp_path / "complexes"
    config = RunConfig(
        receptor=cid3152_receptor,
        ligands="unused",
        csv_output=tmp_path / "gated_keep.csv",
        score_threshold=-100.0,  # unreachable -- every real candidate is gated out
        box_center=cid3152_docking_box.center,
        box_size=cid3152_docking_box.size,
        engine="vina",
        n_conformers=5,
        runner_kwargs={"vina_bin": str(vina_bin), "exhaustiveness": 4},
        overwrite=True,
        keep_complexes=complexes_dir,
    )

    def _fake_candidates(*args, **kwargs):
        return [LigandCandidate(
            identifier="gate_keep_test", id_source="synthetic_row_index",
            original_format="smiles", smiles="CCO",
        )]

    original = run_engine_module.discover_ligand_candidates
    run_engine_module.discover_ligand_candidates = _fake_candidates
    try:
        RunEngine(config).run()
    finally:
        run_engine_module.discover_ligand_candidates = original

    assert not complexes_dir.exists() or not list(complexes_dir.glob("**/*_complex.pdb"))


def test_real_keep_complexes_retained_despite_downstream_plip_failure(
    tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor,
):
    """
    C: proves the chosen persistence point (before PLIP, DD-047/DD-050
    lifecycle). A compound that reconstructs successfully but then fails
    PLIP must still retain its complex. Uses the same narrow
    named-function monkeypatch convention this file already establishes
    for `discover_ligand_candidates`, applied to the one PLIP-input
    serialization call `_reconstruct_and_analyze` makes.
    """
    vina_bin = _require_vina(real_vina_bin)
    complexes_dir = tmp_path / "complexes"
    config = RunConfig(
        receptor=cid3152_receptor,
        ligands="unused",
        csv_output=tmp_path / "plipfail_keep.csv",
        score_threshold=0.0,
        box_center=cid3152_docking_box.center,
        box_size=cid3152_docking_box.size,
        engine="vina",
        n_conformers=5,
        runner_kwargs={"vina_bin": str(vina_bin), "exhaustiveness": 4},
        overwrite=True,
        keep_complexes=complexes_dir,
    )

    def _fake_candidates(*args, **kwargs):
        return [LigandCandidate(
            identifier="plip_fail_keep_test", id_source="synthetic_row_index",
            original_format="smiles", smiles="CCO",
        )]

    def _broken_serialize(*args, **kwargs):
        raise RuntimeError("simulated PLIP-input serialization failure (test-only)")

    original_candidates = run_engine_module.discover_ligand_candidates
    original_serialize = pipeline_module.serialize_complex_for_plip
    run_engine_module.discover_ligand_candidates = _fake_candidates
    pipeline_module.serialize_complex_for_plip = _broken_serialize
    try:
        # The only compound fails, so the run ends with an error (DD-372), after writing its outputs.
        with pytest.raises(DockingRunnerError, match="No compound was processed successfully"):
            RunEngine(config).run()
    finally:
        run_engine_module.discover_ligand_candidates = original_candidates
        pipeline_module.serialize_complex_for_plip = original_serialize

    # PLIP genuinely failed for this compound (a real, recorded failure)...
    summary_text = (tmp_path / "plipfail_keep.summary.csv").read_text()
    assert "plip_fail_keep_test" in summary_text
    assert ",failed," in summary_text
    assert "plip_analysis" in summary_text
    # ...yet the complex written BEFORE PLIP was attempted still exists.
    # DD-058F2: sharded subdirectory, glob recursively.
    matches = list(complexes_dir.glob("**/plip_fail_keep_test_pose*_complex.pdb"))
    assert len(matches) == 1


def test_real_keep_complexes_write_failure_is_non_fatal(
    tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor,
):
    """D: a raising ComplexWriter.write is logged and non-fatal -- the compound is not converted to a reconstruction failure, and PLIP still proceeds."""
    vina_bin = _require_vina(real_vina_bin)
    complexes_dir = tmp_path / "complexes"
    config = RunConfig(
        receptor=cid3152_receptor,
        ligands="unused",
        csv_output=tmp_path / "writefail_keep.csv",
        score_threshold=0.0,
        box_center=cid3152_docking_box.center,
        box_size=cid3152_docking_box.size,
        engine="vina",
        n_conformers=5,
        runner_kwargs={"vina_bin": str(vina_bin), "exhaustiveness": 4},
        overwrite=True,
        keep_complexes=complexes_dir,
    )

    def _fake_candidates(*args, **kwargs):
        return [LigandCandidate(
            identifier="write_fail_keep_test", id_source="synthetic_row_index",
            original_format="smiles", smiles="CCO",
        )]

    def _broken_write(*args, **kwargs):
        raise OSError("simulated disk failure (test-only)")

    original_candidates = run_engine_module.discover_ligand_candidates
    run_engine_module.discover_ligand_candidates = _fake_candidates
    engine = RunEngine(config)
    engine._build_engine.writer.write = _broken_write
    try:
        engine.run()
    finally:
        run_engine_module.discover_ligand_candidates = original_candidates

    # No complex was actually written (the write itself failed)...
    assert not complexes_dir.exists() or not list(complexes_dir.glob("**/*_complex.pdb"))
    # ...but the compound was NOT converted to a reconstruction failure --
    # PLIP still ran and the compound completed normally.
    summary_text = (tmp_path / "writefail_keep.summary.csv").read_text()
    lines = {row.split(",")[0]: row for row in summary_text.splitlines()[1:]}
    assert "write_fail_keep_test" in lines
    assert ",failed," not in lines["write_fail_keep_test"]
    assert (
        ",ok," in lines["write_fail_keep_test"]
        or ",zero_interactions," in lines["write_fail_keep_test"]
    )


def test_keep_complexes_writer_configured_overwrite_true_and_second_write_replaces(
    tmp_path, cid3152_receptor,
):
    """
    H: `RunEngine`'s own `ComplexWriter` is configured `overwrite=True`
    (inherited from the `InteractionsEngine` precedent, unchanged by this
    correction), so a second write to the same deterministic path
    replaces the file rather than raising. Verified directly at the
    writer level -- no real docking needed (this test never calls
    `.run()`), avoiding a wasteful second real docking execution.
    """
    config = RunConfig(
        receptor=cid3152_receptor,
        ligands="unused",
        csv_output=tmp_path / "unused.csv",
        score_threshold=0.0,
        box_center=(0.0, 0.0, 0.0),
        engine="vina",
        keep_complexes=tmp_path / "complexes",
    )
    engine = RunEngine(config)
    assert isinstance(engine._build_engine.writer, ComplexWriter)
    assert engine._build_engine.writer.overwrite is True

    protein = Protein(
        filename="r.pdb",
        atoms=[Atom(index=1, name="CA", element="C", residue_name="ALA",
                    residue_index=1, chain_id="A", x=0.0, y=0.0, z=0.0)],
        pdb_lines=[], chain_ids=["A"], segment_count=1,
    )
    ligand_v1 = Ligand(
        filename="l.sdf", name="LIG", rdkit_mol=None,
        atoms=[Atom(index=1, name="C1", element="C", residue_name="LIG",
                    residue_index=1, chain_id="A", x=1.0, y=1.0, z=1.0,
                    record_type="HETATM")],
        bonds=[],
    )
    ligand_v2 = Ligand(
        filename="l.sdf", name="LIG", rdkit_mol=None,
        atoms=[Atom(index=1, name="C1", element="C", residue_name="LIG",
                    residue_index=1, chain_id="A", x=9.0, y=9.0, z=9.0,
                    record_type="HETATM")],
        bonds=[],
    )

    result1 = engine._build_engine.writer.write(
        protein=protein, ligand=ligand_v1, identifier="overwrite_test", pose=1,
    )
    text1 = result1.output_file.read_text()
    result2 = engine._build_engine.writer.write(
        protein=protein, ligand=ligand_v2, identifier="overwrite_test", pose=1,
    )
    text2 = result2.output_file.read_text()

    assert result1.output_file == result2.output_file  # same deterministic path
    assert "1.000" in text1
    assert "9.000" in text2 and "9.000" not in text1  # real replacement, not append/no-op
