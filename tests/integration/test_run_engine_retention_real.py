"""
test_run_engine_retention_real.py

Real, end-to-end validation of DD-058F2's candidate_index-sharded
`--keep-*` retention layout against the real `~/E7/vina` binary and
the real, committed CID 3152 receptor fixture -- skipped when the
binary is unavailable, same convention as the other real-Vina
integration test files. Named with the `_real` suffix (DD-058H,
matching `test_gnina_runner_real.py`'s precedent) after this file's
basename was found to collide with `tests/unit/test_run_engine_
retention.py` -- pytest's rootless import mode can't disambiguate two
identically-named modules across directories when both are collected
in one process (`python -m pytest tests/`, exactly what CI runs).

The central claim this file exists to prove empirically: two
candidates sharing the same identifier (DD-045 explicitly permits
this) no longer silently overwrite each other's retained files --
the bug DD-058F2's own audit found, which predates the rest of the
DD-058 series entirely.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

import dock2md.run_engine as run_engine_module
import dock2md.run_engine.coordinator as coordinator_module
from dock2md.ligand_preparer import LigandCandidate
from dock2md.run_engine import RunEngine
from dock2md.utils import RunConfig

# DD-086: real docking-execution (vina/smina/gnina/autodock4)
# tests -- real wall time, excluded from the fast, every-push CI job.
pytestmark = pytest.mark.slow

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"


def _require_vina(real_vina_bin):
    if real_vina_bin is None:
        pytest.skip("real vina binary not available")
    return real_vina_bin


def test_real_duplicate_identifiers_no_longer_overwrite_retained_output(
    tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor,
):
    """
    The real bug this checkpoint fixes: two DIFFERENT candidates
    sharing the same identifier (DD-045-permitted duplicate-ID-same-
    chemistry) must both retain their own complex/raw-docking-output/
    prepared-input files -- not have the second silently overwrite the
    first, which is what happened before candidate_index-based
    sharding.
    """

    vina_bin = _require_vina(real_vina_bin)
    complexes_dir = tmp_path / "complexes"
    raw_dir = tmp_path / "raw"
    prepared_dir = tmp_path / "prepared"

    config = RunConfig(
        receptor=cid3152_receptor,
        ligands="unused",
        csv_output=tmp_path / "dup.csv",
        score_threshold=0.0,
        box_center=cid3152_docking_box.center,
        box_size=cid3152_docking_box.size,
        engine="vina",
        n_conformers=5,
        runner_kwargs={"vina_bin": str(vina_bin), "exhaustiveness": 4, "seed": 42},
        overwrite=True,
        keep_complexes=complexes_dir,
        keep_raw_docking_output=raw_dir,
        keep_prepared_inputs=prepared_dir,
    )

    def _duplicate_candidates(*args, **kwargs):
        # Same identifier, same chemistry, twice -- exactly the
        # DD-045-permitted case that used to collide.
        return [
            LigandCandidate(
                identifier="DUPLICATE", id_source="synthetic_row_index",
                original_format="smiles", smiles="CCO",
            ),
            LigandCandidate(
                identifier="DUPLICATE", id_source="synthetic_row_index",
                original_format="smiles", smiles="CCO",
            ),
        ]

    original = run_engine_module.discover_ligand_candidates
    run_engine_module.discover_ligand_candidates = _duplicate_candidates
    try:
        RunEngine(config).run()
    finally:
        run_engine_module.discover_ligand_candidates = original

    # DD-297: retained outputs are one folder per kind of file, every compound's files side by side, and every
    # compound whose identifier is shared (or differs only in case) carries `__<candidate_index>` on each of its
    # files. The two duplicates are therefore told apart by that suffix, and the identifier keeps its case. This
    # replaced DD-058F2's per-compound `<candidate_index>_<id>/` directories, which this test used to count.
    complex_matches = sorted(p.name for p in complexes_dir.glob("DUPLICATE__*_pose*_complex.pdb"))
    assert len(complex_matches) == 2, "both duplicate compounds must retain their own complex"

    raw_matches = sorted(p.name for p in raw_dir.glob("DUPLICATE__*_out.*"))
    assert len(raw_matches) == 2, "both duplicate compounds must retain their own raw docking output"

    prepared_matches = sorted(p.name for p in prepared_dir.glob("DUPLICATE__*.pdbqt"))
    assert len(prepared_matches) == 2, "both duplicate compounds must retain their own prepared input"

    # candidate_index 0 and 1 both appear, once each, in every kind of retained file.
    for names in (complex_matches, raw_matches, prepared_matches):
        assert [re.match(r"DUPLICATE__(\d+)[._]", name).group(1) for name in names] == ["0", "1"]


def test_real_resume_appends_into_sharded_layout_without_touching_prior_shards(
    tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor,
):
    """
    DD-058F2 pre-implementation check the project owner asked to
    verify: a resumed run's newly-processed compounds land in their
    own (possibly new) shard directories without rewriting, moving, or
    copying anything from a prior invocation's already-written shard
    directories.
    """

    vina_bin = _require_vina(real_vina_bin)
    complexes_dir = tmp_path / "complexes"

    def _make_config(resume):
        return RunConfig(
            receptor=cid3152_receptor, ligands="unused", csv_output=tmp_path / "resume_shard.csv",
            score_threshold=0.0, box_center=cid3152_docking_box.center, box_size=cid3152_docking_box.size,
            engine="vina", n_conformers=5,
            runner_kwargs={"vina_bin": str(vina_bin), "exhaustiveness": 4, "seed": 42},
            overwrite=(resume == "never"), resume=resume, keep_complexes=complexes_dir,
            # DD-270: this test pins the sharded opt-in (the default is flat).
            retention_layout="sharded",
        )

    real_pipeline = coordinator_module._execute_candidate_pipeline
    call_count = {"n": 0}

    def _crash_after_one(**kwargs):
        call_count["n"] += 1
        if call_count["n"] == 2:
            raise RuntimeError("simulated crash mid-run (test-only)")
        return real_pipeline(**kwargs)

    candidates = [
        LigandCandidate(identifier="RCMPD0", id_source="synthetic_row_index", original_format="smiles", smiles="CCO"),
        LigandCandidate(identifier="RCMPD1", id_source="synthetic_row_index", original_format="smiles", smiles="CCO"),
    ]

    original = run_engine_module.discover_ligand_candidates
    run_engine_module.discover_ligand_candidates = lambda *a, **k: candidates
    coordinator_module._execute_candidate_pipeline = _crash_after_one
    try:
        with pytest.raises(RuntimeError, match="simulated crash"):
            RunEngine(_make_config(resume="never")).run()
    finally:
        run_engine_module.discover_ligand_candidates = original
        coordinator_module._execute_candidate_pipeline = real_pipeline

    # Exactly one compound is retained after the crash (candidate_index 0 only). DD-297: `sharded` buckets inside
    # each kind, `<kind>/NNNN/<file>`, and a compound's files are named after its identifier (no per-compound
    # directory any more). Content (not mtime -- shutil.copy2 preserves the SOURCE's mtime on copy, so a
    # redundant re-copy wouldn't necessarily change it) is the real signal: capture every file's exact bytes
    # before resume.
    def _names(files):
        return {p.name for p in files}

    def _assert_bucketed(files):
        for path in files:
            parts = path.relative_to(complexes_dir).parts  # relative, so pytest's own tmp_path name cannot match
            assert len(parts) == 2 and parts[0].isdigit(), f"{path} is not in a NNNN/ bucket"

    before_files = sorted(p for p in complexes_dir.glob("**/*") if p.is_file())
    before_content = {p: p.read_bytes() for p in before_files}
    _assert_bucketed(before_files)
    assert any(name.startswith("RCMPD0") for name in _names(before_files))
    assert not any(name.startswith("RCMPD1") for name in _names(before_files))

    run_engine_module.discover_ligand_candidates = lambda *a, **k: candidates
    try:
        RunEngine(_make_config(resume="always")).run()
    finally:
        run_engine_module.discover_ligand_candidates = original

    after_files = sorted(p for p in complexes_dir.glob("**/*") if p.is_file())
    # Every file that existed before the resume is still present, with
    # BYTE-IDENTICAL content -- resume never rewrites/moves/re-copies a
    # prior invocation's shard content, it only ever adds new files for
    # newly-processed compounds.
    for path, content in before_content.items():
        assert path in after_files
        assert path.read_bytes() == content
    # The new compound's own files were added, bucketed like the first.
    _assert_bucketed(after_files)
    assert any(name.startswith("RCMPD1") for name in _names(after_files))
