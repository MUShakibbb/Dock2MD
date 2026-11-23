"""
test_run_engine_retention.py

Unit coverage for DD-058F2 (as reshaped by DD-297: one folder per kind
of file, every compound's files side by side): the `--keep-*`
retention layout and the extended output-collision/existing-output
preflight now covering `--keep-*` roots. `sanitize_identifier_for_
filesystem` itself is tested in test_writer.py, DD-058H, where it now
lives (shared with `ComplexWriter`'s own filename construction, not
duplicated here). See tests/integration/test_run_engine_retention_real.py
for the real, end-to-end proof (real Vina) that duplicate identifiers
no longer silently overwrite each other's retained files -- renamed
from test_run_engine_retention.py by DD-058H after this basename
collision broke `pytest tests/`'s single-process collection (never
caught locally since this project runs `tests/unit/` and `tests/
integration/` as separate invocations).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.exceptions import WriterError
from dock2md.run_engine import (
    _detect_retention_layout, _kind_dir, _preserve, _resolve_retention_layout,
)


@pytest.fixture(autouse=True)
def _skip_box_receptor_overlap_check(monkeypatch):
    """F-20 / DD-256: these tests use a placeholder receptor path that is
    never read (receptor preparation is faked); the box/receptor overlap
    refusal is covered by tests/unit/test_box_receptor_overlap.py."""
    monkeypatch.setattr(
        "dock2md.run_engine.coordinator.require_box_encloses_receptor",
        lambda *a, **k: 0,
    )


# ---------- _preserve's failure contract ----------


def test_preserve_failure_is_logged_not_raised(tmp_path, monkeypatch):
    # The handler's whole contract is "log and continue": a disk-full or
    # permission error during --keep-* preservation must never take the
    # run down. Before the fix this very handler raised NameError (it
    # referenced a `logger` the module never defined), converting the
    # designed tolerance into a whole-run crash from INSIDE the except
    # block. The failure path had zero coverage, which is why it
    # survived -- this test exercises it directly.
    source = tmp_path / "source"
    source.mkdir()
    (source / "pose.pdbqt").write_text("x")

    # Destination is a FILE, so destination_dir.mkdir(...) raises.
    blocker = tmp_path / "blocker"
    blocker.write_text("not a directory")

    import logging

    emitted: list[logging.Record] = []

    class _Capture(logging.Handler):
        def emit(self, record: logging.LogRecord) -> None:
            emitted.append(record)

    capture = _Capture()
    logger = logging.getLogger("dock2md.run_engine.retention")
    logger.addHandler(capture)
    logger.setLevel(logging.ERROR)

    try:
        _preserve(source, blocker)  # must not raise
    finally:
        logger.removeHandler(capture)

    assert emitted, "the preserve failure must be logged, not swallowed silently"
    assert any("Failed to preserve" in rec.getMessage() for rec in emitted)


# ---------- _kind_dir (DD-297) ----------
#
# DD-297 removed the per-compound directory: a kind folder holds every
# compound's files, so `_kind_dir` is the folder itself (flat) or the
# `NNNN/` bucket inside it (sharded). Uniqueness is now the FILE NAME's job
# (run_engine.file_stems, tested in test_dd297_file_stems.py), not the path's.


def test_kind_dir_flat_is_the_kind_folder_itself():
    assert _kind_dir(Path("/root"), 0) == Path("/root")
    assert _kind_dir(Path("/root"), 1234) == Path("/root")


def test_kind_dir_has_no_per_compound_component():
    # Every compound lands in the same folder -- the whole point of DD-297.
    assert {_kind_dir(Path("/root"), i) for i in range(50)} == {Path("/root")}


def test_kind_dir_rejects_unknown_layout():
    with pytest.raises(ValueError):
        _kind_dir(Path("/root"), 0, layout="hashed")


def test_kind_dir_sharded_buckets_by_1000_inside_the_kind_folder():
    assert _kind_dir(Path("/root"), 0, layout="sharded") == Path("/root/0000")
    assert _kind_dir(Path("/root"), 999, layout="sharded") == Path("/root/0000")
    assert _kind_dir(Path("/root"), 1000, layout="sharded") == Path("/root/0001")


def test_kind_dir_root_is_preserved():
    assert _kind_dir(Path("/keep/complexes"), 5) == Path("/keep/complexes")


# ---------- Preflight: --keep-* roots now participate in collision/existing checks ----------


def test_keep_roles_collide_when_pointed_at_same_directory(tmp_path):
    from dock2md.output_preflight import check_output_collisions

    with pytest.raises(WriterError, match="collision"):
        check_output_collisions({
            "keep_complexes": tmp_path / "shared",
            "keep_prepared_inputs": tmp_path / "shared",
        })


def test_keep_role_refuses_when_directory_already_exists(tmp_path):
    from dock2md.output_preflight import check_existing_outputs

    keep_dir = tmp_path / "complexes"
    keep_dir.mkdir()

    with pytest.raises(WriterError, match="already exist"):
        check_existing_outputs({"keep_complexes": keep_dir})


def test_keep_role_does_not_collide_with_unrelated_output_path(tmp_path):
    from dock2md.output_preflight import check_output_collisions

    check_output_collisions({
        "interactions": tmp_path / "out.csv",
        "keep_complexes": tmp_path / "complexes",
    })  # must not raise


# ---------- Manifest output_paths (DD-058F2 gap found by its own audit) ----------


def _patch_receptor_prep(monkeypatch):
    from dock2md.docking_runner import PreparedReceptor
    from dock2md.vina_runner import VinaRunner

    def fake_prepare_receptor(self, receptor_path, workspace, box, flexible_residues=()):
        return PreparedReceptor(path=workspace / "receptor.pdbqt")

    monkeypatch.setattr(VinaRunner, "prepare_receptor", fake_prepare_receptor)


def test_manifest_records_keep_prepared_inputs_and_keep_raw_docking_output(monkeypatch, tmp_path):
    """
    output_paths is populated straight from RunConfig's own resolved
    values, independent of whether any compound actually reached the
    retention step -- an empty candidate list (receptor prep still
    runs for an empty library, per RunEngine's own documented "ligand
    library was already empty" case, so it's mocked here) is enough to
    prove the manifest field wiring itself.
    """

    import json

    import dock2md.run_engine as run_engine_module
    from dock2md.run_engine import RunEngine
    from dock2md.utils import RunConfig

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: [])
    _patch_receptor_prep(monkeypatch)

    config = RunConfig(
        receptor=tmp_path / "receptor.pdb", ligands="unused.sdf",
        csv_output=tmp_path / "out.csv", score_threshold=-7.0,
        box_center=(0.0, 0.0, 0.0), engine="vina", overwrite=True,
        # DD-135: the manifest location is RunConfig's, not the workflow's.
        run_manifest=tmp_path / "manifest.json",
        keep_prepared_inputs=tmp_path / "prepared", keep_raw_docking_output=tmp_path / "raw",
    )

    class _FakeWorkflow:
        ranking_spec = None
        eligibility_expression = None
        eligibility_expression_text = None
        key_contacts = None
        key_contacts_text = None
        essential_residues = None
        essential_residues_text = None
        binding_site = None
        binding_site_text = None
        reference_fingerprint = None
        reference_fingerprint_source = None
        final_ranking_csv = None
        run_manifest_path = tmp_path / "manifest.json"  # DD-135: config owns this now
        effective_configuration = {}

    RunEngine(config, workflow=_FakeWorkflow()).run()

    manifest = json.loads((tmp_path / "manifest.json").read_text())
    output_paths = manifest["run_stage"]["output_paths"]
    assert output_paths["keep_prepared_inputs"] == str(tmp_path / "prepared")
    assert output_paths["keep_raw_docking_output"] == str(tmp_path / "raw")


def test_manifest_omits_keep_prepared_inputs_and_keep_raw_docking_output_when_unset(monkeypatch, tmp_path):
    import json

    from dock2md.run_engine import RunEngine
    from dock2md.utils import RunConfig

    import dock2md.run_engine as run_engine_module

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: [])
    _patch_receptor_prep(monkeypatch)

    config = RunConfig(
        receptor=tmp_path / "receptor.pdb", ligands="unused.sdf",
        csv_output=tmp_path / "out.csv", score_threshold=-7.0,
        box_center=(0.0, 0.0, 0.0), engine="vina", overwrite=True,
        # DD-135: the manifest location is RunConfig's, not the workflow's.
        run_manifest=tmp_path / "manifest.json",
    )

    class _FakeWorkflow:
        ranking_spec = None
        eligibility_expression = None
        eligibility_expression_text = None
        key_contacts = None
        key_contacts_text = None
        essential_residues = None
        essential_residues_text = None
        binding_site = None
        binding_site_text = None
        reference_fingerprint = None
        reference_fingerprint_source = None
        final_ranking_csv = None
        run_manifest_path = tmp_path / "manifest.json"  # DD-135: config owns this now
        effective_configuration = {}

    RunEngine(config, workflow=_FakeWorkflow()).run()

    manifest = json.loads((tmp_path / "manifest.json").read_text())
    output_paths = manifest["run_stage"]["output_paths"]
    assert "keep_prepared_inputs" not in output_paths
    assert "keep_raw_docking_output" not in output_paths


# ---------------- DD-270/DD-297: layout detection and resume ----------------

def _tree(root: Path, rels):
    for rel in rels:
        f = root / rel
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text("x")


@pytest.mark.parametrize("rels, expected", [
    ([], None),
    (["jz4_out.pdbqt"], "flat"),
    (["0000/jz4_out.pdbqt"], "sharded"),
    (["0000/jz4_out.pdbqt", "abc_out.pdbqt"], "mixed"),
    (["notes.txt", "user_dir/x.txt"], None),
    # a pre-DD-297 per-compound directory is not a layout this code writes
    (["0_jz4/jz4_out.pdbqt"], None),
])
def test_detect_retention_layout(tmp_path, rels, expected):
    _tree(tmp_path, rels)
    assert _detect_retention_layout(tmp_path) == expected


def test_detect_retention_layout_missing_root(tmp_path):
    assert _detect_retention_layout(tmp_path / "nope") is None


def test_detect_retention_layout_reads_each_kinds_own_file_names(tmp_path):
    _tree(tmp_path, ["a_pose1_complex.pdb"])
    assert _detect_retention_layout(tmp_path, "keep_complexes") == "flat"
    assert _detect_retention_layout(tmp_path, "keep_raw_docking_output") is None


def test_fresh_run_uses_the_configured_layout(tmp_path):
    _tree(tmp_path / "raw", ["0000/a_out.pdbqt"])
    roots = {"keep_raw_docking_output": tmp_path / "raw"}
    assert _resolve_retention_layout("flat", roots, is_resuming=False) == "flat"


def test_resume_adopts_the_layout_already_on_disk(tmp_path):
    """A sharded run resumed with a flat configuration continues sharded -- never a mixed folder."""
    _tree(tmp_path / "raw", ["0000/a_out.pdbqt"])
    roots = {"keep_raw_docking_output": tmp_path / "raw", "keep_complexes": None}
    assert _resolve_retention_layout("flat", roots, is_resuming=True) == "sharded"


def test_resume_refuses_a_mixed_root(tmp_path):
    _tree(tmp_path / "raw", ["0000/a_out.pdbqt", "b_out.pdbqt"])
    with pytest.raises(WriterError):
        _resolve_retention_layout("flat", {"keep_raw_docking_output": tmp_path / "raw"}, is_resuming=True)


def test_resume_refuses_roots_that_disagree(tmp_path):
    _tree(tmp_path / "raw", ["0000/a_out.pdbqt"])
    _tree(tmp_path / "prep", ["a.pdbqt"])
    roots = {"keep_raw_docking_output": tmp_path / "raw", "keep_prepared_inputs": tmp_path / "prep"}
    with pytest.raises(WriterError):
        _resolve_retention_layout("flat", roots, is_resuming=True)


def test_overwrite_clears_flat_files_and_shards_user_files_refuse(tmp_path):
    """DD-255 + DD-297: ownership is the file NAME; a foreign entry refuses and nothing is deleted."""
    from dock2md.run_engine.retention import _clear_owned_retention_trees

    root = tmp_path / "poses"
    _tree(root, ["old_out.pdbqt", "0000/older_out.pdbqt"])
    removed = _clear_owned_retention_trees({"keep_raw_docking_output": root})
    assert removed == {"keep_raw_docking_output": 2}
    assert list(root.iterdir()) == []


def test_overwrite_refuses_when_the_folder_holds_something_it_did_not_write(tmp_path):
    from dock2md.run_engine.retention import _clear_owned_retention_trees

    root = tmp_path / "poses"
    _tree(root, ["old_out.pdbqt", "notes.txt"])
    with pytest.raises(WriterError, match="cannot tell whose"):
        _clear_owned_retention_trees({"keep_raw_docking_output": root})
    assert (root / "old_out.pdbqt").exists() and (root / "notes.txt").exists()


def test_overwrite_refuses_a_pre_dd297_per_compound_directory(tmp_path):
    from dock2md.run_engine.retention import _clear_owned_retention_trees

    root = tmp_path / "poses"
    _tree(root, ["0_old/old_out.pdbqt"])
    with pytest.raises(WriterError, match="before DD-297"):
        _clear_owned_retention_trees({"keep_raw_docking_output": root})
    assert (root / "0_old").is_dir()


def test_overwrite_refusal_is_checked_for_every_folder_before_any_is_deleted(tmp_path):
    from dock2md.run_engine.retention import _clear_owned_retention_trees

    good, bad = tmp_path / "poses", tmp_path / "complexes"
    _tree(good, ["a_out.pdbqt"])
    _tree(bad, ["a_pose1_complex.pdb", "readme.md"])
    with pytest.raises(WriterError):
        _clear_owned_retention_trees({"keep_raw_docking_output": good, "keep_complexes": bad})
    assert (good / "a_out.pdbqt").exists()


def test_each_kind_owns_only_its_own_file_names(tmp_path):
    """A pose is not a complex: `--overwrite` on complexes must refuse a stray pose file."""
    from dock2md.run_engine.retention import _clear_owned_retention_trees

    root = tmp_path / "complexes"
    _tree(root, ["a_pose1_complex.pdb", "a_out.pdbqt"])
    with pytest.raises(WriterError):
        _clear_owned_retention_trees({"keep_complexes": root})


def test_retention_roots_must_not_overlap_or_equal_the_results_folder(tmp_path):
    from dock2md.run_engine.retention import _check_retention_roots_apart

    run = tmp_path / "out"
    _check_retention_roots_apart(
        {"keep_complexes": run / "complexes", "keep_raw_docking_output": run / "poses"}, run,
    )  # separate folders: fine
    with pytest.raises(WriterError, match="overlap"):
        _check_retention_roots_apart(
            {"keep_complexes": run / "x", "keep_raw_docking_output": run / "x" / "poses"}, run,
        )
    with pytest.raises(WriterError, match="run's own output folder"):
        _check_retention_roots_apart({"keep_complexes": run}, run)
