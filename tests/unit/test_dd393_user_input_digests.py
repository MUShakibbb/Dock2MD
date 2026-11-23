"""
F-V2: the MD record hashed the derived receptor only, so for the complex and the
reference ligand the user supplied, "the same input" was a path coincidence. The
manifest's `input_provenance` now carries `user_inputs`, a SHA-256 for each input
file the run was given, and PROVENANCE.md lists them. Additive: nothing in the
generated files, the command lines or the config fingerprint changes.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import replace

import dock2md.md_run_orchestrator as orch
from dock2md.publication_provenance import write_provenance_markdown
from dock2md.run_manifest import MDStageDetail, RunManifest
from tests.unit.test_md_run_orchestrator_dispatch import _Recorder, _make_config, _patch_engines


def _sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_each_input_file_is_hashed_by_content(tmp_path):
    complex_file = tmp_path / "complex.pdb"
    complex_file.write_text("ATOM      1  N   ALA A   1       0.000   0.000   0.000\n")
    reference = tmp_path / "reference_ligand.sdf"
    reference.write_text("ligand\n")
    config = replace(_make_config(tmp_path, mode="apo"), docked_complex_path=complex_file,
                     reference_ligand_path=reference)
    digests = orch._user_input_digests(config)
    assert digests["complex"] == {"path": str(complex_file), "sha256": _sha(complex_file)}
    assert digests["reference_ligand"] == {"path": str(reference), "sha256": _sha(reference)}


def test_an_absent_or_unreadable_input_is_left_out_not_invented(tmp_path):
    config = replace(_make_config(tmp_path, mode="apo"), docked_complex_path=tmp_path / "not_there.pdb")
    assert "complex" not in orch._user_input_digests(config)


def test_a_changed_file_gives_a_different_digest(tmp_path):
    reference = tmp_path / "reference_ligand.sdf"
    reference.write_text("ligand v1\n")
    config = replace(_make_config(tmp_path, mode="apo"), reference_ligand_path=reference)
    before = orch._user_input_digests(config)["reference_ligand"]["sha256"]
    reference.write_text("ligand v2\n")
    assert orch._user_input_digests(config)["reference_ligand"]["sha256"] != before


def test_the_digests_reach_the_manifest_of_a_run(monkeypatch, tmp_path):
    reference = tmp_path / "reference_ligand.sdf"
    reference.write_text("ligand\n")
    config = replace(_make_config(tmp_path, mode="apo"), reference_ligand_path=reference)
    _patch_engines(monkeypatch, _Recorder())
    orch.run_md_workflow(config)
    manifest = json.loads((config.workspace / "run_manifest.json").read_text())
    recorded = manifest["md_stage"]["input_provenance"]["user_inputs"]["reference_ligand"]
    assert recorded == {"path": str(reference), "sha256": _sha(reference)}


def test_provenance_markdown_lists_the_input_files(tmp_path):
    manifest = RunManifest()
    manifest.dock2md_version = "0.3.0"
    manifest.md_stage = MDStageDetail(
        force_field_family="GAFF2",
        input_provenance={
            "receptor_source_path": "prep/derived_receptor.pdb", "receptor_source_sha256": "a" * 64,
            "user_inputs": {"reference_ligand": {"path": "ref.sdf", "sha256": "b" * 64}},
        },
    )
    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, manifest, run_manifest_path=tmp_path / "run_manifest.json", citation_path=tmp_path / "CITATION.txt")
    text = path.read_text(encoding="utf-8")
    assert "Input file (reference ligand): `ref.sdf`, SHA-256 `" + "b" * 64 + "`" in text
