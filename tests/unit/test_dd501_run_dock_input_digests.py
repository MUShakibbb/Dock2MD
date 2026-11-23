"""DD-501: raw user input SHA-256 digests in `run` and `dock` run_manifest.json and PROVENANCE.md."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

from dock2md.publication_provenance import write_provenance_markdown
from dock2md.run_manifest import (
    FunnelCounts,
    RunManifest,
    RunStageDetail,
    capture_run_provenance,
    capture_run_user_input_digests,
)


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def test_capture_run_user_input_digests_files_and_optional_companions(tmp_path):
    rec = tmp_path / "receptor.pdb"
    rec.write_bytes(b"ATOM      1  CA  ALA A   1       0.000   0.000   0.000\nEND\n")
    ligs = tmp_path / "library.smi"
    ligs.write_bytes(b"CCO\tethanol\n")
    ref = tmp_path / "ref.sdf"
    ref.write_bytes(b"REF_SDF_CONTENT\n")
    box = tmp_path / "box.sdf"
    box.write_bytes(b"BOX_SDF_CONTENT\n")

    cfg = SimpleNamespace(
        receptor=rec,
        ligands=ligs,
        ligand_reference=ref,
        autobox_ligand=box,
    )
    digests = capture_run_user_input_digests(cfg)
    assert set(digests) == {"receptor", "ligands", "ligand_reference", "autobox_ligand"}
    assert digests["receptor"] == {"path": str(rec), "sha256": _sha256_bytes(rec.read_bytes())}
    assert digests["ligands"] == {"path": str(ligs), "sha256": _sha256_bytes(ligs.read_bytes())}
    assert digests["ligand_reference"] == {"path": str(ref), "sha256": _sha256_bytes(ref.read_bytes())}
    assert digests["autobox_ligand"] == {"path": str(box), "sha256": _sha256_bytes(box.read_bytes())}


def test_capture_run_user_input_digests_directory_is_deterministic_and_sensitive(tmp_path):
    rec = tmp_path / "rec.pdb"
    rec.write_bytes(b"REC")
    ldir = tmp_path / "ligands_dir"
    ldir.mkdir()
    (ldir / "b.sdf").write_bytes(b"B_MOL")
    (ldir / "a.sdf").write_bytes(b"A_MOL")

    cfg = SimpleNamespace(receptor=rec, ligands=ldir, ligand_reference=None, autobox_ligand=None)
    d1 = capture_run_user_input_digests(cfg)
    assert d1["ligands"]["kind"] == "directory"
    assert d1["ligands"]["file_count"] == 2
    assert len(d1["ligands"]["sha256"]) == 64

    # Editing a file inside the ligand directory changes the directory digest
    (ldir / "b.sdf").write_bytes(b"B_MOL_EDITED")
    d2 = capture_run_user_input_digests(cfg)
    assert d2["ligands"]["sha256"] != d1["ligands"]["sha256"]


def test_capture_run_user_input_digests_inline_smiles_and_missing_paths(tmp_path):
    rec = tmp_path / "rec.pdb"
    rec.write_bytes(b"REC")

    # Inline SMILES string gets hashed with `inline_smiles` key
    cfg_smi = SimpleNamespace(receptor=rec, ligands="CCO", ligand_reference=None, autobox_ligand=None)
    d_smi = capture_run_user_input_digests(cfg_smi)
    assert d_smi["ligands"] == {
        "inline_smiles": "CCO",
        "sha256": _sha256_bytes(b"CCO"),
    }

    # Missing file paths (Path or string with ligand file suffix) degrade cleanly instead of mislabeling
    cfg_missing = SimpleNamespace(
        receptor=tmp_path / "nope.pdb",
        ligands="missing.sdf",
        ligand_reference=tmp_path / "nope_ref.sdf",
        autobox_ligand=None,
    )
    assert capture_run_user_input_digests(cfg_missing) == {}


def test_run_and_dock_manifests_and_provenance_markdown_emit_input_sha256(tmp_path):
    rec = tmp_path / "rec.pdb"
    rec.write_bytes(b"RECEPTOR_DATA")
    ligs = tmp_path / "ligs.smi"
    ligs.write_bytes(b"CCO eth\n")
    cfg = SimpleNamespace(receptor=rec, ligands=ligs, ligand_reference=None, autobox_ligand=None)
    user_inputs = capture_run_user_input_digests(cfg)

    for cmd, dock_only in (("run", None), ("dock", True)):
        stage = RunStageDetail(
            engine="vina",
            engine_version="AutoDock Vina v1.2.5",
            effective_configuration={"engine": "vina", "interactions_enabled": not bool(dock_only)},
            dock_only=dock_only,
            input_provenance={"user_inputs": user_inputs},
        )
        manifest = RunManifest(
            command=cmd,
            dock2md_version="0.5.0",
            funnel=FunnelCounts(discovered_compound_count=1, selected_compound_count=1),
            run_stage=stage,
            provenance=capture_run_provenance(),
        )
        mpath = tmp_path / f"{cmd}_manifest.json"
        manifest.write(mpath)
        payload = json.loads(mpath.read_text(encoding="utf-8"))
        saved_inputs = payload["run_stage"]["input_provenance"]["user_inputs"]
        assert saved_inputs["receptor"]["sha256"] == _sha256_bytes(b"RECEPTOR_DATA")
        assert saved_inputs["ligands"]["sha256"] == _sha256_bytes(b"CCO eth\n")

        ppath = tmp_path / f"{cmd}_PROVENANCE.md"
        write_provenance_markdown(
            ppath,
            manifest,
            receptor=rec,
            ligands=str(ligs),
            citation_path=tmp_path / f"{cmd}_CITATION.txt",
            run_manifest_path=mpath,
        )
        md = ppath.read_text(encoding="utf-8")
        assert _sha256_bytes(b"RECEPTOR_DATA") in md
        assert _sha256_bytes(b"CCO eth\n") in md
        assert "Input file (receptor)" in md
        assert "Input file (ligands)" in md


def test_provenance_markdown_renders_inline_smiles_and_directory_digests(tmp_path):
    rec = tmp_path / "rec.pdb"
    rec.write_bytes(b"REC")
    ldir = tmp_path / "ldir"
    ldir.mkdir()
    (ldir / "a.sdf").write_bytes(b"MOL_A")
    cfg_dir = SimpleNamespace(receptor=rec, ligands=ldir, ligand_reference=None, autobox_ligand=None)
    ui_dir = capture_run_user_input_digests(cfg_dir)

    m_dir = RunManifest(
        command="run",
        dock2md_version="0.5.0",
        funnel=FunnelCounts(),
        run_stage=RunStageDetail(
            engine="vina",
            effective_configuration={"engine": "vina"},
            input_provenance={"user_inputs": ui_dir},
        ),
    )
    p_dir = tmp_path / "dir_PROVENANCE.md"
    write_provenance_markdown(
        p_dir, m_dir, receptor=rec, ligands=str(ldir),
        citation_path=tmp_path / "CIT.txt", run_manifest_path=tmp_path / "m.json",
    )
    assert f"Input directory (ligands, 1 files): `{ldir}`, SHA-256 `{ui_dir['ligands']['sha256']}`" in p_dir.read_text()

    cfg_smi = SimpleNamespace(receptor=rec, ligands="CCO", ligand_reference=None, autobox_ligand=None)
    ui_smi = capture_run_user_input_digests(cfg_smi)
    m_smi = RunManifest(
        command="run",
        dock2md_version="0.5.0",
        funnel=FunnelCounts(),
        run_stage=RunStageDetail(
            engine="vina",
            effective_configuration={"engine": "vina"},
            input_provenance={"user_inputs": ui_smi},
        ),
    )
    p_smi = tmp_path / "smi_PROVENANCE.md"
    write_provenance_markdown(
        p_smi, m_smi, receptor=rec, ligands="CCO",
        citation_path=tmp_path / "CIT.txt", run_manifest_path=tmp_path / "m.json",
    )
    assert f"Input (ligands, inline SMILES): `CCO`, SHA-256 `{ui_smi['ligands']['sha256']}`" in p_smi.read_text()


def test_run_stage_without_input_provenance_omits_key(tmp_path):
    manifest = RunManifest(
        command="run",
        dock2md_version="0.5.0",
        funnel=FunnelCounts(),
        run_stage=RunStageDetail(engine="vina"),
    )
    mpath = tmp_path / "legacy_manifest.json"
    manifest.write(mpath)
    payload = json.loads(mpath.read_text(encoding="utf-8"))
    assert "input_provenance" not in payload["run_stage"]


def test_capture_run_user_input_digests_handles_long_inline_smiles_without_oserror(tmp_path):
    from dock2md.ligand_preparer import discover_ligand_candidates

    rec = tmp_path / "rec.pdb"
    rec.write_bytes(b"REC")
    long_smiles = "C" * 300
    candidates = discover_ligand_candidates(long_smiles)
    assert len(candidates) == 1 and candidates[0].smiles == long_smiles
    cfg = SimpleNamespace(receptor=rec, ligands=long_smiles, ligand_reference=None, autobox_ligand=None)
    digests = capture_run_user_input_digests(cfg)
    assert digests["ligands"] == {
        "inline_smiles": long_smiles,
        "sha256": _sha256_bytes(long_smiles.encode("utf-8")),
    }


def test_directory_digest_matches_load_ligand_directory_scope(tmp_path):
    rec = tmp_path / "rec.pdb"
    rec.write_bytes(b"REC")
    ldir = tmp_path / "ligs"
    ldir.mkdir()
    (ldir / "a.sdf").write_bytes(b"MOL_A")
    (ldir / "b.smi").write_bytes(b"CCO eth\n")
    (ldir / "docked.pdbqt").write_bytes(b"REMARK PDBQT\n")
    (ldir / "notes.txt").write_bytes(b"ignore me")
    (ldir / ".DS_Store").write_bytes(b"junk")
    (ldir / "interactions.csv").write_bytes(b"output file written in same dir")
    sub = ldir / "nested"
    sub.mkdir()
    (sub / "ignored.sdf").write_bytes(b"NESTED_IGNORED")

    cfg_run = SimpleNamespace(
        receptor=rec, ligands=ldir, ligand_reference=None, autobox_ligand=None, dock_only=False,
    )
    d_run = capture_run_user_input_digests(cfg_run)
    assert d_run["ligands"]["file_count"] == 2

    # Mutating non-ligand files or nested directories leaves the directory digest unchanged
    (ldir / "notes.txt").write_bytes(b"edited notes")
    (sub / "ignored.sdf").write_bytes(b"EDITED_NESTED")
    assert capture_run_user_input_digests(cfg_run)["ligands"]["sha256"] == d_run["ligands"]["sha256"]

    # dock_only=True includes top-level .pdbqt files (matching load_ligand_directory allow_bare_pdbqt_passthrough)
    cfg_dock = SimpleNamespace(
        receptor=rec, ligands=ldir, ligand_reference=None, autobox_ligand=None, dock_only=True,
    )
    d_dock = capture_run_user_input_digests(cfg_dock)
    assert d_dock["ligands"]["file_count"] == 3
    assert d_dock["ligands"]["sha256"] != d_run["ligands"]["sha256"]


def test_run_engine_end_to_end_writes_input_provenance_to_manifest_and_markdown(monkeypatch, tmp_path):
    from dock2md.run_engine import RunEngine
    from dock2md.vina_runner import VinaRunner
    from tests.unit.test_run_engine_resume_orchestration import (
        _base_config, _fake_dock_only_pipeline,
    )

    monkeypatch.setattr(
        "dock2md.run_engine.coordinator.require_box_encloses_receptor", lambda *a, **k: 0,
    )
    monkeypatch.setattr(VinaRunner, "get_version_info", lambda self: "vina-test")
    _fake_dock_only_pipeline(monkeypatch, tmp_path, {"AAA": -8.5})

    rec = tmp_path / "real_receptor.pdb"
    rec.write_bytes(b"ATOM      1  CA  ALA A   1       0.000   0.000   0.000\nEND\n")
    ligs = tmp_path / "real_ligands.smi"
    ligs.write_bytes(b"CCO AAA\n")

    config = _base_config(
        tmp_path,
        receptor=rec,
        ligands=str(ligs),
        dock_only=True,
        keep_raw_docking_output=tmp_path / "poses",
        score_threshold=0.0,
        run_manifest=tmp_path / "run_manifest.json",
    )
    RunEngine(config).run()

    manifest = json.loads((tmp_path / "run_manifest.json").read_text(encoding="utf-8"))
    user_inputs = manifest["run_stage"]["input_provenance"]["user_inputs"]
    expected_rec_sha = _sha256_bytes(rec.read_bytes())
    expected_lig_sha = _sha256_bytes(ligs.read_bytes())
    assert user_inputs["receptor"]["sha256"] == expected_rec_sha
    assert user_inputs["ligands"]["sha256"] == expected_lig_sha

    provenance_md = (tmp_path / "PROVENANCE.md").read_text(encoding="utf-8")
    assert expected_rec_sha in provenance_md
    assert expected_lig_sha in provenance_md
