"""
Unit tests for the standalone `dock2md filter` capability.

`filter` is the receptor-free form of the pre-docking triage stage
`run`/`dock` already perform: it reads the same `filtering.yaml`, runs
the same `apply_property_filter`/`apply_admet_filter`/
`apply_structural_alert_filter` functions in the same order, and reports
rejections with the same `failure_stage` vocabulary.

These tests exercise the REAL argparse parser, the REAL config parse and
the REAL filter functions over tiny in-memory libraries -- the only thing
monkeypatched is the ADMET-AI backend, which is an optional, heavyweight
model dependency. The descriptor and structural-alert paths run for
real, since RDKit is a hard dependency and their whole point is that the
answers match the pipeline's.
"""

from __future__ import annotations

import csv
from pathlib import Path

import pytest

from dock2md.cli import CLI
from dock2md.library_filter import LibraryFilterError

# Aspirin (180 Da), caffeine (194 Da), and a long-chain acid (~621 Da).
_ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
_CAFFEINE = "Cn1c(=O)c2c(ncn2C)n(C)c1=O"
_BIG = "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC(=O)O"


def _write_library(tmp_path: Path) -> Path:
    path = tmp_path / "lib.smi"
    path.write_text(
        f"{_ASPIRIN}\taspirin\n{_CAFFEINE}\tcaffeine\n{_BIG}\tbig\n"
    )
    return path


def _write_filter_config(tmp_path: Path, body: str) -> Path:
    path = tmp_path / "filtering.yaml"
    path.write_text("meta:\n  version: 1\n" + body)
    return path


def _run_filter(argv: list[str]) -> int:
    parser_cli = CLI()
    args = parser_cli.parser.parse_args(["filter"] + argv)
    return parser_cli._run_filter(args)


def _read_summary(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


# ---------- registration ----------


def test_filter_is_a_registered_subcommand(tmp_path):
    args = CLI().parser.parse_args([
        "filter", "--ligands", "CCO", "--filter-config", "f.yaml", "-o", "out.smi",
    ])
    assert args.command == "filter"


# ---------- the descriptor path, end to end ----------


def test_descriptor_filter_writes_survivors_and_reports_every_compound(tmp_path):
    library = _write_library(tmp_path)
    config = _write_filter_config(tmp_path, (
        "physicochemical:\n"
        "  enabled: true\n"
        "  molecular_weight:\n"
        "    max: 300\n"
    ))
    out = tmp_path / "survivors.smi"
    summary = tmp_path / "report.csv"

    assert _run_filter([
        "--ligands", str(library), "--filter-config", str(config),
        "-o", str(out), "--summary", str(summary),
    ]) == 0

    identifiers = [line.split("\t")[1] for line in out.read_text().splitlines()]
    assert identifiers == ["aspirin", "caffeine"]

    rows = _read_summary(summary)
    # Never a silent drop: one row per DISCOVERED compound, not per survivor.
    assert [row["identifier"] for row in rows] == ["aspirin", "caffeine", "big"]
    assert [row["status"] for row in rows] == ["passed", "passed", "filtered"]
    rejected = rows[2]
    assert rejected["failure_stage"] == "property_filter"
    assert "molecular_weight" in rejected["message"]
    assert "300" in rejected["message"]
    assert rejected["candidate_index"] == "2"


def test_csv_output_carries_identifier_and_smiles(tmp_path):
    library = _write_library(tmp_path)
    config = _write_filter_config(tmp_path, (
        "physicochemical:\n  enabled: true\n  molecular_weight:\n    max: 190\n"
    ))
    out = tmp_path / "survivors.csv"
    assert _run_filter([
        "--ligands", str(library), "--filter-config", str(config), "-o", str(out),
    ]) == 0
    rows = list(csv.DictReader(out.open(newline="")))
    assert [row["identifier"] for row in rows] == ["aspirin"]
    assert rows[0]["smiles"]


def test_druglikeness_qed_reaches_the_same_property_filter_pass(tmp_path):
    # DD-163's `druglikeness:` is a second spelling that must resolve
    # into the SAME threshold map, not a separate filtering stage.
    library = _write_library(tmp_path)
    config = _write_filter_config(tmp_path, (
        "druglikeness:\n  enabled: true\n  qed:\n    min: 0.99\n"
    ))
    out = tmp_path / "survivors.smi"
    summary = tmp_path / "report.csv"
    assert _run_filter([
        "--ligands", str(library), "--filter-config", str(config),
        "-o", str(out), "--summary", str(summary),
    ]) == 0
    rows = _read_summary(summary)
    assert {row["failure_stage"] for row in rows} == {"property_filter"}
    assert out.read_text() == ""


# ---------- the structural-alert path ----------


def test_structural_alert_rejections_are_reported_under_their_own_stage(tmp_path):
    # A catechol is a canonical PAINS hit; aspirin is not.
    library = tmp_path / "lib.smi"
    library.write_text(f"{_ASPIRIN}\taspirin\nOc1ccccc1O\tcatechol\n")
    config = _write_filter_config(tmp_path, (
        "structural_alerts:\n  enabled: true\n  pains:\n    enabled: true\n"
    ))
    out = tmp_path / "survivors.smi"
    summary = tmp_path / "report.csv"
    assert _run_filter([
        "--ligands", str(library), "--filter-config", str(config),
        "-o", str(out), "--summary", str(summary),
    ]) == 0
    rows = {row["identifier"]: row for row in _read_summary(summary)}
    assert rows["aspirin"]["status"] == "passed"
    assert rows["catechol"]["status"] == "filtered"
    assert rows["catechol"]["failure_stage"] == "structural_alert_filter"


# ---------- the ADMET path (backend monkeypatched) ----------


def test_admet_stage_runs_on_property_filter_survivors_only(monkeypatch, tmp_path):
    """
    The pipeline runs ADMET on property_filter's survivors, so the
    standalone command must too -- otherwise triage would pay for
    predictions on compounds a run would never have predicted, and the
    two funnels would disagree.
    """

    import dock2md.admet_backend as admet_backend_module

    seen: list[list[str]] = []

    def _fake_predict(smiles_list):
        seen.append(list(smiles_list))
        return [
            {column: 0.1 for column in admet_backend_module.ADMET_ENDPOINT_COLUMNS.values()}
            for _ in smiles_list
        ]

    monkeypatch.setattr(admet_backend_module, "ensure_admet_available", lambda: None)
    monkeypatch.setattr(admet_backend_module, "predict_admet_batch", _fake_predict)

    library = _write_library(tmp_path)
    config = _write_filter_config(tmp_path, (
        "physicochemical:\n  enabled: true\n  molecular_weight:\n    max: 300\n"
        "admet:\n  enabled: true\n  bbb:\n    enabled: true\n    probability_min: 0.99\n"
    ))
    out = tmp_path / "survivors.smi"
    summary = tmp_path / "report.csv"
    assert _run_filter([
        "--ligands", str(library), "--filter-config", str(config),
        "-o", str(out), "--summary", str(summary),
    ]) == 0

    # 'big' was already gone before ADMET ran.
    assert seen and len(seen[0]) == 2
    rows = {row["identifier"]: row for row in _read_summary(summary)}
    assert rows["big"]["failure_stage"] == "property_filter"
    assert rows["aspirin"]["failure_stage"] == "admet_prediction"
    assert rows["caffeine"]["failure_stage"] == "admet_prediction"


# ---------- SDF passthrough ----------


def test_sdf_survivors_are_copied_through_verbatim(tmp_path):
    """
    A surviving SDF record keeps the coordinates it arrived with. Triage
    is a subtraction, not a re-preparation: silently re-embedding here
    would hand the user coordinates their vendor file never contained.
    """

    from rdkit import Chem
    from rdkit.Chem import AllChem

    blocks = []
    for smiles, name in ((_ASPIRIN, "aspirin"), (_BIG, "big")):
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        AllChem.EmbedMolecule(mol, randomSeed=0xF00D)
        mol.SetProp("_Name", name)
        blocks.append(Chem.MolToMolBlock(mol))
    library = tmp_path / "lib.sdf"
    library.write_text("$$$$\n".join(blocks) + "$$$$\n")

    config = _write_filter_config(tmp_path, (
        "physicochemical:\n  enabled: true\n  molecular_weight:\n    max: 300\n"
    ))
    out = tmp_path / "survivors.sdf"
    assert _run_filter([
        "--ligands", str(library), "--filter-config", str(config), "-o", str(out),
    ]) == 0

    written = out.read_text()
    assert written.count("$$$$") == 1

    survivors = [mol for mol in Chem.SDMolSupplier(str(out), removeHs=False) if mol]
    assert [mol.GetProp("_Name") for mol in survivors] == ["aspirin"]
    original = Chem.MolFromMolBlock(blocks[0], removeHs=False)
    assert survivors[0].GetNumAtoms() == original.GetNumAtoms()
    for index in range(original.GetNumAtoms()):
        expected = original.GetConformer().GetAtomPosition(index)
        actual = survivors[0].GetConformer().GetAtomPosition(index)
        assert (expected - actual).Length() == pytest.approx(0.0, abs=1e-6)


# ---------- refusals ----------


def test_a_config_that_enables_nothing_is_refused(tmp_path):
    library = _write_library(tmp_path)
    config = _write_filter_config(tmp_path, (
        "physicochemical:\n  enabled: false\n"
    ))
    with pytest.raises(SystemExit):
        _run_filter([
            "--ligands", str(library), "--filter-config", str(config),
            "-o", str(tmp_path / "out.smi"),
        ])


def test_unknown_filter_config_key_is_refused_by_the_shared_parser(tmp_path):
    library = _write_library(tmp_path)
    config = _write_filter_config(tmp_path, (
        "physicochemical:\n  enabled: true\n  not_a_descriptor:\n    max: 1\n"
    ))
    with pytest.raises(SystemExit):
        _run_filter([
            "--ligands", str(library), "--filter-config", str(config),
            "-o", str(tmp_path / "out.smi"),
        ])


def test_existing_output_is_refused_without_overwrite(tmp_path):
    library = _write_library(tmp_path)
    config = _write_filter_config(tmp_path, (
        "physicochemical:\n  enabled: true\n  molecular_weight:\n    max: 300\n"
    ))
    out = tmp_path / "survivors.smi"
    out.write_text("pre-existing\n")
    with pytest.raises(LibraryFilterError, match="Refusing to overwrite"):
        _run_filter([
            "--ligands", str(library), "--filter-config", str(config), "-o", str(out),
        ])
    assert out.read_text() == "pre-existing\n"

    assert _run_filter([
        "--ligands", str(library), "--filter-config", str(config),
        "-o", str(out), "--overwrite",
    ]) == 0
    assert "pre-existing" not in out.read_text()


def test_unsupported_output_extension_is_refused(tmp_path):
    library = _write_library(tmp_path)
    config = _write_filter_config(tmp_path, (
        "physicochemical:\n  enabled: true\n  molecular_weight:\n    max: 300\n"
    ))
    with pytest.raises(LibraryFilterError, match="Unsupported output extension"):
        _run_filter([
            "--ligands", str(library), "--filter-config", str(config),
            "-o", str(tmp_path / "survivors.pdbqt"),
        ])


def test_sdf_output_from_a_smiles_library_is_refused_not_invented(tmp_path):
    # Triage hands back what it was given minus the rejects; it must
    # never embed coordinates a SMILES input never had.
    library = _write_library(tmp_path)
    config = _write_filter_config(tmp_path, (
        "physicochemical:\n  enabled: true\n  molecular_weight:\n    max: 300\n"
    ))
    with pytest.raises(LibraryFilterError, match="no 3D record"):
        _run_filter([
            "--ligands", str(library), "--filter-config", str(config),
            "-o", str(tmp_path / "survivors.sdf"),
        ])


def test_output_and_summary_may_not_share_a_path(tmp_path):
    library = _write_library(tmp_path)
    config = _write_filter_config(tmp_path, (
        "physicochemical:\n  enabled: true\n  molecular_weight:\n    max: 300\n"
    ))
    same = tmp_path / "both.csv"
    with pytest.raises(LibraryFilterError, match="same file"):
        _run_filter([
            "--ligands", str(library), "--filter-config", str(config),
            "-o", str(same), "--summary", str(same),
        ])


# ---------- --write-example-config (issue #62) ----------


def _shipped_filtering_yaml_text() -> str:
    import importlib.resources
    return importlib.resources.files("dock2md").joinpath(
        "templates", "filtering.yaml"
    ).read_text(encoding="utf-8")


def test_write_example_config_is_byte_identical_to_shipped_template(tmp_path):
    destination = tmp_path / "filtering.yaml"
    rc = _run_filter(["--write-example-config", str(destination)])

    assert rc == 0
    assert destination.read_text(encoding="utf-8") == _shipped_filtering_yaml_text()


def test_write_example_config_ignores_other_required_args(tmp_path):
    # No --ligands/--filter-config/-o given at all -- must not error.
    destination = tmp_path / "filtering.yaml"
    rc = _run_filter(["--write-example-config", str(destination)])
    assert rc == 0
    assert destination.exists()


def test_write_example_config_refuses_existing_without_overwrite(tmp_path):
    destination = tmp_path / "filtering.yaml"
    destination.write_text("not the template")

    with pytest.raises(SystemExit):
        _run_filter(["--write-example-config", str(destination)])
    # Refused before ever touching the file.
    assert destination.read_text(encoding="utf-8") == "not the template"


def test_write_example_config_overwrite_replaces_existing(tmp_path):
    destination = tmp_path / "filtering.yaml"
    destination.write_text("not the template")

    rc = _run_filter([
        "--write-example-config", str(destination), "--overwrite",
    ])

    assert rc == 0
    assert destination.read_text(encoding="utf-8") == _shipped_filtering_yaml_text()


def test_write_example_config_creates_parent_directories(tmp_path):
    destination = tmp_path / "nested" / "dir" / "filtering.yaml"
    rc = _run_filter(["--write-example-config", str(destination)])
    assert rc == 0
    assert destination.exists()


def test_missing_required_args_without_write_example_config_still_errors(tmp_path):
    # The existing "you forgot something" behavior must survive the
    # required=True -> default=None + manual check refactor unchanged.
    with pytest.raises(SystemExit):
        _run_filter(["--ligands", str(_write_library(tmp_path))])
