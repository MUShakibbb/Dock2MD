"""
Filter-upgrade U1/U5: per-endpoint ADMET `mode: hard|flag`, and the
reporting of compounds that no filter evaluated (unparseable SMILES,
missing ADMET values).

The ADMET-AI model is replaced by a stub that returns fixed probabilities;
everything else (config parse, filter functions, funnel, summary CSV) is
the real code. Nothing here runs a model or needs more than one CPU.
"""

from __future__ import annotations

import csv
from pathlib import Path

import pytest

import dock2md.admet_backend as admet_backend
from dock2md.cli import CLI
from dock2md.ligand_preparer import (
    LigandCandidate,
    apply_admet_filter,
    apply_admet_filter_annotated,
)
from dock2md.workflow_config import WorkflowConfigError, load_workflow_config
from dock2md.workflow_config.filter_config_merge import _merge_filter_config
from dock2md.workflow_config.filters import parse_filter_sections

ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
CAFFEINE = "Cn1c(=O)c2c(ncn2C)n(C)c1=O"
# Real SMILES of two kinase inhibitors the spec reports as BBB < 0.70.
ERLOTINIB = "COCCOc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OCCOC"
OSIMERTINIB = "COc1cc(N(C)CCN(C)C)c(NC(=O)C=C)cc1Nc1nccc(-c2cn(C)c3ccccc23)n1"


def _candidate(identifier: str, smiles: str) -> LigandCandidate:
    return LigandCandidate(
        identifier=identifier, id_source="user_supplied",
        original_format="smiles", smiles=smiles,
    )


def _parse(tmp_path: Path, body: str):
    path = tmp_path / "filtering.yaml"
    path.write_text("meta:\n  version: 1\n" + body, encoding="utf-8")
    return parse_filter_sections(_merge_filter_config({}, path))


# ---------- parser ----------


def test_default_mode_is_hard_and_records_nothing(tmp_path):
    sections = _parse(tmp_path, (
        "admet:\n  enabled: true\n  bbb: {enabled: true, probability_min: 0.7}\n"
    ))
    assert sections.admet_endpoint_thresholds == {"bbb": (0.7, None)}
    assert sections.admet_endpoint_modes == {}


def test_flag_mode_parses_and_hard_stays_unrecorded(tmp_path):
    sections = _parse(tmp_path, (
        "admet:\n  enabled: true\n"
        "  bbb: {enabled: true, mode: flag, probability_min: 0.7}\n"
        "  herg: {enabled: true, mode: hard, probability_max: 0.3}\n"
    ))
    assert sections.admet_endpoint_modes == {"bbb": "flag"}
    assert sections.admet_endpoint_thresholds["bbb"] == (0.7, None)
    assert sections.admet_endpoint_thresholds["herg"] == (None, 0.3)


@pytest.mark.parametrize("block, fragment", [
    ("{enabled: true, mode: soft, probability_min: 0.7}", "must be one of"),
    ("{enabled: true, mode: flag}", "at least one of"),
    ("{enabled: true, mode: hard}", "at least one of"),
    ("{enabled: true, mode: rank, probability_min: 0.7}", "must be one of"),
])
def test_invalid_mode_combinations_are_refused(tmp_path, block, fragment):
    with pytest.raises(WorkflowConfigError, match=fragment):
        _parse(tmp_path, f"admet:\n  enabled: true\n  bbb: {block}\n")


def test_mode_is_not_accepted_under_toxicity(tmp_path):
    with pytest.raises(WorkflowConfigError, match="mode"):
        _parse(tmp_path, (
            "toxicity:\n  enabled: true\n"
            "  herg: {enabled: true, mode: flag, probability_max: 0.3}\n"
        ))


# ---------- run/dock refuses non-hard modes ----------


def _workflow(tmp_path: Path) -> Path:
    (tmp_path / "r.pdb").write_text("ATOM\n", encoding="utf-8")
    (tmp_path / "l.smi").write_text("CCO ethanol\n", encoding="utf-8")
    path = tmp_path / "w.yaml"
    path.write_text(
        f"meta: {{schema_version: 2}}\nreceptor: {tmp_path / 'r.pdb'}\n"
        f"ligands: {tmp_path / 'l.smi'}\n"
        "docking: {engine: vina, box: {center: [0, 0, 0], size: [20, 20, 20]}}\n"
        f"output: {{interactions_csv: {tmp_path / 'i.csv'}}}\n",
        encoding="utf-8",
    )
    return path


def test_run_refuses_a_non_hard_mode(tmp_path):
    filter_config = tmp_path / "filtering.yaml"
    filter_config.write_text(
        "meta:\n  version: 1\nadmet:\n  enabled: true\n"
        "  bbb: {enabled: true, mode: flag, probability_min: 0.7}\n",
        encoding="utf-8",
    )
    with pytest.raises(WorkflowConfigError, match="dock2md filter"):
        load_workflow_config(_workflow(tmp_path), filter_config=filter_config)


def test_run_accepts_explicit_hard_mode(tmp_path):
    filter_config = tmp_path / "filtering.yaml"
    filter_config.write_text(
        "meta:\n  version: 1\nadmet:\n  enabled: true\n"
        "  bbb: {enabled: true, mode: hard, probability_min: 0.7}\n",
        encoding="utf-8",
    )
    workflow = load_workflow_config(_workflow(tmp_path), filter_config=filter_config)
    assert workflow.admet_endpoint_thresholds == {"bbb": (0.7, None)}


def test_shipped_template_still_loads_in_a_run_with_admet_switched_on(tmp_path):
    """The one-word `enabled: true` edit DD-241 documents must not start
    refusing: the soft-mode example in the template stays commented out."""
    template = (
        Path(__file__).parent.parent.parent / "src" / "dock2md" / "templates" / "filtering.yaml"
    )
    text = template.read_text(encoding="utf-8")
    switched_on = text.replace("admet:\n  enabled: false", "admet:\n  enabled: true", 1)
    assert switched_on != text
    filter_config = tmp_path / "filtering.yaml"
    filter_config.write_text(switched_on, encoding="utf-8")
    workflow = load_workflow_config(_workflow(tmp_path), filter_config=filter_config)
    assert "bbb" in workflow.admet_endpoint_thresholds


# ---------- apply_admet_filter_annotated ----------


def _stub(monkeypatch, rows):
    monkeypatch.setattr(admet_backend, "predict_admet_batch", lambda smiles: rows[: len(smiles)])


def test_flag_mode_keeps_and_flags_a_violating_compound(monkeypatch):
    _stub(monkeypatch, [{"BBB_Martins": 0.39}, {"BBB_Martins": 0.92}])
    outcome = apply_admet_filter_annotated(
        [_candidate("osimertinib", OSIMERTINIB), _candidate("buparlisib", CAFFEINE)],
        {"bbb": (0.70, None)}, {"bbb": "flag"},
    )
    assert outcome.passed == [0, 1]
    assert outcome.rejections == []
    assert outcome.flagged == [0]
    assert outcome.flags == {0: {"bbb": False}, 1: {"bbb": True}}
    assert outcome.values[0]["bbb"] == pytest.approx(0.39)


def test_same_threshold_in_hard_mode_rejects(monkeypatch):
    _stub(monkeypatch, [{"BBB_Martins": 0.39}])
    outcome = apply_admet_filter_annotated(
        [_candidate("osimertinib", OSIMERTINIB)], {"bbb": (0.70, None)},
    )
    assert outcome.passed == []
    assert len(outcome.rejections) == 1
    assert outcome.flagged == []


def test_hard_endpoint_still_rejects_alongside_a_flag_endpoint(monkeypatch):
    _stub(monkeypatch, [{"BBB_Martins": 0.2, "hERG": 0.9}])
    outcome = apply_admet_filter_annotated(
        [_candidate("x", ASPIRIN)],
        {"bbb": (0.7, None), "herg": (None, 0.3)}, {"bbb": "flag"},
    )
    assert outcome.passed == []
    assert "herg probability=0.9" in outcome.rejections[0][1]


def test_nan_value_is_rejected_by_a_hard_endpoint_with_its_own_message(monkeypatch):
    _stub(monkeypatch, [{"BBB_Martins": float("nan")}])
    outcome = apply_admet_filter_annotated(
        [_candidate("x", ASPIRIN)], {"bbb": (0.7, None)},
    )
    assert outcome.passed == []
    assert "no ADMET prediction" in outcome.rejections[0][1]
    assert outcome.no_prediction == [0]


def test_nan_value_is_kept_and_counted_by_a_flag_endpoint(monkeypatch):
    _stub(monkeypatch, [{"BBB_Martins": float("nan")}])
    outcome = apply_admet_filter_annotated(
        [_candidate("x", ASPIRIN)], {"bbb": (0.7, None)}, {"bbb": "flag"},
    )
    assert outcome.passed == [0]
    assert outcome.no_prediction == [0]
    assert outcome.values[0] == {}


def test_unparseable_smiles_is_listed_and_not_sent_to_the_model(monkeypatch):
    seen = []

    def fake(smiles):
        seen.append(list(smiles))
        return [{"BBB_Martins": 0.9} for _ in smiles]

    monkeypatch.setattr(admet_backend, "predict_admet_batch", fake)
    outcome = apply_admet_filter_annotated(
        [_candidate("bad", "not_a_smiles(("), _candidate("ok", ASPIRIN)],
        {"bbb": (0.7, None)},
    )
    assert outcome.invalid == [0]
    assert outcome.passed == [0, 1]
    assert len(seen[0]) == 1


def test_none_value_is_not_swallowed_in_hard_mode(monkeypatch):
    """Unchanged from before this feature: a None probability raised
    TypeError on the shared hard path; it must not become a silent pass."""
    _stub(monkeypatch, [{"BBB_Martins": None}])
    with pytest.raises(TypeError):
        apply_admet_filter([_candidate("x", ASPIRIN)], {"bbb": (0.7, None)})


# ---------- the standalone command end to end ----------


def _run_filter(argv):
    cli = CLI()
    return cli._run_filter(cli.parser.parse_args(["filter"] + argv))


def _summary_rows(path: Path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def _setup(tmp_path, monkeypatch, body, rows):
    monkeypatch.setattr(admet_backend, "ensure_admet_available", lambda: None)
    _stub(monkeypatch, rows)
    library = tmp_path / "lib.smi"
    library.write_text(
        f"{ERLOTINIB}\terlotinib\n{OSIMERTINIB}\tosimertinib\n{CAFFEINE}\tcaffeine\n"
    )
    config = tmp_path / "filtering.yaml"
    config.write_text("meta:\n  version: 1\n" + body, encoding="utf-8")
    return library, config


def test_erlotinib_and_osimertinib_survive_a_flag_mode_bbb_filter(
    tmp_path, monkeypatch, capsys,
):
    library, config = _setup(
        tmp_path, monkeypatch,
        "admet:\n  enabled: true\n"
        "  bbb: {enabled: true, mode: flag, probability_min: 0.7}\n",
        [{"BBB_Martins": 0.43}, {"BBB_Martins": 0.39}, {"BBB_Martins": 0.95}],
    )
    out, summary = tmp_path / "out.smi", tmp_path / "s.csv"
    assert _run_filter([
        "--ligands", str(library), "--filter-config", str(config),
        "-o", str(out), "--summary", str(summary),
    ]) == 0

    kept = {line.split("\t")[1] for line in out.read_text().splitlines()}
    assert kept == {"erlotinib", "osimertinib", "caffeine"}
    rows = {r["identifier"]: r for r in _summary_rows(summary)}
    assert rows["osimertinib"]["status"] == "passed"
    assert rows["osimertinib"]["bbb_pass"] == "false"
    assert rows["osimertinib"]["bbb_value"] == "0.3900"
    assert rows["caffeine"]["bbb_pass"] == "true"

    printed = capsys.readouterr().out
    assert "rejected: admet_prediction     0" in printed
    assert "flagged, not removed  2" in printed


def test_funnel_arithmetic_with_a_flagged_compound(tmp_path, monkeypatch):
    monkeypatch.setattr(admet_backend, "ensure_admet_available", lambda: None)
    _stub(monkeypatch, [{"BBB_Martins": 0.2}, {"BBB_Martins": 0.9}])
    library = tmp_path / "lib.smi"
    library.write_text(f"{ASPIRIN}\ta\n{CAFFEINE}\tb\n")
    config = tmp_path / "filtering.yaml"
    config.write_text(
        "meta:\n  version: 1\nadmet:\n  enabled: true\n"
        "  bbb: {enabled: true, mode: flag, probability_min: 0.7}\n",
        encoding="utf-8",
    )
    from dock2md.library_filter import LibraryFilterConfig, LibraryFilterEngine

    filters = parse_filter_sections(_merge_filter_config({}, config))
    result = LibraryFilterEngine(LibraryFilterConfig(
        ligands=str(library), output=tmp_path / "o.csv", filters=filters,
        summary_csv=tmp_path / "s.csv",
    )).run()
    assert result.discovered_compound_count == 2
    assert (
        result.passed_compound_count
        + result.property_filter_rejected_compound_count
        + result.admet_prediction_rejected_compound_count
        + result.structural_alert_rejected_compound_count
    ) == result.discovered_compound_count
    assert result.flagged_compound_count == 1
    assert result.invalid_smiles_compound_count == 0


def test_summary_says_when_a_compound_was_not_evaluated(tmp_path):
    from dock2md.library_filter import _write_summary

    candidates = [_candidate("bad", "x"), _candidate("nan", ASPIRIN), _candidate("ok", CAFFEINE)]
    path = tmp_path / "s.csv"
    _write_summary(
        path, candidates, [0, 1, 2], {},
        invalid_smiles={0}, no_prediction={1},
    )
    rows = {r["identifier"]: r for r in _summary_rows(path)}
    assert rows["bad"]["status"] == "passed"
    assert "unparseable" in rows["bad"]["message"]
    assert "missing ADMET value" in rows["nan"]["message"]
    assert rows["ok"]["message"] == ""


def test_existing_config_summary_header_and_funnel_are_unchanged(tmp_path, monkeypatch, capsys):
    library, config = _setup(
        tmp_path, monkeypatch,
        "admet:\n  enabled: true\n  bbb: {enabled: true, probability_min: 0.7}\n",
        [{"BBB_Martins": 0.43}, {"BBB_Martins": 0.39}, {"BBB_Martins": 0.95}],
    )
    out, summary = tmp_path / "out.smi", tmp_path / "s.csv"
    assert _run_filter([
        "--ligands", str(library), "--filter-config", str(config),
        "-o", str(out), "--summary", str(summary),
    ]) == 0
    header = summary.read_text().splitlines()[0]
    assert header == "candidate_index,identifier,original_format,status,failure_stage,message"
    printed = capsys.readouterr().out
    assert "flagged" not in printed and "invalid_smiles" not in printed
    assert "rejected: admet_prediction     2" in printed


def test_flagged_count_excludes_compounds_a_later_alert_stage_rejects(tmp_path, monkeypatch, capsys):
    catechol = "Oc1ccccc1O"  # PAINS catechol alert
    monkeypatch.setattr(admet_backend, "ensure_admet_available", lambda: None)
    _stub(monkeypatch, [{"BBB_Martins": 0.1}, {"BBB_Martins": 0.1}])
    library = tmp_path / "lib.smi"
    library.write_text(f"{ASPIRIN}\taspirin\n{catechol}\tcatechol\n")
    config = tmp_path / "filtering.yaml"
    config.write_text(
        "meta:\n  version: 1\nadmet:\n  enabled: true\n"
        "  bbb: {enabled: true, mode: flag, probability_min: 0.7}\n"
        "structural_alerts:\n  enabled: true\n  pains: {enabled: true}\n",
        encoding="utf-8",
    )
    assert _run_filter([
        "--ligands", str(library), "--filter-config", str(config),
        "-o", str(tmp_path / "o.smi"),
    ]) == 0
    printed = capsys.readouterr().out
    assert "Passed:                          1" in printed
    assert "flagged, not removed  1" in printed  # aspirin only, not catechol


def test_remapping_after_property_filter_removes_compounds(tmp_path, monkeypatch):
    big = "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC(=O)O"
    monkeypatch.setattr(admet_backend, "ensure_admet_available", lambda: None)
    _stub(monkeypatch, [{"BBB_Martins": 0.2}, {"BBB_Martins": 0.9}])
    library = tmp_path / "lib.smi"
    library.write_text(f"{big}\tbig\n{ASPIRIN}\taspirin\n{CAFFEINE}\tcaffeine\n")
    config = tmp_path / "filtering.yaml"
    config.write_text(
        "meta:\n  version: 1\nphysicochemical:\n  enabled: true\n  molecular_weight: {max: 300}\n"
        "admet:\n  enabled: true\n"
        "  bbb: {enabled: true, mode: flag, probability_min: 0.7}\n",
        encoding="utf-8",
    )
    summary = tmp_path / "s.csv"
    assert _run_filter([
        "--ligands", str(library), "--filter-config", str(config),
        "-o", str(tmp_path / "o.smi"), "--summary", str(summary),
    ]) == 0
    rows = {r["identifier"]: r for r in _summary_rows(summary)}
    assert rows["big"]["bbb_value"] == ""
    assert rows["aspirin"]["bbb_value"] == "0.2000" and rows["aspirin"]["bbb_pass"] == "false"
    assert rows["caffeine"]["bbb_value"] == "0.9000" and rows["caffeine"]["bbb_pass"] == "true"


def test_no_prediction_is_reported_in_funnel_and_summary(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(admet_backend, "ensure_admet_available", lambda: None)
    _stub(monkeypatch, [{"BBB_Martins": 0.3}, {"BBB_Martins": float("nan")}])
    library = tmp_path / "lib.smi"
    library.write_text(f"{ASPIRIN}\ta\n{CAFFEINE}\tb\n")
    config = tmp_path / "filtering.yaml"
    config.write_text(
        "meta:\n  version: 1\nadmet:\n  enabled: true\n"
        "  bbb: {enabled: true, mode: flag, probability_min: 0.7}\n",
        encoding="utf-8",
    )
    summary = tmp_path / "s.csv"
    assert _run_filter([
        "--ligands", str(library), "--filter-config", str(config),
        "-o", str(tmp_path / "o.smi"), "--summary", str(summary),
    ]) == 0
    rows = {r["identifier"]: r for r in _summary_rows(summary)}
    assert rows["a"]["bbb_value"] == "0.3000" and rows["a"]["bbb_pass"] == "false"
    assert rows["b"]["bbb_value"] == "" and "missing ADMET value" in rows["b"]["message"]
    assert "of which no_prediction         1" in capsys.readouterr().out


@pytest.mark.parametrize("smiles", [
    ASPIRIN + ".O",                          # solvate: water attached
    "[Na+].CC(=O)Oc1ccccc1C(=O)[O-]",        # sodium salt
    "CC(=O)Oc1ccccc1C(=O)[O-]",              # charged acid, no counter-ion
])
def test_admet_scores_the_neutral_parent_not_the_salt(monkeypatch, smiles):
    seen = []

    def fake(batch):
        seen.extend(batch)
        return [{"BBB_Martins": 0.9} for _ in batch]

    monkeypatch.setattr(admet_backend, "predict_admet_batch", fake)
    apply_admet_filter_annotated([_candidate("x", smiles)], {"bbb": (0.7, None)})
    from rdkit import Chem

    assert seen == [Chem.MolToSmiles(Chem.MolFromSmiles(ASPIRIN))]


def test_output_smiles_keep_the_original_form(tmp_path, monkeypatch):
    monkeypatch.setattr(admet_backend, "ensure_admet_available", lambda: None)
    _stub(monkeypatch, [{"BBB_Martins": 0.9}])
    library = tmp_path / "lib.smi"
    library.write_text(f"{ASPIRIN}.O\tsolvate\n")
    config = tmp_path / "filtering.yaml"
    config.write_text(
        "meta:\n  version: 1\nadmet:\n  enabled: true\n"
        "  bbb: {enabled: true, probability_min: 0.7}\n",
        encoding="utf-8",
    )
    out = tmp_path / "o.smi"
    assert _run_filter([
        "--ligands", str(library), "--filter-config", str(config), "-o", str(out),
    ]) == 0
    assert "." in out.read_text().split("\t")[0]  # solvate written as supplied
