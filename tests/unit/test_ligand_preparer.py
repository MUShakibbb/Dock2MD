"""
test_ligand_preparer.py

Unit tests for `LigandPreparer` and the tabular/`.smi`/SDF/MOL2
ligand-library loaders (DD-039 through DD-045, EV-PREP-001/006-011).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.exceptions import LigandPreparationError
from dock2md.ligand_preparer import (
    LigandCandidate,
    LigandPreparer,
    discover_ligand_candidates,
    load_csv_or_tsv_ligand_library,
    load_smi_ligand_library,
    load_xlsx_ligand_library,
    validate_duplicate_integrity,
)

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"


@pytest.fixture
def library_dir() -> Path:
    return FIXTURES_DIR / "ligand_library"


# ==========================================================
# Real smiles.xlsx (14-row fixture, EV-PREP-008/010)
# ==========================================================


def test_real_xlsx_library_loads_14_rows(library_dir):
    candidates = discover_ligand_candidates(library_dir / "smiles_library.xlsx")
    assert len(candidates) == 14
    assert all(c.original_format == "smiles" for c in candidates)
    assert all(c.id_source == "synthetic_row_index" for c in candidates)
    assert candidates[0].identifier == "row_1"


def test_real_xlsx_auto_detects_single_smiles_column(library_dir):
    candidates = load_xlsx_ligand_library(library_dir / "smiles_library.xlsx")
    assert len(candidates) == 14


def test_real_csv_library_uses_explicit_id_column(library_dir):
    candidates = discover_ligand_candidates(library_dir / "smiles_library.csv")
    assert len(candidates) == 14
    assert candidates[0].identifier == "CMPD1"
    assert candidates[0].id_source == "user_supplied"


def test_real_tsv_delimiter_follows_extension_not_sniffing(tmp_path, library_dir):
    csv_text = (library_dir / "smiles_library.csv").read_text()
    tsv_path = tmp_path / "lib.tsv"
    tsv_path.write_text(csv_text.replace(",", "\t"))
    candidates = discover_ligand_candidates(tsv_path)
    assert len(candidates) == 14
    assert candidates[0].identifier == "CMPD1"


def test_real_smi_file_round_trips(library_dir):
    candidates = load_smi_ligand_library(library_dir / "smiles_library.smi")
    assert len(candidates) == 14
    assert candidates[0].identifier == "CMPD1"
    assert candidates[0].id_source == "user_supplied"


def test_all_14_real_rows_prepare_successfully(library_dir):
    candidates = discover_ligand_candidates(library_dir / "smiles_library.xlsx")
    preparer = LigandPreparer(n_conformers=5)
    for candidate in candidates:
        prepared = preparer.prepare(candidate)
        assert prepared.rdkit_mol.GetNumConformers() == 1
        assert prepared.provenance.source_3d == "etkdg_generated"
        assert prepared.provenance.optimization_status == "converged"


# ==========================================================
# CLI column-selection contract (DD-044)
# ==========================================================


def test_ambiguous_smiles_column_raises(tmp_path):
    path = tmp_path / "ambiguous.csv"
    path.write_text("smiles,isomeric_smiles\nCCO,CCO\n")
    with pytest.raises(LigandPreparationError, match="Ambiguous"):
        load_csv_or_tsv_ligand_library(path)


def test_explicit_smiles_column_resolves_ambiguity(tmp_path):
    path = tmp_path / "ambiguous.csv"
    path.write_text("smiles,isomeric_smiles\nCCO,CCC\n")
    candidates = load_csv_or_tsv_ligand_library(path, smiles_column="isomeric_smiles")
    assert candidates[0].smiles == "CCC"


def test_no_smiles_column_found_raises(tmp_path):
    path = tmp_path / "no_smiles.csv"
    path.write_text("name,value\nfoo,1\n")
    with pytest.raises(LigandPreparationError, match="auto-detect"):
        load_csv_or_tsv_ligand_library(path)


def test_no_id_column_falls_back_to_synthetic_row_index(tmp_path):
    path = tmp_path / "no_id.csv"
    path.write_text("smiles\nCCO\nCCC\n")
    candidates = load_csv_or_tsv_ligand_library(path)
    assert [c.identifier for c in candidates] == ["row_1", "row_2"]
    assert all(c.id_source == "synthetic_row_index" for c in candidates)


def test_xlsx_multiple_sheets_requires_explicit_sheet(tmp_path):
    import openpyxl

    path = tmp_path / "multi_sheet.xlsx"
    wb = openpyxl.Workbook()
    wb.active.title = "Sheet1"
    wb.active.append(["smiles"])
    wb.active.append(["CCO"])
    wb.create_sheet("Sheet2").append(["smiles"])
    wb.save(path)

    with pytest.raises(LigandPreparationError, match="sheets"):
        load_xlsx_ligand_library(path)

    candidates = load_xlsx_ligand_library(path, sheet="Sheet1")
    assert len(candidates) == 1


def test_xlsx_live_formula_cell_rejected(tmp_path):
    import openpyxl

    path = tmp_path / "formula.xlsx"
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["smiles"])
    ws.cell(row=2, column=1, value="CCO")
    ws.cell(row=3, column=1, value="=A2")  # a real formula cell (data_type == "f")
    wb.save(path)

    with pytest.raises(LigandPreparationError, match="formula"):
        load_xlsx_ligand_library(path)


# ==========================================================
# Edge cases (DD-045, EV-PREP-011)
# ==========================================================


def test_invalid_smiles_rejected():
    preparer = LigandPreparer(n_conformers=5)
    candidate = LigandCandidate(
        identifier="bad", id_source="synthetic_row_index",
        original_format="smiles", smiles="C1CC(",
    )
    with pytest.raises(LigandPreparationError):
        preparer.prepare(candidate)


def test_missing_smiles_rejected():
    preparer = LigandPreparer(n_conformers=5)
    candidate = LigandCandidate(
        identifier="blank", id_source="synthetic_row_index",
        original_format="smiles", smiles=" ",
    )
    with pytest.raises(LigandPreparationError):
        preparer.prepare(candidate)


# ------------------------------------------------------------
# Issue #63: RDKit failures that used to ESCAPE `prepare()` as bare
# RuntimeError/ValueError/AttributeError -- killing the whole batch --
# instead of the per-ligand `LigandPreparationError` every caller
# already handles.
# ------------------------------------------------------------


@pytest.mark.parametrize("smiles", ["**", "***", "*=*", "[1*][2*]", "*"])
def test_dummy_atom_only_smiles_is_per_ligand_failure(smiles):
    preparer = LigandPreparer(n_conformers=5)
    candidate = LigandCandidate(
        identifier="dummy", id_source="synthetic_row_index",
        original_format="smiles", smiles=smiles,
    )
    with pytest.raises(LigandPreparationError, match="no real heavy atoms"):
        preparer.prepare(candidate)


def test_hydrogen_only_smiles_is_per_ligand_failure():
    preparer = LigandPreparer(n_conformers=5)
    candidate = LigandCandidate(
        identifier="h2", id_source="synthetic_row_index",
        original_format="smiles", smiles="[H][H]",
    )
    with pytest.raises(LigandPreparationError, match="no real heavy atoms"):
        preparer.prepare(candidate)


def test_single_heavy_atom_still_prepares():
    # Guard must not over-reach: a lone ion has a heavy atom and is
    # left to the existing force-field/parameter gates to judge.
    preparer = LigandPreparer(n_conformers=5)
    result = preparer.prepare(LigandCandidate(
        identifier="na", id_source="synthetic_row_index",
        original_format="smiles", smiles="[Na+]",
    ))
    assert result.rdkit_mol.GetNumHeavyAtoms() == 1


@pytest.mark.parametrize("value", [123, 1.5, True])
def test_non_string_smiles_is_per_ligand_failure(value):
    # Spreadsheet loaders can hand back numeric/boolean cells; that is
    # a bad ligand row, not a crash.
    preparer = LigandPreparer(n_conformers=5)
    candidate = LigandCandidate(
        identifier="typed", id_source="synthetic_row_index",
        original_format="smiles", smiles=value,
    )
    with pytest.raises(LigandPreparationError, match="must be text"):
        preparer.prepare(candidate)


_ZERO_ATOM_SDF = (
    "empty\n  RDKit          3D\n\n"
    "  0  0  0  0  0  0  0  0  0  0999 V2000\n"
    "M  END\n$$$$\n"
)


def test_zero_atom_sdf_record_is_per_ligand_failure(tmp_path):
    from dock2md.ligand_preparer import load_sdf_ligand_library

    sdf = tmp_path / "empty.sdf"
    sdf.write_text(_ZERO_ATOM_SDF)
    candidates = load_sdf_ligand_library(sdf)
    assert len(candidates) == 1
    with pytest.raises(LigandPreparationError, match="no atoms"):
        LigandPreparer(n_conformers=5).prepare(candidates[0])


def test_embedder_raising_is_wrapped_as_per_ligand_failure(monkeypatch):
    # RDKit's documented contract is "empty list on failure", but some
    # inputs make EmbedMultipleConfs raise instead; the wrap must hold
    # regardless of which RDKit version/input triggers it.
    from rdkit.Chem import AllChem

    def _boom(*_args, **_kwargs):
        raise RuntimeError("Invariant Violation\nbad direction in linearSearch")

    monkeypatch.setattr(AllChem, "EmbedMultipleConfs", _boom)
    preparer = LigandPreparer(n_conformers=5)
    candidate = LigandCandidate(
        identifier="ethanol", id_source="synthetic_row_index",
        original_format="smiles", smiles="CCO",
    )
    with pytest.raises(LigandPreparationError, match="Invariant Violation") as info:
        preparer.prepare(candidate)
    assert isinstance(info.value.__cause__, RuntimeError)


def test_salt_rejected_by_default():
    preparer = LigandPreparer(n_conformers=5)
    candidate = LigandCandidate(
        identifier="salt", id_source="synthetic_row_index",
        original_format="smiles", smiles="CC(=O)[O-].[Na+]",
    )
    with pytest.raises(LigandPreparationError, match="disconnected"):
        preparer.prepare(candidate)


def test_salt_kept_with_explicit_opt_in():
    preparer = LigandPreparer(n_conformers=5, allow_salts=True)
    candidate = LigandCandidate(
        identifier="salt", id_source="synthetic_row_index",
        original_format="smiles", smiles="CC(=O)[O-].[Na+]",
    )
    result = preparer.prepare(candidate)
    assert "Na" not in result.provenance.canonical_smiles


def test_charged_species_not_neutralized():
    preparer = LigandPreparer(n_conformers=5)
    candidate = LigandCandidate(
        identifier="charged", id_source="synthetic_row_index",
        original_format="smiles", smiles="CC(=O)[O-]",
    )
    result = preparer.prepare(candidate)
    assert "-" in result.provenance.canonical_smiles


def test_bonded_metal_raises_explicit_error():
    preparer = LigandPreparer(n_conformers=5)
    candidate = LigandCandidate(
        identifier="metal", id_source="synthetic_row_index",
        original_format="smiles", smiles="O=C(O[Zn])c1ccccc1",
    )
    with pytest.raises(LigandPreparationError, match="metal"):
        preparer.prepare(candidate)


def test_boron_uses_uff_fallback():
    preparer = LigandPreparer(n_conformers=5)
    candidate = LigandCandidate(
        identifier="boron", id_source="synthetic_row_index",
        original_format="smiles", smiles="OB(O)c1ccccc1",
    )
    result = preparer.prepare(candidate)
    assert result.provenance.force_field == "UFF"
    assert result.provenance.fallback_used is True


def test_unspecified_stereocenter_flagged_arbitrary():
    preparer = LigandPreparer(n_conformers=5)
    candidate = LigandCandidate(
        identifier="stereo", id_source="synthetic_row_index",
        original_format="smiles", smiles="CC(N)C(=O)O",
    )
    result = preparer.prepare(candidate)
    assert result.provenance.stereochemistry_source == "arbitrarily_assigned_during_embedding"


def test_specified_stereocenter_flagged_input():
    preparer = LigandPreparer(n_conformers=5)
    candidate = LigandCandidate(
        identifier="stereo2", id_source="synthetic_row_index",
        original_format="smiles", smiles="C[C@H](N)C(=O)O",
    )
    result = preparer.prepare(candidate)
    assert result.provenance.stereochemistry_source == "input"


def _prepare_with_log(caplog, smiles):
    import logging

    preparer = LigandPreparer(n_conformers=5)
    candidate = LigandCandidate(
        identifier="stereo_log", id_source="synthetic_row_index",
        original_format="smiles", smiles=smiles,
    )
    with caplog.at_level(logging.WARNING, logger="dock2md.ligand_preparer"):
        result = preparer.prepare(candidate)
    return result, [r.getMessage() for r in caplog.records if "stereo_log" in r.getMessage()]


def test_unspecified_stereocenter_is_warned_about(caplog):
    # DD-480: the flag used to reach no output.
    result, messages = _prepare_with_log(caplog, "CC(N)C(=O)O")
    assert result.provenance.stereochemistry_source == "arbitrarily_assigned_during_embedding"
    assert len(messages) == 1 and "1 stereocentre(s)" in messages[0]


def test_unspecified_double_bond_is_warned_about_and_flagged(caplog):
    result, messages = _prepare_with_log(caplog, "CC=CC(=O)O")
    assert result.provenance.stereochemistry_source == "arbitrarily_assigned_during_embedding"
    assert len(messages) == 1 and "1 double bond(s)" in messages[0]


def test_fully_specified_input_is_not_warned_about(caplog):
    result, messages = _prepare_with_log(caplog, "C[C@H](N)C(=O)O")
    assert result.provenance.stereochemistry_source == "input"
    assert messages == []


def test_duplicate_id_different_chemistry_raises():
    candidates = [
        LigandCandidate(identifier="dup", id_source="user_supplied", original_format="smiles", smiles="CCO"),
        LigandCandidate(identifier="dup", id_source="user_supplied", original_format="smiles", smiles="CCCO"),
    ]
    with pytest.raises(LigandPreparationError, match="different chemical structures"):
        validate_duplicate_integrity(candidates)


def test_duplicate_id_same_chemistry_flagged_not_rejected():
    candidates = [
        LigandCandidate(identifier="dup", id_source="user_supplied", original_format="smiles", smiles="CCO"),
        LigandCandidate(identifier="dup", id_source="user_supplied", original_format="smiles", smiles="CCO"),
    ]
    flags = validate_duplicate_integrity(candidates)
    assert flags[0][0] == "duplicate_id_same_chemistry"
    assert flags[1][0] == "duplicate_id_same_chemistry"


def test_duplicate_structure_different_ids_flagged_not_merged():
    candidates = [
        LigandCandidate(identifier="a", id_source="user_supplied", original_format="smiles", smiles="CCO"),
        LigandCandidate(identifier="b", id_source="user_supplied", original_format="smiles", smiles="CCO"),
    ]
    flags = validate_duplicate_integrity(candidates)
    assert flags[0][1] is True
    assert flags[1][1] is True
    assert len(candidates) == 2  # never merged into one


# ==========================================================
# 3D-preservation policy (DD-039, EV-PREP-001/006)
# ==========================================================


def test_real_cid3152_sdf_preserves_existing_3d():
    from dock2md.ligand_preparer import load_sdf_ligand_library

    candidates = load_sdf_ligand_library(FIXTURES_DIR / "cid3152" / "cid3152_ligand.sdf")
    assert len(candidates) == 1
    result = LigandPreparer().prepare(candidates[0])
    assert result.provenance.source_3d == "input"
    assert result.provenance.optimization_status == "preserved_no_opt"
    assert result.provenance.force_field is None


def test_optimize_existing_3d_opt_in_reoptimizes_in_place():
    from dock2md.ligand_preparer import load_sdf_ligand_library

    candidates = load_sdf_ligand_library(FIXTURES_DIR / "cid3152" / "cid3152_ligand.sdf")
    preparer = LigandPreparer(optimize_existing_3d=True)
    result = preparer.prepare(candidates[0])
    assert result.provenance.source_3d == "input"
    assert result.provenance.optimization_status in ("converged", "not_converged")
    assert result.provenance.force_field == "MMFF94"


def test_smiles_input_always_etkdg_generated():
    preparer = LigandPreparer(n_conformers=5)
    result = preparer.prepare(LigandCandidate(
        identifier="x", id_source="synthetic_row_index", original_format="smiles", smiles="CCO",
    ))
    assert result.provenance.source_3d == "etkdg_generated"
    assert result.provenance.embedding_method is not None


# ==========================================================
# Raw-string SMILES input (no file on disk)
# ==========================================================


def test_bare_smiles_string_treated_as_single_candidate():
    candidates = discover_ligand_candidates("CCO")
    assert len(candidates) == 1
    assert candidates[0].smiles == "CCO"
    assert candidates[0].id_source == "synthetic_row_index"


# ==========================================================
# write_sdf
# ==========================================================


def test_prepared_ligand_write_sdf_round_trips(tmp_path):
    preparer = LigandPreparer(n_conformers=5)
    result = preparer.prepare(LigandCandidate(
        identifier="ethanol", id_source="synthetic_row_index", original_format="smiles", smiles="CCO",
    ))
    out_path = result.write_sdf(tmp_path / "out.sdf")
    assert out_path.exists()

    from rdkit import Chem
    reread = next(Chem.SDMolSupplier(str(out_path)))
    assert reread is not None
    assert reread.GetNumConformers() == 1


# ==========================================================
# MOL2 multi-record handling (never silently truncated)
# ==========================================================


def test_single_record_mol2_uses_fast_path(library_dir):
    from dock2md.ligand_preparer import load_mol2_ligand_library

    candidates = load_mol2_ligand_library(library_dir / "single_record.mol2")
    assert len(candidates) == 1
    assert candidates[0].identifier == "CMPD1"


def test_real_multi_record_mol2_returns_all_records_not_just_first(library_dir):
    from dock2md.ligand_preparer import load_mol2_ligand_library

    candidates = load_mol2_ligand_library(library_dir / "multi_record.mol2")
    assert len(candidates) == 2
    assert [c.identifier for c in candidates] == ["CMPD1", "CMPD2"]
    #
    # Real, distinct chemistry for each record -- not two copies of
    # the first molecule.
    #
    preparer = LigandPreparer(n_conformers=5)
    heavy_counts = {preparer.prepare(c).rdkit_mol.GetNumHeavyAtoms() for c in candidates}
    assert heavy_counts == {13, 11}


def test_discover_ligand_candidates_dispatches_multi_record_mol2(library_dir):
    candidates = discover_ligand_candidates(library_dir / "multi_record.mol2")
    assert len(candidates) == 2
