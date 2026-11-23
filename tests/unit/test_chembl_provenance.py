"""
Offline unit tests for chembl_provenance.py (DD-161): the retrieval
provenance record is fully assembled from already-known inputs (no
network access of its own) and round-trips through JSON.
"""

from __future__ import annotations

import json

from dock2md.chembl_config import load_chembl_config
from dock2md.chembl_curation import ChemblFunnelCounts
from dock2md.chembl_provenance import PCHEMBL_PREFILTER_NOTE, capture_chembl_retrieval_provenance


def _config(tmp_path, relation=("<=",), pchembl=None, **sections):
    import yaml

    document = {
        "meta": {"version": 1},
        "target": {"chembl_id": "CHEMBL220"},
        "activity": {
            "types": ["IC50"], "relation": {"allowed": list(relation)},
            "threshold": {"value": 1000, "unit": "nM"},
        },
        "structure": {"require_structure": True},
        "output": {"format": ["sdf", "csv"]},
    }
    document.update(sections)
    if pchembl is not None:
        document["activity"]["pchembl"] = pchembl
    path = tmp_path / "chembl.yaml"
    path.write_text(yaml.safe_dump(document))
    return load_chembl_config(path)


def test_provenance_captures_query_and_funnel(tmp_path):
    config = _config(tmp_path)
    target_record = {"pref_name": "Test Target", "organism": "Homo sapiens", "target_type": "SINGLE PROTEIN"}
    status = {"chembl_db_version": "ChEMBL_37", "chembl_release_date": "2024-01-01"}
    funnel = ChemblFunnelCounts(
        activities_retrieved=10, activities_qualifying=4,
        activities_rejected_by_reason={"relation_not_allowed": 6},
        molecules_considered=3, molecules_retained=2,
        molecules_excluded_by_reason={"no_structure": 1},
        molecules_with_sdf=1,
        molecules_missing_sdf_by_reason={"structure_preparation_failed": 1},
    )

    provenance = capture_chembl_retrieval_provenance(
        config, target_record, status, funnel,
        sdf_path=tmp_path / "out.sdf", metadata_csv_path=tmp_path / "out.csv",
    )

    assert provenance.chembl_db_version == "ChEMBL_37"
    assert provenance.target_chembl_id == "CHEMBL220"
    assert provenance.activity_types == ("IC50",)
    assert provenance.activities_retrieved == 10
    assert provenance.molecules_excluded_by_reason == {"no_structure": 1}
    assert provenance.molecules_with_sdf == 1
    assert provenance.molecules_missing_sdf_by_reason == {"structure_preparation_failed": 1}
    assert provenance.retrieved_at_utc is not None


_TARGET = {"pref_name": "T", "organism": "Homo sapiens", "target_type": "SINGLE PROTEIN"}
_STATUS = {"chembl_db_version": "ChEMBL_37", "chembl_release_date": "2024-01-01"}


def _written(tmp_path, config) -> dict:
    out_path = tmp_path / "provenance.json"
    capture_chembl_retrieval_provenance(
        config, _TARGET, _STATUS, ChemblFunnelCounts(),
    ).write(out_path)
    return json.loads(out_path.read_text())


def test_provenance_echoes_the_quality_and_assay_sections(tmp_path):
    """F-29: the funnel must be reproducible from the JSON alone."""

    config = _config(
        tmp_path,
        quality={
            "exclude_invalid": True, "exclude_potential_duplicates": True,
            "require_standard_flag": False,
        },
        assay={"types": ["B", "F"], "confidence_score_min": 7},
    )
    payload = _written(tmp_path, config)
    assert payload["quality_exclude_invalid"] is True
    assert payload["quality_exclude_potential_duplicates"] is True
    assert payload["quality_require_standard_flag"] is False
    assert payload["assay_types"] == ["B", "F"]
    assert payload["assay_confidence_score_min"] == 7


def test_provenance_records_quality_switches_even_when_off_and_omits_unset_assay(tmp_path):
    payload = _written(tmp_path, _config(tmp_path))
    # False is a setting, not an absence: all three are written.
    assert payload["quality_exclude_invalid"] is False
    assert payload["quality_exclude_potential_duplicates"] is False
    assert payload["quality_require_standard_flag"] is False
    # An unset assay filter is dropped, like every other optional field.
    assert "assay_types" not in payload
    assert "assay_confidence_score_min" not in payload


def test_provenance_records_the_effective_value_of_a_disabled_section(tmp_path):
    """`enabled: false` disables the section whatever else it says, so the
    record carries what the run actually applied, not the dormant YAML."""

    config = _config(
        tmp_path,
        quality={"enabled": False, "exclude_invalid": True},
        assay={"enabled": False, "confidence_score_min": 9},
    )
    payload = _written(tmp_path, config)
    assert payload["quality_exclude_invalid"] is False
    assert "assay_confidence_score_min" not in payload


def test_provenance_records_that_the_pchembl_prefilter_ran_server_side(tmp_path):
    """F-28: ChEMBL applies pchembl_value__gte before Dock2MD sees a record,
    so the funnel cannot show what it removed; the provenance must say so."""

    config = _config(tmp_path, relation=["="], pchembl={"minimum": 5.0})
    target_record = {"pref_name": "T", "organism": "Homo sapiens", "target_type": "SINGLE PROTEIN"}
    status = {"chembl_db_version": "ChEMBL_37", "chembl_release_date": "2024-01-01"}
    provenance = capture_chembl_retrieval_provenance(
        config, target_record, status, ChemblFunnelCounts(),
    )
    out_path = tmp_path / "provenance.json"
    provenance.write(out_path)

    payload = json.loads(out_path.read_text())
    assert payload["pchembl_minimum"] == 5.0
    assert payload["pchembl_prefilter"] == PCHEMBL_PREFILTER_NOTE
    assert "server-side" in payload["pchembl_prefilter"]
    assert "'<'/'<='" in payload["pchembl_prefilter"]


def test_provenance_write_round_trips_and_drops_none(tmp_path):
    config = _config(tmp_path)
    target_record = {"pref_name": "Test Target", "organism": "Homo sapiens", "target_type": "SINGLE PROTEIN"}
    status = {"chembl_db_version": "ChEMBL_37", "chembl_release_date": "2024-01-01"}
    funnel = ChemblFunnelCounts()

    provenance = capture_chembl_retrieval_provenance(config, target_record, status, funnel)
    out_path = tmp_path / "provenance.json"
    provenance.write(out_path)

    payload = json.loads(out_path.read_text())
    assert payload["target_chembl_id"] == "CHEMBL220"
    # pchembl_minimum was never set -- dropped, not written as null.
    assert "pchembl_minimum" not in payload
    assert "pchembl_prefilter" not in payload
    assert "sdf_path" not in payload
