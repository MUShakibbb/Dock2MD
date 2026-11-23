"""
Real, live ChEMBL integration test (DD-161).

Marked `@pytest.mark.network` -- never part of the default suite
(`pytest -m "not slow"` alone does NOT exclude it; `tests/conftest.py`'s
`pytest_collection_modifyitems` hook skips every `network`-marked test
unless `--run-network` is explicitly passed). Run explicitly:

    pytest tests/integration/test_chembl_live.py -m network --run-network

Deliberately retrieves a VERY SMALL, bounded number of records (5
activities via an explicit small page_size, never the target's full
activity set -- CHEMBL220/AChE alone has thousands) -- this is meant
to catch a real API/schema drift (a field renamed, a status endpoint
shape change, a target_type/organism value no longer matching), not to
exercise volume or performance.

Target: CHEMBL220 (Acetylcholinesterase, Homo sapiens, SINGLE PROTEIN)
-- a long-stable, well-known ChEMBL target chosen specifically so its
own identity fields (organism/target_type/pref_name) are independently
verifiable and unlikely to ever change.
"""

from __future__ import annotations

import itertools

import pytest

from dock2md.chembl_client import ChemblClient

pytestmark = pytest.mark.network


def test_live_chembl_status_reports_a_release():
    client = ChemblClient()
    status = client.fetch_status()
    assert status.get("chembl_db_version", "").startswith("ChEMBL_")
    assert status.get("chembl_release_date")


def test_live_chembl_target_identity_matches_known_facts():
    client = ChemblClient()
    target = client.fetch_target("CHEMBL220")
    assert target["target_chembl_id"] == "CHEMBL220"
    assert target["organism"] == "Homo sapiens"
    assert target["target_type"] == "SINGLE PROTEIN"
    assert "acetylcholinesterase" in target["pref_name"].lower()


def test_live_chembl_bounded_activity_pull_and_structures():
    client = ChemblClient()
    activities = list(itertools.islice(
        client.iter_activities("CHEMBL220", page_size=5), 5,
    ))
    assert 1 <= len(activities) <= 5
    for record in activities:
        assert record["target_chembl_id"] == "CHEMBL220"
        # Every real activity record ChEMBL returns carries these --
        # confirms no schema drift against the fields chembl_curation.py
        # reads (standard_type/relation/value/units are the ones this
        # feature's eligibility rule depends on).
        assert "molecule_chembl_id" in record
        assert "standard_type" in record

    molecule_ids = sorted({a["molecule_chembl_id"] for a in activities if a.get("molecule_chembl_id")})
    structures = client.fetch_molecules(molecule_ids)
    assert set(structures) == set(molecule_ids)
