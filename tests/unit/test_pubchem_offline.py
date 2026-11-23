"""
Offline unit tests for pubchem_client.py: explicit-CID extraction,
the --identifier-source pubchem policy, the per-run cache, and
fetch_validated_sdf's validation logic. Network access is mocked via
monkeypatching PubChemClient._get -- no real HTTP request is ever
made by this module's tests.
"""

from __future__ import annotations

import pytest

from dock2md.exceptions import PubChemError
from dock2md.pubchem_client import (
    PubChemClient,
    PubChemLigandCache,
    extract_explicit_cid,
    resolve_identifier_as_cid,
    resolve_pubchem_sdf,
)


# ==========================================================
# extract_explicit_cid (marker required)
# ==========================================================


@pytest.mark.parametrize("filename,expected", [
    ("CID_3152.sdf", 3152),
    ("COMPOUND_CID_3152.sdf", 3152),
    ("PUBCHEM_CID_3152.sdf", 3152),
    ("PUBCHEM_3152.sdf", 3152),
    ("CID3152.sdf", 3152),  # glued form, no separator
    ("1771653_uff_E=355.78_out.pdbqt", None),  # bare numeric, no marker
    ("acid_something.sdf", None),  # "acid" must not false-positive on "cid"
])
def test_extract_explicit_cid(filename, expected):
    assert extract_explicit_cid(filename) == expected


# ==========================================================
# resolve_identifier_as_cid (--identifier-source pubchem policy)
# ==========================================================


def test_resolve_identifier_as_cid_numeric():
    assert resolve_identifier_as_cid("1771653") == 1771653


def test_resolve_identifier_as_cid_non_numeric_is_none():
    assert resolve_identifier_as_cid("CHEMBL20456") is None
    assert resolve_identifier_as_cid("aspirin") is None


# ==========================================================
# PubChemLigandCache
# ==========================================================


def test_cache_stores_and_retrieves_success():
    cache = PubChemLigandCache()
    cache.store_sdf_text(3152, "sdf-text")
    assert cache.get_sdf_text(3152) == "sdf-text"
    assert cache.get_failure(3152) is None
    assert cache.fetch_count() == 1


def test_cache_stores_and_retrieves_failure():
    cache = PubChemLigandCache()
    exc = PubChemError("boom")
    cache.store_failure(999, exc)
    assert cache.get_failure(999) is exc
    assert cache.get_sdf_text(999) is None
    assert cache.fetch_count() == 0


def test_cache_success_clears_prior_failure():
    cache = PubChemLigandCache()
    cache.store_failure(3152, PubChemError("first attempt failed"))
    cache.store_sdf_text(3152, "sdf-text")
    assert cache.get_failure(3152) is None
    assert cache.get_sdf_text(3152) == "sdf-text"


def test_resolve_pubchem_sdf_caches_across_calls(monkeypatch):
    #
    # A CID resolved twice in the same run must only hit the network
    # (client.fetch_validated_sdf) once.
    #
    client = PubChemClient()
    cache = PubChemLigandCache()
    call_count = {"n": 0}

    def fake_fetch(cid):
        call_count["n"] += 1
        return "fake-sdf-text"

    monkeypatch.setattr(client, "fetch_validated_sdf", fake_fetch)

    first = resolve_pubchem_sdf(3152, client, cache)
    second = resolve_pubchem_sdf(3152, client, cache)

    assert first == second == "fake-sdf-text"
    assert call_count["n"] == 1


def test_resolve_pubchem_sdf_does_not_retry_cached_failure(monkeypatch):
    client = PubChemClient()
    cache = PubChemLigandCache()
    call_count = {"n": 0}

    def fake_fetch(cid):
        call_count["n"] += 1
        raise PubChemError("PubChem rejected CID as invalid.")

    monkeypatch.setattr(client, "fetch_validated_sdf", fake_fetch)

    with pytest.raises(PubChemError):
        resolve_pubchem_sdf(999999999999, client, cache)

    with pytest.raises(PubChemError):
        resolve_pubchem_sdf(999999999999, client, cache)

    assert call_count["n"] == 1  # second call served from the cached failure


# ==========================================================
# fetch_validated_sdf validation logic (network mocked)
# ==========================================================


def test_fetch_validated_sdf_rejects_empty_response(monkeypatch):
    client = PubChemClient()
    monkeypatch.setattr(client, "_get", lambda url: b"")

    with pytest.raises(PubChemError, match="empty response"):
        client.fetch_validated_sdf(3152)


def test_fetch_validated_sdf_rejects_non_sdf_response(monkeypatch):
    client = PubChemClient()
    monkeypatch.setattr(client, "_get", lambda url: b"<html>not an sdf</html>")

    with pytest.raises(PubChemError, match="does not look like a valid SDF"):
        client.fetch_validated_sdf(3152)


def test_fetch_validated_sdf_rejects_cid_tag_mismatch(monkeypatch):
    #
    # A well-formed SDF whose embedded PUBCHEM_COMPOUND_CID tag
    # disagrees with the CID actually requested -- a proxy/cache
    # mismatch, never silently trusted.
    #
    mismatched_sdf = (
        "999\n  -OEChem-01010100003D\n\n"
        "  1  0  0  0  0  0  0  0  0  0999 V2000\n"
        "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "M  END\n"
        "> <PUBCHEM_COMPOUND_CID>\n5555\n\n"
        "$$$$\n"
    )
    client = PubChemClient()
    monkeypatch.setattr(client, "_get", lambda url: mismatched_sdf.encode("utf-8"))

    with pytest.raises(PubChemError, match="but CID 999 was requested"):
        client.fetch_validated_sdf(999)
