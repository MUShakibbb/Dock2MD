"""
Offline unit tests for chembl_client.py (DD-161): retry/backoff
discipline, pagination via page_meta.next, the max_records cap, and
batched molecule-structure lookup. Network access is mocked via
monkeypatching ChemblClient._get/_get_json -- no real HTTP request is
ever made by this module's tests (mirrors test_pubchem_offline.py's
own convention).
"""

from __future__ import annotations

import json
import urllib.error

import pytest

from dock2md.chembl_client import ChemblClient
from dock2md.exceptions import ChemblError


@pytest.fixture(autouse=True)
def _no_real_sleep(monkeypatch):
    monkeypatch.setattr("dock2md.chembl_client.time.sleep", lambda _seconds: None)


def _http_error(code: int) -> urllib.error.HTTPError:
    return urllib.error.HTTPError(url="http://x", code=code, msg="err", hdrs=None, fp=None)


# ==========================================================
# _get retry/backoff discipline
# ==========================================================


def test_get_retries_on_retryable_status_then_succeeds(monkeypatch):
    client = ChemblClient(max_attempts=3, backoff_base=0.0)
    attempts = {"n": 0}

    class FakeResponse:
        def __enter__(self):
            return self
        def __exit__(self, *a):
            return False
        def read(self):
            return b"ok"

    def fake_urlopen(request, timeout):
        attempts["n"] += 1
        if attempts["n"] < 3:
            raise _http_error(503)
        return FakeResponse()

    monkeypatch.setattr("dock2md.chembl_client.urllib.request.urlopen", fake_urlopen)
    result = client._get("http://x")
    assert result == b"ok"
    assert attempts["n"] == 3


def test_get_raises_immediately_on_non_retryable_status(monkeypatch):
    client = ChemblClient(max_attempts=3, backoff_base=0.0)
    attempts = {"n": 0}

    def fake_urlopen(request, timeout):
        attempts["n"] += 1
        raise _http_error(404)

    monkeypatch.setattr("dock2md.chembl_client.urllib.request.urlopen", fake_urlopen)
    with pytest.raises(urllib.error.HTTPError) as excinfo:
        client._get("http://x")
    assert excinfo.value.code == 404
    assert attempts["n"] == 1  # never retried


def test_get_json_wraps_http_error_as_chembl_error(monkeypatch):
    client = ChemblClient(max_attempts=1)

    def fake_urlopen(request, timeout):
        raise _http_error(404)

    monkeypatch.setattr("dock2md.chembl_client.urllib.request.urlopen", fake_urlopen)
    with pytest.raises(ChemblError):
        client._get_json("http://x")


# ==========================================================
# Pagination (iter_activities)
# ==========================================================


def test_iter_activities_follows_next_url(monkeypatch):
    client = ChemblClient()
    pages = [
        {"activities": [{"activity_id": 1}, {"activity_id": 2}],
         "page_meta": {"next": "/chembl/api/data/activity.json?limit=2&offset=2"}},
        {"activities": [{"activity_id": 3}], "page_meta": {"next": None}},
    ]
    call_count = {"n": 0}

    def fake_get_json(url):
        page = pages[call_count["n"]]
        call_count["n"] += 1
        return page

    monkeypatch.setattr(client, "_get_json", fake_get_json)
    activities = list(client.iter_activities("CHEMBL220"))
    assert [a["activity_id"] for a in activities] == [1, 2, 3]
    assert call_count["n"] == 2


def test_iter_activities_applies_optional_server_side_prefilter(monkeypatch):
    client = ChemblClient()
    captured_url = {}

    def fake_get_json(url):
        captured_url["url"] = url
        return {"activities": [], "page_meta": {"next": None}}

    monkeypatch.setattr(client, "_get_json", fake_get_json)
    list(client.iter_activities(
        "CHEMBL220", standard_types=["IC50", "Ki"],
        standard_relations=["<", "<="], pchembl_minimum=6.0,
    ))
    url = captured_url["url"]
    assert "standard_type__in=IC50%2CKi" in url
    assert "pchembl_value__gte=6.0" in url


def test_iter_activities_omits_prefilter_params_when_not_given(monkeypatch):
    client = ChemblClient()
    captured_url = {}

    def fake_get_json(url):
        captured_url["url"] = url
        return {"activities": [], "page_meta": {"next": None}}

    monkeypatch.setattr(client, "_get_json", fake_get_json)
    list(client.iter_activities("CHEMBL220"))
    url = captured_url["url"]
    assert "standard_type__in" not in url
    assert "pchembl_value__gte" not in url


def test_iter_activities_respects_max_records_cap(monkeypatch):
    client = ChemblClient()
    page = {"activities": [{"activity_id": i} for i in range(5)], "page_meta": {"next": None}}
    monkeypatch.setattr(client, "_get_json", lambda url: page)

    with pytest.raises(ChemblError, match="exceeded"):
        list(client.iter_activities("CHEMBL220", max_records=3))


# ==========================================================
# fetch_molecules (batched structure lookup)
# ==========================================================


def test_fetch_molecules_maps_ids_to_smiles(monkeypatch):
    client = ChemblClient()

    def fake_get_json(url):
        assert "molecule_chembl_id__in" in url
        return {
            "molecules": [
                {"molecule_chembl_id": "CHEMBL1", "molecule_structures": {"canonical_smiles": "C"}},
                {"molecule_chembl_id": "CHEMBL2", "molecule_structures": None},
            ],
            "page_meta": {"next": None},
        }

    monkeypatch.setattr(client, "_get_json", fake_get_json)
    result = client.fetch_molecules(["CHEMBL1", "CHEMBL2", "CHEMBL3"])
    assert result == {"CHEMBL1": "C", "CHEMBL2": None, "CHEMBL3": None}


def test_fetch_molecules_deduplicates_input_ids(monkeypatch):
    client = ChemblClient()
    seen_batches = []

    def fake_get_json(url):
        seen_batches.append(url)
        return {"molecules": [], "page_meta": {"next": None}}

    monkeypatch.setattr(client, "_get_json", fake_get_json)
    client.fetch_molecules(["CHEMBL1", "CHEMBL1", "CHEMBL2"], batch_size=50)
    assert len(seen_batches) == 1
    assert "CHEMBL1%2CCHEMBL1" not in seen_batches[0]


# ==========================================================
# fetch_assays (DD-162: batched confidence-score lookup)
# ==========================================================


def test_fetch_assays_maps_ids_to_confidence_scores(monkeypatch):
    client = ChemblClient()

    def fake_get_json(url):
        assert "assay_chembl_id__in" in url
        return {
            "assays": [
                {"assay_chembl_id": "CHEMBL_ASSAY1", "confidence_score": 9},
                {"assay_chembl_id": "CHEMBL_ASSAY2", "confidence_score": None},
            ],
            "page_meta": {"next": None},
        }

    monkeypatch.setattr(client, "_get_json", fake_get_json)
    result = client.fetch_assays(["CHEMBL_ASSAY1", "CHEMBL_ASSAY2", "CHEMBL_ASSAY3"])
    assert result == {"CHEMBL_ASSAY1": 9.0, "CHEMBL_ASSAY2": None, "CHEMBL_ASSAY3": None}


def test_fetch_assays_deduplicates_input_ids(monkeypatch):
    client = ChemblClient()
    seen_batches = []

    def fake_get_json(url):
        seen_batches.append(url)
        return {"assays": [], "page_meta": {"next": None}}

    monkeypatch.setattr(client, "_get_json", fake_get_json)
    client.fetch_assays(["CHEMBL_ASSAY1", "CHEMBL_ASSAY1", "CHEMBL_ASSAY2"], batch_size=50)
    assert len(seen_batches) == 1


# ==========================================================
# fetch_status / fetch_target
# ==========================================================


def test_fetch_status_returns_release_fields(monkeypatch):
    client = ChemblClient()
    monkeypatch.setattr(
        client, "_get_json",
        lambda url: {"chembl_db_version": "ChEMBL_37", "chembl_release_date": "2024-01-01"},
    )
    status = client.fetch_status()
    assert status["chembl_db_version"] == "ChEMBL_37"


def test_fetch_target_returns_record(monkeypatch):
    client = ChemblClient()
    monkeypatch.setattr(client, "_get_json", lambda url: {"target_chembl_id": "CHEMBL220"})
    target = client.fetch_target("CHEMBL220")
    assert target["target_chembl_id"] == "CHEMBL220"


# ==========================================================
# Connection-level failures (DD-259, colab FINDINGS F-25)
# ==========================================================


class _JsonResponse:
    def __init__(self, payload):
        self._body = json.dumps(payload).encode("utf-8")

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False

    def read(self):
        return self._body


class _DisconnectingResponse:
    """Response whose body read dies the way a dropped keep-alive does."""

    def __init__(self, exc):
        self._exc = exc

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False

    def read(self):
        raise self._exc


def test_iter_activities_survives_single_mid_pagination_disconnect(monkeypatch, caplog):
    import http.client
    import logging

    client = ChemblClient(max_attempts=3, backoff_base=0.0)
    pages = [
        {"activities": [{"activity_id": 1}, {"activity_id": 2}],
         "page_meta": {"next": "/chembl/api/data/activity.json?limit=2&offset=2"}},
        {"activities": [{"activity_id": 3}, {"activity_id": 4}],
         "page_meta": {"next": "/chembl/api/data/activity.json?limit=2&offset=4"}},
        {"activities": [{"activity_id": 5}], "page_meta": {"next": None}},
    ]
    calls = {"n": 0}
    sleeps = []

    def fake_urlopen(request, timeout):
        calls["n"] += 1
        if calls["n"] == 2:
            # Page 2's first attempt: urlopen itself dies.
            raise http.client.RemoteDisconnected(
                "Remote end closed connection without response"
            )
        if calls["n"] == 4:
            # Page 3's first attempt: the body read dies.
            return _DisconnectingResponse(ConnectionResetError(104, "reset"))
        page_index = {1: 0, 3: 1, 5: 2}[calls["n"]]
        return _JsonResponse(pages[page_index])

    monkeypatch.setattr("dock2md.chembl_client.urllib.request.urlopen", fake_urlopen)
    monkeypatch.setattr("dock2md.chembl_client.time.sleep", sleeps.append)

    with caplog.at_level(logging.INFO, logger="dock2md.chembl_client"):
        activities = list(client.iter_activities("CHEMBL220"))

    assert [a["activity_id"] for a in activities] == [1, 2, 3, 4, 5]
    assert calls["n"] == 5
    assert len(sleeps) == 2
    messages = [r.getMessage() for r in caplog.records]
    assert sum("retrying" in m for m in messages) == 2
    assert any("page 3 fetched, 5 record(s) so far" in m for m in messages)


@pytest.mark.parametrize("exc_factory", [
    lambda: __import__("http.client").client.RemoteDisconnected("closed"),
    lambda: __import__("http.client").client.IncompleteRead(b"partial"),
    lambda: ConnectionResetError(104, "reset"),
    lambda: TimeoutError("timed out"),
])
def test_get_json_always_failing_connection_raises_chembl_error(monkeypatch, exc_factory):
    client = ChemblClient(max_attempts=3, backoff_base=0.0)
    calls = {"n": 0}
    sleeps = []

    def fake_urlopen(request, timeout):
        calls["n"] += 1
        return _DisconnectingResponse(exc_factory())

    monkeypatch.setattr("dock2md.chembl_client.urllib.request.urlopen", fake_urlopen)
    monkeypatch.setattr("dock2md.chembl_client.time.sleep", sleeps.append)

    with pytest.raises(ChemblError) as excinfo:
        client._get_json("http://x/activity.json")

    assert calls["n"] == 3
    assert len(sleeps) == 2
    message = str(excinfo.value)
    assert "http://x/activity.json" in message
    assert "3 attempt(s)" in message


def test_iter_activities_failure_after_first_page_reports_how_far_it_got(monkeypatch):
    # A run that dies mid-download must say how much it had, and what
    # shortens the retry -- not leave the user guessing (DD-285).
    import http.client

    client = ChemblClient(max_attempts=2, backoff_base=0.0)
    calls = {"n": 0}

    def fake_urlopen(request, timeout):
        calls["n"] += 1
        if calls["n"] == 1:
            return _JsonResponse({
                "activities": [{"activity_id": 1}, {"activity_id": 2}],
                "page_meta": {"next": "/chembl/api/data/activity.json?limit=2&offset=2"},
            })
        raise http.client.RemoteDisconnected("closed")

    monkeypatch.setattr("dock2md.chembl_client.urllib.request.urlopen", fake_urlopen)

    seen = []
    with pytest.raises(ChemblError) as excinfo:
        for record in client.iter_activities("CHEMBL220"):
            seen.append(record["activity_id"])

    message = str(excinfo.value)
    assert seen == [1, 2]
    assert "stopped after 1 page(s) / 2 record(s)" in message
    assert "nothing was written" in message
    assert "activity.pchembl.minimum" in message


def test_iter_activities_first_page_failure_keeps_the_plain_message(monkeypatch):
    client = ChemblClient(max_attempts=2, backoff_base=0.0)

    def fake_urlopen(request, timeout):
        raise ConnectionResetError(104, "reset")

    monkeypatch.setattr("dock2md.chembl_client.urllib.request.urlopen", fake_urlopen)

    with pytest.raises(ChemblError) as excinfo:
        list(client.iter_activities("CHEMBL220"))
    assert "stopped after" not in str(excinfo.value)
    assert "gave up after 2 attempt(s)" in str(excinfo.value)
