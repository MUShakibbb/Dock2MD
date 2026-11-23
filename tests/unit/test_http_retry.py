"""
Offline unit tests for http_retry.get_with_retry (DD-285): the one
bounded-backoff GET shared by ChemblClient and PubChemClient. Network
access is mocked by monkeypatching urllib.request.urlopen; no real HTTP
request is ever made.
"""

from __future__ import annotations

import http.client
import urllib.error

import pytest

from dock2md.exceptions import ChemblError, PubChemError
from dock2md.http_retry import get_with_retry
from dock2md.pubchem_client import PubChemClient


class _Response:
    def __init__(self, body: bytes = b"ok", exc: Exception | None = None):
        self._body = body
        self._exc = exc

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False

    def read(self):
        if self._exc is not None:
            raise self._exc
        return self._body


def _http_error(code: int) -> urllib.error.HTTPError:
    return urllib.error.HTTPError(url="http://x", code=code, msg="err", hdrs=None, fp=None)


@pytest.fixture
def sleeps(monkeypatch):
    recorded: list[float] = []
    monkeypatch.setattr("dock2md.http_retry.time.sleep", recorded.append)
    return recorded


def _get(**overrides):
    kwargs = dict(
        timeout=1.0, max_attempts=3, backoff_base=1.0,
        service="Svc", error_cls=ChemblError,
    )
    kwargs.update(overrides)
    return get_with_retry("http://x", **kwargs)


CONNECTION_ERRORS = [
    lambda: http.client.RemoteDisconnected("closed"),
    lambda: http.client.IncompleteRead(b"partial"),
    lambda: ConnectionResetError(104, "reset"),
    lambda: BrokenPipeError(32, "broken pipe"),
    lambda: TimeoutError("timed out"),
]


@pytest.mark.parametrize("exc_factory", CONNECTION_ERRORS)
def test_connection_error_is_retried_with_backoff_then_succeeds(monkeypatch, sleeps, exc_factory):
    calls = {"n": 0}

    def fake_urlopen(target, timeout):
        calls["n"] += 1
        if calls["n"] < 3:
            return _Response(exc=exc_factory())
        return _Response(b"body")

    monkeypatch.setattr("dock2md.http_retry.urllib.request.urlopen", fake_urlopen)
    assert _get() == b"body"
    assert calls["n"] == 3
    assert sleeps == [1.0, 2.0]


@pytest.mark.parametrize("error_cls", [ChemblError, PubChemError])
@pytest.mark.parametrize("exc_factory", CONNECTION_ERRORS)
def test_persistent_connection_error_raises_the_callers_error_class(
    monkeypatch, sleeps, exc_factory, error_cls,
):
    monkeypatch.setattr(
        "dock2md.http_retry.urllib.request.urlopen",
        lambda target, timeout: _Response(exc=exc_factory()),
    )
    with pytest.raises(error_cls) as excinfo:
        _get(error_cls=error_cls)
    message = str(excinfo.value)
    assert "Svc" in message and "http://x" in message
    assert "gave up after 3 attempt(s)" in message
    assert excinfo.value.__cause__ is not None


def test_non_retryable_http_status_is_raised_immediately(monkeypatch, sleeps):
    calls = {"n": 0}

    def fake_urlopen(target, timeout):
        calls["n"] += 1
        raise _http_error(404)

    monkeypatch.setattr("dock2md.http_retry.urllib.request.urlopen", fake_urlopen)
    with pytest.raises(urllib.error.HTTPError) as excinfo:
        _get()
    assert excinfo.value.code == 404
    assert calls["n"] == 1 and sleeps == []


def test_persistent_retryable_status_re_raises_the_http_error(monkeypatch, sleeps):
    # Callers (PubChem's 404 -> 2D fallback, both _get_json wrappers)
    # branch on the HTTPError, so exhausting retries must not wrap it.
    monkeypatch.setattr(
        "dock2md.http_retry.urllib.request.urlopen",
        lambda target, timeout: (_ for _ in ()).throw(_http_error(503)),
    )
    with pytest.raises(urllib.error.HTTPError) as excinfo:
        _get()
    assert excinfo.value.code == 503
    assert len(sleeps) == 2


def test_url_error_is_retried_then_re_raised(monkeypatch, sleeps):
    monkeypatch.setattr(
        "dock2md.http_retry.urllib.request.urlopen",
        lambda target, timeout: (_ for _ in ()).throw(urllib.error.URLError("dns")),
    )
    with pytest.raises(urllib.error.URLError):
        _get()
    assert len(sleeps) == 2


def test_headers_are_sent_only_when_given(monkeypatch, sleeps):
    seen = []

    def fake_urlopen(target, timeout):
        seen.append(target)
        return _Response()

    monkeypatch.setattr("dock2md.http_retry.urllib.request.urlopen", fake_urlopen)
    _get()
    _get(headers={"Accept": "application/json"})
    assert seen[0] == "http://x"
    assert seen[1].get_header("Accept") == "application/json"


# ---- PubChem now shares the helper (the DD-259 follow-up) -------------


def test_pubchem_client_survives_a_dropped_connection(monkeypatch, sleeps):
    calls = {"n": 0}

    def fake_urlopen(target, timeout):
        calls["n"] += 1
        if calls["n"] == 1:
            raise http.client.RemoteDisconnected("closed")
        return _Response(b"sdf-bytes")

    monkeypatch.setattr("dock2md.http_retry.urllib.request.urlopen", fake_urlopen)
    client = PubChemClient(max_attempts=3, backoff_base=0.0)
    assert client._get("http://pubchem/x") == b"sdf-bytes"
    assert calls["n"] == 2


def test_pubchem_client_final_connection_failure_is_a_pubchem_error(monkeypatch, sleeps):
    monkeypatch.setattr(
        "dock2md.http_retry.urllib.request.urlopen",
        lambda target, timeout: _Response(exc=ConnectionResetError(104, "reset")),
    )
    client = PubChemClient(max_attempts=2, backoff_base=0.0)
    with pytest.raises(PubChemError) as excinfo:
        client.fetch_sdf(3152)
    assert "PubChem" in str(excinfo.value)
    assert "gave up after 2 attempt(s)" in str(excinfo.value)


def test_pubchem_404_still_falls_back_to_2d(monkeypatch, sleeps):
    seen_urls = []

    def fake_urlopen(target, timeout):
        seen_urls.append(target)
        if "3d" in target:
            raise _http_error(404)
        return _Response(b"2d-sdf")

    monkeypatch.setattr("dock2md.http_retry.urllib.request.urlopen", fake_urlopen)
    client = PubChemClient(max_attempts=3, backoff_base=0.0)
    text, record_type = client.fetch_sdf(3152)
    assert (text, record_type) == ("2d-sdf", "2d")
    assert len(seen_urls) == 2
