"""
http_retry.py

The one bounded-backoff GET shared by `chembl_client.ChemblClient` and
`pubchem_client.PubChemClient`. Stdlib only.

Both clients used to carry their own copy of this loop, and the copies
drifted: DD-259 taught ChEMBL's to survive a dropped connection while
PubChem's kept the gap. Extracting one helper means the next fix reaches
both.

Retry policy
------------
* HTTP 429/500/502/503/504 -> bounded exponential backoff, then the
  original `urllib.error.HTTPError` is re-raised (callers branch on
  `exc.code`, e.g. PubChem's 404 -> 2D fallback).
* `urllib.error.URLError` -> the same backoff, then re-raised.
* A connection dropped while `urlopen` waits for the status line or while
  `response.read()` streams the body (`RETRYABLE_CONNECTION_ERRORS`) ->
  the same backoff, then `error_cls` (never a raw traceback).
* Every other status -> raised immediately, never retried.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import http.client
import logging
import socket
import time
import urllib.error
import urllib.request
from typing import Optional

logger = logging.getLogger(__name__)


# Server-side/transient HTTP statuses worth a bounded retry with
# backoff. Anything else (400 bad request, 404 not found, ...) is a
# permanent client-side outcome and is never retried.
RETRYABLE_HTTP_STATUSES = frozenset({429, 500, 502, 503, 504})

# Connection-level failures that can surface during `urlopen` or while
# reading the body, OUTSIDE urllib's own `URLError` wrapping (DD-259):
# a server that drops a keep-alive connection mid-pagination raises
# `RemoteDisconnected` (a `ConnectionResetError`), a truncated body
# raises `IncompleteRead`, and a read that stalls past `timeout` raises
# a bare `socket.timeout`. Each is as transient as an HTTP 503.
RETRYABLE_CONNECTION_ERRORS = (
    http.client.RemoteDisconnected,
    http.client.IncompleteRead,
    ConnectionError,
    TimeoutError,
    socket.timeout,
)


def get_with_retry(
    url: str,
    *,
    timeout: float,
    max_attempts: int,
    backoff_base: float,
    service: str,
    error_cls: type[Exception],
    headers: Optional[dict[str, str]] = None,
) -> bytes:
    """
    GET `url` and return the body, retrying transient failures.

    `service` ("ChEMBL", "PubChem") only labels log lines and the final
    message. `error_cls` is raised, chained from the original exception,
    when a connection-level failure outlasts `max_attempts`; its message
    names the URL, the exception type and the attempt count.
    """

    last_exc: Optional[Exception] = None

    for attempt in range(1, max_attempts + 1):
        try:
            if headers:
                target = urllib.request.Request(url, headers=headers)
            else:
                target = url
            with urllib.request.urlopen(target, timeout=timeout) as response:
                return response.read()

        except urllib.error.HTTPError as exc:
            if exc.code in RETRYABLE_HTTP_STATUSES and attempt < max_attempts:
                delay = backoff_base * (2 ** (attempt - 1))
                logger.warning(
                    "%s HTTP %d on attempt %d/%d (%s); retrying in %.1fs.",
                    service, exc.code, attempt, max_attempts, url, delay,
                )
                time.sleep(delay)
                last_exc = exc
                continue
            raise

        except urllib.error.URLError as exc:
            if attempt < max_attempts:
                delay = backoff_base * (2 ** (attempt - 1))
                logger.warning(
                    "%s network error on attempt %d/%d (%s): %s; "
                    "retrying in %.1fs.",
                    service, attempt, max_attempts, url, exc.reason, delay,
                )
                time.sleep(delay)
                last_exc = exc
                continue
            raise

        except RETRYABLE_CONNECTION_ERRORS as exc:
            if attempt < max_attempts:
                delay = backoff_base * (2 ** (attempt - 1))
                logger.warning(
                    "%s network error on attempt %d/%d (%s): %s: %s; "
                    "retrying in %.1fs.",
                    service, attempt, max_attempts, url,
                    type(exc).__name__, exc, delay,
                )
                time.sleep(delay)
                last_exc = exc
                continue
            raise error_cls(
                f"Network error contacting {service} for {url}: "
                f"{type(exc).__name__}: {exc} (gave up after "
                f"{max_attempts} attempt(s))."
            ) from exc

    raise last_exc  # pragma: no cover -- loop always returns or raises above
