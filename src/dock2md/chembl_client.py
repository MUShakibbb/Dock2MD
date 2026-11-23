"""
chembl_client.py

Stdlib-only REST client for the ChEMBL/EBI Data Web Services
(https://www.ebi.ac.uk/chembl/api/data/), backing DD-161's `dock2md
chembl retrieve`/`dock2md chembl resolve-target`.

Shares `http_retry.get_with_retry` with `pubchem_client.py` (bounded
exponential backoff on transient failures only -- HTTP 429/500/502/503/
504, `URLError` and dropped connections; immediate raise on every other
status) rather than depending on the official
`chembl_webresource_client` package. That package pulls in `requests`,
`requests-cache`, and `easydict` as mandatory dependencies and, more
importantly, defaults to a local SQLite response cache that can
silently serve stale data across runs unless explicitly disabled --
a reproducibility risk DD-161 rejected on inspection, not merely on
dependency-count grounds (see docs/DESIGN_DECISIONS.md DD-161).

No async/concurrency, same rationale as PubChemClient: a single
sequential client is the service-safe default, and ChEMBL's own docs
publish no numeric rate limit to design a concurrency budget against.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import json
import logging
import time  # noqa: F401 -- tests patch `dock2md.chembl_client.time.sleep`
import urllib.error
import urllib.parse
import urllib.request  # noqa: F401 -- tests patch `...urllib.request.urlopen`
from typing import Any, Iterator, Optional, Sequence

from .exceptions import ChemblError
from .http_retry import (
    RETRYABLE_CONNECTION_ERRORS,
    RETRYABLE_HTTP_STATUSES,
    get_with_retry,
)

logger = logging.getLogger(__name__)


CHEMBL_API_BASE = "https://www.ebi.ac.uk/chembl/api/data"

# Kept under their DD-259 names; the definitions live in `http_retry`,
# shared with `pubchem_client`.
_RETRYABLE_HTTP_STATUSES = RETRYABLE_HTTP_STATUSES
_RETRYABLE_CONNECTION_ERRORS = RETRYABLE_CONNECTION_ERRORS

# ChEMBL's own default page size is 20 (confirmed against the live
# /activity endpoint); this is Dock2MD's own conservative page-size
# cap for the retrieval loop, not something ChEMBL requires -- no
# documented hard maximum exists, so a deliberately bounded value is
# used instead of guessing at an unpublished ceiling.
DEFAULT_PAGE_SIZE = 500

# Hard ceiling on total activity records retrieved for one target in
# one `chembl retrieve` run, independent of `page_size`. Exists so a
# misconfigured/very broad query (e.g. no activity-type filter on a
# heavily-studied target) fails loudly with a clear message rather
# than paginating indefinitely against a live service.
DEFAULT_MAX_RECORDS = 200_000


class ChemblClient:
    """
    Sequential, retrying REST client for one ChEMBL Data Web Services
    base URL. Every method returns already-`json.loads`-decoded
    Python data (dict/list) -- callers never see raw response bytes.
    """

    def __init__(
        self,
        base_url: str = CHEMBL_API_BASE,
        timeout: float = 30.0,
        max_attempts: int = 3,
        backoff_base: float = 1.0,
    ):
        self.base_url = base_url.rstrip("/")
        self.timeout = timeout
        self.max_attempts = max_attempts
        self.backoff_base = backoff_base

    # ------------------------------------------------------

    def _get(self, url: str) -> bytes:
        """
        `http_retry.get_with_retry` -- bounded exponential backoff on
        429/5xx/`URLError` and on dropped connections (DD-259), immediate
        raise on every other status. A connection failure that outlasts
        the attempts raises `ChemblError`, never a raw traceback.
        """

        return get_with_retry(
            url,
            timeout=self.timeout,
            max_attempts=self.max_attempts,
            backoff_base=self.backoff_base,
            service="ChEMBL",
            error_cls=ChemblError,
            headers={"Accept": "application/json"},
        )

    # ------------------------------------------------------

    def _get_json(self, url: str) -> Any:
        try:
            data = self._get(url)
        except urllib.error.HTTPError as exc:
            raise ChemblError(
                f"ChEMBL request failed: HTTP {exc.code} for {url}."
            ) from exc
        except urllib.error.URLError as exc:
            raise ChemblError(
                f"Network error contacting ChEMBL for {url}: {exc.reason}."
            ) from exc

        try:
            return json.loads(data.decode("utf-8"))
        except (UnicodeDecodeError, json.JSONDecodeError) as exc:
            raise ChemblError(
                f"ChEMBL returned a response that could not be parsed as JSON ({url})."
            ) from exc

    def _build_url(self, path: str, params: dict) -> str:
        query = urllib.parse.urlencode(params, doseq=True)
        return f"{self.base_url}/{path.lstrip('/')}?{query}"

    # ------------------------------------------------------
    # /status -- ChEMBL release/version, for provenance (DD-161).
    # ------------------------------------------------------

    def fetch_status(self) -> dict:
        """
        Live `chembl_db_version`/`chembl_release_date`, captured once
        per `chembl retrieve` run as the provenance anchor for "which
        ChEMBL snapshot did this dataset come from" -- ChEMBL's REST
        API has no way to pin a query to a past release, so this
        records what the query actually ran against rather than what
        the user requested.
        """

        return self._get_json(self._build_url("status.json", {}))

    # ------------------------------------------------------
    # Target lookup.
    # ------------------------------------------------------

    def fetch_target(self, target_chembl_id: str) -> dict:
        """
        Fetch exactly one target record by its `target_chembl_id`.
        Raises `ChemblError` if the ID does not exist (HTTP 404) --
        never silently returns an empty/placeholder target.
        """

        url = self._build_url(f"target/{target_chembl_id}.json", {})
        try:
            return self._get_json(url)
        except ChemblError:
            raise
        except Exception as exc:  # pragma: no cover - defensive
            raise ChemblError(f"Could not fetch target '{target_chembl_id}'.") from exc

    def search_targets_by_uniprot(self, accession: str) -> list[dict]:
        """
        Candidate targets for one UniProt accession
        (`target_components__accession=<accession>`), for `dock2md
        chembl resolve-target` only -- this is read-only and
        deliberately never resolves ambiguity itself (DD-161): a
        UniProt accession can back several target records (a single
        protein, a protein complex it participates in, a family), and
        picking one automatically risks silently retrieving the wrong
        target's activity data. Callers must read `target_chembl_id`
        off the returned candidate they intend and write it into
        `chembl.yaml` explicitly.
        """

        url = self._build_url(
            "target.json",
            {"target_components__accession": accession, "limit": 50},
        )
        payload = self._get_json(url)
        return payload.get("targets", [])

    # ------------------------------------------------------
    # Molecule structures (batched -- the activity endpoint carries
    # no structure fields of its own).
    # ------------------------------------------------------

    def fetch_molecules(
        self, molecule_chembl_ids: Sequence[str], batch_size: int = 50,
    ) -> dict[str, Optional[str]]:
        """
        Batched `molecule_chembl_id -> canonical_smiles` lookup via
        `molecule.json?molecule_chembl_id__in=...`. A molecule that
        ChEMBL has no usable structure for (documented caveat: some
        metal-containing/mixture/biotherapeutic records have
        `structure_type` other than 'MOL', or a null
        `molecule_structures`) maps to `None`, never omitted from the
        returned dict -- callers must be able to tell "no structure"
        apart from "not looked up at all".
        """

        unique_ids = list(dict.fromkeys(molecule_chembl_ids))
        result: dict[str, Optional[str]] = {mol_id: None for mol_id in unique_ids}

        for start in range(0, len(unique_ids), batch_size):
            batch = unique_ids[start:start + batch_size]
            url = self._build_url(
                "molecule.json",
                {
                    "molecule_chembl_id__in": ",".join(batch),
                    "limit": max(batch_size, len(batch)),
                    "only": "molecule_chembl_id,molecule_structures",
                },
            )
            while url:
                payload = self._get_json(url)
                for molecule in payload.get("molecules", []):
                    mol_id = molecule.get("molecule_chembl_id")
                    structures = molecule.get("molecule_structures") or {}
                    smiles = structures.get("canonical_smiles")
                    if mol_id is not None:
                        result[mol_id] = smiles
                next_path = (payload.get("page_meta") or {}).get("next")
                url = urllib.parse.urljoin(self.base_url, next_path) if next_path else None

        return result

    # ------------------------------------------------------
    # Assay confidence scores (batched -- the activity endpoint carries
    # no `confidence_score` field of its own; DD-162).
    # ------------------------------------------------------

    def fetch_assays(
        self, assay_chembl_ids: Sequence[str], batch_size: int = 50,
    ) -> dict[str, Optional[float]]:
        """
        Batched `assay_chembl_id -> confidence_score` lookup via
        `assay.json?assay_chembl_id__in=...`, same shape as
        `fetch_molecules`. Only ever called when a `chembl.yaml`
        configures `assay.confidence_score_min` -- DD-162's own
        network-politeness rule: no extra `/assay` fetch happens for a
        run that never asked for confidence-score filtering. An assay
        ChEMBL has no `confidence_score` for maps to `None`, never
        omitted from the returned dict.
        """

        unique_ids = list(dict.fromkeys(assay_chembl_ids))
        result: dict[str, Optional[float]] = {assay_id: None for assay_id in unique_ids}

        for start in range(0, len(unique_ids), batch_size):
            batch = unique_ids[start:start + batch_size]
            url = self._build_url(
                "assay.json",
                {
                    "assay_chembl_id__in": ",".join(batch),
                    "limit": max(batch_size, len(batch)),
                    "only": "assay_chembl_id,confidence_score",
                },
            )
            while url:
                payload = self._get_json(url)
                for assay in payload.get("assays", []):
                    assay_id = assay.get("assay_chembl_id")
                    confidence_score = assay.get("confidence_score")
                    if assay_id is not None:
                        result[assay_id] = (
                            float(confidence_score) if confidence_score is not None else None
                        )
                next_path = (payload.get("page_meta") or {}).get("next")
                url = urllib.parse.urljoin(self.base_url, next_path) if next_path else None

        return result

    # ------------------------------------------------------
    # Activity retrieval (paginated).
    # ------------------------------------------------------

    def iter_activities(
        self,
        target_chembl_id: str,
        *,
        page_size: int = DEFAULT_PAGE_SIZE,
        max_records: int = DEFAULT_MAX_RECORDS,
        standard_types: Optional[Sequence[str]] = None,
        standard_relations: Optional[Sequence[str]] = None,
        pchembl_minimum: Optional[float] = None,
    ) -> Iterator[dict]:
        """
        Yield every activity record for one target, following ChEMBL's
        own `page_meta.next` URL rather than computing offsets by
        hand -- the documented, forward-compatible pagination contract
        (limit/offset is the mechanism; `next` is the contract this
        client actually follows). `order_by=activity_id` makes
        iteration order deterministic across runs against the same
        release, which repeated-offset pagination without an explicit
        order does not guarantee.

        `standard_types`/`standard_relations`/`pchembl_minimum` are an
        OPTIONAL, purely network-politeness pre-filter -- "don't hammer
        the ChEMBL service" (DD-161). They apply the exact same
        predicate `chembl_curation.evaluate_activity_record` re-checks
        client-side (identical membership sets / `>=` comparison), so
        this can only reduce transferred records, never silently admit
        or exclude anything the client-side eligibility rule wouldn't
        have decided identically on its own -- passing none of them
        (the default) yields every activity for the target, unfiltered,
        exactly as before this parameter existed.

        Raises `ChemblError` if `max_records` would be exceeded --
        loudly, rather than silently truncating a caller's dataset
        without telling them evidence is missing.
        """

        params = {
            "target_chembl_id": target_chembl_id,
            "limit": page_size,
            "order_by": "activity_id",
        }
        if standard_types:
            params["standard_type__in"] = ",".join(standard_types)
        if standard_relations:
            params["standard_relation__in"] = ",".join(standard_relations)
        if pchembl_minimum is not None:
            params["pchembl_value__gte"] = pchembl_minimum

        url = self._build_url("activity.json", params)
        yielded = 0
        page = 0

        while url:
            try:
                payload = self._get_json(url)
            except ChemblError as exc:
                if page == 0:
                    raise
                # A run that dies at minute 9 discards everything: say how
                # far it got, and what shortens the next attempt (DD-259).
                raise ChemblError(
                    f"ChEMBL activity retrieval for '{target_chembl_id}' stopped "
                    f"after {page} page(s) / {yielded} record(s); nothing was "
                    f"written. {exc} Re-run; for a heavily studied target set "
                    "activity.pchembl.minimum, which ChEMBL applies server-side "
                    "and which shortens the download."
                ) from exc
            activities = payload.get("activities", [])
            page += 1
            # One line per page: a heavily studied target takes minutes
            # to page through, and silence reads as a hang (DD-259).
            logger.info(
                "ChEMBL activities for '%s': page %d fetched, %d record(s) so far.",
                target_chembl_id, page, yielded + len(activities),
            )
            for record in activities:
                if yielded >= max_records:
                    raise ChemblError(
                        f"ChEMBL query for target '{target_chembl_id}' exceeded "
                        f"the {max_records}-record retrieval cap. Narrow the "
                        "query (activity.types, assay filters) or raise the cap "
                        "explicitly."
                    )
                yield record
                yielded += 1

            next_path = (payload.get("page_meta") or {}).get("next")
            if not next_path:
                url = None
            else:
                # `next_path` is an absolute path (e.g.
                # "/chembl/api/data/activity.json?limit=500&offset=500")
                # -- urljoin against `self.base_url` supplies the
                # scheme+host and takes the path/query as-is, exactly
                # ChEMBL's documented contract for following `next`.
                url = urllib.parse.urljoin(self.base_url, next_path)

        logger.info(
            "Retrieved %d activity record(s) for target '%s'.",
            yielded, target_chembl_id,
        )
