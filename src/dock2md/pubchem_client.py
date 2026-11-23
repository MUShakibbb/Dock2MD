"""
pubchem_client.py

PubChem PUG REST retrieval and CID resolution for Dock2MD's
`interactions` subsystem.

Kept entirely separate from PLIPRunner, PLIP normalization, and the
reconstruction chemistry (AtomMapper/CoordinateTransfer/HydrogenOptimizer/
BondOrderPreserver are never touched or imported here). This module's
only job is to produce a validated reference-ligand SDF for a given
CID -- topology only (elements, connectivity, bond orders, formal
charge, hydrogen placement). Docked heavy-atom coordinates always come
from the docking pose via the existing, unmodified CoordinateTransfer;
PubChem's own coordinates are never used for the final geometry.

Endpoint
--------
https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/<cid>/SDF?record_type=3d

Verified live (this session): CID 3152's PubChem 2D record is missing
a defined stereocenter that both the local reference fixture and
PubChem's 3D record carry (RDKit canonical SMILES differ only in that
respect; atom/bond/heavy-atom counts and formal charge are identical
across 2D/3D/local). 3D is therefore requested first; 2D is used only
as an explicit, logged fallback when PubChem has no 3D conformer for
that CID (HTTP 404) -- confirmed as a real, reachable case (e.g. CID
5360545, Fe3+, has no 3D record).

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import logging
import re
import tempfile
import urllib.error
from pathlib import Path
from typing import Optional

from .exceptions import PubChemError
from .http_retry import RETRYABLE_HTTP_STATUSES, get_with_retry
from .parser import LigandParser

logger = logging.getLogger(__name__)


PUBCHEM_SDF_URL = (
    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/SDF"
    "?record_type={record_type}"
)

# Retry policy lives in `http_retry`, shared with `chembl_client`.
_RETRYABLE_HTTP_STATUSES = RETRYABLE_HTTP_STATUSES


# ==========================================================
# Explicit CID Extraction (filename -> Optional[int])
# ==========================================================


# Glued forms, where the marker and the digits are one token once
# split on non-alphanumeric separators (e.g. "CID3152" has no
# separator to split on at all).
_GLUED_CID_PATTERNS = (
    re.compile(r"^pubchemcid(\d+)$"),
    re.compile(r"^compoundcid(\d+)$"),
    re.compile(r"^pubchem(\d+)$"),
    re.compile(r"^cid(\d+)$"),
)

# Separated forms: these exact marker-token sequences immediately
# preceding a purely-numeric token. Longer/more specific sequences are
# listed first only for readability -- matching stops at the first
# hit for a given digit token regardless of order.
_MARKER_TOKEN_SEQUENCES = (
    ("pubchem", "cid"),
    ("compound", "cid"),
    ("cid",),
    ("pubchem",),
)


def extract_explicit_cid(filename: str | Path) -> Optional[int]:
    """
    Extract a PubChem CID only from an explicit, unambiguous marker in
    the filename: 'CID_<n>', 'COMPOUND_CID_<n>', 'PUBCHEM_CID_<n>',
    'PUBCHEM_<n>' (any separator, or none, case-insensitive).

    A bare numeric filename with no such marker -- e.g.
    '1771653_uff_E=355.78_out.pdbqt' -- returns None. Digits alone are
    never assumed to be a PubChem CID here; that looser policy belongs
    to `--identifier-source pubchem` (see resolve_identifier_as_cid
    below), not this function.

    Tokenizes the same way `IdentifierResolver` already does (split on
    non-alphanumeric runs) specifically to avoid a false positive like
    "acid" containing the substring "cid".
    """

    stem = Path(filename).stem.lower()
    tokens = [t for t in re.split(r"[^a-z0-9]+", stem) if t]

    for token in tokens:
        for pattern in _GLUED_CID_PATTERNS:
            match = pattern.match(token)
            if match:
                return int(match.group(1))

    for index, token in enumerate(tokens):
        if not token.isdigit():
            continue
        for sequence in _MARKER_TOKEN_SEQUENCES:
            start = index - len(sequence)
            if start >= 0 and tuple(tokens[start:index]) == sequence:
                return int(token)

    return None


def resolve_identifier_as_cid(resolved_identifier: str) -> Optional[int]:
    """
    The loose `--identifier-source pubchem` policy: the user has
    explicitly declared that this library's numeric identifiers *are*
    PubChem CIDs, so `IdentifierResolver`'s already-resolved identifier
    is trusted directly, with no marker required. Returns None if that
    identifier isn't purely numeric (e.g. a CHEMBL/ZINC-prefixed one,
    or a name-based fallback identifier).
    """

    return int(resolved_identifier) if resolved_identifier.isdigit() else None


# ==========================================================
# PubChem Client
# ==========================================================


class PubChemClient:
    """
    Retrieves and validates a reference-ligand SDF from PubChem's PUG
    REST service for one CID at a time.

    No async/concurrency: this is deliberately a single sequential
    client, matching the initial, service-safe scope this subsystem is
    meant to have. Bounded retry with exponential backoff applies only
    to transient failures (network errors, 429/5xx); permanent client
    errors (400, 404) are raised immediately.
    """

    def __init__(
        self,
        timeout: float = 15.0,
        max_attempts: int = 3,
        backoff_base: float = 1.0,
    ):
        self.timeout = timeout
        self.max_attempts = max_attempts
        self.backoff_base = backoff_base

    # ------------------------------------------------------

    def _get(self, url: str) -> bytes:
        """
        `http_retry.get_with_retry`, shared with `ChemblClient` -- bounded
        exponential backoff on 429/5xx/`URLError` and on dropped
        connections. A connection failure that outlasts the attempts
        raises `PubChemError`; HTTP errors are re-raised for `fetch_sdf`
        to translate (its 404 -> 2D fallback depends on `exc.code`).
        """

        return get_with_retry(
            url,
            timeout=self.timeout,
            max_attempts=self.max_attempts,
            backoff_base=self.backoff_base,
            service="PubChem",
            error_cls=PubChemError,
        )

    # ------------------------------------------------------

    def fetch_sdf(self, cid: int) -> tuple[str, str]:
        """
        Fetch the SDF for one CID, preferring the 3D record and
        falling back to 2D (logged) only when PubChem has no 3D
        conformer for it. Returns (sdf_text, record_type_used).
        """

        url_3d = PUBCHEM_SDF_URL.format(cid=cid, record_type="3d")

        try:
            data = self._get(url_3d)
            return data.decode("utf-8"), "3d"

        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                logger.warning(
                    "PubChem CID %d has no 3D conformer; falling back "
                    "to 2D. Stereochemistry may be incomplete in the "
                    "2D record (verified: this can silently drop a "
                    "defined stereocenter).",
                    cid,
                )
                url_2d = PUBCHEM_SDF_URL.format(cid=cid, record_type="2d")

                try:
                    data = self._get(url_2d)
                    return data.decode("utf-8"), "2d"
                except urllib.error.HTTPError as exc_2d:
                    raise PubChemError(
                        f"PubChem has no usable SDF (2D or 3D) for CID {cid}."
                    ) from exc_2d

            if exc.code == 400:
                raise PubChemError(
                    f"PubChem rejected CID {cid} as invalid."
                ) from exc

            raise PubChemError(
                f"PubChem request failed for CID {cid}: HTTP {exc.code}."
            ) from exc

        except urllib.error.URLError as exc:
            raise PubChemError(
                f"Network error contacting PubChem for CID {cid}: {exc.reason}."
            ) from exc

    # ------------------------------------------------------

    def fetch_validated_sdf(self, cid: int) -> str:
        """
        Fetch and validate one CID's reference SDF, returning the raw
        SDF text on success.

        Validation, in order: non-empty response; looks like an SDF at
        all (V2000/V3000 tag present); the SDF's own embedded
        PUBCHEM_COMPOUND_CID tag matches the CID that was actually
        requested (guards against a proxy/cache mismatch rather than
        just trusting the request URL); parseable by the existing,
        unmodified `LigandParser` (written to a context-managed temp
        file -- `LigandParser` only accepts a real Path, confirmed by
        inspection: `Chem.SDMolSupplier(str(file), ...)` has no
        text/bytes/Mol overload); non-empty heavy-atom count; at least
        one bond present.
        """

        text, record_type = self.fetch_sdf(cid)

        if not text or not text.strip():
            raise PubChemError(f"PubChem returned an empty response for CID {cid}.")

        if "V2000" not in text and "V3000" not in text:
            raise PubChemError(
                f"PubChem response for CID {cid} does not look like a "
                "valid SDF (no V2000/V3000 tag)."
            )

        cid_tag_match = re.search(r"PUBCHEM_COMPOUND_CID>\s*\n(\d+)", text)
        if cid_tag_match and int(cid_tag_match.group(1)) != cid:
            raise PubChemError(
                f"PubChem returned CID {cid_tag_match.group(1)} but "
                f"CID {cid} was requested."
            )

        with tempfile.TemporaryDirectory(prefix="dock2md_pubchem_validate_") as tmp:
            tmp_path = Path(tmp) / f"cid{cid}.sdf"
            tmp_path.write_text(text, encoding="utf-8")

            try:
                ligand = LigandParser().parse(tmp_path)
            except Exception as exc:
                raise PubChemError(
                    f"PubChem SDF for CID {cid} could not be parsed."
                ) from exc

        if ligand.heavy_atom_count <= 0:
            raise PubChemError(f"PubChem SDF for CID {cid} has no heavy atoms.")

        if not ligand.bonds:
            raise PubChemError(f"PubChem SDF for CID {cid} has no bond topology.")

        logger.info(
            "Retrieved and validated PubChem CID %d (%s record, %d "
            "heavy atoms).",
            cid, record_type.upper(), ligand.heavy_atom_count,
        )

        return text


# ==========================================================
# Per-Run Cache
# ==========================================================


class PubChemLigandCache:
    """
    Per-run, in-memory cache of PubChem retrieval outcomes, keyed by
    CID. Both successes (the validated SDF text) and failures (the
    exception) are cached, so:

    * CID 3152 poses 1/2/3 cause at most one successful network
      fetch for the whole run.
    * A CID that fails once (not found, unparseable, network error
      that exhausted retries, ...) is not re-attempted for every
      remaining pose/compound needing it in the same run.

    Caches SDF *text*, not a parsed `Ligand` object. This is a
    deliberate choice, not an oversight: `BuildConfig.ligand` (and
    everything downstream of it) requires a filesystem Path and always
    re-parses it fresh via the existing `StructureLoader`/
    `LigandParser` path -- so there is no way to hand a cached in-
    memory `Ligand` into that flow without changing its Path-only
    contract. Caching immutable text and writing it to a fresh temp
    file per compound/pose needs no such change, and sidesteps any
    object-mutation question entirely (nothing mutable is ever
    shared). Separately verified (chemistry.py inspection) that
    reconstruction wouldn't have unsafely mutated a shared `Ligand`
    instance either: `CoordinateTransfer.transfer()` and
    `HydrogenOptimizer.optimize()` both `deepcopy()` their input before
    mutating anything, every time.

    Bounded by construction: at most one entry per CID actually
    encountered in the run. No eviction policy needed, no persistent
    disk cache implemented (nothing in the stated requirements
    justifies one yet).
    """

    def __init__(self):
        self._sdf_text: dict[int, str] = {}
        self._failures: dict[int, Exception] = {}

    def get_sdf_text(self, cid: int) -> Optional[str]:
        return self._sdf_text.get(cid)

    def get_failure(self, cid: int) -> Optional[Exception]:
        return self._failures.get(cid)

    def store_sdf_text(self, cid: int, text: str) -> None:
        self._failures.pop(cid, None)
        self._sdf_text[cid] = text

    def store_failure(self, cid: int, exc: Exception) -> None:
        self._failures[cid] = exc

    def fetch_count(self) -> int:
        """Number of distinct CIDs successfully fetched this run (for testing/telemetry)."""
        return len(self._sdf_text)


def resolve_pubchem_sdf(
    cid: int,
    client: PubChemClient,
    cache: PubChemLigandCache,
) -> str:
    """
    Resolve one CID's validated SDF text, through the per-run cache.
    Raises the (cached, if this CID already failed earlier in the
    run) `PubChemError` on failure; never re-attempts a CID already
    known to have failed in this run.
    """

    cached_failure = cache.get_failure(cid)
    if cached_failure is not None:
        raise cached_failure

    cached_text = cache.get_sdf_text(cid)
    if cached_text is not None:
        return cached_text

    try:
        text = client.fetch_validated_sdf(cid)
    except Exception as exc:
        cache.store_failure(cid, exc)
        raise

    cache.store_sdf_text(cid, text)
    return text
