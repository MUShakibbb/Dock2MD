"""
candidate_eligibility.py

The ELIGIBILITY stage, between DISCOVER (docking_scores.py) and SELECT
(score_selection.py): whether a discovered docking-score candidate has
*any* resolvable reference-chemistry source at all, decided BEFORE any
score-based ranking happens.

Why this exists
----------------
A real benchmark against a 1,735-compound docking library found that
`--top-percent`/`--top-n` ranked the population it was given with no
reference-match check first: a compound with no matched reference
ligand could consume top-20% quota and then simply fail during
reconstruction, silently shrinking the effective selected set below
what "top 20%" was supposed to mean. The fix is a real pipeline stage,
not a one-off script: this module computes, once per unique compound
identity (never per pose -- reference-chemistry resolution never
depends on which pose is being scored), whether that compound COULD
proceed past reconstruction at all, so the caller can restrict the
population handed to `select_records` to the chemistry-eligible
subset -- making the top-percent/top-N denominator scientifically
correct and auditable.

Deliberately engine-agnostic: eligibility here means "a reference
ligand (or PubChem CID) can be resolved for this compound identity" --
nothing about Vina specifically. Any future docking engine's own
`DockingScoreRecord`-shaped candidates go through the same function.

Deliberately does NOT duplicate `DockingScoreRecord`'s fields (compound
identity, docking file, pose, score, score source already live there)
-- `CandidateEligibility` only layers the ELIGIBILITY verdict on top,
composing with `ScoredSelection` (score_selection.py) rather than
replacing it.

Deliberately does NOT perform any network I/O: PubChem eligibility is
decided from the filename alone (`extract_explicit_cid`/
`resolve_identifier_as_cid`, both pure functions) -- the actual PubChem
fetch remains deferred to the PROCESS stage, exactly as today, so
eligibility-checking an entire large library never costs a network
round trip per candidate.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .docking_scores import DockingScoreRecord
from .parser import DirectoryMatcher, IdentifierResolver
from .pubchem_client import extract_explicit_cid, resolve_identifier_as_cid

# Controlled eligibility-reason vocabulary -- never free-form prose.
ELIGIBLE_EXPLICIT_LIGAND = "eligible_explicit_ligand"
ELIGIBLE_LIGAND_DIRECTORY = "eligible_ligand_directory"
ELIGIBLE_PUBCHEM_CID = "eligible_pubchem_cid"
ELIGIBLE_NO_REFERENCE_REQUIRED = "eligible_no_reference_required"
INELIGIBLE_NO_REFERENCE_MATCH = "ineligible_no_reference_match"


@dataclass(frozen=True, slots=True)
class CandidateEligibility:
    """
    One candidate's eligibility outcome, layered over its
    already-discovered `DockingScoreRecord`.

    `reference_ligand` is populated only for `ELIGIBLE_LIGAND_DIRECTORY`
    (the one case where eligibility itself already knows which file);
    for the explicit-ligand and PubChem cases, resolution happens
    exactly where it always has (`InteractionsEngine._resolve_and_process`),
    since this stage's job is only to decide eligibility, not to
    perform resolution work eligibility doesn't need.
    """

    record: DockingScoreRecord
    eligible: bool
    reason: str
    reference_ligand: Optional[Path] = None

    @property
    def key(self) -> tuple[str, int]:
        return self.record.key


def resolve_candidate_eligibility(
    records: list[DockingScoreRecord],
    *,
    directory_matcher: Optional[DirectoryMatcher] = None,
    explicit_ligand: Optional[Path] = None,
    fetch_pubchem: bool = False,
    identifier_source: str = "auto",
) -> list[CandidateEligibility]:
    """
    Decide eligibility for every candidate, reusing exactly the same
    resolution priority `InteractionsEngine._resolve_and_process`
    already uses (explicit ligand -> --ligand-dir match -> PubChem),
    without performing any of that resolution work itself beyond what
    a filename-only, offline check can answer.

    * `explicit_ligand` given (single-file mode): every candidate is
      eligible -- the same one ligand always applies, exactly today's
      single-ligand contract. `directory_matcher`/PubChem are not
      consulted at all in this mode (explicit ligand always wins).
    * `directory_matcher` given: eligibility is decided once per
      compound identity via `DirectoryMatcher.find()` against that
      identity's own docking file, reused across every pose of that
      compound. A compound with no directory match falls through to
      the PubChem check below rather than being immediately marked
      ineligible.
    * PubChem fallback: if `fetch_pubchem`/`identifier_source` would
      let this compound resolve a CID (filename-only, no network
      call), it is eligible via that path instead.
    * Neither a directory matcher nor PubChem is configured at all:
      every candidate is eligible -- there is nothing for this stage
      to gate on (e.g. a heavy-atom-only workflow with no reference-
      chemistry requirement).
    """

    if explicit_ligand is not None:
        return [
            CandidateEligibility(record=r, eligible=True, reason=ELIGIBLE_EXPLICIT_LIGAND)
            for r in records
        ]

    pubchem_enabled = fetch_pubchem or identifier_source == "pubchem"

    if directory_matcher is None and not pubchem_enabled:
        return [
            CandidateEligibility(record=r, eligible=True, reason=ELIGIBLE_NO_REFERENCE_REQUIRED)
            for r in records
        ]

    match_cache: dict[str, Optional[Path]] = {}
    cid_cache: dict[str, Optional[int]] = {}
    results: list[CandidateEligibility] = []

    for record in records:
        identifier = record.identifier

        if directory_matcher is not None:
            if identifier not in match_cache:
                match_cache[identifier] = directory_matcher.find(
                    record.docking_file, identity=identifier,
                )
            matched = match_cache[identifier]
        else:
            matched = None

        if matched is not None:
            results.append(CandidateEligibility(
                record=record, eligible=True,
                reason=ELIGIBLE_LIGAND_DIRECTORY, reference_ligand=matched,
            ))
            continue

        if pubchem_enabled:
            if identifier not in cid_cache:
                #
                # Deliberately IdentifierResolver, not CompoundIdentity:
                # the PubChem CID path is a distinct, pre-existing
                # identity scheme (numeric-token scoring), exactly what
                # InteractionsEngine._resolve_cid already uses -- never
                # the dataset-native identity this record's own
                # `.identifier` field carries.
                #
                cid_cache[identifier] = (
                    resolve_identifier_as_cid(IdentifierResolver.resolve(record.docking_file))
                    if identifier_source == "pubchem"
                    else extract_explicit_cid(record.docking_file)
                )
            if cid_cache[identifier] is not None:
                results.append(CandidateEligibility(
                    record=record, eligible=True, reason=ELIGIBLE_PUBCHEM_CID,
                ))
                continue

        results.append(CandidateEligibility(
            record=record, eligible=False, reason=INELIGIBLE_NO_REFERENCE_MATCH,
        ))

    return results
