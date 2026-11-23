"""
test_dd181_corpus_interaction_vocabulary.py

DD-181: the validation corpus names interactions in the SAME vocabulary the
package produces.

The corpus schema enumerated `hbond` and `metal_coordination`; Dock2MD's
PLIP normalization produces `hydrogen_bond` and `metal_complex`. Six of the
eight values already agreed, which is why the divergence survived — and
`fingerprint.py` names `'hbond'` specifically as a spelling variant that is
"a dataset-integrity error, not silently accepted or normalized here".

Nothing consumed `known_interactions` yet, so nothing broke. The damage
would have arrived with the first consumer: an interaction-recovery metric
comparing curated ground truth against PLIP output would have scored a
perfect reproduction as a total miss, for two of the eight types, silently.

These tests bind the two vocabularies together so they cannot drift apart
again without a test failing.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import json
from pathlib import Path

import yaml

from dock2md.fingerprint import KNOWN_INTERACTION_TYPES

VALIDATION = Path(__file__).parent.parent.parent / "validation"
SCHEMA = VALIDATION / "schema" / "system.schema.json"
CORPUS = VALIDATION / "corpus.yaml"


def _schema_interaction_enum() -> set[str]:
    schema = json.loads(SCHEMA.read_text())
    known = schema["properties"]["known_interactions"]
    return set(known["items"]["properties"]["type"]["enum"])


def test_1_the_schema_enum_is_exactly_the_package_vocabulary():
    """
    The binding that prevents a recurrence. If someone adds an interaction
    type to either side alone, this fails -- which is the whole point, since
    the two lists agreeing on six of eight values is exactly what made the
    original divergence invisible.
    """

    assert _schema_interaction_enum() == set(KNOWN_INTERACTION_TYPES)


def test_2_no_curated_interaction_uses_a_non_canonical_spelling():
    corpus = yaml.safe_load(CORPUS.read_text())

    offenders = []
    for system in corpus.get("systems") or []:
        for entry in system.get("known_interactions") or []:
            if entry.get("type") not in KNOWN_INTERACTION_TYPES:
                offenders.append((system.get("id"), entry.get("type")))

    assert not offenders, f"non-canonical interaction types in the corpus: {offenders}"


def test_3_the_retired_spellings_appear_nowhere_in_the_corpus_or_schema():
    """`hbond` and `metal_coordination` are gone as TYPE values -- not merely
    mapped at read time, which `fingerprint.py` explicitly rules out
    ("normalization already happened once, upstream, on purpose")."""

    for path in (CORPUS, SCHEMA):
        text = path.read_text()
        assert "type: hbond" not in text, path.name
        assert "type: metal_coordination" not in text, path.name
        assert '"hbond"' not in text, path.name
        assert '"metal_coordination"' not in text, path.name


def test_4_own_run_contacts_are_never_used_as_oracle_evidence():
    """
    Not a vocabulary matter, but it travels with it: the schema warns that an
    `md_v1_own_run` contact "must never be promoted to an oracle expectation",
    because asserting our output against itself is not evidence.

    This test asserted that VAL-010's two own-run contacts still EXISTED, using
    their presence as a stand-in for the distinction being live. That proxy
    expired on 2026-08-18, when VAL-010 was promoted to `validated` and those
    two entries were replaced with PDBe's computed annotation over the deposited
    4EY7 coordinates. The replacement was the point rather than an accident: the
    own-run data had TYR337 recorded as a hydrogen bond at occupancy 1.0000, and
    the independent annotation shows it is a cation-pi contact. The quarantined
    entry was not merely unsupported, it was WRONG, and no amount of re-reading
    our own trajectory could have revealed that.

    So the instance is gone and the rule it illustrated is not. Asserting the
    rule directly is strictly stronger than asserting one fixture that happened
    to exercise it -- a corpus with zero own-run contacts should pass, and a
    corpus that promotes one into a validated system's ground truth must fail,
    which is the case the old form could not distinguish.
    """

    corpus = yaml.safe_load(CORPUS.read_text())
    schema = json.loads(SCHEMA.read_text())

    permitted = schema["properties"]["known_interactions"]["items"]["properties"]["source"]["enum"]
    assert "md_v1_own_run" in permitted, (
        "the enum value that expresses 'this is our own output' was removed; "
        "without it, self-generated contacts have nowhere to go but a source "
        "that claims independence they do not have"
    )

    contacts = [
        (system["id"], system.get("status"), entry)
        for system in corpus.get("systems") or []
        for entry in system.get("known_interactions") or []
    ]
    assert contacts, "no curated interactions at all -- the corpus lost its ground truth"

    for system_id, _status, entry in contacts:
        assert entry.get("source"), f"{system_id}: every curated interaction must cite a source"
        assert entry["source"] in permitted, f"{system_id}: source not in schema enum: {entry['source']}"

    laundered = [
        (system_id, entry)
        for system_id, status, entry in contacts
        if status == "validated" and entry["source"] == "md_v1_own_run"
    ]
    assert not laundered, (
        "a `validated` system carries an `md_v1_own_run` contact as ground truth, "
        "which asserts Dock2MD's output against itself: "
        f"{laundered}"
    )

    # `occupancy` is a frame count, so it is meaningful only for a measured
    # source. On an external claim it dresses a presence assertion up as a
    # measurement -- which is precisely how VAL-010's wrong TYR337 type came to
    # look authoritative at 1.0000.
    for system_id, _status, entry in contacts:
        if entry["source"] != "md_v1_own_run":
            assert "occupancy" not in entry, (
                f"{system_id}: an external contact carries `occupancy`, implying a "
                f"frame count nobody measured: {entry}"
            )
