"""
test_dd_status_headings.py

`docs/DESIGN_DECISIONS.md` titles every entry with a status token
(`[IMPLEMENTED]`, `[PROPOSED]`, ...). Nothing keeps that token honest. It
is hand-maintained, and it drifts: PR #242 had to correct DD-275 and
DD-276, whose titles said `[IMPLEMENTED]` while the body still said
"Proposed. Nothing implemented"; then 11 more entries were found still
titled `[PROPOSED]` after their implementations had already merged (the
2026-09-29 sweep, +53/-12). Same defect, three times, because nothing
fails when it recurs.

This test pins the exact set of DD numbers permitted to keep the
`[PROPOSED]` token, so the next drift fails CI instead of waiting for a
reviewer to notice it in a 2.3 MB file.

Why a pinned allowlist and not a heuristic
----------------------------------------
The obvious alternative -- "fail if a `[PROPOSED]` entry mentions a PR
number, therefore it must have landed" -- is wrong, and measurably so.
Of the 11 entries legitimately still proposed when this test was
written, **DD-213 and DD-266 both cite merged PR numbers** (DD-213
authorises a pre-registration that later PRs implemented; DD-266 records
a renumbering done by a merged PR). A PR mention is evidence of
*activity*, not of *this decision being implemented*. Pinning the exact
set sidesteps the guess entirely.

The flip side is the deliberate cost: correcting a status means editing
this file in the same commit, which is the forcing function. That is the
point -- the correction becomes a two-file, reviewable act instead of a
silent edit nobody sees.

This test reads `docs/DESIGN_DECISIONS.md` and is therefore a
test-read of a docs file. `docs/**` is excluded from the `pull_request`
path filter in `.github/workflows/tests.yml`, so a docs-only PR touching
this file would skip CI and break `main`. That exclusion is pinned by
`tests/unit/test_ci_docs_paths_cover_test_reads.py`; if this test starts
failing there, re-include the file in the workflow `paths:` list.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
INDEX = REPO / "docs" / "DESIGN_DECISIONS.md"
RANGE_DIR = REPO / "docs" / "decisions"
# Sequential, NOT numeric. The ledger has 13 number inversions (DD-069 sits
# after DD-158, DD-241 before DD-226), so a filename like `_139-177` would
# be a lie -- part 4 contains DD-069. Renaming these to numeric ranges is
# therefore a bug, not a tidy-up.
RANGE_NAME = re.compile(r"^DESIGN_DECISIONS_part(\d+)\.md$")

# Globbed, never hardcoded: after the 2026-09-29 split the entries live in
# the part files and the index holds none. A fixed path here would read the
# index, match nothing, and pass vacuously.
LEDGER_FILES = sorted(
    RANGE_DIR.glob("DESIGN_DECISIONS_part*.md"),
    key=lambda p: int(RANGE_NAME.match(p.name).group(1)),
)

# One heading parser for the whole file, used by every test below, so the
# split and its guards can never disagree about what an entry heading is.
#
# The ledger uses THREE separators (an em dash, `--`, and DD-236's bare
# `:` with no space) and several id suffixes (`DD-052B-1`, `DD-064A-R`).
# A narrower pattern silently matched 309 of 319 entries -- it dropped
# DD-236, DD-239, DD-052B-1/2, DD-058F1/2, DD-064A-R and the four
# `DD-07x --` headings. Any pattern here must be at least as tolerant as
# the one that produced the split; `test_heading_pattern_covers_every_
# heading` enforces that.
HEADING = re.compile(r"(?m)^## (DD-[0-9]+[A-Za-z0-9-]*)\s?(?:\u2014|--|:)\s")
ANY_DD_HEADING = re.compile(r"(?m)^## DD-")


def _ids(text: str) -> list[str]:
    """DD ids of every entry heading, tolerant of all three separators.

    DD-236's id carries a trailing colon in its heading; stripped here so
    ids are comparable with the index table and the pinned allowlist.
    """
    return [m.group(1).rstrip(":") for m in HEADING.finditer(text)]


# DD ids carrying more than one `## DD-<n>` heading -- each has separate
# "-- Amendment (...)" headings. These were already `## DD-<n>` headings on
# main before this split, so the duplication is a property of the ledger.
# A new amendment legitimately adds an id; merging amendments removes one.
MULTI_HEADING_IDS = {"DD-069", "DD-159", "DD-161"}

# The subset of `MULTI_HEADING_IDS` whose headings land in MORE THAN ONE
# part. DD-069 only: its entry and its 2026-08-10 amendment sit ~890 KB
# apart in the ledger, so no cut keeps them together while every part also
# stays under GitHub's 512 KB limit. The two constraints are incompatible,
# so this is a property of the ledger, accepted rather than fixed.
#
# Pinning it means a future re-cut that DOES keep DD-069 together shows up
# as "no longer split" (an improvement), and a second id landing here shows
# up as "new" (a regression).
SPANS_PARTS = {"DD-069": ("part2", "part4")}

# GitHub refuses to render a markdown file over ~512 KB. That limit is the
# sole reason the ledger is split; if a part file grows past it, it stops
# being readable on GitHub again and the split silently stops working.
GITHUB_MARKDOWN_LIMIT = 512 * 1024

PROPOSED_HEADING = re.compile(r"^## (DD-[0-9]+[A-Z]?) — \[([A-Z][A-Z /-]*)\]", re.M)

# Lowest DD number whose title carries a `[STATUS]` token, measured on
# `origin/main` @ `d4d10d8`: DD-233 is the highest UNTAGGED entry, and
# every entry from DD-234 on is tagged. 59 older entries predate the
# convention. See `test_every_recent_entry_has_a_status_token`.
FIRST_TAGGED_DD = 240

# Verified against `origin/main` on 2026-09-29: each of these is
# [PROPOSED] in the title, and each is either (a) design-only by its own
# explicit statement, or (b) gated on something that has not happened.
# DD-200 and DD-213 are the two judgement calls -- their bodies say
# "design only, not implemented", and DD-213's pre-registration HAS since
# been executed by later PRs, which makes its "nothing is built" wording
# stale in a way this test deliberately does not adjudicate.
#
# When you correct a status, remove the number here in the same commit.
EXPECTED_STILL_PROPOSED = {
    "DD-254",  # CLAUDE.md split before the public flip (merged from #223)
    "DD-420",  # --pharmacophore Hydrophobic points sit on single carbons, where Pharmit perceives none (finding, fix not made)
    "DD-422",  # --pharmacophore Aromatic points on planar non-aromatic rings PLIP accepts, which Pharmit never perceives (finding, fix not made)
    "DD-427",  # Pharmit perceives a nitro group as a NegativeIon on its formally charged oxygen (finding, fix not made)
}

# Corrected by the 2026-09-29 sweep. Listed explicitly so that REVERTING
# one of these (e.g. deciding a merge should be undone) fails loudly
# rather than silently restoring a stale token.
SWEPT_TO_IMPLEMENTED = {
    "DD-255": "#231",
    "DD-256": "#231",
    "DD-257": "#226",
    "DD-261": "#228",
    "DD-262": "#229",
    "DD-263": "#234",
    "DD-265": "#234",
    "DD-267": "#230",
    "DD-268": "#233",
    "DD-269": "#235",
    "DD-270": "#236",
    # 2026-09-30 sweep: merged, headings left [PROPOSED]
    "DD-259": "#232",
    "DD-260": "#232",
    "DD-283": "#273",
    "DD-284": "#276",
    "DD-285": "#277",
    "DD-286": "#278",
    "DD-287": "#279",
    "DD-288": "#280",
    # 2026-10-11 S2-11 sweep: merged/executed, headings left [PROPOSED]
    "DD-171": "#18",
    "DD-197": "#195",
    "DD-200": "#59",
    "DD-213": "#91",
    "DD-250": "#225",
    "DD-251": "#225",
    "DD-253": "#225",
    "DD-258": "#232",
    "DD-266": "#225",
    "DD-349": "#359",
}


def _text() -> str:
    """Every part file, concatenated in part order.

    Joined rather than read separately so the split stays invisible to
    every test below -- entry boundaries, ordering and counts are all
    computed exactly as they were when this was one file.
    """
    assert LEDGER_FILES, (
        f"no ledger part files under {RANGE_DIR} -- the glob is broken, and "
        "every test below would pass vacuously on an empty string."
    )
    return "\n".join(p.read_text(encoding="utf-8") for p in LEDGER_FILES)


def _headings() -> dict[str, str]:
    return {m.group(1): m.group(2) for m in PROPOSED_HEADING.finditer(_text())}


def _entry_body(dd: str) -> str:
    """One entry's text, from its heading to the next `## DD-` heading."""
    body = _text().split(f"## {dd} — ", 1)[1]
    return re.split(r"^## DD-", body, maxsplit=1, flags=re.M)[0]


def test_every_recent_entry_has_a_status_token():
    """
    Newer entries must carry a `[STATUS]` token; a missing one reads as
    neither implemented nor proposed, which is how a reader cannot tell
    whether to trust it.

    Scoped to DD >= `FIRST_TAGGED_DD`, and that boundary is measured, not
    chosen. The convention was adopted partway through: on `origin/main`
    @ `2d3b2df`, 66 of 319 entries carry no token.

    **The floor is 240, not 234.** DD-236 and DD-239 sit above 234 and
    carry no token -- they use the ledger's `DD-<n>:` heading form. An
    earlier version of this test read 234, measured with a narrower
    heading pattern that could not see those two entries at all; the split
    exposed it. That is the concrete reason `HEADING` is tolerant and
    `test_heading_pattern_covers_every_heading` exists.

    So this asserts the convention holds from where it genuinely starts,
    rather than pretending 66 historical entries are broken -- they
    predate it, and back-filling them is a separate, much larger diff.

    Raise the floor (never lower it) if the ledger is ever retro-tagged.
    """
    text = _text()
    entries = _ids(text)
    assert len(entries) >= 300, f"only {len(entries)} entries parsed -- regex drifted?"

    untagged = [
        e for e in entries
        if int(re.sub(r"\D", "", e)) >= FIRST_TAGGED_DD
        and not re.search(r"^## " + re.escape(e) + r"\s?(?:—|--|:)\s\[[A-Z]", text, re.M)
    ]
    assert not untagged, (
        f"DD >= {FIRST_TAGGED_DD} entries with no [STATUS] in the title: "
        f"{untagged}"
    )


def test_proposed_set_matches_the_pinned_allowlist():
    found = {dd for dd, token in _headings().items() if token == "PROPOSED"}
    assert found == EXPECTED_STILL_PROPOSED, (
        "the set of [PROPOSED] entries changed. Correcting a status? Remove\n"
        f"the number from EXPECTED_STILL_PROPOSED in this file in the same\n"
        "commit. A new [PROPOSED] entry? Add it here deliberately.\n"
        f"  unexpected [PROPOSED]: {sorted(found - EXPECTED_STILL_PROPOSED)}\n"
        f"  missing from allowlist: {sorted(EXPECTED_STILL_PROPOSED - found)}"
    )


@pytest.mark.parametrize("dd,pr", sorted(SWEPT_TO_IMPLEMENTED.items()))
def test_swept_entries_are_implemented_and_cite_their_pr(dd: str, pr: str):
    """The 2026-09-29 sweep must stay applied, and stay traceable."""
    headings = _headings()
    assert dd in headings, f"{dd} has no status heading any more"
    assert headings[dd] == "IMPLEMENTED", (
        f"{dd} is titled [{headings[dd]}] but was corrected to "
        f"[IMPLEMENTED] by the 2026-09-29 sweep ({pr})."
    )
    body = _entry_body(dd)
    assert f"PR {pr}" in body or f"**{pr}**" in body, (
        f"{dd}'s entry no longer names {pr}, the PR that implemented it. "
        "The status correction must stay traceable."
    )


def test_heading_pattern_covers_every_heading():
    """
    `HEADING` must match every `## DD-` line in the ledger, no exceptions.

    This exists because a narrower pattern once matched 309 of 319
    entries -- it silently skipped DD-236, DD-239, DD-052B-1/2,
    DD-058F1/2, DD-064A-R and the four `DD-07x --` headings because it
    assumed a single em-dash separator and a single-letter suffix. Every
    other test here reads ids through `_ids()`, so if `HEADING` were ever
    narrowed again they would all keep passing while seeing a silently
    smaller ledger. This is the one test that notices.
    """
    text = _text()
    every = ANY_DD_HEADING.findall(text)
    parsed = _ids(text)
    assert len(parsed) == len(every), (
        f"HEADING matched {len(parsed)} of {len(every)} `## DD-` headings. "
        f"Unmatched: {sorted(set(every) - {m.group(1).rstrip(':') for m in HEADING.finditer(text)})}"
    )


def test_part_files_exist_are_ordered_and_never_overlap():
    """
    The split must be contiguous, gap-free, part-numbered from 1, and every
    entry must land in exactly one part.
    """
    parts = []
    for path in LEDGER_FILES:
        m = RANGE_NAME.match(path.name)
        assert m, f"unrecognised ledger filename: {path.name}"
        parts.append((int(m.group(1)), path))

    assert parts, "no ledger part files found -- the glob is broken"
    assert [n for n, _ in parts] == list(range(1, len(parts) + 1)), (
        f"part numbers are not sequential from 1: {[n for n, _ in parts]}"
    )

    where: dict[str, set[str]] = {}
    per_file_ids: dict[str, list[str]] = {}
    total = 0
    for _, path in parts:
        local = _ids(path.read_text(encoding="utf-8"))
        per_file_ids[path.name] = local
        for dd in local:
            where.setdefault(dd, set()).add(path.name)
        total += len(local)

    multi = {d for d in where if sum(ids.count(d) for ids in per_file_ids.values()) > 1}
    assert multi == MULTI_HEADING_IDS, (
        "the set of DD ids carrying more than one heading changed:\n"
        f"  new: {sorted(multi - MULTI_HEADING_IDS)}\n"
        f"  gone: {sorted(MULTI_HEADING_IDS - multi)}"
    )

    spanning = {
        d: [Path(f).stem.removeprefix("DESIGN_DECISIONS_") for f in sorted(files)]
        for d, files in where.items() if len(files) > 1
    }
    assert spanning == {k: list(v) for k, v in SPANS_PARTS.items()}, (
        "the set of DD ids whose headings land in more than one part changed:\n"
        f"  new: {sorted(set(spanning) - set(SPANS_PARTS))}\n"
        f"  no longer split: {sorted(set(SPANS_PARTS) - set(spanning))}\n"
        f"  moved: {{d: spanning[d] for d in spanning if d in SPANS_PARTS and spanning[d] != list(SPANS_PARTS[d])}}"
    )
    assert total >= 300, f"only {total} entries found across the parts"
    assert len(where) >= 300, f"only {len(where)} distinct DD ids across the parts"


@pytest.mark.parametrize("path", LEDGER_FILES, ids=lambda p: p.name)
def test_part_files_stay_under_the_github_render_limit(path: Path):
    """
    The whole reason the ledger is split. A part file that grows past
    ~512 KB stops rendering on GitHub, and the failure is silent: nothing
    errors, the file just becomes something you cannot read in a browser.

    Part 6 is already 459 KB, close to the ceiling, so the next entries
    landing there will need a part 7 rather than a bigger part 6.
    """
    size = path.stat().st_size
    assert size < GITHUB_MARKDOWN_LIMIT, (
        f"{path.name} is {size / 1024:.0f} KB, over GitHub's ~512 KB markdown "
        "render limit. Add a new part file (see CLAUDE.md section 4) rather "
        "than letting this one grow."
    )


@pytest.mark.parametrize("path", LEDGER_FILES, ids=lambda p: p.name)
def test_part_heading_states_its_real_range(path: Path):
    """
    Each part's heading claims which entries it holds. That claim must be
    true, because it is the only way a reader knows what a part contains
    without grepping it -- filenames cannot say so (see `RANGE_NAME`).
    """
    text = path.read_text(encoding="utf-8")
    dds = _ids(text)
    assert dds, f"{path.name} contains no entries"
    if path == LEDGER_FILES[-1]:
        # The open part is appended to by every DD pull request, so a count or
        # a last entry in its heading conflicts in each of them. It states
        # only where it starts; closed parts state their full range.
        open_form = re.search(r"Contains entries from `(DD-[0-9]+[A-Za-z0-9-]*)` onward", text)
        assert open_form, (
            f"{path.name} is the last part and must say 'Contains entries from "
            "`DD-x` onward' (no count, no last entry); if it now has a "
            "part 7 after it, give this one the closed-range form"
        )
        assert open_form.group(1) == dds[0], (
            f"{path.name}: heading says it starts at {open_form.group(1)}, "
            f"but its first entry is {dds[0]}"
        )
        assert not re.search(r"Contains \*\*\d+ entries\*\*", text), (
            f"{path.name} is the open part and must not state an entry count"
        )
        return
    m = re.search(
        r"Contains \*\*(\d+) entries\*\*, `(DD-[0-9]+[A-Za-z0-9-]*)` through `(DD-[0-9]+[A-Za-z0-9-]*)`",
        text,
    )
    assert m, f"{path.name}: heading does not state its real entry range"
    count, first, last = int(m.group(1)), m.group(2), m.group(3)
    assert (count, first, last) == (len(dds), dds[0], dds[-1]), (
        f"{path.name}: heading claims {count} entries {first}..{last}, but the "
        f"file actually holds {len(dds)} entries {dds[0]}..{dds[-1]}"
    )


def test_index_lists_every_entry_in_the_ledger():
    """
    The index is what a human actually reads, so a row missing from it is
    an entry that is invisible even though the file exists.

    Regenerate the index from the part files when this fails; do not hand-
    edit it into agreement.
    """
    index = INDEX.read_text(encoding="utf-8")
    listed = set(re.findall(r"^\| `(DD-[0-9]+[A-Za-z0-9-]*)` \|", index, re.M))
    actual = set(_ids(_text()))
    assert listed == actual, (
        "the index and the part files disagree.\n"
        f"  in index only: {sorted(listed - actual)}\n"
        f"  in ledger only: {sorted(actual - listed)}"
    )
    assert INDEX.stat().st_size < GITHUB_MARKDOWN_LIMIT, (
        f"the index itself is {INDEX.stat().st_size / 1024:.0f} KB and will not "
        "render on GitHub -- it grew past its job of being a lookup table."
    )


PLACEHOLDER_ID_RE = re.compile(r"\b(?:DD|DN|EV)-[Xx]{2,}[A-Za-z0-9-]*\b")


def test_no_placeholder_decision_or_evidence_ids():
    """Block unfinished DD-XXX / DN-XXX / EV-XXX placeholders across code, examples, and active ledgers."""

    assert all(PLACEHOLDER_ID_RE.search(sample) for sample in ("DD-XXX", "DN-xx", "EV-XXXX"))
    assert not PLACEHOLDER_ID_RE.search("DD-494 DN-049 EV-BENCH-305")

    targets = [
        *sorted((REPO / "src").rglob("*.py")),
        *sorted((REPO / "examples").rglob("*.yaml")),
        REPO / "README.md",
        REPO / "CHANGELOG.md",
        REPO / "docs" / "USAGE.md",
        INDEX,
        REPO / "docs" / "DESIGN_NOTES.md",
        REPO / "docs" / "EVIDENCE_LEDGER.md",
        *sorted((REPO / "docs" / "evidence").glob("EVIDENCE_LEDGER_part*.md")),
        *[
            path for path in LEDGER_FILES
            if int(RANGE_NAME.match(path.name).group(1)) >= 8
        ],
    ]
    hits: list[str] = []
    for path in targets:
        for lineno, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
            for match in PLACEHOLDER_ID_RE.finditer(line):
                hits.append(f"{path.relative_to(REPO)}:{lineno}: {match.group(0)}")
    assert not hits, "Placeholder decision/evidence ID(s) found:\n  " + "\n  ".join(hits)
