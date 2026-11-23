"""
test_evidence_ledger_split.py

`docs/EVIDENCE_LEDGER.md` was one file. GitHub does not render markdown over
512 KB (524,288 bytes), and on 2026-10-01 the ledger crossed that line at
528,895 bytes. Nothing failed when it did: the file simply stopped being
readable in a browser. The decision ledger had the same failure and the same
fix (PR #260, `test_dd_status_headings.py`); this test is the evidence
ledger's counterpart.

The entries now live in `docs/evidence/EVIDENCE_LEDGER_part<N>.md`; the old
path is an index that holds none. These tests pin the properties that made the
split safe and that keep it safe:

* every file, index included, stays under the render limit -- the alarm that
  tells the next author to start a new part instead of growing the last;
* the index holds no entries, so a hurried append to the old path fails here
  instead of silently recreating a second, divergent ledger;
* the parts are numbered 1..N with no gap, the numbered sections ascend across
  them, and the only gap is section 18, which the original ledger never had;
* the entry counts the index states for the closed parts are true;
* no entry ID appears twice, and the one prefix that straddles two parts
  (`EV-RANK`) is pinned, so a second straddler is a visible decision.

Why the heading pattern is tolerant
-----------------------------------
The decision ledger's split was nearly guarded by a pattern that matched 309 of
319 headings, silently dropping ten, because that ledger uses three separators
between ID and title (an em dash, `--`, and a bare colon). A guard that reads
through a narrow parser keeps passing while seeing a smaller world. This one
accepts any separator and is itself tested against a count of every `EV-`
heading, so it cannot go narrower without failing.

This test reads `docs/EVIDENCE_LEDGER.md` and `docs/evidence/`. `docs/**` is
excluded from the `pull_request` path filter in `.github/workflows/tests.yml`,
so a docs-only PR touching either would skip CI. Both are re-included there and
pinned by `tests/unit/test_ci_docs_paths_cover_test_reads.py`.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
INDEX = REPO / "docs" / "EVIDENCE_LEDGER.md"
PART_DIR = REPO / "docs" / "evidence"
PART_NAME = re.compile(r"^EVIDENCE_LEDGER_part(\d+)\.md$")

# Globbed, never hardcoded: the entries live in the parts and the index holds
# none, so a fixed path here would read the index, match nothing, and pass
# vacuously.
LEDGER_FILES = sorted(
    PART_DIR.glob("EVIDENCE_LEDGER_part*.md"),
    key=lambda p: int(PART_NAME.match(p.name).group(1)) if PART_NAME.match(p.name) else 0,
)

GITHUB_MARKDOWN_LIMIT = 512 * 1024

# An entry heading is `## | ### | #### EV-<PREFIX>-<id>` followed by any of the
# separators the ledger has used (em dash, `--`, `:`) -- or by nothing.
ENTRY_HEADING = re.compile(r"(?m)^#{2,4} (EV-[A-Z]+-[0-9A-Za-z]+)")
ANY_EV_HEADING = re.compile(r"(?m)^#{2,4} EV-")
SECTION_HEADING = re.compile(r"(?m)^## (\d+)\. ")

# The original ledger numbers its sections 1-27 and has no section 18. That
# gap predates the split; it is pinned so a new gap is a visible decision.
ORIGINAL_SECTION_GAPS = {18}

# Prefixes whose entries are in more than one part. `EV-RANK-012` was
# appended at the end of part 3's section, after the ranking section ended.
# `EV-BENCH-304` onwards are in part 5 (part 4 reached the render limit, 2026-11-13).
STRADDLING_PREFIXES = {"EV-RANK": {"2", "3"}, "EV-BENCH": {"4", "5"}}


def _parts() -> list[tuple[int, Path]]:
    out = []
    for path in LEDGER_FILES:
        m = PART_NAME.match(path.name)
        assert m, f"unrecognised ledger filename: {path.name}"
        out.append((int(m.group(1)), path))
    return out


def _ids(text: str) -> list[str]:
    return ENTRY_HEADING.findall(text)


def _all_text() -> str:
    return "".join(p.read_text(encoding="utf-8") for _, p in _parts())


def test_part_files_exist_and_are_numbered_from_one():
    parts = _parts()
    assert parts, "no evidence ledger part files found -- the glob is broken"
    assert [n for n, _ in parts] == list(range(1, len(parts) + 1)), (
        f"part numbers are not sequential from 1: {[n for n, _ in parts]}"
    )


@pytest.mark.parametrize("path", [*LEDGER_FILES, INDEX], ids=lambda p: p.name)
def test_every_file_stays_under_the_github_render_limit(path: Path):
    """
    The whole reason the ledger is split. A file past ~512 KB stops rendering
    on GitHub and nothing errors. When the last part nears the limit, start a
    new part and give the old one a closed entry count in the index; do not
    let it grow.
    """
    size = path.stat().st_size
    assert size < GITHUB_MARKDOWN_LIMIT, (
        f"{path.name} is {size / 1024:.0f} KB, over GitHub's ~512 KB markdown "
        "render limit. Start a new part (docs/EVIDENCE_LEDGER.md explains how) "
        "rather than growing this one."
    )


def test_index_holds_no_entries():
    """
    The index is a lookup table. An `EV-` heading in it means someone appended
    to the old path, which now forks the ledger into two places.
    """
    stray = ANY_EV_HEADING.findall(INDEX.read_text(encoding="utf-8"))
    assert not stray, (
        "docs/EVIDENCE_LEDGER.md is an index and must hold no EV- entries; "
        f"found {len(stray)} heading(s). Append to the right part under docs/evidence/."
    )


def test_entry_heading_pattern_covers_every_ev_heading():
    """
    The guard on the guard: the tolerant pattern must see every `EV-` heading,
    or every other test here is quietly reading a smaller ledger.
    """
    text = _all_text()
    every = ANY_EV_HEADING.findall(text)
    parsed = ENTRY_HEADING.findall(text)
    assert len(parsed) == len(every), (
        f"ENTRY_HEADING matched {len(parsed)} of {len(every)} `EV-` headings"
    )


def test_numbered_sections_ascend_across_parts_with_only_the_original_gap():
    """
    Parts are cut at section boundaries and concatenate back to the original
    file, so the section numbers must run in ascending order across them.
    """
    numbers = [int(n) for n in SECTION_HEADING.findall(_all_text())]
    assert numbers, "no numbered sections found in the parts"
    assert numbers == sorted(set(numbers)), (
        f"section numbers are out of order or repeated across the parts: {numbers}"
    )
    gaps = set(range(numbers[0], numbers[-1] + 1)) - set(numbers)
    assert gaps == ORIGINAL_SECTION_GAPS, (
        f"the set of missing section numbers changed: now {sorted(gaps)}, "
        f"expected {sorted(ORIGINAL_SECTION_GAPS)}"
    )
    assert numbers[0] == 1 and numbers[-1] >= 27, (
        f"sections run {numbers[0]}..{numbers[-1]}; expected 1..27 or later"
    )


def test_no_entry_id_appears_twice():
    ids = _ids(_all_text())
    seen: set[str] = set()
    dupes = sorted({i for i in ids if i in seen or seen.add(i)})
    assert not dupes, f"EV ids with more than one heading: {dupes}"
    assert len(ids) >= 238, f"only {len(ids)} entries across the parts; 238 at the split"


def test_prefixes_straddling_parts_are_the_pinned_set():
    where: dict[str, set[str]] = {}
    for n, path in _parts():
        for ev in _ids(path.read_text(encoding="utf-8")):
            prefix = ev.rsplit("-", 1)[0]
            where.setdefault(prefix, set()).add(str(n))
    straddling = {p: parts for p, parts in where.items() if len(parts) > 1}
    assert straddling == STRADDLING_PREFIXES, (
        "the set of ID prefixes spread over more than one part changed:\n"
        f"  now: { {p: sorted(v) for p, v in straddling.items()} }\n"
        f"  pinned: { {p: sorted(v) for p, v in STRADDLING_PREFIXES.items()} }\n"
        "If this is intended, update STRADDLING_PREFIXES and the prefix table "
        "in docs/EVIDENCE_LEDGER.md together."
    )


def test_index_links_every_part_and_states_true_counts_for_closed_parts():
    """
    The index is what a human reads. A part it does not link is invisible; a
    count it states wrongly is worse than none. Closed parts state a count and
    it is pinned here; the open (last) part states none, because that figure
    would change in every concurrent pull request.
    """
    index = INDEX.read_text(encoding="utf-8")
    parts = _parts()
    last = parts[-1][0]
    for n, path in parts:
        row = re.search(
            rf"(?m)^\| {n}( \(open\))? \|.*\| (\d+|—) \| \[`evidence/{re.escape(path.name)}`\]"
            rf"\(evidence/{re.escape(path.name)}\) \|$",
            index,
        )
        assert row, f"docs/EVIDENCE_LEDGER.md has no table row linking {path.name}"
        is_open, stated = row.group(1), row.group(2)
        actual = len(_ids(path.read_text(encoding="utf-8")))
        if n == last:
            assert is_open and stated == "—", (
                f"{path.name} is the last part: its row must say '(open)' and state no "
                "entry count. If a part now follows it, give this one a closed count."
            )
        else:
            assert not is_open, f"{path.name} is marked open but is not the last part"
            assert stated == str(actual), (
                f"{path.name}: the index states {stated} entries, the file holds {actual}"
            )
