# Dock2MD Internal Evidence Ledger — index

> **Public release history note:** Public git history begins cleanly at release `v0.5.0` (private `v0.5.0` code commit `5d723f3f`, `EV-BENCH-318` snapshot `00d3da0b`; full pre-`v0.5.0` development history available to editors and reviewers upon request). Commit SHAs cited in pre-`v0.5.0` entries are historical archive identifiers; frozen MD Protocol v1 files match the frozen benchmark state by git blob hash.

This file answers **what has been verified**. It is the companion to
`docs/DESIGN_DECISIONS.md`, which answers **why Dock2MD is built the way it
is**. Decisions there cite `EV-*` IDs from here as their supporting evidence.

The ledger itself — the preamble, the evidence classification legend, and
every `EV-*` entry — lives in five part files under
`docs/evidence/`. **This file holds no entries.** The path
`docs/EVIDENCE_LEDGER.md` is kept because the decision ledger, the validation
documents, the issue and pull-request templates, and one CLI help string all
cite it by that name.

## Why it is split

It was one 529 KB file. **GitHub will not render markdown over 512 KB
(524,288 bytes)**, and on 2026-10-01 the ledger crossed that line: 528,895
bytes, 4,607 over. The one document that says what has actually been measured
stopped being readable in a browser. The decision ledger had the same failure
and the same fix (PR #260).

The entries are **byte-for-byte unchanged**. The four parts, concatenated in
order, reproduce the pre-split file exactly (git blob `ec64275e…`). Nothing was
reordered and nothing was renumbered. The ledger numbers its sections 1–27 and
skips 18; that gap is original and is kept.

## The parts

| Part | Contents | Entries | File |
|---|---|---|---|
| 1 | Preamble, evidence classification legend, sections 1–17 and 19 (`EV-REC` … `EV-HARDEN`) | 118 | [`evidence/EVIDENCE_LEDGER_part1.md`](evidence/EVIDENCE_LEDGER_part1.md) |
| 2 | Sections 20–23 (`EV-ADAPT`, `EV-PREP`, `EV-RUN`, `EV-BOX`, `EV-RANK`) | 62 | [`evidence/EVIDENCE_LEDGER_part2.md`](evidence/EVIDENCE_LEDGER_part2.md) |
| 3 | Sections 24–25 (`EV-MD`, `EV-VALID`) | 40 | [`evidence/EVIDENCE_LEDGER_part3.md`](evidence/EVIDENCE_LEDGER_part3.md) |
| 4 | Section 26 (manuscript evidence map), section 27 (`EV-UOX`), then the `EV-BENCH-*` entries up to `EV-BENCH-303` | 89 | [`evidence/EVIDENCE_LEDGER_part4.md`](evidence/EVIDENCE_LEDGER_part4.md) |
| 5 (open) | `EV-BENCH-*` entries from `EV-BENCH-304` | — | [`evidence/EVIDENCE_LEDGER_part5.md`](evidence/EVIDENCE_LEDGER_part5.md) |

**The last part is open.** New `EV-UOX-*` and `EV-BENCH-*` entries are appended
to it, so its row states no entry count: that figure would change in every
concurrent pull request and conflict in each. The closed parts state theirs,
and `tests/unit/test_evidence_ledger_split.py` pins them. When part 4 nears the
render limit, start part 6 and give part 5 a closed count in the same change (part 4 was closed this way, with `EV-BENCH-303`, on 2026-11-13).

## Finding an entry

An ID prefix says which part holds it. Every prefix lives in exactly one part
except `EV-RANK`, whose entries `EV-RANK-001`–`011` are in part 2 and
`EV-RANK-012` is in part 3 (it was appended after the section it belongs to).
`EV-BENCH-*` entries up to `EV-BENCH-303` are in part 4 and from `EV-BENCH-304` in part 5.

| Prefix | Part | Prefix | Part |
|---|---|---|---|
| `EV-REC`, `EV-PLIP`, `EV-PUBCHEM`, `EV-FP`, `EV-RET` | 1 | `EV-ADAPT`, `EV-PREP`, `EV-RUN`, `EV-BOX` | 2 |
| `EV-SCORE`, `EV-PROV`, `EV-DET`, `EV-SAFE`, `EV-FAIL` | 1 | `EV-RANK-001`–`011` | 2 |
| `EV-PERF`, `EV-ARCH`, `EV-LIMIT`, `EV-POLICY`, `EV-REQ` | 1 | `EV-RANK-012` | 3 |
| `EV-IDENT`, `EV-CHEM`, `EV-HARDEN` | 1 | `EV-MD`, `EV-VALID` | 3 |
| | | `EV-UOX`, `EV-BENCH-001`–`303` | 4 |
| | | `EV-BENCH-304` onwards | 5 |

`EV-LIMIT-*` entries (the known-limitations ledger) are not `###` headings;
they sit in section 13 of part 1. To find any entry by ID:

```bash
grep -rn "EV-RANK-012" docs/evidence/
```

The classification legend ("VERIFIED EMPIRICALLY", "REGRESSION BASELINE",
"PRELIMINARY OBSERVATION", and the rest) is at the top of part 1. It applies to
all five parts.

## Adding an entry

Append it to the part that holds its prefix (table above), inside the section
it belongs to. New `EV-BENCH-*` entries go at the end of part 5. A new prefix
goes in the open part. Correct a wrong entry in place and say so; the ledger's
policy is corrected, not deleted.

Do not add entries to this file. `test_evidence_ledger_split.py` fails if an
`EV-*` heading appears here, and fails if any part reaches the render limit.
