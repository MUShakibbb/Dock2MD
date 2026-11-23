"""
Every `[OFF]` block in a shipped template must still be valid YAML.

`[OFF]` marks real, working configuration that ships commented out --
mutually exclusive alternatives (the four box modes), or settings with no
`enabled:` key of their own. Users turn one on by deleting the leading
"# ", so an `[OFF]` block is a promise, not a comment.

Nothing previously checked that promise. A commented-out block is
invisible to the YAML parser, so an `[OFF]` example could rot -- a typo,
a stale key name, broken indentation after an edit -- and every existing
test would still pass, because the templates parse fine precisely BY
ignoring these lines. The rot would surface only when a user uncommented
it, which is the worst possible moment.

Syntactic validity only, deliberately. Semantic validity cannot be
checked this way: the box modes are mutually exclusive by design, so
enabling all of them at once is *supposed* to fail. Each block is
therefore parsed in isolation.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import textwrap
from pathlib import Path

import pytest
import yaml

TEMPLATE_DIR = Path(__file__).parent.parent.parent / "src" / "dock2md" / "templates"
TEMPLATES = sorted(TEMPLATE_DIR.glob("workflow_*.yaml"))


def _uncomment(line: str) -> str:
    """Strip one leading comment marker, preserving indentation."""

    stripped = line.lstrip()
    indent = line[: len(line) - len(stripped)]
    body = stripped[1:]           # drop '#'
    if body.startswith(" "):
        body = body[1:]           # drop the single space after '#'
    return indent + body


def _looks_like_yaml(text: str) -> bool:
    """A mapping key or a list item, as opposed to prose."""

    bare = text.strip()
    if not bare or bare.startswith("#"):
        return False
    return bare.startswith("- ") or ":" in bare.split("#", 1)[0]


def _is_continuation(line: str) -> bool:
    """
    True for a line that continues an `[OFF]` block.

    Decided by INDENTATION, not by whether the content looks like YAML.
    That distinction matters: judging by appearance would silently skip a
    malformed continuation instead of failing on it, so the one defect
    this file exists to catch -- a rotted `[OFF]` example -- would slip
    through. (Confirmed the hard way: an earlier appearance-based version
    of this helper passed against a deliberately corrupted block.)

    The templates make the rule unambiguous. A continuation is written
    `#   key: value` (two or more spaces after the marker, mirroring the
    YAML nesting); prose is written `# Sentence` (exactly one).
    """

    stripped = line.lstrip()
    if not stripped.startswith("#"):
        return False
    return stripped[1:].startswith("  ")


def extract_off_blocks(path: Path) -> list[tuple[int, str]]:
    """
    Return `(line_number, yaml_text)` for every `[OFF]` block.

    A block starts at a line carrying the `[OFF]` marker and continues
    through following comment lines that still look like YAML, so trailing
    prose after a block is not swallowed into it.
    """

    lines = path.read_text(encoding="utf-8").splitlines()
    blocks: list[tuple[int, str]] = []
    index = 0

    while index < len(lines):
        line = lines[index]
        if "[OFF]" not in line:
            index += 1
            continue

        start = index + 1
        first = _uncomment(line).replace("[OFF] ", "", 1).replace("[OFF]", "", 1)
        if not _looks_like_yaml(first):
            # A prose sentence that merely mentions [OFF], not a block.
            index += 1
            continue

        collected = [first]
        index += 1
        while index < len(lines):
            nxt = lines[index]
            if "[OFF]" in nxt or not _is_continuation(nxt):
                break
            collected.append(_uncomment(nxt))
            index += 1

        blocks.append((start, textwrap.dedent("\n".join(collected))))

    return blocks


def test_templates_are_discovered():
    """Guard the glob: an empty set would make every test below vacuous."""

    assert len(TEMPLATES) >= 3, [p.name for p in TEMPLATES]


def test_off_blocks_are_actually_present():
    """
    If the extractor silently matched nothing, the parse test below would
    pass trivially. Pin that at least the standard template has several.
    """

    standard = TEMPLATE_DIR / "workflow_standard.yaml"
    assert len(extract_off_blocks(standard)) >= 8


@pytest.mark.parametrize("template", TEMPLATES, ids=lambda p: p.stem)
def test_every_off_block_is_valid_yaml_when_uncommented(template):
    failures = []

    for line_number, text in extract_off_blocks(template):
        try:
            parsed = yaml.safe_load(text)
        except yaml.YAMLError as exc:
            failures.append(f"{template.name}:{line_number} does not parse: {exc}")
            continue
        if not isinstance(parsed, dict) or not parsed:
            failures.append(
                f"{template.name}:{line_number} did not yield a mapping "
                f"(got {parsed!r}) -- an [OFF] block must be real, "
                f"turn-on-able configuration:\n{text}"
            )

    assert not failures, "\n".join(failures)


@pytest.mark.parametrize("template", TEMPLATES, ids=lambda p: p.stem)
def test_off_block_keys_are_accepted_by_the_schema(template):
    """
    Syntactic validity is not enough: a block could parse cleanly and
    still name a key the parser would reject, which is exactly the rot
    this file exists to catch. Check top-level keys of each block against
    the real schema key sets.
    """

    from dock2md.ranking import ALL_METRICS
    from dock2md.workflow_config import (
        _BOX_KEYS, _DOCKING_KEYS, _EXECUTION_KEYS, _NEW_METRIC_ALIASES,
        _OUTPUT_KEYS, _RANKING_KEYS, _SCORE_GATE_KEYS, _TOP_LEVEL_KEYS,
    )
    # DD-183 item 7: `workflow_existing_docking.yaml` is parsed by a SEPARATE
    # schema (analysis_workflow_config.py, `dock2md interactions --config`),
    # not workflow_config.py's `run`-scoped one -- its own top-level keys
    # (e.g. `complexes`/`interactions_csv`) are real and accepted there
    # even though `run --config` has never heard of them.
    from dock2md.analysis_workflow_config import _TOP_LEVEL_KEYS as _ANALYSIS_TOP_LEVEL_KEYS
    # `docking:`'s own sub-keys (receptor/ligand/ligand_dir/path/enabled)
    # -- an [OFF] block can also live INSIDE that mapping (e.g. the
    # `ligand:` alternative to `ligand_dir:`), same reasoning as ranking
    # metrics below.
    from dock2md.analysis_workflow_config import _INPUT_MODE_KEYS

    known = set(_TOP_LEVEL_KEYS) | set(_OUTPUT_KEYS) | set(_DOCKING_KEYS)
    known |= set(_BOX_KEYS) | set(_EXECUTION_KEYS)
    known |= set(_ANALYSIS_TOP_LEVEL_KEYS)
    for _keys in _INPUT_MODE_KEYS.values():
        known |= set(_keys)
    # Ranking keys and metric names: an [OFF] block may live INSIDE
    # `ranking:` (e.g. a metric shipped disabled because it needs a
    # reference dataset the template cannot supply), so its top-level key
    # is a metric name or a ranking sub-key rather than a document key.
    known |= set(_RANKING_KEYS) | set(ALL_METRICS) | set(_NEW_METRIC_ALIASES)
    # Section-local keys legitimately appearing inside an [OFF] block.
    known |= {"enabled", "mode", "essential_residues", "residue", "interaction", "weight"}
    # `score_gate`'s own keys, from the schema rather than re-listed: an
    # [OFF] block inside `complex_generation.score_gate` (the gnina-shaped
    # `threshold` alternative added in DD-289) is parsed in ISOLATION by
    # `extract_off_blocks`, so its top-level key is a score_gate key and
    # nothing else. Read from `_SCORE_GATE_KEYS` so a future score_gate key
    # is known here automatically instead of failing this guard.
    known |= set(_SCORE_GATE_KEYS)

    unknown = []
    for line_number, text in extract_off_blocks(template):
        parsed = yaml.safe_load(text)
        if not isinstance(parsed, dict):
            continue
        for key in parsed:
            if key not in known:
                unknown.append(f"{template.name}:{line_number} unknown key '{key}'")

    assert not unknown, "\n".join(unknown)
