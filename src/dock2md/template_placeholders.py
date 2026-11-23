"""
template_placeholders.py

One reusable guard: a shipped template may declare a value the user MUST
replace, and an unedited copy must fail loudly before anything expensive,
scientific, or networked happens.

The problem this solves is specific and was real. Several shipped
templates carried illustrative *biology* in their active configuration --
`chembl.yaml` named a real ChEMBL target, and the ranking templates named
real binding-site residues. Copying one and editing only the obvious
fields (receptor, ligands) produced either a validation failure on
residues the user's structure does not contain, or, worse, a successful
run ranked by contacts that mean nothing for their target. Silent and
scientific: exactly the failure mode this project works hardest to avoid.

Commenting those values out would have hidden real capability, against
`docs/YAML_DESIGN_PRINCIPLES.md` principle 1. The alternative kept here is
to leave them visible but deliberately *unrunnable*.

The sentinel
------------
`***` inside a string marks it as a placeholder. It is deliberately not a
plausible chemical, residue, path or accession, and it is greppable.

**It must never START an unquoted YAML scalar.** `*` begins an alias in
YAML, so `key: ***` and `reference: ***.sdf` are `ScannerError: while
scanning an alias` -- a parser error that tells a user nothing about what
they forgot to edit. Verified directly, not assumed. Write it after a
real prefix, which is what the natural forms give anyway:

    chembl_id: CHEMBL***          # fine
    residues: [A:***]             # fine
    key: '***'                    # fine, quoted
    key: ***                      # ScannerError -- never write this

Detection is substring-based on the sentinel only. Arbitrary `*`
characters are NOT treated as placeholders: `*` is legal inside real
values (glob-ish ligand names, SMARTS patterns), and a guard that fired on
those would be worse than no guard.

Scope
-----
A subtree switched off with `enabled: false` is **not** scanned (DD-178).
A template can therefore ship a capability visible, fully shaped, and
inactive -- placeholders included -- and still run. Without that, an off
switch would not really be one: the user would have to delete or comment
out the block they had just switched off, which is exactly the "comment
means disabled" habit `enabled:` exists to replace.
"""

from __future__ import annotations

from typing import Any

from .exceptions import Dock2MDError

#: The one Dock2MD placeholder convention. See this module's docstring for
#: why it may not lead an unquoted scalar.
PLACEHOLDER_SENTINEL = "***"


class TemplatePlaceholderError(Dock2MDError):
    """A shipped template's placeholder reached a real run unedited."""


def is_disabled_block(node: Any) -> bool:
    """
    True for a mapping that switches itself off with `enabled: false`.

    Only the literal boolean counts. A string `"false"` is not a disabled
    block -- it is a config error for whoever parses that section to
    report in its own vocabulary, and silently treating it as "off" here
    would turn a typo into a skipped safety check.
    """

    return isinstance(node, dict) and node.get("enabled") is False


def _walk(node: Any, path: str):
    """
    Yields `(dotted_path, string_value)` for every string in a document,
    SKIPPING any subtree switched off with `enabled: false` (DD-178).

    The skip is what makes an off switch a real one. A user who disables
    a capability but keeps its configuration in place -- a ranking metric
    with its residues still listed, `binding_requirements` with its
    essential residues still listed -- must not be refused a run over
    placeholders in a block nothing will read. `docs/
    YAML_DESIGN_PRINCIPLES.md` principle 4 requires a disabled section to
    be a *true* no-op, and refusing to start over its contents is not one.

    Stated structurally rather than per-section, so it holds for every
    `enabled:`-bearing block in every config file without a list here
    that would need keeping in sync.
    """

    if isinstance(node, dict):
        if path and is_disabled_block(node):
            return
        for key, value in node.items():
            yield from _walk(value, f"{path}.{key}" if path else str(key))
    elif isinstance(node, (list, tuple)):
        for index, value in enumerate(node):
            yield from _walk(value, f"{path}[{index}]")
    elif isinstance(node, str):
        yield path, node


def find_placeholders(document: Any) -> list[tuple[str, str]]:
    """Every `(config_path, value)` still carrying the sentinel."""

    return [
        (path, value)
        for path, value in _walk(document, "")
        if PLACEHOLDER_SENTINEL in value
    ]


def reject_placeholders(document: Any, *, source: str) -> None:
    """
    Refuses a document that still contains unedited template placeholders.

    Call this immediately after parsing and BEFORE any network call,
    subprocess, or scientific computation -- the whole point is that an
    unedited template costs a second, not a ChEMBL round trip or a docking
    run. Every offending path is reported at once, so a user editing a
    template fixes them in one pass rather than one error at a time.
    """

    found = find_placeholders(document)
    if not found:
        return

    lines = "\n".join(f"  {path}: {value}" for path, value in found)
    subject = (
        "One value is" if len(found) == 1 else f"{len(found)} values are"
    )
    raise TemplatePlaceholderError(
        f"'{source}' still contains template placeholders. {subject} marked "
        f"'{PLACEHOLDER_SENTINEL}' because they are target-specific: a shipped "
        "template cannot know them, and running with them would be "
        "scientifically meaningless.",
        expected=f"real values in place of every '{PLACEHOLDER_SENTINEL}'",
        found=f"{len(found)} placeholder(s):\n{lines}",
        fix_suggestion=(
            "Replace each value listed above with the one for YOUR target, or delete "
            "the section if you do not need that capability."
        ),
    )
