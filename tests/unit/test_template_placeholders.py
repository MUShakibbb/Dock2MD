"""
test_template_placeholders.py

DD-170: a shipped template may declare a value the user MUST replace, and
an unedited copy has to fail loudly BEFORE anything expensive happens.

The property that matters most is the *timing*: the guard runs at parse
time, ahead of every network call, subprocess and scientific computation,
so forgetting to edit `chembl.yaml` costs a second rather than a ChEMBL
round trip against the wrong protein.

The second property is that it does not over-fire. `*` is legal inside
real values, so only the explicit `***` sentinel counts.
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from dock2md.template_placeholders import (
    PLACEHOLDER_SENTINEL,
    TemplatePlaceholderError,
    find_placeholders,
    reject_placeholders,
)

TEMPLATES = Path(__file__).parent.parent.parent / "src" / "dock2md" / "templates"


# --------------------------------------------------------------------
# 1. Detection
# --------------------------------------------------------------------

def test_finds_placeholders_at_every_nesting_depth():
    document = {
        "target": {"chembl_id": "CHEMBL***"},
        "ranking": {
            "important_residues": [{"residue": "A:***", "weight": 2.0}],
            "binding_site": {"residues": ["A:***", "A:GLU166"]},
        },
        "unrelated": 3,
    }

    assert find_placeholders(document) == [
        ("target.chembl_id", "CHEMBL***"),
        ("ranking.important_residues[0].residue", "A:***"),
        ("ranking.binding_site.residues[0]", "A:***"),
    ]


def test_a_clean_document_is_silent():
    reject_placeholders({"a": {"b": ["A:GLU166", 1, None, True]}}, source="x.yaml")


@pytest.mark.parametrize("value", [
    "ligand_*.sdf",          # a glob-ish filename
    "[#6]*[#7]",             # a SMARTS-ish pattern
    "A:GLU166",
    "**",                    # two is not the sentinel
])
def test_a_lone_asterisk_is_not_a_placeholder(value):
    """
    Over-firing would be worse than not firing: `*` is legal inside real
    values, so only the explicit sentinel counts.
    """

    assert find_placeholders({"k": value}) == []


# --------------------------------------------------------------------
# 2. The error is actionable
# --------------------------------------------------------------------

def test_the_error_names_every_offending_path_at_once():
    """One editing pass, not one error at a time."""

    document = {
        "ranking": {
            "important_residues": [{"residue": "A:***"}],
            "binding_site": {"residues": ["A:***"]},
        }
    }

    with pytest.raises(TemplatePlaceholderError) as excinfo:
        reject_placeholders(document, source="workflow.yaml")

    message = str(excinfo.value)
    assert "workflow.yaml" in message
    assert "ranking.important_residues[0].residue" in message
    assert "ranking.binding_site.residues[0]" in message
    assert "2 values are" in message


def test_a_single_placeholder_reads_as_singular():
    with pytest.raises(TemplatePlaceholderError, match="One value is"):
        reject_placeholders({"target": {"chembl_id": "CHEMBL***"}}, source="chembl.yaml")


# --------------------------------------------------------------------
# 3. The shipped templates -- the whole point
# --------------------------------------------------------------------

@pytest.mark.parametrize("name", ["chembl.yaml"])
def test_shipped_templates_with_target_specific_science_are_unrunnable_unedited(name):
    """
    Carries biology a template cannot know -- a ChEMBL target ID -- in an
    ACTIVE section. Copying it and editing only the obvious fields used to
    produce a run against the wrong protein entirely.

    Both workflow templates used to be in this list. Since DD-178/DD-179
    their target-specific residues live inside metrics shipped
    `enabled: false`, so both are runnable as shipped and their safety comes
    from the metrics being OFF rather than from the run being blocked -- see
    the tests below, which are what replaced those entries.
    """

    document = yaml.safe_load((TEMPLATES / name).read_text())
    with pytest.raises(TemplatePlaceholderError):
        reject_placeholders(document, source=name)


@pytest.mark.parametrize("name", [
    "workflow_minimal.yaml", "workflow_standard.yaml",
    "workflow_existing_docking.yaml",
])
def test_templates_without_active_target_specific_science_stay_runnable(name):
    """The counter-case: these ask for nothing a template cannot supply in
    any ACTIVE section, so they must NOT be blocked."""

    document = yaml.safe_load((TEMPLATES / name).read_text())
    reject_placeholders(document, source=name)


def test_enabling_a_shipped_metric_without_editing_its_residues_still_refuses():
    """
    DD-178's replacement for `workflow_standard.yaml`'s old entry above, and
    the reason making it runnable is safe: the moment a user switches one of
    its biology-dependent metrics ON, the unedited `***` residues inside it
    become reachable and must block the run again.

    Without this, "runnable as shipped" would have quietly become "rankable
    by placeholder residues", which is the exact failure DD-170 exists to
    prevent.
    """

    document = yaml.safe_load((TEMPLATES / "workflow_standard.yaml").read_text())
    metric = document["ranking"]["metrics"]["important_residue_coverage"]
    assert metric["enabled"] is False, "template no longer ships this metric off"
    # Residues ship as bare strings (the per-residue weight is supported but
    # kept out of the shipped UX), so accept either shape here.
    assert any(
        "***" in (entry if isinstance(entry, str) else entry["residue"])
        for entry in metric["residues"]
    )

    metric["enabled"] = True
    with pytest.raises(TemplatePlaceholderError, match=r"important_residue_coverage"):
        reject_placeholders(document, source="workflow_standard.yaml")


@pytest.mark.parametrize(
    "name", ["workflow_standard.yaml", "workflow_existing_docking.yaml"],
)
def test_both_workflow_templates_gate_their_biology_the_same_way(name):
    """
    YAML_DESIGN_PRINCIPLES principle 9: a capability reachable from two
    entry points must LOOK the same at both. `dock2md run` and `dock2md
    interactions` are separate config objects and separate engines by
    design, but their ranking section is the same capability -- so the
    biology-dependent metrics must ship off, and be blocked by the same
    guard, in both files.
    """

    document = yaml.safe_load((TEMPLATES / name).read_text())
    metrics = document["ranking"]["metrics"]

    for metric in ("important_residue_coverage", "binding_site_coverage",
                   "interaction_similarity"):
        assert metrics[metric]["enabled"] is False, f"{name}: {metric}"

    metrics["important_residue_coverage"]["enabled"] = True
    with pytest.raises(TemplatePlaceholderError):
        reject_placeholders(document, source=name)


def test_a_disabled_block_is_skipped_but_its_enabled_sibling_is_not():
    """
    The scope rule itself, on a minimal document: switching a block off
    hides its placeholders; the block next to it is unaffected. Stated
    structurally, so it holds for any `enabled:`-bearing section.
    """

    document = {
        "off": {"enabled": False, "residue": "A:***"},
        "on": {"enabled": True, "residue": "B:***"},
    }
    found = dict(find_placeholders(document))
    assert "on.residue" in found
    assert not any(path.startswith("off") for path in found)


def test_the_sentinel_is_yaml_safe_where_the_templates_use_it():
    """
    `*` opens an ALIAS in YAML, so the sentinel must never START an
    unquoted scalar -- `key: ***` is a ScannerError that tells a user
    nothing. Every shipped use is prefixed (`A:***`, `CHEMBL***`), which
    parses. Pinned so nobody adds a bare one.
    """

    assert yaml.safe_load("residues: [A:***]") == {"residues": ["A:***"]}
    assert yaml.safe_load("chembl_id: CHEMBL***") == {"chembl_id": "CHEMBL***"}

    with pytest.raises(yaml.YAMLError):
        yaml.safe_load(f"key: {PLACEHOLDER_SENTINEL}")


def test_no_shipped_template_starts_a_scalar_with_the_sentinel():
    """The rule above, enforced across every template rather than trusted."""

    for template in sorted(TEMPLATES.glob("*.yaml")):
        for number, line in enumerate(template.read_text().splitlines(), start=1):
            stripped = line.strip()
            if stripped.startswith("#"):
                continue
            for fragment in (f": {PLACEHOLDER_SENTINEL}", f"- {PLACEHOLDER_SENTINEL}"):
                assert fragment not in line, (
                    f"{template.name}:{number} starts a scalar with "
                    f"'{PLACEHOLDER_SENTINEL}', which YAML reads as an alias"
                )
