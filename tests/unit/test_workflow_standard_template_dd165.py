"""
DD-165: workflow_standard.yaml UX redesign (visibility only, zero parser
changes -- box/engine-specific-tuning/complex_reconstruction were already
fully supported by workflow_config.py; this only surfaces them and
shortens the surrounding prose).

Pins the one claim the whole redesign rests on: the shipped template's
resolved configuration is byte-for-byte identical to what the pre-
redesign template resolved to. If a future edit to this template changes
that, it is a scientific-behavior change and must be a new, deliberate
DD, not an incidental UX tweak.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.workflow_config import load_workflow_config

TEMPLATE_PATH = (
    Path(__file__).parent.parent.parent
    / "src" / "dock2md" / "templates" / "workflow_standard.yaml"
)

# The exact residues named anywhere in the shipped template (box/ranking/
# binding_requirements/complex_requirements/flexible_docking examples),
# each given a chain so bare, chain-less names resolve unambiguously.
_RESIDUES = [
    ("ASP", "A", 123), ("HIS", "A", 57), ("GLU", "A", 166),
    ("ARG", "A", 132), ("PRO", "A", 146),
    ("LEU", "A", 84), ("VAL", "A", 111), ("MET", "A", 102),
]


def _atom(serial: int, resname: str, chain: str, resseq: int) -> str:
    return (
        f"ATOM  {serial:>5} CA   {resname:>3} {chain}{resseq:>4}"
        "    0.000   0.000   0.000  1.00  0.00           C"
    )


def _write_receptor(tmp_path: Path) -> Path:
    path = tmp_path / "receptor.pdb"
    lines = [_atom(i + 1, rn, ch, rs) for i, (rn, ch, rs) in enumerate(_RESIDUES)]
    path.write_text("\n".join(lines) + "\n")
    return path


#: Distinct residues, so the template's repeated `A:***` placeholders never
#: substitute to a duplicate key contact.
_PLACEHOLDER_RESIDUES = ("A:GLU166", "A:HIS57", "A:LEU84", "A:VAL111")


def _fill_placeholders(text: str) -> str:
    """DD-170: replace the shipped `***` placeholders with real values."""

    for residue in _PLACEHOLDER_RESIDUES:
        if "A:***" not in text:
            break
        text = text.replace("A:***", residue, 1)
    return text


def _load_template(tmp_path: Path):
    receptor = _write_receptor(tmp_path)
    (tmp_path / "ligands.sdf").write_text("")
    workflow_path = tmp_path / "workflow.yaml"
    text = TEMPLATE_PATH.read_text()
    # Only the three required inputs are swapped for real paths; every
    # other line is the shipped template, unedited.
    text = text.replace("receptor/receptor.pdb", str(receptor))
    text = text.replace("ligands/library.sdf", str(tmp_path / "ligands.sdf"))
    text = text.replace("output/interactions.csv", str(tmp_path / "interactions.csv"))
    text = text.replace("output/final_ranking.csv", str(tmp_path / "final_ranking.csv"))
    text = text.replace("output/run_manifest.json", str(tmp_path / "run_manifest.json"))
    # DD-170: the shipped file carries deliberate `A:***` placeholders so an
    # unedited copy cannot run. Substitute real residues, exactly as the
    # required paths above are substituted -- this test is about the rest of
    # the template, and the placeholders have their own test.
    text = _fill_placeholders(text)
    workflow_path.write_text(text)
    return load_workflow_config(workflow_path, cli_overrides={})


def test_shipped_template_parses_with_zero_deprecation_warnings(tmp_path):
    cfg = _load_template(tmp_path)
    assert cfg.deprecation_warnings == ()


def test_shipped_template_ranking_spec_matches_original_defaults(tmp_path):
    """
    DD-165 pinned this against the pre-redesign template: weighted_rank_sum
    over docking_score(.40)/hydrogen_bonds(.20)/important_residue_coverage
    (.20)/binding_site_coverage(.20). **DD-178 deliberately changed it**, and
    this test is the pin that was supposed to catch that -- the two
    biology-dependent metrics now ship `enabled: false`, so the shipped
    template resolves to the two target-agnostic ones alone.

    The DD-165 property still holds where it should: the metrics that are
    still enabled keep their declared RATIO. 0.40 : 0.20 is 2 : 1 before and
    after; normalization over the enabled subset turns it into
    0.667 : 0.333 rather than reweighting anything relative to anything else.
    """

    cfg = _load_template(tmp_path)
    spec = cfg.ranking_spec
    assert spec.strategy == "weighted_rank_sum"
    assert spec.primary_metric == "docking_score"
    assert spec.metrics == ("docking_score", "hydrogen_bonds")
    assert spec.weights == pytest.approx((0.4 / 0.6, 0.2 / 0.6))
    # The declared ratio is what survives, not the absolute numbers.
    assert spec.weights[0] / spec.weights[1] == pytest.approx(0.40 / 0.20)


def test_shipped_template_disabled_sections_stay_disabled(tmp_path):
    """
    score_gate/binding_requirements/flexible_docking ship as EXAMPLES,
    not active gates (DD-127) -- the redesign must not have flipped one
    on while reformatting its surrounding YAML.
    """

    import math

    cfg = _load_template(tmp_path)
    assert math.isinf(cfg.effective_configuration["score_threshold"])
    assert cfg.flexible_docking_enabled is False
    assert cfg.essential_residues is None


def test_shipped_template_active_sections_still_run(tmp_path):
    """
    complex_reconstruction/interactions/ranking ship ACTIVE (unlike the
    target-specific gates above) -- confirms the redesign's visibility
    changes to these sections did not accidentally disable them.
    """

    cfg = _load_template(tmp_path)
    ec = cfg.effective_configuration
    assert ec["include_hetatm"] is False
    assert ec["validate"] is True
    assert cfg.interactions_enabled is True
    assert ec["poses_per_compound"] == 1
    assert cfg.ranking_spec is not None


def test_shipped_template_box_mode_is_explicit_coordinates(tmp_path):
    """
    Mode 1 (coordinates) is the only enabled box mode; modes 2-4 ship
    visible but `enabled: false` (DD-165 mapping shape, not `[OFF]`
    comments -- each mode is real YAML either way).
    """

    import yaml

    doc = yaml.safe_load(TEMPLATE_PATH.read_text())
    box = doc["docking"]["box"]
    assert box["center"]["enabled"] is True
    assert box["center"]["coordinates"] == [10.0, 12.5, -4.0]
    assert box["center"]["size"] == [22.0, 22.0, 22.0]
    for off_key in ("autobox_ligand", "autobox_receptor", "autobox_residues"):
        assert box[off_key]["enabled"] is False
