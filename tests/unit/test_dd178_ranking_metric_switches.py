"""
test_dd178_ranking_metric_switches.py

DD-178: a ranking metric can be switched off, and switching one off
re-spreads its weight over the metrics that remain.

The defect this closes: `important_residue_coverage` was effectively
mandatory. Deleting it left the other weights summing to 0.8, which the
parser refused; `weight: 0.0` refused for the same reason; and disabling
enough metrics to leave one refused again on the strategy's two-metric
minimum. A user with no known important residues had to do arithmetic on
every other weight before their config would load.

Every YAML in this file is written by hand rather than dumped from a dict.
`yaml.safe_dump` sorts keys by default, which silently destroys metric
declaration order -- and declaration order is load-bearing for
`strategy: single`. An early DD-178 probe was misled by exactly that.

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
import yaml

from dock2md.template_placeholders import TemplatePlaceholderError
from dock2md.workflow_config import WorkflowConfigError, load_workflow_config

TEMPLATE_PATH = (
    Path(__file__).parent.parent.parent
    / "src" / "dock2md" / "templates" / "workflow_standard.yaml"
)

_RESIDUES = [("ASP", "A", 123), ("GLU", "A", 166), ("HIS", "A", 57),
             ("LEU", "A", 84), ("VAL", "A", 111)]


def _atom(serial: int, resname: str, chain: str, resseq: int) -> str:
    return (
        f"ATOM  {serial:>5} CA   {resname:>3} {chain}{resseq:>4}"
        "    0.000   0.000   0.000  1.00  0.00           C"
    )


def _receptor(tmp_path: Path) -> Path:
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / "receptor.pdb"
    path.write_text("\n".join(
        _atom(i + 1, rn, ch, rs) for i, (rn, ch, rs) in enumerate(_RESIDUES)
    ) + "\n")
    return path


def _load(tmp_path: Path, ranking_yaml: str, *, engine: str = "vina"):
    """Load a workflow whose `ranking:` section is the given literal YAML."""

    receptor = _receptor(tmp_path)
    (tmp_path / "ligands.sdf").write_text("")
    document = (
        "meta:\n  schema_version: 2\n"
        f"receptor: {receptor}\n"
        f"ligands: {tmp_path / 'ligands.sdf'}\n"
        f"docking:\n  engine: {engine}\n"
        "  box:\n    center: [0.0, 0.0, 0.0]\n"  # DD-464: a box is required
        "output:\n"
        f"  interactions_csv: {tmp_path / 'interactions.csv'}\n"
        f"  final_ranking_csv: {tmp_path / 'ranking.csv'}\n"
        + ranking_yaml
    )
    path = tmp_path / "workflow.yaml"
    path.write_text(document)
    return load_workflow_config(path, cli_overrides={})


# The four-metric section the template used to ship, in the new spelling.
_FOUR = """ranking:
  strategy: weighted_rank_sum
  metrics:
    docking_score:
      weight: 0.40
    hydrogen_bonds:
      weight: 0.20
    important_residue_coverage:
      weight: 0.20
      residues:
        - residue: A:ASP123
          weight: 2.0
    binding_site_coverage:
      weight: 0.20
      residues:
        - A:GLU166
        - A:HIS57
"""


# ====================================================================
# PRIMARY -- the defect, and the redistribution that fixes it
# ====================================================================

def test_1_switching_a_metric_off_redistributes_its_weight(tmp_path):
    """
    THE DEFECT. Before DD-178 this exact edit -- one `enabled: false`,
    nothing else touched -- refused with "weights must sum to 1.0; got 0.8".
    """

    cfg = _load(tmp_path, _FOUR.replace(
        "    important_residue_coverage:\n      weight: 0.20",
        "    important_residue_coverage:\n      enabled: false\n      weight: 0.20",
    ))

    spec = cfg.ranking_spec
    assert "key_contact_satisfaction" not in spec.metrics
    assert spec.metrics == ("docking_score", "hydrogen_bonds", "binding_site_coverage")
    # 0.40/0.20/0.20 of a 0.80 total.
    assert spec.weights == pytest.approx((0.5, 0.25, 0.25))
    assert sum(spec.weights) == pytest.approx(1.0)


def test_1b_the_resolved_weights_are_what_the_run_manifest_records(tmp_path):
    """
    `RunStageDetail.ranking_weights` is populated straight from
    `RankingSpec.weights`, so normalizing in the PARSER is what makes the
    manifest record the ranking function that actually ran rather than the
    ratios that were typed. Pinned as an invariant: resolved weights always
    sum to 1.0, whatever was written.
    """

    cfg = _load(tmp_path, _FOUR.replace(
        "      weight: 0.40", "      weight: 40",
    ).replace("      weight: 0.20", "      weight: 20"))

    assert sum(cfg.ranking_spec.weights) == pytest.approx(1.0)
    assert cfg.ranking_spec.weights == pytest.approx((0.4, 0.2, 0.2, 0.2))


def test_2_redistribution_preserves_the_ratios_of_what_remains(tmp_path):
    """
    Redistribution is proportional, not equal. The surviving metrics keep
    their declared relative importance -- turning one metric off must not
    quietly re-rate the others against each other.
    """

    cfg = _load(tmp_path, _FOUR.replace(
        "    binding_site_coverage:\n      weight: 0.20",
        "    binding_site_coverage:\n      enabled: false\n      weight: 0.20",
    ))

    by_name = dict(zip(cfg.ranking_spec.metrics, cfg.ranking_spec.weights))
    assert by_name["docking_score"] / by_name["hydrogen_bonds"] == pytest.approx(2.0)
    assert by_name["docking_score"] / by_name["key_contact_satisfaction"] == pytest.approx(2.0)


#: A residue list that is INVALID for a real reason the parser checks:
#: DD-051 rejects an exact-duplicate contact regardless of its weight.
#: Chosen over a nonexistent residue on purpose -- a fully-qualified
#: `Z:NOPE999` is accepted by the compile path (the receptor index only
#: disambiguates bare names), so it would have made the test below pass
#: whether or not disabled metrics are skipped.
_DUPLICATE_RESIDUES = (
    "        - residue: A:ASP123\n"
    "        - residue: A:ASP123"
)


def test_3_a_disabled_metric_is_never_validated(tmp_path):
    """
    Principle 4's safety invariant: `enabled: false` is a TRUE no-op. A
    residue list that would be a hard error in an enabled metric must not be
    looked at while the metric is off -- that is what lets a user park a
    half-finished configuration instead of deleting it.
    """

    cfg = _load(tmp_path, _FOUR.replace(
        "        - residue: A:ASP123\n          weight: 2.0", _DUPLICATE_RESIDUES,
    ).replace(
        "    important_residue_coverage:\n      weight: 0.20",
        "    important_residue_coverage:\n      enabled: false\n      weight: 0.20",
    ))

    assert cfg.key_contacts is None


def test_3b_the_same_bad_residues_are_refused_once_the_metric_is_on(tmp_path):
    """
    The negative control for the test above, and the reason it is worth
    having: it proves test 3 passes because the metric is OFF, not because
    the residue list it used happened to be acceptable anyway.
    """

    with pytest.raises(WorkflowConfigError, match="[Dd]uplicate"):
        _load(tmp_path, _FOUR.replace(
            "        - residue: A:ASP123\n          weight: 2.0", _DUPLICATE_RESIDUES,
        ))


def test_4_every_metric_disabled_is_refused_and_names_the_way_out(tmp_path):
    section = _FOUR
    for metric in ("docking_score", "hydrogen_bonds",
                   "important_residue_coverage", "binding_site_coverage"):
        section = section.replace(
            f"    {metric}:\n", f"    {metric}:\n      enabled: false\n", 1,
        )

    with pytest.raises(WorkflowConfigError, match="ranking.enabled: false"):
        _load(tmp_path, section)


# ====================================================================
# Strategy has to fit the number of metrics actually enabled
# ====================================================================

def test_5_disabling_down_to_one_metric_refuses_and_offers_single(tmp_path):
    """Explicit project-owner decision: refuse, never auto-switch strategy.
    Silently changing the strategy would change what the run computes."""

    section = _FOUR
    for metric in ("hydrogen_bonds", "important_residue_coverage",
                   "binding_site_coverage"):
        section = section.replace(
            f"    {metric}:\n", f"    {metric}:\n      enabled: false\n", 1,
        )

    with pytest.raises(WorkflowConfigError, match="strategy: single"):
        _load(tmp_path, section)


def test_5b_the_refusal_tells_the_user_to_drop_the_weights_too(tmp_path):
    """
    `single` rejects a `weight:`, so a refusal that said only "set strategy:
    single" would walk the user straight into a second, unexplained error.
    Found by following this DD's own advice in test 6 and hitting it.
    """

    section = _FOUR
    for metric in ("hydrogen_bonds", "important_residue_coverage",
                   "binding_site_coverage"):
        section = section.replace(
            f"    {metric}:\n", f"    {metric}:\n      enabled: false\n", 1,
        )

    with pytest.raises(WorkflowConfigError, match=r"weight:"):
        _load(tmp_path, section)


def test_6_and_following_that_advice_exactly_makes_the_config_valid(tmp_path):
    """The refusal has to be actionable: doing precisely what it says --
    strategy single, weights dropped -- must load."""

    cfg = _load(tmp_path, """ranking:
  strategy: single
  metrics:
    docking_score:
    hydrogen_bonds:
      enabled: false
    important_residue_coverage:
      enabled: false
      residues:
        - residue: A:ASP123
""")

    assert cfg.ranking_spec.strategy == "single"
    assert cfg.ranking_spec.metrics == ("docking_score",)
    assert cfg.ranking_spec.weights is None


def test_7_single_refuses_more_than_one_enabled_metric(tmp_path):
    """
    DD-178's third finding. `single` used to accept any number of metrics
    and rank the whole screen by whichever was written first, discarding the
    rest in silence.
    """

    with pytest.raises(WorkflowConfigError, match="exactly one metric"):
        _load(tmp_path, """ranking:
  strategy: single
  metrics:
    docking_score:
    hydrogen_bonds:
""")


def test_7b_the_count_error_comes_before_the_weight_error(tmp_path):
    """
    Error ORDER is part of the design. "Your strategy does not fit how many
    metrics are on" is more fundamental than "this weight is not valid for
    that strategy", so the user must see the first one, not be sent chasing
    weights while the real problem is the strategy.
    """

    with pytest.raises(WorkflowConfigError, match="exactly one metric"):
        _load(tmp_path, _FOUR.replace(
            "strategy: weighted_rank_sum", "strategy: single",
        ))


def test_8_the_refusal_names_which_metrics_are_switched_off(tmp_path):
    """A count alone is not actionable -- the user needs to know which of
    their metrics is sitting there disabled."""

    section = _FOUR
    for metric in ("hydrogen_bonds", "important_residue_coverage",
                   "binding_site_coverage"):
        section = section.replace(
            f"    {metric}:\n", f"    {metric}:\n      enabled: false\n", 1,
        )

    with pytest.raises(WorkflowConfigError) as exc:
        _load(tmp_path, section)
    message = str(exc.value)
    assert "hydrogen_bonds" in message
    assert "important_residue_coverage" in message


# ====================================================================
# Nesting a metric's own configuration -- and the old spelling forever
# ====================================================================

def test_9_nested_residues_and_the_old_sibling_section_are_equivalent(tmp_path):
    """
    Principle 5, proved rather than asserted: the same intended
    configuration written both ways resolves to the same object.
    """

    nested = _load(tmp_path / "a", _FOUR)

    sibling = _load(tmp_path / "b", """ranking:
  strategy: weighted_rank_sum
  metrics:
    docking_score:
      weight: 0.40
    hydrogen_bonds:
      weight: 0.20
    important_residue_coverage:
      weight: 0.20
    binding_site_coverage:
      weight: 0.20
  important_residues:
    - residue: A:ASP123
      weight: 2.0
  binding_site:
    residues:
      - A:GLU166
      - A:HIS57
""")

    assert nested.ranking_spec == sibling.ranking_spec
    assert nested.key_contacts == sibling.key_contacts
    assert nested.binding_site == sibling.binding_site


def test_10_defining_residues_in_both_places_is_a_hard_error(tmp_path):
    """Never a silent merge and never last-one-wins."""

    with pytest.raises(WorkflowConfigError, match="exactly one place"):
        _load(tmp_path, _FOUR + """  important_residues:
    - residue: A:GLU166
""")


def test_11_a_disabled_metric_releases_its_old_sibling_section(tmp_path):
    """
    Migration case: someone with the old sibling spelling switches the
    metric off. The sibling block is then unused, and the pre-DD-178
    "configured but not a ranking metric" error would be an unhelpful
    surprise -- the user named that exact metric and disabled it.
    """

    cfg = _load(tmp_path, """ranking:
  strategy: weighted_rank_sum
  metrics:
    docking_score:
      weight: 0.40
    hydrogen_bonds:
      weight: 0.20
    important_residue_coverage:
      enabled: false
      weight: 0.20
  important_residues:
    - residue: A:ASP123
""")

    assert cfg.ranking_spec.metrics == ("docking_score", "hydrogen_bonds")
    assert cfg.key_contacts is None


def test_12_a_bare_residue_string_is_accepted_alongside_the_mapping(tmp_path):
    """The two residue lists sit a few lines apart in the same section, so
    they take the same shapes -- `- A:GLU166` and `- residue: A:GLU166`."""

    cfg = _load(tmp_path, _FOUR.replace(
        "        - residue: A:ASP123\n          weight: 2.0",
        "        - A:ASP123",
    ))

    assert cfg.key_contacts is not None
    assert len(cfg.key_contacts.contacts) == 1
    assert cfg.key_contacts.contacts[0].weight == 1.0


def test_13_a_weight_on_a_binding_site_residue_is_refused_with_the_reason(tmp_path):
    """
    Deliberately refused rather than ignored: binding-site coverage is the
    fraction of the pocket engaged, so it counts residues and cannot rate
    them. Silently dropping the weight would ignore what the user asked for;
    honouring it would change what the metric measures.
    """

    with pytest.raises(WorkflowConfigError, match="counts residues"):
        _load(tmp_path, _FOUR.replace(
            "        - A:GLU166\n        - A:HIS57",
            "        - residue: A:GLU166\n          weight: 3.0",
        ))


def test_14_a_non_boolean_enabled_is_refused(tmp_path):
    with pytest.raises(WorkflowConfigError, match="must be true or false"):
        _load(tmp_path, _FOUR.replace(
            "    hydrogen_bonds:\n", "    hydrogen_bonds:\n      enabled: 'no'\n",
        ))


def test_15_an_unknown_key_inside_a_metric_is_still_refused(tmp_path):
    """Nesting widened what a metric may contain; it must not have made the
    metric block permissive."""

    with pytest.raises(WorkflowConfigError):
        _load(tmp_path, _FOUR.replace(
            "    hydrogen_bonds:\n", "    hydrogen_bonds:\n      threshold: 3\n",
        ))


def test_16_residues_are_refused_on_a_metric_that_owns_no_residue_list(tmp_path):
    """`residues` is only meaningful for the two coverage metrics."""

    with pytest.raises(WorkflowConfigError):
        _load(tmp_path, _FOUR.replace(
            "    hydrogen_bonds:\n      weight: 0.20",
            "    hydrogen_bonds:\n      weight: 0.20\n      residues:\n        - A:GLU166",
        ))


# ====================================================================
# The shipped template
# ====================================================================

def test_17_the_shipped_template_runs_without_being_edited(tmp_path):
    """
    What the project owner asked for: a user with no known important
    residues should not have to edit biology out of the file to run it.
    Only the paths are substituted -- every `***` is left exactly as shipped.
    """

    receptor = _receptor(tmp_path)
    (tmp_path / "ligands.sdf").write_text("")
    text = TEMPLATE_PATH.read_text()
    text = text.replace("receptor/receptor.pdb", str(receptor))
    text = text.replace("ligands/library.sdf", str(tmp_path / "ligands.sdf"))
    text = text.replace("output/interactions.csv", str(tmp_path / "i.csv"))
    text = text.replace("output/final_ranking.csv", str(tmp_path / "r.csv"))
    text = text.replace("output/run_manifest.json", str(tmp_path / "m.json"))
    path = tmp_path / "workflow.yaml"
    path.write_text(text)

    assert "A:***" in text, "template no longer carries the placeholders under test"
    cfg = load_workflow_config(path, cli_overrides={})
    assert cfg.ranking_spec.metrics == ("docking_score", "hydrogen_bonds")


def test_18_the_shipped_template_ships_its_biology_metrics_off(tmp_path):
    """The other half of why the test above is safe: those metrics are OFF,
    not silently ranking by placeholder residues."""

    document = yaml.safe_load(TEMPLATE_PATH.read_text())
    metrics = document["ranking"]["metrics"]

    for name in ("important_residue_coverage", "binding_site_coverage",
                 "interaction_similarity"):
        assert metrics[name]["enabled"] is False, name
    for name in ("docking_score", "hydrogen_bonds"):
        assert "enabled" not in metrics[name], (
            f"{name} should be enabled by PRESENCE -- principle 3 rejects a "
            "redundant `enabled: true`"
        )


def test_19_enabling_a_shipped_metric_unedited_refuses_on_placeholders(tmp_path):
    """
    The safety property that replaced `workflow_standard.yaml`'s old
    blanket "unrunnable unedited" guarantee. Switching a biology metric on
    without replacing its `***` must fail, and fail before anything runs.
    """

    receptor = _receptor(tmp_path)
    (tmp_path / "ligands.sdf").write_text("")
    text = TEMPLATE_PATH.read_text()
    text = text.replace("receptor/receptor.pdb", str(receptor))
    text = text.replace("ligands/library.sdf", str(tmp_path / "ligands.sdf"))
    text = text.replace("output/interactions.csv", str(tmp_path / "i.csv"))
    text = text.replace("output/final_ranking.csv", str(tmp_path / "r.csv"))
    text = text.replace("output/run_manifest.json", str(tmp_path / "m.json"))
    # Turn important_residue_coverage on, leaving its `***` residues alone.
    # Anchored on the `enabled: false` line that FOLLOWS the metric key, so
    # this does not break every time the metric's inline comment is reworded.
    marker = "    important_residue_coverage:"
    start = text.index(marker)
    text = text[:start] + text[start:].replace("enabled: false", "enabled: true", 1)
    path = tmp_path / "workflow.yaml"
    path.write_text(text)

    with pytest.raises(TemplatePlaceholderError):
        load_workflow_config(path, cli_overrides={})


# ====================================================================
# DD-183 item 4 -- weight renormalization is warned about and recorded
# ====================================================================


def test_dd183_renormalized_weights_produce_a_warning(tmp_path):
    """
    Weights that don't sum to 1.0 (e.g. after hand-editing one) are still
    accepted (DD-178 relative weights), but the renormalization must now
    be visible -- both written and effective values in one message.
    """

    cfg = _load(tmp_path, _FOUR.replace("weight: 0.20\n      residues", "weight: 0.60\n      residues"))
    warnings = [w for w in cfg.deprecation_warnings if "renormalized" in w]
    assert len(warnings) == 1
    assert "Written:" in warnings[0] and "effective:" in warnings[0]


def test_dd183_written_weights_already_summing_to_one_produces_no_warning(tmp_path):
    cfg = _load(tmp_path, _FOUR)
    assert not any("renormalized" in w for w in cfg.deprecation_warnings)
    assert cfg.ranking_spec.written_weights == cfg.ranking_spec.weights


def test_dd183_written_weights_survive_on_the_spec_when_renormalized(tmp_path):
    cfg = _load(tmp_path, _FOUR.replace(
        "      weight: 0.40", "      weight: 40",
    ).replace("      weight: 0.20", "      weight: 20"))
    spec = cfg.ranking_spec
    assert spec.written_weights == pytest.approx((40.0, 20.0, 20.0, 20.0))
    assert spec.weights == pytest.approx((0.4, 0.2, 0.2, 0.2))
