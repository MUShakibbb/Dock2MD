"""
DD-160: `--filter-config` splits `property_filter`/`admet_filter` out of
the master workflow YAML into their own optional file, under
`physicochemical`/`admet`.

The behavioral-equivalence property this file exists to prove:
moving a filtering section between files must not change the resolved
`property_filter`/`admet_endpoint_thresholds` a `WorkflowConfig` ends up
with -- and therefore must not change candidate eligibility, docking,
ranking, or interaction fingerprinting, none of which see anything but
those already-resolved values.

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

from dock2md.workflow_config import WorkflowConfigError, load_workflow_config

_PROPERTY_BODY = (
    "  enabled: true\n"
    "  descriptors:\n"
    "    molecular_weight: {max: 500}\n"
    "    tpsa: {max: 140}\n"
)
_ADMET_BODY = "  enabled: true\n  bbb: {enabled: true, probability_min: 0.7}"


def _write_workflow(tmp_path: Path, extra_sections: str = "") -> Path:
    (tmp_path / "r.pdb").write_text("ATOM\n", encoding="utf-8")
    (tmp_path / "l.smi").write_text("CCO ethanol\n", encoding="utf-8")
    path = tmp_path / "w.yaml"
    path.write_text(
        f"""
meta: {{schema_version: 2}}
receptor: {tmp_path / "r.pdb"}
ligands: {tmp_path / "l.smi"}
docking: {{engine: vina, box: {{center: [0, 0, 0], size: [20, 20, 20]}}}}
output: {{interactions_csv: {tmp_path / "i.csv"}}}
{extra_sections}
""",
        encoding="utf-8",
    )
    return path


def _write_filter_config(tmp_path: Path, body: str, name: str = "filtering.yaml") -> Path:
    path = tmp_path / name
    path.write_text(body, encoding="utf-8")
    return path


class TestBehavioralEquivalence:
    """Same filtering, split across two files vs. written inline -- identical result."""

    def test_property_and_admet_resolve_identically_split_vs_inline(self, tmp_path):
        inline = _write_workflow(
            tmp_path,
            "property_filter:\n" + _PROPERTY_BODY + "admet_filter:\n" + _ADMET_BODY,
        )
        inline_workflow = load_workflow_config(inline)

        split_workflow_yaml = _write_workflow(tmp_path)
        split_filter_yaml = _write_filter_config(
            tmp_path,
            "physicochemical:\n" + _PROPERTY_BODY + "admet:\n" + _ADMET_BODY,
        )
        split_workflow = load_workflow_config(
            split_workflow_yaml, filter_config=split_filter_yaml,
        )

        assert split_workflow.run_config.property_filter == inline_workflow.run_config.property_filter
        assert split_workflow.admet_prediction_enabled == inline_workflow.admet_prediction_enabled
        assert split_workflow.admet_endpoint_thresholds == inline_workflow.admet_endpoint_thresholds
        # Everything downstream of load_workflow_config (docking, ranking,
        # interaction fingerprinting, resume) reads only these resolved
        # values plus effective_configuration -- proving those match
        # proves nothing scientific downstream can differ.
        assert split_workflow.effective_configuration == inline_workflow.effective_configuration

    def test_commented_out_individual_filters_are_still_safe_no_ops_when_split(self, tmp_path):
        workflow_yaml = _write_workflow(tmp_path)
        filter_yaml = _write_filter_config(
            tmp_path,
            "physicochemical:\n"
            "  enabled: true\n"
            "  descriptors:\n"
            "    molecular_weight: {max: 500}\n"
            "    # tpsa: {max: 140}\n",
        )
        workflow = load_workflow_config(workflow_yaml, filter_config=filter_yaml)
        assert workflow.run_config.property_filter == {"molecular_weight": (None, 500.0)}

    def test_admet_absent_from_filter_config_leaves_it_disabled(self, tmp_path):
        workflow_yaml = _write_workflow(tmp_path)
        filter_yaml = _write_filter_config(
            tmp_path, "physicochemical:\n" + _PROPERTY_BODY,
        )
        workflow = load_workflow_config(workflow_yaml, filter_config=filter_yaml)
        assert workflow.admet_prediction_enabled is False
        assert workflow.admet_endpoint_thresholds == {}


class TestNoFilterConfigIsFullyLegacy:
    def test_config_only_run_is_unaffected(self, tmp_path):
        workflow_yaml = _write_workflow(
            tmp_path, "property_filter:\n" + _PROPERTY_BODY,
        )
        workflow = load_workflow_config(workflow_yaml)
        assert workflow.run_config.property_filter == {
            "molecular_weight": (None, 500.0), "tpsa": (None, 140.0),
        }

    def test_filter_config_none_means_no_filtering_present(self, tmp_path):
        workflow_yaml = _write_workflow(tmp_path)
        workflow = load_workflow_config(workflow_yaml)
        assert workflow.run_config.property_filter == {}
        assert workflow.admet_prediction_enabled is False


class TestMutualExclusion:
    def test_property_filter_in_both_files_is_a_hard_error(self, tmp_path):
        workflow_yaml = _write_workflow(
            tmp_path, "property_filter:\n" + _PROPERTY_BODY,
        )
        filter_yaml = _write_filter_config(
            tmp_path, "physicochemical:\n" + _PROPERTY_BODY,
        )
        with pytest.raises(WorkflowConfigError, match="both.*exactly one place"):
            load_workflow_config(workflow_yaml, filter_config=filter_yaml)

    def test_admet_filter_in_both_files_is_a_hard_error(self, tmp_path):
        workflow_yaml = _write_workflow(tmp_path, "admet_filter:\n" + _ADMET_BODY)
        filter_yaml = _write_filter_config(tmp_path, "admet:\n" + _ADMET_BODY)
        with pytest.raises(WorkflowConfigError, match="both.*exactly one place"):
            load_workflow_config(workflow_yaml, filter_config=filter_yaml)

    def test_legacy_admet_prediction_spelling_in_both_files_is_also_a_hard_error(self, tmp_path):
        workflow_yaml = _write_workflow(tmp_path, "admet_prediction:\n" + _ADMET_BODY)
        filter_yaml = _write_filter_config(tmp_path, "admet:\n" + _ADMET_BODY)
        with pytest.raises(WorkflowConfigError, match="both.*exactly one place"):
            load_workflow_config(workflow_yaml, filter_config=filter_yaml)

    def test_one_section_in_each_file_is_fine(self, tmp_path):
        workflow_yaml = _write_workflow(
            tmp_path, "property_filter:\n" + _PROPERTY_BODY,
        )
        filter_yaml = _write_filter_config(tmp_path, "admet:\n" + _ADMET_BODY)
        workflow = load_workflow_config(workflow_yaml, filter_config=filter_yaml)
        assert workflow.run_config.property_filter
        assert workflow.admet_prediction_enabled is True


class TestFilterConfigFileHandling:
    def test_missing_filter_config_path_is_a_clear_error(self, tmp_path):
        workflow_yaml = _write_workflow(tmp_path)
        with pytest.raises(WorkflowConfigError, match="does not exist"):
            load_workflow_config(workflow_yaml, filter_config=tmp_path / "missing.yaml")

    def test_invalid_yaml_syntax_is_a_clear_error(self, tmp_path):
        workflow_yaml = _write_workflow(tmp_path)
        filter_yaml = tmp_path / "bad.yaml"
        filter_yaml.write_text("physicochemical: [unclosed", encoding="utf-8")
        with pytest.raises(WorkflowConfigError, match="Invalid YAML"):
            load_workflow_config(workflow_yaml, filter_config=filter_yaml)

    def test_unknown_top_level_key_is_rejected(self, tmp_path):
        # DD-163 made 'toxicity' a real, known filter-config section --
        # use a key that will never be one instead.
        workflow_yaml = _write_workflow(tmp_path)
        filter_yaml = _write_filter_config(tmp_path, "bogus_section:\n  enabled: true\n")
        with pytest.raises(WorkflowConfigError, match="[Uu]nknown"):
            load_workflow_config(workflow_yaml, filter_config=filter_yaml)

    def test_empty_filter_config_is_a_safe_no_op(self, tmp_path):
        workflow_yaml = _write_workflow(tmp_path)
        filter_yaml = _write_filter_config(tmp_path, "meta:\n  version: 1\n")
        workflow = load_workflow_config(workflow_yaml, filter_config=filter_yaml)
        assert workflow.run_config.property_filter == {}
        assert workflow.admet_prediction_enabled is False


class TestDD163FlatPhysicochemical:
    """
    DD-163: filtering.yaml's physicochemical section dropped the
    'descriptors:' wrapper (property_filter itself, inline in workflow
    YAML, keeps it unchanged). Both spellings must resolve identically.
    """

    def test_flat_style_resolves_same_as_nested_descriptors_style(self, tmp_path):
        workflow_yaml = _write_workflow(tmp_path)
        flat_filter_yaml = _write_filter_config(
            tmp_path,
            "physicochemical:\n"
            "  enabled: true\n"
            "  molecular_weight: {max: 500}\n"
            "  tpsa: {max: 140}\n",
            name="flat.yaml",
        )
        flat = load_workflow_config(workflow_yaml, filter_config=flat_filter_yaml)

        nested_filter_yaml = _write_filter_config(
            tmp_path, "physicochemical:\n" + _PROPERTY_BODY, name="nested.yaml",
        )
        nested = load_workflow_config(workflow_yaml, filter_config=nested_filter_yaml)

        assert flat.run_config.property_filter == nested.run_config.property_filter
        assert flat.run_config.property_filter == {
            "molecular_weight": (None, 500.0), "tpsa": (None, 140.0),
        }

    def test_flat_style_commented_out_descriptor_is_a_safe_no_op(self, tmp_path):
        workflow_yaml = _write_workflow(tmp_path)
        filter_yaml = _write_filter_config(
            tmp_path,
            "physicochemical:\n"
            "  enabled: true\n"
            "  molecular_weight: {max: 500}\n"
            "  # tpsa: {max: 140}\n",
        )
        workflow = load_workflow_config(workflow_yaml, filter_config=filter_yaml)
        assert workflow.run_config.property_filter == {"molecular_weight": (None, 500.0)}

    def test_flat_style_enabled_false_no_descriptors_required(self, tmp_path):
        workflow_yaml = _write_workflow(tmp_path)
        filter_yaml = _write_filter_config(tmp_path, "physicochemical:\n  enabled: false\n")
        workflow = load_workflow_config(workflow_yaml, filter_config=filter_yaml)
        assert workflow.run_config.property_filter == {}


class TestShippedFilteringTemplate:
    """The real, shipped src/dock2md/templates/filtering.yaml must parse,
    and must resolve to a NO-OP until the user switches a section on
    (DD-241): thresholds documented in a copied starter are not a licence
    to discard compounds silently."""

    TEMPLATE_PATH = Path(__file__).parent.parent.parent / "src" / "dock2md" / "templates" / "filtering.yaml"

    def test_shipped_template_parses_and_is_a_no_op(self, tmp_path):
        workflow_yaml = _write_workflow(tmp_path)
        workflow = load_workflow_config(workflow_yaml, filter_config=self.TEMPLATE_PATH)
        assert workflow.run_config.property_filter == {}
        assert workflow.run_config.structural_alert_catalogs == ()
        assert workflow.admet_prediction_enabled is False
        assert workflow.admet_endpoint_thresholds == {}

    def test_shipped_template_keeps_the_documented_thresholds_available(self, tmp_path):
        """DD-241 flips `enabled:` only -- the example thresholds stay in the
        file, so switching a section on is a one-word edit and the numbers
        are still reviewed in the open rather than re-derived from memory."""
        text = self.TEMPLATE_PATH.read_text(encoding="utf-8")
        assert "molecular_weight:" in text
        assert "max: 500" in text
        assert "max: 140" in text


class TestDD163NewSections:
    """druglikeness/structural_alerts/toxicity -- the same file-boundary
    rename pattern as physicochemical/admet, proven the same way."""

    def test_druglikeness_resolves_identically_split_vs_inline(self, tmp_path):
        inline = _write_workflow(
            tmp_path, "druglikeness_filter:\n  enabled: true\n  qed: {min: 0.5}\n",
        )
        inline_workflow = load_workflow_config(inline)

        split_workflow_yaml = _write_workflow(tmp_path)
        split_filter_yaml = _write_filter_config(
            tmp_path, "druglikeness:\n  enabled: true\n  qed: {min: 0.5}\n",
        )
        split_workflow = load_workflow_config(split_workflow_yaml, filter_config=split_filter_yaml)

        assert split_workflow.run_config.property_filter == inline_workflow.run_config.property_filter
        assert split_workflow.run_config.property_filter == {"qed": (0.5, None)}

    def test_structural_alerts_resolves_identically_split_vs_inline(self, tmp_path):
        body = "  enabled: true\n  pains: {enabled: true}\n"
        inline = _write_workflow(tmp_path, "structural_alert_filter:\n" + body)
        inline_workflow = load_workflow_config(inline)

        split_workflow_yaml = _write_workflow(tmp_path)
        split_filter_yaml = _write_filter_config(tmp_path, "structural_alerts:\n" + body)
        split_workflow = load_workflow_config(split_workflow_yaml, filter_config=split_filter_yaml)

        assert (
            split_workflow.run_config.structural_alert_catalogs
            == inline_workflow.run_config.structural_alert_catalogs
            == ("pains",)
        )

    def test_toxicity_resolves_identically_split_vs_inline(self, tmp_path):
        body = "  enabled: true\n  herg: {enabled: true, probability_max: 0.3}\n"
        inline = _write_workflow(tmp_path, "toxicity_filter:\n" + body)
        inline_workflow = load_workflow_config(inline)

        split_workflow_yaml = _write_workflow(tmp_path)
        split_filter_yaml = _write_filter_config(tmp_path, "toxicity:\n" + body)
        split_workflow = load_workflow_config(split_workflow_yaml, filter_config=split_filter_yaml)

        assert (
            split_workflow.run_config.admet_endpoint_thresholds
            == inline_workflow.run_config.admet_endpoint_thresholds
            == {"herg": (None, 0.3)}
        )

    def test_druglikeness_in_both_files_is_a_hard_error(self, tmp_path):
        workflow_yaml = _write_workflow(
            tmp_path, "druglikeness_filter:\n  enabled: true\n  qed: {min: 0.5}\n",
        )
        filter_yaml = _write_filter_config(
            tmp_path, "druglikeness:\n  enabled: true\n  qed: {min: 0.5}\n",
        )
        with pytest.raises(WorkflowConfigError, match="both.*exactly one place"):
            load_workflow_config(workflow_yaml, filter_config=filter_yaml)

    def test_structural_alerts_in_both_files_is_a_hard_error(self, tmp_path):
        body = "  enabled: true\n  pains: {enabled: true}\n"
        workflow_yaml = _write_workflow(tmp_path, "structural_alert_filter:\n" + body)
        filter_yaml = _write_filter_config(tmp_path, "structural_alerts:\n" + body)
        with pytest.raises(WorkflowConfigError, match="both.*exactly one place"):
            load_workflow_config(workflow_yaml, filter_config=filter_yaml)

    def test_toxicity_in_both_files_is_a_hard_error(self, tmp_path):
        body = "  enabled: true\n  herg: {enabled: true, probability_max: 0.3}\n"
        workflow_yaml = _write_workflow(tmp_path, "toxicity_filter:\n" + body)
        filter_yaml = _write_filter_config(tmp_path, "toxicity:\n" + body)
        with pytest.raises(WorkflowConfigError, match="both.*exactly one place"):
            load_workflow_config(workflow_yaml, filter_config=filter_yaml)
