"""
DD-204 exposure: `reference_interactions` as a normal analysis capability,
driven by an EXTERNAL expected-set artifact named in the MD workflow YAML.

The point of these tests is that the expected set stays a version-
controlled declaration a person wrote, reachable through the ordinary
config surface -- never hardcoded benchmark logic, and never defaulted
into existence by the package.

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

from dock2md.analysis_engine import (
    DEFAULT_APO_CAPABILITIES,
    DEFAULT_CAPABILITIES,
    _LIGAND_REQUIRED_CAPABILITIES,
    _OPT_IN_CAPABILITIES,
)


EXPECTED_SET = {
    "source": "docs/UOX_EXPECTED_INTERACTION_SET.md",
    "interactions": [
        {"label": "H5", "protein_chain": "A", "protein_resname": "ARG",
         "protein_resnum": 176, "protein_atom": "NH1", "ligand_atom": "N3",
         "interaction_type": "hydrogen_bond"},
    ],
}


def _write_expected_set(tmp_path: Path, name="expected.yaml") -> Path:
    path = tmp_path / name
    path.write_text(yaml.safe_dump(EXPECTED_SET), encoding="utf-8")
    return path


# ----------------------------------------------------------------------
# Capability registration
# ----------------------------------------------------------------------

def test_reference_interactions_is_opt_in_not_default():
    """
    It cannot run without an external declaration someone had to write,
    so defaulting it on would either invent a claim or silently no-op.
    """

    assert "reference_interactions" in _OPT_IN_CAPABILITIES
    assert "reference_interactions" not in DEFAULT_CAPABILITIES


def test_reference_interactions_is_ligand_required_and_absent_from_apo():
    assert "reference_interactions" in _LIGAND_REQUIRED_CAPABILITIES
    assert "reference_interactions" not in DEFAULT_APO_CAPABILITIES


# ----------------------------------------------------------------------
# The engine's own refusals
# ----------------------------------------------------------------------

def _run_engine(capabilities, expected_interactions):
    from dock2md.analysis_engine import AnalysisEngine

    return AnalysisEngine().run(
        prepared_system=None, simulation_run=None, workspace=Path("/nonexistent"),
        identifier="t", capabilities=frozenset(capabilities),
        expected_interactions=expected_interactions,
    )


def test_capability_without_an_expected_set_is_refused(tmp_path):
    from dock2md.exceptions import AnalysisError

    with pytest.raises(AnalysisError) as excinfo:
        _run_engine({"interaction_persistence", "reference_interactions"}, None)
    message = str(excinfo.value)
    assert "expected interaction set" in message
    assert "never a" in message and "default" in message


def test_capability_without_its_detector_is_refused(tmp_path):
    from dock2md.exceptions import AnalysisError

    with pytest.raises(AnalysisError) as excinfo:
        _run_engine({"reference_interactions"}, _write_expected_set(tmp_path))
    assert "interaction_persistence" in str(excinfo.value)


# ----------------------------------------------------------------------
# The YAML surface
# ----------------------------------------------------------------------

def _md_config_doc(tmp_path, analysis_block):
    """
    A genuinely valid complex-mode config apart from the analysis block,
    so a refusal below is provably about `expected_interactions` and not
    about some unrelated missing field.
    """

    complex_pdb = tmp_path / "complex.pdb"
    complex_pdb.write_text(
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\n"
        "HETATM    2  C1  LIG A 900       1.000   0.000   0.000  1.00  0.00           C\n"
        "END\n",
        encoding="utf-8",
    )
    reference = tmp_path / "reference_ligand.sdf"
    reference.write_text("\n", encoding="utf-8")

    doc = {
        "complex": str(complex_pdb),
        "ligand": {"identifier": "LIG", "reference": str(reference)},
        "force_field": {"family": "GAFF2"},
        "analysis": analysis_block,
        "output": {"workspace": str(tmp_path / "ws")},
    }
    path = tmp_path / "md.yaml"
    path.write_text(yaml.safe_dump(doc), encoding="utf-8")
    return path


def test_the_baseline_config_is_valid_without_the_analysis_block(tmp_path):
    """Guards every refusal below from passing for an unrelated reason."""

    from dock2md.md_workflow_config import load_md_workflow_config

    config = load_md_workflow_config(_md_config_doc(tmp_path, {}))
    assert config.analysis_expected_interactions is None
    assert "reference_interactions" not in config.analysis_capabilities


def test_expected_interactions_key_is_accepted_and_resolved(tmp_path):
    """Relative to the CONFIG's directory, like every other MD path."""

    from dock2md.md_workflow_config import _ANALYSIS_KEYS

    assert "expected_interactions" in _ANALYSIS_KEYS


def test_declaring_the_capability_without_a_set_is_refused_at_config_load(tmp_path):
    """
    Fails in under a second, at load, rather than after a multi-hour
    simulation has already run.
    """

    from dock2md.md_workflow_config import (
        MDWorkflowConfigError,
        load_md_workflow_config,
    )

    config_path = _md_config_doc(
        tmp_path,
        {"capabilities": ["interaction_persistence", "reference_interactions"]},
    )
    with pytest.raises(MDWorkflowConfigError) as excinfo:
        load_md_workflow_config(config_path)
    message = str(excinfo.value)
    assert "expected_interactions" in message
    assert "version-controlled" in message


def test_a_missing_expected_set_file_is_refused_at_config_load(tmp_path):
    from dock2md.md_workflow_config import (
        MDWorkflowConfigError,
        load_md_workflow_config,
    )

    config_path = _md_config_doc(
        tmp_path,
        {"capabilities": ["interaction_persistence", "reference_interactions"],
         "expected_interactions": "nope.yaml"},
    )
    with pytest.raises(MDWorkflowConfigError) as excinfo:
        load_md_workflow_config(config_path)
    assert "expected_interactions" in str(excinfo.value)


def test_the_set_stays_an_external_artifact_not_inline(tmp_path):
    """
    The key takes a PATH. An inline list would make the declaration a
    property of one run's config rather than a reusable, reviewable
    artifact shared across arms.
    """

    from dock2md.md_workflow_config import (
        MDWorkflowConfigError,
        load_md_workflow_config,
    )

    config_path = _md_config_doc(
        tmp_path,
        {"capabilities": ["interaction_persistence", "reference_interactions"],
         "expected_interactions": EXPECTED_SET},
    )
    with pytest.raises(MDWorkflowConfigError):
        load_md_workflow_config(config_path)


def test_a_declared_set_is_accepted_and_resolved(tmp_path):
    from dock2md.md_workflow_config import load_md_workflow_config

    expected = _write_expected_set(tmp_path)
    config = load_md_workflow_config(_md_config_doc(
        tmp_path,
        {"capabilities": ["interaction_persistence", "reference_interactions"],
         "expected_interactions": expected.name},
    ))
    assert config.analysis_expected_interactions == expected.resolve()
    assert "reference_interactions" in config.analysis_capabilities


def test_the_orchestrator_passes_the_declared_set_to_the_engine():
    """The config field must actually reach AnalysisEngine.run()."""

    import inspect

    from dock2md import md_run_orchestrator

    source = inspect.getsource(md_run_orchestrator)
    assert "expected_interactions=config.analysis_expected_interactions" in source, (
        "the declared expected set never reaches the analysis engine"
    )


def test_analysis_engine_run_accepts_the_parameter():
    import inspect

    from dock2md.analysis_engine import AnalysisEngine

    params = inspect.signature(AnalysisEngine.run).parameters
    assert "expected_interactions" in params
    assert params["expected_interactions"].default is None


# ----------------------------------------------------------------------
# The committed UOX artifact
# ----------------------------------------------------------------------

_REPO_ROOT = Path(__file__).resolve().parent.parent.parent


def test_the_committed_uox_expected_set_loads_and_resolves_its_anchor():
    """
    The benchmark's own declaration is a real, version-controlled file --
    not hardcoded logic. Pinned here so the artifact and the loader
    cannot drift apart silently.
    """

    from dock2md.interaction_reference import ExpectedInteractionSet

    path = _REPO_ROOT / "experiments" / "UOX_4N3M" / "expected_interactions.yaml"
    if not path.is_file():
        pytest.skip("UOX expected set not present in this checkout")

    loaded = ExpectedInteractionSet.from_yaml(path)
    labels = {i.label for i in loaded.interactions}
    assert {"H1", "H2", "H3", "H4", "H5", "H6", "S1"} <= labels

    by_label = {i.label: i for i in loaded.interactions}

    # The whole reason DD-204 exists: H1 and H5 are both Arg176 hydrogen
    # bonds and MUST NOT collapse to one feature.
    assert by_label["H1"].feature_key != by_label["H5"].feature_key
    assert by_label["H1"].residue_key == by_label["H5"].residue_key

    # H6 is the inter-protomer bond -- chain B, so a monomer makes it
    # NOT_MEASURABLE rather than absent.
    assert by_label["H6"].protein_chain == "B"

    # Asn254 is deliberately excluded (its ND2 deuteriums point at CL402).
    assert not any(i.protein_resnum == 254 for i in loaded.interactions)
