"""
test_dd346_water_site_yaml.py

DD-346: the `water_site` capability (DD-224) can be enabled from a YAML file, and is refused at
config-read time for `engine: openmm`.

Before, the capability was unreachable through `md run` on either engine. Declaring only the
capability was refused for lacking an `analysis.water_site` block; declaring the block the error
asks for was refused as an unknown key, because `_ANALYSIS_KEYS` never gained it. The test that
should have caught it, `test_dd224_water_site.py`, searched the source text for the string
`analysis.water_site.reference` and never loaded a YAML.

Every test below loads a real file through `load_md_workflow_config`.
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from dock2md.analysis_engine import (
    DEFAULT_CAPABILITIES,
    DEFAULT_OPENMM_CAPABILITIES,
    GROMACS_ONLY_CAPABILITIES,
)
from dock2md.md_workflow_config import MDWorkflowConfigError, load_md_workflow_config


def _config(tmp_path: Path, analysis: dict, *, engine: str = "gromacs") -> Path:
    """A valid complex-mode config apart from `analysis` and `engine`, so a refusal is about those."""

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
        "engine": engine,
        "complex": str(complex_pdb),
        "ligand": {"identifier": "LIG", "reference": str(reference)},
        "force_field": {"family": "GAFF2"},
        "analysis": analysis,
        "output": {"workspace": str(tmp_path / "ws")},
    }
    path = tmp_path / "md.yaml"
    path.write_text(yaml.safe_dump(doc), encoding="utf-8")
    return path


_REFERENCE = "resname HOH and resid 900"


def test_the_baseline_config_loads_on_both_engines(tmp_path):
    # Guards every refusal below from passing for an unrelated reason.
    for engine in ("gromacs", "openmm"):
        (tmp_path / engine).mkdir()
        assert load_md_workflow_config(_config(tmp_path / engine, {}, engine=engine)).engine == engine


def test_the_block_the_error_asks_for_now_loads(tmp_path):
    config = load_md_workflow_config(_config(tmp_path, {
        "capabilities": ["rmsd", "water_site"],
        "water_site": {"reference": _REFERENCE, "site_atoms": "protein and name OG", "cutoff_nm": 0.35},
    }))
    assert "water_site" in config.analysis_capabilities
    assert config.analysis_water_site_reference == _REFERENCE
    assert config.analysis_water_site_atoms == "protein and name OG"
    assert config.analysis_water_site_cutoff_nm == 0.35


def test_only_the_reference_is_required(tmp_path):
    config = load_md_workflow_config(_config(tmp_path, {
        "capabilities": ["rmsd", "water_site"], "water_site": {"reference": _REFERENCE},
    }))
    assert config.analysis_water_site_atoms is None
    assert config.analysis_water_site_cutoff_nm is None


def test_the_capability_alone_is_still_refused_naming_the_block(tmp_path):
    with pytest.raises(MDWorkflowConfigError) as excinfo:
        load_md_workflow_config(_config(tmp_path, {"capabilities": ["rmsd", "water_site"]}))
    assert "analysis.water_site.reference" in str(excinfo.value)


def test_a_block_without_the_capability_is_accepted_and_inert(tmp_path):
    # Nothing is built unless the capability is enabled; declaring the block alone is not an error.
    config = load_md_workflow_config(_config(tmp_path, {"water_site": {"reference": _REFERENCE}}))
    assert "water_site" not in config.analysis_capabilities


@pytest.mark.parametrize(
    "block, fragment",
    [
        ({"reference": _REFERENCE, "cutoff": 0.35}, "Unknown key"),  # a typo for cutoff_nm
        ({"reference": _REFERENCE, "cutoff_nm": "0.35"}, "must be a number"),
        ({"reference": _REFERENCE, "cutoff_nm": 0}, "must be positive"),
        ({"reference": _REFERENCE, "cutoff_nm": -0.3}, "must be positive"),
        ({"reference": 900}, "non-empty string"),
        ({"reference": _REFERENCE, "site_atoms": ["protein"]}, "non-empty string"),
    ],
)
def test_a_malformed_block_is_refused_when_the_file_is_read(tmp_path, block, fragment):
    with pytest.raises(MDWorkflowConfigError) as excinfo:
        load_md_workflow_config(_config(tmp_path, {"capabilities": ["rmsd", "water_site"], "water_site": block}))
    assert fragment in str(excinfo.value)


def test_a_water_site_block_that_is_not_a_mapping_is_refused(tmp_path):
    with pytest.raises(MDWorkflowConfigError):
        load_md_workflow_config(_config(tmp_path, {
            "capabilities": ["rmsd", "water_site"], "water_site": "resname HOH",
        }))


def test_openmm_refuses_water_site_when_the_file_is_read(tmp_path):
    with pytest.raises(MDWorkflowConfigError) as excinfo:
        load_md_workflow_config(_config(tmp_path, {
            "capabilities": ["rmsd", "water_site"], "water_site": {"reference": _REFERENCE},
        }, engine="openmm"))
    message = str(excinfo.value)
    assert "water_site" in message and "GROMACS" in message


def test_openmm_still_accepts_the_other_capabilities(tmp_path):
    config = load_md_workflow_config(_config(tmp_path, {"capabilities": ["rmsd", "rmsf"]}, engine="openmm"))
    assert {"rmsd", "rmsf"} <= set(config.analysis_capabilities)


# ---------------------------------------------------------------- the sets themselves


def test_the_loader_and_the_engine_share_one_gromacs_only_set():
    import dock2md.analysis_engine as engine
    import dock2md.md_workflow_config as loader

    assert loader._GROMACS_ONLY_CAPABILITIES is GROMACS_ONLY_CAPABILITIES
    assert engine._GROMACS_ONLY_CAPABILITIES is GROMACS_ONLY_CAPABILITIES
    assert "water_site" in GROMACS_ONLY_CAPABILITIES


def test_the_openmm_default_set_is_unchanged_by_the_new_member():
    # `water_site` is opt-in, so it was never in the defaults; adding it to the GROMACS-only set must not
    # remove anything an OpenMM run gets by default.
    assert "water_site" not in DEFAULT_CAPABILITIES
    assert DEFAULT_OPENMM_CAPABILITIES == DEFAULT_CAPABILITIES - {"thermodynamics", "sasa"}
