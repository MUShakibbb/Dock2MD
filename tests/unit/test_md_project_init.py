"""
test_md_project_init.py

`dock2md md init` -- copies a shipped MD workflow template into a real
directory. Mirrors `test_project_init.py`'s own established style for
the docking-side `dock2md init`. No GROMACS/RDKit execution anywhere.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.exceptions import ProjectInitializationError
from dock2md.md_project_init import (
    DEFAULT_MD_TEMPLATE,
    MD_TEMPLATE_NAMES,
    MDProjectInitConfig,
    MDProjectInitializer,
)
from dock2md.md_workflow_config import load_md_workflow_config


def test_default_template_is_standard():
    assert DEFAULT_MD_TEMPLATE == "standard"


def test_template_names_are_exactly_standard_apo_charmm():
    assert set(MD_TEMPLATE_NAMES) == {"standard", "apo", "charmm"}


def test_invalid_template_rejected_at_config_level():
    with pytest.raises(ValueError, match="template must be one of"):
        MDProjectInitConfig(template="bogus")


@pytest.mark.parametrize(
    "template, filename",
    [
        ("standard", "md_standard.yaml"),
        ("apo", "md_apo.yaml"),
        ("charmm", "md_charmm.yaml"),
    ],
)
def test_copies_each_template_to_expected_filename(tmp_path, template, filename):
    config = MDProjectInitConfig(directory=tmp_path, template=template)
    result = MDProjectInitializer(config).run()

    assert result.workflow_yaml == tmp_path / filename
    assert result.workflow_yaml.exists()
    assert result.workflow_yaml.read_text().strip()


def test_default_run_copies_md_standard_to_current_directory_arg(tmp_path):
    config = MDProjectInitConfig(directory=tmp_path)
    result = MDProjectInitializer(config).run()
    assert result.workflow_yaml.name == "md_standard.yaml"
    assert result.template == "standard"


def test_creates_target_directory_if_missing(tmp_path):
    target = tmp_path / "new_project"
    config = MDProjectInitConfig(directory=target)
    result = MDProjectInitializer(config).run()
    assert target.is_dir()
    assert result.workflow_yaml.parent == target


def test_refuses_to_overwrite_existing_file_by_default(tmp_path):
    MDProjectInitializer(MDProjectInitConfig(directory=tmp_path)).run()
    with pytest.raises(ProjectInitializationError, match="already exists"):
        MDProjectInitializer(MDProjectInitConfig(directory=tmp_path)).run()


def test_overwrite_flag_allows_replacing_existing_file(tmp_path):
    MDProjectInitializer(MDProjectInitConfig(directory=tmp_path)).run()
    result = MDProjectInitializer(
        MDProjectInitConfig(directory=tmp_path, overwrite=True),
    ).run()
    assert result.workflow_yaml.exists()


def test_copied_template_byte_identical_to_shipped_resource():
    import importlib.resources

    shipped_text = importlib.resources.files("dock2md").joinpath("templates", "md_standard.yaml").read_text()

    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        result = MDProjectInitializer(
            MDProjectInitConfig(directory=Path(tmp), template="standard"),
        ).run()
        assert result.workflow_yaml.read_text() == shipped_text


def test_copied_default_template_parses_against_the_real_loader(tmp_path):
    """The copied file must be genuinely runnable, not just present -- real end-to-end proof, not just a file-copy check."""

    result = MDProjectInitializer(MDProjectInitConfig(directory=tmp_path)).run()
    (tmp_path / "complex.pdb").write_text("placeholder\n")
    (tmp_path / "reference_ligand.sdf").write_text("placeholder\n")

    cfg = load_md_workflow_config(result.workflow_yaml)
    assert cfg.mode == "complex"
    assert cfg.force_field_family == "GAFF2"
