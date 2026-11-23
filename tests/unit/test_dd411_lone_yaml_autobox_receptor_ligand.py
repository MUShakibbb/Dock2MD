"""
DD-411: a flat `docking.box.autobox_receptor_ligand` with no enabled
`autobox_receptor` is refused at config load, never silently dropped.

DD-408's defect in the YAML: the selector was read only inside the enabled
`autobox_receptor` branch, so a lone one vanished, `validate-config` said OK
and docking used the default box. The nested parked form
`autobox_receptor: {enabled: false, ligand: ...}` (shipped in
workflow_standard.yaml) is dropped whole by the reshape and stays accepted.
"""

from __future__ import annotations

import pytest
import yaml

from dock2md.workflow_config import WorkflowConfigError, load_workflow_config

SELECTOR = "A:E20:604"
_REFUSAL = "'docking.box.autobox_receptor_ligand' only chooses which ligand"


def _load(tmp_path, box):
    path = tmp_path / "wf.yaml"
    path.write_text(yaml.safe_dump({
        "receptor": "r.pdb",
        "ligands": "CCO",
        "output": {"interactions_csv": str(tmp_path / "o.csv")},
        "docking": {"engine": "vina", "box": box},
    }))
    return load_workflow_config(path)


@pytest.mark.parametrize("box", [
    {"autobox_receptor_ligand": SELECTOR},
    {"autobox_receptor_ligand": "A:SB2"},
    {"autobox_receptor_ligand": SELECTOR, "autobox_receptor": False},
    {"autobox_receptor_ligand": SELECTOR, "center": [0, 0, 0]},
    {"autobox_receptor_ligand": SELECTOR, "autobox_receptor": {"enabled": False}},
    {"autobox_receptor_ligand": SELECTOR,
     "autobox_receptor": {"enabled": False, "ligand": "B:E20:605"}},
])
def test_flat_selector_without_enabled_autobox_receptor_is_refused(tmp_path, box):
    with pytest.raises(WorkflowConfigError, match=_REFUSAL):
        _load(tmp_path, box)


def test_flat_selector_with_autobox_receptor_true_is_accepted(tmp_path):
    cfg = _load(tmp_path, {"autobox_receptor": True, "autobox_receptor_ligand": SELECTOR})
    assert cfg.run_config.autobox_receptor_ligand == SELECTOR


def test_nested_enabled_selector_is_unchanged(tmp_path):
    cfg = _load(tmp_path, {"autobox_receptor": {"enabled": True, "ligand": SELECTOR}})
    assert cfg.run_config.autobox_receptor_ligand == SELECTOR


def test_nested_disabled_parked_selector_is_unchanged(tmp_path):
    cfg = _load(tmp_path, {"autobox_receptor": {"enabled": False, "ligand": SELECTOR},
                           "center": [0, 0, 0]})  # DD-464: a box is required
    assert cfg.run_config.autobox_receptor_ligand is None
    assert not cfg.run_config.autobox_receptor


def test_no_selector_is_unaffected(tmp_path):
    cfg = _load(tmp_path, {"autobox_receptor": False, "center": [0, 0, 0]})  # DD-464: a box is required
    assert cfg.run_config.autobox_receptor_ligand is None
