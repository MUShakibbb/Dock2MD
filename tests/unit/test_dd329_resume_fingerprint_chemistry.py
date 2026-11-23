"""
test_dd329_resume_fingerprint_chemistry.py

DD-329: the `--resume` fingerprint also holds the keys that decide the chemistry of
the system (ligand parameter source, force-field files, CHARMM-GUI project, metal-site
policy), and a resume that switches between the one-replica and the multi-replica
layout is refused.

The part that must NOT change is back-compatibility: a record written before this
change has none of these keys, and that means "not recorded", not "was None".
"""

from __future__ import annotations

from types import SimpleNamespace

import pytest

from dock2md.exceptions import MDResumeError
from dock2md.md_resume import (
    MDRunProvenance, _snapshot_effective_config, check_replica_layout_for_resume, md_run_provenance_path,
)
from tests.unit.test_md_resume import _config

NEW_KEYS = ("ligand", "openff_offxml", "cgenff", "charmm_gui", "metal_site_policy")


def _recorded(tmp_path, config) -> MDRunProvenance:
    path = tmp_path / "prov.json"
    MDRunProvenance.capture(config).write(path)
    return MDRunProvenance.read(path)


def _refusal(record, config) -> str:
    with pytest.raises(MDResumeError) as caught:
        record.check_compatible(config)
    error = caught.value
    return " | ".join(str(p) for p in (error, getattr(error, "expected", ""), getattr(error, "found", "")))


def test_the_unchanged_configuration_is_accepted(tmp_path):
    _recorded(tmp_path, _config(metal_site_policy="acknowledge")).check_compatible(
        _config(metal_site_policy="acknowledge"),
    )


@pytest.mark.parametrize("overrides, named", [
    ({"metal_site_policy": "acknowledge"}, "metal_site_policy"),
    ({"openff_offxml": "openff-2.1.0.offxml"}, "openff_offxml"),
    ({"chemistry_basis": "protonated"}, "ligand.chemistry_basis"),
    ({"ligand_source": "sdf"}, "ligand.ligand_source"),
    ({"ligand_resname_override": "JZ4"}, "ligand.ligand_resname_override"),
    ({"cgenff_str_path": "other.str"}, "cgenff.str_path"),
    ({"cgenff_mol2_path": "other.mol2"}, "cgenff.mol2_path"),
    ({"cgenff_resname": "LIG2"}, "cgenff.resname"),
    ({"cgenff_ff_dir": "/ff/other"}, "cgenff.ff_dir"),
    ({"cgenff_err_path": "other.err"}, "cgenff.err_path"),
    ({"charmm_gui_ligand_resname": "LIG2"}, "charmm_gui.ligand_resname"),
], ids=lambda v: v if isinstance(v, str) else None)
def test_a_changed_chemistry_value_is_refused_and_named(tmp_path, overrides, named):
    text = _refusal(_recorded(tmp_path, _config()), _config(**overrides))
    assert "does not match" in text
    assert named in text


@pytest.mark.parametrize("field", ["directory", "ligand_rtf", "ligand_sdf"])
def test_a_changed_charmm_gui_project_file_is_refused_and_named(tmp_path, field):
    base = dict(directory="/cg/job", ligand_rtf="/cg/job/jz4/jz4.rtf", ligand_sdf="/cg/job/jz4/jz4.sdf")
    changed = {**base, field: "/elsewhere/x"}
    text = _refusal(
        _recorded(tmp_path, _config(charmm_gui_project=SimpleNamespace(**base))),
        _config(charmm_gui_project=SimpleNamespace(**changed)),
    )
    assert f"charmm_gui.files.{field}" in text


def test_a_charmm_gui_project_appearing_where_there_was_none_is_refused(tmp_path):
    text = _refusal(_recorded(tmp_path, _config()), _config(charmm_gui_project=SimpleNamespace(directory="/cg")))
    assert "charmm_gui.files" in text


def test_tool_locations_do_not_enter_the_fingerprint():
    """Like `gmx_bin`: where a tool lives does not change the simulated system."""

    snapshot = _snapshot_effective_config(_config(acpype_bin="/a/acpype", cgenff_charmm2gmx_script="/b/x.py"))
    assert "acpype_bin" not in snapshot and "cgenff_charmm2gmx_script" not in snapshot
    assert not any(key.startswith("analysis") for key in snapshot)


# ---- back-compatibility with records written before this change ------------


def _record_without_new_keys(config) -> MDRunProvenance:
    full = MDRunProvenance.capture(config)
    old = {k: v for k, v in full.effective_config.items() if k not in NEW_KEYS}
    assert set(old) < set(full.effective_config)
    return MDRunProvenance(dock2md_version=full.dock2md_version, effective_config=old)


def test_a_record_without_the_new_keys_is_accepted_whatever_they_now_are():
    changed = _config(
        metal_site_policy="acknowledge", openff_offxml="x.offxml", cgenff_resname="ZZZ",
        ligand_resname_override="JZ4", charmm_gui_project=SimpleNamespace(directory="/cg"),
    )
    _record_without_new_keys(_config()).check_compatible(changed)


def test_a_record_without_the_new_keys_still_refuses_a_changed_protocol():
    text = _refusal(_record_without_new_keys(_config()), _config(protocol={"temperature_k": 310.0}))
    assert "protocol.temperature_k" in text


# ---- replica layout ----------------------------------------------------------


def _write_record(workspace, tmp_path):
    workspace.mkdir(parents=True, exist_ok=True)
    MDRunProvenance.capture(_config()).write(md_run_provenance_path(workspace / "md.ledger.csv"))


def test_a_one_replica_resume_of_a_multi_replica_run_is_refused(tmp_path):
    for name in ("replica_01", "replica_02", "replica_03"):
        _write_record(tmp_path / name, tmp_path)
    with pytest.raises(MDResumeError) as caught:
        check_replica_layout_for_resume(1, tmp_path)
    assert "multi-replica" in str(caught.value)


def test_a_multi_replica_resume_of_a_one_replica_run_is_refused(tmp_path):
    _write_record(tmp_path, tmp_path)
    with pytest.raises(MDResumeError) as caught:
        check_replica_layout_for_resume(3, tmp_path)
    assert "single-replica" in str(caught.value)


@pytest.mark.parametrize("recorded, declared", [(3, 5), (5, 3), (3, 3)])
def test_a_change_of_count_within_the_multi_replica_layout_is_not_refused(tmp_path, recorded, declared):
    for k in range(1, recorded + 1):
        _write_record(tmp_path / f"replica_{k:02d}", tmp_path)
    check_replica_layout_for_resume(declared, tmp_path)  # must not raise


def test_a_matching_one_replica_layout_and_an_empty_workspace_are_accepted(tmp_path):
    check_replica_layout_for_resume(1, tmp_path)
    check_replica_layout_for_resume(3, tmp_path)
    _write_record(tmp_path, tmp_path)
    check_replica_layout_for_resume(1, tmp_path)


def test_a_workspace_holding_both_layouts_is_resumable_under_either_count(tmp_path):
    """A fresh run of one layout into a used workspace leaves the other layout's record behind."""

    _write_record(tmp_path, tmp_path)
    _write_record(tmp_path / "replica_01", tmp_path)
    check_replica_layout_for_resume(1, tmp_path)
    check_replica_layout_for_resume(3, tmp_path)


def test_two_real_charmm_gui_projects_that_differ_only_in_the_ligand_files_do_not_match():
    from pathlib import Path
    from dock2md.charmm_gui_project import CharmmGuiProject

    def project(ligand):
        d = Path("/cg/job")
        return CharmmGuiProject(
            directory=d, complex_pdb=d / "step1_pdbreader.pdb", ligand_sdf=d / ligand / f"{ligand}.sdf",
            ligand_mol2=d / ligand / f"{ligand}.mol2", ligand_rtf=d / ligand / f"{ligand}.rtf",
            ligand_prm=d / ligand / f"{ligand}.prm", cgenff_rtf=d / "toppar/a.rtf", cgenff_prm=d / "toppar/a.prm",
        )

    a = _snapshot_effective_config(_config(engine="openmm", charmm_gui_project=project("jz4")))
    b = _snapshot_effective_config(_config(engine="openmm", charmm_gui_project=project("abc")))
    assert a["charmm_gui"] != b["charmm_gui"]
