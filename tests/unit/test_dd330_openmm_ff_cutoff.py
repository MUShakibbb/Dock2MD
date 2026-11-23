"""
test_dd330_openmm_ff_cutoff.py

DD-330: an OpenMM run's non-bonded cutoff is the force field's own (`ForceFieldPolicy.cutoff_nm`,
DD-136) unless `protocol.advanced.cutoff_nm` is declared, as `engine: gromacs` has always had it.
Before this, OpenMM built every system at 1.0 nm whatever the force field (GAFF2 and CHARMM 1.2 nm,
OpenFF 0.9 nm under GROMACS) and neither the manifest nor `PROVENANCE.md` recorded the cutoff at all.

The check on the system is on the serialized `NonbondedForce`, not on a recorded setting.
"""

from __future__ import annotations

import shutil
from pathlib import Path
from types import SimpleNamespace

import pytest

from dock2md.force_field_policy import get_receptor_policy
from dock2md.md_run_orchestrator import (
    _build_preparation_backend, _openmm_execution_record, _openmm_nonbonded_cutoff,
)
from dock2md.md_workflow_config import load_md_workflow_config
from dock2md.publication_provenance import write_provenance_markdown
from dock2md.run_manifest import MDStageDetail, RunManifest

RECEPTOR = Path(__file__).parent.parent / "fixtures" / "rdock" / "1YET_receptor.pdb"
FAMILIES = ("GAFF2", "CGenFF", "OpenFF", "CHARMM")


def _config(family: str, advanced=None):
    protocol = {"advanced": advanced} if advanced is not None else {}
    return SimpleNamespace(force_field_family=family, protocol=protocol)


def _yaml(tmp_path: Path, family_block: str, protocol_block: str = "  temperature_k: 300.0\n") -> Path:
    shutil.copy(RECEPTOR, tmp_path / "receptor.pdb")
    path = tmp_path / "md.yaml"
    path.write_text(
        "engine: openmm\n"
        f"force_field:\n{family_block}"
        "input:\n  apo:\n    file: receptor.pdb\n"
        f"protocol:\n{protocol_block}"
        "output:\n  workspace: run_output\n",
        encoding="utf-8",
    )
    return path


# ---- the cutoff of a run -------------------------------------------------------------------


@pytest.mark.parametrize("family", FAMILIES)
def test_the_cutoff_is_the_force_fields_own(family):
    value, source = _openmm_nonbonded_cutoff(_config(family))
    assert value == get_receptor_policy(family, require_ff_dir=False).cutoff_nm
    assert source == "force-field policy (DD-136)"


def test_the_values_are_the_ones_gromacs_uses():
    assert [_openmm_nonbonded_cutoff(_config(f))[0] for f in ("GAFF2", "OpenFF", "CHARMM", "CGenFF")] == [1.2, 0.9, 1.2, 1.2]


@pytest.mark.parametrize("family", FAMILIES)
def test_a_declared_cutoff_wins_and_says_so(family):
    value, source = _openmm_nonbonded_cutoff(_config(family, {"cutoff_nm": 1.0}))
    assert (value, source) == (1.0, "protocol.advanced.cutoff_nm")


def test_a_declared_integer_cutoff_is_a_float():
    assert isinstance(_openmm_nonbonded_cutoff(_config("GAFF2", {"cutoff_nm": 1}))[0], float)


def test_other_advanced_keys_do_not_count_as_a_declared_cutoff():
    assert _openmm_nonbonded_cutoff(_config("OpenFF", {"tau_t_ps": 0.1}))[1] == "force-field policy (DD-136)"


# ---- it reaches the backend, through the caller's own path ------------------------------------


GAFF2 = "  gaff2:\n    enabled: true\n"
OPENFF = "  openff:\n    enabled: true\n"


@pytest.mark.parametrize("block, expected", [(GAFF2, 1.2), (OPENFF, 0.9)], ids=["gaff2", "openff"])
def test_the_yaml_reaches_the_backend_with_the_force_fields_cutoff(tmp_path, block, expected):
    backend = _build_preparation_backend(load_md_workflow_config(_yaml(tmp_path, block)), None)
    assert backend.cutoff_nm == pytest.approx(expected)


def test_a_declared_cutoff_reaches_the_backend_unchanged(tmp_path):
    config = load_md_workflow_config(_yaml(tmp_path, GAFF2, "  temperature_k: 300.0\n  advanced:\n    cutoff_nm: 1.0\n"))
    assert _build_preparation_backend(config, None).cutoff_nm == pytest.approx(1.0)


def test_the_gromacs_backend_is_untouched(tmp_path):
    shutil.copy(RECEPTOR, tmp_path / "receptor.pdb")
    path = tmp_path / "md.yaml"
    path.write_text(
        "engine: gromacs\nforce_field:\n  gaff2:\n    enabled: true\ninput:\n  apo:\n    file: receptor.pdb\n"
        "protocol:\n  temperature_k: 300.0\noutput:\n  workspace: run_output\n", encoding="utf-8",
    )
    backend = _build_preparation_backend(load_md_workflow_config(path), None)
    assert not hasattr(backend, "cutoff_nm")


def test_a_backend_built_directly_keeps_its_own_fallback():
    """The fallback is for a caller that does not go through `md run`; DD-301's test pins it."""

    from dock2md.openmm_backend import OpenMMPreparationBackend

    assert OpenMMPreparationBackend().cutoff_nm == 1.0


def test_the_system_is_built_at_the_force_fields_cutoff(tmp_path):
    """On the serialized force, as DD-301 checks it."""

    from openmm import NonbondedForce, XmlSerializer, unit

    backend = _build_preparation_backend(load_md_workflow_config(_yaml(tmp_path, GAFF2)), None)
    backend.padding_nm = 0.5  # small, for speed
    prepared = backend.prepare_apo(RECEPTOR, "GAFF2", tmp_path / "prep")
    system = XmlSerializer.deserialize(Path(prepared.topology_path).read_text(encoding="utf-8"))
    force = next(f for f in system.getForces() if isinstance(f, NonbondedForce))
    assert force.getCutoffDistance().value_in_unit(unit.nanometer) == pytest.approx(1.2)


def test_an_earlier_prepared_system_at_another_cutoff_is_not_reused():
    """DD-306's fingerprint holds the cutoff, so a workspace prepared at 1.0 nm prepares again at 1.2 nm."""

    from dock2md.openmm_backend import OpenMMPreparationBackend

    old, new = OpenMMPreparationBackend(cutoff_nm=1.0), OpenMMPreparationBackend(cutoff_nm=1.2)
    assert old._input_fingerprint("same inputs") != new._input_fingerprint("same inputs")


# ---- it is recorded and stated -----------------------------------------------------------------


def _execution():
    from dock2md.execution_preferences import DevicePreference, OpenMMResolvedExecution

    return OpenMMResolvedExecution(
        device_preference=DevicePreference.CPU, platform_name="CPU", platform_source="device",
        available_platforms=("Reference", "CPU"),
    )


def test_the_execution_record_carries_the_cutoff_and_where_it_came_from():
    pytest.importorskip("openmm")
    record = _openmm_execution_record(_execution(), SimpleNamespace(friction_per_ps=1.0), (1.2, "force-field policy (DD-136)"))
    assert record["realization"]["nonbonded_cutoff_nm"] == 1.2
    assert record["realization"]["nonbonded_cutoff_source"] == "force-field policy (DD-136)"
    assert record["realization"]["thermostat"] == "LangevinMiddleIntegrator"  # DD-322's content is untouched


def test_no_cutoff_given_records_none():
    pytest.importorskip("openmm")
    record = _openmm_execution_record(_execution(), SimpleNamespace(friction_per_ps=1.0))
    assert "nonbonded_cutoff_nm" not in record["realization"]


def _provenance(tmp_path, stage) -> str:
    path = tmp_path / "PROVENANCE.md"
    manifest = RunManifest()
    manifest.dock2md_version = "0.3.0rc2"
    manifest.md_stage = stage
    write_provenance_markdown(
        path, manifest, run_manifest_path=tmp_path / "run_manifest.json", citation_path=tmp_path / "CITATION.txt",
    )
    return path.read_text()


def _stage(cutoff):
    pytest.importorskip("openmm")
    return MDStageDetail(
        force_field_family="GAFF2", gromacs_version="openmm 8.5.2",
        execution=_openmm_execution_record(_execution(), SimpleNamespace(friction_per_ps=1.0), cutoff),
    )


def test_the_provenance_states_the_cutoff_and_its_source(tmp_path):
    text = _provenance(tmp_path, _stage((1.2, "force-field policy (DD-136)")))
    assert "- Non-bonded (OpenMM): PME, cutoff 1.2 nm (from force-field policy (DD-136))." in text
    assert "Coupling (OpenMM)" in text  # DD-322's line stays


def test_a_declared_cutoff_is_attributed_to_the_declaration(tmp_path):
    assert "cutoff 1.0 nm (from protocol.advanced.cutoff_nm)" in _provenance(tmp_path, _stage((1.0, "protocol.advanced.cutoff_nm")))


def test_a_manifest_without_the_cutoff_renders_no_line(tmp_path):
    assert "Non-bonded (OpenMM)" not in _provenance(tmp_path, _stage(None))


def test_a_gromacs_run_gets_no_openmm_cutoff_line(tmp_path):
    assert "Non-bonded (OpenMM)" not in _provenance(tmp_path, MDStageDetail(force_field_family="GAFF2", gromacs_version="2026.3"))


# ---- resuming a run built before DD-330 -----------------------------------------------------------
#
# The cutoff is not a function of the YAML's visible keys: a workspace prepared before this change holds a
# 1.0 nm system, and a resume that re-prepared at the force field's 1.2 nm would regenerate the system under
# the trajectory it describes (the failure DD-306 and DD-324 exist to prevent).


def _resume_config(**overrides):
    from tests.unit.test_md_resume import _config

    overrides.setdefault("engine", "openmm")
    return _config(**overrides)


def _old_openmm_record(config):
    """A record as written before DD-330: the DD-325 `openmm` keys, no cutoff among them."""

    from dock2md.md_resume import MDRunProvenance

    full = MDRunProvenance.capture(config)
    effective = dict(full.effective_config)
    effective["openmm"] = {k: v for k, v in effective["openmm"].items() if k != "nonbonded_cutoff_nm"}
    assert "nonbonded_cutoff_nm" not in effective["openmm"]
    return MDRunProvenance(dock2md_version=full.dock2md_version, effective_config=effective)


def test_the_fingerprint_holds_the_cutoff_of_an_openmm_run_and_only_of_one():
    from dock2md.md_resume import _snapshot_effective_config

    assert _snapshot_effective_config(_resume_config())["openmm"]["nonbonded_cutoff_nm"] == 1.2
    assert "nonbonded_cutoff_nm" not in _snapshot_effective_config(_resume_config(engine="gromacs"))["openmm"]


def test_a_declared_cutoff_is_what_the_fingerprint_holds():
    from dock2md.md_resume import _snapshot_effective_config

    config = _resume_config(protocol={"temperature_k": 300.0, "advanced": {"cutoff_nm": 1.0}})
    assert _snapshot_effective_config(config)["openmm"]["nonbonded_cutoff_nm"] == 1.0


def test_a_run_started_before_dd330_is_not_resumed_under_the_new_cutoff():
    from dock2md.exceptions import MDResumeError

    record = _old_openmm_record(_resume_config())
    with pytest.raises(MDResumeError) as caught:
        record.check_compatible(_resume_config())
    error = caught.value
    text = " | ".join(str(p) for p in (error, getattr(error, "expected", ""), getattr(error, "found", ""), getattr(error, "fix_suggestion", "")))
    assert "openmm.nonbonded_cutoff_nm = 1.0" in text and "openmm.nonbonded_cutoff_nm = 1.2" in text
    assert "protocol.advanced.cutoff_nm: 1.0" in text  # the way to carry on


def test_it_resumes_once_the_old_cutoff_is_declared():
    record = _old_openmm_record(_resume_config())
    record.check_compatible(_resume_config(protocol={"temperature_k": 300.0, "advanced": {"cutoff_nm": 1.0}}))  # must not raise


def test_a_run_started_after_dd330_resumes_unchanged(tmp_path):
    from dock2md.md_resume import MDRunProvenance

    path = tmp_path / "prov.json"
    MDRunProvenance.capture(_resume_config()).write(path)
    MDRunProvenance.read(path).check_compatible(_resume_config())  # must not raise


def test_the_hint_is_only_given_when_the_cutoff_is_the_only_difference():
    from dock2md.exceptions import MDResumeError

    record = _old_openmm_record(_resume_config())
    with pytest.raises(MDResumeError) as caught:
        record.check_compatible(_resume_config(protocol={"temperature_k": 310.0}))
    assert "protocol.advanced.cutoff_nm: 1.0" not in str(getattr(caught.value, "fix_suggestion", ""))


def test_a_gromacs_record_is_unaffected():
    from dock2md.md_resume import MDRunProvenance

    MDRunProvenance.capture(_resume_config(engine="gromacs")).check_compatible(_resume_config(engine="gromacs"))


def _pre_dd325_record(config):
    """Written before DD-325: no `engine`, no `solvation`, no `openmm`, so the record does not say it was OpenMM."""

    from dock2md.md_resume import MDRunProvenance

    full = MDRunProvenance.capture(config)
    old_keys = ("docked_complex_path", "force_field_family", "identifier", "mode", "protocol", "receptor_path", "reference_ligand_path")
    return MDRunProvenance(
        dock2md_version=full.dock2md_version,
        effective_config={k: v for k, v in full.effective_config.items() if k in old_keys},
    )


def test_a_record_that_predates_the_openmm_keys_altogether_is_not_resumed_under_a_new_cutoff():
    """Such a run (made between DD-306 and DD-325, or by the rc.2 release) was built at 1.0 nm; re-preparing at 1.2 would replace its system."""

    from dock2md.exceptions import MDResumeError

    record = _pre_dd325_record(_resume_config())
    with pytest.raises(MDResumeError) as caught:
        record.check_compatible(_resume_config())
    assert "openmm.nonbonded_cutoff_nm = 1.0" in str(getattr(caught.value, "expected", ""))
    # ...and the rest of the `openmm` keys it does not hold stay 'not recorded, not compared'
    record.check_compatible(_resume_config(protocol={"temperature_k": 300.0, "advanced": {"cutoff_nm": 1.0}}))  # must not raise


def test_a_pre_dd325_record_that_declared_a_cutoff_resumes_with_it():
    declared = _resume_config(protocol={"temperature_k": 300.0, "advanced": {"cutoff_nm": 1.2}})
    _pre_dd325_record(declared).check_compatible(declared)  # must not raise


def test_the_hint_names_the_cutoff_the_run_was_built_at_not_always_one_nm():
    from dock2md.exceptions import MDResumeError
    from dock2md.md_resume import MDRunProvenance

    # a run that declared 1.2 originally, resumed with 0.9: the hint says 1.2, not 1.0
    record = _old_openmm_record(_resume_config(protocol={"temperature_k": 300.0, "advanced": {"cutoff_nm": 1.2}}))
    with pytest.raises(MDResumeError) as caught:
        record.check_compatible(_resume_config(protocol={"temperature_k": 300.0, "advanced": {"cutoff_nm": 0.9}}))
    hint = str(getattr(caught.value, "fix_suggestion", ""))
    assert "protocol.advanced.cutoff_nm: 1.2" in hint and "protocol.advanced.cutoff_nm: 1.0" not in hint

    # a run written after DD-330 and resumed with a different declared cutoff: the same, and no 'before DD-330' story
    record = MDRunProvenance.capture(_resume_config())
    with pytest.raises(MDResumeError) as caught:
        record.check_compatible(_resume_config(protocol={"temperature_k": 300.0, "advanced": {"cutoff_nm": 1.0}}))
    hint = str(getattr(caught.value, "fix_suggestion", ""))
    assert "protocol.advanced.cutoff_nm: 1.2" in hint and "before DD-330" not in hint


def test_a_damaged_record_is_refused_not_a_crash():
    from dock2md.exceptions import MDResumeError
    from dock2md.md_resume import MDRunProvenance

    record = _old_openmm_record(_resume_config())
    record.effective_config["protocol"] = "not a mapping"
    with pytest.raises(MDResumeError):
        record.check_compatible(_resume_config())


def test_the_declared_key_is_not_compared_a_second_time_once_the_effective_cutoff_is():
    """A run that declared 1.2 and one that gets 1.2 from the force field built the same system."""

    declared = _resume_config(protocol={"temperature_k": 300.0, "advanced": {"cutoff_nm": 1.2}})
    from dock2md.md_resume import MDRunProvenance

    MDRunProvenance.capture(declared).check_compatible(_resume_config())  # must not raise
    MDRunProvenance.capture(_resume_config()).check_compatible(declared)  # nor this way round


def test_an_old_record_that_declared_a_cutoff_resumes_with_that_cutoff_and_not_another():
    from dock2md.exceptions import MDResumeError

    declared_12 = _resume_config(protocol={"temperature_k": 300.0, "advanced": {"cutoff_nm": 1.2}})
    record = _old_openmm_record(declared_12)
    record.check_compatible(declared_12)  # must not raise
    with pytest.raises(MDResumeError):
        record.check_compatible(_resume_config(protocol={"temperature_k": 300.0, "advanced": {"cutoff_nm": 0.9}}))


def test_other_advanced_keys_are_still_compared():
    from dock2md.exceptions import MDResumeError
    from dock2md.md_resume import MDRunProvenance

    record = MDRunProvenance.capture(_resume_config(protocol={"temperature_k": 300.0, "advanced": {"cutoff_nm": 1.2}}))
    with pytest.raises(MDResumeError):
        record.check_compatible(_resume_config(protocol={"temperature_k": 300.0, "advanced": {"cutoff_nm": 1.2, "tau_t_ps": 5.0}}))
