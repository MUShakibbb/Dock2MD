"""
test_dd325_resume_fingerprint.py

DD-325 (a) and (c): the `--resume` fingerprint now holds the engine, the
`solvation` mapping and the scientific `openmm.*` values, and the refusal names
what changed.

Probed before the change: a finished 0.9 nm run resumed with a 1.5 nm margin
exited 0, left the trajectory byte-identical, and regenerated a manifest and
methods paragraph describing a 45,761-atom system that was never run; an engine
switch failed in analysis with a message about the plan.

The part that must NOT change is back-compatibility: a record written before
this change has no `engine`/`solvation`/`openmm` key, and that means "not
recorded", not "was None".
"""

from __future__ import annotations

import json
from dataclasses import replace

import pytest

from dock2md.exceptions import MDResumeError
from dock2md.md_resume import MDRunProvenance, _snapshot_effective_config
from tests.unit.test_md_resume import _config
from tests.unit.test_md_run_orchestrator_dispatch import _make_config


def _recorded(tmp_path, config) -> MDRunProvenance:
    path = tmp_path / "prov.json"
    MDRunProvenance.capture(config).write(path)
    return MDRunProvenance.read(path)  # through JSON, as a real resume reads it


def _refusal(record: MDRunProvenance, config) -> MDResumeError:
    with pytest.raises(MDResumeError) as caught:
        record.check_compatible(config)
    return caught.value


def _text(error: MDResumeError) -> str:
    return " | ".join(str(part) for part in (error, getattr(error, "expected", ""), getattr(error, "found", ""), getattr(error, "fix_suggestion", "")))


# ---- what is now caught ---------------------------------------------------


def test_the_unchanged_configuration_is_accepted(tmp_path):
    _recorded(tmp_path, _config(engine="openmm", solvation={"box": {"distance_nm": 0.9}})).check_compatible(
        _config(engine="openmm", solvation={"box": {"distance_nm": 0.9}}),
    )


def test_a_changed_engine_is_refused_and_named(tmp_path):
    error = _refusal(_recorded(tmp_path, _config(engine="openmm")), _config(engine="gromacs"))
    text = _text(error)
    assert "does not match" in text
    assert "engine = 'openmm'" in text and "engine = 'gromacs'" in text
    assert "new workspace" in text  # the fix names the real cause, not the plan or a missing .xtc


@pytest.mark.parametrize("mutate", [
    lambda s: {**s, "box": {**s["box"], "distance_nm": 1.5}},
    lambda s: {**s, "box": {**s["box"], "type": "dodecahedron"}},
    lambda s: {**s, "ions": {"concentration_m": 0.15}},
], ids=["box-distance", "box-type", "ion-concentration"])
def test_a_changed_solvation_value_is_refused(tmp_path, mutate):
    base = {"box": {"type": "cubic", "distance_nm": 0.9}, "ions": {"concentration_m": 0.0}}
    error = _refusal(_recorded(tmp_path, _config(solvation=base)), _config(solvation=mutate(base)))
    assert "solvation" in _text(error)


def test_the_refusal_shows_only_what_differs(tmp_path):
    base = {"box": {"type": "cubic", "distance_nm": 0.9}}
    error = _refusal(
        _recorded(tmp_path, _config(solvation=base)),
        _config(solvation={"box": {"type": "cubic", "distance_nm": 1.5}}),
    )
    text = _text(error)
    assert "solvation.box.distance_nm = 0.9" in text and "solvation.box.distance_nm = 1.5" in text
    assert "cubic" not in text  # the unchanged box type is not echoed back


@pytest.mark.parametrize("overrides", [
    {"openmm_friction_per_ps": 5.0},
    {"openmm_protein_forcefield_files": ("amber99sb.xml", "amber99sb/tip3p.xml")},
    {"openmm_small_molecule_forcefield_overrides": {"OpenFF": "openff-2.1.0"}},
], ids=["friction", "protein-ff-files", "small-molecule-ff"])
def test_a_changed_scientific_openmm_value_is_refused(tmp_path, overrides):
    error = _refusal(_recorded(tmp_path, _config(engine="openmm")), _config(engine="openmm", **overrides))
    assert "openmm" in _text(error)


def test_a_tuple_in_the_configuration_matches_the_list_the_record_reads_back_as(tmp_path):
    config = _config(engine="openmm", openmm_protein_forcefield_files=("a.xml", "b.xml"))
    _recorded(tmp_path, config).check_compatible(config)  # must not raise: tuple vs JSON list


def test_a_changed_protocol_is_still_refused_with_the_changed_key_named(tmp_path):
    error = _refusal(_recorded(tmp_path, _config()), _config(protocol={"temperature_k": 310.0}))
    text = _text(error)
    assert "protocol.temperature_k = 300.0" in text and "protocol.temperature_k = 310.0" in text


# ---- what must NOT be caught ----------------------------------------------


def test_operational_openmm_settings_may_differ_on_resume():
    """Switching platform is how a run continues after a GPU fault; intervals only change cadence."""

    config = _make_config_openmm()
    record = MDRunProvenance.capture(config)
    for changed in (
        replace(config, openmm_platform="CUDA"),
        replace(config, openmm_checkpoint_interval_steps=1000),
        replace(config, openmm_state_report_interval_steps=250),
        replace(config, resume=True, nt=6, gmx_bin="/usr/bin/gmx"),
    ):
        record.check_compatible(changed)


def _make_config_openmm():
    import tempfile
    from pathlib import Path

    return _make_config(Path(tempfile.mkdtemp()), mode="apo", engine="openmm")


# ---- back-compatibility with records written before this change ------------


OLD_KEYS = ("docked_complex_path", "force_field_family", "identifier", "mode", "protocol",
            "receptor_path", "reference_ligand_path")


def _old_format_record(config) -> MDRunProvenance:
    full = MDRunProvenance.capture(config)
    old = {k: v for k, v in full.effective_config.items() if k in OLD_KEYS}
    assert set(old) == set(OLD_KEYS), "the fixture must be the seven-key record DD-069 wrote"
    return MDRunProvenance(dock2md_version=full.dock2md_version, effective_config=old)


# DD-330: an OpenMM run is built at the force field's own cutoff now and was built at 1.0 nm before, so a
# record of the earlier kind is accepted only by a config that declares the cutoff it was built at. The
# property these tests pin, that the keys a record does not hold are not compared, is unchanged.
_OLD_OPENMM_CUTOFF = {"temperature_k": 300.0, "advanced": {"cutoff_nm": 1.0}}


@pytest.mark.parametrize("config", [
    _config(),
    _config(engine="openmm", protocol=_OLD_OPENMM_CUTOFF),
    _config(
        engine="openmm", protocol=_OLD_OPENMM_CUTOFF, solvation={"box": {"distance_nm": 1.5}},
        openmm_friction_per_ps=5.0,
    ),
], ids=["gromacs", "openmm", "any-new-values"])
def test_a_record_without_the_new_keys_is_accepted_whatever_they_now_are(config):
    """Absent means 'not recorded, do not compare'. Without this every earlier run becomes unresumable."""

    _old_format_record(_config()).check_compatible(config)


def test_a_record_without_the_new_keys_still_refuses_a_changed_protocol():
    error = _refusal(_old_format_record(_config()), _config(protocol={"temperature_k": 310.0}))
    assert "protocol.temperature_k" in _text(error)


def test_a_real_seven_key_record_on_disk_round_trips(tmp_path):
    path = tmp_path / "old.json"
    path.write_text(json.dumps({
        "dock2md_version": MDRunProvenance.capture(_config()).dock2md_version,
        "effective_config": {k: v for k, v in _snapshot_effective_config(_config()).items() if k in OLD_KEYS},
    }))
    MDRunProvenance.read(path).check_compatible(
        _config(engine="openmm", protocol=_OLD_OPENMM_CUTOFF, solvation={"box": {"distance_nm": 2.0}}),
    )
