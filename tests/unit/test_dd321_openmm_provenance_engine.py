"""
test_dd321_openmm_provenance_engine.py

DD-321: the provenance, methods sentence and citation of an OpenMM run named
GROMACS as the simulation engine, because `_md_engine_identity` read the
PRESENCE of `md_stage.gromacs_version` as "this was GROMACS" and the OpenMM
backend fills that field with its own version string ("openmm 8.5.2...").

The fixtures here carry the two fields exactly as the backends write them
(`_build_openmm_stage_detail` and `OpenMMResolvedExecution.as_manifest_dict`).
The DD-098 tests that covered the OpenMM case used `gromacs_version=None`, a
state no real OpenMM run produces, so they passed while the real output was
wrong.
"""

from __future__ import annotations

import pytest

from dock2md.execution_preferences import DevicePreference, OpenMMResolvedExecution
from dock2md.publication_provenance import write_citation_file, write_provenance_markdown
from dock2md.run_manifest import MDStageDetail, RunManifest

OPENMM_VERSION_STRING = "openmm 8.5.2.dev-36a30cb"  # `_openmm_version_string()`


def _openmm_stage(*, with_execution: bool = True) -> MDStageDetail:
    execution = OpenMMResolvedExecution(
        device_preference=DevicePreference.GPU, platform_name="CUDA",
        platform_source="device", available_platforms=("Reference", "CPU", "CUDA", "OpenCL"),
    ).as_manifest_dict()
    return MDStageDetail(
        force_field_family="GAFF2",
        gromacs_version=OPENMM_VERSION_STRING,
        execution=execution if with_execution else None,
    )


def _gromacs_stage() -> MDStageDetail:
    return MDStageDetail(force_field_family="GAFF2", gromacs_version="2026.3")


def _manifest(stage: MDStageDetail) -> RunManifest:
    manifest = RunManifest()
    manifest.dock2md_version = "0.1.0"
    manifest.md_stage = stage
    return manifest


def _citation(tmp_path, stage) -> str:
    path = tmp_path / "CITATION.txt"
    write_citation_file(path, _manifest(stage))
    return path.read_text()


def _provenance(tmp_path, stage) -> str:
    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, _manifest(stage),
        run_manifest_path=tmp_path / "run_manifest.json",
        citation_path=tmp_path / "CITATION.txt",
    )
    return path.read_text()


# Both an OpenMM manifest written since DD-261 (engine recorded) and one
# written before it (engine only implied by the version string) must say OpenMM.
@pytest.mark.parametrize("with_execution", [True, False], ids=["engine-recorded", "pre-dd261-manifest"])
class TestOpenMMRun:
    def test_citation_names_openmm_with_its_homepage_and_bare_version(self, tmp_path, with_execution):
        text = _citation(tmp_path, _openmm_stage(with_execution=with_execution))
        assert "OpenMM 8.5.2.dev-36a30cb" in text
        assert "https://openmm.org/" in text

    def test_citation_does_not_name_gromacs(self, tmp_path, with_execution):
        text = _citation(tmp_path, _openmm_stage(with_execution=with_execution))
        assert "GROMACS" not in text
        assert "gromacs.org" not in text

    def test_the_engine_name_and_version_are_not_doubled(self, tmp_path, with_execution):
        text = _citation(tmp_path, _openmm_stage(with_execution=with_execution))
        assert "openmm 8.5.2" not in text  # the backend's own "openmm <v>" prefix is not echoed
        assert "OpenMM openmm" not in text

    def test_provenance_run_section_and_md_section_name_openmm(self, tmp_path, with_execution):
        text = _provenance(tmp_path, _openmm_stage(with_execution=with_execution))
        assert "- MD engine: OpenMM (8.5.2.dev-36a30cb)" in text
        assert "- OpenMM version: 8.5.2.dev-36a30cb" in text
        assert "GROMACS" not in text

    def test_methods_text_names_openmm_not_gromacs(self, tmp_path, with_execution):
        text = _provenance(tmp_path, _openmm_stage(with_execution=with_execution))
        methods = text.split("## Methods summary")[1]
        assert "Molecular dynamics simulations were performed with OpenMM 8.5.2.dev-36a30cb" in methods
        assert "GROMACS" not in methods


def test_a_gromacs_run_is_unchanged(tmp_path):
    stage = _gromacs_stage()
    assert "GROMACS 2026.3" in _citation(tmp_path, stage)
    assert "https://www.gromacs.org/" in _citation(tmp_path, stage)
    text = _provenance(tmp_path, stage)
    assert "- MD engine: GROMACS (2026.3)" in text
    assert "- GROMACS version: 2026.3" in text
    assert "OpenMM" not in text


def test_a_gromacs_run_whose_version_probe_failed_still_says_gromacs(tmp_path):
    # `_probe_gmx_version` records the word "unknown", which is truthy: the
    # engine is still GROMACS (it must not fall through to OpenMM).
    stage = MDStageDetail(force_field_family="GAFF2", gromacs_version="unknown")
    assert "GROMACS" in _citation(tmp_path, stage)
    assert "OpenMM" not in _citation(tmp_path, stage)


def test_the_recorded_engine_outranks_the_version_string(tmp_path):
    # `execution.engine` is the manifest's own discriminator (DD-261); a
    # version string that merely happens to look GROMACS-like must not win.
    stage = MDStageDetail(
        force_field_family="GAFF2", gromacs_version="8.5.2",
        execution={"engine": "openmm", "platform": "CPU"},
    )
    text = _citation(tmp_path, stage)
    assert "OpenMM 8.5.2" in text
    assert "GROMACS" not in text


def test_an_openmm_stage_with_no_version_recorded_is_still_openmm(tmp_path):
    # The pre-DD-321 behaviour for a stage with nothing recorded is kept.
    stage = MDStageDetail(force_field_family="GAFF2", gromacs_version=None)
    text = _provenance(tmp_path, stage)
    assert "- MD engine: OpenMM" in text
    assert "- OpenMM version: unknown" in text
