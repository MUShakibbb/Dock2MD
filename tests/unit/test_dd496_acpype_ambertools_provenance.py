"""
DD-496 (#602): ACPYPE (`2023.10.27`) and AmberTools (`24.8`) versions must be
recorded distinctly rather than printing AmberTools's version under the ACPYPE label.
"""

from __future__ import annotations

from pathlib import Path

from dock2md.acpype_backend import _format_acpype_tool_version
from dock2md.publication_provenance import (
    AMBERTOOLS_HOMEPAGE,
    _split_acpype_tool_version,
    format_dependency_summary_lines,
    write_citation_file,
    write_provenance_markdown,
)
from dock2md.run_manifest import MDStageDetail, RunManifest, capture_run_provenance


def test_format_acpype_tool_version_preserves_both_components():
    assert _format_acpype_tool_version("2023.10.27", "24.8") == "2023.10.27 (AmberTools 24.8)"
    assert _format_acpype_tool_version("2023.10.27", "unknown") == "2023.10.27"
    assert _format_acpype_tool_version("unknown", "24.8") == "AmberTools 24.8"
    assert _format_acpype_tool_version("unknown", "unknown") == "unknown"


def test_split_acpype_tool_version_handles_combined_and_legacy_forms():
    assert _split_acpype_tool_version("2023.10.27 (AmberTools 24.8)") == ("2023.10.27", "24.8")
    assert _split_acpype_tool_version("AmberTools 24.8") == (None, "24.8")
    assert _split_acpype_tool_version("2023.10.27") == ("2023.10.27", None)
    assert _split_acpype_tool_version("unknown") == (None, None)


def _acpype_manifest(tool_version: str) -> RunManifest:
    return RunManifest(
        dock2md_version="0.5.0",
        command="md_run",
        md_stage=MDStageDetail(
            force_field_family="GAFF2",
            gromacs_version="2026.3",
            ligand_parameterization={
                "backend_identity": "acpype_gaff2",
                "backend_tool_version": tool_version,
                "force_field_version": "2.2.20",
                "charge_method": "AM1-BCC",
                "source": "generated",
            },
            input_provenance={"receptor_force_field": "amber14sb"},
        ),
        provenance=capture_run_provenance(),
    )


def test_citation_and_summary_separate_acpype_and_ambertools(tmp_path: Path):
    manifest = _acpype_manifest("2023.10.27 (AmberTools 24.8)")
    cit_path = tmp_path / "CITATION.txt"
    prov_path = tmp_path / "PROVENANCE.md"
    write_citation_file(cit_path, manifest)
    write_provenance_markdown(prov_path, manifest, citation_path=cit_path, run_manifest_path=tmp_path / "run_manifest.json")

    cit_text = cit_path.read_text(encoding="utf-8")
    assert "ACPYPE -- 2023.10.27\n" in cit_text
    assert f"AmberTools -- 24.8\n  {AMBERTOOLS_HOMEPAGE}" in cit_text
    assert "ACPYPE -- 24.8" not in cit_text

    summary = format_dependency_summary_lines(manifest)
    assert "ACPYPE 2023.10.27" in summary
    assert "AmberTools 24.8" in summary
    assert "ACPYPE 24.8" not in summary

    prov_text = prov_path.read_text(encoding="utf-8")
    assert "acpype_gaff2 (tool version 2023.10.27 (AmberTools 24.8))" in prov_text
    assert "acpype_gaff2 (v2023.10.27 (AmberTools 24.8))" in prov_text


def test_ambertools_only_fallback_never_renders_v_ambertools(tmp_path: Path):
    manifest = _acpype_manifest("AmberTools 24.8")
    cit_path = tmp_path / "CITATION.txt"
    prov_path = tmp_path / "PROVENANCE.md"
    write_citation_file(cit_path, manifest)
    write_provenance_markdown(prov_path, manifest, citation_path=cit_path, run_manifest_path=tmp_path / "run_manifest.json")

    cit_text = cit_path.read_text(encoding="utf-8")
    assert "ACPYPE\n  https://github.com/alanwilter/acpype" in cit_text
    assert "AmberTools -- 24.8" in cit_text

    prov_text = prov_path.read_text(encoding="utf-8")
    assert "vAmberTools" not in prov_text
    assert "acpype_gaff2 (AmberTools 24.8)" in prov_text
