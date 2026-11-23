"""
F-V1: `PROVENANCE.md`'s "## Configuration" heading was left empty on an MD run.
The qualification (G-01) found the run's configuration only in
`md.ledger.run_provenance.json`, and nothing in the methods record said so.
"""

from __future__ import annotations

import re

from dock2md.publication_provenance import write_provenance_markdown
from dock2md.run_manifest import MDStageDetail, RunManifest


def _render(tmp_path, manifest):
    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, manifest,
        run_manifest_path=tmp_path / "run_manifest.json",
        citation_path=tmp_path / "CITATION.txt",
    )
    return path.read_text(encoding="utf-8")


def _configuration_section(text: str) -> str:
    match = re.search(r"## Configuration\n(.*?)(?=\n## |\Z)", text, re.S)
    assert match, "no Configuration section"
    return match.group(1).strip()


def test_an_md_run_says_where_its_configuration_is_recorded(tmp_path):
    manifest = RunManifest()
    manifest.dock2md_version = "0.3.0"
    manifest.md_stage = MDStageDetail(force_field_family="GAFF2", effective_mdp={"nvt": {"dt": "0.002"}})
    section = _configuration_section(_render(tmp_path, manifest))
    assert section, "the Configuration section is empty"
    assert "md.ledger.run_provenance.json" in section
    assert "Molecular Dynamics section" in section


def test_a_run_with_nothing_to_report_says_so_instead_of_an_empty_heading(tmp_path):
    manifest = RunManifest()
    manifest.dock2md_version = "0.3.0"
    assert _configuration_section(_render(tmp_path, manifest)) == "Not recorded for this run."
