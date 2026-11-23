"""
test_dd328_provenance_v2.py

DD-328: a protocol-v2 run gets a `PROVENANCE.md`.

Probed before the change: `write_provenance_markdown` read
`md_stage.derived_parameters` directly, which `MDStageDetailV2` does not
carry (v2 records its own per-stage facts instead), so rendering a v2
manifest raised `AttributeError`. `md_run_orchestrator` writes the
document best-effort inside a `try`/`except`, so a real v2 run completed
and simply had no `PROVENANCE.md` at all (reproduced on head `6397d9c`
with a bare `MDStageDetailV2` manifest through the renderer).

The fix reads the field tolerantly -- the way `md_stage.execution` is
already read for the same reason -- so a v2 run renders every section it
can fill and omits the v1-shaped ones ("Equilibration and production",
"User-specified vs. Dock2MD-derived parameters"), which have no v2
analog. The renderer's own rule still holds: a value that was not
captured is omitted, never rendered as a placeholder.

What must not change: a v1 manifest renders both sections exactly as
before, and a v2 document must not invent v1 numbers.
"""

from __future__ import annotations

from pathlib import Path

from dock2md.publication_provenance import write_provenance_markdown
from dock2md.run_manifest import MDStageDetail, MDStageDetailV2, RunManifest

V1_ONLY_SECTIONS = (
    "### Equilibration and production",
    "### User-specified vs. Dock2MD-derived parameters",
)


def _manifest(stage) -> RunManifest:
    return RunManifest(command="md_run", dock2md_version="0.4.0", md_stage=stage)


def _provenance(tmp_path, stage) -> str:
    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, _manifest(stage),
        run_manifest_path=tmp_path / "run_manifest.json",
        citation_path=tmp_path / "CITATION.txt",
    )
    return path.read_text()


def _v2_stage() -> MDStageDetailV2:
    return MDStageDetailV2(
        force_field_family="GAFF2",
        stage_status={"em": "completed", "production_v2": "completed"},
        effective_mdp={"production": {"nsteps": 500000, "dt": 0.004, "ref_t": 300}},
        restraint_k_per_stage={"nvt": 400.0, "production_v2": 0.0},
        define_per_stage={"nvt": "-DPOSRES", "production_v2": ""},
    )


def _v1_stage() -> MDStageDetail:
    return MDStageDetail(
        force_field_family="GAFF2",
        stage_status={"em": "completed", "production": "completed"},
        derived_parameters={
            "production": {
                "user_declared": {
                    "production_length_ns": 20,
                    "timestep_fs": 2.0,
                    "temperature_k": 300,
                    "tcoupl": "v-rescale",
                },
                "dock2md_derived": {},
            },
        },
    )


def test_a_v2_run_gets_a_provenance_document(tmp_path):
    # The DD-328 crash: the renderer raised AttributeError here, and the
    # orchestrator's best-effort write turned that into no document.
    text = _provenance(tmp_path, _v2_stage())
    assert text.startswith("# Dock2MD Run Summary")
    assert "## Molecular Dynamics" in text
    assert "## Methods summary" in text


def test_the_v1_shaped_sections_are_absent_rather_than_raised_for(tmp_path):
    text = _provenance(tmp_path, _v2_stage())
    for section in V1_ONLY_SECTIONS:
        assert section not in text


def test_the_sections_v2_can_fill_are_still_rendered(tmp_path):
    text = _provenance(tmp_path, _v2_stage())
    assert "### Stage status" in text
    assert "- em: completed" in text
    assert "- production_v2: completed" in text
    assert "- Force-field family: GAFF2" in text
    # v2 carries `effective_mdp` itself, so the effective-parameters
    # table is v2 content, not a v1 leftover.
    assert "### Effective simulation parameters" in text
    assert "`dt` | 0.004" in text


def test_a_v1_manifest_still_renders_both_sections(tmp_path):
    text = _provenance(tmp_path, _v1_stage())
    for section in V1_ONLY_SECTIONS:
        assert section in text
    assert "- Production: 20 ns" in text
    assert "**production**" in text
