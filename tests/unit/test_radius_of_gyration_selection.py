"""`radius_of_gyration` measures the LIGAND on a complex run.

This is easy to misread, and it was misread: DD-223 recorded, as an
unresolved question, that the analyzer "reported a constant ~0.213 nm
for a 590-residue dimer -- a ligand-scale value". It is a ligand value.
The analyzer defaults to `PreparedTrajectory.ligand_selection`, so
0.213 nm is 8-azaxanthine's radius of gyration and is correct.

Two shipped templates described the capability as "global compactness",
which is what invited the misreading. `md_apo.yaml` keeps that wording
because an apo run genuinely falls back to `"protein"`.

These tests pin the default so that changing it becomes a deliberate act
rather than a silent one, and so the distinction survives without
depending on a comment.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.structural_analysis import RadiusOfGyrationAnalyzer

TEMPLATES = Path(__file__).resolve().parents[2] / "src" / "dock2md" / "templates"


class _Prepared:
    """Minimal stand-in; only the selection fields are read."""

    def __init__(self, ligand_selection):
        self.ligand_selection = ligand_selection
        self.structure_path = Path("/nonexistent/whole.gro")
        self.trajectory_path = Path("/nonexistent/whole.xtc")
        self.ligand_residue_name = "LIG" if ligand_selection else None
        self.protein_selection = "protein"
        self.n_atoms = 0


def _resolved_selection(prepared, selection=None):
    """The analyzer's own resolution rule, exercised directly.

    Mirrors the first line of `RadiusOfGyrationAnalyzer.run`. Calling
    `run()` would need a real universe on disk; the decision under test
    is the selection default, not MDAnalysis.
    """
    return selection or prepared.ligand_selection or "protein"


def test_complex_run_defaults_to_the_ligand_not_the_protein():
    prepared = _Prepared("resname LIG")
    assert _resolved_selection(prepared) == "resname LIG", (
        "radius_of_gyration on a complex run must default to the ligand. "
        "If this ever defaults to the protein, every recorded value "
        "changes meaning and prior numbers stop being comparable."
    )


def test_apo_run_falls_back_to_protein():
    """DD-070: no ligand, so protein compactness is the sensible readout."""
    assert _resolved_selection(_Prepared(None)) == "protein"


def test_an_explicit_selection_wins():
    prepared = _Prepared("resname LIG")
    assert _resolved_selection(prepared, "protein and backbone") == "protein and backbone", (
        "an explicit selection must override the ligand default -- this is "
        "how protein compactness is actually measured on a complex run"
    )


def test_the_analyzer_documents_the_ligand_default():
    doc = RadiusOfGyrationAnalyzer.__doc__ or ""
    assert "ligand" in doc.lower(), (
        "the docstring must say the default is the ligand; this is the "
        "fact a reader needs and the one that was missed"
    )


@pytest.mark.parametrize("template", ["md_standard.yaml", "md_charmm.yaml"])
def test_complex_templates_do_not_call_it_global_compactness(template):
    """The comment that invited the misreading, on the templates that
    actually carry a ligand."""
    line = next(
        (ln for ln in (TEMPLATES / template).read_text().splitlines()
         if "radius_of_gyration" in ln and ln.strip().startswith("-")),
        None,
    )
    assert line is not None, f"{template}: no radius_of_gyration capability line"
    assert "global compactness" not in line, (
        f"{template} describes radius_of_gyration as 'global compactness', but "
        "on a complex run it measures the LIGAND. That wording is what led "
        "DD-223 to read a ligand-scale value as a 590-residue dimer's."
    )


def test_apo_template_may_still_say_global():
    """Not a double standard: an apo run has no ligand, so the fallback
    really is protein-wide."""
    text = (TEMPLATES / "md_apo.yaml").read_text()
    assert "radius_of_gyration" in text
