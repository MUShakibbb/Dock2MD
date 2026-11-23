"""
Findings from the 2026-11-12 fresh-install review (batch 1).

What is pinned:

* `md plot` misuse, the `interactions` build-mode refusal and a missing
  `fingerprint` input are typed refusals (`DOCK2MD_OUTCOME: typed_error`), not
  tracebacks labelled `unexpected_error`. The new classes stay `ValueError`, so
  code and tests that catch that keep working (pattern: DD-337).
* An unknown docking engine is refused by name, not as "valid: []".
* A receptor with no HETATM records says so, instead of printing an empty list.
* The sdist carries the files the README links to, and not the maintainer
  tooling under `colab/dev/`.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

from dock2md.exceptions import (
    Dock2MDError,
    FileMissingError,
    InteractionsConfigError,
)
from dock2md.md_plot import MdPlotError

_ROOT = Path(__file__).resolve().parents[2]


def _cli(*argv: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, "-m", "dock2md", *argv],
        capture_output=True, text=True, timeout=120,
    )


def _markers(text: str) -> list[str]:
    return [ln for ln in text.splitlines() if ln.startswith("DOCK2MD_OUTCOME:")]


@pytest.mark.parametrize("cls", [MdPlotError, InteractionsConfigError])
def test_new_typed_errors_are_still_value_errors(cls):
    assert issubclass(cls, Dock2MDError)
    assert issubclass(cls, ValueError)


def test_md_plot_with_an_unrecognised_file_name_is_a_typed_refusal(tmp_path):
    result = _cli("md", "plot", str(tmp_path / "foo.csv"), "--out", str(tmp_path / "p.png"))
    assert result.returncode == 1
    assert _markers(result.stderr) == ["DOCK2MD_OUTCOME: typed_error MdPlotError"]
    assert "Traceback" not in result.stderr


def test_interactions_mode_auto_is_a_typed_refusal(tmp_path):
    result = _cli(
        "interactions", "-r", str(tmp_path / "r.pdb"), "-d", str(tmp_path / "d.pdbqt"),
        "-l", str(tmp_path / "l.sdf"), "--mode", "auto", "-o", str(tmp_path / "o.csv"),
    )
    assert result.returncode == 1
    assert _markers(result.stderr) == ["DOCK2MD_OUTCOME: typed_error InteractionsConfigError"]
    assert "Traceback" not in result.stderr


def test_fingerprint_with_a_missing_input_is_a_typed_refusal_that_names_the_file(tmp_path):
    missing = tmp_path / "missing.csv"
    result = _cli("fingerprint", "-i", str(missing), "-s", str(tmp_path / "s.csv"),
                  "-o", str(tmp_path / "o.csv"))
    assert result.returncode == 1
    assert _markers(result.stderr) == ["DOCK2MD_OUTCOME: typed_error FileMissingError"]
    assert str(missing) in result.stderr
    assert "Traceback" not in result.stderr


def test_reading_a_missing_csv_raises_file_missing_error(tmp_path):
    from dock2md.fingerprint_dataset import (
        read_feature_schema_csv, read_interaction_rows, read_summary_rows,
    )
    for reader in (read_interaction_rows, read_summary_rows, read_feature_schema_csv):
        with pytest.raises(FileMissingError):
            reader(tmp_path / "nope.csv")


def _write_workflow(tmp_path: Path, engine: str) -> Path:
    (tmp_path / "r.pdb").write_text(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\n"
    )
    (tmp_path / "l.csv").write_text("name,smiles\nbz,c1ccccc1\n")
    path = tmp_path / "w.yaml"
    path.write_text(
        "receptor: r.pdb\nligands: l.csv\n"
        f"docking:\n  engine: {engine}\n  box:\n    center: [0, 0, 0]\n    size: [10, 10, 10]\n"
        "output:\n  interactions_csv: out.csv\n"
    )
    return path


def test_an_unknown_engine_is_refused_by_name_not_as_valid_empty_list(tmp_path):
    from dock2md.workflow_config.loader import load_workflow_config
    from dock2md.workflow_config.types import WorkflowConfigError

    with pytest.raises(WorkflowConfigError) as caught:
        load_workflow_config(_write_workflow(tmp_path, "vinaa"))
    text = str(caught.value)
    assert "Unknown docking engine 'vinaa'" in text
    assert "vina" in text and "smina" in text
    assert "valid: []" not in text


@pytest.mark.parametrize("spelling", ["Vina", "VINA", " vina "])
def test_the_engine_name_is_case_and_space_insensitive_as_it_always_was(tmp_path, spelling):
    """`RunConfig` has always lower-cased and stripped the engine; the unknown-engine check must not
    start refusing `engine: Vina` (found in review of the PR that added it)."""
    from dock2md.workflow_config.loader import load_workflow_config

    assert load_workflow_config(_write_workflow(tmp_path, f"'{spelling}'")).run_config.engine == "vina"


def test_a_folder_given_as_an_input_csv_is_named_as_a_folder(tmp_path):
    from dock2md.fingerprint_dataset import read_interaction_rows

    with pytest.raises(FileMissingError, match="is a folder, not a file"):
        read_interaction_rows(tmp_path)


def test_a_known_engine_still_loads(tmp_path):
    from dock2md.workflow_config.loader import load_workflow_config

    assert load_workflow_config(_write_workflow(tmp_path, "vina")).run_config.engine == "vina"


def test_a_receptor_without_hetatm_records_says_so(tmp_path):
    from dock2md.exceptions import DockingRunnerError
    from dock2md.receptor_ligand_extraction import identify_receptor_bound_ligand

    receptor = tmp_path / "apo.pdb"
    receptor.write_text(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n"
    )
    with pytest.raises(DockingRunnerError) as caught:
        identify_receptor_bound_ligand(receptor)
    text = str(caught.value)
    assert text.startswith("No automatic ligand candidate found")
    assert "no HETATM records at all" in text
    assert "excluded:" not in text


def test_the_sdist_includes_the_files_the_readme_links_to_but_not_colab_tooling():
    lines = [
        ln.strip()
        for ln in (_ROOT / "MANIFEST.in").read_text(encoding="utf-8").splitlines()
        if ln.strip() and not ln.lstrip().startswith("#")
    ]
    # MANIFEST.in cannot quote a name with spaces; `?` stands for each space.
    for line_name, real_name in (
        ("CONTRIBUTING.md", "CONTRIBUTING.md"),
        ("Dock2MD?Command?Reference.md", "Dock2MD Command Reference.md"),
        ("colab/README.md", "colab/README.md"),
        ("colab/dock2md.ipynb", "colab/dock2md.ipynb"),
    ):
        assert f"include {line_name}" in lines, line_name
        assert (_ROOT / real_name).is_file(), real_name
    assert not any(ln.startswith(("graft colab", "recursive-include colab")) for ln in lines)


def _stage(**kwargs):
    from dock2md.run_manifest import MDStageDetail

    return MDStageDetail(
        force_field_family="GAFF2",
        input_provenance={"receptor_force_field": "amber14sb"},
        effective_mdp={"production": {}},
        system_composition={"total_atoms": 100},
        **kwargs,
    )


def test_an_apo_methods_paragraph_does_not_name_a_ligand_force_field():
    from dock2md.publication_provenance import _md_methods_paragraph

    text = _md_methods_paragraph(_stage())
    assert "The system was described by the amber14sb force field" in text
    assert "ligand by" not in text


def test_a_complex_methods_paragraph_still_names_the_ligand_force_field():
    from dock2md.publication_provenance import _md_methods_paragraph

    text = _md_methods_paragraph(_stage(ligand_parameterization={"backend_identity": "acpype"}))
    assert "The protein was described by the amber14sb force field and the ligand by GAFF2" in text
