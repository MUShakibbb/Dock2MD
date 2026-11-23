"""
DD-131: output retention is a feature toggle, not a path configuration.

`keep_complexes` / `keep_raw_docking_output` accept a boolean (the system
supplies the location) or an explicit directory (the user does). The
internal representation is unchanged -- `Optional[Path]`, `None` meaning
"do not retain" -- so only the input layer learned a second form and
every existing path-based workflow keeps working untouched.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from dock2md.workflow_config import WorkflowConfigError, load_workflow_config


@pytest.fixture
def receptor(tmp_path):
    path = tmp_path / "receptor.pdb"
    path.write_text(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n"
    )
    return path


def _workflow(tmp_path, receptor, output_extra, cli_overrides=None):
    doc = {
        "receptor": str(receptor),
        "ligands": "library.sdf",
        "output": dict({"interactions_csv": "results/interactions.csv"}, **output_extra),
        "docking": {"engine": "vina", "box": {"center": [0, 0, 0], "size": [10, 10, 10]}},
    }
    path = tmp_path / "wf.yaml"
    path.write_text(yaml.safe_dump(doc))
    return load_workflow_config(path, cli_overrides=cli_overrides or {})


# ---------- boolean form ----------


def test_true_derives_location_beside_the_results_file(tmp_path, receptor):
    """
    The derivation rule was adopted BECAUSE it reproduces what the
    templates already documented (`output/complexes`), not invented -- so
    this asserts the relationship, not a hardcoded string.
    """

    config = _workflow(tmp_path, receptor, {
        "keep_complexes": True, "keep_raw_docking_output": True,
    }).run_config

    assert config.keep_complexes == Path("results/complexes")
    assert config.keep_raw_docking_output == Path("results/poses")
    assert config.keep_complexes.parent == config.csv_output.parent


def test_false_and_absent_are_indistinguishable(tmp_path, receptor):
    """Both must mean 'do not retain' -- downstream sees only None."""

    explicit = _workflow(tmp_path, receptor, {
        "keep_complexes": False, "keep_raw_docking_output": False,
    }).run_config
    omitted = _workflow(tmp_path, receptor, {}).run_config

    assert explicit.keep_complexes is None
    assert explicit.keep_raw_docking_output is None
    assert omitted.keep_complexes is None
    assert omitted.keep_raw_docking_output is None


# ---------- explicit path form (backward compatibility) ----------


def test_explicit_path_is_honoured_unchanged(tmp_path, receptor):
    """Naming a location stays a legitimate need; the old form is not deprecated."""

    config = _workflow(tmp_path, receptor, {
        "keep_complexes": "somewhere/else",
        "keep_raw_docking_output": "another/place",
    }).run_config

    assert config.keep_complexes == Path("somewhere/else")
    assert config.keep_raw_docking_output == Path("another/place")


def test_forms_may_be_mixed_within_one_document(tmp_path, receptor):
    """Each key resolves independently -- one boolean, one path."""

    config = _workflow(tmp_path, receptor, {
        "keep_complexes": True,
        "keep_raw_docking_output": "raw/here",
    }).run_config

    assert config.keep_complexes == Path("results/complexes")
    assert config.keep_raw_docking_output == Path("raw/here")


# ---------- CLI precedence ----------


def test_cli_path_overrides_yaml_boolean(tmp_path, receptor):
    config = _workflow(
        tmp_path, receptor, {"keep_complexes": True},
        cli_overrides={"keep_complexes": Path("cli/dir")},
    ).run_config

    assert config.keep_complexes == Path("cli/dir")


def test_cli_boolean_overrides_yaml_path(tmp_path, receptor):
    """A CLI bare flag must derive, not inherit the YAML's explicit path."""

    config = _workflow(
        tmp_path, receptor, {"keep_complexes": "yaml/dir"},
        cli_overrides={"keep_complexes": True},
    ).run_config

    assert config.keep_complexes == Path("results/complexes")


# ---------- validation ----------


def test_non_boolean_non_path_value_rejected(tmp_path, receptor):
    with pytest.raises(WorkflowConfigError, match="true/false or a directory path"):
        _workflow(tmp_path, receptor, {"keep_complexes": 17})


def test_empty_path_rejected(tmp_path, receptor):
    with pytest.raises(WorkflowConfigError, match="non-empty directory path"):
        _workflow(tmp_path, receptor, {"keep_complexes": "   "})


# ---------- shipped templates ----------


def test_shipped_templates_use_only_the_boolean_form():
    """
    No commented path examples may remain: the whole point is that the
    location is not the user's decision unless they want it to be.
    """

    template_dir = Path(__file__).parent.parent.parent / "src" / "dock2md" / "templates"
    offenders = []

    for template in sorted(template_dir.glob("workflow_*.yaml")):
        for number, line in enumerate(template.read_text().splitlines(), start=1):
            if "keep_complexes" not in line and "keep_raw_docking_output" not in line:
                continue
            if "[OFF]" in line or ": output/" in line:
                offenders.append(f"{template.name}:{number}: {line.strip()}")

    assert not offenders, "retention shown as a commented path:\n  " + "\n  ".join(offenders)


# ---------- CLI (DD-131, second half) ----------
#
# The non-`--config` CLI path constructs RunConfig DIRECTLY, bypassing
# load_workflow_config's conversion boundary, so a bare flag must be
# resolved there too. It delegates to the same `_resolve_retention` the
# YAML layer uses: the derivation rule has exactly one owner.


def _parse_run(argv):
    from dock2md.cli import CLI

    return CLI().parser.parse_args(["run"] + argv)


def _base_argv(tmp_path, receptor):
    return [
        "--receptor", str(receptor), "--ligands", "lib.sdf",
        "--output", str(tmp_path / "results" / "interactions.csv"),
        "--score-threshold", "-7.0",
    ]


def test_cli_bare_flag_parses_to_the_sentinel(tmp_path, receptor):
    args = _parse_run(_base_argv(tmp_path, receptor) + [
        "--keep-complexes", "--keep-raw-docking-output",
    ])

    assert args.keep_complexes is True
    assert args.keep_raw_docking_output is True


def test_cli_keep_prepared_inputs_has_the_same_bare_form_as_its_siblings(tmp_path, receptor):
    # DD-294: it alone used to require a directory argument.
    args = _parse_run(_base_argv(tmp_path, receptor) + ["--keep-prepared-inputs"])
    assert args.keep_prepared_inputs is True
    args = _parse_run(_base_argv(tmp_path, receptor) + ["--keep-prepared-inputs", "chosen/dir"])
    assert args.keep_prepared_inputs == Path("chosen/dir")
    assert _parse_run(_base_argv(tmp_path, receptor)).keep_prepared_inputs is None


def test_cli_explicit_directory_still_parses_to_a_path(tmp_path, receptor):
    args = _parse_run(_base_argv(tmp_path, receptor) + [
        "--keep-complexes", "chosen/dir",
    ])

    assert args.keep_complexes == Path("chosen/dir")


def test_cli_flag_omitted_is_none(tmp_path, receptor):
    args = _parse_run(_base_argv(tmp_path, receptor))

    assert args.keep_complexes is None
    assert args.keep_raw_docking_output is None


@pytest.mark.parametrize(
    "given,expected",
    [
        (True, Path("results/complexes")),
        (Path("chosen/dir"), Path("chosen/dir")),
        (False, None),
        (None, None),
    ],
)
def test_resolver_is_total_over_every_form_the_cli_can_produce(given, expected):
    """
    argparse can hand the direct-construction path True, a Path, or None.
    The shared resolver must accept all of them -- an earlier version
    raised on None, which only the YAML caller happened to guard against.
    """

    from dock2md.workflow_config import _resolve_retention

    assert _resolve_retention(
        "keep_complexes", given, "complexes", Path("results/interactions.csv"),
    ) == expected
