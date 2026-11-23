"""
DD-336: `validate-config` learns the MD-batch YAML, the third kind.

`md batch` has always had its own YAML -- the four mode blocks
`multiple_ligands`, `multiple_simulations`, `parameter_sweep` and
`custom_per_run_settings` -- but `validate-config --kind` offered only
`auto|workflow|md`, and all three rejected the shipped `md_batch.yaml`:
`auto` said it could not tell the kind (the keys fit neither), while
`--kind md` and `--kind workflow` both reported seven unknown keys.
`md batch` parsed the same file. The command whose documented job is
checking an overnight config ahead of time could not check one of the
package's own templates.

Detection stays derived from each loader's own key set (DD-249), so there
is still no third hand-maintained list: `md_batch_config.VALID_MODES` is
the batch loader's own.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.cli import CLI
from dock2md.md_batch_config import VALID_MODES
from dock2md.md_workflow_config import _TOP_LEVEL_KEYS as MD_KEYS
from dock2md.validate_config import CONFIG_KINDS, detect_config_kind, validate_config_file
from dock2md.workflow_config.schema import _TOP_LEVEL_KEYS as WORKFLOW_KEYS

_REPO_ROOT = Path(__file__).resolve().parents[2]
TEMPLATES = _REPO_ROOT / "src" / "dock2md" / "templates"


def test_the_three_key_sets_are_disjoint():
    """`detect_config_kind` subtracts the other two from each kind rather
    than assuming this, but if it ever stops holding the detection becomes
    ambiguous and this is where that is noticed."""

    batch = set(VALID_MODES)
    assert batch & MD_KEYS == set()
    assert batch & WORKFLOW_KEYS == set()


def test_the_shipped_batch_template_is_detected_as_md_batch():
    """The defect itself: `auto` could not name this file's kind."""

    assert detect_config_kind(TEMPLATES / "md_batch.yaml") == "md-batch"


def test_the_other_shipped_templates_still_detect_correctly():
    """Adding a third kind must not reclassify the first two."""

    assert detect_config_kind(TEMPLATES / "md_apo.yaml") == "md"
    assert detect_config_kind(TEMPLATES / "md_standard.yaml") == "md"
    assert detect_config_kind(TEMPLATES / "workflow_minimal.yaml") == "workflow"
    assert detect_config_kind(TEMPLATES / "workflow_standard.yaml") == "workflow"


def test_kind_is_a_parser_choice():
    cli = CLI()
    args = cli.parser.parse_args(
        ["validate-config", "--kind", "md-batch", str(TEMPLATES / "md_batch.yaml")]
    )
    assert args.kind == "md-batch"


def test_config_kinds_matches_the_parser_exactly():
    """
    `cli/docking.py` repeats this tuple as its argparse `choices` instead of
    importing it, because that import is deliberately lazy (this module
    pulls in `workflow_config`, `fingerprint` and `reference_resolution`,
    and the CLI must not pay for that just to describe a flag). The
    duplication is only safe if something pins the two together -- and it
    already drifted once: DD-336 updated the parser and left `CONFIG_KINDS`
    declaring the three pre-DD-336 kinds.
    """

    action = next(
        a for a in _validate_config_parser()._actions if a.dest == "kind"
    )
    assert tuple(action.choices) == CONFIG_KINDS


def _validate_config_parser():
    cli = CLI()
    # argparse keeps subparsers in the one _SubParsersAction of the root.
    subparsers = next(
        a for a in cli.parser._actions if hasattr(a, "choices") and isinstance(a.choices, dict)
    )
    return subparsers.choices["validate-config"]


def test_an_unknown_kind_is_still_refused():
    cli = CLI()
    with pytest.raises(SystemExit):
        cli.parser.parse_args(["validate-config", "--kind", "nonsense", "x.yaml"])


def test_the_batch_template_reports_its_real_missing_file_not_unknown_keys(tmp_path):
    """
    After detection the real `load_batch_spec` runs, so the shipped
    template reports the file it genuinely references and the user has not
    supplied -- exactly what `md batch` reports -- instead of the bogus
    "unknown key(s)" that came from checking it against the wrong schema.
    """

    kind, report = validate_config_file(TEMPLATES / "md_batch.yaml")
    assert kind == "md-batch"
    assert not report.ok
    joined = " ".join(report.errors)
    assert "reference_ligand.sdf" in joined
    assert "Unknown key" not in joined


def test_a_structurally_invalid_batch_file_is_reported(tmp_path):
    config = tmp_path / "batch.yaml"
    config.write_text(
        "multiple_ligands:\n  enabled: false\nmultiple_simulations:\n  enabled: false\n"
    )
    kind, report = validate_config_file(config)
    assert kind == "md-batch"
    assert not report.ok
    assert "No batch mode is enabled" in " ".join(report.errors)


def _valid_batch(tmp_path):
    """A batch file that genuinely loads: one `multiple_simulations` entry
    pointing at a complete apo MD config whose receptor exists."""

    receptor = _REPO_ROOT / "examples" / "protein-ligand-basic" / "receptor.pdb"
    (tmp_path / "receptor.pdb").write_bytes(receptor.read_bytes())
    (tmp_path / "md_one.yaml").write_text(
        "engine: gromacs\n"
        "force_field:\n  gaff2:\n    enabled: true\n"
        "input:\n  apo:\n    file: receptor.pdb\n    identifier: probe\n"
        "output:\n  workspace: run_output\n"
    )
    batch = tmp_path / "batch.yaml"
    batch.write_text(
        "multiple_simulations:\n"
        "  enabled: true\n"
        "  simulations:\n"
        "    - name: one\n"
        "      enabled: true\n"
        "      md_setup: md_one.yaml\n"
    )
    return batch


def test_a_valid_batch_file_passes(tmp_path):
    """The success path. Every other case here is a refusal, so without
    this nothing shows the new branch can return `ok=True` at all."""

    kind, report = validate_config_file(_valid_batch(tmp_path))
    assert kind == "md-batch"
    assert report.ok, report.errors


@pytest.mark.parametrize("kind", ["md-batch", "md"])
def test_malformed_yaml_is_reported_not_raised(tmp_path, kind):
    """
    An explicit `--kind` on a syntax-broken file used to reach the user as
    a raw `yaml.parser.ParserError` traceback -- a refusal this command
    exists to report, delivered as if Dock2MD had crashed. `auto` never
    showed it, because detection parses first and catches it, which is
    why it went unnoticed.
    """

    broken = tmp_path / "broken.yaml"
    broken.write_text("multiple_ligands: [unclosed\n")

    returned_kind, report = validate_config_file(broken, kind=kind)
    assert returned_kind == kind
    assert not report.ok
    assert "Could not read YAML" in " ".join(report.errors)


def test_a_file_fitting_no_kind_is_still_refused_with_all_three_named(tmp_path):
    config = tmp_path / "mystery.yaml"
    config.write_text("nothing_we_know: 1\n")
    kind, report = validate_config_file(config)
    assert not report.ok
    message = " ".join(report.errors)
    assert "md-batch" in message, "the refusal must name the kind that now exists"
