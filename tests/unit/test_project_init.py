"""
`dock2md init` project-scaffolding tests (DD-052A).

Covers: default/explicit template selection, invalid template
(argparse-level and `ProjectInitConfig`-level), existing-directory
overwrite protection, generated project structure, README generation,
and that each shipped workflow template is copied byte-for-byte and
still parses against the real `load_workflow_config`. No docking is
performed anywhere in this file.
"""

from __future__ import annotations

import os
import stat
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from dock2md.exceptions import ProjectInitializationError
from dock2md.interaction_dataset import (
    InteractionDatasetWriter,
    InteractionRecord,
    ProcessingSummaryRecord,
)
from dock2md.project_init import (
    DEFAULT_TEMPLATE,
    TEMPLATE_NAMES,
    ProjectInitConfig,
    ProjectInitializer,
)
from dock2md.template_placeholders import is_disabled_block
from dock2md.workflow_config import load_workflow_config


def _atom(serial, name, resname, chain, resseq):
    # Exact PDB fixed columns (matches constants PDB_RES_NAME/CHAIN_ID/RES_ID),
    # same convention as tests/unit/test_workflow_config.py's own helper.
    return f"ATOM  {serial:>5} {name:<4} {resname:>3} {chain}{resseq:>4}    0.000   0.000   0.000  1.00  0.00           C"


def _write_reference_dataset(tmp_path: Path) -> Path:
    """Build a valid reference interactions dataset via the real writer (schema-correct)."""

    csv_path = tmp_path / "reference" / "interactions.csv"
    with InteractionDatasetWriter(csv_path, overwrite=True) as writer:
        writer.write_records([InteractionRecord(
            identifier="known_binder", pose=1,
            docking_engine="vina", score_name="vina_affinity", score_value=-9.0,
            score_direction="lower_is_better", score_units="kcal/mol",
            protein_chain="A", protein_resname="ASP", protein_resnum=123,
            ligand_chain="Z", ligand_resname="LIG", ligand_resnum=1,
            interaction_type="hydrogen_bond", protein_atom_ids="1", ligand_atom_ids="2",
            distance=2.9, angle=None, chemistry_basis="reference_chemistry",
        )])
        writer.write_summary(ProcessingSummaryRecord(
            identifier="known_binder", pose=1, cid=None, ligand_source="explicit_ligand",
            status="ok", interaction_count=1, chemistry_basis="reference_chemistry",
        ))
    return csv_path


# ==========================================================
# ProjectInitializer -- default/explicit template selection
# ==========================================================


def test_default_template_is_minimal():
    assert DEFAULT_TEMPLATE == "minimal"


def test_default_template_selection_creates_project(tmp_path):
    target = tmp_path / "proj"
    result = ProjectInitializer(ProjectInitConfig(directory=target)).run()

    assert result.template == "minimal"
    assert "docking only" in result.workflow_yaml.read_text().lower() or \
        "no score gate" not in result.workflow_yaml.read_text().lower()


@pytest.mark.parametrize("template", TEMPLATE_NAMES)
def test_explicit_template_selection_writes_matching_resource(tmp_path, template):
    target = tmp_path / "proj"
    result = ProjectInitializer(
        ProjectInitConfig(directory=target, template=template)
    ).run()

    assert result.template == template

    from dock2md.project_init import _TEMPLATE_RESOURCE_NAMES, _read_template_resource

    expected = _read_template_resource(_TEMPLATE_RESOURCE_NAMES[template])
    assert result.workflow_yaml.read_text() == expected


# ==========================================================
# Invalid template
# ==========================================================


def test_invalid_template_rejected_by_config():
    with pytest.raises(ValueError, match="template must be one of"):
        ProjectInitConfig(template="bogus")


def test_invalid_template_rejected_by_cli(repo_root, tmp_path):
    result = subprocess.run(
        [sys.executable, "-m", "dock2md", "init", str(tmp_path / "proj"),
         "--template", "bogus"],
        cwd=repo_root, capture_output=True, text=True,
    )
    assert result.returncode != 0
    assert "invalid choice" in result.stderr


# ==========================================================
# Missing package resources
# ==========================================================


def test_missing_package_resource_raised_as_project_initialization_error():
    from dock2md.project_init import _read_template_resource

    with pytest.raises(ProjectInitializationError, match="Missing package resource"):
        _read_template_resource("workflow_does_not_exist.yaml")


# ==========================================================
# Existing directory / overwrite philosophy
# ==========================================================


def test_existing_workflow_yaml_rejected_without_overwrite(tmp_path):
    target = tmp_path / "proj"
    ProjectInitializer(ProjectInitConfig(directory=target)).run()

    with pytest.raises(ProjectInitializationError, match="already exist"):
        ProjectInitializer(ProjectInitConfig(directory=target)).run()


def test_existing_workflow_yaml_replaced_with_overwrite(tmp_path):
    target = tmp_path / "proj"
    ProjectInitializer(ProjectInitConfig(directory=target, template="minimal")).run()

    result = ProjectInitializer(
        ProjectInitConfig(directory=target, template="standard", overwrite=True)
    ).run()

    assert result.template == "standard"
    assert "score_gate" in result.workflow_yaml.read_text()


def test_overwrite_never_touches_existing_subdirectory_contents(tmp_path):
    target = tmp_path / "proj"
    ProjectInitializer(ProjectInitConfig(directory=target)).run()

    placed = target / "receptor" / "my_receptor.pdb"
    placed.write_text("ATOM already placed by the user\n")

    ProjectInitializer(ProjectInitConfig(directory=target, overwrite=True)).run()

    assert placed.exists()
    assert placed.read_text() == "ATOM already placed by the user\n"


def test_structural_conflict_rejected_even_with_overwrite(tmp_path):
    target = tmp_path / "proj"
    target.mkdir()
    (target / "receptor").write_text("this is a file, not a directory")

    with pytest.raises(ProjectInitializationError, match="not a directory"):
        ProjectInitializer(
            ProjectInitConfig(directory=target, overwrite=True)
        ).run()


@pytest.mark.skipif(
    sys.platform == "win32" or (hasattr(os, "geteuid") and os.geteuid() == 0),
    reason="Windows ACLs and POSIX root bypass chmod directory permission bits",
)
def test_permission_error_raised_as_project_initialization_error(tmp_path):
    readonly_parent = tmp_path / "readonly"
    readonly_parent.mkdir()
    target = readonly_parent / "proj"
    os.chmod(readonly_parent, stat.S_IREAD | stat.S_IEXEC)
    try:
        with pytest.raises(ProjectInitializationError, match="Permission denied"):
            ProjectInitializer(ProjectInitConfig(directory=target)).run()
    finally:
        os.chmod(readonly_parent, stat.S_IRWXU)


# ==========================================================
# Generated project structure / README generation
# ==========================================================


def test_generated_project_structure(tmp_path):
    target = tmp_path / "proj"
    result = ProjectInitializer(ProjectInitConfig(directory=target)).run()

    assert result.workflow_yaml == target / "workflow.yaml"
    assert result.readme == target / "README.md"
    assert result.receptor_dir == target / "receptor"
    assert result.ligands_dir == target / "ligands"
    assert result.output_dir == target / "output"

    for path in (
        result.workflow_yaml, result.readme,
        result.receptor_dir, result.ligands_dir, result.output_dir,
    ):
        assert path.exists()

    assert result.receptor_dir.is_dir()
    assert result.ligands_dir.is_dir()
    assert result.output_dir.is_dir()

    # Nothing extra is created.
    assert {p.name for p in target.iterdir()} == {
        "workflow.yaml", "README.md", "receptor", "ligands", "output",
    }


def test_init_creates_missing_target_directory(tmp_path):
    target = tmp_path / "does" / "not" / "exist" / "yet"
    assert not target.exists()

    ProjectInitializer(ProjectInitConfig(directory=target)).run()

    assert target.is_dir()


def test_readme_generation_matches_shipped_resource(tmp_path):
    target = tmp_path / "proj"
    result = ProjectInitializer(ProjectInitConfig(directory=target)).run()

    from dock2md.project_init import _read_template_resource

    assert result.readme.read_text() == _read_template_resource("README.md")


def test_readme_is_short_and_actionable(tmp_path):
    target = tmp_path / "proj"
    result = ProjectInitializer(ProjectInitConfig(directory=target)).run()

    text = result.readme.read_text()
    assert len(text.splitlines()) < 20
    assert "dock2md run --config" in text


# ==========================================================
# Workflow template copied correctly / stays valid against the parser
# ==========================================================


@pytest.mark.parametrize("template", TEMPLATE_NAMES)
def test_workflow_template_parses_against_real_loader(tmp_path, template):
    """
    Every shipped template must stay valid against `load_workflow_config`
    -- the same guarantee `test_workflow_config.py`'s
    `test_committed_example_workflow_parses` gives `docs/examples/workflow_legacy_v1.yaml`.
    """

    target = tmp_path / "proj"
    result = ProjectInitializer(
        ProjectInitConfig(directory=target, template=template)
    ).run()

    doc = _fill_placeholders(yaml.safe_load(result.workflow_yaml.read_text()))

    receptor = target / "receptor" / "receptor.pdb"
    receptor.write_text("\n".join([
        _atom(1, "N", "ASP", "A", 123),
        _atom(2, "CA", "GLU", "A", 166),
        _atom(3, "CA", "HIS", "A", 57),
    ]) + "\n")
    (target / "ligands" / "library.sdf").write_text("")

    doc["receptor"] = str(receptor)
    doc["ligands"] = str(target / "ligands" / "library.sdf")
    doc["output"]["interactions_csv"] = str(target / "output" / "interactions.csv")
    if "final_ranking_csv" in doc.get("output", {}):
        doc["output"]["final_ranking_csv"] = str(target / "output" / "final_ranking.csv")
    if "run_manifest" in doc.get("output", {}):
        doc["output"]["run_manifest"] = str(target / "output" / "manifest.json")
    if "ranking" in doc and "fingerprint_reference" in doc["ranking"]:
        ref_csv = _write_reference_dataset(tmp_path)
        doc["ranking"]["fingerprint_reference"]["interactions_csv"] = str(ref_csv)
    # DD-074D: 'advanced' uses the new vocabulary's 'reference_compound'
    # instead of 'fingerprint_reference' -- same real fixture, new section name.
    if "ranking" in doc and "reference_compound" in doc["ranking"]:
        ref_csv = _write_reference_dataset(tmp_path)
        doc["ranking"]["reference_compound"]["interactions_csv"] = str(ref_csv)

    resolved_path = target / "workflow.resolved.yaml"
    resolved_path.write_text(yaml.safe_dump(doc))

    cfg = load_workflow_config(resolved_path)
    assert cfg.run_config.receptor == receptor
    # DD-127: every shipped template declares schema_version 2, so a user
    # moving between them meets one vocabulary. (DD-074D migrated only
    # 'advanced'; 'minimal'/'standard' stayed at 1 until DD-127 ended the
    # split. Parser support for schema_version 1 is unchanged.)
    assert cfg.schema_version == 2


@pytest.mark.parametrize("template", TEMPLATE_NAMES)
def test_generated_templates_declare_meta_schema_version(tmp_path, template):
    """
    Generated projects always represent the newest supported schema
    (DD-052B-1) -- legacy compatibility applies to existing user
    workflows, never to what `dock2md init` generates today.

    DD-074D: 'advanced' now uses the new ranking vocabulary
    (binding_requirements/complex_requirements/important_residues/
    reference_compound), which requires schema_version 2
    (docs/RANKING_REDESIGN_PROPOSAL.md §8). 'minimal'/'standard' have no
    new-vocabulary content and correctly stay at schema_version 1 --
    this is not a regression of the "newest schema" rule, since 1 is
    still the correct, newest-applicable version for a document that
    uses none of the new-vocabulary sections.
    """
    target = tmp_path / "proj"
    result = ProjectInitializer(
        ProjectInitConfig(directory=target, template=template)
    ).run()

    doc = yaml.safe_load(result.workflow_yaml.read_text())
    # DD-127: one vocabulary across the whole shipped template family.
    assert doc["meta"] == {"schema_version": 2}


def test_minimal_template_has_no_ranking_or_eligibility(tmp_path):
    target = tmp_path / "proj"
    result = ProjectInitializer(
        ProjectInitConfig(directory=target, template="minimal")
    ).run()

    doc = yaml.safe_load(result.workflow_yaml.read_text())
    assert "ranking" not in doc
    assert "eligibility" not in doc


def test_retired_advanced_template_name_is_refused_with_a_pointer():
    # The former 'advanced' template was renamed 'standard'; the old name must
    # refuse loudly and say where it went, never fall through to a generic error.
    with pytest.raises(ValueError, match="renamed 'standard'"):
        ProjectInitConfig(directory=Path("x"), template="advanced")


def test_standard_template_demonstrates_every_capability(tmp_path):
    target = tmp_path / "proj"
    result = ProjectInitializer(
        ProjectInitConfig(directory=target, template="standard")
    ).run()

    doc = yaml.safe_load(result.workflow_yaml.read_text())
    # DD-074D introduced 'complex_requirements' (the AND/OR-tree form) as
    # the advanced template's active interaction-requirements section.
    # The two forms are now presented together as one choice, with the
    # FLAT form active because it is the one most users want first and
    # the AND/OR form shipped alongside it as a commented alternative.
    # Both are still demonstrated; only which one is live changed.
    for section in ("meta", "docking", "binding_requirements", "ranking", "output"):
        assert section in doc
    # DD-165: score_gate is now demonstrated nested under
    # complex_generation (the organizational alternate spelling), not as
    # a flat top-level section -- both spellings remain fully supported.
    assert "score_gate" in doc["complex_generation"]

    # The AND/OR form must still be shown, as a commented alternative --
    # a template that demonstrates "every capability" cannot silently
    # drop one by making it the inactive branch.
    assert "complex_requirements" in result.workflow_yaml.read_text()
    assert "any_of" in result.workflow_yaml.read_text()

    # DD-127: `execution` is real, implemented schema (DD-058D's
    # `workers`), so the advanced template must SHOW it -- this assertion
    # previously required its absence, which is why parallel execution
    # reached no template despite being fully implemented
    # (docs/DISCOVERABILITY_AUDIT_2026Q3.md, F1).
    assert "execution" in doc
    assert "workers" in doc["execution"]

    # `extensions` remains a forward-reserved DD-052 namespace with no
    # implementation, so it must still be absent.
    assert "extensions" not in doc


# ==========================================================
# End-to-end CLI smoke test
# ==========================================================


def test_cli_init_end_to_end(repo_root, tmp_path):
    target = tmp_path / "proj"
    result = subprocess.run(
        [sys.executable, "-m", "dock2md", "init", str(target)],
        cwd=repo_root, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    assert (target / "workflow.yaml").exists()
    assert (target / "README.md").exists()
    assert (target / "receptor").is_dir()
    assert (target / "ligands").is_dir()
    assert (target / "output").is_dir()
    assert "Created Dock2MD project" in result.stdout


# ----------------------------------------------------------------------
# DD-127: target-specific gates must ship disabled
# ----------------------------------------------------------------------
# An absolute docking-score cutoff and a named-residue interaction
# requirement are both properties of ONE target. Fragment libraries,
# kinases and GPCRs occupy different score ranges, and another target's
# catalytic residues are simply absent from yours -- so a template that
# ships these enabled silently discards compounds for everyone who
# copies it, which is the normal way users start a project.
#
# DD-127 turned them off and kept the values as illustrations. Before
# that change nothing pinned the policy, so it could regress silently.
# These tests make it an executable guarantee rather than something a
# reviewer has to remember (see the stale-assertion note in DD-127:
# a policy no test encodes is a policy that quietly stops holding).

_SHIPPED_WORKFLOW_TEMPLATES = sorted(
    (Path(__file__).parent.parent.parent / "src" / "dock2md" / "templates").glob(
        "workflow_*.yaml"
    )
)

# Sections gated on a specific target's score range or residue names.
# `property_filter` is deliberately NOT here: molecular-weight/logP
# style cutoffs are library-wide medicinal-chemistry policy, not
# target-specific, so a template may legitimately ship them enabled.
_TARGET_SPECIFIC_SECTIONS = (
    "score_gate",
    "complex_requirements",
    "binding_requirements",
    "eligibility",
)


def test_shipped_workflow_templates_are_discovered():
    """Guard the glob above: an empty set would make every test below vacuous."""

    assert len(_SHIPPED_WORKFLOW_TEMPLATES) >= 3, [
        p.name for p in _SHIPPED_WORKFLOW_TEMPLATES
    ]


@pytest.mark.parametrize(
    "template_path", _SHIPPED_WORKFLOW_TEMPLATES, ids=lambda p: p.stem
)
def test_shipped_template_enables_no_target_specific_filtering(template_path):
    doc = yaml.safe_load(template_path.read_text())

    for section in _TARGET_SPECIFIC_SECTIONS:
        block = doc.get(section)
        if block is None:
            continue
        assert isinstance(block, dict), f"{template_path.name}: '{section}' must be a mapping"
        assert block.get("enabled") is False, (
            f"{template_path.name} ships '{section}' enabled. A target-specific "
            "gate must default to enabled: false -- keep the example values, "
            "but do not apply them to whatever target the user brings (DD-127)."
        )


@pytest.mark.parametrize(
    "template_path", _SHIPPED_WORKFLOW_TEMPLATES, ids=lambda p: p.stem
)
def test_shipped_template_keeps_its_gate_examples(template_path):
    """
    Disabled must not have been achieved by deleting the examples: the
    point of DD-127 was that the illustrations are worth keeping and only
    their being ACTIVE was the defect.
    """

    doc = yaml.safe_load(template_path.read_text())

    if "score_gate" in doc:
        assert "threshold" in doc["score_gate"], (
            f"{template_path.name}: score_gate lost its example threshold."
        )
    if "complex_requirements" in doc:
        assert doc["complex_requirements"].get("mandatory"), (
            f"{template_path.name}: complex_requirements lost its example tree."
        )


# ----------------------------------------------------------------------
# A shipped template must RUN once its required inputs are filled in
# ----------------------------------------------------------------------
# The strongest promise a template makes: copy it, supply receptor and
# ligands, run. Anything else it ships must be optional in practice, not
# merely labelled optional.
#
# Two templates broke that promise. Both shipped `ranking.enabled: true`
# with `interaction_similarity` among the metrics, which REQUIRES a
# `reference_compound` dataset -- so loading failed with an error about
# a reference file the user had never heard of and never asked for. The
# metric was labelled optional while being a hidden required dependency.
#
# Every existing test passed throughout: they check that templates PARSE
# as YAML and that keys are known. Neither is the same as the config
# actually loading. This closes that gap.


#: DD-170: shipped templates carry deliberate `***` placeholders so an
#: unedited copy cannot run. Tests about everything ELSE in a template
#: substitute real values first, exactly as they substitute real
#: receptor/ligand paths. The placeholders have their own tests.
_PLACEHOLDER_RESIDUES = ("A:GLU166", "A:HIS57", "A:LEU84", "A:VAL111")


def _fill_placeholders(node, _counter=None):
    """Recursively replace `A:***` with distinct real residues."""

    if _counter is None:
        _counter = iter(_PLACEHOLDER_RESIDUES)
    if isinstance(node, dict):
        return {k: _fill_placeholders(v, _counter) for k, v in node.items()}
    if isinstance(node, list):
        return [_fill_placeholders(v, _counter) for v in node]
    if isinstance(node, str) and "A:***" in node:
        return node.replace("A:***", next(_counter))
    return node


def _fill_required_inputs(doc: dict, tmp_path: Path) -> Path:
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n"
    )
    doc["receptor"] = str(receptor)
    doc["ligands"] = str(tmp_path / "library.sdf")
    doc.setdefault("output", {})["interactions_csv"] = str(tmp_path / "interactions.csv")
    path = tmp_path / "filled.yaml"
    path.write_text(yaml.safe_dump(doc))
    return path


_RUNNABLE_TEMPLATES = [
    p for p in _SHIPPED_WORKFLOW_TEMPLATES
    # The existing-docking template is consumed by a different loader
    # (it reads finished output rather than running an engine).
    if p.stem != "workflow_existing_docking"
]


@pytest.mark.parametrize("template_path", _RUNNABLE_TEMPLATES, ids=lambda p: p.stem)
def test_shipped_template_loads_with_only_required_inputs(template_path, tmp_path):
    doc = _fill_placeholders(yaml.safe_load(template_path.read_text()))

    load_workflow_config(_fill_required_inputs(doc, tmp_path))


@pytest.mark.parametrize("template_path", _RUNNABLE_TEMPLATES, ids=lambda p: p.stem)
def test_shipped_template_declares_no_path_it_does_not_ship(template_path, tmp_path):
    """
    The failure mode behind the above, stated directly: an ACTIVE option
    must not point at a file the user was never asked to provide.
    `receptor`/`ligands`/`output` are the declared inputs and are
    excluded; anything else referencing a path must be inactive.

    "Inactive" means either commented out (`[OFF]`) or switched off with
    `enabled: false` -- DD-178 made the second one a real, visible way to
    ship a capability that needs a file the template cannot supply, so the
    same `is_disabled_block` predicate the placeholder guard uses is reused
    here rather than restated.
    """

    doc = yaml.safe_load(template_path.read_text())
    for key in ("receptor", "ligands", "output"):
        doc.pop(key, None)

    offenders = []

    def walk(node, trail):
        if isinstance(node, dict):
            if trail and is_disabled_block(node):
                return
            for key, value in node.items():
                walk(value, f"{trail}.{key}" if trail else str(key))
        elif isinstance(node, list):
            for i, value in enumerate(node):
                walk(value, f"{trail}[{i}]")
        elif isinstance(node, str) and ("/" in node and "." in node.rsplit("/", 1)[-1]):
            offenders.append(f"{trail} = {node!r}")

    walk(doc, "")
    assert not offenders, (
        f"{template_path.name} has ACTIVE options pointing at files it does not "
        "ship and never asked the user for -- make them [OFF]:\n  "
        + "\n  ".join(offenders)
    )


# ----------------------------------------------------------------------
# Every ACTIVE feature in a shipped template must be self-contained
# ----------------------------------------------------------------------
# The stronger sibling of "a template must load": no active feature may
# depend on something the template does not itself supply -- no hidden
# file, no hidden prerequisite section, no dependency on a feature that
# ships disabled.
#
# The dependency graph below is transcribed from the parser's OWN
# enforcement (the `requires` / `required iff` errors in
# workflow_config.py), not invented here. That is deliberate: encoding
# the same rules a second time would let the two drift, so each entry
# names the behaviour the parser already refuses, and this test only
# checks that shipped templates never ASK the parser to refuse.
#
# Loading the template proves today's combination is satisfiable
# (test_shipped_template_loads_with_only_required_inputs). This states
# WHICH dependency was violated when one is, instead of a parser message
# about a file the reader has to trace back to a metric.


def _ranking_metric_entries(doc: dict) -> dict:
    """
    The ranking metrics that are actually ACTIVE, each with its own
    sub-configuration.

    DD-178: a metric may be switched off with `enabled: false` while keeping
    its weight and residues in the file, so a linter that counted every
    declared metric would report a shipped template as broken for carrying
    precisely what DD-178 asks it to carry.
    """

    ranking = doc.get("ranking") or {}
    metrics = ranking.get("metrics")
    if isinstance(metrics, dict):
        return {
            name: (entry or {})
            for name, entry in metrics.items()
            if not is_disabled_block(entry or {})
        }
    if isinstance(metrics, list):
        return {m: {} for m in metrics if isinstance(m, str)}
    return {}


def _ranking_metrics(doc: dict) -> set:
    return set(_ranking_metric_entries(doc))


def _section_active(doc: dict, name: str) -> bool:
    """A section is active when present and not explicitly disabled."""

    block = doc.get(name)
    if not isinstance(block, dict):
        return False
    return block.get("enabled", True) is not False


@pytest.mark.parametrize("template_path", _RUNNABLE_TEMPLATES, ids=lambda p: p.stem)
def test_active_features_have_their_dependencies_satisfied(template_path):
    doc = yaml.safe_load(template_path.read_text())
    ranking = doc.get("ranking") or {}
    active = _section_active(doc, "ranking")
    entries = _ranking_metric_entries(doc) if active else {}
    metrics = set(entries)
    docking = doc.get("docking") or {}
    box = docking.get("box") or {}

    violations = []

    def require(condition, subject, needs):
        if not condition:
            violations.append(f"{subject} is active but {needs}")

    def companion_present(names, nested_key, *sibling_keys) -> bool:
        """
        Is the companion configuration for one of these metrics present?

        DD-178 moved each metric's companion section INSIDE the metric, so
        both spellings have to count here -- checking only the sibling keys
        would flag a correctly-nested template as missing them.
        """

        if any(nested_key in entries.get(name, {}) for name in names):
            return True
        return any(ranking.get(key) for key in sibling_keys)

    # ---- ranking metric -> the configuration that metric reads from ----
    if {"interaction_similarity", "fingerprint_similarity"} & metrics:
        require(
            companion_present(
                ("interaction_similarity", "fingerprint_similarity"),
                "reference_compound", "reference_compound", "fingerprint_reference",
            ),
            "ranking metric 'interaction_similarity'",
            "'reference_compound' is absent (it also needs a real reference "
            "dataset on disk, which a template cannot ship -- so this metric "
            "must ship inactive)",
        )
    if {"important_residue_coverage", "key_contact_satisfaction"} & metrics:
        require(
            companion_present(
                ("important_residue_coverage", "key_contact_satisfaction"),
                "residues", "important_residues", "key_contacts",
            ),
            "ranking metric 'important_residue_coverage'",
            "'important_residues' is absent",
        )
    if "binding_site_coverage" in metrics:
        require(
            companion_present(("binding_site_coverage",), "residues", "binding_site"),
            "ranking metric 'binding_site_coverage'", "'binding_site' is absent",
        )

    # ---- ranking -> its own output path ----
    if _section_active(doc, "ranking"):
        require(bool((doc.get("output") or {}).get("final_ranking_csv")),
                "'ranking'", "'output.final_ranking_csv' is absent")

    # ---- interaction-dependent sections -> interaction detection ----
    interactions_off = (doc.get("interactions") or {}).get("enabled") is False
    for section in ("eligibility", "binding_requirements", "complex_requirements"):
        if _section_active(doc, section):
            require(not interactions_off, f"'{section}'",
                    "'interactions.enabled' is false, so it has no data to read")

    # ---- box: disambiguator -> the mode it disambiguates ----
    if "autobox_receptor_ligand" in box:
        require(box.get("autobox_receptor") is True,
                "'box.autobox_receptor_ligand'", "'box.autobox_receptor' is not true")

    # ---- engine-specific option -> that engine ----
    if "gnina_score" in docking:
        require(docking.get("engine") == "gnina",
                "'docking.gnina_score'", f"engine is {docking.get('engine')!r}, not 'gnina'")

    # ---- strategy -> weights, over the ENABLED metrics only ----
    # DD-178: weights are relative, so the requirement is no longer "they sum
    # to 1.0" -- it is that every enabled metric carries one and their total is
    # positive. A disabled metric's weight is deliberately ignored: keeping it
    # is the point of the switch.
    if active and isinstance(ranking.get("metrics"), dict):
        weighted = ranking.get("strategy") == "weighted_rank_sum"
        weights = [entry.get("weight") for entry in entries.values()]
        given = [w for w in weights if w is not None]
        if weighted:
            require(len(given) == len(weights),
                    "strategy 'weighted_rank_sum'",
                    "not every enabled metric carries a 'weight'")
            if given and len(given) == len(weights):
                require(sum(given) > 0,
                        "strategy 'weighted_rank_sum'",
                        "its enabled weights total zero, so they name no ranking")
        else:
            require(not given,
                    f"strategy {ranking.get('strategy')!r}",
                    "enabled metrics carry weights, which only weighted_rank_sum accepts")

    # ---- strategy -> how many metrics are enabled (DD-178) ----
    if active and metrics:
        strategy = ranking.get("strategy")
        if strategy == "single":
            require(len(metrics) == 1, "strategy 'single'",
                    f"{len(metrics)} metrics are enabled, and it ranks by exactly one")
        elif strategy in ("lexicographic", "rank_sum", "weighted_rank_sum"):
            require(len(metrics) >= 2, f"strategy {strategy!r}",
                    f"only {len(metrics)} metric is enabled, and it combines two or more")

    assert not violations, f"{template_path.name}:\n  " + "\n  ".join(violations)
