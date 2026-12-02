"""
validate_config.py

DD-183 item 5: `dock2md validate-config` -- fail fast on a ranking-config
error BEFORE docking runs, closing the one confirmed remaining gap.

Two tiers, deliberately kept apart rather than merged into one pass:

  * CHEAP tier -- `load_workflow_config` itself. Schema/keys/value types,
    strategy/metric compatibility, weights, GNINA-only-metric-under-wrong-
    engine, `reference_compound.pose` FILE existence, receptor-residue
    resolution, output-path collisions -- all of this already runs at
    config-load time (verified directly against the source, not assumed)
    and stays fail-on-first there; `load_workflow_config` is not touched
    by this module. This tier costs nothing beyond a YAML parse.

  * PREFLIGHT tier -- resolving a `reference_compound.pose` reference into
    its `InteractionFingerprint` (`reference_resolution.
    ensure_reference_fingerprint`). Config loading validates that the pose
    FILE exists and is a format Dock2MD reads; it deliberately does NOT
    run PLIP against it (config loading stays PLIP-free by design, so
    merely reading a YAML never triggers interaction analysis). But a
    pose that exists and parses can still be unparseable in a way only
    complex reconstruction discovers, or can yield zero interactions with
    the receptor -- both currently surface only after docking has already
    run (`RunEngine._finalize_ranking`). This tier makes exactly that one
    check happen here instead: one real PLIP call against one pose,
    seconds, not "expensive computation" in the sense config-loading's
    PLIP-free rule was guarding against (repeating a hundred-candidate
    interaction analysis on every config parse).

`validate_workflow_config` collects BOTH tiers' outcomes into one report
rather than raising on the first: if config loading itself fails, that is
the whole report (nothing past it can be checked); if it succeeds, the
preflight tier's outcome (success, or its own failure) is added to the
same report. This does not retroactively make `load_workflow_config`
collect every one of ITS OWN independent errors (schema/weights/GNINA/
etc. still fail on first there, unchanged, so existing callers like `run`
see identical behavior) -- only the two tiers described above are
combined here.

Follow-up (still DD-183 item 5): the PREFLIGHT tier is not only reachable
through `dock2md validate-config` -- `resolve_reference_preflight` below is
the ONE function both that command and `RunEngine`/`InteractionsEngine`
call, so the automatic, silent preflight `run`/`interactions --config`
now run before docking/PLIP begins (see each engine's own `_run_reference_
preflight`) is genuinely the SAME machinery, not a parallel
re-implementation, and its result -- the resolved `InteractionFingerprint`
-- is cached by the caller and handed to `_finalize_ranking` instead of
being resolved (and therefore PLIP'd) a second time.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

from .exceptions import Dock2MDError
from .fingerprint import InteractionFingerprint
from .reference_resolution import ensure_reference_fingerprint
from .utils import ChemistryBasis
from .workflow_config import WorkflowConfigError, load_workflow_config


def resolve_reference_preflight(
    workflow: Any,
    *,
    receptor: Optional[Path],
    engine: str,
    chemistry_basis: str = ChemistryBasis.REFERENCE_CHEMISTRY.value,
) -> Optional[InteractionFingerprint]:
    """
    The ONE reusable preflight step (DD-183 item 5): resolve `workflow`'s
    configured `interaction_similarity` reference now, if any, through
    `ensure_reference_fingerprint` -- the exact same resolve-or-pass-
    through `_finalize_ranking` used to call on its own. Every caller
    (`validate_workflow_config` below, `RunEngine`/`InteractionsEngine`'s
    own `_run_reference_preflight`) goes through this one function, so
    there is exactly one implementation of "what counts as a valid
    reference" no matter which entry point asks.

    Returns `None` when no reference is configured (nothing to resolve --
    not a failure). Raises whatever `ensure_reference_fingerprint` raises
    (a `Dock2MDError` subclass, e.g. `ReferenceResolutionError`) on a real
    failure -- never swallowed here, so a caller that wants fail-fast
    behavior (the automatic preflight) gets it for free by just not
    catching, and a caller that wants a report (`validate_workflow_config`)
    catches it itself.

    `workflow` is loosely typed (`WorkflowConfig` or
    `InteractionsWorkflowConfig` -- both expose `.reference_fingerprint`)
    deliberately, so this one function serves both `run` and
    `interactions --config` without a shared base class neither already
    has.
    """

    reference = getattr(workflow, "reference_fingerprint", None)
    if reference is None:
        return None
    kwargs: dict[str, Any] = {"receptor": receptor, "engine": engine}
    if chemistry_basis != ChemistryBasis.REFERENCE_CHEMISTRY.value:
        kwargs["chemistry_basis"] = chemistry_basis
    fingerprint, _resolved_from = ensure_reference_fingerprint(reference, **kwargs)
    return fingerprint


@dataclass
class ValidationReport:
    """
    `ok` is True only when BOTH tiers passed (or the preflight tier had
    nothing to check, e.g. no `interaction_similarity`/pose-form
    reference configured). `errors`/`warnings` are always populated,
    never `None`, so a caller never has to guard against a missing list.
    """

    ok: bool
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)


def validate_workflow_config(
    path: Path, *, cli_overrides: Optional[dict] = None,
) -> ValidationReport:
    """
    Run both tiers against one `run --config` workflow YAML. Never raises
    for a validation FAILURE (that is what the report is for) -- only an
    unexpected internal error would propagate.
    """

    try:
        workflow = load_workflow_config(path, cli_overrides=cli_overrides or {})
    except (WorkflowConfigError, Dock2MDError) as exc:
        return ValidationReport(ok=False, errors=[str(exc)])

    errors: list[str] = []
    warnings: list[str] = list(workflow.deprecation_warnings)

    try:
        resolve_reference_preflight(
            workflow,
            receptor=workflow.run_config.receptor,
            engine=workflow.run_config.engine,
        )
    except Dock2MDError as exc:
        errors.append(str(exc))

    return ValidationReport(ok=not errors, errors=errors, warnings=warnings)


#
# The kinds `validate-config --kind` accepts. DD-336 added "md-batch".
#
# `cli/docking.py` repeats this tuple as its argparse `choices` rather than
# importing it: that import is deliberately lazy there (inside the handler,
# not at parser-build time) because this module pulls in `workflow_config`,
# `fingerprint` and `reference_resolution`, and the CLI must not pay for
# that on every invocation just to describe a flag. The two are pinned
# equal by `tests/unit/test_dd336_validate_config_md_batch.py`, so the
# duplication cannot drift silently -- which it did when DD-336 updated the
# parser and left this tuple at three kinds.
#
CONFIG_KINDS = ("auto", "workflow", "md", "md-batch", "interactions")


#
# F-Y1: YAML files Dock2MD reads that have no `validate-config` kind. They share
# `meta` with the workflow YAML, so `auto` took them for workflow files and
# reported "Unknown key(s) in 'workflow' section", which sends the reader to fix
# a file that is not wrong. These top-level keys are theirs alone.
#
_OTHER_YAML = {
    "filtering (`run`/`dock --filter-config`)": {
        "physicochemical", "druglikeness", "structural_alerts", "toxicity", "admet",
    },
    "ChEMBL (`chembl retrieve`)": {"target", "activity", "quality", "assay", "inactivity", "structure"},
    "model-dataset export (`export-dataset --config`)": {"export_dataset"},
    "execution-profile (`--execution`)": {"backend", "cleanup", "remote_workdir", "scheduler"},
}


def _other_yaml_kind(path: Path) -> Optional[str]:
    import yaml

    with Path(path).open("r", encoding="utf-8") as handle:
        document = yaml.safe_load(handle)
    if not isinstance(document, dict):
        return None
    from .analysis_workflow_config import _TOP_LEVEL_KEYS as interactions_keys
    from .md_batch_config import VALID_MODES
    from .md_workflow_config import _TOP_LEVEL_KEYS as md_keys
    from .workflow_config.schema import _TOP_LEVEL_KEYS as workflow_keys

    # `meta` and `output` are shared with the other files; any OTHER key of a
    # known kind (`receptor`, `ligands`, `force_field`...) means this is a
    # workflow, MD or interactions file with a stray key, which the kind's own
    # loader reports correctly ("Unknown key(s) ['toxicity']").
    known = (md_keys | workflow_keys | set(VALID_MODES) | interactions_keys) - {"meta", "output"}
    if set(document) & known:
        return None
    for name, own in _OTHER_YAML.items():
        if set(document) & own:
            return name
    return None


def _is_model_dataset_file(path: Path) -> bool:
    import yaml

    from .model_dataset_template import is_model_dataset_document

    try:
        document = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    except Exception:
        return False
    return is_model_dataset_document(document)


def _validate_model_dataset(path: Path) -> ValidationReport:
    """DD-404: a model_dataset.yaml is checked by its own loader, the call
    `export-dataset --config` makes first; nothing is docked or written.
    What the run would change or note is reported as warnings."""

    from .exceptions import Dock2MDError
    from .model_dataset_template import load_model_dataset_config

    try:
        plan = load_model_dataset_config(path)
    except Dock2MDError as error:
        return ValidationReport(ok=False, errors=[str(error)])
    return ValidationReport(ok=True, warnings=list(plan.notes))


def detect_config_kind(path: Path) -> Optional[str]:
    """
    DD-249: the kind from the document's top-level keys, using each
    loader's own key set rather than a third list. Returns `None` when the
    keys fit more than one kind or none -- the caller refuses rather than
    guesses.

    DD-336 added the third kind, "md-batch". `md batch` has always had its
    own YAML -- the four mode blocks `multiple_ligands`,
    `multiple_simulations`, `parameter_sweep` and `custom_per_run_settings`
    -- but `validate-config` had no name for it, so the shipped
    `md_batch.yaml` was rejected by `auto` (keys fit neither) and by both
    `--kind md` and `--kind workflow` (unknown keys), while `md batch`
    parsed the same file. `VALID_MODES` is that loader's own key set, so
    this stays one list per kind, owned by the loader, exactly as DD-249
    decided. The three sets are disjoint today, which is checked by a test
    rather than assumed: subtracting the others keeps the detection honest
    if a future key is ever added to two of them.
    """

    import yaml

    from .analysis_workflow_config import _TOP_LEVEL_KEYS as interactions_keys
    from .md_batch_config import VALID_MODES
    from .md_workflow_config import _TOP_LEVEL_KEYS as md_keys
    from .workflow_config.schema import _TOP_LEVEL_KEYS as workflow_keys

    with Path(path).open("r", encoding="utf-8") as handle:
        document = yaml.safe_load(handle)
    if not isinstance(document, dict):
        return None

    batch_keys = set(VALID_MODES)
    distinctive = {
        "md": md_keys - workflow_keys - batch_keys - interactions_keys,
        "workflow": workflow_keys - md_keys - batch_keys - interactions_keys,
        "md-batch": batch_keys - md_keys - workflow_keys - interactions_keys,
        "interactions": interactions_keys - md_keys - workflow_keys - batch_keys,
    }
    keys = set(document)
    matched = sorted(name for name, own in distinctive.items() if keys & own)
    if not matched and keys & (workflow_keys & interactions_keys - {"meta", "output"}):
        # Only keys the workflow and existing-docking schemas share (`docking`,
        # `ranking`, `binding_requirements`...): a workflow file, as before the
        # `interactions` kind existed, and not "could not tell".
        return "workflow"
    if len(matched) != 1:
        return None
    return matched[0]


def validate_config_file(path: Path, *, kind: str = "auto") -> tuple[str, ValidationReport]:
    """
    DD-249: `dock2md validate-config` for either YAML a user writes. The
    MD YAML used to have no load-only check at all, so a typo surfaced when
    `md run` started -- or, for a flat `protocol:` key, never.

    Returns the kind that was checked with the report. An MD config is
    checked by `load_md_workflow_config` alone, the same call `md run` makes
    first; nothing is built or run.
    """

    path = Path(path)
    if not path.exists():
        return kind, ValidationReport(ok=False, errors=[f"Config file not found: {path}"])
    if path.is_dir():
        return kind, ValidationReport(ok=False, errors=[f"Config path is a directory, not a file: {path}"])
    if kind == "auto" and _is_model_dataset_file(path):
        return "model-dataset", _validate_model_dataset(path)
    if kind == "auto":
        try:
            other = _other_yaml_kind(path)
            detected = None if other else detect_config_kind(path)
        except Exception as exc:  # malformed YAML: report it, never a traceback
            return kind, ValidationReport(ok=False, errors=[f"Could not read YAML: {exc}"])
        if other:
            return kind, ValidationReport(ok=False, errors=[
                f"This looks like a {other} YAML, which has no `validate-config` kind; "
                "that command checks it when it reads it. `validate-config` checks workflow, "
                "md, md-batch and interactions YAML (`--kind`).",
            ])
        if detected is None:
            return kind, ValidationReport(ok=False, errors=[
                "Could not tell whether this is a workflow (`run --config`), an MD "
                "(`md run`), an MD-batch (`md batch`) or an existing-docking "
                "(`interactions --config`) YAML from its top-level keys. "
                "Pass --kind workflow, --kind md, --kind md-batch or --kind interactions. "
                "Filtering, ChEMBL, model-dataset export and execution-profile YAML have no kind here; "
                "`filter`, `chembl retrieve`, `export-dataset` and `--execution` check them when they read them.",
            ])
        kind = detected
    if kind == "workflow":
        return kind, validate_workflow_config(path)

    if kind == "interactions":
        import yaml

        from .analysis_workflow_config import AnalysisWorkflowConfigError, load_existing_docking_config

        try:
            workflow = load_existing_docking_config(path)
        except (AnalysisWorkflowConfigError, Dock2MDError) as exc:
            return kind, ValidationReport(ok=False, errors=[str(exc)])
        except yaml.YAMLError as exc:
            return kind, ValidationReport(ok=False, errors=[f"Could not read YAML: {exc}"])
        errors: list[str] = []
        try:
            resolve_reference_preflight(
                workflow,
                receptor=workflow.interactions_config.receptor,
                engine=workflow.interactions_config.engine,
            )
        except Dock2MDError as exc:
            errors.append(str(exc))
        return kind, ValidationReport(ok=not errors, errors=errors)

    if kind == "md-batch":
        #
        # DD-336: the same load-only call `md batch` makes first, so this
        # command keeps its contract of "the check the real command would
        # do, with nothing built or run". Both error types are caught
        # because `load_batch_spec` raises its own `BatchConfigError` for
        # the batch document and lets the referenced MD setup's
        # `MDWorkflowConfigError` through unchanged -- a batch file whose
        # `md_setup` is wrong is a failure of this file, and reporting it
        # here is the point of validating ahead of an overnight job.
        #
        import yaml

        from .md_batch_config import (
            BatchConfigError, batch_item_errors, expand_batch, load_batch_spec,
        )
        from .md_workflow_config import MDWorkflowConfigError as _MDError

        try:
            spec = load_batch_spec(path)
            item_errors = batch_item_errors(expand_batch(spec))
        except (BatchConfigError, _MDError, Dock2MDError) as exc:
            return kind, ValidationReport(ok=False, errors=[str(exc)])
        except yaml.YAMLError as exc:
            # Both loaders call `yaml.safe_load` without handling a syntax
            # error, so an explicit `--kind` on a broken file reached the
            # user as a raw `ParserError` traceback -- a refusal this
            # command exists to report, delivered as if Dock2MD had
            # crashed. `auto` never showed it, because detection parses
            # first and catches it (see above), which is why it went
            # unnoticed. Reported here in the same shape as every other
            # finding, for the same reason DD-337 gave.
            return kind, ValidationReport(ok=False, errors=[f"Could not read YAML: {exc}"])
        return kind, ValidationReport(ok=not item_errors, errors=item_errors)

    import yaml

    from .md_workflow_config import MDWorkflowConfigError, load_md_workflow_config

    try:
        load_md_workflow_config(path)
    except (MDWorkflowConfigError, Dock2MDError) as exc:
        return kind, ValidationReport(ok=False, errors=[str(exc)])
    except yaml.YAMLError as exc:
        # Same gap, pre-dating DD-336, on `--kind md`. Fixed together
        # rather than left asymmetric with the branch above.
        return kind, ValidationReport(ok=False, errors=[f"Could not read YAML: {exc}"])
    return kind, ValidationReport(ok=True)
