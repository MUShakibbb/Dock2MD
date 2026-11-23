#!/usr/bin/env python3
"""
Dock2MD sequential MD batch -- specification model and expansion.

This module is the *pure* half of `dock2md md batch`. It knows nothing about
GROMACS, OpenMM, or `run_md_workflow`; it only turns a small batch YAML into a
deterministic list of concrete per-item MD workflow configs (plain dicts in
the exact shape `md_workflow_config.load_md_workflow_config` accepts).

Design principle (orchestration-first): `md run` defines ONE simulation;
`md batch` defines WHICH simulations to run, in what order, and how to handle
their execution. A batch spec therefore orchestrates complete MD workflows --
it never becomes a second MD-configuration language. `md_setup` may point at
a canonical workflow config (md_standard.yaml / md_charmm.yaml / md_apo.yaml /
any validated file) that is loaded through the SAME loader `md run` uses;
`multiple_simulations` orchestrates fully-independent, already-complete MD
workflow configs the same way. The single source of truth for scientific
parameters stays in those workflow files.

Why this split exists (and why it matches proven workflow-tool design):

  compact spec  ->  concrete jobs  ->  isolated workspaces  ->  recorded
  completion  ->  resumable execution

That is the same shape signac/flow (state point -> hashed job dir) and
DPDispatcher (task list -> monitor-until-finish) converge on. Here:

  md_batch.yaml  ->  expand_batch()  ->  N MDWorkflowConfig  ->  run_md_workflow()
  sequentially, each into its own item_NN/ workspace.

Mode selection follows the same DD-167 `enabled:` vocabulary as
`md_standard.yaml`'s `input:`/`force_field:` blocks (docs/YAML_DESIGN_
PRINCIPLES.md 2.2/5.2): the four modes are sibling top-level blocks, each
self-contained with its own `md_setup`/`ligands`/`runs`/`simulations`, and
exactly one may have `enabled: true`. The user-facing YAML vocabulary is
deliberately scientific rather than implementation-flavored (a biologist
reads `md_setup`/`ligands`/`prepared_complex`/`reference_ligand`, never
`base`/`override`/`config_list`) -- see the Shakib biologist-UX review. Each
list entry (a ligand, a run, a simulation) may also carry its own
`enabled: true/false`, so a user can skip one without deleting it; that flag
never enters the generated MD config.

The two functions worth the heaviest tests are down here, not in the
orchestrator:

  * recursive_merge -- the deterministic md_setup+override semantics. Mapping
    keys merge recursively; everything else (scalars, lists, None) is
    *replaced*, never appended or deduplicated. This is the single most
    likely place to introduce a silent scientific/reproducibility bug, so
    it is exhaustively unit-tested.
  * expand_batch -- turns the batch modes (multiple_ligands / parameter_sweep
    / custom_per_run_settings / multiple_simulations) into the same item list
    with stable ids and ordering. multiple_ligands / parameter_sweep /
    custom_per_run_settings all derive from one shared `md_setup` MD config
    (a path to e.g. md_standard.yaml, or an inline mapping);
    multiple_simulations orchestrates fully-independent, already-complete MD
    workflow configs.

See batch_design_review_external_packages.md for the full design rationale.
"""

from __future__ import annotations

import copy
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

from .exceptions import Dock2MDError

try:  # PyYAML is a core Dock2MD dependency; surface a clear error if missing.
    import yaml
except ImportError as exc:  # pragma: no cover - environment guard
    raise ImportError(
        "PyYAML is not installed in the active Python environment.",
        "Install it (it is a core Dock2MD dependency: `pip install -e .`).",
    ) from exc


# The batch modes, as the YAML actually spells them (biologist-facing
# vocabulary; see the module docstring). Internal Python attribute names on
# BatchSpec stay the pre-existing base/ligands/sweep/items/configs -- only
# the YAML-facing keys changed.
#   multiple_ligands / parameter_sweep / custom_per_run_settings  -> share ONE
#       `md_setup` MD config, with per-item overrides.
#   multiple_simulations                                          -> orchestrate
#       fully-independent, already-complete MD workflow configs (no shared
#       md_setup).
VALID_MODES = (
    "multiple_ligands", "multiple_simulations",
    "parameter_sweep", "custom_per_run_settings",
)
VALID_ON_FAILURE = ("stop", "continue")

# Fallback run identifier prefixes, used only when an item carries no `name`.
_MODE_ID_PREFIX = {
    "multiple_ligands": "ligand",
    "parameter_sweep": "param",
    "custom_per_run_settings": "item",
    "multiple_simulations": "config",
}


class BatchConfigError(Dock2MDError, ValueError):
    """
    Raised when a batch specification is structurally invalid.

    DD-337: this was a plain `ValueError`, so `main()`'s DD-060B handler --
    which reports a `Dock2MDError` as one clean line and keeps tracebacks
    for genuinely unexpected failures -- did not recognize it, and every
    ordinary bad batch config exited through the `except Exception` branch
    with a full stack. A config with no mode enabled printed eight frames
    above an error message that was already complete and actionable ("No
    batch mode is enabled -- exactly one of (...) must have 'enabled:
    true'"), which is the DD-332 failure mode one level up: a stack trace
    for a user's typo teaches the user to ignore stack traces.

    `ValueError` is kept in the bases so that anything catching it keeps
    working; `Dock2MDError` is added so that the CLI reports it the way it
    reports every other config error. `MDWorkflowConfigError`, which this
    module lets through unchanged from a referenced `md_setup`, has been a
    `Dock2MDError` all along -- so the two halves of one `md batch`
    invocation reported the same class of mistake in two different ways.
    """


@dataclass
class BatchItemSpec:
    """One expanded, ready-to-run MD workflow config (plus its bookkeeping)."""

    index: int               # 1-based position in the batch (drives item_NN/)
    id: str                  # stable orchestration id (from the spec or derived)
    config: dict             # fully-merged MD workflow config, ready to materialize
    ligand_identity: Optional[str] = None  # multiple_ligands only -- ligand_name/id, for reporting


@dataclass
class BatchSpec:
    """Parsed batch specification."""

    mode: str
    base: Optional[dict] = None        # shared MD config (multiple_ligands/parameter_sweep/custom_per_run_settings); None for multiple_simulations
    ligands: Optional[list] = None       # multiple_ligands
    sweep: Optional[list] = None         # parameter_sweep
    items: Optional[list] = None         # custom_per_run_settings
    configs: Optional[list] = None       # multiple_simulations -- list of {id, config(dict)}
    on_failure: str = "stop"
    resume: bool = False
    workspace_root: Optional[str] = None
    combined_results: bool = True        # multiple_ligands only -- see combined_results.enabled
    combined_results_formats: tuple = ("tiff", "svg")  # combined_results.figure
    source_path: Optional[Path] = None


# ---------------------------------------------------------------------------
# Deterministic override merge -- THE core reproducibility primitive.
# ---------------------------------------------------------------------------
def recursive_merge(base: dict, override: dict) -> dict:
    """
    Merge ``override`` onto ``base`` and return a NEW dict (``base`` is never
    mutated).

    Rules, intentionally simple and total (no surprises):

      * If both values are mappings  -> recurse (keys present in either survive;
        keys only in ``override`` are added; keys only in ``base`` are kept).
      * Otherwise (scalar, list, None, or mapping-vs-non-mapping mismatch)
        -> ``override`` REPLACES ``base`` entirely. Lists are replaced, never
        concatenated; ``None`` replaces (use it to clear a field).

    This is what makes ``parameter_sweep`` able to override *any*
    MDWorkflowConfig field: a sweep entry is just a partial config dict
    merged by these rules.
    """
    result = copy.deepcopy(base)
    if not isinstance(override, dict):
        raise BatchConfigError(f"override must be a mapping, got {type(override).__name__}")
    for key, value in override.items():
        left = result.get(key)
        if isinstance(left, dict) and isinstance(value, dict):
            result[key] = recursive_merge(left, value)
        else:
            result[key] = copy.deepcopy(value)
    return result


# ---------------------------------------------------------------------------
# Path resolution -- a workflow YAML's relative paths are meaningful only
# relative to ITS OWN directory. `md batch` merges the loaded document and
# later re-serializes it into a completely different directory (item_NN/);
# if relative strings survived that round-trip unresolved, loading the
# materialized config would silently resolve them against item_NN/ instead
# -- pointing at the wrong file, or nothing at all. Resolving to absolute
# paths HERE, before the document is merged or rewritten anywhere, makes
# the meaning immune to where it is later written.
# ---------------------------------------------------------------------------
_PATH_KEYS = (
    "file", "receptor", "pose", "str", "mol2", "reference",
    "directory", "receptor_directory", "ligand_directory", "ligand_mol2",
)


def _abs_path(value: Any, base_dir: Optional[Path]) -> Any:
    if base_dir is None or not isinstance(value, str) or not value:
        return value
    p = Path(value)
    return str(p) if p.is_absolute() else str((base_dir / p).resolve())


def _resolve_document_paths(document: dict, base_dir: Path) -> dict:
    """Return a COPY of ``document`` with every relative path-bearing field
    (DD-167 `input.<mode>.*` and the legacy `complex`/`ligand.reference`
    spelling) rewritten to an absolute path anchored at ``base_dir``."""
    result = copy.deepcopy(document)

    input_block = result.get("input")
    if isinstance(input_block, dict):
        for mode_blk in input_block.values():
            if isinstance(mode_blk, dict):
                for key in _PATH_KEYS:
                    if key in mode_blk:
                        mode_blk[key] = _abs_path(mode_blk[key], base_dir)

    if isinstance(result.get("complex"), str):
        result["complex"] = _abs_path(result["complex"], base_dir)
    ligand_blk = result.get("ligand")
    if isinstance(ligand_blk, dict) and "reference" in ligand_blk:
        ligand_blk["reference"] = _abs_path(ligand_blk["reference"], base_dir)

    charmm = ((result.get("force_field") or {}).get("charmm36")
              if isinstance(result.get("force_field"), dict) else None)
    if isinstance(charmm, dict):
        for key in ("ff_dir", "cgenff_charmm2gmx_script", "err_path"):
            if key in charmm:
                charmm[key] = _abs_path(charmm[key], base_dir)

    return result


# ---------------------------------------------------------------------------
# Shared MD config loading -- ONE validation path for every simulation.
# ---------------------------------------------------------------------------
def _load_md_config_dict(path: Path) -> dict:
    """
    Load a complete MD workflow config and return it as a plain dict, using the
    SAME loader `dock2md md run <config.yaml>` uses.

    This is the linchpin of the orchestration-first design: a batch spec never
    invents its own MD-configuration reader. A `md_setup:` file or a
    `multiple_simulations` entry is validated by the real MD workflow loader,
    so an invalid referenced config fails exactly as it would under `md run`
    -- not with a silent, batch-specific quirk. The raw mapping is returned
    (not the validated MDWorkflowConfig object) so it can be merged /
    materialized downstream -- with its own relative paths already resolved
    against ITS OWN directory (see `_resolve_document_paths`), so a later
    item_NN/ rewrite cannot change what they mean.
    """
    from .md_workflow_config import load_md_workflow_config

    path = Path(path)
    load_md_workflow_config(path)  # validates via the real loader; raises on bad config
    with path.open("r", encoding="utf-8") as handle:
        document = yaml.safe_load(handle)
    if not isinstance(document, dict):
        raise BatchConfigError(
            f"MD workflow config must be a YAML mapping: {path}"
        )
    return _resolve_document_paths(document or {}, path.parent)


# ---------------------------------------------------------------------------
# Per-item enabled: true/false -- lets a user skip an entry (a ligand, a run,
# a simulation) without deleting it. Filtering happens BEFORE indexing, so
# item_NN/ numbering stays contiguous over only the entries that actually run.
# ---------------------------------------------------------------------------
def _is_item_enabled(raw: Any) -> bool:
    return not (isinstance(raw, dict) and raw.get("enabled") is False)


def _filter_enabled(raw_items: list) -> list:
    return [r for r in raw_items if _is_item_enabled(r)]


# ---------------------------------------------------------------------------
# Per-mode expansion -> a single homogeneous item list.
# ---------------------------------------------------------------------------
def _item_id(raw: Any, index: int, mode: str) -> str:
    """Stable id for an item: explicit `name` (or the legacy `id`/
    `identifier`), else a filename stem, else a deterministic fallback.
    Deterministic = identical spec -> identical ids."""
    if isinstance(raw, dict):
        explicit = raw.get("name") or raw.get("id") or raw.get("identifier")
        if explicit:
            return str(explicit)
        for key in ("prepared_complex", "protein", "charmm_gui_output", "md_setup",
                    "file", "docked_complex", "reference", "complex"):
            if raw.get(key):
                return Path(str(raw[key])).stem
    return f"{_MODE_ID_PREFIX[mode]}_{index:02d}"


def _active_input_mode(base: dict) -> str:
    """
    Identify the DD-167 `input.<mode>.enabled` mode actually active in
    ``base``, instead of guessing from the legacy `system.mode` field (which
    current templates like md_standard.yaml/md_charmm.yaml no longer set).

    Falls back to `system.mode` (default "complex") only when `base` carries
    no `input:` block at all -- the legacy vocabulary path.
    """
    input_block = base.get("input")
    if isinstance(input_block, dict) and input_block:
        enabled = [
            name for name, blk in input_block.items()
            if isinstance(blk, dict) and blk.get("enabled") is True
        ]
        if len(enabled) == 1:
            return enabled[0]
        if len(enabled) > 1:
            raise BatchConfigError(
                f"'md_setup' has more than one enabled input mode: {sorted(enabled)}"
            )
        if len(input_block) == 1:
            # A single mode block with no explicit `enabled:` is implicitly
            # active -- same "sole mode" rule load_md_workflow_config applies.
            return next(iter(input_block))
        raise BatchConfigError(
            "'md_setup' has an 'input:' block but no mode is enabled -- fix "
            "that MD setup file, it would be rejected by 'md run' too."
        )
    return (base.get("system") or {}).get("mode", "complex")


# Biologist-facing ligand-entry field names -> the technical DD-167 field
# name they mean. Only recognized aliases are rewritten; any field name not
# listed here (including the legacy technical names themselves) passes
# through unchanged, so a batch item can still be written in the raw
# technical vocabulary if needed.
_LIGAND_FIELD_ALIASES = {
    "prepared_complex": "file",
    "protein": "receptor",
    "docked_ligand": "pose",
    "charmm_gui_output": "directory",
    "reference_ligand": "reference",
    "ligand_name": "resname",
}


# Batch-item bookkeeping keys: read by the batch layer itself, never placed
# into the MD config, so they are not "dropped" when they are absent from it.
_LIGAND_BOOKKEEPING_KEYS = frozenset({"name", "id", "identifier", "enabled"})


def _refuse_unplaced_item_keys(
    ligand: dict, norm: dict, placed: set, *, mode: str, accepted: list,
) -> None:
    """
    F-A1: refuse a ligand entry carrying a field that cannot be placed in the
    base's active input mode. Dropping it silently let `md batch` simulate
    the BASE system under the item's own name (a `protein:`/`docked_ligand:`
    entry over a complex-mode `md_setup` ran the base `complex.pdb`).

    A field whose value is None is "auto-detect / not supplied" (see
    `_ligand_override`) and is never an error. Names are reported in the
    spelling the user wrote.
    """
    dropped = []
    for raw_key, value in ligand.items():
        key = _LIGAND_FIELD_ALIASES.get(raw_key, raw_key)
        if value is None or key in _LIGAND_BOOKKEEPING_KEYS or key in placed:
            continue
        dropped.append(raw_key)
    if dropped:
        label = ligand.get("name") or ligand.get("id") or ligand.get("identifier") or "<unnamed>"
        raise BatchConfigError(
            f"multiple_ligands entry {label!r}: field(s) {sorted(dropped)} cannot be "
            f"used with the md_setup input mode {mode!r} and would be silently ignored, "
            f"so the batch would simulate the md_setup's own system instead. "
            f"This mode accepts: {accepted}. Change the entry or the md_setup's "
            f"input mode."
        )


def _refuse_entry_without_system(ligand: dict, placed: dict, system_keys: tuple, mode: str) -> None:
    """
    F-A1, second half: an entry that places no system file at all (only a name, or only `None` values)
    leaves the `md_setup`'s own file in force, so the batch runs the base system again under the
    entry's name -- the same wrong result as a dropped field, with nothing dropped.
    """
    if any(key in placed for key in system_keys):
        return
    label = ligand.get("name") or ligand.get("id") or ligand.get("identifier") or "<unnamed>"
    raise BatchConfigError(
        f"multiple_ligands entry {label!r} names no system file for the md_setup input mode "
        f"{mode!r} (one of {list(system_keys)}), so it would run the md_setup's own system under "
        "this entry's name. Give the entry its own file."
    )


def _ligand_override(base: dict, ligand: dict, *, base_dir: Optional[Path] = None) -> dict:
    """
    Build the partial config that pins one ligand's files onto ``base``.

    Ligand entries use scientific vocabulary (`prepared_complex`, `protein`,
    `docked_ligand`, `charmm_gui_output`, `reference_ligand`, `ligand_name`)
    translated here to the technical DD-167 field names via
    `_LIGAND_FIELD_ALIASES`, and support BOTH vocabularies the loader
    accepts, so a batch spec works whether its `md_setup` uses the current
    DD-167 `input.<mode>` spelling or the legacy top-level `complex`/`ligand`
    spelling. Under DD-167, the field set differs by mode -- `complex`/
    `complex_cgenff` take a single `file`, `receptor_and_pose`/
    `receptor_and_pose_cgenff` take separate `receptor`/`pose` files,
    `charmm_gui` takes a `directory` and spells its resname field
    `ligand_resname` rather than `resname` -- so only the fields the active
    mode actually accepts are copied through, taken from `_INPUT_MODE_KEYS`
    (the parser's own source of truth, not a second copy of it).

    `ligand_name: null` (the shown default, matching `resname: null`/
    `ligand_resname: null` in md_standard.yaml/md_charmm.yaml) means
    "auto-detect, do not override" -- a field the batch item is silent about
    (None or absent) is simply never copied into the override, so
    `recursive_merge` leaves whatever `base` already has (including its own
    auto-detect) untouched.

    Precedence is "batch item wins": only fields the batch item actually
    supplies are copied into the override, so `recursive_merge` leaves any
    field `base` already has untouched when the item is silent about it, and
    replaces it when the item names a value -- including a value identical to
    `base`'s (a harmless no-op), and including the case where `base`'s own
    ligand identity is absent entirely (the item's fields are then the only
    source, not a partial/failing merge).

    ``base_dir`` (the batch file's own directory) resolves the ligand item's
    relative file paths to absolute BEFORE they enter the merged config, for
    the same reason `_load_md_config_dict` resolves `base`'s own paths: the
    merged config is later re-serialized into item_NN/, a different
    directory, and a still-relative string would silently change meaning.
    """
    norm = {_LIGAND_FIELD_ALIASES.get(k, k): v for k, v in ligand.items()}
    identifier = ligand.get("name") or ligand.get("id") or ligand.get("identifier")

    if "input" in base:
        from .md_workflow_config import _INPUT_MODE_KEYS

        mode = _active_input_mode(base)
        known = _INPUT_MODE_KEYS.get(mode, set())
        slot: dict = {}
        for key in ("receptor", "pose", "file", "str", "mol2", "reference", "directory"):
            if key in known and norm.get(key) is not None:
                slot[key] = _abs_path(str(norm[key]), base_dir)
        # `file` also accepts the batch-only aliases `docked_complex`/`complex`.
        if "file" in known and "file" not in slot:
            legacy_file = norm.get("docked_complex") or norm.get("complex")
            if legacy_file is not None:
                slot["file"] = _abs_path(str(legacy_file), base_dir)
        resname_val = norm.get("resname")
        if resname_val is not None:
            if "resname" in known:
                slot["resname"] = resname_val
            elif "ligand_resname" in known:
                slot["ligand_resname"] = resname_val
        if "identifier" in known and identifier is not None:
            slot["identifier"] = str(identifier)
        placed = {k for k in ("receptor", "pose", "file", "str", "mol2", "reference", "directory")
                  if k in known}
        if "file" in known:
            placed |= {"docked_complex", "complex"}
        if "resname" in known or "ligand_resname" in known:
            placed.add("resname")
        _refuse_unplaced_item_keys(
            ligand, norm, placed, mode=mode, accepted=sorted(placed - {"docked_complex", "complex"}),
        )
        _refuse_entry_without_system(ligand, slot, ("file", "receptor", "pose", "directory"), mode)
        return {"input": {mode: slot}}

    # Legacy vocabulary: complex (top-level) + ligand.reference/resname/identifier.
    docked = norm.get("file")
    if docked is None:
        docked = norm.get("docked_complex")
    if docked is None:
        docked = norm.get("complex")
    reference = norm.get("reference")
    resname = norm.get("resname")

    target: dict = {}
    if docked is not None:
        target["complex"] = _abs_path(str(docked), base_dir)
    ligand_block: dict = {}
    if reference is not None:
        ligand_block["reference"] = _abs_path(str(reference), base_dir)
    if resname is not None:
        ligand_block["resname"] = str(resname)
    if identifier is not None:
        ligand_block["identifier"] = str(identifier)
    if ligand_block:
        target["ligand"] = ligand_block
    _refuse_unplaced_item_keys(
        ligand, norm, {"file", "docked_complex", "complex", "reference", "resname"},
        mode="legacy (top-level complex/ligand)",
        accepted=["file", "reference", "resname"],
    )
    _refuse_entry_without_system(ligand, target, ("complex",), "legacy (top-level complex/ligand)")
    return target


def _ligand_identity(ligand: dict) -> Optional[str]:
    """Human-readable ligand identity for reporting (batch_summary.csv,
    combined_results.csv) -- ligand_name if given, else the batch item name."""
    for key in ("ligand_name", "resname"):
        value = ligand.get(key)
        if value:
            return str(value)
    identifier = ligand.get("name") or ligand.get("id") or ligand.get("identifier")
    return str(identifier) if identifier else None


def expand_batch(spec: BatchSpec) -> list[BatchItemSpec]:
    """
    Expand a ``BatchSpec`` into a deterministic, ordered list of per-item
    configs.

    ``multiple_ligands`` / ``parameter_sweep`` / ``custom_per_run_settings``
    are PURE: they merge a shared ``base`` (already resolved + loaded by
    ``load_batch_spec``) with per-item overrides. ``multiple_simulations`` is
    also pure: its per-item configs are pre-resolved + loaded by
    ``load_batch_spec`` (through the real MD workflow loader), so no file IO
    happens here.

    Entries with an explicit `enabled: false` are dropped BEFORE indexing, so
    item_NN/ numbering stays contiguous over only what actually runs.
    """
    if spec.mode == "multiple_simulations":
        raw_items = spec.configs or []
        builder = None  # multiple_simulations entries already carry their full config
    elif spec.mode == "multiple_ligands":
        raw_items = spec.ligands or []
        batch_dir = spec.source_path.parent if spec.source_path else None
        builder = lambda i, lig: _ligand_override(spec.base, lig, base_dir=batch_dir)  # noqa: E731
    elif spec.mode == "parameter_sweep":
        raw_items = spec.sweep or []
        builder = lambda i, ov: ov  # noqa: E731
    elif spec.mode == "custom_per_run_settings":
        raw_items = spec.items or []
        builder = lambda i, it: (it.get("settings", it) if isinstance(it, dict) else it)  # noqa: E731
    else:  # pragma: no cover - validated at load time
        raise BatchConfigError(f"unknown batch mode: {spec.mode!r}")

    raw_items = _filter_enabled(raw_items)

    items: list[BatchItemSpec] = []
    for i, raw in enumerate(raw_items, start=1):
        if not isinstance(raw, dict):
            raise BatchConfigError(
                f"batch item #{i} must be a mapping, got {type(raw).__name__}"
            )
        if spec.mode == "multiple_simulations":
            # Each entry is {id, config(dict)} already loaded + validated by
            # load_batch_spec via the real MD workflow loader. No shared
            # md_setup.
            merged = copy.deepcopy(raw["config"])
        else:
            merged = recursive_merge(spec.base, builder(i, raw))
        # `name`/`enabled` are batch bookkeeping, never MD workflow fields --
        # keep them out of the generated config (PR #32 review: `id`/`name`
        # must not leak into MDWorkflowConfig, which would fail
        # _reject_unknown on load).
        merged.pop("id", None)
        merged.pop("name", None)
        merged.pop("enabled", None)
        ligand_identity = _ligand_identity(raw) if spec.mode == "multiple_ligands" else None
        items.append(
            BatchItemSpec(
                index=i, id=_item_id(raw, i, spec.mode), config=merged,
                ligand_identity=ligand_identity,
            )
        )

    # Batch item IDs drive reporting + manifests; they must be unique even
    # though the on-disk workspace is item_NN/ (so no file collision).
    ids = [it.id for it in items]
    if len(ids) != len(set(ids)):
        dupes = sorted({i for i in ids if ids.count(i) > 1})
        raise BatchConfigError(f"Batch item IDs must be unique; duplicates: {dupes}")
    return items


def batch_item_errors(items: list[BatchItemSpec], build: Any = None) -> list[str]:
    """
    Run the MD loader over every item of an expanded batch, as `md batch` does
    when it reaches the item, and return one message per bad item (empty when
    all load). `load_batch_spec` checks the document and the shared
    `md_setup`, not what a `parameter_sweep` run or a `custom_per_run_settings`
    item changes, so a bad value inside one was found hours into an overnight
    job, after the items before it had run. Nothing is written beside the
    batch file: each item is loaded from a temporary directory.

    `build(item, directory)` is how one item is built and loaded; the default
    writes its config there and calls the MD loader. `md batch` passes its own
    `materialize_item_config`, so the check is the very call its loop makes.
    """
    import tempfile

    import yaml

    from .md_workflow_config import MDWorkflowConfigError, load_md_workflow_config

    def default_build(item: BatchItemSpec, scratch: Path) -> None:
        config = copy.deepcopy(item.config)
        config.setdefault("output", {})["workspace"] = str(scratch)
        yaml_path = Path(scratch) / "md_config.yaml"
        yaml_path.write_text(
            yaml.safe_dump(config, sort_keys=False, default_flow_style=False),
            encoding="utf-8",
        )
        load_md_workflow_config(yaml_path)

    errors: list[str] = []
    for item in items:
        with tempfile.TemporaryDirectory(prefix="dock2md-validate-") as scratch:
            try:
                (build or default_build)(item, Path(scratch))
            except MDWorkflowConfigError as exc:
                errors.append(f"item #{item.index} '{item.id}': {exc}")
    return errors


# ---------------------------------------------------------------------------
# Spec loading / validation.
# ---------------------------------------------------------------------------
def _select_mode(document: dict) -> str:
    """
    DD-167-style mode selection: the four batch modes are sibling top-level
    blocks (`multiple_ligands:`/`multiple_simulations:`/`parameter_sweep:`/
    `custom_per_run_settings:`), each with its own `enabled:`. Exactly one
    must be enabled -- same rule and same error shape as `input:`/
    `force_field:` in md_workflow_config.py's `_exactly_one_enabled`,
    reimplemented here rather than imported because a batch mode block also
    carries `md_setup`/`ligands`/etc, not the fixed per-mode key sets that
    helper validates against.
    """
    present = {
        name: document[name] for name in VALID_MODES
        if isinstance(document.get(name), dict)
    }
    enabled = [name for name, block in present.items() if block.get("enabled") is True]
    if len(enabled) == 1:
        return enabled[0]
    if not enabled:
        raise BatchConfigError(
            "No batch mode is enabled -- exactly one of "
            f"{VALID_MODES} must have 'enabled: true'."
        )
    raise BatchConfigError(
        f"More than one batch mode is enabled: {sorted(enabled)} -- "
        "exactly one is allowed."
    )


def _require_enabled_entry(section: str, list_field: str, raw_list: Any) -> None:
    if not isinstance(raw_list, list) or not raw_list:
        raise BatchConfigError(f"{section} requires a non-empty '{list_field}' list.")
    if not any(_is_item_enabled(r) for r in raw_list):
        raise BatchConfigError(
            f"{section} requires at least one ENABLED entry in '{list_field}' "
            "(every entry has 'enabled: false')."
        )


def load_batch_spec(path: Path) -> BatchSpec:
    """Load and validate a batch specification YAML."""
    path = Path(path)
    if not path.exists():
        raise BatchConfigError(f"Batch spec file not found: {path}")
    if path.is_dir():
        raise BatchConfigError(f"Batch spec path is a directory, not a YAML file: {path}")

    try:
        document = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except (OSError, UnicodeDecodeError) as exc:
        raise BatchConfigError(f"Could not read batch spec '{path}': {exc}") from exc
    except yaml.YAMLError as exc:
        raise BatchConfigError(f"Could not read YAML in batch spec '{path}': {exc}") from exc
    if not isinstance(document, dict):
        raise BatchConfigError("Batch spec must be a YAML mapping at the top level.")

    mode = _select_mode(document)
    mode_block = document[mode]
    base_raw = mode_block.get("md_setup")
    base_dir = path.parent if path else Path(".")

    if mode == "multiple_simulations":
        # No shared md_setup: each entry is a complete, independently-
        # validated MD workflow config loaded through the SAME loader
        # `md run` uses.
        if base_raw is not None:
            raise BatchConfigError(
                "multiple_simulations must NOT set 'md_setup' -- each entry "
                "in 'simulations' is already a complete MD setup file."
            )
        raw_simulations = mode_block.get("simulations")
        if not isinstance(raw_simulations, list) or not raw_simulations:
            raise BatchConfigError("multiple_simulations requires a non-empty 'simulations' list.")
        configs: list = []
        for entry in raw_simulations:
            if not isinstance(entry, dict):
                raise BatchConfigError("each 'simulations' entry must be a mapping {name, md_setup}.")
            if not _is_item_enabled(entry):
                continue  # skipped without needing its file to even exist
            cid = entry.get("name") or entry.get("id") or Path(str(entry.get("md_setup", ""))).stem
            cfg_file = entry.get("md_setup")
            if not cfg_file:
                raise BatchConfigError(f"'simulations' entry {cid!r} requires a 'md_setup' file.")
            cfg_path = (base_dir / cfg_file).resolve() if not Path(cfg_file).is_absolute() \
                else Path(cfg_file)
            cfg_dict = _load_md_config_dict(cfg_path)  # validated via the real loader
            configs.append({"id": str(cid), "config": cfg_dict})
        if not configs:
            raise BatchConfigError(
                "multiple_simulations requires at least one ENABLED entry in "
                "'simulations' (every entry has 'enabled: false')."
            )
        base = ligands = sweep = items = None
    else:
        # multiple_ligands / parameter_sweep / custom_per_run_settings -- all
        # share one md_setup MD config. `md_setup` may be a PATH (recommended:
        # e.g. md_standard.yaml) or an inline mapping (advanced/internal
        # use). A path is loaded through the real loader, so a malformed
        # md_setup fails exactly as `md run` would.
        if isinstance(base_raw, str):
            base_path = (base_dir / base_raw).resolve() if not Path(base_raw).is_absolute() \
                else Path(base_raw)
            base = _load_md_config_dict(base_path)
        elif isinstance(base_raw, dict):
            base = base_raw
        else:
            raise BatchConfigError(
                f"'{mode}.md_setup' is required and must be either a path to "
                "a full MD setup file (e.g. md_standard.yaml) or an inline "
                "mapping (same shape as templates/md_standard.yaml)."
            )
        configs = None
        if mode == "multiple_ligands":
            ligands = mode_block.get("ligands")
            _require_enabled_entry("multiple_ligands", "ligands", ligands)
            # F-A1: refuse an unplaceable ligand field at config-read time, so
            # `validate-config` and `md batch` both stop before anything runs.
            for _entry in _filter_enabled(ligands):
                if isinstance(_entry, dict):
                    _ligand_override(base, _entry, base_dir=base_dir)
            sweep = items = None
        elif mode == "parameter_sweep":
            sweep = mode_block.get("runs")
            _require_enabled_entry("parameter_sweep", "runs", sweep)
            ligands = items = None
        else:  # custom_per_run_settings
            items = mode_block.get("runs")
            _require_enabled_entry("custom_per_run_settings", "runs", items)
            ligands = sweep = None

    on_failure = document.get("on_failure", "stop")
    if on_failure not in VALID_ON_FAILURE:
        raise BatchConfigError(
            f"'on_failure' must be one of {VALID_ON_FAILURE}, got {on_failure!r}"
        )

    resume = bool(document.get("resume", False))
    workspace_root = document.get("workspace_root")
    combined_results_block = document.get("combined_results", {})
    if not isinstance(combined_results_block, dict):
        raise BatchConfigError("'combined_results' must be a mapping with 'enabled: true/false'.")
    combined_results = bool(combined_results_block.get("enabled", True))
    combined_results_formats = _parse_figure_formats(combined_results_block.get("figure"))

    return BatchSpec(
        mode=mode,
        base=base,
        ligands=ligands,
        sweep=sweep,
        items=items,
        configs=configs,
        on_failure=on_failure,
        resume=resume,
        workspace_root=workspace_root,
        combined_results=combined_results,
        combined_results_formats=combined_results_formats,
        source_path=path,
    )


_VALID_FIGURE_FORMATS = ("tiff", "svg", "png")
_DEFAULT_FIGURE_FORMATS = ("tiff", "svg")


def _parse_figure_formats(raw: Any) -> tuple:
    """
    'combined_results.figure' -- which raster/vector format(s) the
    comparison figures are written in. Accepts a single format
    (`figure: tiff`) or a list (`figure: [tiff, svg]`); absent -> the
    default (tiff + svg, matching the shipped template).
    """
    if raw is None:
        return _DEFAULT_FIGURE_FORMATS
    if isinstance(raw, str):
        raw = [raw]
    if not isinstance(raw, list) or not raw:
        raise BatchConfigError(
            "'combined_results.figure' must be a format name or a list of "
            f"format names, from {_VALID_FIGURE_FORMATS}."
        )
    formats = []
    for value in raw:
        fmt = str(value).strip().lower()
        if fmt not in _VALID_FIGURE_FORMATS:
            raise BatchConfigError(
                f"'combined_results.figure' has an unsupported format {value!r}; "
                f"choose from {_VALID_FIGURE_FORMATS}."
            )
        formats.append(fmt)
    return tuple(formats)
