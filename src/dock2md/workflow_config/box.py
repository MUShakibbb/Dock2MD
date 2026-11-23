"""dock2md.workflow_config.box -- extracted from workflow_config.py (mechanical split, no logic change)."""

from __future__ import annotations

from ..ligand_selector import LigandSelectorSyntaxError, parse_qualified_ligand_selector
from ..validation import require_positive_int, require_resume_mode, validate_exclusive_box_modes
from pathlib import Path

from .primitives import (
    _reject_unknown,
    _require_bool,
    _require_mapping,
    _require_number,
    _require_number_list,
    _require_path_value,
)
from .schema import _BOX_AUTOBOX_LIGAND_MAPPING_KEYS, _BOX_AUTOBOX_RECEPTOR_MAPPING_KEYS, _BOX_AUTOBOX_RESIDUES_MAPPING_KEYS, _BOX_CENTER_MAPPING_KEYS, _BOX_KEYS
from .types import WorkflowConfigError



def check_receptor_ligand_selector(name: str, token: str) -> str:
    """
    DD-295: refuse a malformed `autobox_receptor_ligand` when the
    configuration is READ. Only the colon-delimited forms have a grammar
    to check; a bare residue name (`SB2`) is matched against the receptor
    at run time. Without this, `validate-config` certified a value such as
    `A:SB2` and the run then failed on "residue number 'SB2' is not an
    integer" -- the config check passed a configuration guaranteed to
    crash.

    DD-410: an empty or blank selector is refused here too. The grammar
    check below only reads colon-delimited tokens, so `""` passed it and
    failed at run time, under the YAML key's name even for a CLI flag. The
    YAML key already refuses it at load; the CLI flag now does as well, and
    the flags-only path of `dock`/`run` calls this same check (it used to
    reach the engine unchecked).
    """

    if not token.strip():
        raise WorkflowConfigError(f"'{name}' must be a non-empty string.")
    if ":" in token:
        try:
            parse_qualified_ligand_selector(token)
        except LigandSelectorSyntaxError as exc:
            raise WorkflowConfigError(f"'{name}': {exc}") from None
    return token

def refuse_lone_receptor_ligand(selector, autobox_receptor_given: bool) -> None:
    """
    DD-408 (colab FINDINGS F-32): `--autobox-receptor-ligand` only chooses
    which ligand `--autobox-receptor` boxes around, so it is meaningless
    without it. Under `--config` the selector used to be read only inside
    the `--autobox-receptor` branch, so a lone one was dropped and the run
    docked into the receptor-centroid box with exit 0 -- a wrong search box
    nothing reported. Refused here, once, for the `--config` loader and for
    the flags-only path of `dock`/`run` alike.

    It is refused even when the YAML enables `autobox_receptor`: a box is
    never merged across the YAML and the CLI by precedence, so the selector
    belongs in the YAML's `docking.box.autobox_receptor.ligand`.
    """

    if selector is not None and not autobox_receptor_given:
        raise WorkflowConfigError(
            "--autobox-receptor-ligand only chooses which ligand --autobox-receptor "
            "boxes around: add --autobox-receptor, or drop the flag. With --config and "
            "a YAML box, name the ligand in docking.box.autobox_receptor.ligand instead "
            "(a box is never merged across the YAML and the CLI)."
        )


def _reshape_box_section(box: dict) -> dict:
    """
    DD-165: normalize the box mapping's new, per-mode-visible shape
    (each mode its own `{enabled, ...}` mapping) into the original flat
    shape (a list/str/bool per mode) `_resolve_box`'s exclusivity/
    validation logic already implements and already has full test
    coverage for. Every value type check happens exactly once, still in
    `_resolve_box` itself -- this function only restructures, it never
    validates a coordinate/path/residue value.

    A mode's value is either a mapping (new shape) or not (old flat
    shape, untouched) -- never ambiguous for a single key, so both
    shapes may appear in the same document for DIFFERENT modes.
    `enabled` absent defaults to true (same idiom as every other
    section: presence of the mapping means "configured", exactly like
    the flat shape's presence already did). `enabled: false` removes
    the key entirely -- "as if this mode were absent," never a
    half-configured mode reaching the exclusivity check below.
    """

    reshaped = dict(box)

    if isinstance(box.get("center"), dict):
        center = box["center"]
        _reject_unknown("docking.box.center", center, _BOX_CENTER_MAPPING_KEYS)
        center_enabled = (
            _require_bool("docking.box.center.enabled", center["enabled"])
            if "enabled" in center else True
        )
        del reshaped["center"]
        if center_enabled:
            if "coordinates" not in center:
                raise WorkflowConfigError(
                    "'docking.box.center' is enabled but has no 'coordinates'."
                )
            reshaped["center"] = center["coordinates"]
            if "size" in center:
                if "size" in box:
                    raise WorkflowConfigError(
                        "'docking.box.size' is defined both at the top level "
                        "and inside 'docking.box.center' -- define it in "
                        "exactly one place."
                    )
                reshaped["size"] = center["size"]

    if isinstance(box.get("autobox_ligand"), dict):
        autobox_ligand = box["autobox_ligand"]
        _reject_unknown(
            "docking.box.autobox_ligand", autobox_ligand, _BOX_AUTOBOX_LIGAND_MAPPING_KEYS,
        )
        autobox_ligand_enabled = (
            _require_bool("docking.box.autobox_ligand.enabled", autobox_ligand["enabled"])
            if "enabled" in autobox_ligand else True
        )
        del reshaped["autobox_ligand"]
        if autobox_ligand_enabled:
            if "file" not in autobox_ligand:
                raise WorkflowConfigError(
                    "'docking.box.autobox_ligand' is enabled but has no 'file'."
                )
            reshaped["autobox_ligand"] = autobox_ligand["file"]

    if isinstance(box.get("autobox_receptor"), dict):
        autobox_receptor = box["autobox_receptor"]
        _reject_unknown(
            "docking.box.autobox_receptor", autobox_receptor, _BOX_AUTOBOX_RECEPTOR_MAPPING_KEYS,
        )
        autobox_receptor_enabled = (
            _require_bool("docking.box.autobox_receptor.enabled", autobox_receptor["enabled"])
            if "enabled" in autobox_receptor else True
        )
        del reshaped["autobox_receptor"]
        if autobox_receptor_enabled:
            reshaped["autobox_receptor"] = True
            if "ligand" in autobox_receptor:
                if "autobox_receptor_ligand" in box:
                    raise WorkflowConfigError(
                        "'docking.box.autobox_receptor_ligand' is defined both "
                        "at the top level and inside "
                        "'docking.box.autobox_receptor' -- define it in "
                        "exactly one place."
                    )
                reshaped["autobox_receptor_ligand"] = autobox_receptor["ligand"]

    if isinstance(box.get("autobox_residues"), dict):
        autobox_residues = box["autobox_residues"]
        _reject_unknown(
            "docking.box.autobox_residues", autobox_residues, _BOX_AUTOBOX_RESIDUES_MAPPING_KEYS,
        )
        autobox_residues_enabled = (
            _require_bool("docking.box.autobox_residues.enabled", autobox_residues["enabled"])
            if "enabled" in autobox_residues else True
        )
        del reshaped["autobox_residues"]
        if autobox_residues_enabled:
            if "residues" not in autobox_residues:
                raise WorkflowConfigError(
                    "'docking.box.autobox_residues' is enabled but has no 'residues'."
                )
            reshaped["autobox_residues"] = autobox_residues["residues"]

    return reshaped


def clean_autobox_residues(label: str, raw_residues) -> tuple[str, ...]:
    """
    DD-128: validate autobox residue selectors as SHAPE only (a non-empty
    list of non-empty strings), for the YAML key and the
    `--autobox-residues` flag alike. The tokens themselves are resolved
    against the real receptor by DD-128A (`resolve_autobox_residues`), so
    there is exactly one residue-selector grammar.
    """
    if isinstance(raw_residues, str) or not isinstance(raw_residues, (list, tuple)):
        raise WorkflowConfigError(
            f"'{label}' must be a LIST of chain-qualified residues (e.g. "
            "['A:41', 'A:145']), not a single string."
        )
    if not raw_residues:
        raise WorkflowConfigError(
            f"'{label}' is empty -- name at least one chain-qualified "
            "binding-site residue (e.g. 'A:41')."
        )
    cleaned = []
    for entry in raw_residues:
        if not isinstance(entry, str) or not entry.strip():
            raise WorkflowConfigError(
                f"Every '{label}' entry must be a non-empty string, got {entry!r}."
            )
        cleaned.append(entry.strip())
    return tuple(cleaned)


def _resolve_box(docking: dict, cli_overrides: dict) -> dict:
    """
    Resolve the box definition, enforcing the hard-conflict rule: more
    than one of 'center'/'autobox_ligand'/'autobox_receptor' (DD-054D)
    is a conflict; a YAML box AND a CLI-provided box is a conflict
    (never precedence). Returns kwargs for RunConfig (box_center/
    box_size/autobox_ligand/autobox_receptor/autobox_receptor_ligand/
    box_padding).

    DD-051 §2: `box_size`/`box_padding` are companion TUNING parameters,
    not competing box "definitions" (only `center`/`autobox_ligand`/
    `autobox_receptor` participate in the hard-conflict rule above) --
    an explicit CLI `--box-size`/`--box-padding` therefore overrides
    whichever value was otherwise resolved (from CLI center/autobox,
    YAML center/autobox), regardless
    of which source chose the center/autobox side. This was previously
    only applied when the CLI ALSO supplied `--box-center`/
    `--autobox-ligand`; a YAML-sourced box's size/padding could not be
    overridden at all, which is corrected here.
    """

    # Presence-checked ("box" in docking), not `docking.get("box")` --
    # `box: null` must fail the mapping type check immediately, never
    # be silently treated the same as `box:` being absent (DD-052B-2).
    box = None
    has_disabled_autobox = False
    yaml_has_box = "box" in docking
    if yaml_has_box:
        raw_box = _require_mapping("docking.box", docking["box"])
        _reject_unknown("docking.box", raw_box, _BOX_KEYS)
        has_disabled_autobox = any(
            isinstance(raw_box.get(k), dict) and raw_box[k].get("enabled") is False
            for k in ("autobox_ligand", "autobox_receptor", "autobox_residues")
        )
        box = _reshape_box_section(raw_box)

    cli_center = cli_overrides.get("box_center")
    cli_autobox = cli_overrides.get("autobox_ligand")
    cli_autobox_receptor = bool(cli_overrides.get("autobox_receptor"))
    # DD-408: a selector with nothing to select for is an error, not a no-op.
    refuse_lone_receptor_ligand(cli_overrides.get("autobox_receptor_ligand"), cli_autobox_receptor)
    # F-5 (colab FINDINGS): --autobox-residues is the fourth CLI box
    # source. It was parsed into cli_overrides but never read here, so
    # the flag was silently dropped and the run fell back to the
    # default box with exit 0.
    cli_autobox_residues = cli_overrides.get("autobox_residues")
    cli_has_box = (
        cli_center is not None or cli_autobox is not None
        or cli_autobox_receptor or cli_autobox_residues is not None
    )

    if yaml_has_box and cli_has_box:
        raise WorkflowConfigError(
            "Conflicting box definitions: a box is defined in the YAML AND "
            "on the CLI. A physical search box is never merged by "
            "precedence -- specify it in exactly one place."
        )

    result: dict = {}
    if cli_has_box:
        # CLI-sourced values are already float-typed by argparse
        # (--box-center/--autobox-ligand); no re-validation needed here.
        #
        # DD-132: a THIRD implementation of box exclusivity lived here --
        # found by part 2's source-level guard, not by the message-based
        # audit, because it phrased the same rule differently. It now
        # delegates like the other two.
        #
        try:
            validate_exclusive_box_modes(
                {
                    "center": cli_center is not None,
                    "autobox_ligand": cli_autobox is not None,
                    "autobox_receptor": bool(cli_autobox_receptor),
                    "autobox_residues": cli_autobox_residues is not None,
                },
                aliases={
                    "center": "--box-center",
                    "autobox_ligand": "--autobox-ligand",
                    "autobox_receptor": "--autobox-receptor",
                    "autobox_residues": "--autobox-residues",
                },
            )
        except ValueError as exc:
            raise WorkflowConfigError(f"On the CLI: {exc}") from exc
        if cli_center is not None:
            result["box_center"] = tuple(cli_center)
        if cli_autobox is not None:
            result["autobox_ligand"] = Path(cli_autobox)
        if cli_autobox_residues is not None:
            # Shape only; tokens are resolved against the receptor by the
            # loader's DD-128A step, same as the YAML key.
            result["autobox_residues"] = clean_autobox_residues(
                "--autobox-residues", cli_autobox_residues,
            )
        if cli_autobox_receptor:
            result["autobox_receptor"] = True
            if cli_overrides.get("autobox_receptor_ligand") is not None:
                result["autobox_receptor_ligand"] = check_receptor_ligand_selector(
                    "--autobox-receptor-ligand", str(cli_overrides["autobox_receptor_ligand"]),
                )
    elif yaml_has_box:
        has_center = "center" in box
        has_autobox = "autobox_ligand" in box
        if "autobox_receptor" in box:
            autobox_receptor_flag = _require_bool(
                "docking.box.autobox_receptor", box["autobox_receptor"],
            )
            has_autobox_receptor = autobox_receptor_flag
        else:
            autobox_receptor_flag = False
            has_autobox_receptor = False
        # DD-128: 'autobox_residues' joins the mutually exclusive set.
        has_autobox_residues = "autobox_residues" in box
        #
        # DD-132: the mode set and the "at most one" rule are owned by
        # validation.validate_exclusive_box_modes, shared with RunConfig.
        # Only the error TYPE is translated here.
        #
        try:
            validate_exclusive_box_modes({
                "center": has_center,
                "autobox_ligand": has_autobox,
                "autobox_receptor": has_autobox_receptor,
                "autobox_residues": has_autobox_residues,
            })
        except ValueError as exc:
            raise WorkflowConfigError(f"docking.box: {exc}") from exc
        # DD-411: a selector with nothing to select for. The nested
        # `autobox_receptor: {enabled: false, ligand: ...}` form never gets
        # here (the reshape drops it whole), so only a flat key is refused.
        if "autobox_receptor_ligand" in box and box.get("autobox_receptor") in (None, False):
            raise WorkflowConfigError(
                "'docking.box.autobox_receptor_ligand' only chooses which ligand "
                "'docking.box.autobox_receptor' boxes around: enable "
                "'docking.box.autobox_receptor', or remove the key."
            )
        if has_center:
            result["box_center"] = _require_number_list("docking.box.center", box["center"], 3)
            if "size" in box:
                result["box_size"] = _require_number_list("docking.box.size", box["size"], 3)
            if "padding" in box:
                _require_number("docking.box.padding", box["padding"])
                if not has_disabled_autobox:
                    raise WorkflowConfigError(
                        "'docking.box.padding' applies only to autobox modes "
                        "(autobox_ligand, autobox_receptor, autobox_residues), not 'center'."
                    )
        elif has_autobox:
            if "size" in box:
                raise WorkflowConfigError(
                    "'docking.box.size' applies only with 'docking.box.center', "
                    "not 'autobox_ligand' (use 'docking.box.padding' instead)."
                )
            result["autobox_ligand"] = Path(_require_path_value("docking.box.autobox_ligand", box["autobox_ligand"]))
            if "padding" in box:
                result["box_padding"] = _require_number("docking.box.padding", box["padding"])
        elif has_autobox_residues:
            if "size" in box:
                raise WorkflowConfigError(
                    "'docking.box.size' applies only with 'docking.box.center', "
                    "not 'autobox_residues' (use 'docking.box.padding' instead)."
                )
            #
            # DD-128: named binding-site residues. Validated here only as
            # SHAPE (a non-empty list of non-empty strings); the tokens
            # themselves are parsed and resolved against the real receptor
            # by `reference_box.compute_residue_autobox`, so there is
            # exactly one residue-selector grammar rather than a second
            # copy that could drift from it.
            #
            result["autobox_residues"] = clean_autobox_residues(
                "docking.box.autobox_residues", box["autobox_residues"],
            )
            if "padding" in box:
                result["box_padding"] = _require_number("docking.box.padding", box["padding"])
        elif "autobox_receptor" in box:
            if autobox_receptor_flag:
                if "size" in box:
                    raise WorkflowConfigError(
                        "'docking.box.size' applies only with 'docking.box.center', "
                        "not 'autobox_receptor' (use 'docking.box.padding' instead)."
                    )
                result["autobox_receptor"] = True
                if "autobox_receptor_ligand" in box:
                    raw_id = box["autobox_receptor_ligand"]
                    if not isinstance(raw_id, str) or not raw_id.strip():
                        raise WorkflowConfigError(
                            "'docking.box.autobox_receptor_ligand' must be a "
                            "non-empty string."
                        )
                    result["autobox_receptor_ligand"] = check_receptor_ligand_selector(
                        "docking.box.autobox_receptor_ligand", raw_id,
                    )
                if "padding" in box:
                    result["box_padding"] = _require_number("docking.box.padding", box["padding"])
            # else: autobox_receptor: false behaves exactly as if absent
            # (DD-052C's existing "enabled: false == absent" convention).
    # else: neither CLI nor YAML supplies a box. Nothing is added here;
    # RunConfig refuses a run with no box mode (DD-464), so there is no
    # receptor-centroid default any more.

    # DD-051 §2: CLI box_size/box_padding always win, independent of
    # which source (above) resolved center/autobox. Already float-typed
    # by argparse -- no re-validation needed here.
    if cli_overrides.get("box_size") is not None:
        result["box_size"] = tuple(cli_overrides["box_size"])
    if cli_overrides.get("box_padding") is not None:
        result["box_padding"] = float(cli_overrides["box_padding"])

    return result
