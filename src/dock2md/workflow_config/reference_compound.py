"""dock2md.workflow_config.reference_compound -- extracted from workflow_config.py (mechanical split, no logic change)."""

from __future__ import annotations

from ..fingerprint import BLANK_CHAIN_PLACEHOLDER, FeaturePolicy
from ..fingerprint_dataset import build_fingerprints, read_interaction_rows, read_summary_rows
from ..interaction_dataset import InteractionDatasetWriter
from pathlib import Path
from typing import Any, Optional

from .primitives import _reject_unknown, _require_int, _require_mapping, _require_string
from .schema import _FINGERPRINT_REFERENCE_KEYS, _REFERENCE_POSE_SUFFIXES
from .types import ReferenceCompoundSpec, WorkflowConfigError


def _load_reference_fingerprint(
    ref_spec: Any,
    *,
    section: str = "ranking.fingerprint_reference",
    receptor_residue_index: Optional[dict] = None,
):
    """
    Resolve the `ranking.reference_compound` (or deprecated
    `ranking.fingerprint_reference`) block into a reference that
    `interaction_similarity` compares every candidate against.

    Three mutually-exclusive forms:

    * `pose` -- a known binder's docked or co-crystal pose. Validated here
      but NOT analysed: turning it into a fingerprint needs the workflow's
      receptor, a complex build and a PLIP run, which happen at EXECUTION via
      `reference_resolution.resolve_reference_compound`. Returns a
      `ReferenceCompoundSpec`.
    * `interactions_csv` -- a stored Dock2MD interactions dataset. The
      fingerprint is built here at config load (reusing `build_fingerprints`),
      because the data already exists. Returns `InteractionFingerprint`.
    * `profile_csv` (DD-205) -- a hand-authored curated profile declaring the
      interactions a candidate is expected to FORM. Resolved here at config
      load too (two file reads, no receptor, no PLIP) via
      `interaction_profile.build_profile_fingerprint`, so it is usable even in
      entry points that have no receptor -- the whole point of a curated
      profile (see that module's docstring). Returns `InteractionFingerprint`.

    The two LEGACY forms keep their long-standing precedence: a block may
    name both `pose` and `interactions_csv`, and the stored dataset wins --
    so docs/examples/workflow_legacy_v1.yaml, which pins `pose: 1` beside
    `interactions_csv`, still loads (a backward-compat test pins it). The NEW
    curated `profile_csv` form is deliberately STANDALONE: it must not be
    mixed with `pose` or `interactions_csv`, because the reference would then
    be ambiguous (score the candidate against the curated intent, or against
    the measurement?). An empty block (only companion keys, no form) is a
    hard error. `section` (DD-074A) names the YAML section actually used in
    every error message; the schema and behavior are identical either way.
    """

    ref_spec = _require_mapping(section, ref_spec)
    _reject_unknown(section, ref_spec, _FINGERPRINT_REFERENCE_KEYS)

    # Reference-form resolution (DD-205 adds the third form). The two LEGACY
    # forms keep their precedence exactly as before DD-205: a block may name
    # both `pose` and `interactions_csv`, and the stored dataset wins (so the
    # committed example workflow_legacy_v1.yaml still loads). The NEW curated
    # `profile_csv` form is deliberately standalone -- mixing it with a
    # measured dataset or a pose would make the reference ambiguous, so it
    # must be the only form present.
    has_profile = "profile_csv" in ref_spec
    has_csv = "interactions_csv" in ref_spec
    has_pose = "pose" in ref_spec

    if has_profile and (has_csv or has_pose):
        raise WorkflowConfigError(
            f"{section}: 'profile_csv' must be the only reference form present "
            f"-- specify exactly one reference form. Found 'profile_csv' "
            f"alongside {', '.join(k for k in ('pose', 'interactions_csv') if k in ref_spec)}."
        )

    if has_profile:
        return _validate_reference_profile(
            ref_spec, section, receptor_residue_index=receptor_residue_index,
        )
    if has_csv:
        return _load_interactions_csv_reference(ref_spec, section)
    if has_pose:
        return _validate_reference_pose(ref_spec, section)

    raise WorkflowConfigError(
        f"{section} requires 'pose' (or 'interactions_csv', or -- for a "
        "curated interaction profile -- 'profile_csv'). A reference must name "
        "one of the three forms; a block with only companion keys (e.g. "
        "'ligand_reference') names nothing to score against."
    )


def _load_interactions_csv_reference(ref_spec: dict, section: str):
    """
    DD-179 §7c: build the reference fingerprint from a prior Dock2MD
    interactions dataset (interactions.csv + its summary sibling), reusing
    `build_fingerprints` (the guarded, validated construction path). Exactly
    one fingerprint must be selected -- an ambiguous reference is a hard error.
    """
    interactions_csv = ref_spec.get("interactions_csv")
    for unsupported in ("ligand_reference",):
        if unsupported in ref_spec:
            raise WorkflowConfigError(
                f"{section}.{unsupported} belongs with 'pose', not with "
                "'interactions_csv' (a stored dataset already carries its "
                "own chemistry)."
            )
    interactions_csv = Path(_require_string(f"{section}.interactions_csv", ref_spec.get("interactions_csv")))
    summary_csv = InteractionDatasetWriter.derive_summary_path(interactions_csv)
    if not interactions_csv.exists() or not summary_csv.exists():
        raise WorkflowConfigError(
            f"{section} dataset not found: need both "
            f"'{interactions_csv}' and '{summary_csv}'."
        )

    interaction_rows = read_interaction_rows(interactions_csv)
    summary_rows = read_summary_rows(summary_csv)
    fingerprints, _failed = build_fingerprints(
        interaction_rows, summary_rows, feature_policy=FeaturePolicy.default()
    )
    if not fingerprints:
        raise WorkflowConfigError(
            f"{section} '{interactions_csv}' produced no fingerprint."
        )

    want_id = ref_spec.get("identifier")
    want_pose = (
        _require_int(f"{section}.pose", ref_spec["pose"])
        if "pose" in ref_spec else None
    )
    if want_id is not None:
        candidates = [f for f in fingerprints if f.identifier == str(want_id)]
        if want_pose is not None:
            candidates = [f for f in candidates if f.pose == want_pose]
        if not candidates:
            raise WorkflowConfigError(
                f"{section} identifier '{want_id}'"
                + (f" pose {want_pose}" if want_pose is not None else "")
                + " not found in the reference dataset."
            )
        if len(candidates) > 1:
            raise WorkflowConfigError(
                f"{section} identifier '{want_id}' is ambiguous "
                f"({len(candidates)} poses) -- specify 'pose'."
            )
        chosen = candidates[0]
    else:
        if len(fingerprints) > 1:
            raise WorkflowConfigError(
                f"{section} '{interactions_csv}' contains "
                f"{len(fingerprints)} fingerprints -- specify 'identifier'"
                " (and 'pose' if needed)."
            )
        chosen = fingerprints[0]

    source = f"{interactions_csv}#{chosen.identifier}/pose{chosen.pose}"
    return chosen, source


def _validate_reference_profile(
    ref_spec: dict,
    section: str,
    *,
    receptor_residue_index: Optional[dict] = None,
):
    """
    DD-205 / DD-507: validate a curated interaction-profile CSV and build its
    reference fingerprint.

    Validation here (config load) rather than at execution: the file must
    exist, `build_profile_fingerprint` validates every row against the
    project's interaction vocabulary and refuses an empty profile, and when a
    receptor residue index is available (`receptor:` supplied), every declared
    residue is verified against the receptor (DD-507, closing the DD-353
    silent-zero gap for `profile_csv`). Blank-chain wildcard rows (`_`) are
    accepted when at least one chain in the receptor contains that residue.
    """
    from ..interaction_profile import build_profile_fingerprint
    from ..retention import parse_feature_key
    from .residues import _describe_receptor_position

    profile_csv = _require_existing_file(f"{section}.profile_csv", ref_spec["profile_csv"])

    for pose_only in ("ligand_reference", "pose_index", "compound_id"):
        if pose_only in ref_spec:
            raise WorkflowConfigError(
                f"{section}.{pose_only} belongs with 'pose'/'interactions_csv', "
                "not with 'profile_csv' (a curated profile names its "
                "interactions directly and needs no receptor, pose, or "
                "compound identity)."
            )

    identifier = ref_spec.get("identifier")
    if identifier is not None:
        identifier = _require_string(f"{section}.identifier", identifier)

    fingerprint = build_profile_fingerprint(profile_csv, identifier=identifier)

    if receptor_residue_index:
        for feature_key in sorted(fingerprint.features):
            ident = parse_feature_key(feature_key)
            chains_at_pos = receptor_residue_index.get((ident.resname.upper(), ident.resnum), ())
            if ident.chain == BLANK_CHAIN_PLACEHOLDER:
                if not chains_at_pos:
                    raise WorkflowConfigError(
                        f"{section}.profile_csv ({profile_csv.name}): residue "
                        f"'{ident.resname}{ident.resnum}' (any chain '{BLANK_CHAIN_PLACEHOLDER}') "
                        "does not match any residue in the receptor. "
                        "Check the residue name, number and insertion code."
                    )
            else:
                if ident.chain not in chains_at_pos and not any(
                    c.upper() == ident.chain.upper() for c in chains_at_pos
                ):
                    raise WorkflowConfigError(
                        f"{section}.profile_csv ({profile_csv.name}): residue "
                        f"'{ident.chain}:{ident.resname}{ident.resnum}' does not match the receptor: "
                        f"{_describe_receptor_position(receptor_residue_index, ident.chain, ident.resnum)}. "
                        "Check the residue name, number and insertion code."
                    )

    source = f"{profile_csv} (curated profile)"
    return fingerprint, source


def _require_existing_file(path_label: str, value: Any) -> Path:
    """A configured path that must already exist. Checked at config load so a
    typo costs a second rather than surfacing after the docking run."""

    path = Path(_require_string(path_label, value))
    if not path.exists():
        raise WorkflowConfigError(f"{path_label}: file not found -- '{path}'.")
    if path.is_dir():
        raise WorkflowConfigError(f"{path_label}: expected a file, got a directory -- '{path}'.")
    return path


def _validate_reference_pose(ref_spec: dict, section: str):
    """
    DD-179 §11: validate the advertised `pose:` reference and return a
    `ReferenceCompoundSpec` for execution to resolve.

    Validation only, deliberately: that the file exists, that its suffix is
    one Dock2MD reads, and that a companion chemistry file -- when given --
    exists too. Whether the pose's own chemistry is SUFFICIENT is not decided
    here. `generic_parser` already owns that question (a bond table AND at
    least one explicit hydrogen, DD-082/083), it can only be answered by
    reading the molecule, and answering it in a second place would create
    two notions of the same thing.
    """

    pose_path = _require_existing_file(f"{section}.pose", ref_spec["pose"])
    suffix = pose_path.suffix.lower()
    if suffix not in _REFERENCE_POSE_SUFFIXES:
        shown = suffix if suffix else "no suffix"
        raise WorkflowConfigError(
            f"{section}.pose has an unsupported format ({pose_path.name}, "
            f"{shown}). Supported: {', '.join(sorted(_REFERENCE_POSE_SUFFIXES))}."
        )

    ligand_reference_path = None
    if "ligand_reference" in ref_spec:
        ligand_reference_path = _require_existing_file(
            f"{section}.ligand_reference", ref_spec["ligand_reference"],
        )

    for csv_only in ("identifier", "pose_index"):
        if csv_only in ref_spec:
            raise WorkflowConfigError(
                f"{section}.{csv_only} only applies to the stored-dataset form "
                "('interactions_csv'). A pose file names one pose; a "
                "multi-pose docking file contributes its first."
            )

    # DD-190: optional, pose-form-only. Names the compound_id this pose
    # corresponds to in the ranked population, so `is_reference_compound`
    # can be marked correctly even though the pose file's own name has no
    # relationship to that compound's identifier.
    ranked_compound_id = None
    if "compound_id" in ref_spec:
        ranked_compound_id = _require_string(f"{section}.compound_id", ref_spec["compound_id"])

    spec = ReferenceCompoundSpec(
        pose_path=pose_path,
        ligand_reference_path=ligand_reference_path,
        ranked_compound_id=ranked_compound_id,
        section=section,
    )
    return spec, spec.describe()
