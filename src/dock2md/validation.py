"""
validation.py

DD-132: the single semantic owner for constraint rules that are checked
at more than one layer. Extended by DD-133, whose checkpoint/resume
policy is the same invariant applied to something that is not a scalar:
the rule there validates a directory STATE, not a value, so it gets its
own vocabulary rather than another `require_*` helper.

Why this module exists
----------------------
Dock2MD validates the same value in two places by design: the YAML
parser rejects bad input with a user-facing message and a dotted config
path, and the runtime dataclasses reject it again so that a config built
in Python (tests, library use, the non-`--config` CLI path) cannot skip
the check. That layering is correct and is not what this module removes.

What it removes is each layer writing the RULE ITSELF. Before DD-132,
`workers > 0` was implemented independently in `utils.py` and
`workflow_config.py` with two different messages, and `top_n > 0` in
`utils.py` and `score_selection.py`. Nothing kept them in step. The
same shape produced audit finding I4 (box-mode exclusivity implemented
twice) when DD-128 added a fourth box mode and had to edit both sites.

The invariant
-------------
**Every validation rule has exactly one semantic owner. Other layers may
delegate to it, but may not independently reimplement it.**

Stronger than "do not duplicate validation": it permits

    parser    -> require_positive_int(...)
    dataclass -> require_positive_int(...)

and forbids

    parser:    if x <= 0: raise ...
    dataclass: if x <= 0: raise ...

which is how I4 appeared -- two harmless-looking lines that drifted.

Error type
----------
These raise `ValueError`, the natural type for a dataclass. The YAML
parser translates them into `WorkflowConfigError` at its own boundary,
which is where user-facing framing belongs -- the rule is shared, the
presentation is not. Callers therefore keep their own error vocabulary
without owning a second copy of the constraint.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from pathlib import Path
from typing import Optional


def require_positive_int(
    label: str, value, *, allow_none: bool = True,
) -> Optional[int]:
    """
    Validate that `value` is an integer >= 1, returning it unchanged.

    `label` is whatever the caller calls this value in ITS vocabulary --
    a dotted config path (`'execution.workers'`) from the parser, a flag
    (`'--top-n'`) from the CLI, a field name from a dataclass. The rule
    is shared; how the value is named to the user is not.

    `allow_none` is a real distinction, not a convenience. `top_n` was
    checked in two places with byte-identical messages but OPPOSITE
    treatment of `None`: `score_selection` required a value, while
    `RunConfig` treated it as "not requested". Collapsing them onto one
    default would silently have changed one caller's behaviour -- so the
    axis is explicit and each caller states which it means.
    """

    if value is None:
        if allow_none:
            return None
        raise ValueError(f"{label} is required and must be a positive integer.")

    # bool is an int subclass; True would otherwise pass as 1.
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(
            f"{label} must be a positive integer, got {value!r}."
        )
    if value < 1:
        raise ValueError(
            f"{label} must be a positive integer, got {value!r}."
        )
    return value


def refuse_dock_poses_per_compound(poses_per_compound: int) -> None:
    """
    F-6: `dock` is dock-only -- no pose is reconstructed or analyzed --
    so an explicit `--poses-per-compound` other than 1 would be silently
    meaningless there. Refused, like DD-134's refusal of poses > 1 with
    `interactions.enabled: false`. Scoped to the flag the user typed on
    `dock`; the YAML key is not checked here.
    """
    if poses_per_compound != 1:
        raise ValueError(
            f"--poses-per-compound {poses_per_compound} has no effect on "
            "`dock`: dock-only runs reconstruct and analyze no pose at all. "
            "Use `dock2md run` to analyze several poses per compound, or "
            "drop the flag."
        )


def require_non_empty_str(label: str, value, *, allow_none: bool = False) -> Optional[str]:
    """
    Validate that `value` is a string with non-whitespace content,
    returning it stripped.

    Added because the audit found this rule hand-written fourteen times
    across `workflow_config.py`, `md_workflow_config.py` and
    `solvation.py`. Those are not duplicated rules -- each guards a
    different field -- but they are the same rule written fourteen
    times, which is the habit DD-132 exists to break. Existing sites
    migrate opportunistically as they are touched; what matters is that
    the fifteenth caller has somewhere obvious to go.
    """

    if value is None:
        if allow_none:
            return None
        raise ValueError(f"{label} is required.")
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{label} must be a non-empty string, got {value!r}.")
    return value.strip()


# ======================================================================
# Box-definition modes (DD-132 part 2)
# ======================================================================
#
# The docking box may be defined in exactly one way, and the SET of ways
# is the thing that keeps growing: DD-048 added reference-ligand
# autobox, DD-054D the receptor's own ligand, DD-128 named binding-site
# residues, and `autobox_complex` is queued. Before this, the "at most
# one" rule was implemented twice -- once over resolved `RunConfig`
# fields and once over raw YAML keys -- so every new mode had to be
# added in two places. DD-128 duly edited both, which is how audit
# finding I4 came to exist.
#
# Defining the set here means adding a fifth mode is one edit to
# `BOX_MODE_NAMES`; both layers pick it up because both delegate.
#

BOX_MODE_NAMES = (
    "center",
    "autobox_ligand",
    "autobox_receptor",
    "autobox_residues",
)


def validate_exclusive_box_modes(active: dict, *, aliases: Optional[dict] = None) -> Optional[str]:
    """
    Enforce "at most one box definition", returning the chosen mode name
    or `None`.

    `active` maps a `BOX_MODE_NAMES` entry to whether that mode was
    given. Callers decide what "given" means in their own terms -- the
    parser asks whether a YAML key is present, `RunConfig` whether a
    resolved field is set -- because those are genuinely different
    questions. What they no longer decide independently is WHICH MODES
    EXIST or that only one may be used.

    `aliases` optionally renames modes in the error message, so each
    layer can speak its own vocabulary (`box_center` in `RunConfig`,
    `center` in the YAML) without owning a second copy of the rule.

    Unknown keys are rejected rather than ignored: a caller passing
    `autobox_complex` before it is added to `BOX_MODE_NAMES` should fail
    loudly, not have its new mode silently excluded from the check --
    which is exactly the failure this function exists to prevent.
    """

    unknown = sorted(set(active) - set(BOX_MODE_NAMES))
    if unknown:
        raise ValueError(
            f"Unknown box mode(s) {unknown} -- add them to "
            "validation.BOX_MODE_NAMES so every layer enforces them."
        )

    aliases = aliases or {}
    given = [name for name in BOX_MODE_NAMES if active.get(name)]
    if len(given) > 1:
        shown = [aliases.get(name, name) for name in given]
        raise ValueError(
            f"Conflicting box definitions: {', '.join(repr(s) for s in shown)} "
            "were given. They are mutually exclusive -- pass at most one."
        )
    return given[0] if given else None


# ======================================================================
# Checkpoint / resume policy (DD-133)
# ======================================================================
#
# The last known instance of the DD-132 pattern, and the one these
# scalar helpers cannot serve. Before DD-133, one question -- "is there
# a usable checkpoint here, and what should happen about it?" -- was
# answered in three places that did not know about each other:
# `RunConfig` enforced resume XOR overwrite, `InteractionDatasetWriter.
# _open_for_resume` enforced that the outputs exist, and `RunEngine`
# computed its own `is_resuming` from file existence and then
# separately demanded a run-provenance file.
#
# What is validated here is not a VALUE but a DIRECTORY STATE, so this
# owner has its own vocabulary rather than a `require_*` shape. It
# stays a leaf: it is given paths and told nothing about what they
# contain or what the pipeline calls them.
#

RESUME_MODES = ("auto", "always", "never")

# The four states a checkpoint directory can be in. Exhaustive by
# construction: `classify_checkpoint` returns one of exactly these.
CHECKPOINT_ABSENT = "absent"
CHECKPOINT_RESUMABLE = "resumable"
CHECKPOINT_COMPLETE = "complete"
CHECKPOINT_UNUSABLE = "unusable"


def require_resume_mode(label: str, value) -> str:
    """
    Validate a resume mode, returning it normalized.

    Booleans are rejected with a message naming their replacement rather
    than silently mapped: `resume: true` used to mean today's `auto`,
    but a user writing it in 2026 most likely means "definitely resume",
    which is `always`. Guessing between those two on their behalf is
    exactly the kind of silent reinterpretation this module exists to
    prevent, so the config fails and says what to write instead.
    """

    if isinstance(value, bool):
        raise ValueError(
            f"{label} is no longer a true/false switch (DD-133). Use one of "
            f"{list(RESUME_MODES)}: 'auto' resumes when a resumable checkpoint "
            "exists and starts fresh when nothing has been written yet "
            "(this is what 'true' used to do, and is now the default), "
            "'always' requires a resumable checkpoint and fails if there is "
            "none, 'never' ignores checkpoints entirely."
        )
    if not isinstance(value, str) or value.strip().lower() not in RESUME_MODES:
        raise ValueError(
            f"{label} must be one of {list(RESUME_MODES)}, got {value!r}."
        )
    return value.strip().lower()


def classify_checkpoint(
    *,
    primary: "Path",
    companion: "Path",
    provenance: "Path",
    completed: bool = False,
) -> tuple[str, str]:
    """
    Classify what is present at an output location, returning
    `(state, detail)` where `state` is one of the four `CHECKPOINT_*`
    constants and `detail` is a human-readable reason for the non-obvious
    states (empty otherwise).

    The four states, and why each is distinct:

    * `absent` -- neither output file exists. Nothing has been written
      here; a fresh run is unambiguously safe.
    * `resumable` -- both outputs exist, the provenance snapshot needed
      to verify configuration compatibility exists, and the run did not
      finish. This is an interrupted run.
    * `complete` -- the caller reports the prior run finished. A
      FINISHED run is not a checkpoint: resuming one would append to
      outputs that are already final. Distinguishing this from
      `resumable` is what makes an `auto` DEFAULT safe.
    * `unusable` -- everything else. Exactly one of the two outputs
      present (a run that died between creating them, or a partly
      deleted directory), or both present with no provenance to verify
      against. Deliberately NOT collapsed into `absent`: "nothing is
      here" and "something is here that I cannot use" are different
      situations, and only the first may silently proceed.

    `completed` is a FACT supplied by the caller, not a path this
    module inspects (DD-135). It previously took a `completion_marker`
    path and tested for its existence, which required this leaf module
    to know that completion was identified by a file at a
    caller-configurable location -- knowledge of output layout, not of
    policy. Worse, the path it was given was the run manifest's, so an
    optional publication artifact silently decided whether a finished
    run could be recognised: an invocation style that wrote no manifest
    could never reach this state at all. The caller now answers "did the
    prior run finish"; this function decides what that means.

    Note what is NOT classified: a truncated final CSV row or JSONL
    line makes a checkpoint neither `unusable` nor anything else here.
    This function answers "which files are here", never "are their
    contents intact". Intactness is judged where the files are read for
    append, and since DD-492 (superseding DD-058E decision 4) a truncated
    or unterminated last line is REFUSED there with a `WriterError`
    rather than discarded, because the next append would have glued a row
    onto it.
    """

    if completed:
        return CHECKPOINT_COMPLETE, (
            "the run that wrote these outputs finished successfully -- a "
            "completed run is not a checkpoint"
        )

    primary_exists = primary.exists()
    companion_exists = companion.exists()

    if not primary_exists and not companion_exists:
        return CHECKPOINT_ABSENT, ""

    if primary_exists != companion_exists:
        missing = companion if primary_exists else primary
        return CHECKPOINT_UNUSABLE, (
            f"'{missing}' is missing while its counterpart exists -- the two "
            "outputs are written together, so one without the other means "
            "this location was partly written or partly deleted"
        )

    if not provenance.exists():
        return CHECKPOINT_UNUSABLE, (
            f"'{provenance}' does not exist, so there is nothing to verify "
            "that this invocation's configuration matches the run that "
            "produced the existing outputs. It is written automatically by "
            "every fresh run; if it was deleted, the outputs can no longer "
            "be resumed against"
        )

    return CHECKPOINT_RESUMABLE, ""


def resolve_resume_decision(
    mode: str, state: str, *, overwrite: bool, detail: str = "",
) -> bool:
    """
    Decide whether to resume, given the requested mode and the observed
    checkpoint state. Returns `True` to resume and `False` to start
    fresh; raises `ValueError` when the two cannot be reconciled.

    This is the ONLY place the resume/overwrite relationship is decided,
    replacing the blanket `resume XOR overwrite` rule that made a default
    of `auto` impossible:

    * `never` + `overwrite` -- no conflict, overwrite.
    * `auto` + `overwrite` -- overwrite wins, checkpoint ignored. `auto`
      is the DEFAULT, so the user did not ask for it; treating this as a
      contradiction would break every plain `--overwrite` invocation the
      moment the default changed.
    * `always` + `overwrite` -- refused, and now a real contradiction
      rather than a blanket one: the user explicitly demanded a resume
      AND explicitly demanded the destruction of the thing to resume
      from.

    Callers translate the raised `ValueError` into their own error type
    (DD-132's rule: the constraint is shared, its presentation is not).
    No caller may re-decide the outcome.
    """

    if mode not in RESUME_MODES:
        raise ValueError(f"Unknown resume mode {mode!r}; expected one of {list(RESUME_MODES)}.")

    if mode == "never":
        return False

    if overwrite:
        if mode == "always":
            raise ValueError(
                "resume: 'always' and overwrite cannot both be requested -- "
                "'always' requires an existing checkpoint to continue from, "
                "and overwrite destroys exactly that. Use resume: 'never' "
                "with overwrite to start over, or drop overwrite to resume."
            )
        # auto: not selected, rather than in conflict.
        return False

    if state == CHECKPOINT_RESUMABLE:
        return True

    if mode == "always":
        if state == CHECKPOINT_ABSENT:
            raise ValueError(
                "resume: 'always' requires an existing checkpoint to continue "
                "from, but no prior output exists at this location. Use "
                "resume: 'auto' if a first run should simply start fresh."
            )
        raise ValueError(
            f"resume: 'always' cannot continue from this location -- {detail}. "
            "Start a fresh run instead (resume: 'never', plus overwrite if "
            "the existing outputs should be replaced)."
        )

    # auto
    if state == CHECKPOINT_ABSENT:
        return False

    raise ValueError(
        f"Refusing to run: {detail}. Resume is set to 'auto', which continues "
        "an interrupted run but never silently starts over on top of output "
        "it cannot continue from. Choose a different output location, or pass "
        "overwrite to replace what is there."
    )
