"""
test_checkpoint_policy.py

DD-133: the checkpoint/resume policy owner in `validation.py`.

Two things are proven here. First, the CLASSIFICATION and RESOLUTION
matrix directly -- what state an output location is in, and what each
of the three modes does about it -- because a policy that is decided in
one place can be tested in one place, which was the whole point of
moving it. Second, that no other layer re-implements the decision: the
same source-level guard discipline DD-132 established, justified for
the same reason, that two copies of a rule pass every behavioural test
until the day they drift.

The seven regression scenarios DD-133 required map onto these tests as:
first run (`auto`)                -> ..._auto_starts_fresh_when_absent
interrupted run (`auto`)          -> ..._auto_resumes_a_resumable_checkpoint
missing checkpoint (`always`)     -> ..._always_refuses_when_absent
incompatible checkpoint           -> ..._provenance_mismatch_* (and RunProvenance's
                                     own tests in test_resume.py)
partial checkpoint                -> ..._one_output_without_the_other_is_unusable
                                     and ..._truncated_rows_are_not_a_classification
`never`                           -> ..._never_ignores_*
overwrite interaction             -> ..._overwrite_* (all three modes)
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.validation import (
    CHECKPOINT_ABSENT,
    CHECKPOINT_COMPLETE,
    CHECKPOINT_RESUMABLE,
    CHECKPOINT_UNUSABLE,
    RESUME_MODES,
    classify_checkpoint,
    require_resume_mode,
    resolve_resume_decision,
)


# ==========================================================
# Helpers
# ==========================================================


def _paths(tmp_path: Path) -> dict:
    return {
        "primary": tmp_path / "out.csv",
        "companion": tmp_path / "out.summary.csv",
        "provenance": tmp_path / "out.run_provenance.json",
    }


def _write_resumable(tmp_path: Path) -> dict:
    """The state an interrupted run leaves behind: both outputs + provenance, no manifest."""

    paths = _paths(tmp_path)
    for key in ("primary", "companion", "provenance"):
        paths[key].write_text("x\n")
    return paths


# ==========================================================
# require_resume_mode
# ==========================================================


@pytest.mark.parametrize("mode", RESUME_MODES)
def test_every_declared_mode_is_accepted(mode):
    assert require_resume_mode("resume", mode) == mode


def test_modes_are_normalized():
    assert require_resume_mode("resume", "  ALWAYS ") == "always"


def test_booleans_are_refused_with_their_replacement_named():
    """
    DD-133: `true` used to mean what `auto` now means, but a user writing
    it today most likely means `always`. Guessing between the two would
    silently reinterpret their config, so it fails and says what to write.
    """
    for value in (True, False):
        with pytest.raises(ValueError) as excinfo:
            require_resume_mode("'execution.resume'", value)
        message = str(excinfo.value)
        assert "no longer a true/false switch" in message
        for mode in RESUME_MODES:
            assert mode in message


def test_unknown_mode_is_refused():
    with pytest.raises(ValueError, match=r"must be one of"):
        require_resume_mode("resume", "sometimes")


def test_label_is_the_callers_vocabulary_not_the_owners():
    """DD-132's rule: the constraint is shared, the naming is not."""

    with pytest.raises(ValueError, match=r"'execution\.resume'"):
        require_resume_mode("'execution.resume'", "nope")
    with pytest.raises(ValueError, match=r"--resume"):
        require_resume_mode("--resume", "nope")


# ==========================================================
# classify_checkpoint -- the four states
# ==========================================================


def test_nothing_written_is_absent(tmp_path):
    state, detail = classify_checkpoint(**_paths(tmp_path))
    assert state == CHECKPOINT_ABSENT
    assert detail == ""


def test_interrupted_run_is_resumable(tmp_path):
    state, detail = classify_checkpoint(**_write_resumable(tmp_path))
    assert state == CHECKPOINT_RESUMABLE
    assert detail == ""


def test_finished_run_is_complete_not_resumable(tmp_path):
    """
    A run that FINISHED is not a checkpoint -- resuming one would append
    to outputs that are already final. Telling this apart from
    `resumable` is what makes an `auto` default safe.
    """
    state, detail = classify_checkpoint(**_write_resumable(tmp_path), completed=True)
    assert state == CHECKPOINT_COMPLETE
    assert "finished successfully" in detail


def test_completion_is_consulted_before_anything_else(tmp_path):
    """
    A completed run whose outputs are otherwise unusable is still a
    completed run. The ordering matters: reporting `unusable` there would
    send the user hunting for corruption that is not present.
    """
    paths = _paths(tmp_path)
    paths["primary"].write_text("x\n")  # companion + provenance missing

    state, _ = classify_checkpoint(**paths, completed=True)
    assert state == CHECKPOINT_COMPLETE


def test_completion_is_a_fact_not_a_filesystem_lookup(tmp_path):
    """
    DD-135. This test previously asserted the opposite, under the name
    `test_no_completion_marker_path_means_no_completion_check`: that the
    plain `dock2md run` CLI path "writes no manifest at all, so it has no
    completion marker to consult". That was a true description of the
    code and a false description of what should happen -- it is exactly
    how a FINISHED flags-only run came to be classified `resumable`, and
    then silently resumed under `auto`.

    The classifier no longer performs any filesystem lookup for
    completion. It receives a fact. Which artifact establishes that fact,
    and whether the invocation wrote a manifest, are the caller's
    concerns (`run_engine._prior_run_completed`), not this leaf module's.
    """
    resumable = _write_resumable(tmp_path)
    assert classify_checkpoint(**resumable, completed=False)[0] == CHECKPOINT_RESUMABLE
    assert classify_checkpoint(**resumable, completed=True)[0] == CHECKPOINT_COMPLETE


@pytest.mark.parametrize("present", ["primary", "companion"])
def test_one_output_without_the_other_is_unusable(tmp_path, present):
    """
    The partial-checkpoint scenario: the two outputs are written
    together, so one without the other means this location was partly
    written or partly deleted. Deliberately NOT `absent` -- "nothing is
    here" and "something I cannot use is here" are different, and only
    the first may silently proceed.
    """
    paths = _paths(tmp_path)
    paths[present].write_text("x\n")
    paths["provenance"].write_text("{}")

    state, detail = classify_checkpoint(**paths)
    assert state == CHECKPOINT_UNUSABLE
    assert "counterpart" in detail


def test_outputs_without_provenance_are_unusable(tmp_path):
    paths = _paths(tmp_path)
    paths["primary"].write_text("x\n")
    paths["companion"].write_text("x\n")

    state, detail = classify_checkpoint(**paths)
    assert state == CHECKPOINT_UNUSABLE
    assert "nothing to verify" in detail


def test_truncated_rows_are_not_a_classification_concern(tmp_path):
    """
    A half-written trailing row is the expected symptom of a crash
    mid-write -- exactly what resume exists for -- and is tolerated one
    row deep by the readers themselves (DD-058E decision 4). This
    function answers "which files are here", never "are their contents
    intact", so a truncated file stays `resumable`.
    """
    paths = _write_resumable(tmp_path)
    paths["primary"].write_text("identifier,pose\nA,1\nB,")  # truncated final row

    state, _ = classify_checkpoint(**paths)
    assert state == CHECKPOINT_RESUMABLE


# ==========================================================
# resolve_resume_decision -- the mode x state matrix
# ==========================================================


def test_auto_starts_fresh_when_absent():
    """First-run scenario, and the reason `auto` can be the default."""

    assert resolve_resume_decision("auto", CHECKPOINT_ABSENT, overwrite=False) is False


def test_auto_resumes_a_resumable_checkpoint():
    """Interrupted-run scenario."""

    assert resolve_resume_decision("auto", CHECKPOINT_RESUMABLE, overwrite=False) is True


@pytest.mark.parametrize("state", [CHECKPOINT_COMPLETE, CHECKPOINT_UNUSABLE])
def test_auto_refuses_rather_than_silently_starting_over(state):
    """
    The safety property that lets `auto` be a default: it never silently
    starts fresh ON TOP OF output it cannot continue from. Only genuine
    absence proceeds quietly.
    """
    with pytest.raises(ValueError) as excinfo:
        resolve_resume_decision("auto", state, overwrite=False, detail="the reason")
    message = str(excinfo.value)
    assert "the reason" in message
    assert "never silently starts over" in message


def test_always_resumes_a_resumable_checkpoint():
    assert resolve_resume_decision("always", CHECKPOINT_RESUMABLE, overwrite=False) is True


def test_always_refuses_when_absent():
    """
    Missing-checkpoint scenario. This is the mode that did not exist
    before DD-133: the old boolean degraded to a fresh run here, so
    there was no way to say "I know there is something to resume".
    """
    with pytest.raises(ValueError, match=r"requires an existing checkpoint"):
        resolve_resume_decision("always", CHECKPOINT_ABSENT, overwrite=False)


@pytest.mark.parametrize("state", [CHECKPOINT_COMPLETE, CHECKPOINT_UNUSABLE])
def test_always_refuses_an_unusable_or_finished_checkpoint(state):
    with pytest.raises(ValueError) as excinfo:
        resolve_resume_decision("always", state, overwrite=False, detail="the reason")
    assert "the reason" in str(excinfo.value)


@pytest.mark.parametrize(
    "state",
    [CHECKPOINT_ABSENT, CHECKPOINT_RESUMABLE, CHECKPOINT_COMPLETE, CHECKPOINT_UNUSABLE],
)
@pytest.mark.parametrize("overwrite", [False, True])
def test_never_ignores_every_checkpoint_state(state, overwrite):
    """
    `never` is unconditional by design: it is the escape hatch, so it
    must not itself depend on what is on disk. Existing outputs are still
    protected -- by the ordinary output preflight, which is a different
    rule and stays where it is.
    """
    assert resolve_resume_decision("never", state, overwrite=overwrite) is False


# ---------- the overwrite interaction, which is where the old XOR died ----------


def test_overwrite_wins_under_the_auto_default():
    """
    DD-133: the single most important cell in the matrix. `auto` is the
    DEFAULT, so the user never asked for it; treating this as a conflict
    would have made every plain `--overwrite` invocation fail the moment
    the default changed. That is why the blanket XOR could not survive.
    """
    for state in (CHECKPOINT_ABSENT, CHECKPOINT_RESUMABLE, CHECKPOINT_COMPLETE, CHECKPOINT_UNUSABLE):
        assert resolve_resume_decision("auto", state, overwrite=True) is False


def test_always_plus_overwrite_is_the_one_real_contradiction():
    """
    Narrowed, not deleted: the user explicitly demanded a resume AND
    explicitly demanded the destruction of the thing to resume from.
    """
    with pytest.raises(ValueError, match=r"cannot both be requested"):
        resolve_resume_decision("always", CHECKPOINT_RESUMABLE, overwrite=True)


def test_always_plus_overwrite_conflicts_before_the_checkpoint_state_matters():
    """
    The contradiction is between the two REQUESTS, so it is reported the
    same way whatever is on disk -- never "there is no checkpoint" when
    the actual problem is that the user asked to destroy it.
    """
    with pytest.raises(ValueError, match=r"cannot both be requested"):
        resolve_resume_decision("always", CHECKPOINT_ABSENT, overwrite=True)


def test_unknown_mode_is_refused_by_the_resolver_too():
    """
    The resolver is reachable from library callers that never went
    through `require_resume_mode`, so it validates rather than assuming.
    """
    with pytest.raises(ValueError, match=r"Unknown resume mode"):
        resolve_resume_decision("maybe", CHECKPOINT_ABSENT, overwrite=False)


# ==========================================================
# One owner: source-level guards (DD-132 precedent)
# ==========================================================


_SRC = Path(__file__).resolve().parents[2] / "src" / "dock2md"


def test_no_layer_recomputes_the_resume_decision_from_file_existence():
    """
    The exact shape DD-133 removed from `RunEngine`:

        is_resuming = config.resume and interactions_csv.exists() and summary_csv.exists()

    A behavioural test cannot catch this coming back, because a
    reinstated copy agrees with the owner until the day the owner
    changes -- which is precisely how the split being removed here
    survived DD-058E through DD-132 unnoticed.
    """
    offenders = []
    for path in _SRC.glob("*.py"):
        if path.name == "validation.py":
            continue
        #
        # DD-133's scope boundary, recorded here rather than hidden: the
        # MD subsystem (DD-069/DD-076) has its own ledger-driven resume
        # with its own artifacts, and `md_run_orchestrator.py:468` is the
        # same shape this guard forbids. It was deliberately left alone
        # -- unifying the two vocabularies is a defensible future DD, but
        # doing it here would have doubled a migration already spanning
        # the docking path's parser, CLI, engine, writer and manifest.
        # This exclusion is the breadcrumb for whoever takes that on.
        #
        if path.name.startswith("md_"):
            continue
        for lineno, line in enumerate(path.read_text().splitlines(), start=1):
            stripped = line.strip()
            if stripped.startswith("#"):
                continue
            if "config.resume" in stripped and ".exists()" in stripped:
                offenders.append(f"{path.name}:{lineno}: {stripped}")
    assert not offenders, (
        "The resume decision must be made only by "
        "validation.resolve_resume_decision:\n" + "\n".join(offenders)
    )


def test_resume_and_overwrite_are_reconciled_in_exactly_one_place():
    """
    The old `RunConfig` XOR is gone and must not return: with `auto` as
    the default it would fail every plain `--overwrite` run, and it
    cannot be restated correctly anywhere that does not also know the
    mode AND the checkpoint state.
    """
    sites = []
    for path in _SRC.glob("*.py"):
        if path.name == "validation.py":  # the owner, where the rule belongs
            continue
        for lineno, line in enumerate(path.read_text().splitlines(), start=1):
            stripped = line.strip()
            if stripped.startswith("#"):
                continue
            if "resume" in stripped and "overwrite" in stripped and (
                " and " in stripped or " or " in stripped
            ):
                sites.append(f"{path.name}:{lineno}: {stripped}")
    assert not sites, (
        "resume/overwrite may only be reconciled by "
        "validation.resolve_resume_decision:\n" + "\n".join(sites)
    )


def test_the_mode_vocabulary_is_declared_once():
    """
    `RESUME_MODES` is the single declaration; a hard-coded literal list
    elsewhere is how a fourth mode would come to be enforced in one layer
    and not another -- the box-mode failure DD-132 documented.
    """
    offenders = []
    for path in _SRC.glob("*.py"):
        if path.name == "validation.py":
            continue
        for lineno, line in enumerate(path.read_text().splitlines(), start=1):
            stripped = line.strip()
            if stripped.startswith("#"):
                continue
            if '"always"' in stripped and '"never"' in stripped:
                offenders.append(f"{path.name}:{lineno}: {stripped}")
    assert not offenders, (
        "Resume modes are declared once, in validation.RESUME_MODES:\n"
        + "\n".join(offenders)
    )
