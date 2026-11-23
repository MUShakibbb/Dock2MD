"""
Unit tests for `SlurmScheduler` (DD-143 phase 5).

Every test runs with no cluster, no `sbatch`, and no network: a
scheduler is string in / string out by construction, which is the
property that made it worth separating from transport in the first
place. These tests are therefore also the evidence for that claim --
if a Slurm test needed a connection, the axes were not actually
separate.

The state-parsing table is the substance. Slurm reports roughly twenty
states and the mapping is where a scheduler integration is usually
wrong in a way that only shows up on a real cluster, at hour twenty.
"""

from __future__ import annotations

import pytest

from dock2md.dispatch.backend import JobState, RunCommand, Workspace
from dock2md.dispatch.profile import (
    Connection,
    Environment,
    ExecutionProfile,
    Monitor,
    Resources,
    load_execution_profile,
)
from dock2md.dispatch.scheduler import JOB_LOG_FILE, DirectScheduler, build_scheduler
from dock2md.dispatch.slurm import SlurmScheduler


def _command():
    return RunCommand(argv=("dock2md", "run", "--config", "workflow.yaml"))


def _full_resources():
    return Resources(
        cpus=16, memory="32G", gpus=1, walltime="24:00:00",
        partition="gpu", account="proj-1234",
    )


# ==========================================================
# The job script
# ==========================================================


def test_directives_sit_between_the_shebang_and_the_first_command():
    """
    Every batch scheduler stops scanning for directives at the first
    executable line. A directive one line too late is not an error --
    it is silently ignored, which is the worse of the two outcomes.
    """
    script = SlurmScheduler().render_script(_command(), _full_resources(), Environment())
    lines = script.splitlines()

    assert lines[0] == "#!/bin/bash"
    first_command = next(
        i for i, line in enumerate(lines)
        if line.strip() and not line.startswith("#")
    )
    directive_positions = [i for i, line in enumerate(lines) if line.startswith("#SBATCH")]
    assert directive_positions
    assert max(directive_positions) < first_command


def test_every_declared_resource_becomes_a_directive():
    script = SlurmScheduler().render_script(_command(), _full_resources(), Environment())
    for expected in (
        "#SBATCH --cpus-per-task=16",
        "#SBATCH --mem=32G",
        "#SBATCH --gres=gpu:1",
        "#SBATCH --time=24:00:00",
        "#SBATCH --partition=gpu",
        "#SBATCH --account=proj-1234",
    ):
        assert expected in script


def test_nothing_is_requested_that_the_user_did_not_declare():
    """
    A default invented here is a resource request the user never made,
    and on a shared cluster that is someone else's job not starting.
    """
    script = SlurmScheduler().render_script(_command(), Resources(), Environment())
    for absent in ("--mem", "--gres", "--time", "--partition", "--account", "--cpus-per-task"):
        assert absent not in script


def test_a_single_process_is_requested_not_many_tasks():
    """
    Dock2MD runs one process that may use many cores; it is not an MPI
    job. `--ntasks=16` would start sixteen independent copies of the
    same run, each overwriting the others' output.
    """
    script = SlurmScheduler().render_script(_command(), Resources(cpus=16), Environment())
    assert "#SBATCH --ntasks=1" in script
    assert "#SBATCH --cpus-per-task=16" in script


def test_output_is_directed_to_the_file_the_backend_tails():
    """
    Slurm's default is `slurm-<jobid>.out`, whose name the client
    cannot know until after submission -- so log streaming would need
    a second round trip just to discover the filename.
    """
    script = SlurmScheduler().render_script(_command(), Resources(), Environment())
    assert f"#SBATCH --output={JOB_LOG_FILE}" in script
    assert f"#SBATCH --error={JOB_LOG_FILE}" in script


@pytest.mark.parametrize("declared,expected", [
    ("--qos=high", "#SBATCH --qos=high"),
    ("#SBATCH --constraint=avx512", "#SBATCH --constraint=avx512"),
])
def test_extra_directives_pass_through_in_either_spelling(declared, expected):
    """Both spellings appear in real cluster documentation; neither should be mangled."""
    script = SlurmScheduler().render_script(
        _command(), Resources(extra_directives=(declared,)), Environment(),
    )
    assert expected in script
    assert "#SBATCH #SBATCH" not in script


def test_the_script_body_is_shared_with_the_direct_scheduler():
    """
    The two scripts differ by a header, not by their structure. If
    Slurm had needed its own body, the shared helper would have been
    the wrong abstraction and this test is where that would surface.
    """
    slurm = SlurmScheduler().render_script(_command(), Resources(), Environment())
    direct = DirectScheduler().render_script(_command(), Resources(), Environment())

    body = direct.split("set -u -o pipefail", 1)[1]
    assert body in slurm


def test_the_environment_still_precedes_the_payload():
    script = SlurmScheduler().render_script(
        _command(), _full_resources(),
        Environment(modules=("gromacs/2024.3",), conda_env="dock2md"),
    )
    assert script.index("module load gromacs/2024.3") < script.index("dock2md run")


# ==========================================================
# Submission
# ==========================================================


def test_submit_uses_parsable_output():
    argv = SlurmScheduler().submit_argv("dock2md_job.sh")
    assert argv[0] == "sbatch"
    assert "--parsable" in argv
    assert argv[-1] == "dock2md_job.sh"


@pytest.mark.parametrize("stdout,expected", [
    ("12345\n", "12345"),
    ("12345;cluster1\n", "12345"),                 # federated cluster
    ("Submitted batch job 98765\n", "98765"),      # a site wrapper without --parsable
    ("some banner\nSubmitted batch job 42\n", "42"),
])
def test_job_id_parsing_accepts_every_real_sbatch_shape(stdout, expected):
    assert SlurmScheduler().parse_job_id(stdout) == expected


def test_unparseable_submission_output_raises_rather_than_guessing():
    with pytest.raises(ValueError, match="no Slurm job id"):
        SlurmScheduler().parse_job_id("sbatch: error: invalid partition\n")


def test_cancel_uses_scancel():
    assert SlurmScheduler().cancel_argv("12345") == ["scancel", "12345"]


# ==========================================================
# Monitoring -- the part that is actually hard
# ==========================================================


def test_the_poll_consults_all_three_sources_in_one_round_trip():
    """
    squeue is authoritative while the job is queued or running, then
    the job leaves it entirely. The exit-code file covers clusters with
    no accounting database. sacct covers the case that matters most --
    a job killed before it could write an exit code.
    """
    payload = SlurmScheduler().poll_argv("12345")[2]
    assert "squeue" in payload
    assert "dock2md_job.rc" in payload
    assert "sacct" in payload
    assert payload.index("squeue") < payload.index("sacct")


def test_the_poll_survives_a_cluster_without_an_accounting_database():
    """`sacct` failing noisily is a supported configuration, not an error."""
    payload = SlurmScheduler().poll_argv("12345")[2]
    assert payload.count("2>/dev/null") >= 2


@pytest.mark.parametrize("raw,expected", [
    ("PENDING", JobState.PENDING),
    ("CONFIGURING", JobState.PENDING),
    ("RUNNING", JobState.RUNNING),
    ("COMPLETING", JobState.RUNNING),
])
def test_queue_states(raw, expected):
    assert SlurmScheduler().parse_state(f"QUEUE {raw}", "", 0).state is expected


def test_the_recorded_exit_code_is_believed_over_everything_else():
    status = SlurmScheduler().parse_state("EXITED 0", "", 0)
    assert status.state is JobState.COMPLETED
    assert status.exit_code == 0

    status = SlurmScheduler().parse_state("EXITED 3", "", 0)
    assert status.state is JobState.FAILED
    assert status.exit_code == 3


@pytest.mark.parametrize("raw,expected,code", [
    ("COMPLETED|0:0", JobState.COMPLETED, 0),
    ("FAILED|1:0", JobState.FAILED, 1),
    ("TIMEOUT|0:15", JobState.FAILED, 0),
    ("OUT_OF_MEMORY|0:125", JobState.FAILED, 0),
    ("NODE_FAIL|0:0", JobState.FAILED, 0),
    ("CANCELLED|0:15", JobState.CANCELLED, 0),
    ("CANCELLED by 1001|0:15", JobState.CANCELLED, 0),   # trailing words
    ("CANCELLED+|0:15", JobState.CANCELLED, 0),          # truncated field
])
def test_accounting_states(raw, expected, code):
    status = SlurmScheduler().parse_state(f"ACCT {raw}", "", 0)
    assert status.state is expected
    assert status.exit_code == code


def test_the_native_state_string_is_preserved_verbatim():
    """
    "CANCELLED by 1001" tells a user something "CANCELLED" does not,
    and it is the string they will find in their cluster's own
    documentation and support tickets.
    """
    status = SlurmScheduler().parse_state("ACCT CANCELLED by 1001|0:15", "", 0)
    assert "CANCELLED by 1001" in status.detail


def test_an_unrecognized_state_is_unknown_not_failed():
    """
    A state this table has never seen must be tolerated, not
    miscategorised. Slurm gains states between releases.
    """
    assert SlurmScheduler().parse_state("QUEUE SOMETHING_NEW", "", 0).state is JobState.UNKNOWN


def test_the_gap_before_accounting_catches_up_is_unknown_not_failed():
    """
    Left the queue, wrote no exit code, no accounting record yet.
    Calling this FAILED would abort healthy runs on every cluster with
    a slow accounting database; the engine's tolerance window owns the
    decision, not this parser.
    """
    status = SlurmScheduler().parse_state("NOTFOUND", "", 0)
    assert status.state is JobState.UNKNOWN
    assert "accounting record" in status.detail


# ==========================================================
# Composition with the two backends -- the actual claim under test
# ==========================================================


def test_build_scheduler_is_the_single_owner_for_both_backends():
    slurm_profile = ExecutionProfile(backend="ssh", scheduler="slurm")
    assert isinstance(build_scheduler(slurm_profile), SlurmScheduler)
    assert isinstance(build_scheduler(ExecutionProfile()), DirectScheduler)


def test_local_backend_honours_a_slurm_profile():
    """
    Regression for the defect implementing Slurm surfaced: this call
    site hardcoded `DirectScheduler()`, so `backend: local, scheduler:
    slurm` -- submitting from a login node you are already on, the case
    used to justify the whole two-axis split -- silently ignored the
    scheduler and ran the job directly on that node.
    """
    from dock2md.dispatch.local_backend import LocalBackend

    backend = LocalBackend(ExecutionProfile(backend="local", scheduler="slurm"))
    assert isinstance(backend.scheduler, SlurmScheduler)
    # A scheduled run is never attached: it goes to a queue, not to
    # this process.
    assert backend.detach is True


def test_ssh_backend_honours_a_slurm_profile():
    from dock2md.dispatch.ssh_backend import SSHBackend

    profile = ExecutionProfile(
        backend="ssh", scheduler="slurm",
        connection=Connection(host="hpc.edu"), remote_workdir="~/r",
    )
    backend = SSHBackend(profile, runner=lambda *a, **k: None)
    assert isinstance(backend.scheduler, SlurmScheduler)


def test_a_scheduler_needs_no_transport_to_be_exercised():
    """
    The claim the two-axis factoring rests on, asserted directly: every
    method of a scheduler is reachable without a connection, a
    backend, or a filesystem. If this ever stops being true, the axes
    were not separate.
    """
    scheduler = SlurmScheduler()
    assert scheduler.render_script(_command(), _full_resources(), Environment())
    assert scheduler.submit_argv("job.sh")
    assert scheduler.parse_job_id("12345")
    assert scheduler.poll_argv("12345")
    assert scheduler.parse_state("QUEUE RUNNING", "", 0)
    assert scheduler.cancel_argv("12345")


def test_a_local_slurm_profile_loads_without_a_connection(tmp_path):
    """
    `backend: local, scheduler: slurm` is the case a `SlurmBackend`
    sibling of `SSHBackend` could not have expressed. It must load
    with no connection and no remote_workdir.
    """
    path = tmp_path / "exec.yaml"
    path.write_text(
        "backend: local\nscheduler: slurm\nresources: {cpus: 8, walltime: '4:00:00'}\n",
        encoding="utf-8",
    )
    profile = load_execution_profile(path)
    assert profile.backend == "local"
    assert profile.scheduler == "slurm"
    assert profile.connection is None
    assert profile.crosses_process_boundary
