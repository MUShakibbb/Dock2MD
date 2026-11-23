"""
Unit tests for the DD-143 execution profile loader.

No network, no filesystem beyond `tmp_path`, no fixtures. A profile is
pure text in and a frozen dataclass out, which is exactly why its
validation rules are worth pinning here: every one of them exists to
turn a mistake that would otherwise surface on a cluster queue, hours
later, into an error raised before anything is created or copied.
"""

from __future__ import annotations

import pytest

from dock2md.dispatch.profile import (
    CURRENT_SCHEMA_VERSION,
    ExecutionProfile,
    load_execution_profile,
)
from dock2md.exceptions import ExecutionProfileError


def _write(tmp_path, text: str):
    path = tmp_path / "execution.yaml"
    path.write_text(text, encoding="utf-8")
    return path


# ==========================================================
# Defaults and the bare invocation
# ==========================================================


def test_default_local_profile_is_attached_and_in_process():
    """
    The profile a bare `dock2md run` uses. `crosses_process_boundary`
    is False, which is the single predicate deciding whether a
    RunEngine exception survives as itself.
    """
    profile = ExecutionProfile.default_local()
    assert profile.backend == "local"
    assert profile.scheduler == "none"
    assert profile.is_local
    assert not profile.crosses_process_boundary


def test_empty_document_loads_as_the_local_default(tmp_path):
    profile = load_execution_profile(_write(tmp_path, "\n"))
    assert profile.backend == "local"
    assert profile.transfer.method == "rsync"
    #
    # DD-144 changed this from `is False` to `is None`, deliberately.
    # "The profile did not say" became a third state distinct from
    # "the profile said false", because the right default depends on
    # the COMMAND: `run` produces no trajectories, while for `md run`
    # the trajectory is the result. Collapsing the two would make an
    # explicit `trajectories: false` for an MD run indistinguishable
    # from silence, and silently override it.
    #
    assert profile.transfer.download_trajectories is None
    assert profile.transfer.download_on_failure is True
    assert profile.cleanup == "keep"


# ==========================================================
# The full documented profile
# ==========================================================


def test_full_ssh_slurm_profile_round_trips(tmp_path):
    path = _write(tmp_path, f"""
meta:
  schema_version: {CURRENT_SCHEMA_VERSION}
backend: ssh
scheduler: slurm
connection:
  host: login.hpc.edu
  username: user
  port: 2222
  identity_file: ~/.ssh/id_ed25519
remote_workdir: /scratch/user/dock2md
environment:
  modules: [gromacs/2024.3]
  conda_env: dock2md
  prelude: |
    export OMP_NUM_THREADS=${{SLURM_CPUS_PER_TASK:-1}}
transfer:
  method: rsync
  upload:
    exclude: ["*.xtc"]
  download:
    results: true
    trajectories: false
resources:
  cpus: 16
  memory: 32G
  gpus: 1
  walltime: "24:00:00"
  partition: gpu
  account: proj-1234
monitor:
  poll_interval: 60
cleanup: keep
""")
    profile = load_execution_profile(path)
    assert profile.backend == "ssh"
    assert profile.scheduler == "slurm"
    assert profile.connection.destination == "user@login.hpc.edu"
    assert profile.connection.port == 2222
    assert profile.resources.cpus == 16
    assert profile.resources.walltime == "24:00:00"
    assert "*.xtc" in profile.transfer.upload_exclude
    assert profile.monitor.poll_interval == 60
    assert profile.crosses_process_boundary


def test_environment_renders_modules_then_conda_then_prelude(tmp_path):
    """
    Order is not cosmetic: modules mutate PATH, conda prepends to
    whatever PATH then is, and a user prelude must be able to override
    both -- so it goes last.
    """
    profile = load_execution_profile(_write(tmp_path, """
backend: local
environment:
  modules: [gromacs/2024.3, cuda/12.2]
  conda_env: dock2md
  prelude: |
    export OMP_NUM_THREADS=8
"""))
    lines = profile.environment.as_shell_lines()
    assert lines[0] == "module load gromacs/2024.3"
    assert lines[1] == "module load cuda/12.2"
    # The conda hook must be sourced before `conda activate`, which is
    # a shell function and does not exist in a non-interactive shell.
    assert 'eval "$(conda shell.bash hook)"' in lines
    assert lines.index('eval "$(conda shell.bash hook)"') < lines.index("conda activate dock2md")
    assert lines[-1] == "export OMP_NUM_THREADS=8"


# ==========================================================
# Backend/scheduler normalization -- the two-axis factoring
# ==========================================================


def test_backend_slurm_normalizes_to_ssh_transport_plus_slurm_scheduler(tmp_path):
    """
    Users say "I run on Slurm"; the code needs "SSH transport, Slurm
    job control" so PBS costs one scheduler class and no transport
    code. This alias is where the two vocabularies meet.
    """
    profile = load_execution_profile(_write(tmp_path, """
backend: slurm
connection: {host: hpc.edu}
remote_workdir: ~/runs
"""))
    assert profile.backend == "ssh"
    assert profile.scheduler == "slurm"


def test_backend_slurm_conflicting_with_explicit_other_scheduler_is_refused(tmp_path):
    with pytest.raises(ExecutionProfileError, match="already means"):
        load_execution_profile(_write(tmp_path, """
backend: slurm
scheduler: none
connection: {host: hpc.edu}
remote_workdir: ~/runs
"""))


# ==========================================================
# The two refusals a permissive loader would let through
# ==========================================================


def test_resources_without_a_scheduler_is_an_error_not_a_silent_ignore(tmp_path):
    """
    A profile declaring `walltime: 24:00:00` and then running `nohup`
    has expressed an expectation nothing will honour. Discovering that
    24 hours later is the worst possible time to discover it.
    """
    with pytest.raises(ExecutionProfileError, match="no scheduler to honour it"):
        load_execution_profile(_write(tmp_path, """
backend: ssh
scheduler: none
connection: {host: hpc.edu}
remote_workdir: ~/runs
resources:
  walltime: "24:00:00"
"""))


def test_cleanup_remove_with_downloads_disabled_is_an_error(tmp_path):
    """Individually reasonable; together they delete a run's only copy of its own output."""
    with pytest.raises(ExecutionProfileError, match="only copy of its own output"):
        load_execution_profile(_write(tmp_path, """
backend: ssh
connection: {host: hpc.edu}
remote_workdir: ~/runs
cleanup: remove
transfer:
  download:
    results: false
"""))


# ==========================================================
# Structural validation
# ==========================================================


def test_unknown_top_level_key_is_rejected(tmp_path):
    with pytest.raises(ExecutionProfileError, match="Unknown key"):
        load_execution_profile(_write(tmp_path, "backend: local\nnotifications: {}\n"))


def test_unknown_nested_key_is_rejected_naming_its_section(tmp_path):
    with pytest.raises(ExecutionProfileError, match="transfer.download"):
        load_execution_profile(_write(tmp_path, """
backend: local
transfer:
  download:
    everything: true
"""))


def test_ssh_backend_requires_connection(tmp_path):
    with pytest.raises(ExecutionProfileError, match="requires a 'connection:'"):
        load_execution_profile(_write(tmp_path, "backend: ssh\nremote_workdir: ~/runs\n"))


def test_ssh_backend_requires_remote_workdir(tmp_path):
    with pytest.raises(ExecutionProfileError, match="requires 'remote_workdir'"):
        load_execution_profile(_write(tmp_path, "backend: ssh\nconnection: {host: h}\n"))


def test_local_backend_rejects_a_connection_section(tmp_path):
    with pytest.raises(ExecutionProfileError, match="meaningless"):
        load_execution_profile(_write(tmp_path, "backend: local\nconnection: {host: h}\n"))


def test_unsupported_schema_version_is_rejected(tmp_path):
    with pytest.raises(ExecutionProfileError, match="not supported"):
        load_execution_profile(_write(tmp_path, "meta: {schema_version: 99}\nbackend: local\n"))


def test_meta_without_schema_version_is_rejected(tmp_path):
    with pytest.raises(ExecutionProfileError, match="schema_version' is required"):
        load_execution_profile(_write(tmp_path, "meta: {}\nbackend: local\n"))


@pytest.mark.parametrize("walltime", ["24:00:00", "2-12:00:00", "168:00:00"])
def test_accepted_walltime_spellings(tmp_path, walltime):
    profile = load_execution_profile(_write(tmp_path, f"""
backend: ssh
scheduler: slurm
connection: {{host: h}}
remote_workdir: ~/r
resources: {{walltime: "{walltime}"}}
"""))
    assert profile.resources.walltime == walltime


@pytest.mark.parametrize("walltime", ["24h", "1 day", "24:00"])
def test_malformed_walltime_is_refused_locally(tmp_path, walltime):
    """Locally, in milliseconds -- rather than by the scheduler after the upload has completed."""
    with pytest.raises(ExecutionProfileError, match="not a recognized duration"):
        load_execution_profile(_write(tmp_path, f"""
backend: ssh
scheduler: slurm
connection: {{host: h}}
remote_workdir: ~/r
resources: {{walltime: "{walltime}"}}
"""))


def test_scp_is_refused_with_the_reason_it_cannot_work(tmp_path):
    """
    scp has no exclusion mechanism, so honouring a profile's
    `upload.exclude` is impossible -- silently ignoring it would
    upload every trajectory the user asked to skip.
    """
    with pytest.raises(ExecutionProfileError, match="cannot honour"):
        load_execution_profile(_write(tmp_path, """
backend: ssh
connection: {host: h}
remote_workdir: ~/r
transfer: {method: scp}
"""))


def test_missing_profile_file_names_the_path(tmp_path):
    with pytest.raises(ExecutionProfileError, match="does not exist"):
        load_execution_profile(tmp_path / "absent.yaml")


# ==========================================================
# The shipped templates
# ==========================================================
#
# The project's standing YAML invariant (a template must LOAD, and an
# active feature must be self-contained) applies to execution profiles
# too. A template that no longer parses is a broken first experience,
# and it is the one kind of breakage nobody notices until a user hits
# it.
#


def _template_paths():
    from pathlib import Path

    import dock2md

    templates = Path(dock2md.__file__).parent / "templates"
    return sorted(templates.glob("execution_*.yaml"))


@pytest.mark.parametrize("template", _template_paths(), ids=lambda p: p.name)
def test_every_shipped_execution_template_loads(template):
    profile = load_execution_profile(template)
    assert profile.backend in ("local", "ssh")


@pytest.mark.parametrize("template", _template_paths(), ids=lambda p: p.name)
def test_no_shipped_template_declares_an_unimplemented_capability(template):
    """
    Point 3 of the project's DD completion checklist, applied to the
    templates: configuration is exposed only for capabilities that
    exist today.

    Before DD-143 phase 5 this asserted that NO template offered a
    `scheduler:` at all, because none was implemented. Slurm shipping
    is what changed the assertion -- deliberately rewritten to the
    same rule against the current implemented set, rather than deleted
    once it became inconvenient. A future PBS template fails this until
    `PBSScheduler` exists.
    """
    from dock2md.dispatch.profile import SCHEDULERS

    text = template.read_text(encoding="utf-8")
    active = [
        line for line in text.splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    for line in active:
        if line.strip().startswith("scheduler:"):
            declared = line.split(":", 1)[1].strip()
            assert declared in SCHEDULERS, (
                f"template offers 'scheduler: {declared}', which is not implemented"
            )


# ==========================================================
# DD-144: "did not say" is a third state
# ==========================================================


def test_an_explicit_trajectory_choice_is_preserved_in_both_directions(tmp_path):
    """
    The distinction the tri-state exists for. `false` written by a user
    must survive into an `md run`, whose own default is `true` -- if it
    did not, the command default would silently overrule an explicit
    instruction, which is the failure mode DD-130/DD-141/DD-142 spent
    three entries removing from the workflow API.
    """
    for declared, expected in (("false", False), ("true", True)):
        profile = load_execution_profile(_write(tmp_path, f"""
backend: local
transfer:
  download:
    trajectories: {declared}
"""))
        assert profile.transfer.download_trajectories is expected


@pytest.mark.parametrize("template", _template_paths(), ids=lambda p: p.name)
def test_no_shipped_template_hardcodes_a_trajectory_choice(template):
    """
    DD-144, found by a real end-to-end dry run rather than by a unit
    test: both templates were written when only `dock2md run` existed
    and declared `trajectories: false` explicitly. That is a correct
    setting for docking and the wrong one for `md run`, and because an
    explicit value rightly beats the command default, it made the
    shipped HPC profile silently discard the trajectory of every MD
    run submitted with it.

    Leaving the key unset is what makes one profile serve both
    commands. Pinned so a future template edit cannot quietly reinstate
    the problem.
    """
    text = template.read_text(encoding="utf-8")
    active = [
        line for line in text.splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    assert not any("trajectories:" in line for line in active), (
        "a shipped profile must not decide this for the user -- the "
        "command default is the point"
    )
