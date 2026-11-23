# Remote execution

*DD-143 (architecture, SSH, Slurm) and DD-144 (`md run`). Applies to `dock2md run` and `dock2md md run`.*

Dock2MD separates two questions that had previously only ever had one answer. The workflow file says **what** to compute: receptor, ligands, docking, filters, ranking, analysis. An execution profile says **where and how**: which machine, which scheduler, which resources, what to copy back. The two files never mention each other, and neither one has to change when the other does.

The practical consequence is that a workflow you validated on your laptop runs unaltered on a workstation down the hall or on a cluster, and the workflow file itself carries no evidence that it ever left your laptop.

## The two commands

```bash
dock2md run    --config workflow.yaml
dock2md run    --config workflow.yaml --execution execution_remote_ssh.yaml

dock2md md run md_standard.yaml
dock2md md run md_standard.yaml --execution execution_hpc_slurm.yaml
```

The first is what it has always been. Nothing about it changed with DD-143 — same output, same log lines, same exit codes, same tracebacks, same behaviour on Ctrl-C. It does now pass through the dispatch layer, but the backend it resolves to calls the run directly in the same Python process, so there is no boundary for anything to change across.

Before committing a profile to a cluster queue, preview it:

```bash
dock2md run --config workflow.yaml --execution hpc.yaml --execution-dry-run
```

This prints the workspace it would create, the upload and download filters, the exact command line that would run on the far side, and the generated job script — and connects to nothing. It is the cheapest way to debug a profile, and the only one that costs no queue time.

For a run longer than your patience or your VPN session, `--detach` submits and returns immediately with the job id and workspace path.

## How a dispatch actually works

Dock2MD uploads the directory containing your workflow file, runs the ordinary `dock2md run` command inside it on the far side, watches it, and brings results back.

It does **not** parse your workflow file and upload `receptor:` and `ligands:` individually. That design would make the execution layer a consumer of the scientific schema, and every workflow key added afterwards would become a latent remote-execution bug. Treating the directory as the payload means the layers stay genuinely independent.

The one thing that model cannot survive is a workflow file that reaches outside its own directory — an absolute `/home/you/data/receptor.pdb`, or `../shared/library.sdf`. Those files do not exist on the execution host. Dock2MD checks this before uploading a single byte and names the offending paths. The check is structural rather than key-driven: it walks the resolved configuration for path values, so a path setting added to Dock2MD next year is covered without anyone remembering to add it here.

Local runs are exempt. Nothing is being relocated, so an absolute path is perfectly valid and always was.

## Backends and schedulers are different things

A **backend** is a transport: how Dock2MD reaches the machine that will run the command. A **scheduler** is job control: how the command is queued once that machine is reachable. They compose rather than nest.

|                    | `scheduler: none` | `scheduler: slurm`      |
|--------------------|-------------------|-------------------------|
| `backend: local`   | run here now      | `sbatch` from this host |
| `backend: ssh`     | detached over ssh | ssh, then `sbatch`      |

All four combinations work. `backend: local, scheduler: slurm` is what you want when you are already logged into a login node and want no SSH hop at all.

Modelling Slurm as a sibling of SSH — a `SlurmBackend` next to an `SSHBackend` — would force SSH connection handling to be reimplemented once per scheduler, and then again for PBS. It also could not express `backend: local, scheduler: slurm`, which is what you have when you are already sitting on a login node. Factored this way, adding PBS costs one class of six string-producing methods and touches no transport code at all.

You can still write `backend: slurm` in a profile. It is accepted and normalized to the pair it means.

## Writing a profile

Start from `src/dock2md/templates/execution_local.yaml` or `execution_remote_ssh.yaml`. Both are commented in full; what follows is the reasoning behind the parts that surprise people.

**`environment:` is not optional decoration.** A non-interactive SSH session sources no login profile — most `.bashrc` files exit at the top when the shell is non-interactive — so `module`, `conda activate`, and everything else you added to your profile are simply absent. A remote run that dies instantly with `dock2md: command not found` almost always means this section is missing. Declare modules, the conda environment, and any exports here. They are rendered in that order, so your own prelude can override the rest.

**`resources:` without a scheduler is refused.** CPUs, memory, GPUs, walltime, partitions and accounts are requests a scheduler grants. A profile that declares `walltime: 24:00:00` and then launches `nohup` has expressed an expectation that nothing will honour, and twenty-four hours later is the worst possible moment to find that out. To cap threads on a direct run, set them in `environment.prelude`.

**Trajectory retrieval defaults to whatever the command produces.** For `dock2md run` trajectories are not downloaded: docking produces none, and pulling gigabytes across a login node by default would make a first remote run a bad experience. For `dock2md md run` they *are* downloaded, because there the trajectory is the scientific result rather than an intermediate — dispatching a 24-hour simulation and getting back everything except the trajectory would be a default that was correct one command over.

`transfer.download.trajectories` overrides either direction, and an explicit value always wins over the command default. A profile that says nothing keeps the default for whichever command you ran, so the same profile is usable for both.

**Failed runs still download.** `transfer.download.on_failure` defaults to true, and should stay that way. The case that matters is a long simulation killed at its walltime, where the partial output is the entire value of the hours already spent.

**`cleanup: remove` only ever applies to a successful run**, and only to a directory the dispatch itself created. A failed workspace is evidence and is always kept. Your own project directory is never removed, because a local dispatch did not create it.

**`transfer.method: scp` is refused, with a reason.** `scp` has no exclusion mechanism at all, so every pattern in `upload.exclude` could only be honoured by ignoring it — which, for a project directory that has ever held a trajectory, means silently uploading gigabytes you explicitly asked to skip. Use `method: tar`, which streams over the same SSH connection, needs only `tar` on the far side, and does support exclusions. `rsync` remains the default and is better when it is available: incremental, and resumable after an interrupted transfer.

## Errors

Everything derives from `Dock2MDError`, so existing handling covers it. The distinctions worth knowing:

`ExecutionProfileError` is a profile problem, raised before anything is created, copied or submitted. `RemoteConnectionError` means the host could not be reached or authenticated to. `TransferError` means the connection worked and the copy did not — carrying the tool's own exit code, which is what distinguishes a recoverable interruption from a permission error. `SubmissionError` means the scheduler refused the job; the populated workspace is deliberately left in place so the request can be retried without re-uploading. `JobFailedError` means the run reached a terminal failure state.

One asymmetry, stated plainly because you will notice it. A **local** run raises whatever Dock2MD would normally raise — `DockingRunnerError` stays `DockingRunnerError`, with its full message and suggested fix. A run that crossed a process boundary can only report an exit code and a log tail, because a live Python exception cannot survive that boundary. This is a real limit of remote execution, not a design choice, and Dock2MD reports it rather than pretending otherwise.

Dock2MD always connects with `BatchMode=yes`. A host-key or password prompt therefore fails immediately instead of hanging a detached run forever on stdin that nobody is watching. If a connection fails for that reason, fix the key rather than looking for a flag to disable it.

## Provenance

A remote run writes its `run_manifest.json` and `PROVENANCE.md` on the machine that actually executed it, and those files are downloaded with the rest of the results. They therefore record the real execution host, which is correct — the science happened there.

## Slurm

Set `scheduler: slurm` and add a `resources:` block. Start from `src/dock2md/templates/execution_hpc_slurm.yaml`.

Every key in `resources:` becomes exactly one `#SBATCH` directive, and **nothing is requested that you did not declare** — Dock2MD invents no defaults here, because a resource request you never made is, on a shared cluster, someone else's job not starting. `cpus: 16` becomes `--ntasks=1 --cpus-per-task=16`: Dock2MD runs one process that may use many cores, and `--ntasks=16` would start sixteen independent copies of the same run, each overwriting the others' output. `extra_directives:` passes site-specific flags (`--qos`, `--constraint`) through verbatim, with or without a leading `#SBATCH`.

Set your thread count *from* the allocation rather than hardcoding it — `export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}` in `environment.prelude`. Those two numbers disagreeing is the standard way to get a job that is slow, oversubscribed, or killed for exceeding what it asked for.

Knowing when a Slurm job ended, and why, is the part that is genuinely hard, so it is worth knowing what Dock2MD does. `squeue` is authoritative while a job is queued or running, and then the job leaves it entirely within about a minute. `sacct` holds the final state, but only where the accounting database is configured, and its record can lag the job's exit by seconds. Neither is sufficient alone. Each poll therefore consults three sources in one round trip: `squeue` first; then the exit-code file the job script writes itself, which works on clusters with no accounting database at all; then `sacct`, reached only when a job left the queue *without* recording an exit code — which is precisely the interesting case, because it means the job was killed. `TIMEOUT`, `OUT_OF_MEMORY`, `NODE_FAIL` and `CANCELLED` are distinguishable only there, and Dock2MD reports the native state string verbatim, so `CANCELLED by 1001` reaches you as `CANCELLED by 1001`.

If all three are silent, the answer is `UNKNOWN`, never failure. A slow accounting database must not abort a healthy twenty-hour run, so the tolerance for that lives in the monitoring loop rather than in the parser.

## MD runs

`dock2md md run <config.yaml> --execution <profile.yaml>` works exactly as the docking command does, with the same profiles, backends and schedulers. This is the workload a cluster is actually for, and it is the reason `resources:` has `gpus` and a 24-hour `walltime` in it.

Two things are specific to it. Trajectories come back by default, as described above. And the Quick MD CLI — `md run --complex ... --ligand ...`, with no YAML file — cannot be dispatched: a dispatch stages a workflow file's own directory, so there has to be a workflow file. Use `dock2md md init` to write one.

Three things are deliberately **not** supported yet, and each would be a design decision rather than plumbing:

**Remote resume.** A job killed at its walltime leaves GROMACS checkpoints in the remote workspace, and `md run --resume` cannot currently reach them. Resuming means either re-dispatching into the same workspace — which today carries a timestamp in its name precisely so two runs cannot collide — or pulling checkpoints back and resuming locally, which defeats the purpose of having dispatched at all. Until that is decided, retrieve the workspace and treat the run as finished.

**Workspace reuse.** Every dispatch creates a fresh per-dispatch directory. That is what makes concurrent runs safe; it is also what makes remote resume unavailable. The two are the same decision.

**Replicas as job arrays.** `replicas: N` runs sequentially inside one job. On a scheduler the natural form is one array job with N tasks, which would require the `Scheduler` interface to grow a concept of cardinality — the first thing that would genuinely challenge the interface Slurm validated. It is deferred for that reason, not because it is hard.

## What is not here yet

PBS, LSF, Docker, Apptainer and cloud backends are what the two-axis factoring is for, and none of them are implemented.

No configuration key exists for any of these, or for the three deferred MD capabilities above. When they ship, they bring their keys with them.
