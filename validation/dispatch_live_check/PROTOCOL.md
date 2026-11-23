# Protocol: the execution profiles on a real SSH host and a real single-node Slurm (pre-data)

**Date written:** 2026-11-11, before any VM exists. **Question (owner's request):** do the shipped `execution_remote_ssh.yaml` and `execution_hpc_slurm.yaml` profiles work against a live host, which EV-BENCH-297 and the manuscript's L52 say has never been checked? The local profile was run for real in EV-BENCH-297.

## Setup (fixed)
One Google Compute Engine VM (Ubuntu 22.04, 4 vCPUs), created for this check and deleted afterwards. It is a real SSH host with rsync, and a real **single-node** Slurm (`slurmctld` and `slurmd` from the Ubuntu package, accounting storage **off**, so `sacct` is unavailable: this exercises the fallback to the exit-code file that DD-143 describes). The environment on the VM is built from the repository's `locks/` files, `pip install --no-deps -e .` of the `src/` under test, and Vina 1.2.5. The profiles are the shipped templates with only the fields their banners name edited (host, username, key, `remote_workdir`, conda environment, and for Slurm the resources: 2 CPUs, a 10-minute walltime, partition `debug`, no GPU or account). The workflow is the shipped example (T4 lysozyme and 2-propylphenol, Vina 1.2.5, exhaustiveness 4) used in EV-BENCH-297. Tree: `main` at the commit recorded by the driver.

## Tests and pass criteria (fixed before the run)
| ID | Profile | Command | Pass if |
|---|---|---|---|
| T1 | SSH | `run --execution` (attached) | exit 0; results downloaded locally; the local `interactions.summary.csv` has the compound as `ok` |
| T2 | SSH | `run --execution --detach` | exit 0 promptly with a job id and workspace printed; `dock2md_job.rc` on the host becomes 0; results are **not** on the local side until fetched (the documented behaviour); `rsync` of the remote `output/` then gives the same result |
| T3 | SSH | attached, engine `smina` (not installed on the host) | non-zero exit with `DOCK2MD_OUTCOME: typed_error JobFailedError`; the remote `dock2md_job.out` is downloaded (`on_failure`) |
| T4 | Slurm | attached | as T1; the output shows a Slurm job id reaching a completed state |
| T5 | Slurm | `--detach` | as T2, with a Slurm job id |
| T6 | Slurm | attached, engine `smina` | as T3, the failed state recognised |
| T7 | Slurm | attached, exhaustiveness 128, `monitor.timeout: 6` | non-zero exit with `typed_error JobTimeoutError`; the job is cancelled (no `vina` process and nothing queued afterwards) |
| F | host | `pytest -m "not slow"` and `dock2md doctor` on the fresh VM from the lock files | the fast suite passes; `doctor` reports no broken component (a fresh-machine install check, Call B iii6) |

## Reporting
Each test is reported as pass, fail or not run, with the command, the exit code and the evidence line. No timing or scaling claim is made. A **fail** is a package finding (DD or DN, repository rule 0.1); it is not worked around in the driver. A driver or VM-setup error is fixed and the affected test re-run, with both runs reported. The VM and its disk are deleted at the end; the cost is stated.

## What this cannot show
A real HPC site (modules, partitions, QOS, shared filesystems, login-node rules), GPU or multi-node jobs, performance or scaling, `sacct` accounting, or SSH over a flaky network (a dropped connection is not tested).
