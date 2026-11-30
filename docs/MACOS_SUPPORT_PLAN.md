# Saying "Dock2MD runs on macOS as well as Linux": what has to be true first

> **Status update (2026-11-30 — `DD-509`, `EV-BENCH-319`):** Stages 1–4 below are now **complete** on GitHub-hosted Apple Silicon (`macos-15`, macOS 15.8.2, `arm64`, run `46303630646`): the fast suite (`7,863 passed, 65 skipped, 0 failed`), real Vina 1.2.5 / Smina 2020.12.10 / multi-worker `spawn` / retention docking (`14 passed`), real ACPYPE / GROMACS 2026.3 prep / OpenMM 8.5.2 CPU backend simulation & resume tests (`test_openmm_backend.py`, `19 passed`), and end-to-end CLI `dock2md md run --device cpu` on both the shipped apo and protein-ligand GAFF2 GROMACS examples all pass with `pymol available: True` (CLI `md run --engine openmm --device auto` on a physical Mac with OpenCL remains to be checked in Stage 5). `docs/INSTALL.md`, `README.md`, `pyproject.toml`, and `DN-023` have been updated to declare **experimental Apple Silicon macOS support** (alongside experimental native Windows CLI support via `environment-windows.yml`). Stage 5 ("Supported") remains gated on sustained weekly CI runs and external user verification.

Written 2026-10-03 from the evidence in DN-023 (the first macOS run) and the cross-platform checks made before it. This
is a plan, not a decision: it lists what each public claim would rest on, in the order the work should happen, and what
the owner has to decide. Nothing here changes `docs/INSTALL.md`, which still says macOS is not verified.

## Where we are

`docs/INSTALL.md` names Ubuntu 24.04 under WSL2 as the verified platform and says that other Linux and macOS are not
verified. The hosted nightly (`tests-full.yml`) also runs on `ubuntu-latest`, which is Ubuntu 24.04, so native Linux has
more behind it than that sentence says; whichever sentence we write about macOS should be written together with a
precise one about Linux.

On macOS we know the following, all from 2026-10-03. The conda half of `environment.yml` solves for both `osx-arm64` and
`osx-64`; the engines CI uses (Vina 1.2.5, smina, GROMACS 2026.3, OpenMM 8.5.2, AmberTools 24.8, Open Babel 3.1.1) exist
for both; every pip package has a macOS wheel for both. On a real Apple Silicon Mac (GitHub's `macos-14`, macOS 14.8.9)
the declared environment built in 1 min 20 s, `dock2md doctor` found every Python dependency, and the fast suite passed
5,585 tests and failed 5. The source has no Linux-only system calls, hard-coded Linux paths or GNU-tool shell-outs. What
we do not know is whether the real engines run, whether an MD run completes, whether parallel docking works with
macOS's `spawn` worker start, and how fast any of it is. "The tests pass" is therefore true of the fast suite only, and
the fast suite mostly uses stand-ins where the engines would be.

## What we can honestly say at each stage

Until the first stage below is reached, the honest sentence is the current one: macOS is not verified. After it, each
stage earns one claim and no more.

1. **"The environment installs and the fast test suite passes on macOS (Apple Silicon)."** Reached when the five known
   failures are resolved or explained in the tests, and the manual job is green. This is a statement about the Python
   package, not about docking or MD.
2. **"Docking works on macOS with Vina and smina."** Reached when the macOS job installs the engines and the `slow`
   docking tests pass, including a real run with more than one worker.
3. **"MD works on macOS with GROMACS and OpenMM on CPU."** Reached when `md prepare` and a short real `md run` finish on
   macOS for GROMACS and for OpenMM, and the analysis of that run completes.
4. **"Experimental macOS support (Apple Silicon)."** The first public wording: stages 1 to 3 hold, the limits are listed,
   and `INSTALL.md`, the README and the `Operating System` classifier say so.
5. **"Supported."** Only after the weekly macOS job has been green for a stretch the owner chooses, and at least one
   person other than the maintainer has followed the install instructions on a real Mac.

The limits to state from stage 4 on: no CUDA (a Mac has no NVIDIA GPU; `--device gpu` is refused where no OpenMM GPU
platform is usable, and `--device auto` is the setting that falls back to CPU), no gnina, and AutoDock4 and rDock
unverified. Intel Macs are not targeted: their
packages solve, but nothing has run on one, and the Linux and Apple Silicon claims should not be stretched to cover them.

## The work, in order

**Resolve the five failures.** One is conda-forge's macOS build of `pymol-open-source`, whose library path points at its
builder's home directory, so `validate-docking --figure` cannot import PyMOL. The first thing to try is a throwaway
environment with a `glew` pin or another build; if nothing works, document `--figure` as unavailable on macOS and skip
that one test where PyMOL cannot load. The other four tests inject faults by patching worker functions in the parent
process, which only works when workers are forked; macOS spawns them. They also use `/bin/true`, which macOS keeps at
`/usr/bin/true`. The portable-path part is trivial (`shutil.which("true")`). The fork part is a choice: mark them as
needing `fork` and skip them where the default is `spawn`, which is cheap and honest but gives up coverage of the
coordinator's crash recovery on macOS, or design a fault injection that survives `spawn`, which is the better test and
needs a short design note first, since it must not add test hooks to production code.

**Install the engines in the macOS job.** Mirror what `tests-full.yml` does on Linux: a separate environment with
conda-forge `vina=1.2.5`, `smina=2020.12.10` and `gromacs=2026.3`, appended to `PATH`, and run the `slow` tier for docking
and for GROMACS preparation. Run one real docking with several workers: it is the first evidence about the coordinator
under `spawn`, which the fast suite cannot give.

**Run a short MD on macOS.** A GROMACS run and an OpenMM run of a few picoseconds through `md run` with a shipped
template, then the analysis. On a small hosted runner the long `workstation_md` tests stay deselected; the point is that
the pipeline completes, not how fast it is. Check what OpenMM reports as its available platforms on macOS and that
`--device auto` lands on CPU rather than failing; `dock2md doctor` already creates a real GPU context to find out.

**Check the file system.** macOS volumes are case-insensitive by default. DD-297 already names retained files so that
`Abc` and `abc` cannot collide, and the fast suite passed on macOS, but a real retention run on macOS is the proper
confirmation.

**Write the documentation last.** When stages 1 to 3 hold: a macOS section in `docs/INSTALL.md` (Miniforge for Apple
Silicon, `conda env create -f environment.yml`, `pip install -e .`, the engines from conda-forge, the limits above), the
platform line in the README, the `Operating System :: MacOS` classifier in `pyproject.toml`, and macOS-specific hints in
`doctor` where an engine is simply unavailable there. Keep the manual workflow's header comment and DN-023 in step with
what the docs claim.

## Cost and upkeep

macOS runners bill at about ten times the Linux rate on a private repository (as I recall GitHub's rule; confirm on the
billing page). The first run took seven job minutes, roughly seventy billed. A job that also installs the engines and
runs the slow tier will cost several times that, so the sensible rhythm is manual runs while the work is in progress, and
afterwards a weekly scheduled run plus a manual one before each release, not a run on every push. If the repository ever
becomes public, as I recall macOS minutes on standard runners are free and the job could run on every pull request.

Apple Silicon is also the platform the dependencies change under most often. conda-forge moves packages without notice,
which is how the fresh macOS solve already differs from the Linux one (the CPU `libtorch` was 2.13.0 there against 2.10.0
on Linux that day). A weekly run is what notices that.

## Decisions for the owner

- Whether stage 4 should mean docking and CPU MD only, as proposed here, or something narrower or wider.
- Whether Intel Macs are in or out. This plan assumes out.
- The CI budget: manual only, or a weekly schedule once the job is stable.
- Whether `validate-docking --figure` has to work on macOS or may be documented as unavailable there.
- Whether the four fork-dependent tests are skipped on macOS now (cheap) or wait for a spawn-safe fault injection
  (better, needs a short design note).

## How to reproduce the checks without a Mac

The conda solves: `CONDA_SUBDIR=osx-arm64 CONDA_OVERRIDE_OSX=14.0 conda env create -n probe --dry-run -f environment.yml`
(`osx-64` with `CONDA_OVERRIDE_OSX=11.0`). They show that a solution exists, not that the result runs. The pip half:
`pip download --no-deps --only-binary=:all: --platform macosx_14_0_arm64 --python-version 3.12 --implementation cp
--abi cp312 <package>`. The real test is the manual job: dispatch `tests-macos.yml` from the Actions tab or with
`gh workflow run tests-macos.yml`.
