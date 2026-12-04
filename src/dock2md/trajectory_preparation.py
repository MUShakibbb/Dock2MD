"""
trajectory_preparation.py

DD-068: the shared prerequisite every `AnalysisEngine` analyzer builds
on -- locates `SimulationEngine`'s real production-stage output,
resolves the ligand's real (backend-dependent) residue name, and
produces one PBC-whole, solvent/ion-stripped trajectory (`.xtc` +
matching `.gro`) that every analyzer (structural, SASA, per-frame PLIP)
consumes identically. GROMACS performs the actual geometry work
throughout (Implementation Replacement Principle) -- this module only
orchestrates real `gmx make_ndx`/`gmx trjconv` subprocess calls, never
reimplements PBC unwrapping or index-group logic itself.

Real findings from manual verification (all confirmed via real,
hands-on GROMACS/MDAnalysis commands against a real, 21-frame
production trajectory before this module was written)
-------------------------------------------------------------
* **MDAnalysis 2.10.0 cannot parse this project's real `.tpr` files.**
  A real `production.tpr` written by GROMACS 2026.3 uses tpx file
  version 138; MDAnalysis's `TPRParser` raises `NotImplementedError`
  ("Your tpx version is 138, which this parser does not support, yet")
  for it. GROMACS's own tools (`gmx make_ndx`/`gmx trjconv`/`gmx sasa`)
  read the same `.tpr` without any issue -- the incompatibility is
  specific to MDAnalysis's own parser, not the file. Every MDAnalysis
  `Universe` this module (and the analyzers built on it) constructs
  uses a real `.gro` as the topology source instead; `.tpr` is used
  only for GROMACS's own tools.
* **This GROMACS 2026.3 build's selection-expression DSL cannot
  combine the `protein` keyword with any boolean operator.**
  `gmx select`/`gmx sasa -surface`/`-output` reject `'protein and name
  CA'` and `'protein or resname MOL'` alike ("Invalid selection ...
  syntax error"), in both operand orders, even though `protein` alone
  and non-`protein` boolean combinations (e.g. `'name CA and resid 1
  to 10'`) both parse and run cleanly. Confirmed real and reproducible,
  not a quoting artifact (tested with single quotes, double quotes,
  and parenthesized forms). Worked around entirely: this module never
  passes a `protein`-containing boolean expression to any GROMACS
  selection argument -- combined protein+ligand groups are built via
  `gmx make_ndx`'s classic `|` (OR) index-group merge instead, then
  referenced by NUMBER (parsed back from `make_ndx`'s own listing
  output, never assumed/hardcoded -- a fresh receptor/ligand/ion
  composition renumbers every group).
* **A real production trajectory needs PBC-correction before any
  geometric analysis**, and one `-pbc mol` pass is NOT enough
  (**DD-223**). `-pbc mol` makes each *molecule* whole individually; it
  does not place separate molecules in a common periodic image, and the
  analysed group is never one molecule (protein + ligand, plus one per
  receptor chain). A group that diffuses across a box face is therefore
  reassembled piecewise in different images -- spatially torn apart,
  while still looking like ordinary output. Measured on a real 25 ns
  trajectory: 148 of 2501 frames had a backbone extent LARGER than the
  box.

  The correct sequence is `-pbc cluster` first -- which places the
  group's molecules in the image keeping them mutually closest -- then
  `-pbc mol -ur compact -center` against the merged Protein+ligand
  group. That pair simultaneously reassembles the complex correctly and
  strips solvent/ions, giving exactly the atom subset (protein + ligand,
  nothing else) every DD-068 analyzer needs.

  **Consequence for water-level analysis:** because solvent is stripped
  here, no analyzer reading this trajectory can see water at all. That
  is why a hydration capability needs a preparation change and not just
  a new analyzer -- see `prepare_water_trajectory` (**DD-224**), which
  builds a solvent-retaining companion on demand and inherits the same
  `-pbc cluster` correction rather than reimplementing it.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import logging
import re
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .docking_runner import resolve_binary
from .exceptions import AnalysisError, DockingRunnerError
from .preparation_engine import PreparedSystem
from .simulation_engine import SimulationRun
from .topology_merge import extract_ligand_residue_name
from .optional_imports import optional_dependency

_log = logging.getLogger(__name__)

_NDX_GROUP_LINE_RE = re.compile(r"^\s*(\d+)\s+(\S+)\s*:\s*(\d+)\s+atoms\s*$", re.MULTILINE)

_PRODUCTION_STAGE = "production"


@dataclass(frozen=True, slots=True)
class PreparedTrajectory:
    """
    The frozen, real output of `prepare_trajectory` -- references real
    files on disk (never duplicates trajectory contents), same
    "structured references, not copies" discipline `PreparedSystem`
    already follows.

    `protein_selection`/`ligand_selection` are ready-to-use MDAnalysis
    selection-language strings (not GROMACS selection-DSL strings --
    the two languages are independent implementations, and only
    GROMACS's own parser has the real `protein`-boolean limitation
    documented in this module's docstring).

    DD-070: `ligand_residue_name`/`ligand_selection` are `None` for a
    protein-only (apo) trajectory -- the real, scientific fact every
    downstream analyzer (`structural_analysis.py`, `analysis_engine.py`,
    `analysis_report.py`) branches on, mirroring
    `PreparedSystem.has_ligand`.
    """

    structure_path: Path
    trajectory_path: Path
    ligand_residue_name: Optional[str]
    protein_selection: str
    ligand_selection: Optional[str]
    n_atoms: int
    #
    # DD-238. The receptor's chain composition, as ORDINAL residue
    # counts in trajectory order -- `(("A", 295), ("B", 295))` means the
    # protein's first 295 residues are chain A and the next 295 are
    # chain B.
    #
    # Ordinal, NOT residue-number ranges, and that is the whole point:
    # a `.gro` carries no chain field, so `prepare_trajectory`'s
    # PBC-whole output is written with every atom in one segment. Worse,
    # residue NUMBERS cannot express the boundary for a homodimer --
    # both UOX protomers carry resids 1..295 -- so no residue-number
    # range could ever name the split. Position in the topology is the
    # only representation that works, and it is a property of the
    # constructed system rather than of any one campaign.
    #
    # `None` means "chain composition unknown" -- an OpenMM preparation,
    # or a `PreparedSystem` whose `receptor_source_path` is absent or
    # unreadable. It is the honest answer, not a fallback: consumers
    # must treat it as "no chain information available" and behave
    # exactly as they did before this field existed.
    chain_residue_counts: Optional[tuple[tuple[str, int], ...]] = None


# DD-356 (DN-036): the fewest frames a production trajectory may have and still be analysed. Two is
# what the fluctuation analyses need; one frame gives RMSF 0.0 everywhere and no covariance.
MIN_ANALYSIS_FRAMES = 2


def clear_stale_xtc_offsets(xtc_path: Path) -> None:
    """Remove MDAnalysis sidecar offset caches (`.<name>_offsets.npz`/`.lock`)
    before/after regenerating an `.xtc` so an interrupted prior analysis cannot
    poison a resumed run with `EOFError: No data left in file`."""
    xtc_path = Path(xtc_path)
    # Single-writer-per-workspace is assumed when regenerating trajectories, so clearing `.lock` is safe.
    for suffix in ("_offsets.npz", "_offsets.lock"):
        sidecar = xtc_path.parent / f".{xtc_path.name}{suffix}"
        try:
            sidecar.unlink(missing_ok=True)
        except OSError as exc:
            _log.warning("Could not remove stale MDAnalysis XTC offset sidecar %s: %s", sidecar, exc)


def count_trajectory_frames(trajectory_path: Path) -> int:
    """
    DD-356: the number of frames in a production `.xtc` or `.dcd`, read with MDAnalysis's low-level
    readers so nothing (no offsets cache, no lock file) is written beside the simulation output.
    A 0-byte file, which is what OpenMM's `DCDReporter` leaves when the production is shorter than
    one interval, has 0 frames.
    """

    trajectory_path = Path(trajectory_path)
    if trajectory_path.stat().st_size == 0:
        return 0
    suffix = trajectory_path.suffix.lower()
    if suffix == ".dcd":
        with optional_dependency("mdanalysis", needed_for="counting trajectory frames"):
            from MDAnalysis.lib.formats.libdcd import DCDFile as reader
    elif suffix == ".xtc":
        with optional_dependency("mdanalysis", needed_for="counting trajectory frames"):
            from MDAnalysis.lib.formats.libmdaxdr import XTCFile as reader
    else:
        raise AnalysisError(f"Cannot count the frames of '{trajectory_path}': not an .xtc or .dcd file.")
    try:
        with reader(str(trajectory_path)) as handle:
            return len(handle)
    except OSError as exc:
        raise AnalysisError(
            f"The production trajectory '{trajectory_path}' could not be read ({exc}). It is "
            f"{trajectory_path.stat().st_size} bytes; a production that was interrupted while writing, "
            "or one shorter than 'protocol.trajectory_interval_ps', can leave a file like this.",
        ) from exc


def require_analysable_frames(trajectory_path: Path) -> int:
    """
    DD-356 (DN-036): refuse a production trajectory with fewer than `MIN_ANALYSIS_FRAMES` frames,
    naming the two settings that decide the count. Covers what the config-read refusal cannot:
    a workspace from before it, and a config built outside the loader. Returns the frame count.
    """

    trajectory_path = Path(trajectory_path)
    n_frames = count_trajectory_frames(trajectory_path)
    if n_frames >= MIN_ANALYSIS_FRAMES:
        return n_frames
    raise AnalysisError(
        f"The production trajectory '{trajectory_path}' has {n_frames} frame(s); analysis needs at "
        f"least {MIN_ANALYSIS_FRAMES}. The production stage completed but was shorter than two "
        "frame intervals.",
        (
            "Set 'protocol.production_length_ns' to at least twice 'protocol.trajectory_interval_ps' "
            "(both in the same unit), or shorten the interval, and run again in a fresh workspace: "
            "'resume' reuses the completed production stage and would stop here again."
        ),
        expected=(
            f">= {MIN_ANALYSIS_FRAMES} frames, i.e. protocol.production_length_ns >= "
            f"{MIN_ANALYSIS_FRAMES} x protocol.trajectory_interval_ps"
        ),
        found=f"{n_frames} frame(s) in '{trajectory_path.name}'",
    )


def run_gmx_command(gmx: str, args: list[str], *, cwd: Path, timeout: Optional[float], input_text: str = "") -> str:
    try:
        result = subprocess.run(
            [gmx, *args], cwd=cwd, input=input_text,
            capture_output=True, text=True, encoding="utf-8", errors="replace",
            timeout=timeout, check=False,
        )
    except subprocess.TimeoutExpired as exc:
        raise AnalysisError(f"'{gmx} {' '.join(args)}' timed out after {timeout}s.") from exc
    except OSError as exc:
        raise AnalysisError(f"Could not execute '{gmx} {' '.join(args)}': {exc}") from exc

    if result.returncode != 0:
        raise AnalysisError(
            f"'{gmx} {' '.join(args)}' exited {result.returncode}.\n"
            f"stdout:\n{result.stdout[-3000:]}\nstderr:\n{result.stderr[-3000:]}",
        )
    return result.stdout + result.stderr


def list_ndx_groups(
    gmx: str, tpr_path: Path, ndx_path: Optional[Path], workspace: Path, timeout: Optional[float],
) -> dict[str, int]:
    """
    Real `gmx make_ndx` listing pass (no edits, just 'q') -- parses the
    real group-listing text `make_ndx` prints (never assumed/hardcoded
    group numbers, since a fresh receptor/ligand/ion composition
    renumbers every group). Passing `ndx_path` (an already-saved index
    file) makes any previously created custom groups visible too.
    """

    scratch_ndx = workspace / "_ndx_listing.ndx"
    args = ["make_ndx", "-f", str(tpr_path), "-o", str(scratch_ndx)]
    if ndx_path is not None:
        args += ["-n", str(ndx_path)]

    output = run_gmx_command(gmx, args, cwd=workspace, timeout=timeout, input_text="q\n")

    groups: dict[str, int] = {}
    for match in _NDX_GROUP_LINE_RE.finditer(output):
        number, name = int(match.group(1)), match.group(2)
        groups[name] = number
    if not groups:
        raise AnalysisError(
            f"'gmx make_ndx' produced no parseable group listing for "
            f"'{tpr_path}'.",
        )
    return groups


def _chain_residue_counts(receptor_path: Optional[Path]) -> Optional[tuple[tuple[str, int], ...]]:
    """
    DD-238. The receptor's chain composition as ordinal residue counts,
    read from the receptor PDB the preparation was actually run on.

    Returns `None` -- never a guess -- whenever the composition cannot be
    established with certainty:

    * no `receptor_path` recorded (an OpenMM preparation, or a
      `PreparedSystem` built without going through
      `PreparationEngine.prepare()`/`prepare_apo()`);
    * the path does not exist or cannot be read;
    * the file carries no `ATOM` records;
    * a chain ID appears in more than one non-contiguous block. The
      trajectory's residue order is the topology's order, so a
      re-entrant chain ID would make a positional mapping ambiguous,
      and an ambiguous answer is worse than no answer.

    Only `ATOM` records are counted. `PreparationEngine` documents its
    receptor input as "already a clean, protein-only PDB (no
    crystallographic waters/heteroatoms/co-crystallized ligand)", and
    the analysis trajectory is itself protein+ligand-only, so a
    receptor's `HETATM` records are not part of the analysed protein
    and must not shift the counts.

    Residues are identified by `(resseq, icode)` so insertion codes do
    not inflate a chain's count.
    """

    if receptor_path is None:
        return None

    try:
        text = Path(receptor_path).read_text(encoding="utf-8", errors="ignore")
    except OSError:
        return None

    blocks: list[list] = []          # [[chain, residue_count], ...] in file order
    previous: Optional[tuple[str, str, str]] = None
    for line in text.splitlines():
        if not line.startswith("ATOM"):
            continue
        chain = line[21:22].strip()
        residue = (line[22:27].strip(), line[26:27])
        if previous is not None and (chain, *residue) == previous:
            continue
        if previous is None or chain != previous[0]:
            blocks.append([chain, 0])
        blocks[-1][1] += 1
        previous = (chain, *residue)

    if not blocks:
        return None

    seen: set[str] = set()
    for chain, _ in blocks:
        if chain in seen:
            # Re-entrant chain ID -- a positional mapping would be
            # ambiguous. Refuse rather than guess.
            return None
        seen.add(chain)

    return tuple((chain, count) for chain, count in blocks)


def prepare_trajectory(
    prepared_system: PreparedSystem,
    simulation_run: SimulationRun,
    workspace: Path,
    *,
    gmx_bin: Optional[str] = None,
    timeout: Optional[float] = None,
    production_stage_name: str = _PRODUCTION_STAGE,
) -> PreparedTrajectory:
    """
    Locates the real production-stage `.tpr`/`.xtc` `SimulationEngine`
    wrote (same `<deffnm>.<ext>` naming convention `simulation_engine.py`
    itself relies on -- `SimulationRun` does not separately track the
    `.xtc` path), resolves the ligand's real residue name, and produces
    a PBC-whole, protein+ligand-only `PreparedTrajectory`.

    Raises `AnalysisError` if the production stage never completed, or
    completed without ever writing a trajectory (no `trajectory_interval_ps`
    was configured in the `ExecutionPlan` that produced this run --
    DD-068's own real, confirmed prerequisite gap, fixed in
    `execution_policy.py`/`mdp_generator.py`, but still something a
    caller can genuinely omit).

    `production_stage_name` defaults to v1's own literal `"production"`
    -- every v1 call site is untouched and behaves byte-identically.
    DD-153/DD-157: a Protocol v2 run's production stage is named
    `"production_v2"` (never reused as `"production"` -- that renaming
    is what keeps v1's own `protocol_identity.py` from false-positively
    reading a v2 run as v1), so `md_run_orchestrator.py` passes that
    explicitly for a v2 run. Found and fixed live: DD-151's first real
    v2 run completed all 8 MD stages successfully and then failed at
    the analysis stage with this exact `AnalysisError`, since nothing
    in the original v2 implementation had touched this module at all.
    """

    if simulation_run.stage_status.get(production_stage_name) != "completed":
        raise AnalysisError(
            f"Cannot analyze a trajectory: the {production_stage_name!r} stage did "
            f"not complete (status: "
            f"{simulation_run.stage_status.get(production_stage_name)!r}).",
        )
    if simulation_run.authoritative_state is None:
        raise AnalysisError("SimulationRun has no authoritative_state to locate output files from.")

    sim_dir = simulation_run.authoritative_state.coordinate_path.parent
    tpr_path = sim_dir / f"{production_stage_name}.tpr"
    xtc_path = sim_dir / f"{production_stage_name}.xtc"

    if not xtc_path.exists():
        raise AnalysisError(
            f"No production trajectory found at '{xtc_path}', though the "
            f"{production_stage_name!r} stage is recorded as completed. Either the file "
            "was removed or moved after the run (check the workspace; a resume "
            "trusts the stage record and does not re-check its files), or the "
            "run wrote none, which needs 'trajectory_interval_ps' in its "
            "ExecutionPlan settings (see execution_policy.py).",
        )
    if not tpr_path.exists():
        raise AnalysisError(f"No production '.tpr' found at '{tpr_path}'.")
    # DD-356: before any `trjconv` pass. GROMACS also writes step 0, so a production shorter than
    # one interval leaves a one-frame `.xtc` holding only the starting structure; it used to be
    # analysed and, without the covariance analyses, reported RMSF 0.0 everywhere with exit 0.
    require_analysable_frames(xtc_path)

    try:
        gmx = resolve_binary("gmx", override=gmx_bin)
    except DockingRunnerError as exc:
        raise AnalysisError(str(exc)) from exc

    workspace = Path(workspace)
    workspace.mkdir(parents=True, exist_ok=True)

    base_groups = list_ndx_groups(gmx, tpr_path, None, workspace, timeout)
    if "Protein" not in base_groups:
        raise AnalysisError(f"'gmx make_ndx' reported no 'Protein' group for '{tpr_path}'.")
    protein_num = base_groups["Protein"]

    if not prepared_system.has_ligand:
        # DD-070: apo (protein-only) system -- no ligand group to look
        # up or merge with; `trjconv` runs directly against the real
        # `Protein` group. Verified for real (manual, before this
        # branch was written): `gmx make_ndx`/`trjconv` need no `-n`
        # index-file argument at all here -- `Protein` is one of the
        # standard groups every `gmx make_ndx` listing already offers.
        ndx_path = None
        centering_group_num = protein_num
        ligand_residue_name = None
        ligand_selection = None
        # `Protein` is the first molecule of every topology, so the first
        # N atoms of the full system ARE the clustered trajectory's atoms
        # and the full run input still describes them.
        whole_tpr = tpr_path
        whole_ndx_args: list[str] = []
        whole_stdin = f"{centering_group_num}\n{centering_group_num}\n"
    else:
        ligand_residue_name = extract_ligand_residue_name(
            prepared_system.provenance.ligand_topology.itp_path,
        )
        if ligand_residue_name not in base_groups:
            raise AnalysisError(
                f"'gmx make_ndx' reported no group named "
                f"{ligand_residue_name!r} (the ligand's own residue name, "
                f"from '{prepared_system.provenance.ligand_topology.itp_path}') "
                f"for '{tpr_path}'. Groups found: {sorted(base_groups)}.",
            )
        ligand_num = base_groups[ligand_residue_name]

        merged_ndx = workspace / "complex.ndx"
        run_gmx_command(
            gmx,
            ["make_ndx", "-f", str(tpr_path), "-o", str(merged_ndx)],
            cwd=workspace, timeout=timeout,
            input_text=f"{protein_num} | {ligand_num}\nq\n",
        )

        merged_groups = list_ndx_groups(gmx, tpr_path, merged_ndx, workspace, timeout)
        ndx_path = merged_ndx
        centering_group_num = max(merged_groups.values())
        ligand_selection = f"resname {ligand_residue_name}"

        # DD-437. The clustering pass writes ONLY this group's atoms, but
        # the passes after it used to hand `trjconv` the full-system `.tpr`
        # and this index, whose numbers count the full system. That agrees
        # only when the group is the first N atoms of the system. A
        # preserved metal ion sits between the protein and the ligand in
        # the topology (`Protein`, `Ion`, `ligand`, solvent), so the
        # ligand's numbers ran past the end of the 4624-atom trajectory
        # and `trjconv` aborted after a complete simulation. A run input
        # cut to exactly this group's atoms makes `-s`, `-f` and the
        # selection describe the same atoms whatever the molecule order.
        whole_tpr = workspace / "complex.tpr"
        run_gmx_command(
            gmx,
            [
                "convert-tpr", "-s", str(tpr_path), "-n", str(merged_ndx),
                "-o", str(whole_tpr),
            ],
            cwd=workspace, timeout=timeout,
            input_text=f"{centering_group_num}\n",
        )
        whole_ndx_args = []
        # Group 0 is `System`, which in the cut run input IS the group.
        whole_stdin = "0\n0\n"

    whole_xtc = workspace / "whole.xtc"
    whole_gro = workspace / "whole.gro"
    clustered_xtc = workspace / "clustered.xtc"
    trjconv_stdin = f"{centering_group_num}\n{centering_group_num}\n"
    ndx_args = ["-n", str(ndx_path)] if ndx_path is not None else []

    # DD-223: cluster BEFORE making molecules whole.
    #
    # `-pbc mol` makes each MOLECULE whole individually. It does not put
    # separate molecules in a common periodic image, and the analysed
    # group is never one molecule -- a complex is protein + ligand, and a
    # multi-chain receptor adds one per chain. So when the group diffuses
    # across a box face, `-pbc mol` faithfully reassembles each piece in
    # its own image and hands the analyzers a complex that is spatially
    # torn apart while looking like ordinary output.
    #
    # Measured on a real 25 ns UOX trajectory (2501 frames, 11.480 nm
    # box): 148 frames had a backbone extent of 15.06-16.58 nm -- larger
    # than the box, which is impossible for one connected object -- while
    # the other 2353 sat at 6.58-8.48 nm. Backbone RMSD in those frames
    # read 1.5489 +/- 1.9118 nm against 0.294 nm either side of them.
    # After this clustering pass: extent max 7.451 nm, zero frames over
    # the box, RMSD 0.3098 +/- 0.0249 nm, matching its neighbours.
    #
    # `-pbc cluster` places the group's molecules in the image that keeps
    # them mutually closest, which is exactly the property `-pbc mol`
    # lacks. It runs unconditionally rather than only for complexes: a
    # single-chain apo receptor does not need it, but a multi-chain one
    # does, and deciding that from the topology is more failure modes
    # than simply always clustering.
    run_gmx_command(
        gmx,
        [
            "trjconv", "-s", str(tpr_path), "-f", str(xtc_path),
            *ndx_args, "-pbc", "cluster",
            "-o", str(clustered_xtc),
        ],
        cwd=workspace, timeout=timeout, input_text=trjconv_stdin,
    )

    # `-ur compact` keeps the centred unit cell compact. Both outputs are
    # derived from the CLUSTERED trajectory, so the reference structure
    # and the frames it is compared against cannot disagree about which
    # image the complex occupies.
    # Clear any stale MDAnalysis offset caches before and after overwriting
    # `whole.xtc` so an analysis interrupted while indexing cannot poison resume.
    clear_stale_xtc_offsets(whole_xtc)
    run_gmx_command(
        gmx,
        [
            "trjconv", "-s", str(whole_tpr), "-f", str(clustered_xtc),
            *whole_ndx_args, "-pbc", "mol", "-ur", "compact", "-center",
            "-o", str(whole_xtc),
        ],
        cwd=workspace, timeout=timeout, input_text=whole_stdin,
    )
    clear_stale_xtc_offsets(whole_xtc)
    run_gmx_command(
        gmx,
        [
            "trjconv", "-s", str(whole_tpr), "-f", str(clustered_xtc),
            *whole_ndx_args, "-pbc", "mol", "-ur", "compact", "-center",
            "-dump", "0", "-o", str(whole_gro),
        ],
        cwd=workspace, timeout=timeout, input_text=whole_stdin,
    )

    # Real atom count for the merged group -- read directly from the
    # written structure file's own header (`.gro` line 2).
    n_atoms = int(whole_gro.read_text(encoding="utf-8").splitlines()[1].strip())

    # DD-238. The `.gro` this function just wrote carries no chain field
    # -- every atom lands in one segment, and any consumer that writes
    # it back out as a PDB gets a single placeholder chain. Recover the
    # real composition from the receptor the preparation was run on.
    # `getattr` rather than attribute access: `PreparedSystem` fixtures
    # that never went through `PreparationEngine` (e.g. this module's
    # own unit tests) carry a minimal provenance namespace with no
    # `receptor_source_path` at all, and that is a legitimate "unknown".
    chain_residue_counts = _chain_residue_counts(
        getattr(prepared_system.provenance, "receptor_source_path", None),
    )

    return PreparedTrajectory(
        structure_path=whole_gro,
        trajectory_path=whole_xtc,
        ligand_residue_name=ligand_residue_name,
        protein_selection="protein",
        ligand_selection=ligand_selection,
        n_atoms=n_atoms,
        chain_residue_counts=chain_residue_counts,
    )


@dataclass(frozen=True)
class PreparedWaterTrajectory:
    """
    DD-224: a solvent-RETAINING companion to `PreparedTrajectory`.

    Separate from `PreparedTrajectory` on purpose. The solute-only
    trajectory is what every existing analyzer wants, and retaining
    solvent in it would make each of them read a far larger file for no
    benefit. This one is built only when a water capability is actually
    requested, so the default cost of the analysis layer is unchanged.
    """

    structure_path: Path
    trajectory_path: Path
    n_atoms: int
    water_selection: str


def prepare_water_trajectory(
    tpr_path: Path,
    xtc_path: Path,
    workspace: Path,
    *,
    ligand_residue_name: Optional[str] = None,
    gmx_bin: Optional[str] = None,
    timeout: Optional[float] = None,
) -> PreparedWaterTrajectory:
    """
    Build a PBC-corrected trajectory that still contains water.

    DD-224. A structured-water site cannot be measured from the standard
    prepared trajectory, because that trajectory strips solvent as part
    of the very `trjconv` call that makes it whole.

    Two properties matter and are easy to get wrong:

    * **The PBC correction is inherited, not reimplemented.** This uses
      DD-223's `-pbc cluster` -> `-pbc mol -ur compact -center` sequence.
      A second, independent PBC implementation would be a second thing to
      get wrong, and the two could silently disagree about which image
      the complex occupies.
    * **Clustering runs on the SOLUTE, output includes water.**
      `trjconv` takes different groups for clustering and for output, so
      the expensive, meaningless act of clustering thousands of bulk
      waters is avoided while the waters still reach the analyzer. The
      solute is what must be made contiguous; the solvent simply follows
      the box.
    """
    gmx = resolve_binary("gmx", override=gmx_bin)
    workspace = Path(workspace)
    workspace.mkdir(parents=True, exist_ok=True)

    base_ndx = workspace / "water_base.ndx"
    run_gmx_command(
        gmx, ["make_ndx", "-f", str(tpr_path), "-o", str(base_ndx)],
        cwd=workspace, timeout=timeout, input_text="q\n",
    )
    groups = list_ndx_groups(gmx, tpr_path, base_ndx, workspace, timeout)

    if "Protein" not in groups:
        raise AnalysisError(
            f"'gmx make_ndx' reported no 'Protein' group for '{tpr_path}'. "
            f"Groups found: {sorted(groups)}.",
        )
    water_group = next((g for g in ("SOL", "Water") if g in groups), None)
    if water_group is None:
        raise AnalysisError(
            "no 'SOL'/'Water' group exists in this system, so there is no "
            "solvent to analyse. A water-site capability cannot be run "
            "against a system simulated without explicit solvent.",
        )

    solute_expr = str(groups["Protein"])
    if ligand_residue_name and ligand_residue_name in groups:
        solute_expr = f"{groups['Protein']} | {groups[ligand_residue_name]}"

    merged_ndx = workspace / "water_complex.ndx"
    run_gmx_command(
        gmx, ["make_ndx", "-f", str(tpr_path), "-o", str(merged_ndx)],
        cwd=workspace, timeout=timeout,
        # first the solute group (clustering target), then solute+water
        # (output group) -- both written into one index file.
        input_text=f"{solute_expr}\n{solute_expr} | {groups[water_group]}\nq\n",
    )
    merged = list_ndx_groups(gmx, tpr_path, merged_ndx, workspace, timeout)
    ordered = sorted(merged.values())
    solute_num, output_num = ordered[-2], ordered[-1]

    clustered = workspace / "water_clustered.xtc"
    whole_xtc = workspace / "water_whole.xtc"
    whole_gro = workspace / "water_whole.gro"

    # cluster group = solute; output group = the WHOLE system (group 0).
    #
    # DD-437. This used to write only solute + water. The passes below
    # use the full-system `.tpr` and `merged_ndx`, whose numbers count the
    # full system, so they agree with a solute + water file only when
    # those atoms are the first N of the system. A preserved metal ion
    # sits between the protein and the ligand, which broke that and made
    # `trjconv` abort. Writing every atom keeps `-s`, `-f` and `-n` on
    # one numbering; the passes below still select solute + water for the
    # output, so `water_whole.*` is unchanged. The extra atoms are the
    # ions, since the file already carries all the water.
    run_gmx_command(
        gmx,
        ["trjconv", "-s", str(tpr_path), "-f", str(xtc_path),
         "-n", str(merged_ndx), "-pbc", "cluster", "-o", str(clustered)],
        cwd=workspace, timeout=timeout,
        input_text=f"{solute_num}\n0\n",
    )
    clear_stale_xtc_offsets(whole_xtc)
    for out, extra in ((whole_xtc, []), (whole_gro, ["-dump", "0"])):
        run_gmx_command(
            gmx,
            ["trjconv", "-s", str(tpr_path), "-f", str(clustered),
             "-n", str(merged_ndx), "-pbc", "mol", "-ur", "compact",
             "-center", *extra, "-o", str(out)],
            cwd=workspace, timeout=timeout,
            input_text=f"{solute_num}\n{output_num}\n",
        )
    clear_stale_xtc_offsets(whole_xtc)

    n_atoms = int(whole_gro.read_text(encoding="utf-8").splitlines()[1].strip())
    return PreparedWaterTrajectory(
        structure_path=whole_gro,
        trajectory_path=whole_xtc,
        n_atoms=n_atoms,
        water_selection="resname SOL HOH WAT TIP3",
    )
