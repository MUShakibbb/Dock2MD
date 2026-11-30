"""
preparation_engine.py

DD-065: `PreparationEngine`, the first real consumer of
`ParameterizationBackend`'s two implemented conformers (`ACPYPEBackend`,
DD-064A-R; `CGenFFBackend`, DD-064D). Built manual-first: the complete
receptor + ligand -> merge -> box -> solvate -> genion -> grompp
pipeline was run by hand for BOTH backends, against a real receptor
(`Final_receptor.pdb`, 542 residues) and the real, canonical CID 3152
ligand -- reconstructed as a real docked-pose molecule from
`test_md_3152/3152_pose1_complex.pdb`'s actual `LIG` HETATM block
(bond orders assigned from the CID 3152 SDF fixture as template) --
before a line of this module was written. See `topology_merge.py`'s
module docstring for the two real findings that verification produced
(the ligand-coordinate problem, and the `#include`-anchoring
fragility).

Backend neutrality, confirmed by implementation, not merely intended
by design: `PreparationEngine.prepare()` never branches on
`backend_identity` or on which `ParameterizationBackend` produced its
`GromacsLigandTopology` input. The one axis it DOES branch on --
`force_field_family` -- is a real, frozen, existing field on
`NativeLigandParameters` (nested inside `GromacsLigandTopology`), not
a Dock2MD-invented backend-identity check, and the branch is a single
dictionary lookup (`force_field_policy.get_receptor_policy`), not
scattered conditional logic.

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
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional, Union

from .docking_runner import resolve_binary
from .exceptions import DockingRunnerError, PreparationError
from .force_field_policy import get_receptor_policy
from .parameterization_backend import GromacsLigandTopology, NativeLigandParameters
from .receptor_gaps import refuse_chain_gaps
from .solvation import (
    SolvationConfig,
    build_box,
    ensure_gro,
    neutralize,
    resolve_solvation_config,
    solvate,
    validate_with_grompp,
)
from .topology_merge import (
    extract_moleculetype_name,
    inject_ligand_coordinates,
    merge_coordinates,
    merge_topology,
)

#
# DD-069: real, confirmed generalization gap found by using a genuine
# single-chain receptor (PDB 3HTB) for the first time -- `gmx pdb2gmx`
# only prints "Total charge in system X e" when combining MULTIPLE
# chains (one plain "Total charge X e" per chain, then one final
# aggregate "... in system" line). A single-chain receptor never
# prints the "in system" variant at all, only the one plain line.
# Matches both phrasings; `findall` + take the LAST match is correct
# for both cases -- the "in system" aggregate, when present, is always
# printed last (after every per-chain line), and for a single chain
# there is exactly one match to begin with.
#
_TOTAL_CHARGE_RE = re.compile(r"Total charge(?: in system)?\s+([\-\d.]+)\s*e")

logger = logging.getLogger(__name__)

#
# DD-123: `pdb2gmx`'s own automatic (non-`-ter`) terminus selection
# picks a terminus-database entry by matching its NAME exactly against
# the residue name (e.g. "MET" + "1"/"2"), regardless of which .n.tdb/
# .c.tdb file in the force-field directory actually defines it -- it
# does not know or care whether that entry is a genuine protein-
# terminus patch. The real `charmm36-feb2026_cgenff-5.0.ff` port (used
# by both "CGenFF" and "CHARMM" families here) bundles CGenFF's own
# small-molecule terminal patches alongside the protein ones --
# `ethers.n.tdb`'s `[ MET1 ]` / `ethers.c.tdb`'s `[ MET2 ]`
# ("append terminal methyl group adjacent to CH2", nothing to do with
# the amino acid) happen to collide with residue name "MET" and
# silently win over the correct, standard protein terminus. Confirmed
# via a real `gmx pdb2gmx` run against VAL-007's own CHARMM-GUI
# receptor (`docs/DESIGN_DECISIONS.md` DD-119/DD-123): this affects ANY
# protein starting with Met -- the near-universal translation-initiator
# residue -- not a CHARMM-GUI-specific defect as DD-119 originally
# hypothesized. GROMACS-bundled `amber14sb.ff` (GAFF2/OpenFF) has no
# such collision (checked directly against its own .n.tdb/.c.tdb
# files), so this is scoped to the CHARMM/CGenFF-port families only.
#
# Fix: never trust automatic selection for these families. Probe
# `pdb2gmx -ter`'s own printed menu first (a throwaway run -- its
# topology output is discarded, only the menu text is read), then
# re-run for real with an explicit choice from this curated priority
# list. Residue-specific overrides genuinely required by CHARMM36
# (Gly's distinct `GLY-NH3+`; Pro's ring nitrogen `PRO-NH2+`, which
# cannot take a third hydrogen the way a plain primary amine can) are
# preferred FIRST, falling back to the plain, standard `NH3+`/`COO-` --
# never blindly picking index 0, and never silently accepting an
# option whose name is not on this list (an honest, structured
# `PreparationError` instead, naming every option that WAS offered).
_CHARMM_PORT_FF_FAMILIES = frozenset({"CGenFF", "CHARMM"})
_N_TERMINUS_PRIORITY = ("GLY-NH3+", "PRO-NH2+", "NH3+", "GLY-NH2", "NH2", "None")
_C_TERMINUS_PRIORITY = ("COO-", "COOH", "CT2", "CT1", "None")
# Generous upper bound on how many terminus prompts a real receptor
# could ever produce (2 per chain) -- excess stdin lines are simply
# never read by `pdb2gmx`, never an error.
_MAX_TERMINUS_PROMPTS = 100

_TERMINUS_HEADER_RE = re.compile(r"^Select (start|end) terminus type for (\S+)\s*$")
_TERMINUS_OPTION_RE = re.compile(r"^\s*(\d+):\s*(\S+)\s*$")


def _parse_terminus_menus(pdb2gmx_stdout: str) -> list[dict]:
    """
    Extracts every "Select start/end terminus type for X" menu
    `pdb2gmx -ter` printed, in the exact order printed -- a second,
    real invocation with `-ter` processes the same receptor in the
    same deterministic order, so an answer list built from this parse
    applies unchanged to that real run.
    """

    menus: list[dict] = []
    lines = pdb2gmx_stdout.splitlines()
    i = 0
    while i < len(lines):
        header = _TERMINUS_HEADER_RE.match(lines[i])
        if header is None:
            i += 1
            continue
        kind, label = header.groups()
        i += 1
        options: list[tuple[int, str]] = []
        while i < len(lines):
            option = _TERMINUS_OPTION_RE.match(lines[i])
            if option is None:
                break
            options.append((int(option.group(1)), option.group(2)))
            i += 1
        menus.append({"kind": kind, "label": label, "options": options})
    return menus


def _choose_terminus_index(menu: dict) -> int:
    priority = _N_TERMINUS_PRIORITY if menu["kind"] == "start" else _C_TERMINUS_PRIORITY
    by_name = {name: idx for idx, name in menu["options"]}
    for name in priority:
        if name in by_name:
            logger.info(
                "Terminus auto-selection for %s: chose '%s' (this force field's own standard "
                "patch, not necessarily pdb2gmx's own default choice -- see DD-123).",
                menu["label"], name,
            )
            return by_name[name]
    raise PreparationError(
        f"None of this force field's standard terminus patches were offered for '{menu['label']}'.",
        expected=f"one of {list((_N_TERMINUS_PRIORITY if menu['kind'] == 'start' else _C_TERMINUS_PRIORITY))}",
        found=f"available options: {[name for _, name in menu['options']]}",
        fix_suggestion=(
            "This residue's terminus has no standard patch in this force field's own terminus "
            "database -- there is no explicit override for this yet; investigate the "
            "receptor's own terminal residue (DD-123)."
        ),
    )


def _extract_gmx_fatal_error(stderr: str) -> Optional[str]:
    """Extract the GROMACS `Fatal error:` block from `stderr` as a single concise line."""

    lines = stderr.splitlines()
    for idx, raw_line in enumerate(lines):
        stripped = raw_line.strip()
        if stripped.lower().startswith("fatal error:"):
            collected: list[str] = []
            inline = stripped[len("fatal error:") :].strip()
            if inline:
                collected.append(inline)
            for follow in lines[idx + 1 :]:
                f_strip = follow.strip()
                if not f_strip:
                    if collected:
                        break
                    continue
                if f_strip.startswith("---") or f_strip.lower().startswith("for more information"):
                    break
                collected.append(f_strip)
                if len(collected) >= 8:
                    break
            return " ".join(collected) if collected else None
    return None


def _pdb2gmx_failure_error(
    returncode: int, stdout: str, stderr: str, *, context: str = "gmx pdb2gmx",
) -> PreparationError:
    fatal_summary = _extract_gmx_fatal_error(stderr)
    if fatal_summary is None:
        return PreparationError(
            f"{context} exited {returncode}.\n"
            f"stdout:\n{stdout}\nstderr:\n{stderr}",
        )
    fix_suggestion: Optional[str] = None
    lowered = fatal_summary.lower()
    if "not found in" in lowered or "missing" in lowered or "incomplete" in lowered:
        fix_suggestion = (
            "Repair missing receptor heavy atoms or correct residue/atom naming upstream "
            "before MD preparation (Dock2MD never silently invents missing receptor atoms)."
        )
    return PreparationError(
        f"{context} exited {returncode}: {fatal_summary}\n"
        f"stdout:\n{stdout}\nstderr:\n{stderr}",
        fix_suggestion=fix_suggestion,
    )


def _select_charmm_termini(gmx: str, receptor_path: Path, ff_arg: str, water_model: str, workspace: Path, timeout: float) -> list[int]:
    """
    DD-123's own two-pass safety mechanism -- see this module's
    `_CHARMM_PORT_FF_FAMILIES` docstring for why. The probe run's own
    exit code/output files are never used for anything but this parse;
    `_prepare_receptor` re-runs `pdb2gmx` for real immediately after,
    for the actual topology it uses.
    """

    probe_stdin = "0\n" * _MAX_TERMINUS_PROMPTS
    probe_gro = workspace / "_dd123_probe.gro"
    probe_top = workspace / "_dd123_probe.top"
    probe_cmd = [
        gmx, "pdb2gmx", "-f", str(receptor_path), "-o", str(probe_gro),
        "-p", str(probe_top), "-ff", ff_arg, "-water", water_model,
        "-ignh", "-ter",
    ]
    try:
        probe = subprocess.run(
            probe_cmd, cwd=workspace, capture_output=True, text=True,
            encoding="utf-8", errors="replace",
            input=probe_stdin, timeout=timeout, check=False,
        )
    except subprocess.TimeoutExpired as exc:
        raise PreparationError(f"gmx pdb2gmx (DD-123 terminus probe) timed out after {timeout}s.") from exc
    except OSError as exc:
        raise PreparationError(f"Could not execute gmx pdb2gmx (DD-123 terminus probe): {exc}") from exc
    finally:
        # Throwaway output -- never a real prepared topology, never
        # left behind to be mistaken for one.
        probe_gro.unlink(missing_ok=True)
        probe_top.unlink(missing_ok=True)

    menus = _parse_terminus_menus(probe.stdout)
    if not menus:
        if probe.returncode != 0 and _extract_gmx_fatal_error(probe.stderr) is not None:
            raise _pdb2gmx_failure_error(
                probe.returncode, probe.stdout, probe.stderr,
                context="gmx pdb2gmx (DD-123 terminus probe)",
            )
        raise PreparationError(
            "gmx pdb2gmx (DD-123 terminus probe) printed no terminus menus at all -- cannot "
            "safely verify this force field's automatic terminus selection.",
            found=f"stdout:\n{probe.stdout}\nstderr:\n{probe.stderr}",
        )
    return [_choose_terminus_index(menu) for menu in menus]


def _solvation_provenance(solvation_config: SolvationConfig, water_model: str) -> dict:
    """
    The resolved solvation configuration, in the flat-dict shape
    `RunManifest`/`PROVENANCE.md` render -- `water_model` is included
    for reproducibility completeness even though it is not (yet) a
    user-configurable field of `SolvationConfig` itself (see that
    class's own docstring for why).
    """

    return {
        "box_type": solvation_config.box_type,
        "box_distance_nm": solvation_config.box_distance_nm,
        "water_model": water_model,
        "ion_concentration_m": solvation_config.ion_concentration_m,
        "ion_positive": solvation_config.ion_positive,
        "ion_negative": solvation_config.ion_negative,
    }

_DEFAULT_GROMPP_MDP = """\
integrator = steep
emtol = 1000.0
emstep = 0.01
nsteps = 50000
cutoff-scheme = Verlet
coulombtype = PME
rvdw = 1.2
rcoulomb = 1.2
rlist = 1.2
pbc = xyz
"""


@dataclass(frozen=True, slots=True)
class PreparationProvenance:
    """
    The structured half of `PreparedSystem.provenance` -- nests the
    full `GromacsLigandTopology` (which itself nests
    `NativeLigandParameters`) rather than flattening or stringifying
    it, the same "one shared type per kind, full chain traceable"
    precedent `GromacsLigandTopology` itself already follows for
    `NativeLigandParameters` (DD-063B Invariant 3).

    DD-070: `ligand_topology` is `None` for a protein-only (apo)
    `PreparedSystem` -- `PreparedSystem.has_ligand` is the one derived
    fact every downstream layer (`trajectory_preparation.py`,
    `structural_analysis.py`, `analysis_engine.py`, `analysis_report.py`)
    branches on; none of them import or inspect the MD config's own
    `mode` field.

    DD-088/Phase D.4: also accepts a bare `NativeLigandParameters` --
    `OpenMMPreparationBackend.prepare` (via `SystemGenerator`) never
    performs GROMACS's own `to_gromacs_topology()` export, so it has no
    real `GromacsLigandTopology` to construct. Widened here (not a new
    type) specifically so `PreparedSystem.has_ligand` stays honest for
    a real OpenMM complex-mode system -- leaving this `None` for a
    system that genuinely has a ligand would make that property lie.
    """

    ligand_topology: Optional[Union[GromacsLigandTopology, NativeLigandParameters]]
    receptor_source_path: Path
    receptor_force_field: str
    ions_added: dict[str, int]
    gmx_version: str
    # {"box_type": ..., "box_distance_nm": ..., "water_model": ...,
    #  "ion_concentration_m": ..., "ion_positive": ..., "ion_negative": ...}
    # -- the resolved SolvationConfig actually used (user-declared or
    # solvation.py's own documented default alike), plus the fixed,
    # currently-not-user-configurable water model (see SolvationConfig's
    # own docstring for why). `None` only for a `PreparedSystem` built
    # without going through `PreparationEngine.prepare()`/`prepare_apo()`
    # (e.g. a test fixture) -- every real run populates this.
    resolved_solvation: Optional[dict] = None


@dataclass(frozen=True, slots=True)
class PreparedSystem:
    """
    The frozen, immutable output of `PreparationEngine` (DD-063E) --
    authored exactly once, never mutated downstream (the same
    discipline `NativeLigandParameters`/`GromacsLigandTopology`/
    `ComplexWriter`'s finished chemistry already follow). References
    real files on disk; never duplicates their contents.
    """

    topology_path: Path
    coordinate_path: Path
    force_field_family: str
    water_model: str
    declared_net_charge: float
    actual_net_charge: float
    provenance: PreparationProvenance

    @property
    def has_ligand(self) -> bool:
        """
        DD-070: the one source of truth for "does this system have a
        ligand" -- a plain derived bool, not a speculative `system_type`
        enum, since apo/complex are the only two real states this
        checkpoint implements (protein-protein/protein-DNA/multi-ligand
        systems are explicitly out of scope; a future checkpoint that
        actually implements one can widen this without reshaping the
        `if prepared_system.has_ligand` call sites this property feeds).
        """

        return self.provenance.ligand_topology is not None


def _resolve_gmx(gmx_bin: Optional[str]) -> str:
    try:
        return resolve_binary("gmx", override=gmx_bin)
    except DockingRunnerError as exc:
        raise PreparationError(str(exc)) from exc


def gmx_version(gmx_bin: str, timeout: Optional[float]) -> str:
    """GROMACS version for the provenance record; "unknown" plus a logged reason if it cannot be read."""

    try:
        result = subprocess.run(
            [gmx_bin, "--version"], capture_output=True, text=True,
            encoding="utf-8", errors="replace",
            timeout=timeout, check=False,
        )
    except subprocess.TimeoutExpired:
        logger.warning(
            "GROMACS version not recorded (recorded as 'unknown'): '%s --version' "
            "did not finish within %s s.", gmx_bin, timeout,
        )
        return "unknown"
    except OSError as exc:
        logger.warning(
            "GROMACS version not recorded (recorded as 'unknown'): could not run "
            "'%s --version': %s.", gmx_bin, exc,
        )
        return "unknown"
    for line in result.stdout.splitlines():
        if line.strip().startswith("GROMACS version"):
            return line.split(":", 1)[-1].strip()
    logger.warning(
        "GROMACS version not recorded (recorded as 'unknown'): '%s --version' exited %s "
        "and printed no 'GROMACS version' line. Check that this is a GROMACS binary "
        "and that its libraries load.", gmx_bin, result.returncode,
    )
    return "unknown"



class PreparationEngine:
    """
    Orchestrates; GROMACS performs preparation (`pdb2gmx`/`editconf`/
    `solvate`/`genion`/`grompp`, all real subprocess calls, nothing
    reimplemented). Scope, stated explicitly rather than silently
    assumed: `receptor_path` must already be a clean, protein-only PDB
    (no crystallographic waters/heteroatoms/co-crystallized ligand) --
    that cleaning step is out of scope for this checkpoint;
    `receptor_ligand_extraction.py`'s own real functions serve a
    different purpose (removing a co-crystallized ligand for docking-
    box detection) and were confirmed, by direct inspection, not to be
    a general MD-receptor-cleaning utility this engine could reuse.
    """

    def __init__(
        self, *,
        gmx_bin: Optional[str] = None,
        timeout: Optional[float] = None,
        ff_dir_overrides: Optional[dict[str, Path]] = None,
    ):
        """
        `ff_dir_overrides` maps `force_field_family` -> a real, local
        force-field directory (e.g. `{"CGenFF": Path("/path/to/
        charmm36-feb2026_cgenff-5.0.ff")}`) -- generic over any current
        or future family requiring one, so this class never needs a
        family-name string literal of its own; that knowledge stays in
        `force_field_policy.py` alone.
        """

        self.gmx_bin = gmx_bin
        self.timeout = timeout
        self.ff_dir_overrides = dict(ff_dir_overrides) if ff_dir_overrides else {}

    def prepare(
        self,
        receptor_path: Path,
        ligand_topology: GromacsLigandTopology,
        docked_ligand_mol: Any,
        workspace: Path,
        *,
        solvation_config: Optional[SolvationConfig] = None,
    ) -> PreparedSystem:
        """
        `solvation_config` defaults to `None`, resolved here to
        `resolve_solvation_config(None)` -- `solvation.py`'s own exact
        prior hardcoded defaults, byte-for-byte, so every pre-existing
        caller (including every real/integration test that predates
        solvation configurability) is unaffected.
        """

        workspace = Path(workspace)
        workspace.mkdir(parents=True, exist_ok=True)
        gmx = _resolve_gmx(self.gmx_bin)
        solvation_config = solvation_config or resolve_solvation_config(None)

        force_field_family = ligand_topology.native_parameters.force_field_family
        policy = get_receptor_policy(
            force_field_family,
            ff_dir_override=self.ff_dir_overrides.get(force_field_family),
        )

        receptor_top, receptor_gro, receptor_charge = self._prepare_receptor(
            gmx, receptor_path, workspace, policy, force_field_family,
        )

        docked_ligand_coord_path = inject_ligand_coordinates(
            ligand_topology, docked_ligand_mol, workspace,
        )
        # Normalizes ACPYPE's native .gro / CGenFF's native .pdb to one
        # common format before merging -- a real, confirmed file-layout
        # difference between backends (not a contract gap), resolved
        # by wrapping GROMACS's own format converter (see
        # `solvation.ensure_gro`'s docstring).
        docked_ligand_gro_path = ensure_gro(
            docked_ligand_coord_path, workspace, gmx_bin=gmx, timeout=self.timeout,
        )
        ligand_moleculetype = extract_moleculetype_name(ligand_topology.itp_path)

        ligand_prm = ligand_topology.itp_path.with_suffix(".prm")
        merged_top = merge_topology(
            receptor_top, ligand_topology.itp_path, ligand_moleculetype, workspace,
            ligand_prm=ligand_prm if ligand_prm.exists() else None,
        )
        merged_gro = merge_coordinates(receptor_gro, docked_ligand_gro_path, workspace)

        boxed = build_box(
            merged_gro, workspace, gmx_bin=gmx, timeout=self.timeout,
            distance_nm=solvation_config.box_distance_nm, box_type=solvation_config.box_type,
        )
        solvated = solvate(boxed, merged_top, workspace, gmx_bin=gmx, timeout=self.timeout)

        grompp_mdp = workspace / "prepare.mdp"
        grompp_mdp.write_text(_DEFAULT_GROMPP_MDP, encoding="utf-8")

        ionized = neutralize(
            solvated, merged_top, workspace, grompp_mdp=grompp_mdp,
            pname=solvation_config.ion_positive, nname=solvation_config.ion_negative,
            conc_m=solvation_config.ion_concentration_m,
            gmx_bin=gmx, timeout=self.timeout,
        )
        ions_added = self._count_ions(
            merged_top, positive=solvation_config.ion_positive, negative=solvation_config.ion_negative,
        )

        final_tpr = validate_with_grompp(
            ionized, merged_top, workspace, grompp_mdp=grompp_mdp,
            gmx_bin=gmx, timeout=self.timeout,
        )

        declared_net_charge = receptor_charge + ligand_topology.native_parameters.net_charge
        actual_net_charge = declared_net_charge + sum(
            (1.0 if ion == solvation_config.ion_positive else -1.0) * count
            for ion, count in ions_added.items()
        )

        provenance = PreparationProvenance(
            ligand_topology=ligand_topology,
            receptor_source_path=Path(receptor_path),
            receptor_force_field=policy.pdb2gmx_ff_name,
            ions_added=ions_added,
            gmx_version=gmx_version(gmx, self.timeout),
            resolved_solvation=_solvation_provenance(solvation_config, policy.water_model),
        )

        return PreparedSystem(
            topology_path=merged_top,
            coordinate_path=ionized,
            force_field_family=force_field_family,
            water_model=policy.water_model,
            declared_net_charge=declared_net_charge,
            actual_net_charge=actual_net_charge,
            provenance=provenance,
        )

    def prepare_apo(
        self,
        receptor_path: Path,
        force_field_family: str,
        workspace: Path,
        *,
        solvation_config: Optional[SolvationConfig] = None,
    ) -> PreparedSystem:
        """
        DD-070: the protein-only counterpart to `prepare()` -- receptor
        -> box -> solvate -> neutralize -> grompp, with no ligand merge
        step at all (`inject_ligand_coordinates`/`merge_topology`/
        `merge_coordinates` are never called). `force_field_family` is
        supplied directly here (there is no ligand topology to read it
        off), and is otherwise the same real value `get_receptor_policy`
        already accepts from `prepare()`'s ligand path -- GAFF2 and
        CGenFF both work identically; this method has no family-specific
        branch.

        Verified for real, manually, before this method was written: a
        full receptor-only `pdb2gmx` -> `editconf` -> `solvate` ->
        `grompp`+`genion` -> `grompp` -> em/nvt/npt/production ->
        protein-only `trjconv`/MDAnalysis pass against the real 3HTB
        receptor, confirming `solvation.py`'s functions need no
        modification to run directly on a receptor-only `.top`/`.gro`
        pair (they were already fully generic).
        """

        workspace = Path(workspace)
        workspace.mkdir(parents=True, exist_ok=True)
        gmx = _resolve_gmx(self.gmx_bin)
        solvation_config = solvation_config or resolve_solvation_config(None)

        policy = get_receptor_policy(
            force_field_family,
            ff_dir_override=self.ff_dir_overrides.get(force_field_family),
        )

        receptor_top, receptor_gro, receptor_charge = self._prepare_receptor(
            gmx, receptor_path, workspace, policy, force_field_family,
        )

        boxed = build_box(
            receptor_gro, workspace, gmx_bin=gmx, timeout=self.timeout,
            distance_nm=solvation_config.box_distance_nm, box_type=solvation_config.box_type,
        )
        solvated = solvate(boxed, receptor_top, workspace, gmx_bin=gmx, timeout=self.timeout)

        grompp_mdp = workspace / "prepare.mdp"
        grompp_mdp.write_text(_DEFAULT_GROMPP_MDP, encoding="utf-8")

        ionized = neutralize(
            solvated, receptor_top, workspace, grompp_mdp=grompp_mdp,
            pname=solvation_config.ion_positive, nname=solvation_config.ion_negative,
            conc_m=solvation_config.ion_concentration_m,
            gmx_bin=gmx, timeout=self.timeout,
        )
        ions_added = self._count_ions(
            receptor_top, positive=solvation_config.ion_positive, negative=solvation_config.ion_negative,
        )

        validate_with_grompp(
            ionized, receptor_top, workspace, grompp_mdp=grompp_mdp,
            gmx_bin=gmx, timeout=self.timeout,
        )

        declared_net_charge = receptor_charge
        actual_net_charge = declared_net_charge + sum(
            (1.0 if ion == solvation_config.ion_positive else -1.0) * count
            for ion, count in ions_added.items()
        )

        provenance = PreparationProvenance(
            ligand_topology=None,
            receptor_source_path=Path(receptor_path),
            receptor_force_field=policy.pdb2gmx_ff_name,
            ions_added=ions_added,
            gmx_version=gmx_version(gmx, self.timeout),
            resolved_solvation=_solvation_provenance(solvation_config, policy.water_model),
        )

        return PreparedSystem(
            topology_path=receptor_top,
            coordinate_path=ionized,
            force_field_family=force_field_family,
            water_model=policy.water_model,
            declared_net_charge=declared_net_charge,
            actual_net_charge=actual_net_charge,
            provenance=provenance,
        )

    def _prepare_receptor(self, gmx, receptor_path, workspace, policy, force_field_family):
        receptor_path = Path(receptor_path)
        # DD-311: `pdb2gmx` bridges a REMARK 465 gap with a stretched peptide bond
        # and exits 0 (DD-154), so refuse before it runs -- and before the DD-123
        # terminus probe, which is itself a pdb2gmx run. Preparation is repeated on
        # `--resume`, so this applies there too, deliberately.
        refuse_chain_gaps(receptor_path)
        out_gro = workspace / "receptor_processed.gro"
        out_top = workspace / "receptor.top"
        ff_arg = policy.pdb2gmx_ff_name
        if policy.ff_dir is not None:
            # A real, local force-field directory (e.g. the untracked
            # CGenFF port) must be resolvable relative to `workspace`,
            # matching pdb2gmx's own directory-based -ff resolution --
            # confirmed real requirement during manual verification.
            # `-ff` itself must NOT carry the trailing `.ff` (a real,
            # confirmed bug: passing the directory's own name, which
            # already ends in `.ff`, produces a literal
            # "<name>.ff.ff" lookup that pdb2gmx cannot find).
            link_target = workspace / policy.ff_dir.name
            if not link_target.exists():
                resolved_ff_dir = Path(policy.ff_dir).resolve()
                try:
                    link_target.symlink_to(resolved_ff_dir, target_is_directory=True)
                except OSError:
                    if sys.platform != "win32":
                        raise
                    shutil.copytree(resolved_ff_dir, link_target)
            ff_arg = policy.ff_dir.stem

        cmd = [
            gmx, "pdb2gmx", "-f", str(receptor_path), "-o", str(out_gro),
            "-p", str(out_top), "-ff", ff_arg, "-water", policy.water_model, "-ignh",
        ]
        run_kwargs: dict[str, Any] = {}
        if force_field_family in _CHARMM_PORT_FF_FAMILIES:
            # DD-123: this family's force-field port has a real,
            # confirmed terminus-naming collision -- never trust
            # `pdb2gmx`'s own automatic selection here.
            chosen_indices = _select_charmm_termini(gmx, receptor_path, ff_arg, policy.water_model, workspace, self.timeout)
            cmd.append("-ter")
            run_kwargs["input"] = "".join(f"{index}\n" for index in chosen_indices)
        try:
            result = subprocess.run(
                cmd, cwd=workspace, capture_output=True, text=True,
                encoding="utf-8", errors="replace",
                timeout=self.timeout, check=False, **run_kwargs,
            )
        except subprocess.TimeoutExpired as exc:
            raise PreparationError(f"gmx pdb2gmx timed out after {self.timeout}s.") from exc
        except OSError as exc:
            raise PreparationError(f"Could not execute gmx pdb2gmx: {exc}") from exc
        if result.returncode != 0:
            raise _pdb2gmx_failure_error(result.returncode, result.stdout, result.stderr)

        charge_matches = _TOTAL_CHARGE_RE.findall(result.stdout)
        if not charge_matches:
            raise PreparationError(
                "gmx pdb2gmx succeeded but no real 'Total charge ... e' "
                "line was found in its own output -- refusing to guess "
                "the receptor's net charge.",
            )
        receptor_charge = float(charge_matches[-1])
        return out_top, out_gro, receptor_charge

    @staticmethod
    def _count_ions(topology_path: Path, *, positive: str, negative: str) -> dict[str, int]:
        """
        Real, direct read of `[ molecules ]`'s own final ion-line
        counts, written by `gmx genion` itself -- never recomputed
        independently, avoiding a second, potentially-divergent source
        of truth for how many ions were actually added. Parameterized
        by the REAL ion names this run declared (`solvation_config.
        ion_positive`/`ion_negative`) -- previously hardcoded to the
        literal strings "NA"/"CL", which would have silently reported
        zero ions added for any other real, valid genion `-pname`/
        `-nname` pair once solvation configurability made those
        user-declarable.
        """

        text = topology_path.read_text(encoding="utf-8")
        counts: dict[str, int] = {}
        for ion in (positive, negative):
            match = re.search(rf"^{re.escape(ion)}\s+(\d+)\s*$", text, re.MULTILINE)
            counts[ion] = int(match.group(1)) if match else 0
        return counts
