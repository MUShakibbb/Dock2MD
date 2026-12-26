"""
openmm_backend.py

DD-079/DD-080's second real Protocol conformer -- `OpenMMPreparationBackend`/
`OpenMMSimulationBackend`. Native OpenMM behavior throughout
(`openmm.app`'s own `PDBFile`/`ForceField`/`Modeller`/`Simulation`),
never a GROMACS wrapper -- the GROMACS conformer already exists
(`gromacs_backend.py`) for that role.

Scope (Phase D milestone 4 extends milestone 2's apo-only scope to
complex mode, per DD-088):

* Apo (protein-only) preparation is real and complete: `PDBFile` ->
  `ForceField('amber14-all.xml', 'amber14/tip3p.xml')` -> `Modeller.
  addSolvent()` -> `ForceField.createSystem()`. `amber14-all.xml` is
  OpenMM's own bundled AMBER ff14SB-family force field -- the closest
  available match to GROMACS's `amber14sb` (`force_field_policy.py`'s
  own GAFF2 entry), NOT confirmed numerically identical to it. Flagged
  as a known, unverified-equivalence limitation, not silently assumed.
* Complex (protein+ligand) preparation is real for GAFF2/OpenFF
  ligands (DD-088): `openmmforcefields.generators.SystemGenerator`
  combines the protein's bundled force field with the ligand's own,
  built fresh from Dock2MD's already-chemically-validated RDKit mol
  (not read back from `NativeLigandParameters`'s prmtop/inpcrd files --
  a real, known consequence: the ligand is parameterized twice on this
  path, once by `ACPYPEBackend`/`OpenFFBackend` for provenance, again
  here for the actual `System`). CGenFF ligands are refused outright --
  their native format is CHARMM `.str`/`.mol2`, not `SystemGenerator`-
  consumable input (DD-088's own scope boundary, with real upstream
  corroboration, not only a Dock2MD-side choice).
* Simulation execution (all four stages, checkpoint-capable via
  `Simulation.saveCheckpoint`/`loadCheckpoint`, DD-080's own frozen
  continuation-fidelity choice) is real for any `PreparedSystem` this
  backend (or a future complete one) can produce.
* Crash-interruption resume (DD-076's `ResumePoint` contract) is real
  (D.5): `nvt`/`npt`/`production` checkpoint periodically DURING a
  stage (`checkpoint_interval_steps`), not only once at stage end, so a
  crash mid-stage has a real, recent checkpoint to resume from.
  `Simulation.currentStep` is restored by `loadCheckpoint()` itself
  (confirmed empirically) -- no separate step-count bookkeeping is
  needed. Confirmed empirically that resuming from a mid-stage
  checkpoint and running the remaining steps reproduces an
  uninterrupted run's own final positions to floating-point precision.
  EM has no checkpoint (matches GROMACS's own real, confirmed
  behavior) and is therefore never continuation-eligible -- an
  interrupted EM stage always restarts fully, exactly like GROMACS's
  own `mdrun -cpi` fallback when no usable checkpoint exists.
* EM "convergence" (GROMACS's own Fmax-threshold log-parsing check,
  `SimulationEngine._check_em_convergence`) has no OpenMM equivalent
  here -- `minimizeEnergy(maxIterations=...)` always reports success
  this checkpoint. A real, separate, unstarted problem, not attempted.
* A real trajectory (`production.dcd`, via `DCDReporter`) is written
  during `production` when `trajectory_interval_ps` is configured (D.5)
  -- confirmed real and MDAnalysis-readable
  (`tests/integration/test_openmm_backend.py`), including correct
  frame-count continuity when resumed mid-stage (`append=resumed`,
  confirmed empirically: a fresh reporter appending to an existing
  `.dcd` produces the correct combined frame count, not a corrupted or
  restarted file). OpenMM trajectory analysis is now integrated through
  DD-124's `prepare_openmm_trajectory`, which produces the same
  `PreparedTrajectory` contract as the GROMACS path without invoking a
  GROMACS subprocess. No `trjconv` equivalent is needed: for periodic
  systems, OpenMM's `DCDReporter` wraps by molecule center at write time,
  verified against retained real trajectories. The orchestrator calls
  `AnalysisEngine` for both engines; OpenMM refuses the two capabilities
  that still require GROMACS subprocesses (`thermodynamics` and `sasa`)
  and runs the remaining engine-agnostic analyzers. MDAnalysis can still
  warn that `system.pdb` is "missing resid information" when solvent
  numbering overflows the legacy PDB field, but DD-124's verification
  found protein and ligand residue identities correct and unique; the
  warning is therefore not a blocker for the explicit protein/ligand
  selections used by the analyzers.
* Thermostat/barostat algorithm choice is not yet user-configurable for
  OpenMM (DD-080 classifies this Realization, not vocabulary -- no
  cross-engine mapping is owed): every MD stage uses
  `LangevinMiddleIntegrator`; `npt`/`production` add a
  `MonteCarloBarostat`. Constraint policy (an Intent-level, DD-080
  Type-B-preserved concept) is honored via `ForceField.createSystem`'s
  own `constraints=`/`rigidWater=` parameters, verified real against
  OpenMM's API during DD-080's own freeze.

Explicitly out of scope, per project-owner direction: a full solvation
vocabulary redesign, CGenFF conversion, portable state export (DD-080
already rejected this as a second reproducibility contract), any
`AnalysisEngine` change, any YAML schema change. One narrow exception
(D.6a) and its completion (F-22 / DD-267): every `SolvationConfig` field
is now honoured or refused by `solvation.resolve_openmm_solvation` --
box type -> `boxShape` (`triclinic` refused), `box_distance_nm` ->
`padding = 2 * distance_nm` (matching `editconf -d`),
`ion_concentration_m` -> `ionicStrength` with `neutralize=True`, ion
names NA/SOD, K/POT, CL/CLA -> Na+/K+/Cl- (others refused). The
constructor's `padding_nm`/`ionic_strength_m` apply only when no
`SolvationConfig` is passed (direct API use).
"""

from __future__ import annotations

import functools
import hashlib
import importlib.util
import json
import logging
import math
import re
import time
import xml.etree.ElementTree as ET
from collections.abc import Mapping
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path
from types import MappingProxyType
from typing import Any, Optional

import numpy as np
from openmm import (
    CustomNonbondedForce,
    Discrete2DFunction,
    LangevinMiddleIntegrator,
    MonteCarloBarostat,
    NonbondedForce,
    Platform,
    Vec3,
    XmlSerializer,
    unit,
)
from openmm.app import (
    AllBonds, DCDReporter, ForceField, HAngles, HBonds,
    Modeller, PDBFile, PME, Simulation, StateDataReporter, Topology, element,
)

from .cgenff_backend import (
    _CGENFF_FF_VERSION_RE, _CGENFF_PROGRAM_VERSION_RE, _PARAM_PENALTY_LINE_RE, _RESI_LINE_RE,
)
from .charmm_gui_project import CharmmGuiProject
from .exceptions import (
    DependencyMissingError, PreparationError, SimulationError, UnsupportedResidueError,
)
from .execution_policy import ExecutionPlan
from .force_field_policy import get_receptor_policy
from .parameterization_backend import NativeLigandParameters, ParameterSource
from .preparation_engine import PreparationProvenance, PreparedSystem, _solvation_provenance
from .receptor_gaps import CHAIN_GAP_REMEDY
from .simulation_engine import AuthoritativeState, ResumePoint, SimulationRun, StageExecutionRecord
from .solvation import OpenMMSolvation, resolve_openmm_solvation


_log = logging.getLogger(__name__)


def _import_system_generator():
    """Lazily import `openmmforcefields.generators.SystemGenerator`.

    Importing `openmmforcefields` at module load time blocked OpenMM apo
    preparation, simulation, and resume on platforms without AmberTools
    (notably native Windows, where `openmm` and `parmed` are available on
    conda-forge `win-64` while `openmmforcefields` is not).
    """

    try:
        from openmmforcefields.generators import SystemGenerator
    except ImportError as exc:
        raise DependencyMissingError(
            "openmmforcefields is not installed in the active Python environment.",
            expected="openmmforcefields (provides SystemGenerator for OpenMM small-molecule preparation)",
            found=f"ImportError: {exc}",
            fix_suggestion=(
                "Install openmmforcefields via environment.yml / environment-md-openmm.yml "
                "(Linux and macOS). On Windows, run GAFF2/OpenFF complex-mode OpenMM "
                "preparation inside WSL2."
            ),
        ) from exc
    return SystemGenerator

# Residue names `amber14-all.xml` can end a chain on (the 20 standard residues
# plus the protonation/disulfide variants a receptor PDB may carry).
_AMINO_ACID_RESNAMES = frozenset({
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "HID", "HIE", "HIP", "CYX", "CYM", "ASH", "GLH", "LYN",
    # CHARMM names (DD-360, the CHARMM-GUI route). OpenMM's PDB reader renames HSD and HSP to HIS but keeps
    # HSE, so a fragment ending on an HSE would otherwise go uncapped.
    "HSD", "HSE", "HSP",
})
# Any of these on the last residue means the C-terminus is already a carboxylate.
_C_TERMINAL_OXYGEN_NAMES = frozenset({"OXT", "OT1", "OT2", "O1", "O2"})
_C_OXT_BOND_NM = 0.125  # carboxylate C-O, matches the C=O length in amber14's CXXX templates


def _cap_missing_c_terminal_oxt(modeller: Modeller) -> list[dict]:
    """
    Adds the missing terminal `OXT` to every protein chain whose last residue
    lacks one, and returns what was capped (empty list = modeller untouched).

    Real defect (campaign finding F-2): `Modeller.addHydrogens` raises
    "No template found for residue ... missing 1 C atom. Is the chain missing a
    terminal capping group?" for any receptor whose final residue has no OXT,
    which is the case for many RCSB deposits (3HTB, 1IEP, 4EY7). GROMACS'
    `pdb2gmx` builds the terminus itself, so the same file prepares there;
    DD-283/284 only added OXT to the two shipped example receptors.

    Only the terminal oxygen is added -- never side-chain atoms or missing
    residues, which a PDB cannot safely be assumed to want repaired (DD-154).
    OXT is placed trigonally in the CA-C-O plane, opposite CA and O. The
    topology is rebuilt rather than appended to, because `Atom.index` must match
    iteration order and OXT belongs mid-list, directly after its own residue.

    Precondition: call after the receptor's hydrogens are stripped, as every
    route does. A PDB that lists a residue's hydrogens in a separate block is
    read by OpenMM as two residues, so the "last residue" would be the hydrogen
    fragment, not the one carrying C/CA/O.
    """

    old_top = modeller.topology
    positions = np.array(modeller.positions.value_in_unit(unit.nanometer), dtype=float)

    targets = []
    for chain in old_top.chains():
        residues = list(chain.residues())
        if not residues or residues[-1].name not in _AMINO_ACID_RESNAMES:
            continue
        last = residues[-1]
        by_name = {a.name: a for a in last.atoms()}
        if _C_TERMINAL_OXYGEN_NAMES & by_name.keys() or not {"CA", "C", "O"} <= by_name.keys():
            continue
        targets.append((chain, last, by_name))
    if not targets:
        return []

    target_residues = {id(last): by_name for _, last, by_name in targets}
    new_top = Topology()
    box = old_top.getPeriodicBoxVectors()
    if box is not None:
        new_top.setPeriodicBoxVectors(box)
    atom_map: dict = {}
    oxt_atoms: list = []
    new_positions: list = []
    for chain in old_top.chains():
        new_chain = new_top.addChain(chain.id)
        for res in chain.residues():
            new_res = new_top.addResidue(res.name, new_chain, res.id, res.insertionCode)
            for atom in res.atoms():
                atom_map[atom] = new_top.addAtom(atom.name, atom.element, new_res, atom.id)
                new_positions.append(positions[atom.index])
            by_name = target_residues.get(id(res))
            if by_name is None:
                continue
            c_pos, ca_pos, o_pos = (positions[by_name[n].index] for n in ("C", "CA", "O"))
            direction = -((o_pos - c_pos) / np.linalg.norm(o_pos - c_pos)
                          + (ca_pos - c_pos) / np.linalg.norm(ca_pos - c_pos))
            norm = np.linalg.norm(direction)
            if norm < 1e-3:
                raise PreparationError(
                    f"Cannot place a terminal OXT on {res.name} {res.id} (chain {chain.id}): "
                    "its CA, C and O are collinear, so the carboxylate plane is undefined. "
                    "Check the receptor's coordinates for this residue."
                )
            oxt = new_top.addAtom("OXT", element.oxygen, new_res)
            new_positions.append(c_pos + _C_OXT_BOND_NM * direction / norm)
            oxt_atoms.append((atom_map[by_name["C"]], oxt))
    for bond in old_top.bonds():
        new_top.addBond(atom_map[bond.atom1], atom_map[bond.atom2], bond.type, bond.order)
    for carbon, oxt in oxt_atoms:
        new_top.addBond(carbon, oxt)

    modeller.topology = new_top
    modeller.positions = unit.Quantity([Vec3(*map(float, p)) for p in new_positions], unit.nanometer)
    capped = [{"chain": chain.id, "resname": last.name, "resid": last.id} for chain, last, _ in targets]
    _log.info(
        "Added a missing terminal OXT to %d chain(s): %s -- the input has none, "
        "and the protein force field has no template for an uncapped C-terminus.",
        len(capped), ", ".join(f"{c['chain']}:{c['resname']}{c['resid']}" for c in capped),
    )
    return capped


_TEMPLATE_FAILURE = re.compile(
    r"No template found for residue (\d+) \((\S+)\)\.\s*(.*?)(?:\s*For more information|$)", re.S,
)


@contextmanager
def _explain_receptor_template_failures(
    modeller: Modeller, force_field: str = "amber14", *, catch_zero_division: bool = False,
):
    """
    DD-302 (campaign F-5): turns OpenMM's "No template found for residue N"
    into a refusal that names the residue and the likely cause.

    A receptor with missing atoms (REMARK 470/465 in the deposit) used to
    surface as an unhandled `ValueError` carrying OpenMM's FAQ text, which is
    a crash rather than a refusal and does not say which residue or why.
    GROMACS refuses the same input cleanly (DD-154). Dock2MD does not repair
    missing side-chain atoms or residues (only a terminal OXT, DD-299), so the
    fix has to be made to the receptor.

    The index OpenMM reports is the residue's position in the topology handed
    to the failing call. Protein residues come first in every topology built
    here (ligand and solvent are added after), so it indexes the receptor.

    DD-513: when `catch_zero_division=True` (scoped to `Modeller.addHydrogens`),
    also catches `ZeroDivisionError` (e.g. `0.0 cannot be raised to a negative
    power` on overlapping, degenerate, or incomplete coordinates) and converts
    it into a typed `PreparationError`. Left disabled on `createSystem` /
    `create_system` calls so unrelated internal errors are never misclassified.
    """

    try:
        yield
    except ValueError as exc:
        match = _TEMPLATE_FAILURE.match(str(exc))
        if match is None:
            raise
        index, name, reason = int(match.group(1)), match.group(2), " ".join(match.group(3).split())
        # OpenMM suggests `Modeller.addHydrogens()`, which every route here already
        # calls -- the suggestion would only mislead.
        reason = reason.replace("You may be able to add it with Modeller.addHydrogens().", "").strip()
        residues = list(modeller.topology.residues())
        where = name
        if index < len(residues):
            residue = residues[index]
            where = f"{residue.name} {residue.id} (chain {residue.chain.id or '-'})"
        raise PreparationError(
            f"The receptor cannot be prepared for OpenMM: residue {where} does not match any residue "
            f"template in the protein force field. OpenMM reports: {reason} "
            "This usually means the input is missing atoms (check REMARK 470 and REMARK 465 in the "
            f"deposit) or contains a residue {force_field} does not define. Dock2MD adds only a missing "
            "terminal OXT, never missing side-chain atoms or residues, and GROMACS refuses the same "
            "input (DD-154). Complete the receptor with a modelling tool, or remove the incomplete "
            "chain, and run again."
        ) from exc
    except ZeroDivisionError as exc:
        if not catch_zero_division:
            raise
        raise PreparationError(
            f"The receptor cannot be prepared for OpenMM ({force_field}): OpenMM failed while "
            f"placing hydrogens or computing atomic geometry ({exc}). This usually means the "
            "receptor contains degenerate, overlapping (zero-distance), or incomplete residue "
            "atom coordinates.",
            expected="a receptor structure with complete residues and non-overlapping 3D atom coordinates",
            found=f"ZeroDivisionError: {exc}",
            fix_suggestion=(
                "Inspect the receptor PDB for overlapping/zero-distance atoms, missing heavy atoms "
                "(REMARK 470), or partial non-protein residues, repair or remove the defective "
                "residues, and run again."
            ),
        ) from exc


# DD-513: Dock2MD's MD scope is a soluble protein with one small-molecule ligand (or none),
# excluding nucleic acids (`README.md`). GROMACS refuses DNA/RNA names before `pdb2gmx` via
# `md_residue_scope.py` (`UnsupportedResidueError`); OpenMM's bundled `amber14-all.xml` and
# `charmm36.xml` define nucleic-acid templates, so without an explicit receptor gate a DNA/RNA
# receptor either enters out-of-scope preparation or crashes inside `Modeller.addHydrogens`.
_NUCLEIC_ACID_RESNAMES: frozenset[str] = frozenset({
    "DA", "DT", "DC", "DG", "DI", "DU",
    "DA3", "DA5", "DAN",
    "DT3", "DT5", "DTN",
    "DC3", "DC5", "DCN",
    "DG3", "DG5", "DGN",
    "RA", "RU", "RC", "RG",
    "RA3", "RA5", "RAN",
    "RU3", "RU5", "RUN",
    "RC3", "RC5", "RCN",
    "RG3", "RG5", "RGN",
    "A", "U", "C", "G",
    "A3", "A5", "U3", "U5", "C3", "C5", "G3", "G5",
    "ADE", "THY", "CYT", "GUA", "URA", "PSU",
})


def _refuse_nucleic_acid_residues(modeller: Modeller) -> None:
    """
    DD-513: refuse nucleic-acid residues (DNA/RNA) in a receptor-only `Modeller`
    before `Modeller.addHydrogens(...)` runs.

    Matches `md_residue_scope.refuse_unsupported_residues`'s `UnsupportedResidueError`
    contract (DD-471 / NEG-011) so both GROMACS and OpenMM refuse nucleic-acid
    systems loudly and actionably at Dock2MD's declared MD scope boundary.
    Distinguishes monatomic Uranium ions (`U`, DD-202 `constants.METALS`) from
    RNA uridine (`U`) by atom composition when `res.atoms()` is available.
    Call only on the receptor-only modeller (before merging any ligand in `prepare()`,
    or after removing the ligand in `prepare_charmm()`).
    """

    grouped: dict[str, list[str]] = {}
    for res in modeller.topology.residues():
        name = (getattr(res, "name", "") or "").strip().upper()
        if name not in _NUCLEIC_ACID_RESNAMES:
            continue
        if name == "U":
            atoms_fn = getattr(res, "atoms", None)
            if callable(atoms_fn):
                res_atoms = list(atoms_fn())
                if len(res_atoms) == 1:
                    atom = res_atoms[0]
                    elem = getattr(atom, "element", None)
                    symbol = (
                        getattr(elem, "symbol", None)
                        if elem is not None
                        else None
                    ) or getattr(atom, "name", "")
                    if str(symbol).strip().upper() == "U":
                        continue
        chain_obj = getattr(res, "chain", None)
        raw_chain_id = getattr(chain_obj, "id", None)
        chain_id = str(raw_chain_id).strip() if raw_chain_id is not None else ""
        chain_id = chain_id or "-"
        raw_res_id = getattr(res, "id", None)
        res_id = str(raw_res_id).strip() if raw_res_id is not None else ""
        res_id = res_id or "?"
        grouped.setdefault(name, []).append(f"{chain_id}:{res_id}")

    if not grouped:
        return

    listed = "; ".join(
        f"{name} (nucleic acid, {len(places)} residue(s), first {places[0]})"
        for name, places in grouped.items()
    )
    raise UnsupportedResidueError(
        f"The receptor holds {len(grouped)} nucleic-acid residue name(s) outside Dock2MD's "
        f"MD scope: {listed}. Dock2MD's MD scope is a soluble protein with one small-molecule "
        "ligand (or none) and excludes nucleic acids (DNA/RNA).",
        expected="only soluble-protein residues (plus water and supported ions), with no DNA/RNA residues",
        found=listed,
        fix_suggestion=(
            "If the study does not depend on these residues, remove them from the receptor "
            "file yourself and run again; Dock2MD will not drop them silently. Otherwise this "
            "system needs a tool or workflow that supports nucleic-acid MD."
        ),
    )


# A real peptide C-N bond is ~0.133 nm; this is the cut-off above which an
# inter-residue C-N bond cannot be a real one and is a gap bridged by the PDB reader.
_PEPTIDE_BOND_MAX_NM = 0.2


def _refuse_bridged_chain_gaps(modeller: Modeller, route_note: str = "") -> None:
    """
    DD-303 (campaign F-7): refuses a receptor whose chain has missing residues.

    `PDBFile` joins consecutive residues of a chain with a peptide C-N bond
    regardless of distance, so a `REMARK 465` gap (unmodelled residues) becomes a
    stretched bond that survives into the System. Measured on a real file: 1OYT
    chain H 147 -> 150 is a C-N bond 6.97 A long, and a 13.4 A one built a harmonic
    bond with an equilibrium length of 1.33 A and k = 410,032 kJ/mol/nm^2, i.e.
    about 3e5 kJ/mol of strain at step 0, with exit 0 and no message. GROMACS'
    `pdb2gmx` has the same defect (DD-154, left undecided there); OpenMM refuses.

    Only C-N pairs are examined, so disulfides, glycan links and ligand bonds are
    not affected. Call after the hydrogens are stripped and before any costly step.
    """

    positions = None
    gaps = []
    for bond in modeller.topology.bonds():
        first, second = bond.atom1, bond.atom2
        if first.residue is second.residue or {first.name, second.name} != {"C", "N"}:
            continue
        if positions is None:
            positions = np.array(modeller.positions.value_in_unit(unit.nanometer), dtype=float)
        distance = float(np.linalg.norm(positions[first.index] - positions[second.index]))
        if distance > _PEPTIDE_BOND_MAX_NM:
            carbon, nitrogen = (first, second) if first.name == "C" else (second, first)
            gaps.append((carbon.residue, nitrogen.residue, distance * 10.0))
    if not gaps:
        return
    listed = "; ".join(
        f"chain {c.chain.id or '-'} {c.name} {c.id} -> {n.name} {n.id} ({angstrom:.1f} A)"
        for c, n, angstrom in gaps
    )
    raise PreparationError(
        f"The receptor has {len(gaps)} gap(s) where residues are missing from the chain: {listed}. "
        "The structure reader would join each across the gap with a peptide bond many times longer than "
        "a real one (1.3 A), and the simulation would start with that bond under enormous strain. "
        "Missing residues are listed under REMARK 465 in the deposit. " + CHAIN_GAP_REMEDY + route_note
    )


# DD-360: what a CHARMM-GUI user refused by DD-303 needs to know beyond the shared remedy.
_CHARMM_GUI_GAP_NOTE = (
    " On a CHARMM-GUI job this route reads step1_pdbreader.pdb and not the job's PSF, so the TER goes in "
    "that file; each new end is then given CHARMM36's charged terminal patches, the same ones CHARMM-GUI put "
    "on the chain's own ends. Re-running CHARMM-GUI's PDB Reader with the missing residues modelled keeps "
    "the chain whole instead."
)


def _prepare_charmm_receptor(modeller: Modeller, forcefield: ForceField) -> list[dict]:
    """
    The receptor part of `prepare_charmm` (protein with the ligand already removed): strip hydrogens, refuse
    a bridged gap (DD-303), add the terminal oxygen a `TER`-split fragment lacks (DD-360), rebuild hydrogens.

    DD-360: capping is correct for CHARMM36 here because this route never reads the PSF. The System is built
    by graph-matching the PDB against `charmm36.xml`, and the chain's real C-terminus (CHARMM-GUI's OT1/OT2,
    read as O/OXT) already reaches the CTER-patched template that way. A fragment end with C, O and the added
    OXT and no hydrogen matches only CTER (CNEU carries a hydrogen, CT1/CT2/CT3 other heavy atoms), so the new
    end is parameterised exactly like CHARMM-GUI's own one; `addHydrogens` gives each new start NH3+ (NTER,
    or PROP/GLYP). A residue lacking an OXT at a chain end matched no template before, so no input that
    prepared before DD-360 is changed by it. Returns the capped residues (recorded in `terminal_caps.json`).
    """

    hydrogens = [atom for atom in modeller.topology.atoms() if atom.element == element.hydrogen]
    modeller.delete(hydrogens)
    _refuse_nucleic_acid_residues(modeller)
    _refuse_bridged_chain_gaps(modeller, route_note=_CHARMM_GUI_GAP_NOTE)
    terminal_caps = _cap_missing_c_terminal_oxt(modeller)
    with _explain_receptor_template_failures(modeller, force_field="CHARMM36", catch_zero_division=True):
        modeller.addHydrogens(forcefield, pH=7.0)
    return terminal_caps


def _file_digest(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _ensure_ligand_atoms_have_residue_info(mol: Any) -> Any:
    """
    DD-124: a real, previously-undiscovered bug, found while wiring up
    OpenMM trajectory analysis (needing to identify the ligand's own
    residue from `system.pdb`). `docked_ligand_mol`'s HEAVY atoms carry
    real `AtomPDBResidueInfo` (from the docked pose's own HETATM
    records), but its EXPLICIT HYDROGENS do not -- confirmed directly:
    a real `system.pdb` from this backend split the ligand into two
    residues, `<LIG> <chain> <resnum>` (heavy atoms only) and a second,
    wrongly-labeled `UNK` residue in a different chain/resnum (the
    ligand's own hydrogens). `Molecule.from_rdkit().to_topology().
    to_openmm()` itself does NOT lose residue info (confirmed by direct
    test) -- the atoms simply never had it to begin with.

    This does not affect the real MD physics (`SystemGenerator`/GAFF2/
    OpenFF template matching is molecule-based, not PDB-residue-name-
    based) -- it is a labeling defect in the WRITTEN topology only.
    But it is a real correctness hazard for anything that later
    identifies "the ligand" by residue name from that file (this
    module's own `prepare_openmm_trajectory`, DD-124) -- a
    `"resname <LIG>"` selection would silently miss the ligand's own
    hydrogens, corrupting any H-dependent analysis (interaction
    persistence, ligand center-of-mass) without raising an error.

    Fix: propagate the one real, existing `AtomPDBResidueInfo` (from
    any atom that already has one) onto every atom that doesn't,
    operating on a COPY (`docked_ligand_mol` is never mutated -- it may
    be reused by the caller or elsewhere in the same `prepare()` call).

    A real, DIFFERENT, legitimate case, confirmed directly (not
    guessed) against `tests/integration/test_openmm_backend.py`'s own
    real fixture: a ligand mol built straight from a plain SDF (never
    routed through a real docked-complex's own HETATM records at all)
    has NO PDBResidueInfo on ANY atom -- this is not the bug above (no
    inconsistency to propagate), just a caller that never needed
    residue identity in the first place (a pure mechanics/physics
    smoke test, not identity-dependent analysis). Returned unchanged in
    that case -- never invents an identity from nothing, and never
    breaks a real, legitimate caller that doesn't have one to begin
    with.
    """

    from rdkit import Chem

    mol = Chem.Mol(mol)
    donor = next((atom.GetPDBResidueInfo() for atom in mol.GetAtoms() if atom.GetPDBResidueInfo() is not None), None)
    if donor is None:
        return mol
    for atom in mol.GetAtoms():
        if atom.GetPDBResidueInfo() is not None:
            continue
        info = Chem.AtomPDBResidueInfo()
        info.SetName(f" {atom.GetSymbol():<3}")
        info.SetResidueName(donor.GetResidueName())
        info.SetResidueNumber(donor.GetResidueNumber())
        info.SetChainId(donor.GetChainId())
        atom.SetMonomerInfo(info)
    return mol


_PROTEIN_FF_FILES = ("amber14-all.xml", "amber14/tip3p.xml")
_STAGE_ORDER = ("em", "nvt", "npt", "production")
_CONSTRAINT_MAP: dict[str, Any] = {"none": None, "h-bonds": HBonds, "all-bonds": AllBonds, "h-angles": HAngles}

# Amber-prmtop-native backends only -- CGenFF's native format (CHARMM
# .str/.mol2) is a real, separate, unstarted conversion problem (out of
# scope this checkpoint, per project-owner direction).
_SUPPORTED_LIGAND_FAMILIES = frozenset({"GAFF2", "OpenFF"})

# D.5: fallback defaults only. GAFF2's own real value
# (`NativeLigandParameters.force_field_version`) is a human-readable
# string like "Version 2.2.20, March 2021", not directly
# SystemGenerator-consumable, so it keeps this fixed default (matching
# the real AmberTools GAFF2 version DD-064A-R already confirmed this
# project uses). OpenFF's own default here is a real, corrected finding
# from D.4/D.5: D.4 hardcoded "openff-2.2.1" independently of
# `OpenFFBackend`'s own real default (`openff-2.2.0.offxml`) -- a real
# mismatch between the ligand's actual recorded provenance and what
# `SystemGenerator` would have silently used to build the System.
# `_resolve_small_molecule_forcefield` below now derives OpenFF's own
# value from `NativeLigandParameters.force_field_version` directly
# (stripping the real `.offxml` suffix), so the two can no longer drift
# apart independently -- this table is now only the fallback for a
# missing/malformed version string, not the live default.
_SMALL_MOLECULE_FORCEFIELD = {"GAFF2": "gaff-2.2.20", "OpenFF": "openff-2.2.0"}


def _resolve_small_molecule_forcefield(
    ligand_topology: NativeLigandParameters, overrides: dict[str, str],
) -> str:
    family = ligand_topology.force_field_family
    if family in overrides:
        return overrides[family]
    if family == "OpenFF" and ligand_topology.force_field_version.endswith(".offxml"):
        # Real derivation, not a second independent default: the SAME
        # offxml identifier `OpenFFBackend` already recorded for this
        # exact ligand's own provenance (`openff_backend.py`'s own
        # `_offxml` constructor parameter, whatever value was actually
        # used -- not assumed to be Dock2MD's own shipped default).
        return ligand_topology.force_field_version[: -len(".offxml")]
    return _SMALL_MOLECULE_FORCEFIELD[family]


_SOLVENT_VDW_FIX_VERSION = "solvent_vdw_v1"
_CHARMM_FFXML_DEDUP_VERSION = "charmm_ffxml_dedup_v1"


def _resolve_charmm_nonbonded_policy(cutoff_nm: float) -> tuple[Optional[float], bool]:
    """Return `(switch_distance_nm, use_dispersion_correction)` from `ForceFieldPolicy["CHARMM"]`.

    Enables OpenMM's built-in `ForceField.createSystem(..., switchDistance=...)` C2 potential-
    switching function (`1.0–1.2 nm`, distinct from GROMACS's `Force-switch` and CHARMM-GUI's
    `vfswitch` custom expression) only when `cutoff_nm > rvdw_switch_nm` so direct-API callers
    using smaller cutoffs do not trigger OpenMM's `switchDistance < cutoff` error, alongside
    `DispCorr=no`.
    """

    policy = get_receptor_policy("CHARMM", require_ff_dir=False)
    switch_distance_nm = (
        policy.rvdw_switch_nm
        if policy.rvdw_switch_nm is not None and cutoff_nm > policy.rvdw_switch_nm
        else None
    )
    use_dispersion_correction = policy.dispersion_correction.lower() != "no"
    return switch_distance_nm, use_dispersion_correction


def _apply_charmm_dispersion_correction(system: Any, *, use_dispersion_correction: bool) -> None:
    """Propagate CHARMM's `DispCorr=no` setting to both `NonbondedForce` and NBFIX `CustomNonbondedForce`."""

    if not hasattr(system, "getForces"):
        return

    for force in system.getForces():
        if isinstance(force, NonbondedForce):
            force.setUseDispersionCorrection(use_dispersion_correction)
        elif isinstance(force, CustomNonbondedForce):
            force.setUseLongRangeCorrection(use_dispersion_correction)


def _hydrate_solute_vdw_radii_from_custom_nonbonded(system: Any) -> Any:
    """Populate `NonbondedForce` (sigma, epsilon) from a LennardJones `CustomNonbondedForce` for `Modeller.addSolvent`.

    OpenMM's `Modeller.addSolvent` reads solute vdW radii solely from `NonbondedForce` and treats any
    atom with `epsilon == 0` as having zero vdW radius (`waterRadius` only, ~1.77 A). CHARMM36 /
    CGenFF ffxml files store all LJ interactions in `CustomNonbondedForce` (`acoef/r^12 - bcoef/r^6`)
    and set `NonbondedForce` `epsilon = 0` for every atom, which otherwise floods buried pockets with
    clashing waters. Preserves atomic charges verbatim and leaves AMBER/GAFF2/OpenFF systems untouched.
    """

    if not hasattr(system, "getForces"):
        return system

    forces = list(system.getForces())
    nb_forces = [f for f in forces if isinstance(f, NonbondedForce)]
    cnb_forces = [f for f in forces if isinstance(f, CustomNonbondedForce)]
    if not nb_forces or not cnb_forces:
        return system

    has_zero_eps = False
    all_zero_eps = True
    for nb in nb_forces:
        for idx in range(nb.getNumParticles()):
            _, _, eps = nb.getParticleParameters(idx)
            if eps.value_in_unit(unit.kilojoule_per_mole) == 0.0:
                has_zero_eps = True
            else:
                all_zero_eps = False
    if not has_zero_eps:
        return system

    matched_cnb: Optional[CustomNonbondedForce] = None
    type_param_idx = -1
    nx = 0
    a_vals: Any = ()
    b_vals: Any = ()

    for cnb in cnb_forces:
        funcs = {
            cnb.getTabulatedFunctionName(i): cnb.getTabulatedFunction(i)
            for i in range(cnb.getNumTabulatedFunctions())
        }
        acoef = funcs.get("acoef")
        bcoef = funcs.get("bcoef")
        if not (isinstance(acoef, Discrete2DFunction) and isinstance(bcoef, Discrete2DFunction)):
            continue
        type_indices = [
            i for i in range(cnb.getNumPerParticleParameters()) if cnb.getPerParticleParameterName(i) == "type"
        ]
        if len(type_indices) != 1:
            continue
        ax, ay, av = acoef.getFunctionParameters()
        bx, by, bv = bcoef.getFunctionParameters()
        if ax <= 0 or ax != ay or bx != ax or by != ax:
            continue
        if any(cnb.getNumParticles() != nb.getNumParticles() for nb in nb_forces):
            continue
        matched_cnb = cnb
        type_param_idx = type_indices[0]
        nx = ax
        a_vals = av
        b_vals = bv
        break

    if matched_cnb is None:
        if all_zero_eps and any(
            cnb.getName() == "LennardJones"
            or "acoef" in cnb.getEnergyFunction()
            or "bcoef" in cnb.getEnergyFunction()
            for cnb in cnb_forces
        ):
            raise PreparationError(
                "CHARMM/LennardJones CustomNonbondedForce detected alongside all-zero NonbondedForce "
                "epsilons, but 'acoef'/'bcoef' Discrete2DFunction tables could not be read for "
                "Modeller.addSolvent vdW radius hydration."
            )
        return system

    radii_table: list[tuple[float, float]] = []
    for t in range(nx):
        diag_idx = t + nx * t
        a_ii = float(a_vals[diag_idx])
        b_ii = float(b_vals[diag_idx])
        if a_ii > 0.0 and b_ii > 0.0:
            sigma_nm = (a_ii / b_ii) ** (1.0 / 6.0)
            eps_kj = (b_ii * b_ii) / (4.0 * a_ii)
            radii_table.append((sigma_nm, eps_kj))
        else:
            radii_table.append((1.0, 0.0))

    for nb in nb_forces:
        for idx in range(nb.getNumParticles()):
            charge, _, eps = nb.getParticleParameters(idx)
            if eps.value_in_unit(unit.kilojoule_per_mole) != 0.0:
                continue
            type_val = matched_cnb.getParticleParameters(idx)[type_param_idx]
            type_idx = int(round(type_val))
            if not 0 <= type_idx < nx:
                raise PreparationError(
                    f"LennardJones CustomNonbondedForce particle {idx} type index {type_val!r} is outside "
                    f"[0, {nx}); cannot hydrate Modeller.addSolvent radii."
                )
            sigma_nm, eps_kj = radii_table[type_idx]
            if eps_kj > 0.0:
                nb.setParticleParameters(idx, charge, sigma_nm * unit.nanometer, eps_kj * unit.kilojoule_per_mole)

    return system


class _SolventRadiusForceFieldProxy:
    """Scoped ForceField proxy for `Modeller.addSolvent` that exposes CustomNonbondedForce vdW radii."""

    def __init__(self, forcefield: Any) -> None:
        self._ff = forcefield

    def createSystem(self, *args: Any, **kwargs: Any) -> Any:
        return _hydrate_solute_vdw_radii_from_custom_nonbonded(self._ff.createSystem(*args, **kwargs))

    def __getattr__(self, name: str) -> Any:
        if name == "_ff":
            raise AttributeError(name)
        return getattr(self._ff, name)


@functools.lru_cache(maxsize=4)
def _load_base_charmm_ub_and_nbfix_keys(
    base_xml_name: str = "charmm/charmm36.xml",
) -> tuple[Mapping[tuple[str, str, str], tuple[float, float]], Mapping[frozenset[str], tuple[float, float]]]:
    """Return immutable base UreyBradley `(d, k)` and NBFixPair `(sigma, epsilon)` parameter maps from `openmmforcefields`."""

    spec = importlib.util.find_spec("openmmforcefields")
    if spec is None or spec.origin is None:
        _log.warning("openmmforcefields package not found; skipping CHARMM ligand ffxml deduplication against %s.", base_xml_name)
        return MappingProxyType({}), MappingProxyType({})
    root_xml = Path(spec.origin).parent / "ffxml" / base_xml_name
    if not root_xml.exists():
        _log.warning("Base CHARMM ffxml '%s' not found; skipping CHARMM ligand ffxml deduplication.", root_xml)
        return MappingProxyType({}), MappingProxyType({})

    ub_map: dict[tuple[str, str, str], tuple[float, float]] = {}
    nbfix_map: dict[frozenset[str], tuple[float, float]] = {}
    visited: set[Path] = set()

    def _walk(xml_path: Path) -> None:
        resolved = xml_path.resolve()
        if resolved in visited or not resolved.exists():
            return
        visited.add(resolved)
        root = ET.parse(resolved).getroot()
        for inc in root.findall("Include"):
            inc_file = inc.attrib.get("file")
            if inc_file:
                _walk(resolved.parent / inc_file)
        for ub_force in root.findall("AmoebaUreyBradleyForce"):
            for ub in ub_force.findall("UreyBradley"):
                c1 = ub.attrib.get("class1")
                c2 = ub.attrib.get("class2")
                c3 = ub.attrib.get("class3")
                if c1 and c2 and c3:
                    params = (float(ub.attrib.get("d", 0.0)), float(ub.attrib.get("k", 0.0)))
                    ub_map.setdefault((c1, c2, c3), params)
                    ub_map.setdefault((c3, c2, c1), params)
        for lj_force in root.findall("LennardJonesForce"):
            for nbfix in lj_force.findall("NBFixPair"):
                c1 = nbfix.attrib.get("class1")
                c2 = nbfix.attrib.get("class2")
                if c1 and c2:
                    params = (float(nbfix.attrib.get("sigma", 0.0)), float(nbfix.attrib.get("epsilon", 0.0)))
                    nbfix_map.setdefault(frozenset((c1, c2)), params)

    _walk(root_xml)
    return MappingProxyType(ub_map), MappingProxyType(nbfix_map)


def _deduplicate_charmm_ligand_ffxml(
    ligand_ffxml_path: Path, base_xml_name: str = "charmm/charmm36.xml",
) -> None:
    """Strip base-CHARMM36 `<UreyBradley>` and `<NBFixPair>` duplicates emitted by ParmEd.

    When combined with `charmm/charmm36.xml`, duplicated `<AmoebaUreyBradleyForce>` entries double
    ligand 1-3 springs (`HarmonicBondForce`), and duplicated `<NBFixPair>` entries (notably CGenFF
    `CLGR1`/`BRGR1` pairs) crash `LennardJonesGenerator.getNBFIX` on halogenated ligands.
    """

    ub_map, nbfix_map = _load_base_charmm_ub_and_nbfix_keys(base_xml_name)

    tree = ET.parse(ligand_ffxml_path)
    root = tree.getroot()
    changed = False

    seen_local_ub: set[tuple[str, str, str]] = set()
    for ub_force in list(root.findall("AmoebaUreyBradleyForce")):
        for ub in list(ub_force.findall("UreyBradley")):
            c1 = ub.attrib.get("class1", "")
            c2 = ub.attrib.get("class2", "")
            c3 = ub.attrib.get("class3", "")
            key = (c1, c2, c3)
            rev_key = (c3, c2, c1)
            if key in ub_map:
                base_d, base_k = ub_map[key]
                lig_d = float(ub.attrib.get("d", 0.0))
                lig_k = float(ub.attrib.get("k", 0.0))
                if not (
                    math.isclose(lig_d, base_d, rel_tol=1e-4, abs_tol=1e-7)
                    and math.isclose(lig_k, base_k, rel_tol=1e-4, abs_tol=1e-7)
                ):
                    _log.warning(
                        "Stripping base-duplicated CHARMM UreyBradley %s-%s-%s whose ligand parameters "
                        "(d=%g, k=%g) differ from base charmm36.xml (d=%g, k=%g).",
                        c1, c2, c3, lig_d, lig_k, base_d, base_k,
                    )
                ub_force.remove(ub)
                changed = True
            elif key in seen_local_ub:
                ub_force.remove(ub)
                changed = True
            else:
                seen_local_ub.add(key)
                seen_local_ub.add(rev_key)
        if len(ub_force) == 0:
            root.remove(ub_force)
            changed = True

    seen_local_nbfix: set[frozenset[str]] = set()
    for lj_force in list(root.findall("LennardJonesForce")):
        for nbfix in list(lj_force.findall("NBFixPair")):
            c1 = nbfix.attrib.get("class1", "")
            c2 = nbfix.attrib.get("class2", "")
            pair_key = frozenset((c1, c2))
            if pair_key in nbfix_map:
                base_sig, base_eps = nbfix_map[pair_key]
                lig_sig = float(nbfix.attrib.get("sigma", 0.0))
                lig_eps = float(nbfix.attrib.get("epsilon", 0.0))
                if not (
                    math.isclose(lig_sig, base_sig, rel_tol=1e-4, abs_tol=1e-7)
                    and math.isclose(lig_eps, base_eps, rel_tol=1e-4, abs_tol=1e-7)
                ):
                    _log.warning(
                        "Stripping base-duplicated CHARMM NBFixPair %s-%s whose ligand parameters "
                        "(sigma=%g, epsilon=%g) differ from base charmm36.xml (sigma=%g, epsilon=%g).",
                        c1, c2, lig_sig, lig_eps, base_sig, base_eps,
                    )
                lj_force.remove(nbfix)
                changed = True
            elif pair_key in seen_local_nbfix:
                lj_force.remove(nbfix)
                changed = True
            else:
                seen_local_nbfix.add(pair_key)

    if changed:
        tree.write(ligand_ffxml_path, encoding="utf-8")


def _openmm_version_string() -> str:
    import openmm
    return f"openmm {openmm.version.version}"


def _convert_charmm_ligand_to_ffxml(
    charmm_gui_project: CharmmGuiProject, output_path: Path, workspace: Path,
) -> tuple[str, NativeLigandParameters]:
    """
    Converts the CHARMM-GUI ligand's own CGenFF rtf/prm into a small,
    standalone OpenMM ffxml (DD-090) -- combined at load time with
    `openmmforcefields`'s own bundled `charmm/charmm36.xml`, never a
    second, separately-maintained CHARMM36 port. Base CGenFF rtf/prm
    are loaded alongside the ligand-specific ones so every atom type
    the ligand's own atom types borrow (not just the novel ones CGenFF
    generated for this molecule) resolves -- confirmed empirically
    (DD-090): converting `lig.rtf`/`lig.prm` alone silently drops any
    borrowed, non-novel atom type's nonbonded parameters.

    Real provenance, not fabricated: `lig.rtf`/`lig.prm` are the exact
    same real format as a ParamChem `.str` file (CHARMM-GUI's own split
    form of one) -- `cgenff_backend.py`'s own regexes (RESI penalty
    line, per-parameter penalty lines, CGenFF program/force-field
    version) are reused directly against their concatenated text,
    rather than re-deriving equivalent parsing logic here.
    """

    import parmed
    from parmed.openmm.parameters import OpenMMParameterSet

    resname = charmm_gui_project.ligand_resname

    charmm_params = parmed.charmm.CharmmParameterSet(
        str(charmm_gui_project.cgenff_rtf), str(charmm_gui_project.cgenff_prm),
        str(charmm_gui_project.ligand_rtf), str(charmm_gui_project.ligand_prm),
    )
    omm_params = OpenMMParameterSet.from_parameterset(charmm_params)
    omm_params.residues = {resname: omm_params.residues[resname]}
    omm_params.write(str(output_path), write_unused=False)
    _deduplicate_charmm_ligand_ffxml(output_path)

    ligand_text = charmm_gui_project.ligand_rtf.read_text(encoding="utf-8") + "\n" + charmm_gui_project.ligand_prm.read_text(encoding="utf-8")

    program_version_match = _CGENFF_PROGRAM_VERSION_RE.search(ligand_text)
    program_version = program_version_match.group(1) if program_version_match else "unknown"
    ff_version_match = _CGENFF_FF_VERSION_RE.search(ligand_text)
    ff_version = ff_version_match.group(1) if ff_version_match else "unknown"

    resi_match = _RESI_LINE_RE.search(ligand_text)
    if resi_match:
        net_charge = float(resi_match.group(2))
        aggregate_penalties = f"param penalty={resi_match.group(3)}; charge penalty={resi_match.group(4)}"
    else:
        net_charge = 0.0
        aggregate_penalties = "not reported"
    penalty_lines = tuple(_PARAM_PENALTY_LINE_RE.findall(ligand_text))

    workspace_rtf_path = workspace / "charmm_ligand.rtf"
    workspace_rtf_path.write_text(charmm_gui_project.ligand_rtf.read_text(encoding="utf-8"), encoding="utf-8")
    workspace_prm_path = workspace / "charmm_ligand.prm"
    workspace_prm_path.write_text(charmm_gui_project.ligand_prm.read_text(encoding="utf-8"), encoding="utf-8")

    native_parameters = NativeLigandParameters(
        backend_identity="charmm-gui",
        backend_tool_version=f"CGenFF program {program_version}",
        force_field_family="CHARMM",
        force_field_version=f"CGenFF {ff_version}",
        charge_method="CGenFF bond-charge-increment (analogy-derived), via CHARMM-GUI Ligand Reader",
        atom_typing_method="CGenFF",
        source=ParameterSource.PROVIDED,
        topology_path=workspace_rtf_path,
        coordinate_path=workspace_prm_path,
        parameter_quality_notes=penalty_lines,
        backend_run_diagnostics=f"CGenFF program version {program_version}; aggregate: {aggregate_penalties}",
        net_charge=net_charge,
    )
    return resname, native_parameters


def _system_net_charge(system: Any) -> float:
    """Real net charge, summed directly from the built System's own `NonbondedForce` -- never assumed/hardcoded."""

    for i in range(system.getNumForces()):
        force = system.getForce(i)
        if isinstance(force, NonbondedForce):
            total = 0.0
            for idx in range(force.getNumParticles()):
                charge, _, _ = force.getParticleParameters(idx)
                total += charge.value_in_unit(unit.elementary_charge)
            return round(total, 6)
    return 0.0


_OPENMM_ION_RESIDUE_NAMES = {"Na+": "NA", "K+": "K", "Cl-": "CL"}  # `_addIons` names residues element.symbol.upper()


def _count_residues_named(topology: Any, names: set[str]) -> dict[str, int]:
    counts = {name: 0 for name in names}
    for residue in topology.residues():
        if residue.name in counts:
            counts[residue.name] += 1
    return counts


# F-O1 (DD-371): a resumed production must continue the files the checkpoint belongs to.
#
# `loadCheckpoint` restores `Simulation.currentStep` to the LAST checkpoint, but the trajectory and the
# state table were written continuously, so after a kill they hold frames and rows past that step. The
# reporters were then reopened with `append=True` and wrote the same steps a second time: a 40-frame
# plan ended with 42 frames and a state table whose steps run 3000, 3500, 4000, 3500, 4000. DCD carries
# no time, so MDAnalysis invents a monotonic one and analysis ran on the discontinuous trajectory.

_DCD_BOX_RECORD_BYTES = 56  # 4 + 6 doubles + 4: the unit-cell record that precedes each periodic frame


def _dcd_layout(path: Path) -> tuple[int, int, int, bool]:
    """
    `(header_bytes, frame_bytes, n_frames, exact)` of a DCD file OpenMM wrote, with `n_frames` counted
    from the file's size (a process killed inside a write leaves the header count one ahead of a
    partial frame, so the count in the header is not trusted) and `exact` false when bytes trail the
    last whole frame. The layout is the one `openmm.app.DCDFile` writes: header 104 + comment block +
    8 bytes, then per frame three coordinate records, preceded by a unit-cell record when the header's
    box flag is set.
    """

    import struct

    data = Path(path).read_bytes()
    if len(data) < 108 or data[4:8] != b"CORD" or struct.unpack("<i", data[:4])[0] != 84:
        raise SimulationError(f"'{path}' is not a DCD file written by OpenMM.")
    box_flag = struct.unpack("<i", data[48:52])[0]
    comment_bytes = struct.unpack("<i", data[92:96])[0]
    n_atoms = struct.unpack("<i", data[104 + comment_bytes:108 + comment_bytes])[0]
    header_bytes = 104 + comment_bytes + 8
    frame_bytes = 3 * (8 + 4 * n_atoms) + (_DCD_BOX_RECORD_BYTES if box_flag else 0)
    n_frames, trailing = divmod(max(0, len(data) - header_bytes), frame_bytes)
    return header_bytes, frame_bytes, n_frames, trailing == 0


def _truncate_dcd_to_frames(path: Path, keep: int) -> int:
    """Cut an OpenMM DCD back to its first `keep` frames in place; returns the frames it held."""

    import struct

    header_bytes, frame_bytes, n_frames, exact = _dcd_layout(path)
    if n_frames < keep:
        raise SimulationError(
            f"'{path}' holds {n_frames} frames but the checkpoint was written after {keep}; the "
            "trajectory is behind the checkpoint and cannot be continued."
        )
    if n_frames > keep or not exact:
        with open(path, "r+b") as handle:
            handle.truncate(header_bytes + keep * frame_bytes)
            handle.seek(8)
            handle.write(struct.pack("<i", keep))
    return n_frames


def _truncate_state_table_to_step(path: Path, step: int) -> int:
    """Drop the rows of a `StateDataReporter` CSV written after `step`; returns the rows dropped."""

    lines = Path(path).read_text(encoding="utf-8").splitlines(keepends=True)
    kept, dropped = [], 0
    for line in lines:
        first = line.split(",", 1)[0].strip().strip('"')
        if line.lstrip().startswith("#") or not first.lstrip("-").isdigit() or int(first) <= step:
            kept.append(line)
        else:
            dropped += 1
    if dropped:
        Path(path).write_text("".join(kept), encoding="utf-8")
    return dropped


def _check_stage_continuity(
    stage: str, dcd_path: Optional[Path], state_path: Path, nsteps: int, report_interval: Optional[int],
) -> None:
    """
    After a stage: the trajectory holds exactly the planned frames and the state table's steps strictly
    increase. A resumed stage that duplicated or skipped output fails here, instead of being analysed.
    """

    if dcd_path is not None and report_interval:
        expected = nsteps // report_interval
        if expected == 0 and (not Path(dcd_path).exists() or Path(dcd_path).stat().st_size == 0):
            # A production shorter than one interval never reports, so `DCDReporter` leaves the 0-byte
            # file it opened: continuous, and nothing to count (DD-356 refuses such a run from a config).
            found, exact = 0, True
        else:
            _, _, found, exact = _dcd_layout(dcd_path)
        if found != expected or not exact:
            raise SimulationError(
                f"OpenMM stage '{stage}' wrote {found} trajectory frames for a plan of {expected}."
            )
    steps = []
    for line in Path(state_path).read_text(encoding="utf-8").splitlines():
        first = line.split(",", 1)[0].strip().strip('"')
        if first.lstrip("-").isdigit() and not line.lstrip().startswith("#"):
            steps.append(int(first))
    if any(later <= earlier for earlier, later in zip(steps, steps[1:])):
        raise SimulationError(
            f"OpenMM stage '{stage}': the state table's steps do not strictly increase "
            f"({steps[:12]}...), so a resumed run repeated output."
        )


class OpenMMPreparationBackend:
    """`PreparationBackend` (DD-079) conformer. Native OpenMM system-building -- never wraps GROMACS."""

    backend_identity = "openmm"

    def __init__(
        self, *, padding_nm: float = 1.0, ionic_strength_m: float = 0.15, platform_name: str = "CPU",
        small_molecule_forcefield_overrides: Optional[dict[str, str]] = None,
        protein_forcefield_files: tuple[str, ...] = _PROTEIN_FF_FILES,
        constraints: str = "h-bonds", cutoff_nm: Optional[float] = None,
    ):
        self.padding_nm = padding_nm
        self.ionic_strength_m = ionic_strength_m
        self.platform_name = platform_name
        # DD-301 (campaign F-3/F-4): `protocol.constraints` and
        # `protocol.advanced.cutoff_nm` are properties of the System built
        # HERE, so they must reach this backend. They used to be hard-coded
        # at every createSystem site and silently ignored, so `all-bonds` with
        # a 4 fs timestep ran with X-H constraints only. The default cutoff
        # is the fallback for a caller that builds this backend directly; a run
        # through `md run` always passes the declared cutoff or the force
        # field's own (DD-136, DD-330), see `md_run_orchestrator`.
        if constraints not in _CONSTRAINT_MAP:
            raise PreparationError(
                f"protocol.constraints={constraints!r} is not one of {sorted(_CONSTRAINT_MAP)} on engine: openmm."
            )
        if cutoff_nm is not None and not cutoff_nm > 0:
            raise PreparationError(f"protocol.advanced.cutoff_nm must be positive, got {cutoff_nm!r}.")
        self.constraints_name = constraints
        self.constraints = _CONSTRAINT_MAP[constraints]
        self.cutoff_nm = 1.0 if cutoff_nm is None else float(cutoff_nm)
        # D.5: explicit per-family override, e.g. {"OpenFF": "openff-2.1.0"}
        # -- takes precedence over both the real, derived-from-provenance
        # default (OpenFF) and the fixed fallback default (GAFF2/other).
        self.small_molecule_forcefield_overrides = dict(small_molecule_forcefield_overrides or {})
        # D.5: real "force-field expansion" -- the protein force field
        # (bundled OpenMM XML files, e.g. `amber14-all.xml`) is no longer
        # hardcoded at the call site; both current families
        # (GAFF2/OpenFF) already resolve to `amber14sb` in
        # `force_field_policy.py`'s own table, so there is no real
        # protein-FF mismatch to fix today, but a future protein force
        # field (DD-078's own named future axis, e.g. `charmm36.xml`
        # bundled with OpenMM) can be supplied here without a code
        # change, rather than only ever via a hardcoded module constant.
        self.protein_forcefield_files = tuple(protein_forcefield_files)

    def _resolve_solvation(self, solvation_config: Optional[Any]) -> tuple[OpenMMSolvation, dict]:
        """
        F-22 / DD-267: `(realisation, resolved_solvation record)`. With a
        `SolvationConfig` (every orchestrator call) the declared box type,
        margin, salt and ion species are honoured or refused -- never
        replaced by this backend's own constructor defaults. `None`
        (direct API use only) keeps the constructor's legacy values.
        """

        if solvation_config is not None:
            realisation = resolve_openmm_solvation(solvation_config)
            return realisation, dict(_solvation_provenance(solvation_config, "tip3p"))
        realisation = OpenMMSolvation(
            box_shape="cube", padding_nm=self.padding_nm, positive_ion="Na+",
            negative_ion="Cl-", ionic_strength_m=self.ionic_strength_m,
        )
        return realisation, {}

    def _add_solvent(
        self, modeller: Any, forcefield: Any, realisation: OpenMMSolvation,
        declared_positive: str, declared_negative: str,
    ) -> dict[str, int]:
        pos_res = _OPENMM_ION_RESIDUE_NAMES[realisation.positive_ion]
        neg_res = _OPENMM_ION_RESIDUE_NAMES[realisation.negative_ion]
        # Diffed before/after, so crystal ions already in the receptor are
        # never counted as added.
        before = _count_residues_named(modeller.topology, {pos_res, neg_res})
        modeller.addSolvent(
            _SolventRadiusForceFieldProxy(forcefield), model="tip3p",
            padding=realisation.padding_nm * unit.nanometer,
            boxShape=realisation.box_shape,
            positiveIon=realisation.positive_ion,
            negativeIon=realisation.negative_ion,
            ionicStrength=realisation.ionic_strength_m * unit.molar,
            neutralize=realisation.neutralize,
        )
        after = _count_residues_named(modeller.topology, {pos_res, neg_res})
        return {
            declared_positive: after[pos_res] - before[pos_res],
            declared_negative: after[neg_res] - before[neg_res],
        }

    def prepare_apo(
        self, receptor_path: Path, force_field_family: str, workspace: Path, *,
        solvation_config: Optional[Any] = None,
    ) -> PreparedSystem:
        workspace = Path(workspace)
        workspace.mkdir(parents=True, exist_ok=True)
        policy = get_receptor_policy(force_field_family, require_ff_dir=False)
        # D.6a real finding: `md_run_orchestrator.py` always resolves a
        # real `SolvationConfig` (`resolve_solvation_config` never
        # returns None, even when `solvation:` is omitted from YAML) and
        # passes it to BOTH backends uniformly. This backend previously
        # ignored it entirely (GROMACS: 54,988 atoms / 561.6 nm^3 box vs
        # OpenMM: 34,032 atoms / 358.0 nm^3). F-22 / DD-267: every
        # `SolvationConfig` field is now honoured or refused
        # (`solvation.resolve_openmm_solvation`); see DD-267 for the
        # padding = 2 * distance_nm mapping to `editconf -d`.
        realisation, solvation_record = self._resolve_solvation(solvation_config)
        declared_pos = solvation_config.ion_positive if solvation_config is not None else "NA"
        declared_neg = solvation_config.ion_negative if solvation_config is not None else "CL"

        charmm_fp_parts = (
            (_SOLVENT_VDW_FIX_VERSION,)
            if any("charmm" in str(ff).lower() for ff in self.protein_forcefield_files)
            else ()
        )
        fingerprint = self._input_fingerprint(
            "apo", force_field_family, _file_digest(receptor_path), solvation_record, realisation.provenance(),
            *charmm_fp_parts,
        )
        reused = self._reuse_prepared_system(workspace, fingerprint, receptor_path=receptor_path)
        if reused is not None:
            return reused

        pdb = PDBFile(str(receptor_path))
        forcefield = ForceField(*self.protein_forcefield_files)
        modeller = Modeller(pdb.topology, pdb.positions)
        # Real, necessary step, found empirically (not assumed): some
        # residues in Dock2MD's receptor PDBs already carry partial,
        # protonation-state-specific hydrogens (e.g. histidine HD1,
        # reflecting a tautomer choice GROMACS's own `pdb2gmx` already
        # made) while others carry none at all -- calling
        # `addHydrogens()` directly on this mixed state raises real
        # template-matching conflicts (confirmed: "HIS... has 1 H-N bond
        # too many"). Stripping every existing hydrogen first and
        # re-adding uniformly at pH 7.0 avoids the conflict, at a real,
        # honest cost: OpenMM's own default protonation-state choice
        # (e.g. for histidine tautomers) may differ from whatever
        # GROMACS's `pdb2gmx` originally chose for this file. Flagged as
        # a known limitation, not silently resolved as equivalent.
        hydrogens = [atom for atom in modeller.topology.atoms() if atom.element == element.hydrogen]
        modeller.delete(hydrogens)
        _refuse_nucleic_acid_residues(modeller)
        _refuse_bridged_chain_gaps(modeller)
        terminal_caps = _cap_missing_c_terminal_oxt(modeller)
        with _explain_receptor_template_failures(modeller, catch_zero_division=True):
            modeller.addHydrogens(forcefield, pH=7.0)
        ions_added = self._add_solvent(modeller, forcefield, realisation, declared_pos, declared_neg)
        # PME + periodic box: a solvated system needs periodic boundary
        # conditions for a barostat (npt/production) to apply at all --
        # found empirically ("A barostat cannot be used with a
        # non-periodic system") when `nonbondedMethod` was left at
        # `createSystem`'s own default (`NoCutoff`). The cutoff is `self.cutoff_nm`:
        # through `md run` the declared one or the force field's own, as under
        # GROMACS (DD-330); 1.0 nm only for a caller that builds this backend
        # directly. DD-071 documents that no single value is universal.
        with _explain_receptor_template_failures(modeller):
            system = forcefield.createSystem(
                modeller.topology, nonbondedMethod=PME, nonbondedCutoff=self.cutoff_nm * unit.nanometer,
                constraints=self.constraints, rigidWater=True,
            )

        return self._write_prepared_system(
            modeller, system, workspace, force_field_family=force_field_family,
            water_model=policy.water_model, receptor_path=receptor_path,
            solvation_record=solvation_record, realisation=realisation, ions_added=ions_added,
            terminal_caps=terminal_caps, input_fingerprint=fingerprint,
        )

    def prepare(
        self, receptor_path: Path, ligand_topology: NativeLigandParameters,
        docked_ligand_mol: Any, workspace: Path, *,
        solvation_config: Optional[Any] = None,
    ) -> PreparedSystem:
        """
        DD-088: uses `openmmforcefields.generators.SystemGenerator` as
        the one real mechanism for combining the protein's bundled
        force field with the ligand's own force field into one
        `System` -- not a manual `Modeller`+`ForceField` merge (no
        real community pattern exists for that without
        `openmm-forcefields`; DD-088's own "Rejected" section).

        Real, empirically-verified ordering (a plain `ForceField`
        cannot be used for `addHydrogens`/`addSolvent` once the ligand
        is in the topology -- confirmed directly: `Modeller.addSolvent`
        raises a template-matching error for the ligand's own residue
        when using a `ForceField` that never had the ligand registered.
        `SystemGenerator.forcefield` is already ligand-template-aware
        once `molecules=[...]` is passed to its constructor, so it is
        used for every step, not just the final `create_system` call):
        `SystemGenerator` construction (ligand template registered) ->
        rebuild protein hydrogens via `system_generator.forcefield` ->
        merge ligand topology/positions -> solvate via the SAME
        `system_generator.forcefield` -> `create_system`.
        """

        if ligand_topology.force_field_family not in _SUPPORTED_LIGAND_FAMILIES:
            raise PreparationError(
                f"OpenMMPreparationBackend does not yet support "
                f"force_field_family={ligand_topology.force_field_family!r} -- only "
                f"{sorted(_SUPPORTED_LIGAND_FAMILIES)} are implemented this checkpoint "
                "(DD-088). CGenFF's native format (CHARMM .str/.mol2) is not "
                "SystemGenerator-consumable input -- a real, separate, unstarted "
                "conversion problem, not attempted here.",
            )

        workspace = Path(workspace)
        workspace.mkdir(parents=True, exist_ok=True)
        # Same F-22 / DD-267 solvation resolution as `prepare_apo` -- see
        # that method's own comment. Resolved before any SystemGenerator
        # work, so a refusal costs nothing.
        realisation, solvation_record = self._resolve_solvation(solvation_config)
        declared_pos = solvation_config.ion_positive if solvation_config is not None else "NA"
        declared_neg = solvation_config.ion_negative if solvation_config is not None else "CL"

        from rdkit import Chem

        charmm_fp_parts = (
            (_SOLVENT_VDW_FIX_VERSION,)
            if any("charmm" in str(ff).lower() for ff in self.protein_forcefield_files)
            else ()
        )
        fingerprint = self._input_fingerprint(
            "complex", _file_digest(receptor_path), Chem.MolToMolBlock(docked_ligand_mol),
            ligand_topology.force_field_family, ligand_topology.net_charge,
            _resolve_small_molecule_forcefield(ligand_topology, self.small_molecule_forcefield_overrides),
            solvation_record, realisation.provenance(), *charmm_fp_parts,
        )
        reused = self._reuse_prepared_system(
            workspace, fingerprint, receptor_path=receptor_path, ligand_topology=ligand_topology,
        )
        if reused is not None:
            return reused

        from openff.toolkit import Molecule

        # DD-088: built fresh from the already-chemically-validated
        # RDKit mol Dock2MD's own docking->complex boundary produced
        # (the SAME real object every backend receives, DD-063A's own
        # "no re-perception" invariant) -- NOT read back from
        # `ligand_topology`'s own prmtop/inpcrd files, which would
        # require a real, separate prmtop->Molecule reconstruction this
        # checkpoint does not attempt.
        ligand_molecule = Molecule.from_rdkit(
            _ensure_ligand_atoms_have_residue_info(docked_ligand_mol), allow_undefined_stereo=True,
        )
        ligand_omm_topology = ligand_molecule.to_topology().to_openmm()
        ligand_positions = ligand_molecule.conformers[0].to_openmm()

        small_molecule_forcefield = _resolve_small_molecule_forcefield(
            ligand_topology, self.small_molecule_forcefield_overrides,
        )
        system_generator_cls = _import_system_generator()
        system_generator = system_generator_cls(
            forcefields=list(self.protein_forcefield_files),
            small_molecule_forcefield=small_molecule_forcefield,
            forcefield_kwargs={"constraints": self.constraints, "rigidWater": True},
            periodic_forcefield_kwargs={
                "nonbondedMethod": PME, "nonbondedCutoff": self.cutoff_nm * unit.nanometer,
            },
            molecules=[ligand_molecule],
        )

        pdb = PDBFile(str(receptor_path))
        modeller = Modeller(pdb.topology, pdb.positions)
        # Same real, necessary hydrogen-strip-and-rebuild step as
        # `prepare_apo` (see that method's own comment for why) -- using
        # `system_generator.forcefield` here, not a separate plain
        # `ForceField`, so the SAME object stays usable for `addSolvent`
        # after the ligand is merged in below.
        hydrogens = [atom for atom in modeller.topology.atoms() if atom.element == element.hydrogen]
        modeller.delete(hydrogens)
        _refuse_nucleic_acid_residues(modeller)
        _refuse_bridged_chain_gaps(modeller)
        terminal_caps = _cap_missing_c_terminal_oxt(modeller)
        with _explain_receptor_template_failures(modeller, catch_zero_division=True):
            modeller.addHydrogens(system_generator.forcefield, pH=7.0)

        modeller.add(ligand_omm_topology, ligand_positions)

        ions_added = self._add_solvent(
            modeller, system_generator.forcefield, realisation, declared_pos, declared_neg,
        )

        with _explain_receptor_template_failures(modeller):
            system = system_generator.create_system(modeller.topology)

        policy = get_receptor_policy(ligand_topology.force_field_family, require_ff_dir=False)
        return self._write_prepared_system(
            modeller, system, workspace, force_field_family=ligand_topology.force_field_family,
            water_model=policy.water_model, receptor_path=receptor_path,
            ligand_topology=ligand_topology,
            solvation_record=solvation_record, realisation=realisation, ions_added=ions_added,
            terminal_caps=terminal_caps, input_fingerprint=fingerprint,
        )

    def prepare_charmm(
        self, charmm_gui_project: CharmmGuiProject, workspace: Path, *,
        solvation_config: Optional[Any] = None,
    ) -> PreparedSystem:
        """
        DD-090: a second, independent preparation mechanism from
        `prepare()`'s DD-088 `SystemGenerator`-based one -- GAFF2/OpenFF
        untouched by this method. Reuses `openmmforcefields`'s own
        bundled, pre-converted `charmm/charmm36.xml` (protein + base
        CGenFF + water + ions) plus a per-run, ParmEd-converted
        ligand-only ffxml (`_convert_charmm_ligand_to_ffxml`) -- both
        combine into a normal `app.ForceField`, which plugs directly
        into the SAME `Modeller`-based solvation `prepare_apo` already
        uses (see that method's own comment for the real box-size-
        parity fix this shares). Structure comes from
        `charmm_gui_project.complex_pdb`/`.ligand_sdf`, never from a
        plain Dock2MD receptor.pdb -- confirmed real (DD-090): CHARMM36's
        own residue templates require an N-/C-terminal patch a bare PDB
        does not supply, which CHARMM-GUI's PDB Reader already applied.
        """

        workspace = Path(workspace)
        workspace.mkdir(parents=True, exist_ok=True)
        # Same F-22 / DD-267 solvation resolution as `prepare_apo`.
        realisation, solvation_record = self._resolve_solvation(solvation_config)
        declared_pos = solvation_config.ion_positive if solvation_config is not None else "NA"
        declared_neg = solvation_config.ion_negative if solvation_config is not None else "CL"

        switch_distance_nm, use_dispersion_correction = _resolve_charmm_nonbonded_policy(self.cutoff_nm)

        ligand_ffxml_path = workspace / "charmm_ligand.xml"
        ligand_resname, ligand_native_parameters = _convert_charmm_ligand_to_ffxml(
            charmm_gui_project, ligand_ffxml_path, workspace,
        )

        try:
            forcefield = ForceField("charmm/charmm36.xml", str(ligand_ffxml_path))
        except ValueError as exc:
            if "charmm/charmm36.xml" in str(exc) and importlib.util.find_spec("openmmforcefields") is None:
                raise DependencyMissingError(
                    "openmmforcefields is not installed in the active Python environment.",
                    expected="openmmforcefields (provides charmm/charmm36.xml for OpenMM CHARMM-GUI preparation)",
                    found=f"ValueError: {exc}",
                    fix_suggestion=(
                        "Install openmmforcefields via environment.yml / environment-md-openmm.yml "
                        "(Linux and macOS). On Windows, run CHARMM-GUI OpenMM preparation inside WSL2."
                    ),
                ) from exc
            raise

        fingerprint = self._input_fingerprint(
            "charmm", *(_file_digest(path) for path in (
                charmm_gui_project.complex_pdb, charmm_gui_project.ligand_sdf, charmm_gui_project.ligand_rtf,
                charmm_gui_project.ligand_prm, charmm_gui_project.cgenff_rtf, charmm_gui_project.cgenff_prm,
            )),
            solvation_record, realisation.provenance(), switch_distance_nm, use_dispersion_correction,
            _SOLVENT_VDW_FIX_VERSION, _CHARMM_FFXML_DEDUP_VERSION,
        )
        reused = self._reuse_prepared_system(
            workspace, fingerprint, receptor_path=charmm_gui_project.complex_pdb,
            ligand_topology=ligand_native_parameters,
        )
        if reused is not None:
            return reused

        pdb = PDBFile(str(charmm_gui_project.complex_pdb))
        modeller = Modeller(pdb.topology, pdb.positions)
        ligand_residues = [res for res in modeller.topology.residues() if res.name == ligand_resname]
        if not ligand_residues:
            raise PreparationError(
                f"No residue named {ligand_resname!r} (from '{charmm_gui_project.ligand_rtf}') found in "
                f"'{charmm_gui_project.complex_pdb}' -- the CHARMM-GUI project's own PDB and ligand "
                "topology disagree about the ligand's residue name.",
            )
        if len(ligand_residues) != 1:
            raise PreparationError(
                f"Expected exactly one {ligand_resname!r} residue in "
                f"'{charmm_gui_project.complex_pdb}', found {len(ligand_residues)}.",
            )
        ligand_residue = ligand_residues[0]
        # DD-125 real bug fix: capture the ligand's REAL, protein-bound
        # positions from the complex PDB before deleting it. Confirmed
        # empirically (a VAL-007 real OpenMM comparison run's ligand sitting
        # at the coordinate origin, ~30 A from the protein, throughout an
        # entire production trajectory): `charmm_gui_project.ligand_sdf` is
        # CHARMM-GUI's own STANDALONE ligand-modeler export, in its own
        # small, self-centered local coordinate frame with no relation to
        # the complex's real frame -- it must supply chemistry (bond order,
        # below) but never positions.
        complex_ligand_atoms = list(ligand_residue.atoms())
        complex_ligand_positions = [pdb.positions[atom.index] for atom in complex_ligand_atoms]
        modeller.delete(ligand_residues)

        # Same real, necessary hydrogen-strip-and-rebuild step as
        # `prepare_apo` (protein only) -- the ligand's own hydrogens are
        # never stripped in the first place (they are re-added correct,
        # via the SDF merge below), unlike the GAFF2/OpenFF path's own
        # full strip: found empirically (DD-090) that CHARMM's ligand
        # hydrogens are fixed, already CGenFF-parameterized atoms with
        # no rebuild rule in `addHydrogens`' internal per-residue
        # database.
        terminal_caps = _prepare_charmm_receptor(modeller, forcefield)

        # Ligand bond connectivity from its own chemically-complete SDF
        # (DD-090, same DD-083 pattern `reference_ligand.sdf` already
        # uses elsewhere) -- never from the complex PDB's `CONECT`
        # records, confirmed real PDBs (including CHARMM-GUI's own)
        # carry none for HETATM residues.
        from openff.toolkit import Molecule
        from rdkit import Chem

        lig_path = Path(charmm_gui_project.ligand_sdf)
        suffix = lig_path.suffix.lower()
        rdkit_mol = None
        if suffix == ".mol2":
            try:
                from .parser import LigandParser
                from .rdkit_utils import RDKitTopologyExtractor

                parsed_lig = LigandParser().parse(lig_path)
                rdkit_mol = RDKitTopologyExtractor.to_rdkit(parsed_lig)
            except Exception:
                rdkit_mol = None
            if rdkit_mol is None:
                rdkit_mol = Chem.MolFromMol2File(str(lig_path), removeHs=False)
        elif suffix == ".mol":
            rdkit_mol = Chem.MolFromMolFile(str(lig_path), removeHs=False)
        else:
            supplier = Chem.SDMolSupplier(str(lig_path), removeHs=False)
            rdkit_mol = supplier[0] if len(supplier) > 0 else None
        if rdkit_mol is None:
            raise PreparationError(
                f"Could not read RDKit molecule from CHARMM-GUI ligand reference '{lig_path}'."
            )
        ligand_molecule = Molecule.from_rdkit(rdkit_mol, allow_undefined_stereo=True)
        ligand_omm_topology = ligand_molecule.to_topology().to_openmm()

        # DD-125: the SDF's own conformer positions are deliberately never
        # used (see the comment at `complex_ligand_positions`'s capture,
        # above) -- only its bond order/chemistry. Mapping onto the real
        # complex positions by atom order/element requires that order to
        # actually correspond between the two files; verified per-atom
        # (never assumed) rather than trusting CHARMM-GUI's export
        # convention blindly.
        ligand_omm_atoms = list(ligand_omm_topology.atoms())
        if len(ligand_omm_atoms) != len(complex_ligand_atoms):
            raise PreparationError(
                f"CHARMM-GUI's ligand SDF ('{charmm_gui_project.ligand_sdf}', "
                f"{len(ligand_omm_atoms)} atoms) and the complex PDB's "
                f"{ligand_resname!r} residue ('{charmm_gui_project.complex_pdb}', "
                f"{len(complex_ligand_atoms)} atoms) disagree on atom count -- "
                "cannot map real protein-bound positions onto the SDF's chemistry "
                "by atom order.",
            )
        for index, (sdf_atom, complex_atom) in enumerate(zip(ligand_omm_atoms, complex_ligand_atoms)):
            if sdf_atom.element is None or complex_atom.element is None or sdf_atom.element.symbol != complex_atom.element.symbol:
                raise PreparationError(
                    f"Atom order mismatch between '{charmm_gui_project.ligand_sdf}' and the complex "
                    f"PDB's {ligand_resname!r} residue at position {index}: SDF element "
                    f"{sdf_atom.element}, complex element {complex_atom.element}. CHARMM-GUI's "
                    "ligand SDF and complex PDB do not preserve a deterministic atom "
                    "correspondence for this project -- positions cannot be safely mapped "
                    "by atom order.",
                )

        residues_before_add = set(modeller.topology.residues())
        modeller.add(ligand_omm_topology, complex_ligand_positions)
        # The merged ligand residue's name is restored to `ligand_resname`
        # (real bug, found alongside DD-125's coordinate fix): `Molecule.
        # from_rdkit(rdkit_mol)` on an SDF with no PDBResidueInfo carries no
        # residue name, so `.to_topology().to_openmm()` defaults to `UNK`
        # -- purely cosmetic (ligand-atom selection was never affected,
        # since callers resolve the ligand residue independently), but
        # left correct rather than silently shipping a wrong name into
        # every downstream report/analysis. Restricted to the residue(s)
        # `modeller.add` just introduced -- never a blanket rename, in case
        # an unrelated pre-existing `UNK` residue is ever present.
        for residue in modeller.topology.residues():
            if residue not in residues_before_add and residue.name == "UNK":
                residue.name = ligand_resname

        ions_added = self._add_solvent(modeller, forcefield, realisation, declared_pos, declared_neg)

        create_kwargs: dict[str, Any] = {
            "nonbondedMethod": PME,
            "nonbondedCutoff": self.cutoff_nm * unit.nanometer,
            "constraints": self.constraints,
            "rigidWater": True,
        }
        if switch_distance_nm is not None:
            create_kwargs["switchDistance"] = switch_distance_nm * unit.nanometer
        with _explain_receptor_template_failures(modeller, force_field="CHARMM36"):
            system = forcefield.createSystem(modeller.topology, **create_kwargs)
        _apply_charmm_dispersion_correction(system, use_dispersion_correction=use_dispersion_correction)

        return self._write_prepared_system(
            modeller, system, workspace, force_field_family="CHARMM",
            water_model="tip3p", receptor_path=charmm_gui_project.complex_pdb,
            ligand_topology=ligand_native_parameters,
            solvation_record=solvation_record, realisation=realisation, ions_added=ions_added,
            receptor_force_field="charmm/charmm36.xml (openmmforcefields bundled)",
            terminal_caps=terminal_caps, input_fingerprint=fingerprint,
        )

    def _input_fingerprint(self, *parts: Any) -> str:
        """
        DD-306 (campaign F-9): a digest of everything that determines the system
        built here -- the route's own inputs (`parts`) plus this backend's force
        field, constraint and cutoff choices and the OpenMM version.
        """

        payload = json.dumps(
            [list(self.protein_forcefield_files), self.constraints_name, self.cutoff_nm,
             _openmm_version_string(), *parts],
            sort_keys=True, default=str,
        )
        return hashlib.sha256(payload.encode("utf-8")).hexdigest()

    def _reuse_prepared_system(
        self, workspace: Path, fingerprint: str, *, receptor_path: Path,
        ligand_topology: Optional[NativeLigandParameters] = None,
    ) -> Optional[PreparedSystem]:
        """
        DD-306 (campaign F-9): the `PreparedSystem` of an earlier preparation of
        IDENTICAL inputs in this workspace, or None.

        `Modeller` is not deterministic: three preparations of one receptor gave
        three different systems (33,705 / 33,761 / 33,764 atoms), because hydrogen
        placement and solvation both draw random numbers. `md run --resume`
        re-runs preparation, so it replaced `prep/system.pdb` and `system.xml`
        under a finished trajectory, and the analysis then refused the pair ("The
        topology and DCD trajectory files don't have the same number of atoms").
        A system that already exists for these inputs is therefore the system, and
        is reused, never regenerated.
        """

        record_path = workspace / "prepared.json"
        topology_path, coordinate_path = workspace / "system.xml", workspace / "system.pdb"
        record = None
        if record_path.exists() and topology_path.exists() and coordinate_path.exists():
            try:
                topo_size = topology_path.stat().st_size
                coord_size = coordinate_path.stat().st_size
                if topo_size > 0 and coord_size > 0:
                    loaded = json.loads(record_path.read_text(encoding="utf-8"))
                    if isinstance(loaded, dict):
                        record = loaded
            except (OSError, UnicodeDecodeError, ValueError, TypeError):
                record = None

        required_keys = {
            "input_fingerprint", "receptor_force_field", "ions_added",
            "gmx_version", "resolved_solvation", "force_field_family",
            "water_model", "net_charge",
        }
        reusable = (
            record is not None
            and record.get("input_fingerprint") == fingerprint
            and required_keys.issubset(record.keys())
            and isinstance(record.get("ions_added"), dict)
        )
        if reusable:
            try:
                if "system_xml_bytes" in record and topology_path.stat().st_size != record["system_xml_bytes"]:
                    reusable = False
                if reusable and "system_pdb_bytes" in record and coordinate_path.stat().st_size != record["system_pdb_bytes"]:
                    reusable = False
                if reusable and "system_xml_sha256" in record and _file_digest(topology_path) != record["system_xml_sha256"]:
                    reusable = False
                if reusable and "system_pdb_sha256" in record and _file_digest(coordinate_path) != record["system_pdb_sha256"]:
                    reusable = False
            except OSError:
                reusable = False

        if not reusable:
            # Not reusing: a regeneration is about to overwrite these files, so the
            # old record must not survive to vouch for a half-written new system.
            record_path.unlink(missing_ok=True)
            (workspace / "terminal_caps.json").unlink(missing_ok=True)  # stale if the inputs changed
            return None
        _log.info(
            "Reusing the prepared system in %s: an earlier preparation of identical inputs exists, and "
            "OpenMM solvation is not deterministic, so rebuilding it would not reproduce it.", workspace,
        )
        provenance = PreparationProvenance(
            ligand_topology=ligand_topology,
            receptor_source_path=Path(receptor_path),
            receptor_force_field=record["receptor_force_field"],
            ions_added=dict(record["ions_added"]),
            gmx_version=record["gmx_version"],
            resolved_solvation=record["resolved_solvation"],
        )
        return PreparedSystem(
            topology_path=topology_path, coordinate_path=coordinate_path,
            force_field_family=record["force_field_family"], water_model=record["water_model"],
            declared_net_charge=record["net_charge"], actual_net_charge=record["net_charge"],
            provenance=provenance,
        )

    def _write_prepared_system(
        self, modeller: Modeller, system: Any, workspace: Path, *,
        force_field_family: str, water_model: str, receptor_path: Path,
        ligand_topology: Optional[NativeLigandParameters] = None,
        solvation_record: Optional[dict] = None,
        realisation: Optional[OpenMMSolvation] = None,
        ions_added: Optional[dict[str, int]] = None,
        receptor_force_field: str = "amber14-all.xml (OpenMM bundled)",
        terminal_caps: Optional[list[dict]] = None,
        input_fingerprint: Optional[str] = None,
    ) -> PreparedSystem:
        topology_path = workspace / "system.xml"
        topology_path.write_text(XmlSerializer.serialize(system), encoding="utf-8")
        if terminal_caps:
            # `PreparationProvenance` is frozen (DD-079), so a repair to the
            # input is recorded beside the system it changed, never silently.
            (workspace / "terminal_caps.json").write_text(
                json.dumps({"added_oxt": terminal_caps}, indent=2) + "\n", encoding="utf-8",
            )
        coordinate_path = workspace / "system.pdb"
        # D.6a real bug fix, found running a real protein-ligand complex
        # comparison: `PDBFile.writeFile(..., keepIds=True)` requires
        # every `Residue.id` to be a string (it calls `len(res.id)`
        # internally) -- true for every residue OpenMM itself builds,
        # but `Modeller.add(ligand_omm_topology, ligand_positions)`
        # (used only on the complex-mode path, `prepare()`, never
        # `prepare_apo()`) confirmed to leave the merged ligand
        # residue's own `id` as a plain `int` (e.g. `167`, not `'167'`)
        # -- a real `openmm.app.Modeller` merge-numbering behavior, not
        # a Dock2MD bug in `ligand_omm_topology` itself (that topology's
        # own `res.id` was already confirmed a string before the merge).
        # Coerced to `str` for every residue, not just the ligand's, in
        # case a future merge path hits the same thing elsewhere.
        for res in modeller.topology.residues():
            if not isinstance(res.id, str):
                res.id = str(res.id)
        with open(coordinate_path, "w", encoding="utf-8") as fh:
            PDBFile.writeFile(modeller.topology, modeller.positions, fh, keepIds=True)

        # Real, computed directly from the built System's own
        # NonbondedForce -- never hardcoded 0.0. `declared`/`actual` are
        # reported equal (unlike the GROMACS path's own pre-/post-
        # neutralization split): `Modeller.addSolvent`'s own
        # `neutralize=True` default already balances the system
        # in-place, and no pre-neutralization snapshot is taken here --
        # a real, honest simplification, not a hidden loss of the
        # GROMACS path's finer-grained record.
        net_charge = _system_net_charge(system)

        provenance = PreparationProvenance(
            # DD-088: a bare NativeLigandParameters, not None, when a
            # real ligand was parameterized -- keeps PreparedSystem.
            # has_ligand honest for a real complex-mode OpenMM run (see
            # PreparationProvenance's own widened type, preparation_engine.py).
            ligand_topology=ligand_topology,
            receptor_source_path=Path(receptor_path),
            receptor_force_field=receptor_force_field,
            # F-22 / DD-267: real counts, diffed before/after addSolvent,
            # keyed by the DECLARED (GROMACS-vocabulary) ion names.
            ions_added=dict(ions_added or {}),
            # Known limitation, not silently hidden: this field is
            # named for GROMACS (PreparationProvenance predates the
            # engine-neutral refactor and DD-079 explicitly freezes it
            # unchanged). Populated with OpenMM's own version string
            # rather than left as a lie ("unknown"/a fabricated GROMACS
            # version) -- see DD-079's own implementation status note.
            gmx_version=_openmm_version_string(),
            # F-22 / DD-267: the SAME six keys GROMACS records
            # (`_solvation_provenance`) when a SolvationConfig was declared,
            # plus the `openmm_*` realisation actually passed to addSolvent.
            # With no SolvationConfig (direct API use) only `water_model`
            # and the `openmm_*` keys -- nothing was declared in GROMACS's
            # vocabulary, so nothing is recorded under its key names.
            resolved_solvation=(
                {**(solvation_record or {}), "water_model": water_model, **realisation.provenance()}
                if realisation is not None else None
            ),
        )

        if input_fingerprint is not None:
            # Written last, so an interrupted preparation never leaves a record
            # that vouches for half-written files (DD-306).
            (workspace / "prepared.json").write_text(json.dumps({
                "input_fingerprint": input_fingerprint,
                "force_field_family": force_field_family, "water_model": water_model,
                "net_charge": net_charge, "receptor_force_field": receptor_force_field,
                "ions_added": dict(ions_added or {}), "gmx_version": provenance.gmx_version,
                "resolved_solvation": provenance.resolved_solvation,
                "system_xml_sha256": _file_digest(topology_path),
                "system_pdb_sha256": _file_digest(coordinate_path),
                "system_xml_bytes": topology_path.stat().st_size,
                "system_pdb_bytes": coordinate_path.stat().st_size,
            }, indent=2, default=str) + "\n", encoding="utf-8")

        return PreparedSystem(
            topology_path=topology_path, coordinate_path=coordinate_path,
            force_field_family=force_field_family, water_model=water_model,
            declared_net_charge=net_charge, actual_net_charge=net_charge,
            provenance=provenance,
        )


class OpenMMSimulationBackend:
    """
    `SimulationBackend` (DD-079) conformer. Matches DD-079's literal
    `plan: ExecutionPlan` signature exactly, unmodified -- OpenMM has no
    per-stage user-configurable thermostat/barostat algorithm choice
    yet, so it needs no `GromacsExecutionPlan`-style realization
    companion this checkpoint (see `backend_protocols.py`).
    """

    backend_identity = "openmm"

    def __init__(
        self, *, platform_name: str = "CPU", friction_per_ps: float = 1.0,
        checkpoint_interval_steps: int = 5000, state_report_interval_steps: int = 500,
    ):
        self.platform_name = platform_name
        self.friction_per_ps = friction_per_ps
        # D.5: how often (in integrator steps) a checkpoint is saved
        # DURING nvt/npt/production, not just once at stage end -- real
        # crash-interruption resume needs *something recent* to resume
        # from; a single end-of-stage checkpoint means a crash mid-stage
        # loses the entire stage. Small in tests (exercises the periodic
        # path for real against a tiny protocol), large for real runs
        # (checkpointing has real, if small, overhead).
        self.checkpoint_interval_steps = checkpoint_interval_steps
        # D.6a: how often a `StateDataReporter` row (step/potential/
        # kinetic/temperature/volume/density) is written for nvt/npt/
        # production. Real gap this closes: before this, the only way
        # to see temperature/density/energy for an OpenMM run was a
        # single-point snapshot recomputed after the fact from a stage's
        # final `state.xml` -- no intra-stage trend existed at all
        # (unlike GROMACS's own `.edr`, which the real GROMACS-vs-OpenMM
        # apo comparison used for its own per-stage averages/RMSD).
        # Independent of `checkpoint_interval_steps` -- a state-data row
        # is far cheaper than a full checkpoint, so a finer interval is
        # reasonable by default.
        self.state_report_interval_steps = state_report_interval_steps

    def run_all_stages(
        self, prepared_system: PreparedSystem, plan: ExecutionPlan,
        workspace: Path, *, compound_id: Optional[str] = None,
        ledger: Optional[Any] = None,
        resume_from: Optional[ResumePoint] = None,
    ) -> SimulationRun:
        workspace = Path(workspace)
        workspace.mkdir(parents=True, exist_ok=True)
        run = SimulationRun()

        system = XmlSerializer.deserialize(Path(prepared_system.topology_path).read_text(encoding="utf-8"))
        topology = PDBFile(str(prepared_system.coordinate_path)).topology

        completed_stages: frozenset[str] = frozenset()
        interrupted_stage: Optional[str] = None

        if resume_from is not None:
            completed_stages = resume_from.completed_stages
            interrupted_stage = resume_from.interrupted_stage
            run.authoritative_state = resume_from.authoritative_state
            for stage in completed_stages:
                run.stage_status[stage] = "completed"
            # `resume_from.authoritative_state.coordinate_path` is one of
            # THIS backend's own `saveState()` outputs (a real `State`
            # object serialized via `XmlSerializer`, not a PDB) --
            # `XmlSerializer.deserialize` reads it back as a real `State`,
            # confirmed empirically to round-trip positions/velocities/box
            # exactly.
            state_obj = XmlSerializer.deserialize(Path(resume_from.authoritative_state.coordinate_path).read_text(encoding="utf-8"))
            positions = state_obj.getPositions()
            velocities = state_obj.getVelocities()
            box_vectors = state_obj.getPeriodicBoxVectors()
        else:
            pdb = PDBFile(str(prepared_system.coordinate_path))
            positions = pdb.positions
            velocities = None
            box_vectors = topology.getPeriodicBoxVectors()

        for stage in _STAGE_ORDER:
            if stage in completed_stages:
                continue
            try:
                positions, velocities, box_vectors = self._run_stage(
                    stage, plan, system, topology, positions, velocities, box_vectors, workspace, run,
                    compound_id=compound_id, ledger=ledger,
                    attempt_continuation=(stage == interrupted_stage),
                )
            except Exception as exc:
                run.stage_status[stage] = "failed"
                raise SimulationError(f"OpenMM stage '{stage}' failed: {exc}") from exc

        return run

    def _run_stage(
        self, stage: str, plan: ExecutionPlan, system: Any, topology: Any,
        positions: Any, velocities: Any, box_vectors: Any, workspace: Path, run: SimulationRun,
        *, compound_id: Optional[str], ledger: Optional[Any], attempt_continuation: bool = False,
    ) -> tuple[Any, Any, Any]:
        # D.5: mirrors GROMACS's own SimulationEngine._run_stage exactly --
        # a "running" row written BEFORE this stage starts (the one real
        # signal an external kill leaves behind, since a killed process
        # never reaches either terminal-row write path below), then
        # "completed"/"failed" after.
        if ledger is not None and compound_id is not None:
            ledger.write_row(
                compound_id=compound_id, stage=stage, status="running",
                coordinate_path=None, checkpoint_path=None,
                wall_seconds=0.0, exit_code=-1,
                timestamp_utc=datetime.now(timezone.utc).isoformat(),
            )
        try:
            result = self._run_stage_unguarded(
                stage, plan, system, topology, positions, velocities, box_vectors, workspace, run,
                attempt_continuation=attempt_continuation,
            )
        except Exception:
            if ledger is not None and compound_id is not None:
                wall = sum(r.wall_seconds for r in run.commands_executed if r.stage == stage)
                ledger.write_row(
                    compound_id=compound_id, stage=stage, status="failed",
                    coordinate_path=None, checkpoint_path=None,
                    wall_seconds=wall, exit_code=-1,
                    timestamp_utc=datetime.now(timezone.utc).isoformat(),
                )
            raise

        if ledger is not None and compound_id is not None:
            wall = sum(r.wall_seconds for r in run.commands_executed if r.stage == stage)
            ledger.write_row(
                compound_id=compound_id, stage=stage, status="completed",
                coordinate_path=run.authoritative_state.coordinate_path,
                checkpoint_path=run.authoritative_state.checkpoint_path,
                wall_seconds=wall, exit_code=0,
                timestamp_utc=datetime.now(timezone.utc).isoformat(),
            )
        return result

    def _run_stage_unguarded(
        self, stage: str, plan: ExecutionPlan, system: Any, topology: Any,
        positions: Any, velocities: Any, box_vectors: Any, workspace: Path, run: SimulationRun,
        *, attempt_continuation: bool = False,
    ) -> tuple[Any, Any, Any]:
        # A fresh System clone per stage (round-tripped through
        # XmlSerializer) -- npt/production add their own MonteCarloBarostat
        # force; em/nvt must not carry one. Mirrors GROMACS's own
        # per-stage grompp+mdrun pattern (a fresh, stage-appropriate
        # execution unit each stage, continuing from the prior stage's
        # final state), rather than mutating one shared System in place.
        stage_system = XmlSerializer.deserialize(XmlSerializer.serialize(system))

        if stage == "em":
            t0 = time.time()
            integrator = LangevinMiddleIntegrator(300.0 * unit.kelvin, 1.0 / unit.picosecond, 1.0 * unit.femtosecond)
            simulation = Simulation(topology, stage_system, integrator, Platform.getPlatformByName(self.platform_name))
            simulation.context.setPositions(positions)
            if box_vectors is not None:
                simulation.context.setPeriodicBoxVectors(*box_vectors)
            simulation.minimizeEnergy(maxIterations=plan.em.em_nsteps)
            run.commands_executed.append(StageExecutionRecord(
                stage=stage, label="minimizeEnergy",
                command=f"openmm.Simulation.minimizeEnergy(maxIterations={plan.em.em_nsteps})",
                exit_code=0, wall_seconds=time.time() - t0,
            ))
            checkpoint_path = None  # matches GROMACS: EM produces no checkpoint (real, confirmed behavior);
            # also matches GROMACS's own real fallback precedent -- EM is
            # therefore never continuation-eligible, always restarts fresh
            # if it was the interrupted stage (attempt_continuation has no
            # effect here, exactly like GROMACS's own tpr_path/cpt_path
            # existence check failing for EM).
        else:
            stage_protocol = getattr(plan, stage)
            temperature = stage_protocol.temperature_k * unit.kelvin
            timestep = stage_protocol.timestep_fs * unit.femtosecond
            integrator = LangevinMiddleIntegrator(temperature, self.friction_per_ps / unit.picosecond, timestep)
            if stage_protocol.pressure_bar is not None:
                stage_system.addForce(MonteCarloBarostat(stage_protocol.pressure_bar * unit.bar, temperature))

            simulation = Simulation(topology, stage_system, integrator, Platform.getPlatformByName(self.platform_name))

            if stage == "production":
                duration_ps = (stage_protocol.production_length_ns or 0.0) * 1000.0
            else:
                duration_ps = stage_protocol.stage_length_ps or 0.0
            timestep_ps = stage_protocol.timestep_fs / 1000.0
            nsteps = max(1, int(round(duration_ps / timestep_ps)))

            checkpoint_path = workspace / f"{stage}.chk"

            resumed = False
            if attempt_continuation and checkpoint_path.exists():
                # Real mid-stage continuation attempt: `loadCheckpoint`
                # restores positions/velocities/box/RNG state AND
                # `Simulation.currentStep` -- confirmed empirically (not
                # assumed from docs) to reproduce an uninterrupted run's
                # own final positions to floating-point precision for the
                # same total step count. A torn/unusable checkpoint (e.g.
                # a non-atomic-rename filesystem) is an expected, handled
                # outcome -- falls through to a full stage restart below,
                # the same real GROMACS `mdrun -cpi` fallback precedent
                # (DD-076).
                try:
                    simulation.context.setPositions(positions)
                    if box_vectors is not None:
                        simulation.context.setPeriodicBoxVectors(*box_vectors)
                    simulation.loadCheckpoint(str(checkpoint_path))
                    resumed = True
                except Exception:
                    resumed = False

            if not resumed:
                simulation.context.setPositions(positions)
                if box_vectors is not None:
                    simulation.context.setPeriodicBoxVectors(*box_vectors)
                # DD-488: NVT starts the dynamics, so it draws its own velocities at the target
                # temperature (GROMACS: `gen_vel = yes` at NVT). What energy minimisation hands
                # forward is not a Maxwell-Boltzmann draw: `minimizeEnergy` leaves the context's
                # velocities at OpenMM's initial zeros (measured: `max |v|` exactly 0 in the
                # `em.state.xml` of three real OpenMM runs, DD-488), so inheriting them started NVT near 0 K,
                # let the thermostat heat it (about 188 K at 1 ps, 294 K at 5 ps for a 300 K
                # target), and meant `protocol.seed` never reached the draw below on a fresh run.
                # NPT and production still continue from the previous stage's velocities.
                if velocities is not None and stage != "nvt":
                    simulation.context.setVelocities(velocities)
                else:
                    seed = stage_protocol.seed if stage_protocol.seed is not None else 0
                    simulation.context.setVelocitiesToTemperature(temperature, seed)

            # D.5: a real trajectory, written only for `production`
            # (matching GROMACS's own convention -- `trajectory_interval_ps`
            # only exists on `MDStageProtocol.production`), via OpenMM's
            # own `DCDReporter` -- a real, standard, MDAnalysis-native
            # format (no extra dependency; `MDAnalysis` already reads
            # `.dcd` natively). `append=resumed` continues an existing `.dcd`
            # across a resumed mid-stage checkpoint ONLY once the file has been cut back to the
            # checkpoint (DD-371): it was once believed to be safe as it was, and a kill after a frame
            # written past the last checkpoint then duplicated frames. DD-124 wires this output into
            # `AnalysisEngine` through `prepare_openmm_trajectory`; no
            # GROMACS-style PBC-rewrapping subprocess is needed because
            # `DCDReporter` already wraps periodic systems by molecule
            # center at write time (verified against real trajectories).
            report_interval = None
            trajectory_path = None
            if stage == "production" and stage_protocol.trajectory_interval_ps is not None:
                report_interval = max(1, int(round(stage_protocol.trajectory_interval_ps / timestep_ps)))
                trajectory_path = workspace / f"{stage}.dcd"
                append_trajectory = resumed
                if resumed:
                    keep_frames = simulation.currentStep // report_interval
                    if keep_frames == 0 and (not trajectory_path.exists() or trajectory_path.stat().st_size == 0):
                        # No frame had been written before the kill: nothing to append to.
                        append_trajectory = False
                    else:
                        # F-O1 (DD-371): the files hold output past the checkpoint; cut them back to it.
                        _truncate_dcd_to_frames(trajectory_path, keep_frames)
                simulation.reporters.append(
                    DCDReporter(str(trajectory_path), report_interval, append=append_trajectory)
                )

            # D.6a: a real intra-stage thermodynamic time series
            # (potential/kinetic/total energy, temperature, box volume,
            # density) for nvt/npt/production -- the gap a real GROMACS-
            # vs-OpenMM comparison found: before this, only a single
            # post-hoc snapshot per stage existed (recomputed from a
            # saved `state.xml` after the fact), not a trend, unlike
            # GROMACS's own per-stage `.edr` time series. `append=resumed`
            # mirrors `DCDReporter`'s own real, confirmed-safe convention
            # above -- a fresh `StateDataReporter` appending to an
            # existing CSV on a resumed stage continues the same file
            # rather than starting a second one.
            state_csv_path = workspace / f"{stage}.state.csv"
            if resumed:
                _truncate_state_table_to_step(state_csv_path, simulation.currentStep)
            simulation.reporters.append(StateDataReporter(
                str(state_csv_path), self.state_report_interval_steps, append=resumed,
                step=True, time=True, potentialEnergy=True, kineticEnergy=True,
                totalEnergy=True, temperature=True, volume=True, density=True,
            ))

            # Chunked stepping with a checkpoint saved after every chunk --
            # not one checkpoint at stage end. Real crash-interruption
            # resume needs a recent, real checkpoint to exist; a single
            # end-of-stage checkpoint would mean a crash mid-stage loses
            # the entire stage's progress, not a real continuation
            # capability at all.
            while simulation.currentStep < nsteps:
                t_chunk = time.time()
                step_this_chunk = min(self.checkpoint_interval_steps, nsteps - simulation.currentStep)
                simulation.step(step_this_chunk)
                simulation.saveCheckpoint(str(checkpoint_path))
                run.commands_executed.append(StageExecutionRecord(
                    stage=stage, label=stage, command=f"openmm.Simulation.step({step_this_chunk})",
                    exit_code=0, wall_seconds=time.time() - t_chunk,
                ))

            _check_stage_continuity(stage, trajectory_path, state_csv_path, nsteps, report_interval)

        state = simulation.context.getState(getPositions=True, getVelocities=True)
        new_positions, new_velocities = state.getPositions(), state.getVelocities()
        new_box_vectors = state.getPeriodicBoxVectors()

        coordinate_path = workspace / f"{stage}.state.xml"
        simulation.saveState(str(coordinate_path))

        run.stage_status[stage] = "completed"
        run.authoritative_state = AuthoritativeState(coordinate_path=coordinate_path, checkpoint_path=checkpoint_path)
        if checkpoint_path is not None:
            # D.5: mirrors GROMACS's own SimulationEngine._run_stage_unguarded
            # exactly (same dict shape, same non-EM-only condition) -- a
            # real, shared SimulationRun field, not an OpenMM-only concept.
            # Appended once per stage (not per chunk) -- points at the
            # stage's own final, valid checkpoint; intermediate per-chunk
            # checkpoints overwrite the same file, so only the last one
            # (the only one that still exists on disk) is meaningful to
            # record here.
            run.checkpoint_lineage.append({
                "stage": stage,
                "checkpoint_path": str(checkpoint_path),
                "coordinate_path": str(coordinate_path),
            })

        return new_positions, new_velocities, new_box_vectors
