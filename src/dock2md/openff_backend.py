"""
openff_backend.py

DD-064B/DD-081: `OpenFFBackend`, the third `ParameterizationBackend`
conformer (SMIRNOFF/OpenFF ecosystem), alongside `ACPYPEBackend`
(GAFF2/AMBER, DD-064A-R) and `CGenFFBackend` (CHARMM36/CGenFF,
DD-064D). Implements DD-064B's research-frozen findings, re-verified
manually against the real, currently-installed environment before this
module was written (2026-07-19), per this project's own manual-first
discipline -- DD-064B's freeze predates this implementation by enough
time that a fresh re-check, not a re-read of the DD text alone, was
required.

Real findings from the 2026-07-19 re-verification, confirming DD-064B
still holds and finding one place it did not:

* `openff.toolkit` 0.18.1, the `openff-2.2.0.offxml` (Sage) force
  field, and AmberTools' AM1-BCC path (`sqm`) all still behave exactly
  as DD-064B recorded: 28 heavy / 57 total atoms for the CID 3152
  fixture, `charge_from_molecules=[mol]` still reduces
  `create_interchange()` from full AM1-BCC recomputation (~150s) to
  ~0.3s by reusing an already-assigned charge set.
* A REAL correction to DD-064B's own text. DD-064B claimed
  `Interchange.to_top()`/`.to_gro()` -- the two "narrower methods" --
  avoid the combined `to_gromacs()` convenience method's
  `NonperiodicNoCutoffNotSupportedError`. Re-running this for real
  found `to_gro()` ALONE still raises the identical exception: GROMACS's
  `.gro` format itself mandates box vectors, and a ligand-only
  `Interchange` (no periodicity requested) has `interchange.box is
  None` by default. The real fix is not "call the narrower methods" --
  it is explicitly setting an arbitrary box (`interchange.box = [10,
  10, 10] * unit.nanometer`) before calling `to_gro()`. Confirmed safe:
  `topology_merge.merge_coordinates` already discards the ligand `.gro`'s
  own box line unconditionally, keeping only the receptor's as a
  placeholder until a real box is generated fresh during solvation
  (`solvation.py`) -- the arbitrary value here never reaches a real
  simulation.
* A real packaging finding, not anticipated by DD-064B (which ran in a
  separate `openff_test` conda environment): installing
  `openff-toolkit`/`openff-interchange` into the actual `dock2md`
  environment resolves `openff-interchange` to `0.4.10` by default
  (conda-forge's solver, given this environment's other pins), not
  `0.5.3`. `0.4.10` has a real, confirmed `TypeError` inside
  `create_interchange()` on Python 3.12 (`unsupported operand type(s)
  for |: 'typing.TypeAliasType' and 'str'`) -- not a Dock2MD bug.
  `environment.yml` now pins `openff-interchange=0.5.3` explicitly
  (see that file for the real fix and the confirmed-zero-regression
  `numpy` downgrade it required).
* `Interchange.to_prmtop()`/`.to_inpcrd()` (confirmed working, real
  export against the CID 3152 fixture: 57 atoms in `%FLAG POINTERS`,
  identical section shape to ACPYPE's own `_AC.prmtop`) are used as
  this backend's NATIVE (non-GROMACS-shaped) representation --
  scientifically valid for a SMIRNOFF force field generation whose
  functional forms (`Lennard-Jones-12-6`, `Lorentz-Berthelot`
  combining rules, harmonic bonds/angles) are exactly what the Amber
  `prmtop` format already expects, confirmed directly from the loaded
  `openff-2.2.0.offxml`'s own `vdW` handler. This choice deliberately
  reuses the SAME native-format convention `ACPYPEBackend` already
  uses (Amber prmtop/inpcrd), rather than inventing a second native
  format (e.g. OpenMM XML serialization) for a third backend -- the
  DD-063B Invariant 5 atom-count cross-check at the export boundary is
  therefore structurally identical to `ACPYPEBackend`'s own.

Real Sage 2.2.0 vdW-handler values, confirmed by direct inspection
(`ForceField('openff-2.2.0.offxml').get_parameter_handler('vdW').to_dict()`),
recorded here for `force_field_policy.py`'s eventual OpenFF entry to
cite: `potential=Lennard-Jones-12-6`, `combining_rules=Lorentz-Berthelot`,
`periodic_method=cutoff`, `cutoff=9.0 angstrom` (0.9 nm),
`switch_width=1.0 angstrom` (0.1 nm) -- i.e. Sage uses a POTENTIAL
switching function near its cutoff, a real, materially different
convention from both GAFF2/AMBER's plain-cutoff-plus-dispersion-
correction and CHARMM36's force-switch. This is a genuinely open,
undecided scientific-mapping question (Dock2MD's own `mdp_generator.py`
currently hardcodes `rvdw`/`rcoulomb` to 1.2 nm regardless of family,
a separate, already-documented DD-071 limitation, so Sage's own 0.9 nm
cutoff cannot be honored exactly today either way) -- deliberately NOT
resolved by this module. `force_field_policy.py`'s OpenFF entry is a
separate decision, flagged for explicit review before being written.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any, Optional

from rdkit import Chem

from .exceptions import ParameterExportError, ParameterizationError
from .parameterization_backend import (
    GromacsLigandTopology,
    NativeLigandParameters,
    ParameterSource,
)

_DEFAULT_OFFXML = "openff-2.2.0.offxml"
_DEFAULT_CHARGE_METHOD = "am1bcc"
_PLACEHOLDER_BOX_NM = 10.0
_ATOMTYPES_SECTION_RE = re.compile(r"^\[\s*atomtypes\s*\]", re.MULTILINE)
_SYSTEM_SECTION_RE = re.compile(r"^\[\s*system\s*\]", re.MULTILINE)


def _require_openff():
    try:
        import openff.toolkit
        import openff.interchange
    except ImportError as exc:
        raise ParameterizationError(
            "openff-toolkit and openff-interchange are required for the "
            "OpenFF ParameterizationBackend -- see environment.yml.",
            fix_suggestion=(
                "Install them with 'conda install -c conda-forge "
                "openff-toolkit=0.18.1 openff-interchange=0.5.3' "
                "(or 'conda env create -f environment-md-gromacs.yml'), then "
                "re-run this command."
            ),
        ) from exc
    return openff.toolkit, openff.interchange


class OpenFFBackend:
    """
    Real OpenFF Toolkit / Interchange execution -- see module docstring
    for what was re-verified before this was written. Produces both
    `NativeLigandParameters` (Amber-native `prmtop`/`inpcrd`, via
    `Interchange.to_prmtop()`/`.to_inpcrd()` -- scientifically valid for
    a SMIRNOFF generation's functional forms, confirmed directly) and,
    via `to_gromacs_topology`, a `GromacsLigandTopology` from the SAME
    `Interchange` object's `.to_top()`/`.to_gro()` export -- no separate
    exporter needed, mirroring `ACPYPEBackend`'s own one-run shape.
    """

    backend_identity = "openff"

    def __init__(
        self, *,
        offxml: str = _DEFAULT_OFFXML,
        charge_method: str = _DEFAULT_CHARGE_METHOD,
    ):
        self._offxml = offxml
        self._charge_method = charge_method

    def parameterize(self, rdkit_mol: Any, workspace: Path) -> NativeLigandParameters:
        openff_toolkit, _ = _require_openff()
        from openff.toolkit import ForceField, Molecule

        workspace = Path(workspace)
        workspace.mkdir(parents=True, exist_ok=True)

        # Loaded FIRST, deliberately, before the expensive real AM1-BCC
        # assignment below (~150s on a real drug-like ligand): a bad
        # `offxml` identifier must fail fast, not after paying the full
        # semi-empirical QM cost for nothing.
        try:
            force_field = ForceField(self._offxml)
        except Exception as exc:  # noqa: BLE001
            raise ParameterizationError(
                f"Could not load OpenFF force field {self._offxml!r}: {exc}",
            ) from exc

        # Real, load-bearing bug found only by running this backend
        # against a genuinely PDB-sourced mol (`_load_docked_mol`'s own
        # `Chem.MolFromPDBBlock` output), not the plain-SDF CID 3152
        # fixture every other backend's tests use: real heavy atoms
        # carrying PDB residue metadata (`GetPDBResidueInfo()`) cause
        # `Molecule.from_rdkit()` to auto-add explicit hydrogens with NO
        # metadata at all -- a real, per-atom metadata inconsistency
        # (some atoms named, some not) that `Interchange.to_top()`
        # refuses outright ("If some atoms have residue names, all atoms
        # must have residue names."), confirmed by direct reproduction.
        # Dock2MD's own topology_merge.py determines the ligand's real
        # residue identity later, independent of whatever PDB metadata
        # happened to survive parsing this far -- stripped here on a
        # COPY of the input (the caller's own `rdkit_mol` is never
        # mutated, matching DD-063A's read-only-input discipline) rather
        # than carried through only to be silently inconsistent.
        rdkit_mol_for_openff = Chem.Mol(rdkit_mol)
        for atom in rdkit_mol_for_openff.GetAtoms():
            atom.SetMonomerInfo(None)

        try:
            mol = Molecule.from_rdkit(rdkit_mol_for_openff, allow_undefined_stereo=True)
        except Exception as exc:  # noqa: BLE001 -- any OpenFF/RDKit-interop failure is a real ParameterizationError
            raise ParameterizationError(
                f"OpenFF Molecule.from_rdkit() failed: {exc}",
            ) from exc

        try:
            mol.assign_partial_charges(partial_charge_method=self._charge_method)
        except Exception as exc:  # noqa: BLE001
            raise ParameterizationError(
                f"OpenFF partial-charge assignment ({self._charge_method!r}) failed: {exc}",
            ) from exc

        try:
            interchange = force_field.create_interchange(
                mol.to_topology(), charge_from_molecules=[mol],
            )
        except Exception as exc:  # noqa: BLE001
            raise ParameterizationError(
                f"OpenFF create_interchange() failed: {exc}",
            ) from exc

        prmtop_path = workspace / "ligand.prmtop"
        inpcrd_path = workspace / "ligand.inpcrd"
        try:
            interchange.to_prmtop(str(prmtop_path))
            interchange.to_inpcrd(str(inpcrd_path))
        except Exception as exc:  # noqa: BLE001
            raise ParameterizationError(
                f"OpenFF Amber-native export (to_prmtop/to_inpcrd) failed: {exc}",
            ) from exc

        # Interchange itself does not have a `.to_json()`-serialized
        # object cached on disk by default -- persisted here so
        # `to_gromacs_topology` can reuse the SAME already-built
        # Interchange rather than reconstructing it (and re-paying the
        # AM1-BCC cost) a second time.
        interchange_path = workspace / "interchange.json"
        interchange_path.write_text(interchange.model_dump_json(), encoding="utf-8")

        import openff.interchange as _interchange_module

        return NativeLigandParameters(
            backend_identity=self.backend_identity,
            backend_tool_version=openff_toolkit.__version__,
            force_field_family="OpenFF",
            # DD-064B Q4's own finding: the requested force field's
            # semantic version is not introspectable from the loaded
            # `ForceField` object -- it exists only in the filename the
            # caller requested. Recorded as the explicit request string
            # itself, never reconstructed from the object.
            force_field_version=self._offxml,
            charge_method=self._charge_method.upper(),
            atom_typing_method="SMIRNOFF",
            source=ParameterSource.GENERATED,
            topology_path=prmtop_path,
            coordinate_path=inpcrd_path,
            parameter_quality_notes=(),
            backend_run_diagnostics=(
                f"openff.toolkit {openff_toolkit.__version__}; "
                f"openff.interchange {_interchange_module.__version__}; "
                f"force_field author={force_field.author!r} date={force_field.date!r}; "
                f"interchange cached at {interchange_path}"
            ),
            net_charge=float(round(mol.total_charge.m)),
        )

    def to_gromacs_topology(self, native: NativeLigandParameters) -> GromacsLigandTopology:
        """
        Rebuilds the same real `Interchange` object from the cached
        `interchange.json` `parameterize()` wrote (never re-runs AM1-BCC
        assignment a second time) and exports GROMACS-ready `.top`/
        `.gro` from it -- the same single-Interchange-instance shape
        `ACPYPEBackend.to_gromacs_topology` uses for its own single
        `acpype` run's output.

        DD-063B Invariant 5 (topology-coordinate correspondence),
        enforced identically to `ACPYPEBackend`'s own check: the atom
        count in the native `prmtop`'s own `%FLAG POINTERS` section
        (NATOM, the first value) must match the exported `.gro`'s real
        atom count.
        """

        _, interchange_module = _require_openff()
        from openff.units import unit

        interchange_path = native.topology_path.parent / "interchange.json"
        if not interchange_path.exists():
            raise ParameterizationError(
                f"Expected cached Interchange state at '{interchange_path}' -- "
                "was to_gromacs_topology() called with a NativeLigandParameters "
                "that did not come from this backend's own parameterize()?",
            )

        try:
            interchange = interchange_module.Interchange.model_validate_json(interchange_path.read_text(encoding="utf-8"))
        except Exception as exc:  # noqa: BLE001
            raise ParameterizationError(
                f"Could not reload cached Interchange state from '{interchange_path}': {exc}",
            ) from exc

        # Real, confirmed finding (see module docstring): `.to_gro()`
        # requires box vectors even for a non-periodic, ligand-only
        # export. This placeholder is discarded unconditionally by
        # `topology_merge.merge_coordinates`, which keeps only the
        # receptor's own box line as a temporary placeholder until a
        # real box is generated fresh during solvation -- never reaches
        # a real simulation.
        interchange.box = [_PLACEHOLDER_BOX_NM] * 3 * unit.nanometer

        output_dir = native.topology_path.parent
        top_path = output_dir / "ligand_openff.top"
        gro_path = output_dir / "ligand_openff.gro"
        try:
            interchange.to_top(str(top_path))
            interchange.to_gro(str(gro_path))
        except Exception as exc:  # noqa: BLE001
            raise ParameterizationError(
                f"OpenFF GROMACS export (to_top/to_gro) failed: {exc}",
            ) from exc

        # Real, load-bearing bug found only by running a real merge with
        # a real receptor `.top` (never anticipated in DD-064B's design-
        # phase research): `Interchange.to_top()` writes a COMPLETE,
        # standalone `.top` file -- its own `[ defaults ]`/`[ system ]`/
        # `[ molecules ]` sections included -- not a mergeable component
        # `.itp` the way ACPYPE's `_GMX.itp`/CGenFF's converted `.itp`
        # both already are. `topology_merge.merge_topology` `#include`s
        # this file's text VERBATIM into the receptor's own topology,
        # which already has its own `[ defaults ]` -- confirmed real
        # `gmx grompp` failure: "Found a second defaults directive."
        # Fixed by rewriting the exported file in place to keep only the
        # genuinely mergeable component sections (`[ atomtypes ]`
        # through the end of `[ exclusions ]`), stripping `[ defaults ]`
        # (before) and `[ system ]`/`[ molecules ]` (after) -- confirmed
        # directly against this real export's own section layout, not
        # assumed from the GROMACS `.top`-format spec alone.
        top_text = top_path.read_text(encoding="utf-8")
        atomtypes_match = _ATOMTYPES_SECTION_RE.search(top_text)
        system_match = _SYSTEM_SECTION_RE.search(top_text)
        if atomtypes_match is None or system_match is None:
            raise ParameterizationError(
                f"'{top_path}' is missing an '[ atomtypes ]' or '[ system ]' "
                "section -- cannot extract a mergeable component from "
                "OpenFF's own exported .top text.",
            )
        top_path.write_text(top_text[atomtypes_match.start():system_match.start()], encoding="utf-8")

        native_atom_count = self._read_prmtop_atom_count(native.topology_path)
        exported_atom_count = int(gro_path.read_text(encoding="utf-8").splitlines()[1].strip())
        if exported_atom_count != native_atom_count:
            raise ParameterExportError(
                f"Exported .gro has {exported_atom_count} atoms; native prmtop "
                f"had {native_atom_count} -- DD-063B Invariant 5 "
                "(topology-coordinate correspondence) violated at export.",
            )

        return GromacsLigandTopology(
            itp_path=top_path,
            coordinate_path=gro_path,
            exporter_identity="openff_interchange_direct",
            exporter_tool_identity="openff.interchange",
            exporter_tool_version=interchange_module.__version__,
            native_parameters=native,
        )

    @staticmethod
    def _read_prmtop_atom_count(prmtop_path: Path) -> int:
        """
        Identical logic to `ACPYPEBackend._read_prmtop_atom_count` --
        NATOM is the first value in `%FLAG POINTERS`' `%FORMAT(10I8)`
        data line, confirmed directly against a real OpenFF-exported
        prmtop (2026-07-19), not assumed from the AMBER file format
        spec alone or copied from ACPYPE's own without re-checking.
        Duplicated rather than imported from `acpype_backend.py`
        deliberately -- this project's established precedent is
        independent, narrow backend modules with no cross-backend
        coupling, not a shared base class for two call sites.
        """

        lines = prmtop_path.read_text(encoding="utf-8").splitlines()
        for i, line in enumerate(lines):
            if line.startswith("%FLAG POINTERS"):
                data_line = lines[i + 2]  # +1 is the %FORMAT line
                return int(data_line.split()[0])
        raise ParameterExportError(
            f"'{prmtop_path}' has no %FLAG POINTERS section -- cannot "
            "determine native atom count.",
        )
