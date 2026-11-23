"""
engine.py

Core build engine for Dock2MD (`BuildEngine`): turns parsed docking
output and a reference ligand into chemistry-checked complexes, and
tallies per-record outcomes (`BatchOutcome`).

Author : Md Misbah Uddin Shakib
Project: Dock2MD
"""

from __future__ import annotations

import logging
from copy import deepcopy
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from .constants import DEFAULT_RESNAME, DEFAULT_CHAIN, DEFAULT_RESID
from .dependency_tracking import record_use
from .docking_engine_adapter import DockingEngineAdapter, get_engine_adapter
from .docking_runner import ensure_pdb_has_elements
from .utils import BuildConfig, BuildMode
from .parser import (
    StructureLoader,
    BatchLoader,
    ColocatedLigandResolver,
    PoseSelector,
    ParserResult,
)
from .chemistry import (
    AtomMapper,
    CoordinateTransfer,
    HydrogenOptimizer,
    BondOrderPreserver,
)
from .writer import (
    ComplexWriter,
    WriterResult,
)
from .validator import (
    ComplexValidator,
)
from .exceptions import (
    BuildConfigError,
    ChemistryMismatchError,
    Dock2MDError,
    FileParsingError,
    ValidationError,
)
from .models import (
    Complex,
    DockingUnit,
    Ligand,
)

logger = logging.getLogger(__name__)

DEFAULT_MAXIMUM_POSE = 1000


@dataclass
class BatchOutcome:
    """
    F-7: per-job outcome of `BuildEngine.run_batch`. `failed` holds
    (docking file name, reason); `skipped` holds (docking file name,
    groupable reason, per-compound detail) since DD-341, so the reporter
    can group identical causes without losing a lone job's own wording.
    """

    built: list = field(default_factory=list)
    skipped: list = field(default_factory=list)
    failed: list = field(default_factory=list)

    @property
    def attempted(self) -> int:
        return len(self.built) + len(self.skipped) + len(self.failed)


# ==========================================================
# Build Engine
# ==========================================================


class BuildEngine:
    """
    Central execution engine for Dock2MD.
    """

    def __init__(self, config: BuildConfig, engine_adapter: Optional[DockingEngineAdapter] = None):
        self.config = config
        self.writer = ComplexWriter(
            config.output_directory,
            overwrite=config.overwrite,
        )
        self.loader = StructureLoader()
        #
        # Defaults to config.engine (itself defaulting to "vina") --
        # unchanged behavior for every existing caller. A caller that
        # already holds its own adapter instance (e.g. InteractionsEngine)
        # passes it explicitly so both stay in sync.
        #
        self.engine_adapter = engine_adapter or get_engine_adapter(
            config.engine, gnina_score=config.gnina_score,
            generic_ligand_resname=config.generic_ligand_resname,
        )

    # ------------------------------------------------------

    def run(self) -> list[WriterResult]:
        """Execute reconstruction for a single docking result."""
        #
        # `build` names exactly ONE compound by construction (one
        # output complex, one friendly output filename) -- a
        # container-backed engine's `-d` (e.g. Glide's `_pv.maegz`) is
        # never one compound, even as a single physical file (see
        # DD-037). `run_batch()` (the `batch` command) is unaffected --
        # it already iterates via discover(), which correctly resolves
        # every compound in a Glide container. `InteractionsEngine`'s
        # own internal `BuildEngine` use for Glide reconstruction is
        # also unaffected -- it never calls this method, only
        # `.reconstruct()`.
        #
        if self.engine_adapter.container_backed:
            raise BuildConfigError(
                f"'{self.engine_adapter.engine_name}' output is a multi-compound "
                "container -- `build` (which reconstructs exactly one named "
                "compound) does not apply. Use `interactions`/`screen` "
                f"--engine {self.engine_adapter.engine_name} instead (both "
                "discover every compound in the container automatically)."
            )
        logger.info("Starting reconstruction.")
        self._resolve_colocated_ligand()
        poses = self._selected_poses()
        results: list[WriterResult] = []
        for pose in poses:
            try:
                results.append(self._run_single_pose(pose))
            except Dock2MDError:
                # DD-060B: `build` processes exactly one named compound,
                # so any failure here IS the whole command failing --
                # unlike `run_batch` below (many files, log-and-continue
                # isolation), there's no benefit to a full traceback for
                # an already-typed, already-actionable error; it just
                # buries the real message. Re-raised unchanged so the
                # CLI's own top-level handler still reports it (cleanly).
                raise
            except Exception:
                logger.exception("Failed to process pose %d", pose)
                raise
        logger.info("Finished reconstruction.")
        return results

    # ------------------------------------------------------

    def _resolve_colocated_ligand(self) -> None:
        """
        DD-263: `build --mode md` with no `-l` uses the compound's
        co-located chemistry companion (`<id>.sdf`, else `<id>.mol2`,
        beside the docking file) -- the same tier and the same shared
        lookup `interactions` and `batch` use. An explicit `-l` always
        wins; AUTO and VISUALIZATION are untouched. When nothing is
        found and the engine has no native pose chemistry, MD mode
        refuses here, naming both ways to supply the chemistry.
        """

        if self.config.ligand is not None:
            self.ligand_source = "explicit_ligand"
            return
        self.ligand_source = "none"
        if self.config.mode != BuildMode.MD or not self.config.docking.is_file():
            return
        docking = self.config.docking
        found = ColocatedLigandResolver().find(
            docking, identity=self.engine_adapter.identify(DockingUnit(path=docking)),
        )
        if found is not None:
            self.config.ligand = found
            self.ligand_source = "ligand_colocated"
            logger.info("Reference ligand: %s (ligand_source=ligand_colocated)", found)
        elif not getattr(self.engine_adapter, "provides_native_chemistry", False):
            raise FileParsingError(
                f"--mode md needs reference chemistry for '{docking.name}': "
                "pass -l/--ligand, or keep the compound's '<id>.sdf' (or "
                "'.mol2') beside the docking file or in a 'chemistry/' "
                "folder next to it, where `dock2md dock` writes it."
            )

    # ------------------------------------------------------

    def run_batch(self) -> "BatchOutcome":
        """
        Execute reconstruction for an entire docking directory.

        F-7: returns every job's outcome -- built, skipped (declined by
        `BatchLoader.jobs()`, e.g. no matching reference ligand) or failed
        (raised while building) -- instead of only the built results, so
        the caller can tell "built everything" from "built nothing". One
        job's failure still never stops the batch.
        """
        logger.info("Starting batch reconstruction.")
        outcome = BatchOutcome()
        poses = self._selected_poses()

        for pose in poses:
            batch = BatchLoader(
                rec=self.config.receptor,
                dock_dir=self.config.docking,
                lig_dir=self.config.ligand,
                pose=pose,
                mode=self.config.mode,
                include_hetatm=self.config.include_hetatm,
                adapter=self.engine_adapter,
            )
            for job in batch.jobs():
                try:
                    outcome.built.append(self._run_batch_job(job))
                except Dock2MDError as exc:
                    #
                    # DD-332: DD-060B's reasoning, applied to the batch
                    # worker. A typed Dock2MDError here is an expected,
                    # already-actionable per-compound data condition (a
                    # missing reference heavy atom, an unreadable pose) --
                    # not an internal defect. The clean one-liner appended
                    # below is what `_report_batch_outcome` prints, so a
                    # full traceback adds no information: it costs ~26
                    # lines per failed compound, repeats the absolute
                    # checkout path in every frame, and trains users to
                    # ignore the stack traces that do signal real bugs.
                    # The message carries `exc` so nothing that was only
                    # in the traceback's last line is lost.
                    #
                    logger.error(
                        "Failed to process '%s' pose %d: %s",
                        job.docking_file.name,
                        pose,
                        exc,
                    )
                    outcome.failed.append((job.docking_file.name, f"(pose {pose}) {exc}"))
                    continue
                except Exception as exc:
                    #
                    # DD-332: untyped, so genuinely unexpected -- here the
                    # traceback IS the diagnostic and is kept. Batch
                    # isolation (F-7) is unchanged: one job's failure
                    # still never stops the batch.
                    #
                    logger.exception(
                        "Failed to process '%s' pose %d",
                        job.docking_file.name,
                        pose,
                    )
                    outcome.failed.append((job.docking_file.name, f"(pose {pose}) {exc}"))
                    continue
            outcome.skipped.extend(batch.skipped)

        logger.info("Finished batch reconstruction.")
        return outcome

    # ------------------------------------------------------

    def _selected_poses(self) -> list[int]:
        """Convert pose expression into iterable pose numbers."""
        return PoseSelector.parse(self.config.poses, DEFAULT_MAXIMUM_POSE)

    # ------------------------------------------------------

    def reconstruct(self, pose_number: int) -> Complex:
        """
        Reconstruct and validate one pose's Complex object WITHOUT
        persisting it to disk.

        This is the seam transient pipelines (e.g. `InteractionsEngine` /
        PLIP and `RedockingValidator`) hook into: `build`/`batch` call the
        same underlying `_reconstruct` this uses, then persist the result
        themselves via `ComplexWriter`. Calling this directly never touches
        the filesystem beyond the read-only parsing of the input files.
        """
        parsed = self._load_single(pose_number)
        return self._reconstruct(parsed)

    # ------------------------------------------------------

    def _load_single(self, pose_number: int) -> ParserResult:
        dock_path = self.config.docking
        #
        # `identity_shared_across_units` (currently only GOLD, DD-096):
        # one compound's poses are separate physical files, so
        # `config.docking` names a DIRECTORY holding all of one
        # compound's sibling solution files, not a single file the way
        # every other engine's `config.docking` does. Resolve which
        # sibling file is rank `pose_number` via the adapter's own
        # `scan_scores` (the only place that grouping/ranking logic
        # lives, see `gold_parser.py`) before loading -- never guess
        # from raw file/directory order.
        #
        # `dock_path.is_dir()` gates this: `InteractionsEngine`'s
        # score-selection path (`_run_with_score_selection`) already
        # resolves the correct sibling file itself (via the adapter's
        # own `scan_scores` over the WHOLE discovered batch) and sets
        # `config.docking` to that specific file before calling
        # `reconstruct()` -- re-running single-file resolution on an
        # already-resolved file would scan a group of exactly one,
        # trivially re-ranking it as pose 1 regardless of the real
        # requested pose.
        #
        if getattr(self.engine_adapter, "identity_shared_across_units", False) and dock_path.is_dir():
            dock_path = self._resolve_shared_identity_pose_file(pose_number)

        # DD-174 follow-up: `ensure_pdb_has_elements` (DD-093/DD-115)
        # already solves this identical problem for Meeko receptor prep
        # and `RedockingValidator` -- it was never wired into `build`'s
        # own receptor loading, which made a real CHARMM-GUI
        # `step1_pdbreader.pdb` (blank element column, confirmed
        # directly) fail `AtomValidator`'s "Missing element" check on
        # every atom. Zero-cost when every element is already present
        # (returns the original path unchanged, no copy written).
        # `.pdb`-only: `ensure_pdb_has_elements`'s fixed-column layout
        # assumes standard PDB, not PDBQT's own shifted charge column
        # (see `_extract_pdbqt_atom_type`'s docstring) -- a `.pdbqt`
        # receptor is left untouched, same scope as its existing callers.
        receptor_path = self.config.receptor
        if receptor_path.suffix.lower() == ".pdb":
            self.config.output_directory.mkdir(parents=True, exist_ok=True)
            receptor_path = ensure_pdb_has_elements(receptor_path, self.config.output_directory)

        return self.loader.load(
            rec=receptor_path,
            dock=DockingUnit(path=dock_path, entry_index=self.config.container_entry),
            lig=self.config.ligand,
            pose=pose_number,
            mode=self.config.mode,
            include_hetatm=self.config.include_hetatm,
            adapter=self.engine_adapter,
        )

    def _resolve_shared_identity_pose_file(self, pose_number: int) -> Path:
        """
        For an `identity_shared_across_units` engine, `config.docking`
        is a directory holding exactly one compound's sibling solution
        files. Discovers them, ranks them via the adapter's own
        `scan_scores`, and returns the one physical file whose rank
        equals `pose_number` -- raising a clear, actionable error
        (never silently falling back to file/directory order) if the
        directory holds more than one distinct compound identity, or
        no record ranks at `pose_number`.
        """

        units = self.engine_adapter.discover(dock_path := self.config.docking)
        identities = {self.engine_adapter.identify(u) for u in units}
        if len(identities) > 1:
            raise BuildConfigError(
                f"'{dock_path}' holds more than one distinct compound identity "
                f"({sorted(identities)}) -- `build`/`run` reconstructs exactly "
                "one named compound; point at a directory containing only "
                "that one compound's own solution files, or use `interactions`"
                "/`screen` (which discover every compound automatically)."
            )
        records, failures = self.engine_adapter.scan_scores(units)
        if failures:
            raise BuildConfigError(
                f"'{dock_path}': {len(failures)} file(s) failed to scan: "
                f"{[f.message for f in failures]}"
            )
        for record in records:
            if record.pose == pose_number:
                return record.docking_file
        raise BuildConfigError(
            f"'{dock_path}': no pose ranked {pose_number} among "
            f"{len(records)} discovered pose(s)."
        )

    # ------------------------------------------------------

    def _run_single_pose(self, pose_number: int) -> WriterResult:
        """Execute one reconstruction job."""
        parsed = self._load_single(pose_number)

        if parsed.visualization_mode:
            logger.info("Running visualization pipeline.")
            return self._visualization_pipeline(parsed)

        logger.info("Running MD reconstruction pipeline.")
        return self._md_pipeline(parsed)

    # ------------------------------------------------------

    def _reconstruct(self, parsed: ParserResult) -> Complex:
        """
        Run the reconstruction chemistry for one already-parsed pose
        and return a validated `Complex` -- without writing anything
        to disk. Dispatches to the MD or visualization chemistry
        exactly as `_run_single_pose`/`_run_batch_job` already did;
        the dispatch condition and the chemistry itself are unchanged.
        """
        if parsed.visualization_mode:
            return self._reconstruct_visualization(parsed)

        return self._reconstruct_md(parsed)

    # ------------------------------------------------------

    def _reconstruct_md(self, parsed: ParserResult) -> Complex:
        #
        # Native-chemistry path: no separate reference ligand was
        # resolved (parsed.ligand is None), but the docking pose itself
        # carries validated, trustworthy chemistry (DockingPose.chemistry
        # -- set by the adapters that declare `provides_native_chemistry
        # = True` in docking_engine_adapter.py: rDock/rxDock, Glide and
        # GOLD, each with its own validation scope stated there; never
        # Vina/PDBQT, whose raw pose carries no bond
        # information at all). The pose's own atoms already ARE the
        # docked coordinates -- there is no separate file to reconcile
        # coordinates against, so AtomMapper/CoordinateTransfer (built
        # specifically to align a SEPARATE reference ligand's chemistry
        # onto a docking pose's coordinates) do not apply here and are
        # skipped. HydrogenOptimizer still runs to relax hydrogen
        # positions while holding heavy atoms fixed (note: rDock/rxDock
        # outputs carry polar hydrogens only, whereas Glide and GOLD
        # carry explicit-hydrogen chemistry).
        #
        if parsed.ligand is None and parsed.docking_pose.chemistry is not None:
            ligand = HydrogenOptimizer(parsed.docking_pose.chemistry).optimize()
        else:
            from .ligand_chemistry_restoration import (
                _refuse_flat_reference,
                _refuse_multifragment_reference,
            )
            from .rdkit_utils import RDKitTopologyExtractor

            ref_path = Path(self.config.ligand) if self.config.ligand is not None else Path(parsed.ligand.filename)
            ref_mol = (
                parsed.ligand.rdkit_mol
                if parsed.ligand.rdkit_mol is not None
                else RDKitTopologyExtractor.to_rdkit(parsed.ligand)
            )
            _refuse_flat_reference(ref_mol, ref_path)
            _refuse_multifragment_reference(ref_mol, ref_path)

            mapping = AtomMapper(parsed.ligand, parsed.docking_pose).map()

            ligand = CoordinateTransfer(
                parsed.ligand,
                mapping,
            ).transfer()

            ligand = HydrogenOptimizer(ligand).optimize()

            if self.config.validate:

                #
                # Bond-order preservation: the reconstructed ligand's
                # topology must be identical to the original reference
                # ligand's topology -- only coordinates should have
                # changed. Nothing in the current pipeline intentionally
                # touches bonds, so this should always pass; it exists to
                # catch a future regression (e.g. a change to to_rdkit()
                # or CoordinateTransfer that accidentally drops or
                # reorders a bond) rather than anything expected to fail
                # today. Only runs when both molecules are available as
                # RDKit mols -- MOL2-sourced ligands don't carry one.
                # Not applicable to the native-chemistry path above:
                # there is no separate original reference to diff
                # against, and HydrogenOptimizer never touches bonds.
                #
                if parsed.ligand.rdkit_mol is not None and ligand.rdkit_mol is not None:
                    if not BondOrderPreserver.verify(parsed.ligand.rdkit_mol, ligand.rdkit_mol):
                        raise ChemistryMismatchError(
                            "Bond-order preservation check failed: the "
                            "reconstructed ligand's bonds no longer match "
                            "the original reference ligand's bonds."
                        )

            ligand = self._ensure_explicit_md_hydrogens(ligand)

        complex_obj = Complex(
            protein=parsed.protein,
            ligand=ligand,
            docking_pose=parsed.docking_pose,
        )

        if self.config.validate:
            validator = ComplexValidator()
            result = validator.validate(complex_obj)
            if not result.passed:
                raise ValidationError(
                    f"Complex validation failed: {'; '.join(result.errors)}"
                )

        record_use("rdkit", detail="complex generation (atom mapping / hydrogen optimization)")
        return complex_obj

    @staticmethod
    def _ensure_explicit_md_hydrogens(ligand: Ligand) -> Ligand:
        """
        Complete explicit 3D hydrogens on MD-mode ligands whose reference
        structure stored only implicit hydrogens (C2-02 / DD-506).
        """
        from rdkit import Chem
        from .chemistry import verify_hydrogen_geometry
        from .models import Atom
        from .rdkit_utils import RDKitTopologyExtractor

        mol = ligand.rdkit_mol
        if mol is None:
            mol = RDKitTopologyExtractor.to_rdkit(ligand)
        if not any(atom.GetTotalNumHs(includeNeighbors=False) > 0 for atom in mol.GetAtoms()):
            return ligand

        try:
            mol_h = Chem.AddHs(mol, addCoords=True)
        except Exception as exc:
            raise ValidationError(f"Could not add explicit hydrogens: {exc}") from exc
        if mol_h.GetNumAtoms() <= mol.GetNumAtoms():
            return ligand
        if mol_h.GetNumConformers() == 0:
            raise ValidationError(
                "Could not generate 3D coordinates for explicit ligand hydrogens."
            )

        conformer = mol_h.GetConformer()
        template_atoms = ligand.atoms
        resname = template_atoms[0].residue_name if template_atoms else DEFAULT_RESNAME
        resid = template_atoms[0].residue_index if template_atoms else DEFAULT_RESID
        chain_id = template_atoms[0].chain_id if template_atoms else DEFAULT_CHAIN
        used_names = {a.name.strip() for a in template_atoms}
        h_counter = 1
        atoms_h: list[Atom] = []
        for idx, rd_atom in enumerate(mol_h.GetAtoms()):
            pos = conformer.GetAtomPosition(idx)
            if idx < len(template_atoms):
                orig = template_atoms[idx]
                atoms_h.append(
                    Atom(
                        index=idx + 1,
                        name=orig.name,
                        element=orig.element,
                        residue_name=orig.residue_name,
                        residue_index=orig.residue_index,
                        chain_id=orig.chain_id,
                        x=float(pos.x),
                        y=float(pos.y),
                        z=float(pos.z),
                        occupancy=orig.occupancy,
                        bfactor=orig.bfactor,
                        charge=orig.charge,
                        altloc=orig.altloc,
                        insertion_code=orig.insertion_code,
                        record_type=orig.record_type,
                        name_is_synthetic=orig.name_is_synthetic,
                    )
                )
            else:
                while f"H{h_counter}" in used_names:
                    h_counter += 1
                h_name = f"H{h_counter}"
                used_names.add(h_name)
                h_counter += 1
                atoms_h.append(
                    Atom(
                        index=idx + 1,
                        name=h_name,
                        element="H",
                        residue_name=resname,
                        residue_index=resid,
                        chain_id=chain_id,
                        x=float(pos.x),
                        y=float(pos.y),
                        z=float(pos.z),
                        occupancy=1.00,
                        bfactor=0.00,
                        charge=float(rd_atom.GetFormalCharge()),
                        record_type="HETATM",
                        name_is_synthetic=True,
                    )
                )

        completed = Ligand(
            filename=ligand.filename,
            name=ligand.name,
            rdkit_mol=mol_h,
            atoms=atoms_h,
            bonds=RDKitTopologyExtractor.extract_bonds(mol_h),
            formal_charge=Chem.GetFormalCharge(mol_h),
            heavy_atom_count=sum(1 for a in atoms_h if a.element.strip().upper() not in ("H", "D", "T")),
            total_atom_count=len(atoms_h),
        )
        completed = HydrogenOptimizer(completed).optimize()
        if completed.rdkit_mol is not None:
            verify_hydrogen_geometry(completed.rdkit_mol)
        return completed

    # ------------------------------------------------------

    def _reconstruct_visualization(self, parsed: ParserResult) -> Complex:
        """
        Visualization mode reconstruction.

        Deep-copies atoms to prevent side effects in the docking pose.
        No atom mapping or hydrogen optimization: the docking pose's
        coordinates are used exactly as parsed.

        Residue metadata (name/number/chain) is normalized to the same
        fixed placeholder values MD mode already uses
        (`LigandParser`/`DEFAULT_RESNAME`/`DEFAULT_CHAIN`/
        `DEFAULT_RESID`), rather than left as whatever the docking
        PDBQT's own ligand residue fields happen to contain. Docking
        tools vary in that convention -- some emit a residue number of
        0 or a blank chain/residue name for a small-molecule ligand --
        and `ComplexValidator` requires `residue_index >= 1`. Without
        this normalization, visualization mode fails validation for
        some real docking files and not others, purely as a function
        of an upstream tool's PDBQT-writing convention rather than
        anything about the pose itself.
        """
        viz_atoms = deepcopy(parsed.docking_pose.atoms)
        for atom in viz_atoms:
            atom.residue_name = DEFAULT_RESNAME
            atom.residue_index = DEFAULT_RESID
            atom.chain_id = DEFAULT_CHAIN

        heavy_atom_count = sum(
            1 for atom in viz_atoms if atom.element.strip().upper() not in {"H", "D", "T"}
        )

        viz_ligand = Ligand(
            filename=parsed.docking_pose.filename,
            name=f"viz_{parsed.docking_pose.pose_number}",
            rdkit_mol=None,
            atoms=viz_atoms,
            bonds=[],
            heavy_atom_count=heavy_atom_count,
            total_atom_count=len(viz_atoms),
        )

        complex_obj = Complex(
            protein=parsed.protein,
            ligand=viz_ligand,
            docking_pose=parsed.docking_pose,
        )

        if self.config.validate:

            #
            # No bond-order check here: visualization mode does no
            # chemistry transformation, so there's no "original mol"
            # to compare against. Basic structural validation (valid
            # coordinates, no atom-count mismatches) still applies,
            # for the same rigor as the MD pipeline.
            #
            validator = ComplexValidator()
            result = validator.validate(complex_obj)
            if not result.passed:
                raise ValidationError(
                    f"Complex validation failed: {'; '.join(result.errors)}"
                )

        return complex_obj

    # ------------------------------------------------------

    def _md_pipeline(self, parsed: ParserResult) -> WriterResult:
        complex_obj = self._reconstruct_md(parsed)

        return self.writer.write(
            protein=complex_obj.protein,
            ligand=complex_obj.ligand,
            identifier=parsed.identifier,
            pose=parsed.pose_number,
            visualization=False,
        )

    # ------------------------------------------------------

    def _visualization_pipeline(self, parsed: ParserResult) -> WriterResult:
        complex_obj = self._reconstruct_visualization(parsed)

        return self.writer.write(
            protein=complex_obj.protein,
            ligand=complex_obj.ligand,
            identifier=parsed.identifier,
            pose=parsed.pose_number,
            visualization=True,
        )

    # ------------------------------------------------------

    def _run_batch_job(self, parsed: ParserResult) -> WriterResult:
        """Execute one batch reconstruction job."""
        if parsed.visualization_mode:
            logger.info("Visualization mode for '%s'.", parsed.identifier)
            return self._visualization_pipeline(parsed)

        logger.info("MD mode for '%s'.", parsed.identifier)
        return self._md_pipeline(parsed)

    @property
    def output_directory(self) -> Path:
        return self.config.output_directory
