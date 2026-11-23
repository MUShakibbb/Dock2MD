"""
analysis_engine.py

DD-068: `AnalysisEngine` -- the single orchestrator over
`trajectory_preparation.py`'s PBC-whole trajectory and DD-068's
analyzer classes (`structural_analysis.py`, `trajectory_interactions.py`).
Capability-based (a caller names which analyses to run, matching the
project's own design guidance for this checkpoint), never hardcodes
"always run everything" -- a real trajectory-interaction run is
substantially more expensive (one `PLIPRunner.analyze()` subprocess-
equivalent call per frame) than the MDAnalysis-based structural
analyses, so making every capability opt-in/opt-out explicit (rather
than always-on) is a real cost consideration, not just an API nicety.

Structured data first, report second
-------------------------------------------------------------
`AnalysisEngine.run()` returns one frozen `AnalysisResult` (every
analyzer's real structured output, in memory) AND writes each
analyzer's own CSV directly to `workspace` -- the same "engine writes
its own real artifacts" precedent `SimulationEngine`/`PreparationEngine`
already follow. `analysis_report.py` is a separate, later rendering
step that reads (or is handed) this same structured data to produce a
human-readable report -- deliberately never the other way around, the
same "structured data is canonical, renderings are views" discipline
DD-067's `RunManifest`/`publication_provenance.py` split already
established.

Extension points (DD-068's own explicit scope)
-------------------------------------------------------------
Per explicit project scoping: DD-068 implements structural analyses
(RMSD/RMSF/radius of gyration/SASA), PLIP interaction persistence, and
interaction fingerprints. PCA, clustering, MM/PBSA, and DSSP were
originally DEFERRED -- their capability names are listed in
`_DEFERRED_CAPABILITIES` below (raising a clear `AnalysisError` if
requested) rather than silently ignored or half-implemented as empty
stub classes; a future checkpoint adds a real analyzer class and moves
the name into `_CAPABILITY_REGISTRY`. DD-100 Slice 2 is exactly that
future checkpoint for `pca` -- `_DEFERRED_CAPABILITIES` no longer
includes it.

DD-100 Slice 1 adds `thermodynamics` (`gmx energy`) as a real,
default-on capability -- GROMACS-only, consistent with every other
default capability today (see `thermodynamics_analysis.py`'s own
module docstring and DD-100 for why this is not a new exception).

DD-100 Slice 2 adds `pca`, `covariance`, and `dccm` (`dynamics_analysis.py`)
-- all three ligand-independent (well-defined for apo trajectories too),
grouped together because they share one aligned-Ca-coordinate
computation.

DD-100 Slice 3 adds `ligand_com` (`ligand_dynamics.py`) -- ligand-
required (undefined for apo, alongside `sasa`/`interaction_persistence`),
cheap (MDAnalysis-only, no subprocess), so it's default-on like every
other capability in that cost class. Ligand dihedral evolution is
deliberately NOT added -- deferred to DD-101 (a provenance/atom-
correspondence problem, not a scheduling delay).

DD-100 Slice 4 adds `dssp` (`dssp_analysis.py`) -- `MDAnalysis==2.10.0`
(already pinned) vendors its own copy of the `pydssp` algorithm, so
this needed NO new dependency (DD-100's own original scoping note
assumed one was needed; corrected before implementing). `dssp` is
removed from `_DEFERRED_CAPABILITIES` and added to `DEFAULT_CAPABILITIES`
-- ligand-independent, no alignment needed (DSSP classifies each
frame's backbone geometry independently).

DD-100 Slice 5 adds `clustering` (`clustering_analysis.py`) --
hierarchical RMSD clustering via `scipy.cluster.hierarchy`, NOT
`MDAnalysis.analysis.encore`/scikit-learn (confirmed rejection, DD-100:
adding scikit-learn "for one feature" forces the dependency on every
user). Removed from `_DEFERRED_CAPABILITIES` but deliberately NOT
added to `DEFAULT_CAPABILITIES` -- `rmsd_cutoff` is a genuine
methodological choice with no universal default (DD-063D: "no crisp,
stable literature consensus exists on a 'correct' cutoff"), so a
caller must request it explicitly.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .exceptions import AnalysisError
from .models import DockingScore
from .preparation_engine import PreparedSystem
from .simulation_engine import SimulationRun
from .structural_analysis import (
    RadiusOfGyrationAnalyzer, RadiusOfGyrationSeries,
    RMSDAnalyzer, RMSDSeries,
    RMSFAnalyzer, RMSFProfile,
    SASAAnalyzer, SASASeries,
    write_radius_of_gyration_csv, write_rmsd_csv, write_rmsf_csv, write_sasa_csv,
)
from .water_analysis import (
    WaterSiteAnalyzer,
    WaterSiteSeries,
    write_water_site_csv,
)
from .clustering_analysis import (
    ClusteringAnalyzer, ClusteringResult,
    write_cluster_assignments_csv, write_cluster_summary_csv, write_representative_frames_pdb,
)
from .dssp_analysis import DSSPAnalyzer, DSSPSeries, write_dssp_csv, write_dssp_summary_csv
from .dynamics_analysis import (
    DCCMAnalyzer, DCCMResult,
    PCAAnalyzer, PCASeries,
    ResidueCovarianceAnalyzer, ResidueCovarianceMatrix,
    write_dccm_csv, write_pca_projection_csv, write_pca_variance_csv, write_residue_covariance_csv,
)
from .interaction_occupancy import (
    OccupancyEntry, compute_interaction_occupancy,
    write_interaction_occupancy_by_type_csv, write_interaction_occupancy_csv,
)
from .ligand_dynamics import LigandCOMAnalyzer, LigandCOMSeries, write_ligand_com_csv
from .thermodynamics_analysis import (
    ThermodynamicsAnalyzer, ThermodynamicSeries, write_thermodynamics_csv,
)
from .interaction_reference import (
    ExpectedInteractionSet,
    ReferenceOccupancyReport,
    score_against_reference,
    write_reference_occupancy_csv,
)
from .trajectory_interactions import (
    TrajectoryInteractionAnalyzer, TrajectoryInteractionResult,
    write_frame_interaction_fingerprints_csv, write_retention_csv,
)
from .openmm_trajectory_preparation import prepare_openmm_trajectory
from .trajectory_preparation import (
    PreparedTrajectory,
    prepare_trajectory,
    prepare_water_trajectory,
)

_DEFERRED_CAPABILITIES = frozenset({"mmpbsa"})

# DD-100: `thermodynamics` (via `gmx energy`) is GROMACS-only, but so is
# every other default capability in practice -- `md_run_orchestrator.py`
# already gates the whole analysis stage on `engine == "gromacs"` and
# skips it outright for OpenMM. Not a new exception; safe to default on.
# `pca`/`covariance`/`dccm` (DD-100 Slice 2) are ligand-independent and
# cheap (MDAnalysis-only, no subprocess), also safe to default on.
DEFAULT_CAPABILITIES = frozenset({
    "rmsd", "rmsf", "radius_of_gyration", "sasa", "interaction_persistence",
    "thermodynamics", "pca", "covariance", "dccm", "ligand_com", "ligand_rmsd",
    "dssp",
})

# DD-100 Slice 5: `clustering` is a real, implemented capability -- not
# deferred -- but is opt-in only, never a silent default, since its
# `rmsd_cutoff` is a genuine methodological choice (DD-063D: no
# universal, scientifically defensible cutoff exists).
#
# DD-204: `reference_interactions` is opt-in for a reason that is not
# about cost. It cannot run without an EXTERNAL declaration of which
# interactions were expected, and that declaration is a scientific claim
# someone has to make and version-control. A default would either invent
# one or silently do nothing.
#
# DD-224: `water_site` is opt-in for a real cost reason, not caution --
# it builds a SECOND, solvent-retaining trajectory, which is far larger
# than the solute-only one every other capability shares. A run that
# does not ask for it must not pay for it.
_OPT_IN_CAPABILITIES = frozenset({"clustering", "reference_interactions", "water_site"})

#
# DD-070: capabilities are classified by scientific definedness, not by
# a separately maintained "apo mode" allow-list. SASA (ligand-vs-complex
# surface area) and interaction_persistence (PLIP protein-ligand
# interactions) are undefined with no ligand present; every other
# default capability (RMSD/RMSF/radius of gyration) is well-defined for
# a protein-only trajectory. `DEFAULT_APO_CAPABILITIES` is *derived*
# from `DEFAULT_CAPABILITIES`, one source of truth, so the two sets can
# never independently drift.
#
_LIGAND_REQUIRED_CAPABILITIES = frozenset({
    "sasa", "interaction_persistence", "ligand_com", "ligand_rmsd",
    "reference_interactions",
})
DEFAULT_APO_CAPABILITIES = DEFAULT_CAPABILITIES - _LIGAND_REQUIRED_CAPABILITIES

# DD-124: `thermodynamics` (`gmx energy`) and `sasa` (`gmx sasa`) both
# orchestrate a real GROMACS subprocess directly against GROMACS's own
# output (`.edr`, and `gmx make_ndx`/`gmx sasa` against the prepared
# trajectory's own structure file) -- neither has an OpenMM-native
# equivalent implemented. Every other default capability is pure
# MDAnalysis/PLIP, engine-agnostic once a real `PreparedTrajectory`
# exists (confirmed directly: `openmm_trajectory_preparation.py`
# produces the exact same contract `trajectory_preparation.py` does).
# `DEFAULT_OPENMM_CAPABILITIES` is *derived* from `DEFAULT_CAPABILITIES`,
# the same one-source-of-truth discipline `DEFAULT_APO_CAPABILITIES`
# already established, so the two restricted sets can never
# independently drift from the real default.
#
# DD-346: `water_site` joins them. It is opt-in, so it never appears in
# `DEFAULT_CAPABILITIES` and `DEFAULT_OPENMM_CAPABILITIES` is unchanged, but
# it builds its trajectory from the run's production `.tpr` and `.xtc`
# through `gmx make_ndx`/`gmx trjconv` (`prepare_water_trajectory`), which an
# OpenMM run does not produce. Exported without the underscore so the YAML
# loader refuses it at config-read time from THIS set rather than from a
# second list of its own (the DD-249 discipline `LIGAND_REQUIRED_CAPABILITIES`
# already follows); the derivation the loader used before only saw the
# default capabilities and so could never have named an opt-in one.
#
GROMACS_ONLY_CAPABILITIES = frozenset({"thermodynamics", "sasa", "water_site"})
_GROMACS_ONLY_CAPABILITIES = GROMACS_ONLY_CAPABILITIES
DEFAULT_OPENMM_CAPABILITIES = DEFAULT_CAPABILITIES - GROMACS_ONLY_CAPABILITIES

# DD-249: every capability name `run_analysis` accepts, and every one
# that needs a ligand, published so the MD config loader can refuse a
# bad request when the YAML is read rather than after `mdrun`. The
# loader used to derive its ligand-required set as DEFAULT minus
# DEFAULT_APO, which silently missed the opt-in `reference_interactions`.
KNOWN_CAPABILITIES = DEFAULT_CAPABILITIES | _DEFERRED_CAPABILITIES | _OPT_IN_CAPABILITIES
LIGAND_REQUIRED_CAPABILITIES = _LIGAND_REQUIRED_CAPABILITIES


@dataclass(frozen=True, slots=True)
class AnalysisResult:
    """
    One compound's full DD-068 analysis result -- every field except
    `identifier`/`prepared_trajectory` is `None` when its capability
    was not requested, never a fabricated empty placeholder.
    """

    identifier: str
    prepared_trajectory: PreparedTrajectory
    rmsd: Optional[RMSDSeries] = None
    rmsf: Optional[RMSFProfile] = None
    radius_of_gyration: Optional[RadiusOfGyrationSeries] = None
    sasa: Optional[SASASeries] = None
    interactions: Optional[TrajectoryInteractionResult] = None
    interaction_occupancy: Optional[tuple[OccupancyEntry, ...]] = None
    thermodynamics: Optional[ThermodynamicSeries] = None
    pca: Optional[PCASeries] = None
    covariance: Optional[ResidueCovarianceMatrix] = None
    dccm: Optional[DCCMResult] = None
    ligand_com: Optional[LigandCOMSeries] = None
    ligand_rmsd: Optional[RMSDSeries] = None
    reference_occupancy: Optional[ReferenceOccupancyReport] = None
    dssp: Optional[DSSPSeries] = None
    clustering: Optional[ClusteringResult] = None
    water_site: Optional[WaterSiteSeries] = None


class AnalysisEngine:
    def __init__(self, *, gmx_bin: Optional[str] = None, timeout: Optional[float] = None):
        self.gmx_bin = gmx_bin
        self.timeout = timeout

    def run(
        self,
        prepared_system: PreparedSystem,
        simulation_run: SimulationRun,
        workspace: Path,
        *,
        identifier: str,
        chemistry_basis: Optional[str] = None,
        ligand_source: Optional[str] = None,
        docking_score: Optional[DockingScore] = None,
        capabilities: frozenset[str] = DEFAULT_CAPABILITIES,
        engine: str = "gromacs",
        rmsd_selection: Optional[str] = None,
        rmsf_selection: Optional[str] = None,
        interaction_reference_frame: int = 0,
        interaction_frame_stride: int = 1,
        clustering_rmsd_cutoff_nm: Optional[float] = None,
        clustering_linkage_method: Optional[str] = None,
        water_site_reference: Optional[str] = None,
        water_site_atoms: Optional[str] = None,
        water_site_cutoff_nm: Optional[float] = None,
        production_stage_name: str = "production",
        expected_interactions: Optional[Path] = None,
    ) -> AnalysisResult:
        unknown = capabilities - KNOWN_CAPABILITIES
        if unknown:
            raise AnalysisError(f"Unknown analysis capability/capabilities: {sorted(unknown)}.")
        #
        # DD-204: both halves refuse loudly rather than degrade. Scoring
        # against an expected set with no set is meaningless, and doing
        # it without the detector that produces the observations is
        # impossible -- neither should silently produce an empty report.
        #
        if "reference_interactions" in capabilities:
            if expected_interactions is None:
                raise AnalysisError(
                    "Capability 'reference_interactions' needs an expected "
                    "interaction set. Point 'analysis.expected_interactions' "
                    "at a YAML file declaring it -- it is an external, "
                    "version-controlled claim about the experiment, never a "
                    "default this package can supply.",
                )
            if "interaction_persistence" not in capabilities:
                raise AnalysisError(
                    "Capability 'reference_interactions' requires "
                    "'interaction_persistence', which produces the per-frame "
                    "observations it scores. Enable both.",
                )
        deferred_requested = capabilities & _DEFERRED_CAPABILITIES
        if deferred_requested:
            raise AnalysisError(
                f"Capability/capabilities {sorted(deferred_requested)} are "
                "deferred (DD-068's own explicit scope) -- no analyzer is "
                "registered for them yet.",
            )
        if engine == "openmm":
            # DD-124: never silently skip/ignore -- an explicit,
            # structured refusal naming exactly which capability has no
            # OpenMM-native implementation, the same discipline apo
            # mode's own ligand-required-capability rejection already
            # uses below.
            gromacs_only_requested = capabilities & _GROMACS_ONLY_CAPABILITIES
            if gromacs_only_requested:
                raise AnalysisError(
                    f"Capability/capabilities {sorted(gromacs_only_requested)} orchestrate a "
                    "real GROMACS subprocess directly (gmx energy/gmx sasa, or the production "
                    ".tpr/.xtc that `water_site` is built from) -- no OpenMM-native "
                    "implementation exists yet (DD-124, DD-346). Use DEFAULT_OPENMM_CAPABILITIES, "
                    "or omit these explicitly, for an OpenMM run.",
                )

        workspace = Path(workspace)
        workspace.mkdir(parents=True, exist_ok=True)

        if engine == "openmm":
            prepared_trajectory = prepare_openmm_trajectory(prepared_system, simulation_run, workspace / "trajectory")
        else:
            prepared_trajectory = prepare_trajectory(
                prepared_system, simulation_run, workspace / "trajectory",
                gmx_bin=self.gmx_bin, timeout=self.timeout,
                production_stage_name=production_stage_name,
            )

        if prepared_trajectory.ligand_residue_name is None:
            ligand_requested = capabilities & _LIGAND_REQUIRED_CAPABILITIES
            if ligand_requested:
                raise AnalysisError(
                    f"Capability/capabilities {sorted(ligand_requested)} "
                    "require a ligand, but this is a protein-only (apo) "
                    "trajectory -- no ligand is present.",
                )

        rmsd = rmsf = radius_of_gyration = sasa = interactions = thermodynamics = None
        interaction_occupancy = None
        pca = covariance = dccm = ligand_com = dssp = clustering = None
        water_site = None
        ligand_rmsd = None
        reference_occupancy = None

        if "rmsd" in capabilities:
            kwargs = {"selection": rmsd_selection} if rmsd_selection else {}
            rmsd = RMSDAnalyzer().run(prepared_trajectory, **kwargs)
            write_rmsd_csv(rmsd, workspace / "rmsd.csv")

        if "rmsf" in capabilities:
            kwargs = {"selection": rmsf_selection} if rmsf_selection else {}
            rmsf = RMSFAnalyzer().run(prepared_trajectory, **kwargs)
            write_rmsf_csv(rmsf, workspace / "rmsf.csv")

        if "radius_of_gyration" in capabilities:
            radius_of_gyration = RadiusOfGyrationAnalyzer().run(prepared_trajectory)
            write_radius_of_gyration_csv(radius_of_gyration, workspace / "radius_of_gyration.csv")

        if "sasa" in capabilities:
            sasa = SASAAnalyzer(gmx_bin=self.gmx_bin, timeout=self.timeout).run(
                prepared_trajectory, workspace / "sasa",
            )
            write_sasa_csv(sasa, workspace / "sasa.csv")

        if "thermodynamics" in capabilities:
            thermodynamics = ThermodynamicsAnalyzer(gmx_bin=self.gmx_bin, timeout=self.timeout).run(
                simulation_run, workspace / "thermodynamics",
                production_stage_name=production_stage_name,
            )
            write_thermodynamics_csv(thermodynamics, workspace / "thermodynamics.csv")

        if "pca" in capabilities:
            pca = PCAAnalyzer().run(prepared_trajectory)
            write_pca_projection_csv(pca, workspace / "pca_projection.csv")
            write_pca_variance_csv(pca, workspace / "pca_variance.csv")

        if "covariance" in capabilities:
            covariance = ResidueCovarianceAnalyzer().run(prepared_trajectory)
            write_residue_covariance_csv(covariance, workspace / "covariance.csv")

        if "dccm" in capabilities:
            dccm = DCCMAnalyzer().run(prepared_trajectory)
            write_dccm_csv(dccm, workspace / "dccm.csv")

        if "ligand_com" in capabilities:
            ligand_com = LigandCOMAnalyzer().run(prepared_trajectory)
            write_ligand_com_csv(ligand_com, workspace / "ligand_com.csv")

        # G5: ligand pose stability -- ligand RMSD measured AFTER receptor
        # superposition, which is a different quantity from the ligand's
        # internal conformational RMSD. Exposed as its own capability, and
        # deliberately NOT as a free-text selection on `rmsd`: a caller
        # passing a ligand selection to the single-group form would get
        # internal conformation while believing they had measured pose
        # drift (see `RMSDAnalyzer`'s own docstring).
        #
        # The ligand selection is taken from the prepared trajectory, not
        # from user configuration -- one canonical definition of "the
        # ligand", shared with `ligand_com`, so the two cannot describe
        # different atoms.
        if "ligand_rmsd" in capabilities:
            if prepared_trajectory.ligand_selection is None:
                raise AnalysisError(
                    "Ligand RMSD requires a ligand -- undefined for a "
                    "protein-only (apo) trajectory, which has no ligand.",
                )
            ligand_rmsd = RMSDAnalyzer().run(
                prepared_trajectory,
                measured_selection=prepared_trajectory.ligand_selection,
            )
            write_rmsd_csv(ligand_rmsd, workspace / "ligand_rmsd.csv")

        if "dssp" in capabilities:
            dssp = DSSPAnalyzer().run(prepared_trajectory)
            write_dssp_csv(dssp, workspace / "dssp.csv")
            write_dssp_summary_csv(dssp, workspace / "dssp_summary.csv")

        if "clustering" in capabilities:
            clustering_kwargs = {}
            if clustering_rmsd_cutoff_nm is not None:
                clustering_kwargs["rmsd_cutoff_nm"] = clustering_rmsd_cutoff_nm
            if clustering_linkage_method is not None:
                clustering_kwargs["linkage_method"] = clustering_linkage_method
            clustering = ClusteringAnalyzer().run(prepared_trajectory, **clustering_kwargs)
            write_cluster_assignments_csv(clustering, workspace / "cluster_assignments.csv")
            write_cluster_summary_csv(clustering, workspace / "cluster_summary.csv")
            write_representative_frames_pdb(prepared_trajectory, clustering, workspace / "cluster_representatives")

        if "water_site" in capabilities:
            # DD-224. A structured water cannot be seen in the shared
            # prepared trajectory at all -- `prepare_trajectory` strips
            # solvent -- so this capability builds its own
            # solvent-retaining companion. That second trajectory is the
            # reason the capability is opt-in.
            if not water_site_reference:
                raise AnalysisError(
                    "capability 'water_site' needs `water_site_reference`: "
                    "an MDAnalysis selection naming exactly one water (e.g. "
                    "\"resname HOH and resid 900\"). Without it there is no "
                    "site to measure, and guessing one would invent the "
                    "scientific question.",
                )
            # The production inputs are located the SAME way
            # `prepare_trajectory` locates them -- from the run's own
            # authoritative state -- and never by walking up from the
            # prepared trajectory's workspace. That arithmetic was wrong
            # (it resolved to `<workspace>/analysis/sim/...` while the
            # simulation writes `<workspace>/sim/...`), and it could only
            # ever be right by coincidence: the analysis workspace's
            # depth is the caller's choice, not this module's.
            if simulation_run.authoritative_state is None:
                raise AnalysisError(
                    "capability 'water_site' needs the run's production "
                    "trajectory, but this SimulationRun has no "
                    "authoritative_state to locate it from.",
                )
            sim_dir = simulation_run.authoritative_state.coordinate_path.parent
            water_traj = prepare_water_trajectory(
                tpr_path=sim_dir / f"{production_stage_name}.tpr",
                xtc_path=sim_dir / f"{production_stage_name}.xtc",
                workspace=workspace / "water_trajectory",
                ligand_residue_name=prepared_trajectory.ligand_residue_name,
                gmx_bin=self.gmx_bin,
                timeout=self.timeout,
            )
            site_kwargs = {}
            if water_site_atoms:
                site_kwargs["site_atoms_selection"] = water_site_atoms
            if water_site_cutoff_nm is not None:
                site_kwargs["cutoff_nm"] = water_site_cutoff_nm
            water_site = WaterSiteAnalyzer().run(
                water_traj.structure_path, water_traj.trajectory_path,
                reference_water_selection=water_site_reference,
                **site_kwargs,
            )
            write_water_site_csv(water_site, workspace / "water_site.csv")

        if "interaction_persistence" in capabilities:
            interactions = TrajectoryInteractionAnalyzer().run(
                prepared_trajectory, workspace / "interactions",
                identifier=identifier, chemistry_basis=chemistry_basis,
                ligand_source=ligand_source, docking_score=docking_score,
                reference_frame=interaction_reference_frame,
                frame_stride=interaction_frame_stride,
            )
            write_frame_interaction_fingerprints_csv(interactions, workspace / "frame_interactions.csv")
            write_retention_csv(interactions, workspace / "retention.csv")

            # DD-100 Tier B: derived, not a new PLIP call -- aggregates
            # the same per-frame fingerprints `interactions` already
            # holds into per-residue/per-interaction-type occupancy.
            interaction_occupancy = compute_interaction_occupancy(interactions)
            write_interaction_occupancy_csv(
                interaction_occupancy, workspace / "interaction_occupancy.csv",
            )
            write_interaction_occupancy_by_type_csv(
                interaction_occupancy, workspace / "occupancy",
            )

            #
            # DD-204: occupancy of the EXPERIMENTALLY supported
            # interactions, scored against an external declaration rather
            # than against this trajectory's own first frame. Derived
            # from the per-frame observations `interactions` already
            # holds -- no second analyzer and no new PLIP call, the same
            # discipline DD-100 Tier B follows directly above.
            #
            if "reference_interactions" in capabilities:
                expected_set = ExpectedInteractionSet.from_yaml(expected_interactions)
                reference_occupancy = score_against_reference(
                    interactions, expected_set,
                )
                write_reference_occupancy_csv(
                    reference_occupancy, workspace / "reference_occupancy.csv",
                )

        return AnalysisResult(
            identifier=identifier, prepared_trajectory=prepared_trajectory,
            rmsd=rmsd, rmsf=rmsf, radius_of_gyration=radius_of_gyration,
            sasa=sasa, interactions=interactions,
            interaction_occupancy=interaction_occupancy, thermodynamics=thermodynamics,
            pca=pca, covariance=covariance, dccm=dccm, ligand_com=ligand_com,
            ligand_rmsd=ligand_rmsd, dssp=dssp,
            clustering=clustering, reference_occupancy=reference_occupancy,
            water_site=water_site,
        )
