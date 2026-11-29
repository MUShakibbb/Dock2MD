"""
rdock_runner.py

`RDockRunner` -- fourth `DockingRunner` conformer (DD-047), the most
cautious of the five: rDock/rxDock receptor preparation requires a
MANDATORY post-conversion validation gate (DD-046), not just a format
conversion.

Real-execution finding (extends EV-PREP-004, evidence-backed;
CORRECTS an intermediate hypothesis reached during this same
implementation -- see below)
------------------------------------------------------------------
The original preparation audit found `rbcavity` itself could segfault
on a generic-Open-Babel-converted receptor MOL2 for one real receptor
(`Final.pdb`) while succeeding for another (the existing real 1YET
fixture) -- that finding (EV-PREP-004) is real and unchanged. Real
testing during THIS runner's implementation initially appeared to find
a second, deeper, receptor-dependent failure: `rbcavity` succeeding
for the established real CID 3152 receptor, yet real `rbdock` itself
segfaulting during actual docking. Direct A/B isolation (same
receptor, same coordinates, only the ligand SD's hydrogen content
varied) found the TRUE root cause is NOT receptor-dependent at all --
real `rbdock` 2013.1 reproducibly segfaults on a ligand SD file
carrying FULL EXPLICIT hydrogens (`LigandPreparer`'s normal output),
regardless of which receptor or which coordinates are used, but
succeeds reliably on a heavy-atom-only ligand SD (matching the real,
pre-existing 1YET reference-ligand fixture's own convention, and
matching this real rDock build's own printed default: "Reading polar
hydrogens only from ligand SD file"). Confirmed: the established real
CID 3152 receptor docks successfully once the ligand is written
heavy-atom-only -- see `prepare_ligand` below for the actual fix.
`prepare_receptor` still runs a real, cheap `rbdock` DRY-RUN (a
trivial synthetic one-heavy-atom probe, `-n 1`) as a mandatory
validation gate before any real ligand is prepared against a given
receptor -- kept as defense-in-depth for a genuinely receptor-specific
future failure, even though it did not turn out to be the explanation
for the case investigated here.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import logging
import subprocess
from pathlib import Path
from typing import Optional, Sequence, Union

from .docking_runner import (
    run_bounded,
    DockingBox,
    LigandBatchRequest,
    PreparedReceptor,
    prepare_ligands_sequentially,
    probe_binary_version,
    resolve_binary,
)
from .exceptions import DockingRunnerError
from .ligand_preparer import PreparedLigand
from .writer import sanitize_identifier_for_filesystem

logger = logging.getLogger(__name__)

_PROBE_LIGAND_SD = """\
probe
     probe           3D

  1  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
M  END
$$$$
"""


def _write_sphere_site_prm(
    prm_path: Path, *, mol2_name: str, title: str, center: tuple[float, float, float], radius: float,
) -> None:
    """
    Explicit-box mode (DD-047, UNCHANGED by DD-048): `RbtSphereSiteMapper`,
    a simple sphere around an explicit center/radius. Real, confirmed
    parameter set (RADIUS/SMALL_SPHERE/LARGE_SPHERE/MAX_CAVITIES/
    VOL_INCR/GRIDSTEP) -- see EV-PREP-004/EV-RUN-005.
    """

    prm_path.write_text(f"""\
RBT_PARAMETER_FILE_V1.00
TITLE {title}

RECEPTOR_FILE {mol2_name}

SECTION MAPPER
    SITE_MAPPER RbtSphereSiteMapper
    CENTER ({center[0]:.4f},{center[1]:.4f},{center[2]:.4f})
    RADIUS {radius:.2f}
    SMALL_SPHERE 1.0
    LARGE_SPHERE 4.0
    MAX_CAVITIES 1
    VOL_INCR 0.0
    GRIDSTEP 0.5
END_SECTION

SECTION CAVITY
    SCORING_FUNCTION RbtCavityGridSF
    WEIGHT 1.0
END_SECTION
""", encoding="utf-8")


def _write_ligand_site_prm(
    prm_path: Path, *, mol2_name: str, title: str, ref_mol_path: Path, radius: float,
) -> None:
    """
    Reference-ligand autobox mode (DD-048, new): the real, evidence-
    backed native rDock mechanism -- `RbtLigandSiteMapper`, which
    shapes the cavity around a real reference ligand's own geometry
    (REF_MOL) rather than a simple sphere. Real parameter set confirmed
    via direct `libRbt.so` symbol inspection (`_REF_MOL`, `_RADIUS`,
    `_SMALL_SPHERE`, `_MAX_CAVITIES`, `_GRIDSTEP`, `_VOL_INCR` --
    notably NO `_LARGE_SPHERE`, unlike `RbtSphereSiteMapper`; passing
    it here is a real, confirmed `RBT_BAD_ARGUMENT` error) and
    confirmed empirically to produce a real, larger, ligand-shaped
    cavity for the real 1YET fixture (2060.9 A^3 vs. 939.6 A^3 for the
    same system's `RbtSphereSiteMapper` cavity) -- see EV-BOX-003.
    """

    prm_path.write_text(f"""\
RBT_PARAMETER_FILE_V1.00
TITLE {title}

RECEPTOR_FILE {mol2_name}

SECTION MAPPER
    SITE_MAPPER RbtLigandSiteMapper
    REF_MOL {ref_mol_path}
    RADIUS {radius:.2f}
    SMALL_SPHERE 1.0
    MAX_CAVITIES 1
    VOL_INCR 0.0
    GRIDSTEP 0.5
END_SECTION

SECTION CAVITY
    SCORING_FUNCTION RbtCavityGridSF
    WEIGHT 1.0
END_SECTION
""", encoding="utf-8")


def _resolve_protocol_prm(rbdock_bin: str, *, override: Optional[Path] = None) -> Path:
    """
    rDock's standard, bundled `dock.prm` docking-protocol file (the
    real one used throughout rDock's own tutorials/test suite) --
    located relative to the resolved `rbdock` binary's own conda-env
    root (`<env>/bin/rbdock` -> `<env>/share/rdock-*/data/scripts/
    dock.prm`), never hardcoded to one absolute path.
    """

    if override is not None:
        if not override.is_file():
            raise DockingRunnerError(f"rDock protocol file '{override}' not found.")
        return override

    env_root = Path(rbdock_bin).resolve().parent.parent
    share_dir = env_root / "share"
    if share_dir.is_dir():
        for candidate in share_dir.glob("rdock-*/data/scripts/dock.prm"):
            return candidate

    raise DockingRunnerError(
        f"Could not locate rDock's bundled 'dock.prm' protocol file "
        f"relative to '{rbdock_bin}'. Pass protocol_prm explicitly."
    )


class RDockRunner:
    """Real rDock/rxDock execution, with a mandatory receptor validation gate (DD-046)."""

    engine_name = "rdock"

    def __init__(
        self, *,
        rbcavity_bin: Optional[str] = None,
        rbdock_bin: Optional[str] = None,
        obabel_bin: Optional[str] = None,
        protocol_prm: Optional[Path] = None,
        n_runs: int = 10,
        timeout: Optional[float] = None,
    ):
        self._rbcavity_bin_override = rbcavity_bin
        self._rbdock_bin_override = rbdock_bin
        self._obabel_bin_override = obabel_bin
        self._protocol_prm_override = protocol_prm
        self.n_runs = n_runs
        self.timeout = timeout

    # ------------------------------------------------------

    def prepare_receptor(
        self, receptor_path: Path, workspace: Path, box: DockingBox,
        flexible_residues: tuple[str, ...] = (),
    ) -> PreparedReceptor:
        if flexible_residues:
            #
            # DD-054/DD-054B: rDock has no general side-chain flexibility
            # mechanism (only terminal OH/NH3+ torsions) -- architecturally
            # unsupported, not just unimplemented. A clear, engine-specific
            # refusal here -- never a silent ignore.
            #
            raise DockingRunnerError(
                "flexible_docking is not supported for the 'rdock' engine "
                "-- rDock has no general named-side-chain flexibility "
                "mechanism (only terminal OH/NH3+ torsions, which is not "
                "what flexible_docking configures). Set flexible_docking."
                "enabled to false, or use vina/smina/gnina, to run today."
            )
        obabel = resolve_binary("obabel", override=self._obabel_bin_override)
        mol2_path = workspace / "receptor.mol2"
        result = run_bounded(
            subprocess.run, [obabel, str(receptor_path.resolve()), "-O", str(mol2_path)],
            timeout=self.timeout, what=f"Open Babel receptor conversion of '{receptor_path}'",
        )
        if result.returncode != 0 or not mol2_path.exists():
            raise DockingRunnerError(
                f"Open Babel PDB->MOL2 receptor conversion failed for "
                f"'{receptor_path}': {result.stderr.strip() or result.stdout.strip()}"
            )

        prm_path = workspace / "receptor.prm"
        use_native_site = (
            box.provenance is not None and box.provenance.mode == "reference_ligand"
        )

        if use_native_site:
            #
            # DD-048: the real, evidence-backed native mechanism --
            # REF_MOL/RbtLigandSiteMapper -- shapes the cavity around
            # the real reference ligand itself, rather than throwing
            # that shape information away and falling back to a simple
            # sphere. Real RADIUS 6.0 confirmed to work (EV-BOX-003) --
            # a fixed, validated default for this site mapper,
            # independent of `box.size` (which describes the OTHER
            # four engines' Cartesian search box, a different concept
            # from rDock's own shape-based cavity radius).
            #
            ref_mol_sd = workspace / "ref_ligand_for_sitemapper.sd"
            result = run_bounded(
                subprocess.run,
                [obabel, str(box.provenance.reference_path.resolve()), "-O", str(ref_mol_sd)],
                timeout=self.timeout, what="Open Babel reference-ligand conversion",
            )
            if result.returncode != 0 or not ref_mol_sd.exists():
                raise DockingRunnerError(
                    f"Open Babel conversion of the reference ligand "
                    f"'{box.provenance.reference_path}' to SD (for rDock's "
                    f"native REF_MOL site mapper) failed: "
                    f"{result.stderr.strip() or result.stdout.strip()}"
                )
            _write_ligand_site_prm(
                prm_path, mol2_name=mol2_path.name, title=receptor_path.stem,
                ref_mol_path=ref_mol_sd, radius=6.0,
            )
            site_mapper = "RbtLigandSiteMapper"
            #
            # The reference ligand itself (heavy-atom-only, per the
            # already-established real rDock explicit-H segfault
            # finding) is real, guaranteed-relevant probe material for
            # the validation dry-run below -- no synthetic single-atom
            # probe needed for this mode.
            #
            probe_sd = workspace / "_validation_probe.sd"
            result = run_bounded(
                subprocess.run, [obabel, str(ref_mol_sd), "-O", str(probe_sd), "-d"],
                timeout=self.timeout, what="Open Babel validation-probe preparation",
            )
            if result.returncode != 0 or not probe_sd.exists():
                raise DockingRunnerError(
                    f"Failed to prepare a heavy-atom-only validation probe "
                    f"from '{box.provenance.reference_path}': "
                    f"{result.stderr.strip() or result.stdout.strip()}"
                )
        else:
            #
            # Explicit-box mode -- COMPLETELY UNCHANGED (DD-047/
            # DD-046): RbtSphereSiteMapper, real synthetic one-atom probe.
            #
            radius = max(box.size) / 2 + 2.0
            _write_sphere_site_prm(
                prm_path, mol2_name=mol2_path.name, title=receptor_path.stem,
                center=box.center, radius=radius,
            )
            site_mapper = "RbtSphereSiteMapper"
            probe_sd = workspace / "_validation_probe.sd"
            probe_sd.write_text(_PROBE_LIGAND_SD, encoding="utf-8")

        rbcavity = resolve_binary("rbcavity", override=self._rbcavity_bin_override)
        result = run_bounded(
            subprocess.run, [rbcavity, "-r", prm_path.name, "-was"],
            timeout=self.timeout, what="rbcavity", cwd=workspace,
        )
        as_path = workspace / "receptor.as"
        if result.returncode != 0 or not as_path.exists() or as_path.stat().st_size == 0:
            raise DockingRunnerError(
                f"rbcavity failed to define a real docking cavity for "
                f"'{receptor_path}' (mandatory pre-execution gate, DD-046): "
                f"{result.stderr.strip() or result.stdout.strip()}"
            )

        #
        # Second, deeper gate stage (real finding, this checkpoint --
        # see module docstring): rbcavity succeeding does NOT guarantee
        # rbdock itself won't segfault during real docking. A cheap,
        # real one-run dry-run against a real probe ligand is the only
        # real signal that catches this.
        #
        rbdock = resolve_binary("rbdock", override=self._rbdock_bin_override)
        protocol_prm = _resolve_protocol_prm(rbdock, override=self._protocol_prm_override)
        probe_out = workspace / "_validation_probe_out"

        result = run_bounded(
            subprocess.run,
            [
                rbdock, "-i", probe_sd.name, "-o", probe_out.name,
                "-r", prm_path.name, "-p", str(protocol_prm), "-n", "1",
            ],
            timeout=self.timeout, what="rbdock validation dry-run", cwd=workspace,
        )
        probe_out_sd = probe_out.with_suffix(".sd")
        if result.returncode != 0 or not probe_out_sd.exists():
            raise DockingRunnerError(
                f"rbdock real dry-run validation failed for '{receptor_path}' "
                "(mandatory pre-execution gate, DD-046) -- this receptor's "
                "generic Open Babel MOL2 conversion is not safely dockable "
                "with rDock, even though rbcavity itself succeeded. A "
                "rDock-native-prepared receptor MOL2 is required instead. "
                f"rbdock stderr: {result.stderr.strip() or result.stdout.strip()}"
            )

        return PreparedReceptor(
            path=mol2_path,
            extra={"prm": prm_path, "protocol_prm": protocol_prm, "workspace": workspace},
            site_mapper=site_mapper,
        )

    # ------------------------------------------------------

    def prepare_ligand(self, ligand: PreparedLigand, workspace: Path) -> Path:
        """
        rDock takes SD directly -- no engine-native PDBQT conversion
        needed, unlike the AutoDock-family engines. Real finding (this
        checkpoint): writing the SD with FULL explicit hydrogens (as
        `LigandPreparer` always produces, per its own preserve-
        chemistry policy) reproducibly segfaults real `rbdock` 2013.1,
        regardless of ligand coordinates -- confirmed by direct A/B
        testing (heavy-atom-only succeeds; explicit-H fails, both at
        identical coordinates). The real, existing 1YET reference-
        ligand fixture is itself heavy-atom-only, matching rDock's own
        real startup message ("Reading polar hydrogens only from
        ligand SD file") -- explicit nonpolar hydrogens are simply not
        a format this real rDock build handles safely. Hydrogens are
        therefore stripped here, specific to this one engine; no other
        runner does this, since it is not a general `LigandPreparer`
        policy change (the chemistry -- heavy-atom connectivity,
        formal charge, stereochemistry -- is fully preserved regardless
        of whether hydrogens are written explicitly).

        DD-209 sibling (2026-09-09): `Chem.RemoveHs` deliberately
        PRESERVES isotopically labelled hydrogens, so for a deuterated
        ligand the molecule named `heavy_only` was not heavy-only -- the
        written SD carried deuterium, contradicting the paragraph above.
        `Chem.RemoveAllHs` removes it. The drop is counted and reported
        (strip-and-report, the DD-209 amendment's approved pattern):
        no force field this package targets names deuterium, so an
        ordinary hydrogen is the only representation any downstream
        step can consume, but a neutron structure is precisely the kind
        of input where the loss matters and must not be silent.
        Real-engine A/B (1YET receptor, n_runs=3, the amendment's
        required verification): the pre-fix SD with deuterium kept
        reproducibly SEGFAULTS real rbdock 2013.1 -- the same engine
        failure class as the full-explicit-H segfault documented above
        -- while the stripped SD docks cleanly (3/3 poses).
        """

        from rdkit import Chem

        isotopic = [
            atom for atom in ligand.rdkit_mol.GetAtoms()
            if atom.GetAtomicNum() == 1 and atom.GetIsotope() != 0
        ]

        heavy_only = Chem.RemoveAllHs(ligand.rdkit_mol)
        heavy_only.SetProp("_Name", ligand.identifier)
        # DD-058H: the SD file's internal _Name property keeps the raw
        # identifier (chemistry metadata, not a path) -- only the
        # workspace FILENAME needs sanitizing, same reasoning as
        # VinaRunner.prepare_ligand.
        # DD-185: lowercase=False -- this filename round-trips back into
        # CompoundIdentity.from_docking_filename's case-preservation promise.

        if isotopic:
            counts: dict[int, int] = {}
            for atom in isotopic:
                counts[atom.GetIsotope()] = counts.get(atom.GetIsotope(), 0) + 1
            summary = ", ".join(
                f"{n} isotope-{iso} hydrogen{'s' if n != 1 else ''}"
                for iso, n in sorted(counts.items())
            )
            logger.warning(
                "DD-209: ligand '%s' carries isotopically labelled hydrogen "
                "(%s). These are stripped from the rDock SD input -- the "
                "labelling is NOT carried into the docking engine, and no "
                "force field this package targets names deuterium, so an "
                "ordinary heavy-atom-only SD is the only representation "
                "this path can produce; it is reported here because a "
                "neutron structure is precisely the kind of input where "
                "that loss matters.",
                ligand.identifier,
                summary,
            )
        safe_identifier = sanitize_identifier_for_filesystem(ligand.identifier, lowercase=False)
        out_path = workspace / f"{safe_identifier}.sd"
        writer = Chem.SDWriter(str(out_path))
        try:
            writer.write(heavy_only)
        finally:
            writer.close()
        return out_path

    def prepare_ligands(
        self, batch: Sequence[LigandBatchRequest],
    ) -> dict[int, Union[Path, DockingRunnerError]]:
        """
        DD-126: rDock's ligand preparation is pure in-process RDKit --
        it launches no subprocess, so there is no per-ligand startup
        cost to amortize and nothing to gain from batching. It
        therefore keeps the default: `prepare_ligand` in a loop, with
        per-ligand failure isolation.
        """

        return prepare_ligands_sequentially(self, batch)

    # ------------------------------------------------------

    def execute(
        self, receptor: PreparedReceptor, ligand_path: Path, box: DockingBox, workspace: Path,
    ) -> Path:
        rbdock = resolve_binary("rbdock", override=self._rbdock_bin_override)
        prm_path: Path = receptor.extra["prm"]
        protocol_prm: Path = receptor.extra["protocol_prm"]

        #
        # F-30: `receptor.prm` names `receptor.mol2` / `receptor.as` by bare
        # filename, and rbdock resolves bare names against its cwd, then
        # against its own bundled data directory. The receptor files live in
        # the receptor workspace, which is NOT the per-ligand `workspace`, so
        # rbdock runs from the receptor workspace and the ligand and output
        # are passed by absolute path. The receptor workspace is only read.
        #
        receptor_dir = prm_path.parent
        out_root = str((workspace / f"{ligand_path.stem}_out").resolve())
        out_sd = Path(f"{out_root}.sd")

        try:
            result = subprocess.run(
                [
                    rbdock, "-i", str(ligand_path.resolve()), "-o", out_root,
                    "-r", prm_path.name, "-p", str(protocol_prm), "-n", str(self.n_runs),
                ],
                capture_output=True, text=True, encoding="utf-8", errors="replace",
                cwd=receptor_dir, timeout=self.timeout,
            )
        except subprocess.TimeoutExpired as exc:
            raise DockingRunnerError(
                f"rDock execution for '{ligand_path}' exceeded the configured "
                f"timeout of {self.timeout}s -- treated as a per-compound "
                "docking failure, not a batch-level hang (DD-058B)."
            ) from exc
        if result.returncode != 0 or not out_sd.exists():
            raise DockingRunnerError(
                f"rDock execution failed for '{ligand_path}': "
                f"{result.stderr.strip() or result.stdout.strip()}"
            )
        return out_sd

    def get_version_info(self) -> Optional[str]:
        """
        DD-062B: best-effort `rbdock --version` probe -- see
        docking_runner.probe_binary_version. Reports the actual
        docking executable (rbdock), not the separate rbcavity
        pre-processing gate.
        """
        try:
            rbdock = resolve_binary("rbdock", override=self._rbdock_bin_override)
            return probe_binary_version(rbdock)
        except Exception:
            return None
