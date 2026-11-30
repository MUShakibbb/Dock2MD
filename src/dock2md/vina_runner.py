"""
vina_runner.py

`VinaRunner` -- the first, simplest `DockingRunner` conformer (DD-047):
no mandatory grid/cavity precomputation stage (unlike AutoDock4/rDock),
so it is implemented and validated first, per DD-021/DD-046's own
sequencing logic.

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
    DockingBox,
    PreparedReceptor,
    _meeko_prepare_flexible_receptor_pdbqt,
    LigandBatchRequest,
    _meeko_prepare_ligand_pdbqt,
    _meeko_prepare_ligands_pdbqt_batch,
    _meeko_prepare_receptor_pdbqt,
    receptor_altloc_record,
    receptor_template_record,
    probe_binary_version,
    resolve_binary,
)
from .exceptions import DockingRunnerError
from .ligand_preparer import PreparedLigand
from .writer import sanitize_identifier_for_filesystem

logger = logging.getLogger(__name__)


class VinaRunner:
    """
    Real AutoDock Vina execution. Receptor/ligand preparation both use
    Meeko (DD-042); the real command constructed is:

        vina --receptor <r.pdbqt> --ligand <l.pdbqt>
             --center_x/y/z <box.center> --size_x/y/z <box.size>
             --exhaustiveness <N> --num_modes <N> --out <out.pdbqt>

    confirmed against the real `~/E7/vina` (Vina 1.2.7) binary.
    """

    engine_name = "vina"

    def __init__(
        self, *,
        vina_bin: Optional[str] = None,
        exhaustiveness: int = 8,
        num_modes: int = 9,
        seed: Optional[int] = None,
        timeout: Optional[float] = None,
        cpu: Optional[int] = None,
        default_altloc: Optional[str] = None,
    ):
        self._vina_bin_override = vina_bin
        self.exhaustiveness = exhaustiveness
        self.num_modes = num_modes
        self.seed = seed
        self.timeout = timeout
        # DD-114: relayed verbatim to Meeko's own `--default_altloc`
        # -- see `_meeko_prepare_receptor_pdbqt`'s docstring.
        self._default_altloc = default_altloc
        #
        # DD-058D: internal-only, not YAML-exposed -- RunEngine sets
        # this automatically when execution.workers > 1, so a parallel
        # run doesn't default into every worker's Vina process each
        # trying to consume every CPU core at once. None (default,
        # workers == 1) preserves today's behavior exactly: Vina's own
        # auto-detection of all available cores, unchanged.
        #
        self.cpu = cpu

    # ------------------------------------------------------

    def prepare_receptor(
        self, receptor_path: Path, workspace: Path, box: DockingBox,
        flexible_residues: tuple[str, ...] = (),
    ) -> PreparedReceptor:
        if flexible_residues:
            rigid, flex = _meeko_prepare_flexible_receptor_pdbqt(
                receptor_path, workspace / "receptor", flexible_residues, timeout=self.timeout)
            return PreparedReceptor(path=rigid, extra={"flex_receptor": flex})
        info: dict = {}
        pdbqt = _meeko_prepare_receptor_pdbqt(
            receptor_path, workspace / "receptor", default_altloc=self._default_altloc,
            timeout=self.timeout, info=info)
        return PreparedReceptor(
            path=pdbqt,
            receptor_preparation=receptor_template_record(
                pdbqt, info, receptor_altloc_record(receptor_path, self._default_altloc)),
        )

    # ------------------------------------------------------

    def prepare_ligand(self, ligand: PreparedLigand, workspace: Path) -> Path:
        #
        # DD-058H: never build a workspace path directly from the raw
        # identifier -- the same "identifiers are descriptive metadata,
        # not filesystem paths" principle as ComplexWriter/
        # _retention_subdir, closing the same gap here (an
        # unsanitized identifier containing `../` could otherwise
        # escape this per-compound temp workspace when opened).
        #
        # DD-185: lowercase=False -- this filename round-trips back into
        # CompoundIdentity.from_docking_filename's case-preservation promise.
        safe_identifier = sanitize_identifier_for_filesystem(ligand.identifier, lowercase=False)
        sdf_path = ligand.write_sdf(workspace / f"{safe_identifier}.sdf")
        pdbqt_path = workspace / f"{safe_identifier}.pdbqt"
        return _meeko_prepare_ligand_pdbqt(sdf_path, pdbqt_path, timeout=self.timeout)

    def prepare_ligands(
        self, batch: Sequence[LigandBatchRequest],
    ) -> dict[int, Union[Path, DockingRunnerError]]:
        """
        DD-126: one `mk_prepare_ligand.py` launch for the whole batch
        instead of one per ligand. Produces byte-identical PDBQTs to
        `prepare_ligand` above -- only the number of processes started
        differs -- and reports any single ligand's failure against that
        ligand alone.
        """

        return _meeko_prepare_ligands_pdbqt_batch(batch, timeout=self.timeout)

    # ------------------------------------------------------

    def execute(
        self, receptor: PreparedReceptor, ligand_path: Path, box: DockingBox, workspace: Path,
    ) -> Path:
        vina_bin = resolve_binary("vina", override=self._vina_bin_override)
        #
        # "_out" is a recognized docking-output suffix (parser.py's
        # DOCKING_OUTPUT_SUFFIXES) -- naming this way means the
        # existing, unmodified VinaEngineAdapter.identify() recovers
        # exactly the same identifier this ligand was prepared under,
        # with zero new identity logic.
        #
        out_path = workspace / f"{ligand_path.stem}_out.pdbqt"

        cmd = [
            vina_bin,
            "--receptor", str(receptor.path),
        ]
        if "flex_receptor" in receptor.extra:
            cmd += ["--flex", str(receptor.extra["flex_receptor"])]
        cmd += [
            "--ligand", str(ligand_path),
            "--center_x", str(box.center[0]),
            "--center_y", str(box.center[1]),
            "--center_z", str(box.center[2]),
            "--size_x", str(box.size[0]),
            "--size_y", str(box.size[1]),
            "--size_z", str(box.size[2]),
            "--exhaustiveness", str(self.exhaustiveness),
            "--num_modes", str(self.num_modes),
            "--out", str(out_path),
        ]
        if self.seed is not None:
            cmd += ["--seed", str(self.seed)]
        if self.cpu is not None:
            cmd += ["--cpu", str(self.cpu)]

        try:
            result = subprocess.run(
                cmd, capture_output=True, text=True, encoding="utf-8", errors="replace",
                timeout=self.timeout,
            )
        except subprocess.TimeoutExpired as exc:
            raise DockingRunnerError(
                f"Vina execution for '{ligand_path}' exceeded the configured "
                f"timeout of {self.timeout}s -- treated as a per-compound "
                "docking failure, not a batch-level hang (DD-058B)."
            ) from exc
        if result.returncode != 0 or not out_path.exists():
            raise DockingRunnerError(
                f"Vina execution failed for '{ligand_path}': "
                f"{result.stderr.strip() or result.stdout.strip()}"
            )
        return out_path

    def get_version_info(self) -> Optional[str]:
        """DD-062B: best-effort `vina --version` probe -- see docking_runner.probe_binary_version."""
        try:
            vina_bin = resolve_binary("vina", override=self._vina_bin_override)
            return probe_binary_version(vina_bin)
        except Exception:
            return None
