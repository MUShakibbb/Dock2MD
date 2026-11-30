"""
smina_runner.py

`SminaRunner` -- second `DockingRunner` conformer (DD-047). Structurally
identical to `VinaRunner` (same Meeko-based receptor/ligand preparation,
same PDBQT atom grammar, same `--center_x`/`--size_x`/`--out` CLI
shape -- confirmed via `smina --help` against the real `smina`
2020.12.10 binary), differing only in the executable name and its
real `-r`/`-l` short-flag convention.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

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
    external_engine_env,
    probe_binary_version,
    resolve_binary,
)
from .exceptions import DockingRunnerError
from .ligand_preparer import PreparedLigand
from .writer import sanitize_identifier_for_filesystem


class SminaRunner:
    """Real Smina execution -- see `VinaRunner`'s docstring for the shared design."""

    engine_name = "smina"

    def __init__(
        self, *,
        smina_bin: Optional[str] = None,
        exhaustiveness: int = 8,
        num_modes: int = 9,
        seed: Optional[int] = None,
        timeout: Optional[float] = None,
        cpu: Optional[int] = None,
        default_altloc: Optional[str] = None,
    ):
        self._smina_bin_override = smina_bin
        self.exhaustiveness = exhaustiveness
        self.num_modes = num_modes
        self.seed = seed
        self.timeout = timeout
        # DD-058D: see VinaRunner.cpu's docstring -- identical rationale.
        self.cpu = cpu
        # DD-114: see VinaRunner's docstring -- identical rationale.
        self._default_altloc = default_altloc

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

    def prepare_ligand(self, ligand: PreparedLigand, workspace: Path) -> Path:
        # DD-058H: sanitize before it becomes a workspace path component
        # -- see VinaRunner.prepare_ligand's comment for the full reasoning.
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

    def execute(
        self, receptor: PreparedReceptor, ligand_path: Path, box: DockingBox, workspace: Path,
    ) -> Path:
        smina_bin = resolve_binary("smina", override=self._smina_bin_override)
        out_path = workspace / f"{ligand_path.stem}_out.pdbqt"

        cmd = [
            smina_bin,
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
                timeout=self.timeout, env=external_engine_env(),
            )
        except subprocess.TimeoutExpired as exc:
            raise DockingRunnerError(
                f"Smina execution for '{ligand_path}' exceeded the configured "
                f"timeout of {self.timeout}s -- treated as a per-compound "
                "docking failure, not a batch-level hang (DD-058B)."
            ) from exc
        if result.returncode != 0 or not out_path.exists():
            raise DockingRunnerError(
                f"Smina execution failed for '{ligand_path}': "
                f"{result.stderr.strip() or result.stdout.strip()}"
            )
        return out_path

    def get_version_info(self) -> Optional[str]:
        """DD-062B: best-effort `smina --version` probe -- see docking_runner.probe_binary_version."""
        try:
            smina_bin = resolve_binary("smina", override=self._smina_bin_override)
            return probe_binary_version(smina_bin)
        except Exception:
            return None
