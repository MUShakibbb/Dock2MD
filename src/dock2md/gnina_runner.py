"""
gnina_runner.py

`GninaRunner` -- fifth `DockingRunner` conformer (DD-047).

VERIFIED (real, evidence-backed -- supersedes the earlier PROVISIONAL
status, see EV-RUN-009): no GNINA binary was installed via any conda
channel available to this project (bioconda has none), but the real,
official GitHub release binaries were obtained directly and tested.
The CURRENT release (v1.3.3, CUDA-12.8-linked) fails to load on this
GPU-less machine (`libcudnn.so.9: cannot open shared object file`) --
but the older v1.1 release (a plain, non-CUDA-version-pinned build)
runs successfully, including real CNN scoring on CPU alone (GNINA
auto-detects the absence of a GPU and proceeds, printing only a
performance warning, not an error). Real docking was run against the
established real CID 3152 receptor/box, confirming this class's
command construction (mirroring `SminaRunner`'s `--receptor`/`--ligand`
/`--center_x`/`--exhaustiveness`/`--num_modes`/`--out` shape, by
lineage) was ALREADY CORRECT for this real binary -- no changes to
`build_command`/`execute` were needed. The real raw output flows
through the EXISTING, unmodified `GninaEngineAdapter` exactly as
designed, and a real end-to-end run (gate -> reconstruction -> PLIP)
succeeded. Only v1.1 is confirmed working in this environment -- v1.3.3
(and any other CUDA-pinned release) is NOT, for a real, reproducible,
missing-shared-library reason, not a code defect on Dock2MD's side.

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


class GninaRunner:
    """
    VERIFIED against the real GNINA v1.1 binary -- see module
    docstring and EV-RUN-009. Real docking, real command construction,
    zero code changes needed after empirical testing.
    """

    engine_name = "gnina"

    def __init__(
        self, *,
        gnina_bin: Optional[str] = None,
        exhaustiveness: int = 8,
        num_modes: int = 9,
        seed: Optional[int] = None,
        cnn_scoring: Optional[str] = None,
        timeout: Optional[float] = None,
        cpu: Optional[int] = None,
        default_altloc: Optional[str] = None,
    ):
        self._gnina_bin_override = gnina_bin
        self.exhaustiveness = exhaustiveness
        self.num_modes = num_modes
        self.seed = seed
        self.cnn_scoring = cnn_scoring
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

    def build_command(
        self, receptor: PreparedReceptor, ligand_path: Path, box: DockingBox, out_path: Path,
    ) -> list[str]:
        """
        Separated from `execute()` so the real subprocess command line
        is independently unit-testable without a real GNINA binary.
        The CLI contract was first inferred (EV-PREP-012) and has since
        been confirmed against real GNINA binaries (EV-RUN-009, DD-195).
        """

        gnina_bin = resolve_binary("gnina", override=self._gnina_bin_override)
        cmd = [
            gnina_bin,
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
        if self.cnn_scoring is not None:
            cmd += ["--cnn_scoring", self.cnn_scoring]
        if self.cpu is not None:
            cmd += ["--cpu", str(self.cpu)]
        return cmd

    def execute(
        self, receptor: PreparedReceptor, ligand_path: Path, box: DockingBox, workspace: Path,
    ) -> Path:
        out_path = workspace / f"{ligand_path.stem}_out.pdbqt"
        cmd = self.build_command(receptor, ligand_path, box, out_path)

        try:
            result = subprocess.run(
                cmd, capture_output=True, text=True, encoding="utf-8", errors="replace",
                timeout=self.timeout, env=external_engine_env(),
            )
        except subprocess.TimeoutExpired as exc:
            raise DockingRunnerError(
                f"GNINA execution for '{ligand_path}' exceeded the configured "
                f"timeout of {self.timeout}s -- treated as a per-compound "
                "docking failure, not a batch-level hang (DD-058B)."
            ) from exc
        if result.returncode != 0 or not out_path.exists():
            raise DockingRunnerError(
                f"GNINA execution failed for '{ligand_path}': "
                f"{result.stderr.strip() or result.stdout.strip()} -- note: "
                "GNINA v1.1 runs without a GPU (EV-RUN-009); CUDA-linked "
                "releases (e.g. v1.3.3) require a real GPU with a matching "
                "CUDA/cuDNN runtime -- confirmed working at production scale "
                "on real GPU hardware for CNN rescoring (DD-195) -- and fail "
                "to load with a missing-shared-library error on a GPU-less "
                "machine or a mismatched runtime, which is a likely cause if "
                "this failure occurred there. This class's own pose-search/"
                "docking code path (as opposed to DD-195's separate rescoring "
                "invocation) has not itself been re-exercised against a "
                "CUDA-linked release on real GPU hardware."
            )
        return out_path

    def get_version_info(self) -> Optional[str]:
        """DD-062B: best-effort `gnina --version` probe -- see docking_runner.probe_binary_version."""
        try:
            gnina_bin = resolve_binary("gnina", override=self._gnina_bin_override)
            return probe_binary_version(gnina_bin)
        except Exception:
            return None
