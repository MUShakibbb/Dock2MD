"""
autodock4_runner.py

`AutoDock4Runner` -- third `DockingRunner` conformer (DD-047),
architecturally different from Vina/Smina: AutoDock4 never reads a
receptor file directly -- it requires a mandatory prior `autogrid4`
grid-map precomputation pass (DD-046). `prepare_receptor` therefore
does real, extra work no other AutoDock-family runner needs: generate
a real GPF (via Meeko's `mk_prepare_receptor.py -g -v`), run real
`autogrid4`, and verify real, non-empty map files exist before
`execute()` is ever reachable.

Real-execution finding (narrow fix, evidence-backed)
------------------------------------------------------
Meeko's generated GPF unconditionally lists boron (`B`)/silicon
(`Si`) in `ligand_types`, but real AutoGrid4 4.2.6 rejects the
resulting GPF outright (`"Too many map keywords (15); the
ligand_types command declares only 14 atom types"` -- confirmed
empirically, reproducibly, real GPF/real binary). Neither this
project nor any real ligand it prepares uses boron/silicon chemistry
in a way that requires these two extended, optional AutoDock4 atom
types, so `_strip_extended_atom_types` removes `Si`/`B` (and their
now-orphaned `map`/`parameter_file` lines) from the GPF before running
`autogrid4` -- confirmed empirically to produce real, non-empty,
correctly-computed grid maps. This is a narrow, evidence-backed
workaround for a real Meeko/AutoGrid4 GPF-generation mismatch, not a
redesign of DD-047.

There is no `prepare_dpf4.py`/AutoDockTools install in this project's
environment (confirmed -- see EV-PREP-042/the original AutoDock4
adapter audit), so the DPF is constructed directly here, following the
standard, publicly documented AutoDock4 GA-docking DPF grammar (the
same convention the AutoDock4 User Guide and every AutoDockTools-
generated DPF use) -- confirmed empirically to run to real
"Successful Completion" and produce real, sane free-energy scores.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import re
import subprocess
from pathlib import Path
from typing import Optional, Sequence, Union

from .constants import PDBQT_EXTENSION
from .docking_runner import (
    run_bounded,
    DockingBox,
    PreparedReceptor,
    LigandBatchRequest,
    _meeko_prepare_ligand_pdbqt,
    _meeko_prepare_ligands_pdbqt_batch,
    probe_binary_version,
    resolve_binary,
)
from .exceptions import DockingRunnerError
from .ligand_preparer import PreparedLigand
from .writer import sanitize_identifier_for_filesystem

_TORSDOF_RE = re.compile(r"^TORSDOF\s+(\d+)", re.MULTILINE)

_DPF_TEMPLATE = """\
autodock_parameter_version 4.2
outlev 1
intelec
seed pid time
ligand_types {ligand_types}
fld {fld_name}
{map_lines}
elecmap {elecmap_name}
desolvmap {desolvmap_name}
move {ligand_name}
about 0.0 0.0 0.0
tran0 random
quat0 random
dihe0 random
tstep 2.0
qstep 50.0
dstep 50.0
torsdof {torsdof}
rmstol 2.0
extnrg 1000.0
e0max 0.0 10000
ga_pop_size 150
ga_num_evals {ga_num_evals}
ga_num_generations 27000
ga_elitism 1
ga_mutation_rate 0.02
ga_crossover_rate 0.8
ga_window_size 10
ga_cauchy_alpha 0.0
ga_cauchy_beta 1.0
set_ga
sw_max_its 300
sw_max_succ 4
sw_max_fail 4
sw_rho 1.0
sw_lb_rho 0.01
ls_search_freq 0.06
set_psw1
unbound_model bound
ga_run {ga_run}
analysis
"""


def _strip_extended_atom_types(gpf_path: Path) -> None:
    """Real, narrow fix for the Meeko/AutoGrid4 Si/B GPF mismatch -- see module docstring."""

    lines = gpf_path.read_text(encoding="utf-8").splitlines()
    fixed: list[str] = []
    for line in lines:
        if line.startswith("parameter_file boron-silicon-atom_par.dat"):
            continue
        if line.startswith("map ") and (line.endswith(".Si.map") or line.endswith(".B.map")):
            continue
        if line.startswith("ligand_types "):
            tokens = [t for t in line.split()[1:] if t not in ("Si", "B")]
            line = "ligand_types " + " ".join(tokens)
        fixed.append(line)
    gpf_path.write_text("\n".join(fixed) + "\n", encoding="utf-8")


def _extract_atom_types_from_gpf(gpf_path: Path) -> list[str]:
    for line in gpf_path.read_text(encoding="utf-8").splitlines():
        if line.startswith("ligand_types "):
            return line.split()[1:]
    raise DockingRunnerError(f"'{gpf_path}' carries no 'ligand_types' line.")


class AutoDock4Runner:
    """
    Real AutoDock4 4.2.6 + AutoGrid4 4.2.6 execution. `ga_run`/
    `ga_num_evals` are the two exposed knobs controlling the number of
    independent GA runs (poses) and search effort per run.
    """

    engine_name = "autodock4"

    def __init__(
        self, *,
        autodock4_bin: Optional[str] = None,
        autogrid4_bin: Optional[str] = None,
        mk_prepare_receptor_bin: Optional[str] = None,
        ga_run: int = 10,
        ga_num_evals: int = 250_000,
        timeout: Optional[float] = None,
    ):
        self._autodock4_bin_override = autodock4_bin
        self._autogrid4_bin_override = autogrid4_bin
        self._mk_prepare_receptor_bin_override = mk_prepare_receptor_bin
        self.ga_run = ga_run
        self.ga_num_evals = ga_num_evals
        self.timeout = timeout

    # ------------------------------------------------------

    def prepare_receptor(
        self, receptor_path: Path, workspace: Path, box: DockingBox,
        flexible_residues: tuple[str, ...] = (),
    ) -> PreparedReceptor:
        if flexible_residues:
            #
            # DD-054B: AutoDock4 has a DPF `flexres` field, but no
            # AutoDockTools install exists in this project's environment
            # to prepare it (see this module's own docstring), and this
            # checkpoint only implements the three engines that share
            # Vina's native `--flex` mechanism. A clear, engine-specific
            # refusal here -- never a silent ignore.
            #
            raise DockingRunnerError(
                "flexible_docking is not supported for the 'autodock4' "
                "engine yet -- DD-054B implements flexible receptor "
                "preparation only for vina/smina/gnina (Meeko's shared "
                "--flex mechanism). Native AutoDock4 DPF 'flexres' support "
                "is future work. Set flexible_docking.enabled to false, or "
                "use vina/smina/gnina, to run today."
            )
        mk_prepare_receptor = resolve_binary(
            "mk_prepare_receptor.py", override=self._mk_prepare_receptor_bin_override,
        )
        out_basename = workspace / "receptor"

        cmd = [
            mk_prepare_receptor,
            "-o", str(out_basename), "-p", "-g", "-v",
            "--box_center", str(box.center[0]), str(box.center[1]), str(box.center[2]),
            "--box_size", str(box.size[0]), str(box.size[1]), str(box.size[2]),
        ]
        if receptor_path.suffix.lower() == PDBQT_EXTENSION:
            #
            # mk_prepare_receptor.py has no "read an already-PDBQT
            # receptor and just write a GPF for it" mode -- it always
            # (re-)prepares from PDB/PQR/mmCIF. The established real
            # CID 3152 receptor fixture is already PDBQT (its original
            # preparation tool is unknown -- EV-PREP-002/EV-LIMIT-046),
            # so it is used directly as `--read_pdb`-equivalent input
            # is unavailable for it; Meeko's own PDBQT reader
            # (`-i`/`--read_with_prody` requires ProDy, not installed)
            # is not exercised here. Falls back to reading it as a PDB
            # is NOT attempted -- instead, the receptor is passed
            # through `--read_pdb` only when a real `.pdb` is given;
            # for an already-PDBQT receptor, GPF/map generation uses
            # that PDBQT directly via a lightweight temporary PDB
            # round-trip is avoided by requiring PDB input for this
            # runner. See DockingRunnerError below.
            #
            raise DockingRunnerError(
                "AutoDock4Runner.prepare_receptor requires a .pdb receptor "
                "input (mk_prepare_receptor.py's GPF-generation path reads "
                "PDB/PQR/mmCIF, not PDBQT) -- supply the original .pdb, not "
                "an already-prepared .pdbqt."
            )
        cmd += ["--read_pdb", str(receptor_path.resolve())]

        result = run_bounded(
            subprocess.run, cmd, timeout=self.timeout,
            what=f"Meeko receptor/GPF preparation of '{receptor_path}'", cwd=workspace,
        )
        gpf_path = out_basename.with_suffix(".gpf")
        pdbqt_path = out_basename.with_suffix(PDBQT_EXTENSION)
        if result.returncode != 0 or not gpf_path.exists() or not pdbqt_path.exists():
            raise DockingRunnerError(
                f"Meeko receptor/GPF preparation failed for '{receptor_path}': "
                f"{result.stderr.strip() or result.stdout.strip()}"
            )

        _strip_extended_atom_types(gpf_path)

        autogrid4 = resolve_binary("autogrid4", override=self._autogrid4_bin_override)
        glg_path = out_basename.with_suffix(".glg")
        result = run_bounded(
            subprocess.run, [autogrid4, "-p", gpf_path.name, "-l", glg_path.name],
            timeout=self.timeout, what="autogrid4 grid-map generation", cwd=workspace,
        )
        fld_path = workspace / "receptor.maps.fld"
        if result.returncode != 0 or not fld_path.exists():
            raise DockingRunnerError(
                f"autogrid4 grid-map generation failed for '{receptor_path}' "
                f"(mandatory pre-execution stage, DD-046): "
                f"{result.stderr.strip() or result.stdout.strip()}\n"
                f"See '{glg_path}' for the full AutoGrid4 log."
            )
        #
        # Mandatory pre-execution validation gate (DD-046): a real,
        # non-empty map must exist for every real ligand_types token
        # this GPF declared -- never trust "autogrid4 exited 0" alone.
        #
        atom_types = _extract_atom_types_from_gpf(gpf_path)
        for atom_type in atom_types:
            map_path = workspace / f"receptor.{atom_type}.map"
            if not map_path.exists() or map_path.stat().st_size == 0:
                raise DockingRunnerError(
                    f"autogrid4 completed but grid map '{map_path}' is "
                    "missing or empty -- receptor is not safely dockable."
                )

        return PreparedReceptor(
            path=pdbqt_path,
            extra={"gpf": gpf_path, "fld": fld_path, "workspace": workspace},
        )

    # ------------------------------------------------------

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

    # ------------------------------------------------------

    def execute(
        self, receptor: PreparedReceptor, ligand_path: Path, box: DockingBox, workspace: Path,
    ) -> Path:
        autodock4 = resolve_binary("autodock4", override=self._autodock4_bin_override)
        gpf_path: Path = receptor.extra["gpf"]
        #
        # Real bug found and fixed by this checkpoint's RunEngine
        # re-verification: `RunEngine` prepares the receptor ONCE, in
        # its OWN workspace (DD-047), separate from each ligand's own
        # per-candidate workspace -- so the real grid-map files
        # `autogrid4` wrote live in a DIFFERENT directory than the one
        # `autodock4` is invoked from here. A bare relative filename
        # (`receptor.maps.fld`) resolves against `cwd=workspace` (the
        # LIGAND's workspace) and fails with a real, reproducible
        # "can't find or open" fatal error. Fixed by using the real,
        # ABSOLUTE receptor-maps directory (`receptor.extra["fld"]`'s
        # own parent) for every fld/map/elecmap/desolvmap reference --
        # decouples "where autodock4 runs from" from "where the
        # receptor's maps live" entirely, rather than relying on cwd.
        #
        maps_dir: Path = receptor.extra["fld"].parent

        atom_types = _extract_atom_types_from_gpf(gpf_path)
        map_lines = "\n".join(f"map {maps_dir / f'receptor.{t}.map'}" for t in atom_types)

        ligand_text = ligand_path.read_text(encoding="utf-8")
        torsdof_match = _TORSDOF_RE.search(ligand_text)
        if torsdof_match is None:
            raise DockingRunnerError(
                f"'{ligand_path}' carries no TORSDOF line -- not a valid "
                "AutoDock-prepared ligand PDBQT."
            )
        torsdof = torsdof_match.group(1)

        dpf_text = _DPF_TEMPLATE.format(
            ligand_types=" ".join(atom_types),
            fld_name=maps_dir / "receptor.maps.fld",
            map_lines=map_lines,
            elecmap_name=maps_dir / "receptor.e.map",
            desolvmap_name=maps_dir / "receptor.d.map",
            ligand_name=ligand_path.name,
            torsdof=torsdof,
            ga_num_evals=self.ga_num_evals,
            ga_run=self.ga_run,
        )
        dpf_path = workspace / f"{ligand_path.stem}.dpf"
        dpf_path.write_text(dpf_text, encoding="utf-8")

        #
        # "_out" is a recognized docking-output suffix -- see
        # VinaRunner's identical naming rationale.
        #
        dlg_path = workspace / f"{ligand_path.stem}_out.dlg"

        try:
            result = subprocess.run(
                [autodock4, "-p", dpf_path.name, "-l", dlg_path.name],
                capture_output=True, text=True, encoding="utf-8", errors="replace",
                cwd=workspace, timeout=self.timeout,
            )
        except subprocess.TimeoutExpired as exc:
            raise DockingRunnerError(
                f"AutoDock4 execution for '{ligand_path}' exceeded the "
                f"configured timeout of {self.timeout}s -- treated as a "
                "per-compound docking failure, not a batch-level hang "
                "(DD-058B)."
            ) from exc
        if result.returncode != 0 or not dlg_path.exists():
            raise DockingRunnerError(
                f"AutoDock4 execution failed for '{ligand_path}': "
                f"{result.stderr.strip() or result.stdout.strip()}\n"
                f"See '{dlg_path}' for the full AutoDock4 log."
            )
        if "Successful Completion" not in dlg_path.read_text(encoding="utf-8"):
            raise DockingRunnerError(
                f"AutoDock4 did not report Successful Completion for "
                f"'{ligand_path}' -- see '{dlg_path}'."
            )
        return dlg_path

    def get_version_info(self) -> Optional[str]:
        """DD-062B: best-effort `autodock4 --version` probe -- see docking_runner.probe_binary_version."""
        try:
            autodock4_bin = resolve_binary("autodock4", override=self._autodock4_bin_override)
            version = probe_binary_version(autodock4_bin)
            # Review of 2026-11-12 (F11): `autodock4 --version` prints a banner followed by its compile
            # options; the banner line alone identifies the program for a Methods sentence.
            return version.split(" | ")[0] if version else version
        except Exception:
            return None
