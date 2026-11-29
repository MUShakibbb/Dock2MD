"""
solvation.py

DD-065: thin, real subprocess wrappers around `gmx editconf`/`solvate`/
`genion` -- GROMACS performs preparation, this module only orchestrates
(Implementation Replacement Principle: box generation, solvation, and
ion placement are exactly the kind of authoritative scientific
operation Dock2MD must never reimplement). Every function here was
exercised manually, for real, against both a GAFF2/ACPYPE-parameterized
and a CGenFF-parameterized system before being written (DD-065's
manual-first verification) -- box/solvate/genion behavior is identical
across both, confirmed real (same commands, same flags, only the
input topology/coordinate files differ).

Real, confirmed defaults, not arbitrary: `-d 1.2 -bt cubic` (a 1.2 nm
solute-to-box-edge margin, comfortably covering `rvdw`/`rcoulomb` = 1.2
nm cutoffs used in real verification), `-pname NA -nname CL -neutral`
(standard monovalent neutralization, matching the real receptor's own
declared net charge in both verified real runs: -9 e, requiring 9 Na+
either way).

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional

from .docking_runner import resolve_binary
from .exceptions import DockingRunnerError, PreparationError

DEFAULT_BOX_DISTANCE_NM = 1.2
DEFAULT_BOX_TYPE = "cubic"
DEFAULT_WATER_MODEL_GRO = "spc216.gro"  # GROMACS's own bundled generic-water box, real-water-model-neutral (tip3p/spc/spce all use it as the solvent-box template)
DEFAULT_ION_CONCENTRATION_M = 0.0
DEFAULT_ION_POSITIVE = "NA"
DEFAULT_ION_NEGATIVE = "CL"

# Real GROMACS `editconf -bt` box-shape values -- never a Dock2MD invention.
_VALID_BOX_TYPES = frozenset({"cubic", "dodecahedron", "octahedron", "triclinic"})


@dataclass(frozen=True, slots=True)
class SolvationConfig:
    """
    The resolved, effective solvation configuration for one MD run --
    user-declared where given, this module's own documented default
    otherwise, never ambiguous about which. Deliberately does NOT
    include a water-model field: both real `ParameterizationBackend`
    conformers' own output implicitly assumes TIP3P (ACPYPE's
    `_GMX.itp`/`.gro`, CGenFF's own `.str` header -- see
    `force_field_policy.py`'s own documented finding), so the water
    model is a real chemistry coupling to the ligand's own
    parameterization ecosystem, not an independent scientific choice
    Dock2MD can safely expose as a free-form override without risking
    a silent receptor/ligand water-model mismatch.
    """

    box_type: str
    box_distance_nm: float
    ion_concentration_m: float
    ion_positive: str
    ion_negative: str


def resolve_solvation_config(raw: Optional[dict[str, Any]]) -> SolvationConfig:
    """
    Validation-before-authorship (DD-063B): refuses an invalid
    solvation declaration before any real GROMACS subprocess runs, the
    same discipline `ExecutionPolicy.ScientificValidator` applies to
    `protocol.*`. Lives here rather than in `execution_policy.py`
    because solvation is entirely `PreparationEngine`'s own concern --
    it happens before an `ExecutionPlan` (or even a `PreparedSystem`)
    exists, so DD-063C's Type A/B/C/D taxonomy (built for SIMULATION-
    stage settings) does not apply; `PreparationError` is this layer's
    own, already-established refusal mechanism (matching every other
    preparation-time validation in this module and `topology_merge.py`).

    `raw` is the type-checked (never scientifically validated)
    `solvation:` YAML section -- `md_workflow_config.py`'s own job is
    "numbers are numbers, strings are strings," mirroring exactly how
    it treats `protocol:`; this function performs the actual scientific
    judgment, mirroring `ScientificValidator`'s role for `protocol:`.
    `None`/`{}` (the section omitted entirely) resolves to today's
    exact prior hardcoded behavior, byte-for-byte -- solvation
    configurability is additive, never a behavior change by default.
    """

    raw = raw or {}
    box = raw.get("box") or {}
    ions = raw.get("ions") or {}

    box_type = box.get("type", DEFAULT_BOX_TYPE)
    if box_type not in _VALID_BOX_TYPES:
        raise PreparationError(
            f"'solvation.box.type'={box_type!r} is not a real GROMACS "
            "editconf box type.",
            expected=f"one of {sorted(_VALID_BOX_TYPES)}",
            found=repr(box_type),
        )

    distance_nm = box.get("distance_nm", DEFAULT_BOX_DISTANCE_NM)
    if distance_nm <= 0:
        raise PreparationError(
            f"'solvation.box.distance_nm'={distance_nm!r} must be positive "
            "-- a solute-to-box-edge margin of zero or less leaves no room "
            "to solvate.",
            expected="a positive number of nanometers",
            found=repr(distance_nm),
        )

    concentration_m = ions.get("concentration_m", DEFAULT_ION_CONCENTRATION_M)
    if concentration_m < 0:
        raise PreparationError(
            f"'solvation.ions.concentration_m'={concentration_m!r} must not "
            "be negative.",
            expected="a non-negative molar concentration",
            found=repr(concentration_m),
        )

    positive = ions.get("positive", DEFAULT_ION_POSITIVE)
    negative = ions.get("negative", DEFAULT_ION_NEGATIVE)
    if not positive.strip():
        raise PreparationError(
            "'solvation.ions.positive' must be a non-empty ion name.",
            expected="a non-empty string", found=repr(positive),
        )
    if not negative.strip():
        raise PreparationError(
            "'solvation.ions.negative' must be a non-empty ion name.",
            expected="a non-empty string", found=repr(negative),
        )
    positive = positive.strip().upper()
    negative = negative.strip().upper()
    if positive == negative:
        raise PreparationError(
            f"'solvation.ions.positive' and 'solvation.ions.negative' "
            f"resolved to the same ion ({positive!r}) -- refusing an "
            "internally inconsistent neutralization declaration.",
            expected="two different ion names",
            found=f"positive={positive!r}, negative={negative!r}",
        )

    return SolvationConfig(
        box_type=box_type,
        box_distance_nm=float(distance_nm),
        ion_concentration_m=float(concentration_m),
        ion_positive=positive,
        ion_negative=negative,
    )


# F-22 / DD-267: the one rule owner for how a resolved, GROMACS-vocabulary
# `SolvationConfig` is realised by OpenMM's `Modeller.addSolvent`. Pure --
# never imports `openmm`, so `md_workflow_config` can call it at load time.
#
# Box shape: OpenMM 8.x `boxShape` builds the same lattices as `editconf -bt`
# (xy-square rhombic dodecahedron; truncated octahedron), with the box width
# equal to the periodic-image distance in both. GROMACS `triclinic` sizes
# each axis from the solute's own extent -- OpenMM has no equivalent.
OPENMM_BOX_SHAPES = {"cubic": "cube", "dodecahedron": "dodecahedron", "octahedron": "octahedron"}

# Ions: GROMACS genion residue names (Amber-style and CHARMM-style) -> OpenMM
# `addSolvent` ion names. Deliberately limited to ions whose templates are
# known present in both shipped OpenMM force fields (amber14 tip3p ions,
# charmm36.xml); anything else is refused rather than guessed.
OPENMM_POSITIVE_IONS = {"NA": "Na+", "SOD": "Na+", "K": "K+", "POT": "K+"}
OPENMM_NEGATIVE_IONS = {"CL": "Cl-", "CLA": "Cl-"}

# `editconf -d d` (cubic/dodecahedron/octahedron) sets the box to the solute
# diameter + 2*d. OpenMM's `padding=p` sets it to max(2*R + p, 2*p), R the
# bounding-sphere radius (2*R >= diameter). So p = 2*d gives a box never
# smaller than GROMACS's for the same YAML. EV-MD-029's post-D.6a volumes
# (561.6 vs 390.2 nm^3 at p = d) are exactly the p = d shortfall.
EDITCONF_DISTANCE_TO_OPENMM_PADDING = 2.0


@dataclass(frozen=True, slots=True)
class OpenMMSolvation:
    """How one `SolvationConfig` is realised by `Modeller.addSolvent` (plain floats/strings)."""

    box_shape: str
    padding_nm: float
    positive_ion: str
    negative_ion: str
    ionic_strength_m: float
    neutralize: bool = True

    def provenance(self) -> dict[str, Any]:
        return {
            "openmm_box_shape": self.box_shape,
            "openmm_padding_nm": self.padding_nm,
            "openmm_positive_ion": self.positive_ion,
            "openmm_negative_ion": self.negative_ion,
            "openmm_ionic_strength_m": self.ionic_strength_m,
            "openmm_neutralize": self.neutralize,
            # Stated, not hidden: genion counts salt pairs from the whole
            # cell volume, OpenMM from the number of waters / 55.4 M.
            "openmm_salt_count_basis": "water molecules / 55.4 M (genion: cell volume)",
        }


def resolve_openmm_solvation(config: SolvationConfig) -> OpenMMSolvation:
    """
    F-22 / DD-267: refuses (never silently substitutes) any declared value
    OpenMM cannot build faithfully. Raises `PreparationError`.
    """

    box_shape = OPENMM_BOX_SHAPES.get(config.box_type)
    if box_shape is None:
        raise PreparationError(
            f"'solvation.box.type'={config.box_type!r} has no OpenMM equivalent "
            "-- engine: openmm would silently build a different box.",
            expected=f"one of {sorted(OPENMM_BOX_SHAPES)} with engine: openmm",
            found=repr(config.box_type),
            fix_suggestion=(
                "Use 'dodecahedron' (the most compact) or 'cubic', or run this "
                "config with engine: gromacs."
            ),
        )
    positive = OPENMM_POSITIVE_IONS.get(config.ion_positive)
    if positive is None:
        raise PreparationError(
            f"'solvation.ions.positive'={config.ion_positive!r} is not supported "
            "with engine: openmm.",
            expected=f"one of {sorted(OPENMM_POSITIVE_IONS)}",
            found=repr(config.ion_positive),
            fix_suggestion="Use NA (sodium) or K (potassium), or run with engine: gromacs.",
        )
    negative = OPENMM_NEGATIVE_IONS.get(config.ion_negative)
    if negative is None:
        raise PreparationError(
            f"'solvation.ions.negative'={config.ion_negative!r} is not supported "
            "with engine: openmm.",
            expected=f"one of {sorted(OPENMM_NEGATIVE_IONS)}",
            found=repr(config.ion_negative),
            fix_suggestion="Use CL (chloride), or run with engine: gromacs.",
        )
    return OpenMMSolvation(
        box_shape=box_shape,
        padding_nm=EDITCONF_DISTANCE_TO_OPENMM_PADDING * config.box_distance_nm,
        positive_ion=positive,
        negative_ion=negative,
        ionic_strength_m=config.ion_concentration_m,
        neutralize=True,
    )


def _resolve_gmx(gmx_bin: Optional[str]) -> str:
    try:
        return resolve_binary("gmx", override=gmx_bin)
    except DockingRunnerError as exc:
        raise PreparationError(str(exc)) from exc


def _run(cmd: list[str], *, cwd: Path, timeout: Optional[float], stdin: Optional[str] = None) -> subprocess.CompletedProcess:
    try:
        return subprocess.run(
            cmd, cwd=cwd, capture_output=True, text=True,
            encoding="utf-8", errors="replace",
            timeout=timeout, input=stdin, check=False,
        )
    except subprocess.TimeoutExpired as exc:
        raise PreparationError(f"'{' '.join(cmd)}' timed out after {timeout}s.") from exc
    except OSError as exc:
        raise PreparationError(f"Could not execute '{' '.join(cmd)}': {exc}") from exc


def _require_success(result: subprocess.CompletedProcess, step: str) -> None:
    if result.returncode != 0:
        raise PreparationError(
            f"{step} exited {result.returncode}.\n"
            f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}",
        )


def ensure_gro(
    coordinate_path: Path, workspace: Path, *,
    gmx_bin: Optional[str] = None,
    timeout: Optional[float] = None,
) -> Path:
    """
    Normalizes a ligand coordinate file to `.gro` -- a real, confirmed
    need: `ACPYPEBackend`'s native coordinate format is `.gro`,
    `CGenFFBackend`'s is `.pdb` (both real, unchanged backend
    behavior, not a defect in either). Rather than teaching
    `topology_merge.py`'s merge logic to parse two coordinate formats
    itself, this wraps `gmx editconf`'s own real format conversion --
    GROMACS performs the conversion, Dock2MD only orchestrates it.
    A `.gro` input is returned unchanged (no redundant conversion).
    """

    coordinate_path = Path(coordinate_path)
    if coordinate_path.suffix.lower() == ".gro":
        return coordinate_path

    gmx = _resolve_gmx(gmx_bin)
    out_path = Path(workspace) / f"{coordinate_path.stem}.gro"
    cmd = [gmx, "editconf", "-f", str(coordinate_path), "-o", str(out_path)]
    result = _run(cmd, cwd=workspace, timeout=timeout)
    _require_success(result, "gmx editconf (format normalization)")
    return out_path


def build_box(
    coordinate_path: Path, workspace: Path, *,
    distance_nm: float = DEFAULT_BOX_DISTANCE_NM,
    box_type: str = DEFAULT_BOX_TYPE,
    gmx_bin: Optional[str] = None,
    timeout: Optional[float] = None,
) -> Path:
    gmx = _resolve_gmx(gmx_bin)
    out_path = Path(workspace) / "system_box.gro"
    cmd = [
        gmx, "editconf", "-f", str(coordinate_path), "-o", str(out_path),
        "-c", "-d", str(distance_nm), "-bt", box_type,
    ]
    result = _run(cmd, cwd=workspace, timeout=timeout)
    _require_success(result, "gmx editconf (box)")
    return out_path


def solvate(
    boxed_coordinate_path: Path, topology_path: Path, workspace: Path, *,
    solvent_box: str = DEFAULT_WATER_MODEL_GRO,
    gmx_bin: Optional[str] = None,
    timeout: Optional[float] = None,
) -> Path:
    """
    Solvates in place against `topology_path` -- `gmx solvate` itself
    appends the real solvent-molecule count directly into the given
    `.top` file (confirmed real behavior; not something this wrapper
    does itself).
    """

    gmx = _resolve_gmx(gmx_bin)
    out_path = Path(workspace) / "system_solv.gro"
    cmd = [
        gmx, "solvate", "-cp", str(boxed_coordinate_path), "-cs", solvent_box,
        "-o", str(out_path), "-p", str(topology_path),
    ]
    result = _run(cmd, cwd=workspace, timeout=timeout)
    _require_success(result, "gmx solvate")
    return out_path


def neutralize(
    solvated_coordinate_path: Path, topology_path: Path, workspace: Path, *,
    grompp_mdp: Path,
    pname: str = "NA",
    nname: str = "CL",
    conc_m: float = DEFAULT_ION_CONCENTRATION_M,
    gmx_bin: Optional[str] = None,
    timeout: Optional[float] = None,
) -> Path:
    """
    `gmx genion` requires a real `.tpr` (a preprocessing pass, not a
    production run -- `grompp_mdp` only needs to be structurally valid,
    same real minimal EM-style `.mdp` used throughout this project's
    own manual GROMACS verification steps, e.g. DD-064C/DD-064D).
    Selects the `SOL` group non-interactively via stdin, mirroring the
    standard real GROMACS neutralization workflow.

    `-conc` is genion's own real flag for adding ions to a target bulk
    molar concentration ON TOP OF neutralization (never a Dock2MD
    reimplementation of that logic) -- passed explicitly, always,
    rather than only when non-zero, since genion's own documented
    default for an omitted `-conc` is `0`, so passing `0.0` explicitly
    is behaviorally identical to never passing it at all.
    """

    gmx = _resolve_gmx(gmx_bin)
    tpr_path = Path(workspace) / "ions.tpr"
    grompp_cmd = [
        gmx, "grompp", "-f", str(grompp_mdp), "-c", str(solvated_coordinate_path),
        "-p", str(topology_path), "-o", str(tpr_path), "-maxwarn", "5",
    ]
    grompp_result = _run(grompp_cmd, cwd=workspace, timeout=timeout)
    _require_success(grompp_result, "gmx grompp (pre-genion)")

    out_path = Path(workspace) / "system_ions.gro"
    genion_cmd = [
        gmx, "genion", "-s", str(tpr_path), "-o", str(out_path),
        "-p", str(topology_path), "-pname", pname, "-nname", nname,
        "-neutral", "-conc", str(conc_m),
    ]
    genion_result = _run(genion_cmd, cwd=workspace, timeout=timeout, stdin="SOL\n")
    _require_success(genion_result, "gmx genion")
    return out_path


def validate_with_grompp(
    coordinate_path: Path, topology_path: Path, workspace: Path, *,
    grompp_mdp: Path,
    output_name: str = "system_em.tpr",
    gmx_bin: Optional[str] = None,
    timeout: Optional[float] = None,
) -> Path:
    """
    The final, real, decisive validation this project has relied on
    throughout DD-064C/DD-064D: a successful `grompp` run against the
    fully assembled system is the actual evidence a `PreparedSystem`
    is real and usable, not merely file-existence checks.
    """

    gmx = _resolve_gmx(gmx_bin)
    out_path = Path(workspace) / output_name
    cmd = [
        gmx, "grompp", "-f", str(grompp_mdp), "-c", str(coordinate_path),
        "-p", str(topology_path), "-o", str(out_path), "-maxwarn", "5",
    ]
    result = _run(cmd, cwd=workspace, timeout=timeout)
    _require_success(result, "gmx grompp (final validation)")
    return out_path
