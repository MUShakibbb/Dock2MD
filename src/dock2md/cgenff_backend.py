"""
cgenff_backend.py

DD-064D: `CGenFFBackend`, the third `ParameterizationBackend` conformer,
implementing DD-064C's frozen research findings (CGenFF/CHARMM36 as a
third, explicitly-scoped ecosystem alongside `ACPYPEBackend`, DD-064A-R,
and the research-frozen OpenFF ecosystem, DD-064B). No architecture
change: reuses `ParameterizationBackend`, `NativeLigandParameters`,
`GromacsLigandTopology`, `ParameterSource` exactly as DD-063E/DD-064A
defined them.

Built manual-first, per explicit instruction: the real donepezil
(PubChem CID 3152) `.str`/`.mol2`/`.err` files obtained during DD-064C's
empirical verification were re-run by hand through the full pipeline
again before any of this module was written, confirming every real
detail below rather than trusting the prior DD-064C write-up alone.

Why this backend is structurally different from `ACPYPEBackend`, and
why that is a real divergence, not a stylistic choice
-----------------------------------------------------
DD-064C Q1 (real, verified, not assumed): CGenFF's own perception/
atom-typing step has no freely-installable local path -- only the
CGenFF web app or a separately-licensed standalone binary, both
requiring external registration Dock2MD cannot perform on a user's
behalf. Per explicit instruction, this backend NEVER submits to
ParamChem or the CGenFF web service itself, and never downloads
anything. It exclusively CONSUMES an already-obtained `.str` (+ its
companion `.mol2`) that the caller supplies -- this is the
`ParameterSource.PROVIDED` case `parameterization_backend.py`'s own
docstring already anticipated for CGenFF, mirroring how
`GlideEngineAdapter` only ever consumes an already-produced `.maegz`
and never executes Glide itself.

A second, real structural difference from `ACPYPEBackend`: ACPYPE's
single CLI call produces BOTH native (Amber prmtop/inpcrd) AND
GROMACS-ready (`_GMX.itp`/`_GMX.gro`) output in one shot, which is why
`ACPYPEBackend.parameterize()` and `.to_gromacs_topology()` both read
from that one real run. CGenFF's real ecosystem keeps these two steps
genuinely separate: CGenFF itself produces only the native `.str`
(CHARMM RTF+PRM stream, no GROMACS awareness at all); a distinct,
separately-maintained tool, `cgenff_charmm2gmx` (Lemkul-Lab, the
correct, actively-maintained successor identified in DD-064C -- NOT
`charmm2gmx`, which explicitly disclaims doing this and was only used
to build the one-time bulk force-field port), performs the GROMACS
export. This backend mirrors that real separation: `parameterize()`
validates and records the native `.str`/`.mol2` state; `.to_gromacs_
topology()` is where `cgenff_charmm2gmx.py` actually runs. This is a
deliberate divergence from `ACPYPEBackend`'s collapsed structure,
justified by a genuine difference in the underlying tools, not
invented for its own sake (per explicit instruction: "only diverge
where CGenFF genuinely requires different behavior").

The residue-name normalization invariant (DD-064C, re-confirmed here)
-----------------------------------------------------------------
Real, previously-verified finding: `cgenff_charmm2gmx.py` derives the
`.itp`'s `[ moleculetype ]`/residue name from the raw `.mol2`'s
`MOLECULE` name field, but its `_ini.pdb` writer silently truncates
that same string to 4 characters (PDB's fixed-width `resName` field),
with no warning. The real, unmodified donepezil `.mol2` has `MOLECULE`
field `pubchem:3152`, producing `.itp` residue `pubchem:3152` against
`.pdb` residue `pubc` -- a genuine cross-file identity break (DD-063B
Invariant 5). This backend requires the caller to supply an explicit,
already-clean `resname` (1-4 alphanumeric characters) rather than
attempting to auto-sanitize an arbitrary upstream string -- Dock2MD
already tracks stable per-compound identity elsewhere in its pipeline
(e.g. `compound_identity.py`), and a caller-supplied clean identifier
is more robust than inventing a truncation/substitution heuristic here.
The mol2's ORIGINAL `MOLECULE` field is never silently discarded: it is
captured verbatim into `backend_run_diagnostics` before being replaced.

A second, real, closely-related finding surfaced only by actually
re-running the full pipeline while building this module (not present
in the original DD-064C write-up): `cgenff_charmm2gmx.py`'s OUTPUT
FILENAMES are derived from `argv[1]` (which must equal the `.str`'s own
`RESI` token exactly, for correct topology-block extraction) -- NOT
from the `.mol2`'s `MOLECULE` field. Since the real `.str`'s `RESI`
token was `pubchem:` (colon included), the tool's real output files
were literally named `pubchem:.itp`, `pubchem:.prm`, etc. -- a
filesystem-legal but unsafe-for-portability artifact name Dock2MD must
not propagate into its own file layout. This backend renames the
tool's real output files (still located via the exact `RESI`-token-
derived name the tool actually wrote) to the caller's clean `resname`
immediately after the real subprocess call succeeds, before returning
any path to the caller.

Penalty handling (DD-063C's disclose-only philosophy, DD-064C Q2/Q5)
----------------------------------------------------------------
Every real penalty value CGenFF reports (aggregate `param penalty`/
`charge penalty` on the `RESI` line, per-parameter `penalty=` values in
the BONDS/ANGLES/DIHEDRALS sections, and the `.str`'s own in-file
penalty-interpretation guidance comment) is captured and surfaced
verbatim. Nothing here classifies, thresholds, or reinterprets a
penalty value -- Dock2MD reports what CGenFF reports, it does not
adjudicate between CGenFF's own two guidance channels (DD-064C Q5).

Explicitly out of scope (DD-064C Q5, unchanged here)
-----------------------------------------------------
The CGenFF Parameter Optimizer (real QM dihedral refitting via Psi4/
LSFitPar) is not implemented, referenced, or invoked anywhere in this
module. It authors new force-field parameters rather than consuming
CGenFF's output, which would place Dock2MD inside force-field
parameterization authorship -- against DD-063A's governing invariant.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Any, Optional

from .docking_runner import resolve_binary
from .exceptions import DockingRunnerError, ParameterExportError, ParameterizationError
from .parameterization_backend import (
    GromacsLigandTopology,
    NativeLigandParameters,
    ParameterSource,
)

_CGENFF_PROGRAM_VERSION_RE = re.compile(r"CGenFF\)\s*program version\s+([\d.]+)")
_CGENFF_FF_VERSION_RE = re.compile(
    r"For use with CGenFF topology and parameter files version\s+([\d.]+)"
)
_RESI_LINE_RE = re.compile(
    r"^RESI\s+(\S+)\s+([\-\d.]+)\s*!\s*param penalty=\s*([\d.]+)\s*;\s*charge penalty=\s*([\d.]+)",
    re.MULTILINE,
)
#
# Excludes RESI lines (real, confirmed need: the RESI header line
# itself contains "penalty=" twice -- "param penalty=" and "charge
# penalty=" -- and would otherwise be captured twice, once here and
# once already in `backend_run_diagnostics`'s aggregate summary).
# Only real per-parameter BONDS/ANGLES/DIHEDRALS penalty lines match.
#
_PARAM_PENALTY_LINE_RE = re.compile(r"^(?!RESI)(\S.*penalty=\s*[1-9][\d.]*.*)$", re.MULTILINE)
_PENALTY_GUIDANCE_RE = re.compile(
    r'(!\s*"penalty".*?mandate extensive validation/optimization\.)', re.DOTALL,
)
_VERSION_MISMATCH_WARNING = "WARNING: CGenFF versions are not equivalent!"
# DD-169: the converter's own `check_versions()` prints the two versions it
# compared, one per source file. Capturing the numbers -- not just the
# mismatch boolean -- is what makes a run reproducible after the fact.
_CONVERTER_DETECTED_VERSION_RE = re.compile(
    r"--Version of CGenFF detected in\s+(\S+)\s*:\s*(\S+)"
)
# DD-169: the converter is a separate Lemkul Lab download, and a clone
# leaves the user holding a directory rather than a `PATH` entry.
_CANONICAL_CONVERTER_NAME = "cgenff_charmm2gmx.py"
_LEGACY_CONVERTER_DIR = "legacy_scripts"
_VALID_RESNAME_RE = re.compile(r"^[A-Za-z0-9]{1,4}$")


def _require_rdkit():
    try:
        from rdkit import Chem
    except ImportError as exc:
        raise ParameterizationError(
            "RDKit is required to cross-check the provided .mol2 against "
            "the already-validated ligand chemistry.",
            fix_suggestion=(
                "Install RDKit with 'conda install -c conda-forge rdkit' "
                "(or 'conda env create -f environment.yml'), then "
                "re-run this command."
            ),
        ) from exc
    return Chem


def _find_resi_token(str_text: str) -> str:
    matches = re.findall(r"^RESI\s+(\S+)", str_text, re.MULTILINE)
    if not matches:
        raise ParameterizationError(
            "Could not find a 'RESI <token>' line in the provided .str file "
            "-- not a valid CGenFF stream file, or it defines more than one "
            "molecule (this backend, like cgenff_charmm2gmx.py itself, "
            "supports exactly one molecule per .str).",
        )
    if len(matches) > 1:
        # DN-005: a multi-RESI .str previously passed this check on its
        # first match alone and the wrong molecule's parameters were
        # silently used downstream. Refuse instead -- the error message
        # below has claimed this refusal since the file was written.
        raise ParameterizationError(
            "The provided .str file defines more than one molecule "
            f"({len(matches)} 'RESI' records: {', '.join(matches)}) -- this "
            "backend, like cgenff_charmm2gmx.py itself, supports exactly "
            "one molecule per .str, and will not guess which one to use.",
            expected="exactly one 'RESI <token>' record",
            found=f"{len(matches)} records: {', '.join(matches)}",
            fix_suggestion="Split the .str into one file per molecule and "
            "re-run with the single ligand's own stream.",
        )
    return matches[0]


def build_paramchem_stream(ligand_rtf: Path, ligand_prm: Path) -> str:
    """
    Bridges a CHARMM-GUI ligand's split `lig.rtf`/`lig.prm` pair into
    the single combined ParamChem `.str` stream `cgenff_charmm2gmx.py`
    itself requires -- a pure text-format adapter, not a re-derivation
    of any chemistry. `cgenff_charmm2gmx.py`'s own `get_charmm_rtp_lines`
    scans ONE file for a `RESI <name> ... END` block; its
    `get_charmm_prm_lines` scans the SAME file for a line starting
    "read para", then collects everything up to the next `END` as
    parameter sections (`BONDS`/`ANGLES`/`DIHEDRALS`/`IMPROPERS`). Two
    real ParamChem `.str` files already in this repo
    (`donapezil_Raw/donapezil_Raw.str`,
    `cgenff_charmm2gmx/tests/test_data/jz4.str`) confirm the real
    marker line is `read param card flex append`. CHARMM-GUI's own
    `lig.rtf` already ends in a real `RESI ... END` topology block and
    `lig.prm` already ends in a real `BONDS ... END` parameter block
    (confirmed against a real CHARMM-GUI job,
    `charmm-gui/charmm-gui-8471736604/`) -- concatenating them with the
    synthetic marker line in between produces exactly the shape both
    scanners expect, with no other transformation.

    Returned as a string, not written to disk here -- `cgenff_charmm2gmx.py`
    is invoked as an external subprocess and reads its `.str` argument
    by path, so the caller (not this pure adapter) is responsible for
    writing the returned text to a workspace-scoped file immediately
    before that one subprocess call.
    """

    rtf_text = Path(ligand_rtf).read_text(encoding="utf-8")
    prm_text = Path(ligand_prm).read_text(encoding="utf-8")
    _find_resi_token(rtf_text)  # fails fast on a malformed/missing RESI block
    return f"{rtf_text}\nread param card flex append\n{prm_text}"


def _read_mol2_molecule_name(mol2_text: str) -> str:
    lines = mol2_text.splitlines()
    for i, line in enumerate(lines):
        if line.strip() == "@<TRIPOS>MOLECULE":
            if i + 1 >= len(lines):
                raise ParameterizationError(
                    "'.mol2' file's @<TRIPOS>MOLECULE section has no name line.",
                )
            return lines[i + 1].strip()
    raise ParameterizationError("'.mol2' file has no @<TRIPOS>MOLECULE section.")


def _write_sanitized_mol2(mol2_text: str, clean_name: str) -> str:
    """
    Replaces ONLY the `@<TRIPOS>MOLECULE` name line -- every atom name,
    coordinate, and bond stays byte-identical to the original upload.
    This is the DD-064C residue-name normalization invariant: the
    generated `.itp`/`_ini.pdb` residue identity is sourced from this
    field by `cgenff_charmm2gmx.py`, so fixing it here (once, before
    conversion) is what keeps both output files consistent.
    """

    lines = mol2_text.splitlines()
    for i, line in enumerate(lines):
        if line.strip() == "@<TRIPOS>MOLECULE":
            lines[i + 1] = clean_name
            return "\n".join(lines) + "\n"
    raise ParameterizationError("'.mol2' file has no @<TRIPOS>MOLECULE section.")


def _count_str_atom_lines(str_text: str, resi_token: str) -> int:
    """
    Counts `ATOM` lines within the matched `RESI <resi_token>` block
    only -- mirrors `cgenff_charmm2gmx.py`'s own `get_charmm_rtp_lines`
    block-matching logic exactly (bounded by the next `RESI` or `END`
    line), never counting atoms from an unrelated block in the same
    file. A textual/structural count, not a chemistry re-derivation --
    the same class of check `ACPYPEBackend._read_prmtop_atom_count`
    already performs for DD-063B Invariant 5.
    """

    in_block = False
    count = 0
    for line in str_text.splitlines():
        if line.startswith("RESI"):
            in_block = line.split()[1] == resi_token if len(line.split()) > 1 else False
            continue
        if line.startswith("END"):
            in_block = False
            continue
        if in_block and line.startswith("ATOM"):
            count += 1
    return count


class CGenFFBackend:
    """
    Consumes an already-obtained CGenFF `.str`/`.mol2` pair -- see the
    module docstring for why this backend is `ParameterSource.PROVIDED`
    -only and structurally distinct from `ACPYPEBackend`.

    One instance is tied to one already-parameterized ligand (the real
    CGenFF `.str`/`.mol2` pair is obtained per-ligand, by a human, via
    an external service Dock2MD cannot invoke) -- unlike `ACPYPEBackend`,
    which is ligand-agnostic and reusable across many `parameterize()`
    calls. This mirrors how a caller would need a fresh
    `GlideEngineAdapter`-style file reference per distinct docking
    output, not a reusable "run this for any molecule" object.

    `cgenff_charmm2gmx_script` (DD-073), like `ACPYPEBackend`'s own
    `acpype_bin`, is resolved through the exact same shared
    `resolve_binary()` policy every other external tool this project
    invokes uses -- explicit override wins, otherwise `PATH` is
    searched (`require_executable=False`: this one real script is
    invoked as `[python_bin, script_path, ...]`, never executed
    directly, so it does not need its own execute bit set the way a
    real standalone binary does -- see `resolve_binary`'s own
    docstring). `cgenff_charmm2gmx.py` is third-party software
    (Lemkul-Lab) Dock2MD never vendors or redistributes -- treated
    exactly like GROMACS/ACPYPE/Open Babel/the docking engines, not a
    bundled Dock2MD file, and not a special-cased resolver of its own.
    Resolution is lazy (deferred to `to_gromacs_topology()`, the one
    real call site that actually needs it), mirroring
    `ACPYPEBackend._resolve`'s own precedent exactly, so a missing
    script only surfaces a clear, actionable error at the point it
    would actually be used, not merely constructed.
    """

    backend_identity = "cgenff_charmm36"

    def __init__(
        self,
        *,
        str_path: Path,
        mol2_path: Path,
        resname: str,
        ff_dir: Path,
        cgenff_charmm2gmx_script: Optional[str] = None,
        err_path: Optional[Path] = None,
        python_bin: Optional[str] = None,
        timeout: Optional[float] = None,
    ):
        if not _VALID_RESNAME_RE.match(resname):
            raise ParameterizationError(
                f"'{resname}' is not a GROMACS-safe residue identifier "
                "(must be 1-4 alphanumeric characters). DD-064C's "
                "residue-name normalization invariant requires a clean "
                "name be supplied up front, since CGenFF's own "
                "auto-derived .mol2 MOLECULE name can silently truncate "
                "inconsistently between the generated .itp and .pdb "
                "files (confirmed real case: 'pubchem:3152' -> 'pubchem:3152' "
                "in the .itp but 'pubc' in the .pdb).",
            )
        self.str_path = Path(str_path)
        self.mol2_path = Path(mol2_path)
        self.resname = resname
        self.ff_dir = Path(ff_dir)
        self._cgenff_charmm2gmx_script_override = cgenff_charmm2gmx_script
        self.err_path = Path(err_path) if err_path is not None else None
        self.python_bin = python_bin or sys.executable
        self.timeout = timeout

    @staticmethod
    def _resolve_cgenff_charmm2gmx_script(override: Optional[str]) -> str:
        """
        DD-169: resolves the CGenFF -> GROMACS converter from either the
        script itself or the directory containing it.

        The converter is a separate download from Lemkul Lab
        (github.com/Lemkul-Lab/cgenff_charmm2gmx), not part of the CGenFF
        parameters and not inside the CHARMM36 force-field port. Users
        therefore *clone* it, which puts nothing on `PATH` and leaves them
        holding a directory -- so requiring the exact `.py` filename was
        friction with no safety value.

        Order, deterministic at every step:

        1. no override -> `PATH`, for the canonical name.
        2. override naming a file -> that file.
        3. override naming a directory -> the canonical
           `cgenff_charmm2gmx.py` inside it; failing that, exactly one
           script in `legacy_scripts/`.

        `~` and environment variables are expanded first, since a config
        written by hand routinely contains them.

        **Legacy variants are never guessed between.** They exist because
        they target different Python/NetworkX generations, so picking one
        by filename could produce an import-time failure that looks like a
        Dock2MD bug. When the canonical script is absent and more than one
        legacy candidate exists, this refuses and lists them -- the same
        "don't guess when the guess can affect a scientific workflow"
        rule the rest of this project follows.

        Generic `resolve_binary` semantics are deliberately untouched:
        this narrows an override down to a concrete file first, then hands
        it to the same shared policy every other external tool uses.
        """

        resolved_override = override
        if override is not None:
            candidate = Path(os.path.expandvars(override)).expanduser()
            if candidate.is_dir():
                canonical = candidate / _CANONICAL_CONVERTER_NAME
                if canonical.is_file():
                    resolved_override = str(canonical)
                else:
                    legacy = sorted(
                        p for p in (candidate / _LEGACY_CONVERTER_DIR).glob("*.py") if p.is_file()
                    )
                    if len(legacy) == 1:
                        resolved_override = str(legacy[0])
                    elif not legacy:
                        raise ParameterExportError(
                            f"'{override}' is a directory but contains no CGenFF converter.",
                            expected=f"{_CANONICAL_CONVERTER_NAME}, or one script in "
                                     f"{_LEGACY_CONVERTER_DIR}/",
                            found="neither",
                            fix_suggestion="Point 'force_field.cgenff_charmm2gmx_script' at the "
                                           "converter's .py file, or at the directory holding it. "
                                           "Source: github.com/Lemkul-Lab/cgenff_charmm2gmx",
                        )
                    else:
                        names = ", ".join(p.name for p in legacy)
                        raise ParameterExportError(
                            f"'{override}' holds several CGenFF converter variants and no "
                            f"canonical '{_CANONICAL_CONVERTER_NAME}' -- Dock2MD will not guess "
                            "between them, because they target different Python/NetworkX "
                            "generations.",
                            expected="one converter, named explicitly",
                            found=f"{len(legacy)} candidates: {names}",
                            fix_suggestion="Set 'force_field.cgenff_charmm2gmx_script' to the one "
                                           "matching your environment.",
                        )
            else:
                resolved_override = str(candidate)

        try:
            return resolve_binary(
                _CANONICAL_CONVERTER_NAME, override=resolved_override, require_executable=False,
            )
        except DockingRunnerError as exc:
            raise ParameterExportError(str(exc)) from exc

    def parameterize(self, rdkit_mol: Any, workspace: Path) -> NativeLigandParameters:
        Chem = _require_rdkit()
        workspace = Path(workspace)
        workspace.mkdir(parents=True, exist_ok=True)

        if not self.str_path.exists():
            raise ParameterizationError(
                f"'{self.str_path}' does not exist. CGenFFBackend consumes a "
                ".str file already obtained from the CGenFF web app or "
                "licensed standalone program (DD-064C Q1: no unlicensed "
                "local path exists to generate one) -- Dock2MD never "
                "submits to ParamChem/the CGenFF web service itself.",
            )
        if not self.mol2_path.exists():
            raise ParameterizationError(f"'{self.mol2_path}' does not exist.")

        str_text = self.str_path.read_text(encoding="utf-8")
        mol2_text = self.mol2_path.read_text(encoding="utf-8")

        provided_mol = Chem.MolFromMol2File(str(self.mol2_path), removeHs=False)
        if provided_mol is None:
            raise ParameterizationError(
                f"RDKit could not parse '{self.mol2_path}'.",
            )
        #
        # Consistency check, not a chemistry re-derivation (DD-063A):
        # heavy-atom count is compared, not bond orders/aromaticity --
        # this only catches "wrong .str/.mol2 pair for this ligand",
        # never re-perceives the chemistry itself. Heavy-atom count
        # (not full formula) is deliberately used because a real,
        # confirmed case in this project (donepezil/CID 3152) shows the
        # SAME molecule can appear with a different formal-charge/
        # protonation state across independently-prepared files while
        # remaining the same ligand.
        #
        expected_heavy = rdkit_mol.GetNumHeavyAtoms()
        provided_heavy = provided_mol.GetNumHeavyAtoms()
        if expected_heavy != provided_heavy:
            raise ParameterizationError(
                f"'{self.mol2_path}' has {provided_heavy} heavy atoms; the "
                f"chemically-validated input has {expected_heavy} -- this "
                ".str/.mol2 pair does not appear to correspond to the "
                "requested ligand.",
            )

        resi_token = _find_resi_token(str_text)

        program_version_match = _CGENFF_PROGRAM_VERSION_RE.search(str_text)
        program_version = program_version_match.group(1) if program_version_match else "unknown"
        ff_version_match = _CGENFF_FF_VERSION_RE.search(str_text)
        ff_version = ff_version_match.group(1) if ff_version_match else "unknown"

        resi_match = _RESI_LINE_RE.search(str_text)
        if resi_match:
            param_penalty, charge_penalty = resi_match.group(3), resi_match.group(4)
            aggregate_penalties = f"param penalty={param_penalty}; charge penalty={charge_penalty}"
        else:
            aggregate_penalties = "not reported"

        penalty_lines = tuple(_PARAM_PENALTY_LINE_RE.findall(str_text))

        original_mol2_name = _read_mol2_molecule_name(mol2_text)

        diagnostics = (
            f"CGenFF program version {program_version}; aggregate: {aggregate_penalties}; "
            f"original_mol2_identifier={original_mol2_name!r} normalized_to={self.resname!r}"
        )

        guidance_match = _PENALTY_GUIDANCE_RE.search(str_text)
        if guidance_match:
            guidance_text = " ".join(
                line.lstrip("! ").strip() for line in guidance_match.group(1).splitlines()
            )
            diagnostics += f"; CGenFF's own in-file penalty guidance: {guidance_text}"

        if self.err_path is not None and self.err_path.exists():
            err_text = self.err_path.read_text(encoding="utf-8")
            warning_lines = [
                line.strip() for line in err_text.splitlines()
                if "warning" in line.lower() and "debug" not in line.lower()
            ]
            if warning_lines:
                diagnostics += f"; .err warnings: {'; '.join(warning_lines)}"

        # Sanitized, workspace-local copies -- the native artifacts this
        # backend hands back. Original .mol2 content is never mutated
        # in place; the sanitization happens only in the copy.
        workspace_str_path = workspace / "ligand.str"
        workspace_str_path.write_text(str_text, encoding="utf-8")
        workspace_mol2_path = workspace / "ligand.mol2"
        workspace_mol2_path.write_text(_write_sanitized_mol2(mol2_text, self.resname), encoding="utf-8")

        return NativeLigandParameters(
            backend_identity=self.backend_identity,
            backend_tool_version=program_version,
            force_field_family="CGenFF",
            force_field_version=ff_version,
            charge_method="CGenFF bond-charge-increment (analogy-derived)",
            atom_typing_method="CGenFF",
            source=ParameterSource.PROVIDED,
            topology_path=workspace_str_path,
            coordinate_path=workspace_mol2_path,
            parameter_quality_notes=penalty_lines,
            backend_run_diagnostics=diagnostics,
            net_charge=float(Chem.GetFormalCharge(rdkit_mol)),
        )

    def to_gromacs_topology(self, native: NativeLigandParameters) -> GromacsLigandTopology:
        """
        Real `cgenff_charmm2gmx.py` execution -- see module docstring
        for why this, unlike `ACPYPEBackend`, happens here rather than
        in `parameterize()`: CGenFF's real ecosystem keeps
        parameterization and GROMACS export as genuinely separate
        tools, and this backend mirrors that separation faithfully
        instead of forcing ACPYPEBackend's collapsed shape onto a
        different real workflow.
        """

        workspace = native.topology_path.parent
        str_path = native.topology_path
        mol2_path = native.coordinate_path
        str_text = str_path.read_text(encoding="utf-8")
        resi_token = _find_resi_token(str_text)

        script_path = self._resolve_cgenff_charmm2gmx_script(self._cgenff_charmm2gmx_script_override)
        cmd = [
            self.python_bin, script_path,
            resi_token, str(mol2_path), str(str_path), str(self.ff_dir),
        ]
        try:
            result = subprocess.run(
                cmd, cwd=workspace, capture_output=True, text=True,
                encoding="utf-8", errors="replace",
                timeout=self.timeout, check=False,
            )
        except subprocess.TimeoutExpired as exc:
            raise ParameterExportError(
                f"cgenff_charmm2gmx.py timed out after {self.timeout}s.",
            ) from exc
        except OSError as exc:
            raise ParameterExportError(
                f"Could not execute cgenff_charmm2gmx.py: {exc}",
            ) from exc
        if result.returncode != 0:
            raise ParameterExportError(
                f"cgenff_charmm2gmx.py exited {result.returncode}.\n"
                f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}",
            )

        version_mismatch = _VERSION_MISMATCH_WARNING in result.stdout

        #
        # Output filenames are derived from `resi_token` (argv[1]),
        # NOT from the sanitized resname -- confirmed real behavior of
        # cgenff_charmm2gmx.py (see module docstring). `resi_token` can
        # be filesystem-unsafe (a real confirmed case: "pubchem:",
        # colon included) so the tool's own output is located under
        # its real name first, then renamed to the clean `resname`
        # Dock2MD actually uses -- never propagating the raw,
        # potentially-unsafe identifier into Dock2MD's own file layout.
        #
        raw_prefix = resi_token.lower()
        clean_prefix = self.resname.lower()

        raw_itp = workspace / f"{raw_prefix}.itp"
        raw_prm = workspace / f"{raw_prefix}.prm"
        raw_pdb = workspace / f"{raw_prefix}_ini.pdb"
        if not raw_itp.exists() or not raw_pdb.exists():
            raise ParameterExportError(
                f"cgenff_charmm2gmx.py reported success but expected output "
                f"'{raw_itp.name}'/'{raw_pdb.name}' not found in '{workspace}'.",
            )

        itp_path = workspace / f"{clean_prefix}.itp"
        pdb_path = workspace / f"{clean_prefix}_ini.pdb"
        raw_itp.replace(itp_path)
        raw_pdb.replace(pdb_path)
        if raw_prm.exists():
            raw_prm.replace(workspace / f"{clean_prefix}.prm")

        #
        # Real, confirmed bug found by actually running this rename
        # (not merely moving files and assuming success): the
        # auto-generated `.top`'s own TEXT still references the raw,
        # potentially-unsafe filenames in its `#include` lines and
        # `[ molecules ]` compound name after the files themselves are
        # renamed -- `gmx grompp` fails outright on the stale
        # reference. Renaming the file alone is not sufficient; its
        # content must be rewritten too.
        #
        raw_top = workspace / f"{raw_prefix}.top"
        if raw_top.exists():
            top_text = raw_top.read_text(encoding="utf-8")
            top_text = top_text.replace(f"{raw_prefix}.prm", f"{clean_prefix}.prm")
            top_text = top_text.replace(f"{raw_prefix}.itp", f"{clean_prefix}.itp")
            top_text = re.sub(
                rf"^{re.escape(resi_token)}(\s+\d+\s*)$",
                rf"{self.resname}\1",
                top_text, flags=re.MULTILINE,
            )
            clean_top = workspace / f"{clean_prefix}.top"
            clean_top.write_text(top_text, encoding="utf-8")
            raw_top.unlink()

        native_atom_count = _count_str_atom_lines(str_text, resi_token)
        exported_atom_count = sum(
            1 for line in pdb_path.read_text(encoding="utf-8").splitlines()
            if line.startswith("ATOM") or line.startswith("HETATM")
        )
        if exported_atom_count != native_atom_count:
            raise ParameterExportError(
                f"Exported .pdb has {exported_atom_count} atoms; native .str "
                f"RESI block had {native_atom_count} -- DD-063B Invariant 5 "
                "(topology-coordinate correspondence) violated at export.",
            )

        exporter_diagnostics_note = (
            "; CGenFF version mismatch between .str and local FF port "
            "(cgenff_charmm2gmx.py's own check)" if version_mismatch else ""
        )

        # DD-169: record the two versions the converter actually compared,
        # and which converter file ran. The tool reports no version of its
        # own (no __version__, no banner, a placeholder pyproject), so
        # `exporter_tool_version` stays "unknown" rather than inventing
        # one -- but the CGenFF versions it read ARE reportable, and they
        # are what a reader needs to reproduce the topology.
        detected = _CONVERTER_DETECTED_VERSION_RE.findall(result.stdout)
        if detected:
            versions = "; ".join(
                f"CGenFF version {version} in {Path(source).name}" for source, version in detected
            )
            exporter_diagnostics_note += f"; {versions}"
        exporter_diagnostics_note += f"; converter: {Path(script_path).name}"

        return GromacsLigandTopology(
            itp_path=itp_path,
            coordinate_path=pdb_path,
            exporter_identity="cgenff_charmm2gmx",
            exporter_tool_identity="Lemkul-Lab/cgenff_charmm2gmx" + exporter_diagnostics_note,
            exporter_tool_version="unknown",  # not self-reported by the tool -- see module docstring
            native_parameters=native,
        )
