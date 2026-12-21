"""
md_provenance_capture.py

DD-137: pure parsers for run facts that Dock2MD already produced but
never recorded.

Everything here reads a file GROMACS or `PreparationEngine` has ALREADY
written -- no subprocess, no recomputation, no scientific judgment. That
constraint is the point of the module rather than an implementation
detail: the publication-reporting audit that motivated DD-137 found that
the largest gap in `PROVENANCE.md` was not un-configurable parameters
but *un-captured* ones. The system's realized box, its atom and water
counts, and the effective values `gmx grompp` filled in for every `.mdp`
key Dock2MD never wrote were all sitting in files inside the run
workspace, unread.

Because none of these values is a choice, none of them belongs in the
YAML. They are observations of a run that already happened, which is
why DD-137 adds no configuration surface at all.

Why a separate module
---------------------
`preparation_engine.py` and `simulation_engine.py` both run real
subprocesses; this module deliberately runs none, so its functions stay
unit-testable against literal file fixtures with no GROMACS install.
Both engines call in; nothing here calls back out.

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

# DD-210: the two scans that already describe what the receptor
# derivation keeps and removes. Acyclic: `md_receptor_extraction`
# imports only `constants`/`exceptions`/`ligand_chemistry_restoration`,
# never this module.
from .md_receptor_extraction import scan_metal_ions, scan_stripped_heteroatoms

# The `.mdp` keys worth recording, in the order a Methods section
# would present them. Deliberately NOT "every key in mdout.mdp":
# `gmx grompp` expands roughly three hundred, the overwhelming majority
# of which (free-energy, pulling, AWH, rotation, electric-field,
# QM/MM, walls, membrane-embedding blocks) are inert for every system
# Dock2MD supports, and dumping them would bury the dozen values a
# reviewer actually asks about.
#
# The selection rule is the one the DD-137 audit established: a key
# belongs here if it is Essential or Commonly-reported in the
# literature checklist, OR if it is one of the Rarely-reported/
# Expert-only keys that Dock2MD never writes and therefore silently
# inherits a GROMACS default for. That second group is the reason this
# module exists -- `fourierspacing`, `pme-order`, `lincs-order`,
# `nstcomm`, `nstenergy` and friends were in force in every run this
# project has ever produced, and were reported nowhere.
_RECORDED_MDP_KEYS: tuple[str, ...] = (
    # integrator / time
    "integrator", "dt", "nsteps", "emtol", "emstep",
    # neighbour searching
    "cutoff-scheme", "nstlist", "verlet-buffer-tolerance", "rlist", "pbc",
    # van der Waals
    "vdwtype", "vdw-modifier", "rvdw", "rvdw-switch", "DispCorr",
    # electrostatics
    "coulombtype", "rcoulomb", "fourierspacing",
    "fourier-nx", "fourier-ny", "fourier-nz", "pme-order", "ewald-rtol",
    # temperature coupling
    "tcoupl", "nsttcouple", "tc-grps", "tau-t", "ref-t",
    # pressure coupling
    "pcoupl", "pcoupltype", "nstpcouple", "tau-p", "ref-p", "compressibility",
    # constraints
    "constraints", "constraint-algorithm", "lincs-order", "lincs-iter",
    # centre-of-mass motion
    "comm-mode", "nstcomm",
    # output frequencies
    "nstxout", "nstvout", "nstfout", "nstlog", "nstenergy",
    "nstcalcenergy", "nstxout-compressed",
    # velocity generation
    "gen-vel", "gen-seed", "gen-temp",
    # DD-347: the seed of the stochastic thermostat/barostat. `mdout.mdp`
    # echoes the value Dock2MD left in force -- `-1`, GROMACS's "randomize
    # per run" -- which is exactly what a reader needs to know: `gen-seed`
    # fixes the initial velocities and this does not fix the dynamics. The
    # value a run actually drew is only in `<stage>.log` and is not captured.
    "ld-seed",
)


def _normalize_mdp_key(key: str) -> str:
    """
    `gmx grompp` accepts `-` and `_` interchangeably in `.mdp` keys and
    echoes whichever form the input used, so a parser that matched
    literally would find `tau_t` in one file and `tau-t` in the next.
    Normalizing to the hyphen form is what makes the recorded key set
    stable across GROMACS versions and hand-edited inputs alike.
    """

    return key.strip().replace("_", "-")


def parse_mdp(path: Path) -> dict[str, str]:
    """
    Parses any `.mdp`-format file into a flat `{key: value}` dict.
    Comments (`;` to end of line) and blank lines are dropped; values
    keep their literal text rather than being coerced, because several
    are genuinely multi-valued (`tc-grps`, `tau-t`, `ref-t`) and
    GROMACS's own formatting is the most faithful thing to report.
    """

    values: dict[str, str] = {}
    for raw_line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw_line.split(";", 1)[0].strip()
        if not line or "=" not in line:
            continue
        key, _, value = line.partition("=")
        key = _normalize_mdp_key(key)
        if key:
            values[key] = value.strip()
    return values


def recorded_mdp_parameters(path: Path) -> dict[str, str]:
    """
    The curated, Methods-grade subset of `parse_mdp`, in
    `_RECORDED_MDP_KEYS` order.

    Applied to `mdout.mdp` -- the file `gmx grompp` writes containing
    every setting IN FORCE, including the defaults Dock2MD's own
    generated `.mdp` never mentioned -- this is the single capture that
    closes most of the audit's "applied but unrecorded" class. A key
    absent from the file is omitted rather than rendered as unknown:
    absence there is version-specific and meaningful, and inventing a
    placeholder would misreport it.
    """

    parsed = parse_mdp(path)
    return {key: parsed[key] for key in _RECORDED_MDP_KEYS if key in parsed}


def parse_gro_system_metrics(path: Path) -> dict[str, Any]:
    """
    Reads the two facts a `.gro` file states directly about the system
    as a whole: how many atoms it contains (line 2) and its periodic
    box (last line).

    Volume is `v1x * v2y * v3z` for both the 3-value and 9-value box
    forms, which is exact rather than an approximation: GROMACS always
    writes a triangular box matrix, so the three off-diagonal-bearing
    rows never contribute to the determinant. Computing it here rather
    than shelling out to `gmx energy` keeps the module subprocess-free.
    """

    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 3:
        raise ValueError(f"{path} is too short to be a .gro file")

    try:
        total_atoms = int(lines[1].strip())
    except ValueError as exc:
        raise ValueError(f"{path} line 2 is not an atom count") from exc

    box_fields = [float(v) for v in lines[-1].split()]
    if len(box_fields) not in (3, 9):
        raise ValueError(f"{path} box line has {len(box_fields)} fields, expected 3 or 9")

    box_vectors_nm = box_fields[:3]
    metrics: dict[str, Any] = {
        "total_atoms": total_atoms,
        "box_vectors_nm": box_vectors_nm,
        "box_volume_nm3": box_vectors_nm[0] * box_vectors_nm[1] * box_vectors_nm[2],
        "box_is_triclinic": len(box_fields) == 9,
    }
    return metrics


def parse_top_molecule_counts(path: Path) -> dict[str, int]:
    """
    Reads the `[ molecules ]` section of a `.top` -- the authoritative
    statement of what the simulated system actually contains, in
    GROMACS's own words.

    Only the FINAL `[ molecules ]` section is honoured. A topology may
    legitimately contain the directive more than once through
    `#include`s, and it is the last one that GROMACS uses; matching the
    first would silently report a pre-solvation composition for every
    solvated system.
    """

    counts: dict[str, int] = {}
    in_section = False
    for raw_line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw_line.split(";", 1)[0].strip()
        if not line:
            continue
        if line.startswith("["):
            in_section = line.replace(" ", "").lower() == "[molecules]"
            if in_section:
                counts = {}
            continue
        if not in_section:
            continue
        parts = line.split()
        if len(parts) != 2:
            continue
        try:
            count = int(parts[1])
        except ValueError:
            continue
        counts[parts[0]] = counts.get(parts[0], 0) + count
    return counts


# Residue names GROMACS's bundled force fields use for water. Used only
# to split the molecule table into "water" and "everything else" for
# reporting -- never to alter the run.
_WATER_RESIDUE_NAMES = frozenset({"SOL", "WAT", "HOH", "TIP3", "TIP3P", "T3P"})

# Read in chunks rather than whole-file: a receptor PDB is small, but a
# solvated coordinate file is not, and this runs on every MD run.
_HASH_CHUNK_BYTES = 1024 * 1024


def file_sha256(path: Path) -> Optional[str]:
    """
    Content hash of an input structure.

    A path alone does not identify a starting structure -- paths get
    reused, edited in place, and rewritten by preparation tools. The
    reproducibility checklists ask for the starting coordinates to be
    identifiable; a digest is what makes "the same input" a checkable
    claim rather than a filename coincidence. Returns `None` if the
    file cannot be read, for the same reason the rest of this module
    degrades rather than raising.
    """

    import hashlib

    digest = hashlib.sha256()
    try:
        with path.open("rb") as handle:
            while chunk := handle.read(_HASH_CHUNK_BYTES):
                digest.update(chunk)
    except OSError:
        return None
    return digest.hexdigest()


def build_system_composition(
    coordinate_path: Path,
    topology_path: Path,
) -> Optional[dict[str, Any]]:
    """
    Assembles the system-composition record that the reproducibility
    literature asks for as a TABLE (box dimensions, total atoms, water
    count, and the counts of everything else), from the solvated
    system's own `.gro` and `.top`.

    Returns `None` rather than raising if either file is unreadable or
    malformed. This is provenance enrichment: a run that completed
    successfully must never be reported as failed because a
    supplementary detail could not be captured.
    """

    try:
        metrics = parse_gro_system_metrics(coordinate_path)
        molecules = parse_top_molecule_counts(topology_path)
    except (OSError, ValueError):
        return None

    water_molecules = sum(
        count for name, count in molecules.items()
        if name.upper() in _WATER_RESIDUE_NAMES
    )
    solute_molecules = {
        name: count for name, count in molecules.items()
        if name.upper() not in _WATER_RESIDUE_NAMES
    }

    return {
        "total_atoms": metrics["total_atoms"],
        "box_vectors_nm": metrics["box_vectors_nm"],
        "box_volume_nm3": metrics["box_volume_nm3"],
        "box_is_triclinic": metrics["box_is_triclinic"],
        "water_molecules": water_molecules,
        "solute_molecules": solute_molecules,
    }


# ---------------------------------------------------------------------------
# DD-150: protonation state
# ---------------------------------------------------------------------------
#
# Checklist item 4b (Commun Biol 6, 2023) asks for the "protonation
# state" among the setup parameters a paper must state. Dock2MD never
# reported it -- not because it was unknown, but because it is implicit:
# `pdb2gmx` encodes its decision in the RESIDUE NAME it writes, and that
# name has been sitting in every processed coordinate file this project
# ever produced.
#
# Reading it back is therefore capture, not inference. What is recorded
# is what the force field was actually handed, which is stronger than
# recording what was requested -- `pdb2gmx -ignh`, an interactive
# selection and a `-his` flag all converge on the same residue names,
# and the names are what determined the physics.
#
# The variant names are force-field-convention-specific, so both live
# here. This set is deliberately LOCAL to provenance reporting and is
# not dock2md's residue vocabulary: it exists to explain a name that was
# already chosen, never to decide one.
_PROTONATION_VARIANTS: dict[str, tuple[str, str]] = {
    # AMBER / GAFF convention
    "HID": ("histidine", "neutral, proton on ND1"),
    "HIE": ("histidine", "neutral, proton on NE2"),
    "HIP": ("histidine", "protonated, positively charged"),
    "ASH": ("aspartate", "protonated, neutral"),
    "GLH": ("glutamate", "protonated, neutral"),
    "LYN": ("lysine", "deprotonated, neutral"),
    "CYM": ("cysteine", "deprotonated, negatively charged"),
    "CYX": ("cysteine", "disulfide-bonded"),
    # CHARMM convention
    "HSD": ("histidine", "neutral, proton on ND1"),
    "HSE": ("histidine", "neutral, proton on NE2"),
    "HSP": ("histidine", "protonated, positively charged"),
}


# `pdb2gmx` annotates each residue in the chain `.itp` it writes with
# the rtp building block it actually selected and that block's charge:
#
#     ; residue   4 HIS rtp NHIE q +1.0
#
# This is the authoritative record, and finding it corrected a real
# defect in DD-150's first implementation. That version read residue
# names from the `.gro`, which works for CHARMM (HSD/HSE/HSP appear
# literally) but NOT for the AMBER ports: GROMACS writes every
# histidine as `HIS` in the coordinate file regardless of which variant
# it built. On VAL-005 -- carbonic anhydrase, whose His94/96/119 zinc
# triad is the whole point of the system -- that produced "all
# residues default", a confident and false claim. The `rtp` annotation
# says `NHIE`, and the atom list confirms it (HE2 present, HD1 absent).
#
# The lesson generalizes past this parser: a provenance reader that
# cannot distinguish "the default was used" from "this file does not
# record it" will eventually report the second as the first.
_RTP_ANNOTATION = re.compile(
    r"^\s*;\s*residue\s+(\d+)\s+(\S+)\s+rtp\s+(\S+)\s+q\s*([-+]?[\d.]+)"
)


def _local_itp_includes(topology_path: Path) -> list[Path]:
    """
    The chain topologies a `.top` pulls in from its own directory.

    Force-field includes (`amber14sb.ff/...`) are skipped deliberately:
    they are the force field's shipped files, identical for every run,
    and contain no per-residue decision about THIS system.
    """

    try:
        text = topology_path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return []

    paths: list[Path] = []
    for match in re.finditer(r'^\s*#include\s+"([^"]+)"', text, re.MULTILINE):
        target = match.group(1)
        if ".ff/" in target:
            continue
        candidate = topology_path.parent / target
        if candidate.exists():
            paths.append(candidate)
    return paths


def parse_protonation_states(topology_path: Path) -> dict[str, Any]:
    """
    Reads the protonation and terminus decisions `pdb2gmx` recorded in
    the chain topologies a `.top` includes.

    A residue is reported when the building block it was assigned
    differs from its residue name -- that is precisely the set of
    non-default choices a Methods section has to state (HIE/HID/HIP,
    ASH, GLH, LYN, CYX, and the N-/C-terminal variants).

    Returns `{}` when no chain topology carries the annotation, which is
    reported as UNKNOWN rather than as "all default". The two are
    genuinely different and conflating them is how a provenance file
    starts making claims it cannot support.
    """

    annotated: list[dict[str, Any]] = []
    found_any_annotation = False

    # The topology itself first: `pdb2gmx` splits chains into separate
    # `.itp` files only for a multi-chain system. A single-chain
    # receptor gets its `[ atoms ]` written inline, and scanning only
    # the includes would report UNKNOWN for exactly the simplest and
    # most common case (found on VAL-004).
    for itp_path in [topology_path, *_local_itp_includes(topology_path)]:
        try:
            lines = itp_path.read_text(encoding="utf-8", errors="replace").splitlines()
        except OSError:
            continue
        for line in lines:
            match = _RTP_ANNOTATION.match(line)
            if not match:
                continue
            found_any_annotation = True
            number, residue, rtp, charge = match.groups()
            # Two conventions reach the same fact by different routes.
            # AMBER: the residue stays `HIS` and the BUILDING BLOCK
            # differs (`rtp HIE`). CHARMM: the RESIDUE NAME itself is
            # the variant (`HSD`), so block and name agree and a
            # difference test alone finds nothing -- which is why
            # VAL-007 reported zero variants until this branch existed.
            name_encodes_variant = residue.upper() in _PROTONATION_VARIANTS
            if rtp.upper() == residue.upper() and not name_encodes_variant:
                continue
            entry: dict[str, Any] = {
                "residue_number": int(number),
                "residue_name": residue,
                "building_block": rtp,
                "charge": float(charge),
                "chain_topology": itp_path.name,
            }
            described = _PROTONATION_VARIANTS.get(rtp.upper().lstrip("NC"))
            if described:
                entry["meaning"] = f"{described[0]}, {described[1]}"
            annotated.append(entry)

    if not found_any_annotation:
        return {}

    return {
        "non_default_residues": annotated,
        "source": (
            "`; residue N RES rtp BLOCK q CHARGE` annotations written by "
            "`gmx pdb2gmx` into the chain topologies -- its own record of the "
            "building block it selected for each residue"
        ),
        "note": (
            "Only residues whose assigned building block differs from their "
            "residue name are listed; everything else took the force field's "
            "default. Residue NAMES in the .gro are NOT a reliable source for "
            "this -- the GROMACS AMBER ports write every histidine as `HIS` "
            "whichever variant was built."
        ),
    }


# ---------------------------------------------------------------------------
# DD-150: periodic-boundary state of the output trajectory
# ---------------------------------------------------------------------------
#
# This one is not parsed from anything -- it is a statement of what
# Dock2MD did, which is why it is a constant rather than a reader.
#
# It exists because of a real failure mode found while surveying mature
# packages: `gmx_MMPBSA` requires a trajectory with PBC removed and
# warns that an untreated one "could generate inconsistent results". It
# does not raise -- it returns wrong numbers quietly. Every downstream
# consumer makes an assumption here (wrapped, unwrapped, nojump,
# centered) and none of them can check it, so the producing tool is the
# only place the fact can honestly come from.

PBC_STATE_RAW_MDRUN: dict[str, Any] = {
    "state": "raw mdrun output -- no PBC post-processing applied",
    "implications": [
        "Molecules are wrapped into the periodic box and may appear split "
        "across its faces.",
        "No rotational or translational fitting to a reference has been done.",
        "Coordinates are exactly what `mdrun` wrote; nothing has been "
        "re-imaged, centered or stripped.",
    ],
    "before_downstream_analysis": (
        "Tools that assume a whole, centered solute -- MM/PBSA among them -- "
        "need the trajectory treated first, e.g. "
        "`gmx trjconv -s production.tpr -f production.xtc -o whole.xtc "
        "-pbc mol -center -ur compact`, then optionally "
        "`gmx trjconv -f whole.xtc -o fit.xtc -fit rot+trans`."
    ),
    "why_recorded": (
        "A consumer cannot detect PBC treatment from the trajectory itself, "
        "and at least one widely-used consumer (gmx_MMPBSA) produces "
        "inconsistent results rather than an error when the assumption is "
        "wrong. The producing tool is the only honest source of this fact."
    ),
}


# ---------------------------------------------------------------------------
# DD-150: the `.log` energy table
# ---------------------------------------------------------------------------
#
# `mdrun` writes a periodic energy block to its `.log` at `nstlog`
# intervals, and an averages block at the end. Both are plain text, so
# reading them keeps this module's no-subprocess rule -- the same
# quantities live in the `.edr`, but that is a binary format needing
# `gmx energy`, which would make the whole module untestable without a
# GROMACS install.
#
# The cost of choosing `.log` over `.edr` is real and worth stating
# rather than working around: **the periodic blocks carry no Volume or
# Density column**, so density equilibration cannot be evidenced from
# here. Only `Box-X/Y/Z` in the averages block is available. DD-150
# reports that limitation instead of deriving a density from box volume
# and a mass this module would have to reconstruct.

# GROMACS lays the energy table out in fixed 15-character columns, for
# both the header row and the value row beneath it. Splitting on
# whitespace would be wrong: several terms contain spaces of their own
# ("Kinetic En.", "Per. Imp. Dih.", "Constr. rmsd"), and a whitespace
# split silently shreds them into fragments that no longer match
# anything a caller asks for.
_LOG_FIELD_WIDTH = 15

_AVERAGES_MARKER = "A V E R A G E S"


def _split_log_fields(line: str) -> list[str]:
    """Fixed-width split of one energy-table row, blanks dropped."""

    fields = [
        line[start:start + _LOG_FIELD_WIDTH].strip()
        for start in range(0, len(line.rstrip()), _LOG_FIELD_WIDTH)
    ]
    return [field for field in fields if field]


def _parse_energy_table(lines: list[str], start: int) -> tuple[dict[str, float], int]:
    """
    Reads the header/value row pairs following an `Energies (kJ/mol)`
    line, stopping at the first blank line. Returns the terms and the
    index just past the table.
    """

    terms: dict[str, float] = {}
    index = start
    while index + 1 < len(lines):
        header_line = lines[index]
        if not header_line.strip():
            break
        names = _split_log_fields(header_line)
        values = _split_log_fields(lines[index + 1])
        # A header row whose value row does not line up means the table
        # ended and something else began; stop rather than pair terms
        # with numbers that belong to a different quantity.
        if not names or len(names) != len(values):
            break
        for name, raw in zip(names, values):
            try:
                terms[name] = float(raw)
            except ValueError:
                # A non-numeric cell means this was not a value row.
                return terms, index
        index += 2
    return terms, index


def parse_log_energy_blocks(path: Path) -> list[dict[str, Any]]:
    """
    Every periodic energy block in an `mdrun` `.log`, in file order, as
    `{"step": int, "time_ps": float, <term>: float, ...}`.

    The trailing averages block is deliberately EXCLUDED -- it has no
    `Step`/`Time` header, and including it would append a whole-run mean
    to a time series as though it were a final observation, which is
    exactly the kind of silent corruption that makes a drift test read
    as converged. Use `parse_log_averages` for that block.

    Returns an empty list for a log with no energy table (an `em.log`
    that failed immediately, say) rather than raising: this is
    provenance enrichment and must not turn a completed run into a
    reported failure.
    """

    try:
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return []

    blocks: list[dict[str, Any]] = []
    index = 0
    while index < len(lines):
        line = lines[index]
        if _AVERAGES_MARKER in line:
            # DD-512: appended `-cpi` continuation logs contain an earlier leg's
            # `<==== A V E R A G E S ====>` summary followed by a later leg's
            # `Step / Time` energy blocks. Skip the averages summary rather than
            # stopping at the first one (averages tables never carry `Step Time`).
            index += 1
            while index < len(lines) and lines[index].split() != ["Step", "Time"]:
                index += 1
            continue
        if line.split() == ["Step", "Time"] and index + 1 < len(lines):
            header_values = lines[index + 1].split()
            if len(header_values) != 2:
                index += 1
                continue
            try:
                step = int(header_values[0])
                time_ps = float(header_values[1])
            except ValueError:
                index += 1
                continue
            # Find this block's energy table before the next Step line.
            cursor = index + 2
            while cursor < len(lines) and lines[cursor].strip() != "Energies (kJ/mol)":
                if lines[cursor].split() == ["Step", "Time"]:
                    break
                cursor += 1
            if cursor < len(lines) and lines[cursor].strip() == "Energies (kJ/mol)":
                terms, cursor = _parse_energy_table(lines, cursor + 1)
                if terms:
                    block = {"step": step, "time_ps": time_ps, **terms}
                    if blocks and step == blocks[-1]["step"]:
                        blocks[-1] = block
                    elif not blocks or step > blocks[-1]["step"]:
                        blocks.append(block)
                index = cursor
                continue
        index += 1
    return blocks


def parse_log_averages(path: Path) -> dict[str, Any]:
    """
    The `<==== A V E R A G E S ====>` block: GROMACS's own whole-run
    means, plus the step and frame counts they were computed over.

    Reporting GROMACS's averages rather than re-averaging the periodic
    blocks matters -- the periodic blocks are `nstlog` samples, while
    the averages are accumulated every `nstcalcenergy` step, so they are
    not the same quantity and the log's own value is the defensible one
    to publish. When a log holds multiple legs (appended `-cpi`
    continuation, DD-512), returns the FINAL averages block.
    """

    try:
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return {}

    last_record: dict[str, Any] = {}
    for index, line in enumerate(lines):
        if _AVERAGES_MARKER not in line:
            continue
        record: dict[str, Any] = {}
        cursor = index
        while cursor < len(lines):
            stripped = lines[cursor].strip()
            if stripped.startswith("Statistics over"):
                parts = stripped.split()
                # "Statistics over 50001 steps using 501 frames"
                try:
                    record["steps"] = int(parts[2])
                    record["frames"] = int(parts[5])
                except (IndexError, ValueError):
                    pass
            elif stripped == "Energies (kJ/mol)":
                terms, _ = _parse_energy_table(lines, cursor + 1)
                record.update(terms)
                break
            cursor += 1
        if record:
            last_record = record
    return last_record


# ---------------------------------------------------------------------------
# DD-210: input-structure triage
# ---------------------------------------------------------------------------
#
# Every other record in this module observes the system Dock2MD BUILT.
# `build_system_composition` reads the solvated `.gro`/`.top`;
# `input_provenance` names the file the run started from and digests it.
# Neither says what happened in between -- which heteroatoms the
# receptor derivation removed, which ions it kept, and whether DD-201's
# coordination gate fired and was overridden.
#
# Those three facts were computed on every complex-mode run and all
# three were discarded. That is one gap, not three: the MD path makes
# structure-altering triage decisions on its input and records none of
# them. `MD_PATH_SUPPORT_GAPS.md` lists them separately (G2, G3, G4)
# because they were found separately; they share a cause and are closed
# here in one record rather than three patches, which is what that
# document's own section 1 asks for.
#
# Consistent with the module contract above, this is capture only: it
# reads what the scans already return and makes no scientific judgment
# and no decision. Whether any of these findings should REFUSE rather
# than be recorded is left open by DD-210, deliberately.


def build_structure_triage(
    complex_path: Path,
    *,
    ligand_resname: Optional[str] = None,
    acknowledged_sites: Optional[list] = None,
    metal_site_policy: Optional[str] = None,
) -> Optional[dict[str, Any]]:
    """
    DD-210: what the MD path did to its input structure, as one record.

    `acknowledged_sites` is `metal_coordination.gate_structure`'s own
    return value -- the ligand-coordinating metal sites a run proceeded
    past. Under `policy="refuse"` the run never reaches here, so a
    non-empty list means the scientist overrode the gate; that is
    exactly the fact a reader needs and the one thing the warning on
    stderr did not preserve.

    Returns `None` rather than raising if the structure is unreadable.
    Like every other capture in this module, a completed run is never
    reported as failed because a supplementary detail could not be
    read.
    """

    try:
        lines = Path(complex_path).read_text(
            encoding="utf-8", errors="ignore",
        ).splitlines(keepends=True)
    except OSError:
        return None

    preserved, unsupported = scan_metal_ions(lines)
    stripped = scan_stripped_heteroatoms(lines, ligand_resname, unsupported=unsupported)

    sites = [
        {
            "residue": site.residue,
            "chain": site.chain,
            "resnum": site.resnum,
            "element": site.element,
            "ligand_donor_count": len(site.ligand_donors),
            "link_declared": site.link_declared,
            "description": site.describe(),
        }
        for site in (acknowledged_sites or [])
    ]

    return {
        "metals_preserved": [
            {
                "residue": m["residue"], "chain": m["chain"], "resnum": m["resnum"],
                "isolated": m["isolated"], "nearby_residues": list(m["nearby_residues"]),
            }
            for m in preserved
        ],
        "metals_dropped_unsupported": [
            {
                "residue": m["residue"], "chain": m["chain"],
                "resnum": m["resnum"], "element": m["element"],
            }
            for m in unsupported
        ],
        "heteroatoms_stripped": stripped,
        "heteroatoms_stripped_counts": {
            "water": sum(1 for s in stripped if s["classification"] == "water"),
            "cofactor": sum(1 for s in stripped if s["classification"] == "cofactor"),
            "other": sum(1 for s in stripped if s["classification"] == "other"),
        },
        # DD-201's gate result, previously discarded by both
        # orchestrators. An empty list is the overwhelmingly common
        # case and is NOT the same as the field being absent: absent
        # means no derivation ran, empty means one ran and found no
        # ligand-coordinating metal.
        "metal_site_policy": metal_site_policy,
        "coordination_sites_acknowledged": sites,
    }
