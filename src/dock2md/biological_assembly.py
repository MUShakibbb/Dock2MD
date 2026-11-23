"""
biological_assembly.py

DD-203: build a deposited structure's biological assembly by applying its
own `REMARK 350` BIOMT operators, giving every generated copy a unique
chain ID, and keeping only the chains the caller explicitly names.

Why this exists
---------------
An asymmetric unit is not always the biological unit. When the biological
unit is load-bearing -- an active site at a protomer interface, an
obligate oligomer -- building from the asymmetric unit produces a
*different system*, and every downstream number is then computed
faithfully on the wrong model.

Before this module there was no shipped path to such a system, and the
failure was silent in one direction and loud in the other:

* the asymmetric unit was accepted without comment and built a monomer;
* the RCSB-prebuilt assembly file was refused by
  `receptor_ligand_extraction`'s multi-MODEL guard.

That refusal is correct and is deliberately left untouched. RCSB encodes
a PDB-format assembly as several `MODEL` records in which every copy
reuses the *same* chain ID, with duplicate atom serials and residue
numbers -- so `CHAIN:RESNAME:RESNUM`, the canonical selector grammar
(DD-109, DD-122, DD-145), would match one identifier to several distinct
residues. This module exists so that the correct system can be built
*without* relaxing that guard: it emits a single-MODEL file whose chain
IDs are unique by construction, which the existing receptor path then
consumes unchanged.

Two properties are deliberate, and both are refusals to be clever:

**Expansion is explicit.** Nothing here runs automatically. A caller asks
for an assembly by name and states which chains to keep. A structure that
is silently expanded is as wrong as one that is silently not.

**Chain selection is never inferred.** There is no proximity rule, no
"chains within N angstrom of the ligand", no interface detection. Which
protomers constitute the model is a scientific claim that belongs in the
record, made by a person, not a distance cutoff. `keep_chains` is
compared against the chains actually generated, and an unrecognised name
is an error naming what was available -- never a silent no-op.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .constants import (
    PDB_ATOM_INDEX,
    PDB_ATOM_RECORD,
    PDB_CHAIN_ID,
    PDB_CONECT_RECORD,
    PDB_END_RECORD,
    PDB_HETATM_RECORD,
    PDB_MODEL_RECORD,
    PDB_TER_RECORD,
    PDB_X,
    PDB_Y,
    PDB_Z,
)
from .exceptions import ChainIDExhaustionError, PDBParseError

#
# Deterministic chain-ID alphabet. Order is fixed and must not be
# reordered: it is what makes a given input produce the same chain
# labelling on every machine and every run, which is the only reason a
# selector like "B:THR:57" written in a pre-registration stays valid.
#
# PDB format gives chain ID exactly one column, so this alphabet is the
# hard ceiling -- 62 chains. The package reads no mmCIF, so there is no
# wider format to fall back to; a larger assembly is refused loudly
# rather than silently truncated.
#
_CHAIN_ALPHABET = (
    "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    "abcdefghijklmnopqrstuvwxyz"
    "0123456789"
)

# PDB atom serial is a five-column field.
_MAX_ATOM_SERIAL = 99999

# Written into every expanded file, and refused as input. Re-expanding an
# already-expanded structure would apply the operators twice; the marker
# is what makes that mistake impossible rather than merely unlikely.
_PROVENANCE_MARKER = "DOCK2MD BIOLOGICAL ASSEMBLY"

_BIOMOLECULE_RE = re.compile(r"^REMARK 350 BIOMOLECULE:\s*(\S+)")
_APPLY_RE = re.compile(r"^REMARK 350 APPLY THE FOLLOWING TO CHAINS:\s*(.*)$")
_AND_CHAINS_RE = re.compile(r"^REMARK 350\s+AND CHAINS:\s*(.*)$")
_BIOMT_RE = re.compile(r"^REMARK 350\s+BIOMT([123])\s+(\d+)\s+(.*)$")


@dataclass(frozen=True, slots=True)
class BiomtOperator:
    """One `REMARK 350` BIOMT transformation, as deposited."""

    serial: int
    rotation: tuple[tuple[float, float, float], ...]
    translation: tuple[float, float, float]

    @property
    def is_identity(self) -> bool:
        ident = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
        return (
            all(
                abs(self.rotation[i][j] - ident[i][j]) < 1e-6
                for i in range(3)
                for j in range(3)
            )
            and all(abs(t) < 1e-6 for t in self.translation)
        )

    def apply(self, xyz: tuple[float, float, float]) -> tuple[float, float, float]:
        x, y, z = xyz
        return tuple(  # type: ignore[return-value]
            self.rotation[i][0] * x
            + self.rotation[i][1] * y
            + self.rotation[i][2] * z
            + self.translation[i]
            for i in range(3)
        )


@dataclass(frozen=True, slots=True)
class AssemblyDefinition:
    """One `BIOMOLECULE` block: which chains, and which operators."""

    assembly_id: str
    source_chains: tuple[str, ...]
    operators: tuple[BiomtOperator, ...]


@dataclass(frozen=True, slots=True)
class AssemblyPlan:
    """
    What expansion *would* do, computed before anything is written.

    `chain_map` is the whole point of this type: it records, for every
    generated copy, which deposited chain it came from and under which
    operator. A reviewer can therefore answer "what is chain B?" from the
    plan alone, and the answer is reproducible.
    """

    assembly_id: str
    source_path: Path
    operators: tuple[BiomtOperator, ...]
    # (operator serial, source chain) -> generated chain
    chain_map: tuple[tuple[int, str, str], ...]

    @property
    def generated_chains(self) -> tuple[str, ...]:
        return tuple(generated for _, _, generated in self.chain_map)

    def describe(self) -> str:
        return ", ".join(
            f"{generated} = chain {source} under BIOMT {serial}"
            for serial, source, generated in self.chain_map
        )


@dataclass(frozen=True, slots=True)
class ExpandedAssembly:
    """The written result, and enough provenance to defend it."""

    path: Path
    plan: AssemblyPlan
    kept_chains: tuple[str, ...]
    atom_count: int


def _split_chain_tokens(raw: str) -> list[str]:
    return [token.strip() for token in raw.replace(",", " ").split() if token.strip()]


def parse_assembly_definitions(source: Path) -> tuple[AssemblyDefinition, ...]:
    """
    Read every `BIOMOLECULE` block's chains and BIOMT operators.

    Deliberately tolerant of the two real-world spellings of a long chain
    list (a wrapped `APPLY THE FOLLOWING TO CHAINS:` continued by an
    `AND CHAINS:` line) and strict about everything else: a BIOMT triple
    that is missing a row, or carries the wrong number of values, is a
    parse error rather than a silently dropped operator.
    """

    source = Path(source)
    text = source.read_text(encoding="utf-8", errors="ignore")

    current_id: Optional[str] = None
    chains: dict[str, list[str]] = {}
    rows: dict[str, dict[int, dict[int, list[float]]]] = {}

    for line in text.splitlines():
        match = _BIOMOLECULE_RE.match(line)
        if match:
            current_id = match.group(1).strip()
            chains.setdefault(current_id, [])
            rows.setdefault(current_id, {})
            continue

        if current_id is None:
            continue

        match = _APPLY_RE.match(line) or _AND_CHAINS_RE.match(line)
        if match:
            for token in _split_chain_tokens(match.group(1)):
                if token not in chains[current_id]:
                    chains[current_id].append(token)
            continue

        match = _BIOMT_RE.match(line)
        if match:
            row_index = int(match.group(1))
            serial = int(match.group(2))
            try:
                values = [float(v) for v in match.group(3).split()]
            except ValueError as exc:
                raise PDBParseError(
                    f"'{source}' has a malformed REMARK 350 BIOMT{row_index} "
                    f"row for operator {serial}: {line.strip()!r}.",
                ) from exc
            if len(values) != 4:
                raise PDBParseError(
                    f"'{source}' has a REMARK 350 BIOMT{row_index} row for "
                    f"operator {serial} with {len(values)} values, expected 4 "
                    f"(three rotation terms and one translation).",
                )
            rows[current_id].setdefault(serial, {})[row_index] = values

    definitions: list[AssemblyDefinition] = []
    for assembly_id, by_serial in rows.items():
        operators: list[BiomtOperator] = []
        for serial in sorted(by_serial):
            triple = by_serial[serial]
            missing = [i for i in (1, 2, 3) if i not in triple]
            if missing:
                raise PDBParseError(
                    f"'{source}' BIOMOLECULE {assembly_id} operator {serial} is "
                    f"missing BIOMT row(s) {missing} -- an incomplete "
                    f"transformation cannot be applied.",
                )
            operators.append(
                BiomtOperator(
                    serial=serial,
                    rotation=tuple(tuple(triple[i][:3]) for i in (1, 2, 3)),  # type: ignore[arg-type]
                    translation=tuple(triple[i][3] for i in (1, 2, 3)),  # type: ignore[arg-type]
                ),
            )
        definitions.append(
            AssemblyDefinition(
                assembly_id=assembly_id,
                source_chains=tuple(chains.get(assembly_id, ())),
                operators=tuple(operators),
            ),
        )
    return tuple(definitions)


def _present_chains(text: str) -> list[str]:
    seen: list[str] = []
    for line in text.splitlines():
        if line.startswith((PDB_ATOM_RECORD, PDB_HETATM_RECORD)):
            chain = line[PDB_CHAIN_ID].strip() or " "
            if chain not in seen:
                seen.append(chain)
    return seen


def plan_expansion(
    source: Path, *, assembly_id: Optional[str] = None,
) -> AssemblyPlan:
    """
    Decide the chain labelling without writing anything.

    The identity operator keeps the deposited chain IDs, so a selector
    written against the original entry still resolves after expansion.
    Every other operator draws the next unused ID from a fixed alphabet,
    walking operators in ascending BIOMT serial and chains in deposited
    order -- deterministic, and therefore quotable in a pre-registration.
    """

    source = Path(source)
    if not source.is_file():
        raise PDBParseError(f"Structure not found: '{source}'.")

    text = source.read_text(encoding="utf-8", errors="ignore")

    if _PROVENANCE_MARKER in text:
        raise PDBParseError(
            f"'{source}' was already produced by biological-assembly "
            "expansion. Expanding it again would apply the BIOMT operators "
            "a second time. Start from the deposited structure instead.",
        )

    model_count = sum(
        1 for line in text.splitlines() if line.startswith(PDB_MODEL_RECORD)
    )
    if model_count > 1:
        raise PDBParseError(
            f"'{source}' carries {model_count} MODEL records. Biological-"
            "assembly expansion needs the deposited asymmetric unit -- one "
            "structure -- not an already-expanded or multi-model file. A "
            "downloaded '-assembly'/'.pdb1' file is the common cause: use "
            "the plain deposited entry instead.",
        )

    definitions = parse_assembly_definitions(source)
    if not definitions:
        raise PDBParseError(
            f"'{source}' carries no REMARK 350 BIOMT records, so it declares "
            "no biological assembly to build. If the deposited asymmetric "
            "unit is already the biological unit, use it directly rather "
            "than expanding it.",
        )

    if assembly_id is None:
        if len(definitions) > 1:
            available = ", ".join(d.assembly_id for d in definitions)
            raise PDBParseError(
                f"'{source}' declares {len(definitions)} biological assemblies "
                f"({available}). Name the one to build -- which assembly is "
                "the biological unit is a scientific choice and is never "
                "guessed.",
            )
        definition = definitions[0]
    else:
        matches = [d for d in definitions if d.assembly_id == str(assembly_id)]
        if not matches:
            available = ", ".join(d.assembly_id for d in definitions) or "none"
            raise PDBParseError(
                f"'{source}' declares no biological assembly "
                f"{str(assembly_id)!r}. Available: {available}.",
            )
        definition = matches[0]

    if not definition.operators:
        raise PDBParseError(
            f"'{source}' BIOMOLECULE {definition.assembly_id} declares no "
            "BIOMT operators.",
        )

    present = _present_chains(text)
    source_chains = [c for c in definition.source_chains if c in present]
    if not source_chains:
        declared = ", ".join(definition.source_chains) or "none"
        raise PDBParseError(
            f"'{source}' BIOMOLECULE {definition.assembly_id} applies to "
            f"chain(s) {declared}, none of which carry coordinates in this "
            f"file (present: {', '.join(present) or 'none'}).",
        )

    used: set[str] = set()
    chain_map: list[tuple[int, str, str]] = []
    for operator in definition.operators:
        for chain in source_chains:
            if operator.is_identity and chain not in used:
                generated = chain
            else:
                generated = next(
                    (c for c in _CHAIN_ALPHABET if c not in used and c not in present),
                    "",
                ) or next((c for c in _CHAIN_ALPHABET if c not in used), "")
                if not generated:
                    raise ChainIDExhaustionError(
                        f"'{source}' BIOMOLECULE {definition.assembly_id} needs "
                        f"{len(definition.operators) * len(source_chains)} chains, "
                        f"more than the {len(_CHAIN_ALPHABET)} single-character "
                        "chain IDs the PDB format provides.",
                    )
            used.add(generated)
            chain_map.append((operator.serial, chain, generated))

    return AssemblyPlan(
        assembly_id=definition.assembly_id,
        source_path=source,
        operators=definition.operators,
        chain_map=tuple(chain_map),
    )


def _format_coordinate(value: float, line: str, field: str) -> str:
    rendered = f"{value:8.3f}"
    if len(rendered) > 8:
        from .exceptions import CoordinateFieldOverflowError

        raise CoordinateFieldOverflowError(
            f"Transformed {field} coordinate {value} does not fit the PDB "
            f"8-column field (line: {line.strip()!r}).",
        )
    return rendered


def expand_biological_assembly(
    source: Path,
    destination: Path,
    *,
    keep_chains: Optional[list[str]] = None,
    assembly_id: Optional[str] = None,
) -> ExpandedAssembly:
    """
    Write the biological assembly, keeping only `keep_chains`.

    `keep_chains=None` keeps every generated chain. Naming a chain that
    was not generated is an error listing what was -- a silently ignored
    chain name would produce a smaller system than the caller asked for,
    which is the failure this whole module exists to prevent.
    """

    plan = plan_expansion(source, assembly_id=assembly_id)
    source = Path(source)
    destination = Path(destination)
    text = source.read_text(encoding="utf-8", errors="ignore")
    lines = text.splitlines()

    generated = plan.generated_chains
    if keep_chains is None:
        kept = tuple(generated)
    else:
        requested = [str(c).strip() for c in keep_chains if str(c).strip()]
        if not requested:
            raise PDBParseError(
                "`keep_chains` was given but empty. Omit it to keep every "
                "generated chain, or name the chains to keep.",
            )
        unknown = [c for c in requested if c not in generated]
        if unknown:
            raise PDBParseError(
                f"Chain(s) {', '.join(unknown)} are not produced by assembly "
                f"{plan.assembly_id} of '{source}'. Generated: "
                f"{', '.join(generated)} ({plan.describe()}).",
            )
        seen: list[str] = []
        for chain in requested:
            if chain not in seen:
                seen.append(chain)
        kept = tuple(seen)

    header: list[str] = [
        line for line in lines
        if line.startswith(("HEADER", "TITLE ", "CRYST1"))
    ]

    out: list[str] = list(header)
    out.append(f"REMARK 350 {_PROVENANCE_MARKER}")
    out.append(f"REMARK 350   SOURCE STRUCTURE: {source.name}")
    out.append(f"REMARK 350   ASSEMBLY: {plan.assembly_id}")
    for serial, src_chain, gen_chain in plan.chain_map:
        state = "KEPT" if gen_chain in kept else "DROPPED"
        out.append(
            f"REMARK 350   CHAIN {gen_chain} = SOURCE CHAIN {src_chain} "
            f"UNDER BIOMT {serial} [{state}]",
        )
    out.append(
        "REMARK 350   CHAINS WERE SELECTED EXPLICITLY, NOT BY PROXIMITY.",
    )

    by_operator: dict[int, dict[str, str]] = {}
    for serial, src_chain, gen_chain in plan.chain_map:
        by_operator.setdefault(serial, {})[src_chain] = gen_chain
    operators = {op.serial: op for op in plan.operators}

    serial_counter = 0
    atom_count = 0
    for op_serial in sorted(by_operator):
        operator = operators[op_serial]
        mapping = by_operator[op_serial]
        serial_map: dict[str, str] = {}
        copy_lines: list[str] = []

        for line in lines:
            if line.startswith((PDB_ATOM_RECORD, PDB_HETATM_RECORD)):
                src_chain = line[PDB_CHAIN_ID].strip() or " "
                gen_chain = mapping.get(src_chain)
                if gen_chain is None or gen_chain not in kept:
                    continue
                try:
                    xyz = (
                        float(line[PDB_X]), float(line[PDB_Y]), float(line[PDB_Z]),
                    )
                except ValueError as exc:
                    raise PDBParseError(
                        f"'{source}' has an unparseable coordinate: "
                        f"{line.strip()!r}.",
                    ) from exc
                new_xyz = operator.apply(xyz)

                serial_counter += 1
                if serial_counter > _MAX_ATOM_SERIAL:
                    raise PDBParseError(
                        f"Expanding '{source}' assembly {plan.assembly_id} "
                        f"exceeds the PDB {_MAX_ATOM_SERIAL}-atom serial limit. "
                        "Keep fewer chains, or use a format that is not "
                        "fixed-column PDB.",
                    )
                old_serial = line[PDB_ATOM_INDEX].strip()
                serial_map[old_serial] = str(serial_counter)

                padded = line.ljust(80)
                rebuilt = (
                    padded[:6]
                    + f"{serial_counter:>5}"
                    + padded[11:21]
                    + gen_chain
                    + padded[22:30]
                    + _format_coordinate(new_xyz[0], line, "x")
                    + _format_coordinate(new_xyz[1], line, "y")
                    + _format_coordinate(new_xyz[2], line, "z")
                    + padded[54:]
                )
                copy_lines.append(rebuilt.rstrip())
                atom_count += 1

            elif line.startswith(PDB_TER_RECORD):
                src_chain = line[PDB_CHAIN_ID].strip() if len(line) > 21 else ""
                gen_chain = mapping.get(src_chain or " ")
                if gen_chain is None or gen_chain not in kept:
                    continue
                serial_counter += 1
                padded = line.ljust(80)
                copy_lines.append(
                    (
                        padded[:6] + f"{serial_counter:>5}" + padded[11:21]
                        + gen_chain + padded[22:]
                    ).rstrip(),
                )

        for line in lines:
            if not line.startswith(PDB_CONECT_RECORD):
                continue
            fields = [line[i:i + 5].strip() for i in range(6, min(len(line), 31), 5)]
            mapped = [serial_map.get(f) for f in fields if f]
            if not mapped or mapped[0] is None or any(m is None for m in mapped):
                continue
            rebuilt = PDB_CONECT_RECORD.ljust(6) + "".join(
                f"{m:>5}" for m in mapped
            )
            copy_lines.append(rebuilt)

        out.extend(copy_lines)

    out.append(PDB_END_RECORD)

    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text("\n".join(out) + "\n", encoding="utf-8")

    return ExpandedAssembly(
        path=destination, plan=plan, kept_chains=kept, atom_count=atom_count,
    )


@dataclass(frozen=True, slots=True)
class ExpansionProvenance:
    """What an expanded file says about itself."""

    source_name: str
    assembly_id: str
    kept_chains: tuple[str, ...]


_SOURCE_RE = re.compile(r"^REMARK 350   SOURCE STRUCTURE:\s*(.*)$")
_ASSEMBLY_RE = re.compile(r"^REMARK 350   ASSEMBLY:\s*(.*)$")
_CHAIN_RE = re.compile(
    r"^REMARK 350   CHAIN (\S+) = SOURCE CHAIN (\S+) UNDER BIOMT (\d+) \[(\w+)\]$",
)


def read_expansion_provenance(path: Path) -> Optional[ExpansionProvenance]:
    """Return what expansion produced this file, or None if it was not."""

    path = Path(path)
    if not path.is_file():
        raise PDBParseError(f"Structure not found: '{path}'.")

    text = path.read_text(encoding="utf-8", errors="ignore")
    if _PROVENANCE_MARKER not in text:
        return None

    source_name = ""
    assembly_id = ""
    kept: list[str] = []
    for line in text.splitlines():
        if not line.startswith("REMARK 350"):
            continue
        match = _SOURCE_RE.match(line)
        if match:
            source_name = match.group(1).strip()
            continue
        match = _ASSEMBLY_RE.match(line)
        if match:
            assembly_id = match.group(1).strip()
            continue
        match = _CHAIN_RE.match(line)
        if match and match.group(4) == "KEPT":
            kept.append(match.group(1))

    return ExpansionProvenance(
        source_name=source_name,
        assembly_id=assembly_id,
        kept_chains=tuple(kept),
    )


def verify_expanded_receptor(
    receptor: Path, *, assembly_id: Optional[str], keep_chains: list[str],
) -> ExpansionProvenance:
    """
    Refuse a receptor that is not the biological assembly the config
    declares.

    This is the half of DD-203 that closes the *silent* failure. Building
    the assembly is only useful if the declaration and the file cannot
    drift apart afterwards -- a config that says "chains A and B of
    assembly 1" while the receptor on disk is a monomer would otherwise
    produce a confident, fully-reported run on the wrong system, which is
    exactly the defect this decision exists to remove.

    Checks the file's own provenance, not the caller's memory of it.
    """

    receptor = Path(receptor)
    provenance = read_expansion_provenance(receptor)
    if provenance is None:
        raise PDBParseError(
            f"'receptor_assembly' declares a biological assembly, but "
            f"'{receptor}' was not produced by assembly expansion -- it "
            "carries no expansion provenance. Build it first with "
            "`dock2md expand-assembly`, and point 'receptor' at the result. "
            "Remove the 'receptor_assembly' block if the deposited "
            "asymmetric unit really is the intended model.",
        )

    if assembly_id is not None and provenance.assembly_id != str(assembly_id):
        raise PDBParseError(
            f"'receptor_assembly.assembly_id' is {str(assembly_id)!r}, but "
            f"'{receptor}' was built from assembly "
            f"{provenance.assembly_id!r}.",
        )

    declared = [str(c).strip() for c in keep_chains if str(c).strip()]
    if sorted(declared) != sorted(provenance.kept_chains):
        raise PDBParseError(
            f"'receptor_assembly.keep_chains' declares "
            f"{', '.join(declared) or 'none'}, but '{receptor}' actually "
            f"contains {', '.join(provenance.kept_chains) or 'none'}. The "
            "declared model and the file on disk must agree.",
        )

    return provenance
