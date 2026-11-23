"""
topology_merge.py

DD-065: the genuinely new `PreparationEngine` responsibility, found
only by real manual verification against BOTH implemented
`ParameterizationBackend` conformers with a real docked pose (not a
generic reference fixture) -- not anticipated in DD-063E's blueprint.

The ligand-coordinate problem (real, load-bearing finding)
------------------------------------------------------
Neither `ACPYPEBackend` nor `CGenFFBackend` can be trusted to carry
the real docked pose's 3D coordinates in their own `GromacsLigandTopology`
output:

* `ACPYPEBackend.parameterize()` writes whatever `rdkit_mol` it was
  given directly to the SDF it feeds `acpype` -- so its own output
  DOES carry the real docked pose IF the caller happens to pass a
  correctly-coordinated `rdkit_mol`. Verified directly: passing the
  CID 3152 reference fixture (a generic PubChem conformer, NOT a
  docked pose) produced ligand output at the fixture's own
  coordinates; passing a real, reconstructed docked-pose mol (built
  from `test_md_3152/3152_pose1_complex.pdb`'s real `LIG` block,
  bond orders assigned from the fixture as template) produced ligand
  output at the real docked coordinates, exactly.
* `CGenFFBackend.parameterize()` is `ParameterSource.PROVIDED` --
  its coordinate output is ENTIRELY sourced from the pre-obtained
  `.mol2` the caller supplied at construction time, independent of
  whatever `rdkit_mol` is passed to `parameterize()`. Verified
  directly with the SAME real docked-pose mol used for the ACPYPE
  check above: `CGenFFBackend`'s own output still carried the
  ORIGINAL upload conformer's coordinates, unchanged.

This asymmetry means "pass the correct `rdkit_mol`" is NOT a
backend-neutral fix -- it only helps ACPYPE. `PreparationEngine` must
perform its own explicit, uniform coordinate-injection step,
regardless of which backend produced the topology, which is exactly
what keeps this backend-neutral (no `if backend_identity == ...`
anywhere) rather than requiring CGenFF-specific handling.

Real, confirmed cross-pipeline naming caveat: the real docked pose's
atom NAMES (from the docking pipeline's own PDBQT/Meeko convention,
e.g. `N4`, `C5`...) do NOT match the PubChem-canonical names the
parameterization backends use (`N1`, `C1`...), even for the identical
real ligand -- confirmed directly, both real files inspected. Their
ELEMENT SEQUENCE, however, matches exactly, position for position, in
every real file checked (the SDF fixture, both backends' own output,
and the real docked pose). Coordinate injection here is therefore
POSITIONAL (index-matched), cross-validated by ELEMENT per position
(not atom name) -- a real, deliberate DD-063B Invariant 5
(topology-coordinate correspondence) enforcement point, distinct from
and in addition to what each backend already checks internally.

The `#include` fragility (real, found while writing this module)
-------------------------------------------------------------
`gmx pdb2gmx`'s own generated receptor `.top` file's `#include` path
for the force-field directory varies in form depending on how that
directory was referenced at invocation time (confirmed real case: a
locally-symlinked/relative CGenFF force-field directory produced
`#include "./charmm36-feb2026_cgenff-5.0.ff/forcefield.itp"` -- with a
`./` prefix -- while a GROMACS-bundled, share-directory-resolved force
field produced no prefix at all). A first, naive exact-string
`.replace()` targeting the un-prefixed form silently failed to insert
the ligand `#include` lines, producing a real, confirmed `grompp`
failure (`No such moleculetype DPZ`) despite `[ molecules ]` correctly
listing the compound. Anchoring via a regex on the filename portion
only (`forcefield\\.itp`), not the full `#include` string, is what
this module actually does -- robust to that variation.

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
from typing import Any

from .constants import require_representable_coordinate
from .exceptions import PreparationError
from .parameterization_backend import GromacsLigandTopology

_MOLECULETYPE_NAME_RE = re.compile(
    r"\[\s*moleculetype\s*\]\s*\n(?:;[^\n]*\n)*\s*(\S+)", re.MULTILINE,
)
_ATOMS_SECTION_RE = re.compile(r"\[\s*atoms\s*\]\s*\n((?:;[^\n]*\n)*)")
_FORCEFIELD_INCLUDE_RE = re.compile(r'(#include\s+"[^"]*forcefield\.itp"\s*\n)')
_GRO_HEADER_LINES = 2  # title line + atom-count line


def extract_moleculetype_name(itp_path: Path) -> str:
    """
    Real, generic parse of an `.itp` file's own `[ moleculetype ]`
    Name field -- never assumed/hardcoded per backend (confirmed real,
    different values: `ligand` for ACPYPE, `DPZ` for CGenFF, both
    correctly extracted by the same function).
    """

    text = Path(itp_path).read_text(encoding="utf-8")
    match = _MOLECULETYPE_NAME_RE.search(text)
    if match is None:
        raise PreparationError(
            f"'{itp_path}' has no '[ moleculetype ]' section with a "
            "readable Name field.",
        )
    return match.group(1)


def extract_ligand_residue_name(itp_path: Path) -> str:
    """
    DD-068: the `.itp`'s own `[ atoms ]` section residue-name column --
    NOT the same as `extract_moleculetype_name`'s `[ moleculetype ]`
    Name field. Confirmed real and different for ACPYPE (moleculetype
    'ligand', per-atom residue 'MOL') while CGenFF's own convention
    happens to keep both identical ('DPZ' for the CID 3152 checkpoint
    fixture) -- neither backend's residue-name value is assumed equal
    to its moleculetype name here, both are parsed independently.

    This is the real, backend-neutral residue name written into the
    final merged/solvated coordinate file's residue column (verified:
    `merge_coordinates` copies the ligand `.gro`'s atom lines
    byte-for-byte, so whatever residue name the backend's own `.itp`/
    `.gro` pair agree on survives unchanged all the way through
    solvation) -- needed by `AnalysisEngine` to build an MDAnalysis/
    GROMACS selection for the ligand without hardcoding 'MOL'.

    Both real `.itp` column layouts checked directly (ACPYPE:
    `nr type resi res atom ...`; CGenFF/`cgenff_charmm2gmx`:
    `nr type resnr residue atom ...`) put the residue name as the 4th
    whitespace-separated token on the first real (non-comment) atoms
    row -- despite the differently-named column header, this position
    is where both formats agree.
    """

    text = Path(itp_path).read_text(encoding="utf-8")
    match = _ATOMS_SECTION_RE.search(text)
    if match is None:
        raise PreparationError(
            f"'{itp_path}' has no '[ atoms ]' section to read a residue "
            "name from.",
        )

    for line in text[match.end():].splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith(";"):
            continue
        tokens = stripped.split()
        if len(tokens) < 4:
            raise PreparationError(
                f"'{itp_path}' [ atoms ] data row {stripped!r} has fewer "
                "than 4 columns -- cannot read a residue name from it.",
            )
        return tokens[3]

    raise PreparationError(
        f"'{itp_path}' [ atoms ] section has no real (non-comment) data row.",
    )


def inject_ligand_coordinates(
    topology: GromacsLigandTopology, rdkit_mol: Any, workspace: Path,
) -> Path:
    """
    Real fix for the coordinate problem documented in the module
    docstring. Reads `topology.coordinate_path` (whatever format the
    backend produced -- a `.gro` for ACPYPE, a `.pdb` for CGenFF) only
    to preserve every non-coordinate column byte-for-byte; every atom's
    x/y/z is replaced with `rdkit_mol`'s own conformer, positionally,
    after an explicit element-per-position cross-check.

    Raises `PreparationError` (DD-063B Invariant 5) if the atom count
    or the element sequence do not match -- never silently truncates
    or reorders.
    """

    workspace = Path(workspace)
    src_path = topology.coordinate_path
    conf = rdkit_mol.GetConformer()
    mol_elements = [atom.GetSymbol() for atom in rdkit_mol.GetAtoms()]

    lines = src_path.read_text(encoding="utf-8").splitlines(keepends=True)
    suffix = src_path.suffix.lower()

    if suffix == ".gro":
        natoms = int(lines[1].strip())
        if natoms != len(mol_elements):
            raise PreparationError(
                f"'{src_path}' declares {natoms} atoms; the docked-pose "
                f"molecule has {len(mol_elements)} -- DD-063B Invariant 5 "
                "violated before coordinate injection.",
            )
        out = lines[:_GRO_HEADER_LINES]
        for i in range(natoms):
            line = lines[_GRO_HEADER_LINES + i]
            gro_atom_name = line[10:15].strip()
            expected_element = mol_elements[i].upper()
            observed_element = gro_atom_name.rstrip("0123456789").upper()
            if observed_element != expected_element:
                raise PreparationError(
                    f"'{src_path}' atom {i} ('{gro_atom_name}') does not "
                    f"match the docked-pose molecule's element "
                    f"({mol_elements[i]}) at the same position -- refusing "
                    "to inject coordinates positionally.",
                )
            pos = conf.GetAtomPosition(i)
            # .gro coordinates are nm; RDKit conformers are Angstrom.
            #
            # DD-149: the same 8-character column, and the same silent
            # widening, as the PDB writer -- injection here bypasses
            # `PDBFormatter.atom_line` entirely, so the guard has to be
            # repeated at the site rather than inherited.
            #
            for _axis, _value in (
                ("x", pos.x / 10.0), ("y", pos.y / 10.0), ("z", pos.z / 10.0),
            ):
                require_representable_coordinate(
                    _value, axis=_axis, context=f"atom record {i} of '{src_path.name}'",
                    units="nm", file_format="GRO",
                )
            newline = (
                line[:20]
                + f"{pos.x / 10.0:8.3f}{pos.y / 10.0:8.3f}{pos.z / 10.0:8.3f}"
                + line[44:]
            )
            out.append(newline)
        out.extend(lines[_GRO_HEADER_LINES + natoms:])
        out_path = workspace / f"ligand_docked{src_path.suffix}"
        out_path.write_text("".join(out), encoding="utf-8")
        return out_path

    if suffix == ".pdb":
        atom_indices = [
            i for i, line in enumerate(lines)
            if line.startswith("ATOM") or line.startswith("HETATM")
        ]
        if len(atom_indices) != len(mol_elements):
            raise PreparationError(
                f"'{src_path}' has {len(atom_indices)} ATOM/HETATM records; "
                f"the docked-pose molecule has {len(mol_elements)} -- "
                "DD-063B Invariant 5 violated before coordinate injection.",
            )
        out = list(lines)
        for pos_index, line_index in enumerate(atom_indices):
            line = lines[line_index]
            pdb_element = (line[76:78].strip() or line[12:14].strip()).rstrip("0123456789").upper()
            expected_element = mol_elements[pos_index].upper()
            if pdb_element != expected_element:
                raise PreparationError(
                    f"'{src_path}' atom record {pos_index} does not match "
                    f"the docked-pose molecule's element "
                    f"({mol_elements[pos_index]}) at the same position -- "
                    "refusing to inject coordinates positionally.",
                )
            pos = conf.GetAtomPosition(pos_index)
            # DD-149: see the .gro branch above -- same column, same
            # silent widening, same reason the guard is repeated here.
            for _axis, _value in (("x", pos.x), ("y", pos.y), ("z", pos.z)):
                require_representable_coordinate(
                    _value, axis=_axis,
                    context=f"atom record {pos_index} of '{src_path.name}'",
                )
            out[line_index] = line[:30] + f"{pos.x:8.3f}{pos.y:8.3f}{pos.z:8.3f}" + line[54:]
        out_path = workspace / f"ligand_docked{src_path.suffix}"
        out_path.write_text("".join(out), encoding="utf-8")
        return out_path

    raise PreparationError(
        f"'{src_path}' has unsupported coordinate-file suffix {suffix!r} "
        "(expected .gro or .pdb).",
    )


def merge_topology(
    receptor_top: Path,
    ligand_itp: Path,
    ligand_moleculetype: str,
    workspace: Path,
    *,
    ligand_prm: "Path | None" = None,
) -> Path:
    """
    Inserts the ligand's `#include` line(s) immediately after the
    receptor topology's own force-field `#include` (anchored via a
    filename-only regex -- see module docstring for why an exact
    string match is not safe), and appends the ligand's own real
    `[ moleculetype ]` Name to `[ molecules ]`. Never edits
    `receptor_top` in place -- writes a new file.
    """

    workspace = Path(workspace)
    text = receptor_top.read_text(encoding="utf-8")

    include_lines = ""
    if ligand_prm is not None:
        include_lines += f'#include "{ligand_prm}"\n'
    include_lines += f'#include "{ligand_itp}"\n'

    new_text, n = _FORCEFIELD_INCLUDE_RE.subn(
        rf"\1\n; ligand parameters\n{include_lines}", text, count=1,
    )
    if n == 0:
        raise PreparationError(
            f"'{receptor_top}' has no '#include \"...forcefield.itp\"' line "
            "to anchor the ligand's own #include after.",
        )

    new_text = new_text.rstrip("\n") + f"\n{ligand_moleculetype:<20}1\n"

    out_path = workspace / "system.top"
    out_path.write_text(new_text, encoding="utf-8")
    return out_path


def merge_coordinates(receptor_gro: Path, ligand_gro: Path, workspace: Path) -> Path:
    """
    Real, minimal `.gro` concatenation -- receptor atom block, then
    ligand atom block, updated total atom count, receptor's own box
    vectors line kept as a placeholder (a real box is generated fresh
    downstream by `solvation.py`'s `editconf` step, so this value is
    never load-bearing).
    """

    workspace = Path(workspace)
    receptor_lines = Path(receptor_gro).read_text(encoding="utf-8").splitlines(keepends=True)
    ligand_lines = Path(ligand_gro).read_text(encoding="utf-8").splitlines(keepends=True)

    r_natoms = int(receptor_lines[1].strip())
    l_natoms = int(ligand_lines[1].strip())
    r_atoms = receptor_lines[_GRO_HEADER_LINES:_GRO_HEADER_LINES + r_natoms]
    l_atoms = ligand_lines[_GRO_HEADER_LINES:_GRO_HEADER_LINES + l_natoms]

    out_path = workspace / "system.gro"
    with out_path.open("w", encoding="utf-8") as f:
        f.write("Dock2MD-prepared receptor+ligand system\n")
        f.write(f"{r_natoms + l_natoms}\n")
        f.writelines(r_atoms)
        f.writelines(l_atoms)
        f.write(receptor_lines[-1])
    return out_path
