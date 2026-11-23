"""
Regression coverage for the PDBQT atom-type column-parsing fix.

Real-format bug (found via the DHODH top-20% benchmark, real dataset):
AutoDock's partial-charge field has no fixed width -- a negative
charge (e.g. '-0.084') is one character wider than a positive one
(e.g. '0.160'), shifting every following column left by one with no
compensating padding. A fixed column slice (`line[76:78]`) then
truncates a genuine two-letter ELEMENT symbol to its first letter
(e.g. 'Cl' -> 'C', a real chlorine atom silently becoming carbon),
while being accidentally harmless for AutoDock's two-letter H-bond-
role SUFFIX codes ('OA'/'NA'/'SA'/'HD'/'HS'), since their first
character already is the correct element.

`_extract_pdbqt_atom_type` (parser.py) fixes this by taking the last
whitespace-separated token instead of a fixed column, used by
`ProteinParser._parse_pdbqt`, `LigandParser._parse_pdbqt_reference`,
and `DockingPoseParser._parse_pose`.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.parser import (
    DockingPoseParser,
    LigandParser,
    ProteinParser,
    _extract_pdbqt_atom_type,
    _is_macrocycle_glue_atom_type,
    _resolve_autodock_element,
)


# ==========================================================
# Unit coverage: the shared column-extraction helper itself
# ==========================================================


@pytest.mark.parametrize(
    "line,expected",
    [
        # Positive charge, 1-char type ('A') -- the historically-working case.
        ("ATOM      1  C   UNL A   1      49.871  42.614  -1.351  1.00  0.00     0.160 A  \n", "A"),
        # Negative charge, 2-char genuine ELEMENT ('Cl') -- the real bug.
        ("ATOM     37  Cl  UNL A   1      59.369  44.457  -6.823  1.00  0.00    -0.084 Cl\n", "Cl"),
        # Negative charge, 2-char H-bond-acceptor SUFFIX code ('OA') -- must stay 'OA'.
        ("ATOM      7  O   UNL A   1      49.334  41.397  -1.680  1.00  0.00    -0.493 OA\n", "OA"),
        # Negative charge, 'NA' suffix code.
        ("ATOM     12  N   UNL A   1      48.648  41.045  -4.373  1.00  0.00    -0.367 NA\n", "NA"),
        # Positive charge, 'HD' suffix code.
        ("ATOM     25  H   UNL     1       3.190  -0.558   3.561  1.00  0.00     0.211 HD\n", "HD"),
        # Negative charge, representative other two-letter element ('Br').
        ("ATOM      5  Br  UNL A   1       1.000   2.000   3.000  1.00  0.00    -0.120 Br\n", "Br"),
        # Negative charge, representative metal ('Na' -- sodium).
        ("ATOM      5  Na  UNL A   1       1.000   2.000   3.000  1.00  0.00    -0.500 Na\n", "Na"),
        # No type token at all -- must not misread an unrelated field.
        ("ATOM      1  C   UNL A   1       0.000   0.000   0.000\n", ""),
    ],
)
def test_extract_pdbqt_atom_type(line, expected):
    assert _extract_pdbqt_atom_type(line) == expected


def test_extract_pdbqt_atom_type_empty_line():
    assert _extract_pdbqt_atom_type("") == ""
    assert _extract_pdbqt_atom_type("\n") == ""


@pytest.mark.parametrize(
    "raw,expected_element",
    [
        ("Cl", "Cl"),
        ("Br", "Br"),
        ("OA", "O"),
        ("NA", "N"),
        ("HD", "H"),
        ("SA", "S"),
        ("A", "C"),
    ],
)
def test_resolve_autodock_element_after_correct_extraction(raw, expected_element):
    assert _resolve_autodock_element(raw) == expected_element


# ==========================================================
# Integration coverage: real parsers, real negative-charge lines
# ==========================================================


def _write_pdbqt(path: Path, atom_lines: list[str], *, wrap_model: bool = False) -> Path:
    lines = []
    if wrap_model:
        lines.append("MODEL 1")
        lines.append("REMARK VINA RESULT:     -8.0      0.000      0.000")
        lines.append("ROOT")
    lines.extend(atom_lines)
    if wrap_model:
        lines.append("ENDROOT")
        lines.append("TORSDOF 1")
        lines.append("ENDMDL")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


CHLOROBENZENE_ATOM_LINES = [
    "ATOM      1  C   UNL A   1       0.000   0.000   0.000  1.00  0.00     0.050 A ",
    "ATOM      2  C   UNL A   1       1.400   0.000   0.000  1.00  0.00     0.050 A ",
    "ATOM      3  C   UNL A   1       2.100   1.212   0.000  1.00  0.00     0.050 A ",
    "ATOM      4  C   UNL A   1       1.400   2.424   0.000  1.00  0.00     0.050 A ",
    "ATOM      5  C   UNL A   1       0.000   2.424   0.000  1.00  0.00     0.050 A ",
    "ATOM      6  C   UNL A   1      -0.700   1.212   0.000  1.00  0.00     0.050 A ",
    "ATOM      7  Cl  UNL A   1       3.500   1.212   0.000  1.00  0.00    -0.084 Cl",
]


def test_docking_pose_parser_preserves_chlorine_after_negative_charge(tmp_path):
    dock_file = _write_pdbqt(tmp_path / "chlorobenzene_out.pdbqt", CHLOROBENZENE_ATOM_LINES, wrap_model=True)

    pose = DockingPoseParser().parse(dock_file, pose=1)
    elements = [a.element for a in pose.atoms]

    assert elements == ["C", "C", "C", "C", "C", "C", "Cl"]
    assert "C" not in [a.element for a in pose.atoms if a.index == 7]


def test_docking_pose_parser_preserves_acceptor_suffix_codes_after_negative_charge(tmp_path):
    atom_lines = [
        "ATOM      1  C   UNL A   1       0.000   0.000   0.000  1.00  0.00     0.100 C ",
        "ATOM      2  O   UNL A   1       1.400   0.000   0.000  1.00  0.00    -0.400 OA",
        "ATOM      3  N   UNL A   1       2.100   1.212   0.000  1.00  0.00    -0.350 NA",
    ]
    dock_file = _write_pdbqt(tmp_path / "acceptors_out.pdbqt", atom_lines, wrap_model=True)

    pose = DockingPoseParser().parse(dock_file, pose=1)
    elements = [a.element for a in pose.atoms]

    assert elements == ["C", "O", "N"]


# ==========================================================
# DD-054C: flexible-docking BEGIN_RES/END_RES receptor-atom
# exclusion. Real-format fact confirmed during DD-054C's real
# end-to-end validation: real Vina 1.2.7's `--flex` output embeds the
# moved flexible RECEPTOR residue's atoms inside the SAME MODEL/ENDMDL
# block as the ligand, delimited by BEGIN_RES/END_RES, immediately
# after TORSDOF -- confirmed by direct inspection of real raw output.
# Real Smina 2020.12.10 and real GNINA v1.1, run the same way (no
# --out_flex), do NOT write this block into the main --out file at all
# (confirmed empirically: zero BEGIN_RES/END_RES occurrences in their
# real raw output) -- so these tests exercise the Vina-shaped input,
# and a companion test confirms the parser is unaffected when the
# block is genuinely absent (the Smina/GNINA/rigid-mode case).
# ==========================================================


def test_docking_pose_parser_skips_embedded_flexible_residue_block(tmp_path):
    """Real Vina --flex shape: BEGIN_RES...END_RES receptor atoms must never be read as ligand atoms."""
    lines = [
        "MODEL 1",
        "REMARK VINA RESULT:     -7.057      0.000      0.000",
        "ROOT",
        "ATOM      1  C   UNL     1       0.000   0.000   0.000  1.00  0.00     0.145 A ",
        "ATOM      2  C   UNL     1       1.400   0.000   0.000  1.00  0.00     0.048 A ",
        "ENDROOT",
        "TORSDOF 1",
        "BEGIN_RES ARG A 296",
        "ROOT",
        "ATOM      1  CA  ARG A 296     -12.836 -38.691  20.886  1.00  0.00     0.171 C ",
        "BRANCH   1   2",
        "ATOM      2  CB  ARG A 296     -13.633 -38.421  19.607  1.00  0.00     0.038 C ",
        "ENDBRANCH   1   2",
        "ENDROOT",
        "END_RES ARG A 296",
        "ENDMDL",
    ]
    dock_file = tmp_path / "flex_out.pdbqt"
    dock_file.write_text("\n".join(lines) + "\n", encoding="utf-8")

    pose = DockingPoseParser().parse(dock_file, pose=1)

    assert len(pose.atoms) == 2
    assert all(a.residue_name != "ARG" for a in pose.atoms)
    assert pose.score.value == -7.057


def test_docking_pose_parser_skips_multiple_embedded_flexible_residue_blocks(tmp_path):
    """Multiple flexible residues (real -f 'A:132,A:146' shape) -- every BEGIN_RES block is excluded."""
    lines = [
        "MODEL 1",
        "REMARK VINA RESULT:     -6.500      0.000      0.000",
        "ROOT",
        "ATOM      1  C   UNL     1       0.000   0.000   0.000  1.00  0.00     0.145 A ",
        "ENDROOT",
        "TORSDOF 0",
        "BEGIN_RES ARG A 132",
        "ROOT",
        "ATOM      1  CA  ARG A 132     -12.836 -38.691  20.886  1.00  0.00     0.171 C ",
        "ENDROOT",
        "END_RES ARG A 132",
        "BEGIN_RES PRO A 146",
        "ROOT",
        "ATOM      1  CA  PRO A 146      -1.000  -2.000   3.000  1.00  0.00     0.171 C ",
        "ENDROOT",
        "END_RES PRO A 146",
        "ENDMDL",
    ]
    dock_file = tmp_path / "flex_multi_out.pdbqt"
    dock_file.write_text("\n".join(lines) + "\n", encoding="utf-8")

    pose = DockingPoseParser().parse(dock_file, pose=1)

    assert len(pose.atoms) == 1
    assert pose.atoms[0].residue_name == "UNL"


def test_docking_pose_parser_rigid_output_unaffected_by_begin_res_handling(tmp_path):
    """
    Real Smina/GNINA (no --out_flex) and every rigid-mode pose from any
    engine never carry BEGIN_RES/END_RES at all -- the new handling
    must be a pure no-op here, identical to pre-DD-054C parsing.
    """
    atom_lines = [
        "ATOM      1  C   UNL A   1       0.000   0.000   0.000  1.00  0.00     0.100 C ",
        "ATOM      2  O   UNL A   1       1.400   0.000   0.000  1.00  0.00    -0.400 OA",
    ]
    dock_file = _write_pdbqt(tmp_path / "rigid_out.pdbqt", atom_lines, wrap_model=True)

    pose = DockingPoseParser().parse(dock_file, pose=1)

    assert len(pose.atoms) == 2
    assert [a.element for a in pose.atoms] == ["C", "O"]


def test_protein_parser_pdbqt_preserves_chlorine_after_negative_charge(tmp_path):
    receptor_file = _write_pdbqt(tmp_path / "receptor.pdbqt", CHLOROBENZENE_ATOM_LINES, wrap_model=False)

    protein = ProteinParser().parse(receptor_file)
    elements = [a.element for a in protein.atoms]

    assert elements == ["C", "C", "C", "C", "C", "C", "Cl"]


def test_ligand_parser_pdbqt_reference_classifies_chlorine_as_heavy_not_hydrogen(tmp_path):
    ref_lines = [
        "REMARK SMILES Clc1ccccc1",
        "REMARK SMILES IDX 1 7 2 1 3 2 4 3 5 4 6 5 7 6",
    ] + CHLOROBENZENE_ATOM_LINES
    ref_file = tmp_path / "chlorobenzene.pdbqt"
    ref_file.write_text("\n".join(ref_lines) + "\n", encoding="utf-8")

    ligand = LigandParser().parse(ref_file)

    assert ligand.heavy_atom_count == 7
    heavy_elements = sorted(a.element for a in ligand.atoms if a.element != "H")
    assert heavy_elements.count("Cl") == 1


# ==========================================================
# DD-184: Meeko flexible-macrocycle glue (`G<n>`) / ring-closure
# (`CG<n>`) atom-type tokens.
#
# Real bug (found via the DEKOIS Validation-A benchmark, real dataset,
# 333/8420 real docking poses refused reconstruction): `CG<n>`/`G<n>`
# contain digits, so the pre-DD-184 1-2-alpha guard returned "" for
# both, giving both a blank `Atom.element` and inflating the pose's
# heavy-atom count by one glue pseudo-atom per broken macrocycle bond
# -- tripping AtomMapper's `_graph_fallback` count-parity check even
# for a fully complete, correctly docked pose. Verified against the
# real corpus: the vocabulary is exactly {CG0, CG1, G0, G1} -- Meeko's
# macrocycle algorithm only ever breaks a C-C bond, so `CG<n>` resolves
# to carbon unambiguously; `G<n>` is a virtual pseudo-atom (placed at
# the *other* real endpoint's coordinates) and must be excluded
# entirely, not merely re-typed.
# ==========================================================


@pytest.mark.parametrize(
    "token,expected",
    [
        ("G0", True),
        ("G1", True),
        ("g0", True),
        ("CG0", False),
        ("CG1", False),
        ("C", False),
        ("Cl", False),
        ("", False),
        ("G", False),  # bare "G" with no index is not a token this corpus emits.
    ],
)
def test_is_macrocycle_glue_atom_type(token, expected):
    assert _is_macrocycle_glue_atom_type(token) is expected


@pytest.mark.parametrize(
    "line,expected_token",
    [
        # Real shape, from mdm2/BDB31293.pdbqt (DD-184's found-by case).
        ("ATOM     21  C   UNL     1      63.738  37.960  88.608  1.00  0.00     0.000 CG0\n", "CG0"),
        ("ATOM     22  G   UNL     1      63.591  36.982  89.766  1.00  0.00     0.000 G0\n", "G0"),
        ("ATOM     26  C   UNL     1      63.598  36.983  89.782  1.00  0.00     0.000 CG1\n", "CG1"),
        ("ATOM     27  G   UNL     1      63.740  37.952  88.616  1.00  0.00     0.000 G1\n", "G1"),
    ],
)
def test_extract_pdbqt_atom_type_recognizes_macrocycle_tokens(line, expected_token):
    assert _extract_pdbqt_atom_type(line) == expected_token


def test_extract_pdbqt_atom_type_does_not_broaden_to_arbitrary_digit_bearing_tokens():
    """
    DD-184's whitelist is narrow. A last token with digits that is NOT
    CG<n>/G<n> must still return "" exactly as before -- this is what
    keeps `_extract_pdbqt_atom_type`'s original "don't misread an
    unrelated field" guarantee intact.
    """
    line = "ATOM      1  C   UNL A   1       0.000   0.000   0.000  1.00  0.00     0.100 XY12\n"
    assert _extract_pdbqt_atom_type(line) == ""


def test_resolve_autodock_element_macrocycle_tokens():
    assert _resolve_autodock_element("CG0") == "C"
    assert _resolve_autodock_element("CG1") == "C"
    assert _resolve_autodock_element("cg0") == "C"


MACROCYCLE_BROKEN_RING_ATOM_LINES = [
    # A minimal synthetic pose: two rigid fragments joined by ONE broken
    # macrocycle bond, shaped exactly like the real BDB31293 excerpt --
    # each fragment carries its own real CG<n> closure carbon plus a G<n>
    # glue pseudo-atom placed at the OTHER fragment's closure coordinates.
    # Non-collinear, non-degenerate 3D coordinates (a real zig-zag chain
    # shape) so RDKit's `AddHs(addCoords=True)` has well-defined geometry.
    "ATOM      1  C   UNL     1       0.000   0.000   0.000  1.00  0.00     0.100 C ",
    "ATOM      2  C   UNL     1       1.400   0.300   0.200  1.00  0.00     0.100 C ",
    "ATOM      3  C   UNL     1       2.700   1.100  -0.300  1.00  0.00     0.000 CG0",
    "ATOM      4  G   UNL     1       6.200   1.900  -0.900  1.00  0.00     0.000 G0",
    "ATOM      5  C   UNL     1       7.500   2.700  -0.400  1.00  0.00     0.100 C ",
    "ATOM      6  C   UNL     1       6.200   1.900  -0.900  1.00  0.00     0.000 CG0",
    "ATOM      7  G   UNL     1       2.700   1.100  -0.300  1.00  0.00     0.000 G0",
]


def test_docking_pose_parser_excludes_glue_atoms_and_keeps_closure_carbons(tmp_path):
    dock_file = _write_pdbqt(
        tmp_path / "macrocycle_out.pdbqt", MACROCYCLE_BROKEN_RING_ATOM_LINES, wrap_model=True
    )

    pose = DockingPoseParser().parse(dock_file, pose=1)

    # 7 raw ATOM lines, 2 of them G<n> glue pseudo-atoms -> 5 real atoms.
    assert len(pose.atoms) == 5
    assert all(a.element != "" for a in pose.atoms)
    assert [a.element for a in pose.atoms] == ["C", "C", "C", "C", "C"]
    # The two real closure carbons (originally CG0) are ordinary carbons now.
    closure_atoms = [a for a in pose.atoms if a.index in (3, 6)]
    assert len(closure_atoms) == 2
    assert all(a.element == "C" for a in closure_atoms)


def test_protein_parser_pdbqt_excludes_glue_atoms(tmp_path):
    receptor_file = _write_pdbqt(
        tmp_path / "receptor_macrocycle.pdbqt", MACROCYCLE_BROKEN_RING_ATOM_LINES, wrap_model=False
    )

    protein = ProteinParser().parse(receptor_file)

    assert len(protein.atoms) == 5
    assert all(a.element != "" for a in protein.atoms)


def test_ligand_parser_pdbqt_reference_excludes_glue_atoms(tmp_path):
    ref_lines = [
        "REMARK SMILES CCCCC",
        "REMARK SMILES IDX 1 1 2 2 3 3 4 5 5 6",
    ] + MACROCYCLE_BROKEN_RING_ATOM_LINES
    ref_file = tmp_path / "macrocycle_reference.pdbqt"
    ref_file.write_text("\n".join(ref_lines) + "\n", encoding="utf-8")

    ligand = LigandParser().parse(ref_file)

    assert ligand.heavy_atom_count == 5
