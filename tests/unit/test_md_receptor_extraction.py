"""
test_md_receptor_extraction.py

DD-075: real, pure-Python validation of the complex-only input mode's
receptor-derivation step -- plain file I/O, no GROMACS/RDKit needed.
"""

from __future__ import annotations

import logging

import pytest

from dock2md.md_receptor_extraction import (
    ReceptorExtractionError,
    derive_protein_only_receptor,
    reduce_protein_altlocs,
    scan_metal_ions,
    scan_stripped_heteroatoms,
)

_CHARMM_GUI_STYLE_COMPLEX_TEXT = (
    # CHARMM-GUI writes both protein and ligand as record type ATOM,
    # distinguished only by residue name (confirmed against a real
    # CHARMM-GUI job, charmm-gui/charmm-gui-8471736604/).
    "ATOM      1  N   MET P   1       5.561 -15.963  -8.933  1.00 16.19      PROA\n"
    "ATOM      2  CA  MET P   1       7.044 -15.926  -8.982  0.50 15.51      PROA\n"
    "ATOM      3  C1  LIG H   1       1.000   1.000   1.000  1.00  0.00      HETA\n"
    "ATOM      4  O1  LIG H   1       2.000   2.000   2.000  1.00  0.00      HETA\n"
    "END\n"
)

_COMPLEX_TEXT = (
    "ATOM      1  N   MET A   1       5.561 -15.963  -8.933  1.00 16.19           N  \n"
    "ATOM      2  CA  MET A   1       7.044 -15.926  -8.982  0.50 15.51           C  \n"
    "TER       3      MET A   1                                                      \n"
    "HETATM    4  C1  LIG A 201       1.000   1.000   1.000  1.00  0.00           C  \n"
    "HETATM    5  O1  HOH A 301       2.000   2.000   2.000  1.00  0.00           O  \n"
    "CONECT    4    5\n"
    "END\n"
)


def test_derive_protein_only_receptor_strips_hetatm_and_conect(tmp_path):
    complex_path = tmp_path / "complex.pdb"
    complex_path.write_text(_COMPLEX_TEXT)
    output_path = tmp_path / "derived_receptor.pdb"

    result = derive_protein_only_receptor(complex_path, output_path)

    assert result == output_path
    written = output_path.read_text()
    assert "HETATM" not in written
    assert "CONECT" not in written
    assert written.count("ATOM") == 2
    assert "TER" in written
    assert "END" in written


def test_derive_protein_only_receptor_keeps_metal_ion_but_not_water(tmp_path):
    """
    DD-111: a real catalytic metal ion (VAL-005/1CIL's Zn2+) must
    survive into the MD receptor -- `gmx pdb2gmx` already supports it
    as a first-class nonbonded ion residue in amber14sb.ff -- while a
    crystallographic water in the same file is still stripped exactly
    as before.
    """

    complex_path = tmp_path / "complex.pdb"
    complex_path.write_text(
        "ATOM      1  N   MET A   1       5.561 -15.963  -8.933  1.00 16.19           N  \n"
        "HETATM    4  C1  LIG A 201       1.000   1.000   1.000  1.00  0.00           C  \n"
        "HETATM    5  O1  HOH A 301       2.000   2.000   2.000  1.00  0.00           O  \n"
        "HETATM    6 ZN    ZN A 262      -6.757  -1.555  15.370  1.00  5.59          ZN  \n"
        "END\n",
    )
    output_path = tmp_path / "derived_receptor.pdb"

    written = derive_protein_only_receptor(complex_path, output_path).read_text()

    assert "LIG" not in written
    assert "HOH" not in written
    assert "ZN A 262" in written


def test_derive_by_resname_keeps_metal_ion_alongside_atom_typed_ligand(tmp_path):
    """The same DD-111 metal-retention rule applies on the CHARMM-GUI (ligand_resname) code path too."""

    complex_path = tmp_path / "step1_pdbreader.pdb"
    complex_path.write_text(
        _CHARMM_GUI_STYLE_COMPLEX_TEXT.replace(
            "END\n", "HETATM    5 ZN    ZN W   1       3.000   3.000   3.000  1.00  0.00      HETA\nEND\n",
        ),
    )
    output_path = tmp_path / "protein_only.pdb"

    written = derive_protein_only_receptor(complex_path, output_path, ligand_resname="LIG").read_text()

    assert "LIG" not in written
    assert "ZN W" in written


def test_scan_metal_ions_reports_nearby_residues_for_coordinated_ion():
    """DD-111 follow-up: a real coordinating His triad should show up as `nearby_residues`, not just a bare 'kept' flag."""

    lines = [
        "ATOM      1  NE2 HIS A  94      -6.500  -1.000  15.000  1.00 16.19           N  \n",
        "ATOM      2  ND1 HIS A 119      -7.000  -2.000  15.500  1.00 16.19           N  \n",
        "ATOM      3  CA  PHE A 260     -30.000 -30.000  30.000  1.00 16.39           C  \n",
        "HETATM    4 ZN    ZN A 262      -6.757  -1.555  15.370  1.00  5.59          ZN  \n",
        "END\n",
    ]
    preserved, unsupported = scan_metal_ions(lines)

    assert not unsupported
    assert len(preserved) == 1
    assert preserved[0]["residue"] == "ZN"
    assert preserved[0]["isolated"] is False
    assert set(preserved[0]["nearby_residues"]) == {"HIS94", "HIS119"}


def test_scan_metal_ions_flags_isolated_metal():
    """A metal with nothing protein-side nearby is flagged, not silently treated the same as a coordinated one."""

    lines = [
        "ATOM      1  CA  PHE A 260     -30.000 -30.000  30.000  1.00 16.39           C  \n",
        "HETATM    2 ZN    ZN A 262      50.000  50.000  50.000  1.00  5.59          ZN  \n",
        "END\n",
    ]
    preserved, _unsupported = scan_metal_ions(lines)

    assert preserved[0]["isolated"] is True
    assert preserved[0]["nearby_residues"] == []


def test_scan_metal_ions_warns_on_unsupported_metal_element():
    """A real, single-atom metal-like ion Dock2MD's METALS set doesn't cover must be reported, not silently ignored."""

    lines = [
        "ATOM      1  CA  PHE A 260     -30.000 -30.000  30.000  1.00 16.39           C  \n",
        "HETATM    2 MO    MO A 300      50.000  50.000  50.000  1.00  5.59          MO  \n",
        "END\n",
    ]
    preserved, unsupported = scan_metal_ions(lines)

    assert not preserved
    assert unsupported == [{"residue": "MO", "chain": "A", "resnum": "300", "element": "MO"}]


def test_scan_metal_ions_ignores_multi_atom_residue_sharing_a_metal_name():
    """A real metal ion is always a single atom -- a multi-atom same-named residue must never be misclassified."""

    lines = [
        "HETATM    1  C1  ZN  A 400       1.000   1.000   1.000  1.00  0.00           C  \n",
        "HETATM    2  O1  ZN  A 400       2.000   2.000   2.000  1.00  0.00           O  \n",
        "END\n",
    ]
    preserved, unsupported = scan_metal_ions(lines)

    assert preserved == []
    assert unsupported == []


def test_derive_protein_only_receptor_preserves_atom_lines_byte_for_byte(tmp_path):
    """A pure line filter -- surviving ATOM/TER/END lines are untouched, never re-parsed/re-numbered."""

    complex_path = tmp_path / "complex.pdb"
    complex_path.write_text(_COMPLEX_TEXT)
    output_path = tmp_path / "derived_receptor.pdb"

    derive_protein_only_receptor(complex_path, output_path)

    written_lines = output_path.read_text().splitlines(keepends=True)
    original_atom_ter_end_lines = [
        line for line in _COMPLEX_TEXT.splitlines(keepends=True)
        if line[:6].strip() in ("ATOM", "TER", "END")
    ]
    assert written_lines == original_atom_ter_end_lines


def test_derive_protein_only_receptor_creates_parent_directory(tmp_path):
    complex_path = tmp_path / "complex.pdb"
    complex_path.write_text(_COMPLEX_TEXT)
    output_path = tmp_path / "nested" / "prep" / "derived_receptor.pdb"

    derive_protein_only_receptor(complex_path, output_path)

    assert output_path.exists()


def test_missing_complex_file_raises(tmp_path):
    with pytest.raises(ReceptorExtractionError, match="not found"):
        derive_protein_only_receptor(tmp_path / "nonexistent.pdb", tmp_path / "out.pdb")


def test_complex_with_no_atom_records_raises(tmp_path):
    complex_path = tmp_path / "ligand_only.pdb"
    complex_path.write_text(
        "HETATM    1  C1  LIG A 201       1.000   1.000   1.000  1.00  0.00           C  \nEND\n",
    )
    with pytest.raises(ReceptorExtractionError, match="no ATOM records"):
        derive_protein_only_receptor(complex_path, tmp_path / "out.pdb")


def test_derive_by_resname_strips_atom_typed_ligand(tmp_path):
    """The whole point of the ligand_resname kwarg: CHARMM-GUI's ligand is record type ATOM, not HETATM."""

    complex_path = tmp_path / "step1_pdbreader.pdb"
    complex_path.write_text(_CHARMM_GUI_STYLE_COMPLEX_TEXT)
    output_path = tmp_path / "protein_only.pdb"

    result = derive_protein_only_receptor(complex_path, output_path, ligand_resname="LIG")

    assert result == output_path
    written = output_path.read_text()
    assert "LIG" not in written
    assert written.count("ATOM") == 2


def test_derive_by_resname_also_strips_real_hetatm_records(tmp_path):
    """A real CHARMM-GUI PDB Reader job can still carry crystallographic waters/ions as genuine HETATM."""

    complex_path = tmp_path / "step1_pdbreader.pdb"
    complex_path.write_text(
        _CHARMM_GUI_STYLE_COMPLEX_TEXT.replace(
            "END\n", "HETATM    5  O   HOH W   1       3.000   3.000   3.000  1.00  0.00      HETA\nEND\n",
        ),
    )
    output_path = tmp_path / "protein_only.pdb"

    written = derive_protein_only_receptor(complex_path, output_path, ligand_resname="LIG").read_text()

    assert "HOH" not in written
    assert "HETATM" not in written


def test_derive_by_resname_missing_file_raises(tmp_path):
    with pytest.raises(ReceptorExtractionError, match="not found"):
        derive_protein_only_receptor(tmp_path / "nonexistent.pdb", tmp_path / "out.pdb", ligand_resname="LIG")


def test_derive_by_resname_all_atoms_matching_resname_raises(tmp_path):
    complex_path = tmp_path / "ligand_only.pdb"
    complex_path.write_text(
        "ATOM      1  C1  LIG H   1       1.000   1.000   1.000  1.00  0.00      HETA\nEND\n",
    )
    with pytest.raises(ReceptorExtractionError, match="no ATOM records"):
        derive_protein_only_receptor(complex_path, tmp_path / "out.pdb", ligand_resname="LIG")


def test_derive_by_resname_against_real_charmm_gui_fixture():
    """Real, load-bearing proof against the committed CHARMM-GUI job directory, not a hand-written excerpt."""

    from pathlib import Path

    real_complex = (
        Path(__file__).parent.parent.parent / "charmm-gui" / "charmm-gui-8471736604" / "step1_pdbreader.pdb"
    )
    if not real_complex.exists():
        pytest.skip("real charmm-gui fixture directory not available")

    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        output_path = Path(tmp) / "protein_only.pdb"
        written = derive_protein_only_receptor(real_complex, output_path, ligand_resname="LIG").read_text()

        assert all(line[17:20].strip() != "LIG" for line in written.splitlines() if line.startswith("ATOM"))
        assert written.count("\nATOM") + (1 if written.startswith("ATOM") else 0) == 8150


def test_real_example_complex_derives_receptor_matching_shipped_receptor():
    """
    Real, load-bearing proof: `examples/protein-ligand-basic/`'s own
    real `docked_complex.pdb` must derive a receptor whose ATOM lines
    are byte-identical to the shipped `receptor.pdb` -- the exact
    equivalence DD-075's own proposal confirmed by `diff` before any
    code was written.
    """

    from pathlib import Path

    examples_dir = Path(__file__).parent.parent.parent / "examples" / "protein-ligand-basic"
    complex_path = examples_dir / "docked_complex.pdb"
    shipped_receptor_path = examples_dir / "receptor.pdb"
    if not complex_path.exists() or not shipped_receptor_path.exists():
        pytest.skip("examples/protein-ligand-basic/ not available")

    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        output_path = Path(tmp) / "derived_receptor.pdb"
        derive_protein_only_receptor(complex_path, output_path)

        derived_atom_lines = [
            line for line in output_path.read_text().splitlines(keepends=True)
            if line[:6].strip() == "ATOM"
        ]
        shipped_atom_lines = [
            line for line in shipped_receptor_path.read_text().splitlines(keepends=True)
            if line[:6].strip() == "ATOM"
        ]
        assert derived_atom_lines == shipped_atom_lines


# ---------------------------------------------------------------------------
# DD-210: the non-metal half of the strip is reported, not silent
# ---------------------------------------------------------------------------

_HOLO_COMPLEX_LINES = [
    "ATOM      1  NE2 HIS A  94      -6.500  -1.000  15.000  1.00 16.19           N  \n",
    "ATOM      2  ND1 HIS A 119      -7.000  -2.000  15.500  1.00 16.19           N  \n",
    # A real cofactor, written as several atoms of one residue.
    "HETATM    3  FE  HEM A 401       0.000   0.000   0.000  1.00  0.00          FE  \n",
    "HETATM    4  NA  HEM A 401       1.000   0.000   0.000  1.00  0.00           N  \n",
    "HETATM    5  NB  HEM A 401       0.000   1.000   0.000  1.00  0.00           N  \n",
    # A force-field-supported ion: kept, and already reported by DD-111.
    "HETATM    6 ZN    ZN A 262      -6.757  -1.555  15.370  1.00  5.59          ZN  \n",
    # An ion Dock2MD does not model: stripped, and already reported by DD-111.
    "HETATM    7 MO    MO A 300      50.000  50.000  50.000  1.00  5.59          MO  \n",
    # Crystallographic waters.
    "HETATM    8  O   HOH A 501       9.000   9.000   9.000  1.00  0.00           O  \n",
    "HETATM    9  O   HOH A 502       9.500   9.500   9.500  1.00  0.00           O  \n",
    # A buffer/cryoprotectant component: neither water nor a named cofactor.
    "HETATM   10  C1  GOL A 601       4.000   4.000   4.000  1.00  0.00           C  \n",
    "END\n",
]


def test_scan_stripped_heteroatoms_classifies_cofactor_water_and_other():
    """DD-210: the strip that had no reporter now names what it removes, grouped by residue."""

    _, unsupported = scan_metal_ions(_HOLO_COMPLEX_LINES)
    stripped = scan_stripped_heteroatoms(_HOLO_COMPLEX_LINES, unsupported=unsupported)

    by_residue = {entry["residue"]: entry for entry in stripped}

    # The cofactor is the entry that matters: one residue, all three atoms.
    assert by_residue["HEM"]["classification"] == "cofactor"
    assert by_residue["HEM"]["atom_count"] == 3
    assert by_residue["HEM"]["resnum"] == "401"

    assert by_residue["HOH"]["classification"] == "water"
    assert by_residue["GOL"]["classification"] == "other"

    # ZN is kept, so it is not a strip.
    assert "ZN" not in by_residue
    # MO is stripped but already carries its own DD-111 warning -- excluded
    # here so one removal is not reported twice.
    assert "MO" not in by_residue


def test_scan_stripped_heteroatoms_excludes_the_detected_ligand():
    """The ligand is removed deliberately, not stripped incidentally -- it must not be reported as a loss."""

    lines = [
        "ATOM      1  N   MET A   1       5.561 -15.963  -8.933  1.00 16.19           N  \n",
        "HETATM    2  C1  LIG A 201       1.000   1.000   1.000  1.00  0.00           C  \n",
        "HETATM    3  O   HOH A 301       2.000   2.000   2.000  1.00  0.00           O  \n",
        "END\n",
    ]
    stripped = scan_stripped_heteroatoms(lines, "LIG")

    assert [entry["residue"] for entry in stripped] == ["HOH"]


def test_stripping_a_cofactor_emits_a_warning(tmp_path, caplog):
    """DD-210's whole point: before this, a heme vanished with no log line at all."""

    complex_path = tmp_path / "complex.pdb"
    complex_path.write_text("".join(_HOLO_COMPLEX_LINES), encoding="utf-8")

    with caplog.at_level(logging.WARNING, logger="dock2md.md_receptor_extraction"):
        derive_protein_only_receptor(complex_path, tmp_path / "receptor.pdb")

    warnings = " ".join(record.getMessage() for record in caplog.records)
    assert "HEM" in warnings
    assert "cofactor" in warnings.lower()
    # The behaviour itself is unchanged -- DD-210 closes the silence, not the strip.
    written = (tmp_path / "receptor.pdb").read_text(encoding="utf-8")
    assert "HEM" not in written
    assert "ZN" in written


def test_stripping_waters_alone_does_not_warn(tmp_path, caplog):
    """Waters are routine. Warning on every one of them would bury the entries that matter."""

    complex_path = tmp_path / "complex.pdb"
    complex_path.write_text(
        "ATOM      1  N   MET A   1       5.561 -15.963  -8.933  1.00 16.19           N  \n"
        "HETATM    2  O   HOH A 501       9.000   9.000   9.000  1.00  0.00           O  \n"
        "END\n",
        encoding="utf-8",
    )

    with caplog.at_level(logging.WARNING, logger="dock2md.md_receptor_extraction"):
        derive_protein_only_receptor(complex_path, tmp_path / "receptor.pdb")

    assert not [r for r in caplog.records if r.levelno >= logging.WARNING]


# ---------------------------------------------------------------------------
# DD-436: one protein conformer per atom, chosen before either engine reads
# ---------------------------------------------------------------------------


def _atom_line(serial, name, resname, chain, resnum, x, altloc=" ", occupancy="1.00", icode=" "):
    """
    A real PDB `ATOM` record with every field where the format puts it:
    atom name 13-16, altLoc 17, resName 18-20, chainID 22, resSeq 23-26,
    iCode 27. The fixtures above are hand-written strings; altloc
    position is the one thing these tests cannot afford to get wrong by
    eye, so they build their lines instead of typing them.
    """

    return (
        f"ATOM  {serial:>5d} {name:<4}{altloc}{resname:>3} {chain}{str(resnum):>4}{icode}   "
        f"{x:>8.3f}{0.0:>8.3f}{0.0:>8.3f}{occupancy:>6}{0.0:>6.2f}          \n"
    )


def _ba_complex_text():
    """
    A one-residue complex whose `CB` is listed B before A -- the order in
    which `gmx pdb2gmx` keeps A and OpenMM keeps B (the DD-436 finding,
    measured). x = 3.450 marks the first-listed conformer and x = 13.450
    the A one, the same 10 A separation the engine experiment used.
    """

    return (
        _atom_line(1, "N", "SER", "A", 1, 5.561)
        + _atom_line(2, "CA", "SER", "A", 1, 7.044)
        + _atom_line(3, "CB", "SER", "A", 1, 3.450, altloc="B", occupancy="0.60")
        + _atom_line(4, "CB", "SER", "A", 1, 13.450, altloc="A", occupancy="0.40")
        + "TER       5      SER A   1                                                      \n"
        + "HETATM    6  C1  LIG A 201       1.000   1.000   1.000  1.00  0.00           C  \n"
        + "END\n"
    )


def test_reduce_protein_altlocs_keeps_a_when_b_is_listed_first():
    """
    The measured pdb2gmx rule, on the one order the two engines diverge
    for: B before A keeps A. Occupancy plays no part -- a B at 0.60
    before an A at 0.40 still yields A (measured 2026-10-25).
    """

    fixture = _ba_complex_text().splitlines(keepends=True)
    assert fixture[2][16] == "B" and fixture[3][16] == "A", "the fixture's altLoc column"

    reduced, record = reduce_protein_altlocs(fixture)

    cb_lines = [line for line in reduced if line[12:16].strip() == "CB"]
    assert len(cb_lines) == 1
    assert cb_lines[0][16] == "A"
    assert float(cb_lines[0][30:38]) == 13.450
    # Everything that was never ambiguous is untouched, in order.
    assert [line[12:16].strip() for line in reduced if line.startswith("ATOM")] == ["N", "CA", "CB"]
    assert [line[:6].strip() for line in reduced] == ["ATOM", "ATOM", "ATOM", "TER", "HETATM", "END"]
    assert record is not None
    assert record["rule"] == "blank if present, else A, else first-listed"
    assert record["residues_reduced"] == 1
    assert record["atoms_reduced"] == 1
    residue = record["residues"][0]
    assert (residue["residue"], residue["chain"], residue["resnum"]) == ("SER", "A", "1")
    assert residue["atoms"] == [{"atom": "CB", "codes": ["B", "A"], "kept": "A"}]


def test_reduce_protein_altlocs_prefers_a_blank_altloc_over_a():
    """A blank code outranks A -- the case that corrected the rule's first wording."""

    lines = [
        _atom_line(1, "N", "SER", "A", 1, 5.561),
        _atom_line(2, "CB", "SER", "A", 1, 3.450, altloc=" ", occupancy="0.60"),
        _atom_line(3, "CB", "SER", "A", 1, 13.450, altloc="A", occupancy="0.40"),
    ]

    reduced, record = reduce_protein_altlocs(lines)

    cb_lines = [line for line in reduced if line[12:16].strip() == "CB"]
    assert len(cb_lines) == 1
    assert cb_lines[0][16] == " "
    assert record["residues"][0]["atoms"] == [
        {"atom": "CB", "codes": ["blank", "A"], "kept": "blank"},
    ]


def test_reduce_protein_altlocs_keeps_the_first_when_there_is_no_blank_or_a():
    """
    B and C only: both engines keep the first-listed line already, so the
    reduction keeps B and the residue survives. A B/C-only residue must
    never be dropped -- that was DD-432's false acceptance in reduction
    form.
    """

    lines = [
        _atom_line(1, "CB", "SER", "A", 1, 3.450, altloc="B"),
        _atom_line(2, "CB", "SER", "A", 1, 13.450, altloc="C"),
    ]

    reduced, record = reduce_protein_altlocs(lines)

    assert len(reduced) == 1
    assert reduced[0][16] == "B"
    assert record["residues"][0]["atoms"] == [{"atom": "CB", "codes": ["B", "C"], "kept": "B"}]


def test_reduce_protein_altlocs_groups_per_atom_not_per_residue():
    """
    One residue, one ambiguous atom: `CB` is reduced and `OG` -- a single
    line, nothing to choose between -- is left exactly as it was. A
    per-residue rule would drop `OG` or duplicate it.
    """

    lines = [
        _atom_line(1, "CB", "SER", "A", 1, 3.450, altloc="B"),
        _atom_line(2, "CB", "SER", "A", 1, 13.450, altloc="A"),
        _atom_line(3, "OG", "SER", "A", 1, 20.000),
    ]

    reduced, record = reduce_protein_altlocs(lines)

    assert [line[12:16].strip() for line in reduced] == ["CB", "OG"]
    assert float(reduced[1][30:38]) == 20.000
    assert record["atoms_reduced"] == 1


def test_reduce_protein_altlocs_separates_residues_sharing_a_number_by_insertion_code():
    """Residue 1 and residue 1A are different residues; each keeps its own conformer."""

    lines = [
        _atom_line(1, "CB", "SER", "A", 1, 3.450, altloc="B"),
        _atom_line(2, "CB", "SER", "A", 1, 13.450, altloc="A"),
        _atom_line(3, "CB", "SER", "A", 1, 30.450, altloc="B", icode="A"),
        _atom_line(4, "CB", "SER", "A", 1, 40.450, altloc="A", icode="A"),
    ]

    reduced, record = reduce_protein_altlocs(lines)

    assert len(reduced) == 2
    assert [float(line[30:38]) for line in reduced] == [13.450, 40.450]
    assert record["residues_reduced"] == 2
    assert [residue["resnum"] for residue in record["residues"]] == ["1", "1A"]


def test_reduce_protein_altlocs_leaves_hetatm_records_alone():
    """
    Scope: `ATOM` records only. The `HETATM` records this filter keeps are
    metal ions (DD-111), which carry no altlocs in any file this project
    has measured; touching them is outside the finding.
    """

    lines = [
        "HETATM    1 ZN    ZN A 301       3.450   0.000   0.000  1.00  0.00           ZN B\n"
        "HETATM    2 ZN    ZN A 301      13.450   0.000   0.000  1.00  0.00           ZN A\n",
    ]

    reduced, record = reduce_protein_altlocs(lines)

    assert reduced == lines
    assert record is None


def test_reduce_protein_altlocs_leaves_a_file_without_altlocs_untouched():
    """No atom carries more than one code: nothing to decide, no record."""

    lines = (
        _atom_line(1, "N", "SER", "A", 1, 5.561)
        + _atom_line(2, "CA", "SER", "A", 1, 7.044)
        + "END\n"
    ).splitlines(keepends=True)

    reduced, record = reduce_protein_altlocs(lines)

    assert reduced is lines
    assert record is None


def test_derive_protein_only_receptor_reduces_altlocs_and_records_them(tmp_path):
    """
    End to end through the real entry point: the written receptor carries
    the A conformer only, and the record handed back names what was
    reduced -- the fact the run manifest reports (DD-436).
    """

    complex_path = tmp_path / "complex.pdb"
    complex_path.write_text(_ba_complex_text())
    output_path = tmp_path / "receptor.pdb"
    altloc_record: dict = {}

    derive_protein_only_receptor(complex_path, output_path, altloc_record=altloc_record)

    written = output_path.read_text()
    cb_lines = [line for line in written.splitlines() if line[12:16].strip() == "CB"]
    assert len(cb_lines) == 1
    assert cb_lines[0][16] == "A"
    assert "LIG" not in written
    assert altloc_record["rule"] == "blank if present, else A, else first-listed"
    assert altloc_record["atoms_reduced"] == 1
    assert altloc_record["residues"][0]["atoms"] == [
        {"atom": "CB", "codes": ["B", "A"], "kept": "A"},
    ]


def test_derive_protein_only_receptor_leaves_altloc_record_empty_without_altlocs(tmp_path):
    """
    Absent means not recorded (DD-325/DD-329): a complex with no altlocs
    fills nothing, so the manifest key is simply never written.
    """

    complex_path = tmp_path / "complex.pdb"
    complex_path.write_text(
        _atom_line(1, "N", "SER", "A", 1, 5.561)
        + _atom_line(2, "CA", "SER", "A", 1, 7.044)
        + "END\n",
    )
    altloc_record: dict = {}

    derive_protein_only_receptor(complex_path, tmp_path / "receptor.pdb", altloc_record=altloc_record)

    assert altloc_record == {}


def test_derive_protein_only_receptor_altloc_reduction_is_logged(tmp_path, caplog):
    """The log names the residue, the codes and the conformer kept."""

    complex_path = tmp_path / "complex.pdb"
    complex_path.write_text(_ba_complex_text())

    with caplog.at_level(logging.INFO, logger="dock2md.md_receptor_extraction"):
        derive_protein_only_receptor(complex_path, tmp_path / "receptor.pdb")

    messages = " ".join(record.getMessage() for record in caplog.records)
    assert "SER A:1" in messages
    assert "B/A" in messages
    assert "keeping 'A'" in messages
