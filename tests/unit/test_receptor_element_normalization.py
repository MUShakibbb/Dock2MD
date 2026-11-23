"""
test_receptor_element_normalization.py

Unit tests for DD-093: filling in missing PDB element columns (cols
77-78) before Meeko receptor preparation, so an element-less
GROMACS-minimized receptor no longer crashes `mk_prepare_receptor`
with "Element '' not found".
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.docking_runner import ensure_pdb_has_elements, _infer_pdb_element


# ==========================================================
# Element inference rule
# ==========================================================


@pytest.mark.parametrize("atom_name,res_name,expected", [
    (" N  ", "GLU", "N"),      # backbone N
    (" CA ", "GLU", "C"),      # C-alpha -- NOT calcium, because residue is GLU
    (" CB ", "ALA", "C"),
    (" C  ", "GLU", "C"),
    (" O  ", "GLU", "O"),
    (" OD1", "ASP", "O"),
    (" ND1", "HIS", "N"),
    (" SG ", "CYS", "S"),
    (" HA ", "GLU", "H"),
    ("1HB ", "ALA", "H"),      # hydrogen with leading digit
    (" OG1", "THR", "O"),
])
def test_protein_atoms_take_first_letter(atom_name, res_name, expected):
    assert _infer_pdb_element(atom_name, res_name) == expected


@pytest.mark.parametrize("atom_name,res_name,expected", [
    ("CA  ", "CA", "Ca"),      # calcium ion: residue name IS the element
    ("ZN  ", "ZN", "Zn"),
    ("MG  ", "MG", "Mg"),
    ("NA  ", "NA", "Na"),
    ("CL  ", "CL", "Cl"),
    ("FE  ", "FE", "Fe"),
])
def test_monatomic_ions_resolve_two_letter_element(atom_name, res_name, expected):
    assert _infer_pdb_element(atom_name, res_name) == expected


def test_no_alpha_returns_blank():
    assert _infer_pdb_element("1234", "UNK") == ""


# ==========================================================
# Whole-file normalization
# ==========================================================

_ELEMENTLESS = (
    "ATOM      1  N   GLU A   4       2.535 -35.413  69.734  1.00 63.34\n"
    "ATOM      2  CA  GLU A   4       2.222 -35.210  68.299  1.00 69.93\n"
    "HETATM    3 ZN    ZN A 999       0.000   0.000   0.000  1.00  0.00\n"
    "END\n"
)

_WITH_ELEMENTS = (
    "ATOM      1  N   GLU A   4       2.535 -35.413  69.734  1.00 63.34           N\n"
    "ATOM      2  CA  GLU A   4       2.222 -35.210  68.299  1.00 69.93           C\n"
    "END\n"
)


def test_elementless_pdb_is_normalized(tmp_path):
    src = tmp_path / "rec.pdb"
    src.write_text(_ELEMENTLESS)
    work = tmp_path / "work"
    work.mkdir()

    out = ensure_pdb_has_elements(src, work)

    assert out != src  # a normalized copy was written
    lines = [ln for ln in out.read_text().splitlines() if ln.startswith(("ATOM", "HETATM"))]
    # element right-justified in cols 77-78
    assert lines[0][76:78] == " N"
    assert lines[1][76:78] == " C"   # C-alpha stays carbon
    assert lines[2][76:78] == "Zn"   # zinc ion
    # cols 1-76 preserved verbatim
    assert lines[0][:76] == _ELEMENTLESS.splitlines()[0][:76].ljust(76)


def test_pdb_with_elements_returned_unchanged(tmp_path):
    src = tmp_path / "rec.pdb"
    src.write_text(_WITH_ELEMENTS)
    work = tmp_path / "work"
    work.mkdir()

    out = ensure_pdb_has_elements(src, work)

    assert out == src  # zero-cost: no rewrite when already complete


def test_non_coordinate_records_pass_through(tmp_path):
    src = tmp_path / "rec.pdb"
    src.write_text("REMARK  hello\n" + _ELEMENTLESS)
    work = tmp_path / "work"
    work.mkdir()

    out = ensure_pdb_has_elements(src, work)

    assert "REMARK  hello" in out.read_text()


# ==========================================================
# DD-174 follow-up: BuildEngine's own receptor loading
# ==========================================================
# `ensure_pdb_has_elements` above was already correct and already
# tested -- it just was never called before `build`'s own receptor
# parse, which made a real CHARMM-GUI `step1_pdbreader.pdb` (blank
# element column, confirmed directly) fail `AtomValidator`'s "Missing
# element" check on every atom. These tests exercise that wiring, not
# `ensure_pdb_has_elements` itself again.


def _pdb_atom_line(serial, name, resname, chain, resseq, x, y, z, element="  "):
    line = list(" " * 80)
    line[0:6] = "ATOM  "
    line[6:11] = f"{serial:>5}"
    line[12:16] = f"{name:<4}"
    line[17:20] = f"{resname:>3}"
    line[21] = chain
    line[22:26] = f"{resseq:>4}"
    line[30:38] = f"{x:>8.3f}"
    line[38:46] = f"{y:>8.3f}"
    line[46:54] = f"{z:>8.3f}"
    line[54:60] = f"{1.00:>6.2f}"
    line[60:66] = f"{0.00:>6.2f}"
    line[76:78] = f"{element:>2}"
    return "".join(line)


# A minimal, real-shaped 2-residue elementless receptor -- element
# columns (77-78) deliberately blank, exactly the real CHARMM-GUI
# `step1_pdbreader.pdb` gap this fix addresses. Positioned near the
# toy ligand fixture's own coordinates (tests/fixtures/pdbqt_reference/
# toy_ligand_out.pdbqt) so the reconstruction is a real, nearby pose,
# not a coincidence-free complex.
_ELEMENTLESS_RECEPTOR = "\n".join([
    _pdb_atom_line(1, "N", "ALA", "A", 1, 0.000, 0.000, 0.000),
    _pdb_atom_line(2, "CA", "ALA", "A", 1, 1.458, 0.000, 0.000),
    _pdb_atom_line(3, "C", "ALA", "A", 1, 2.000, 1.400, 0.000),
    _pdb_atom_line(4, "O", "ALA", "A", 1, 1.300, 2.400, 0.000),
    _pdb_atom_line(5, "CB", "ALA", "A", 1, 2.000, -1.200, 0.900),
    "TER",
    "END",
]) + "\n"


@pytest.fixture
def toy_ligand_pdbqt():
    return Path(__file__).parent.parent / "fixtures" / "pdbqt_reference" / "toy_ligand_out.pdbqt"


def test_build_engine_reads_an_elementless_receptor(tmp_path, toy_ligand_pdbqt):
    """
    The real bug this fixes: `dock2md build -r <elementless.pdb> -d
    <docking.pdbqt>` previously failed `AtomValidator`'s "Missing
    element" check on every receptor atom -- confirmed directly against
    a real CHARMM-GUI `step1_pdbreader.pdb` during DD-174. `BuildEngine`
    must now succeed, and the written complex must carry real elements.
    """

    from dock2md.engine import BuildEngine
    from dock2md.utils import BuildConfig, BuildMode

    receptor = tmp_path / "receptor.pdb"
    receptor.write_text(_ELEMENTLESS_RECEPTOR)
    output_dir = tmp_path / "output"

    results = BuildEngine(BuildConfig(
        receptor=receptor, docking=toy_ligand_pdbqt, output_directory=output_dir,
        poses="1", mode=BuildMode.VISUALIZATION, engine="vina", quiet=True,
    )).run()

    assert len(results) == 1
    complex_text = results[0].output_file.read_text()
    protein_lines = [ln for ln in complex_text.splitlines() if ln.startswith("ATOM") and " ALA " in ln]
    assert protein_lines, "receptor atoms missing from the reconstructed complex"
    assert all(ln[76:78].strip() for ln in protein_lines), "every receptor atom must carry a real element"
    # Normalization wrote a real, separate file rather than mutating the input in place.
    assert receptor.read_text() == _ELEMENTLESS_RECEPTOR


def test_build_engine_leaves_a_receptor_with_elements_untouched(tmp_path, toy_ligand_pdbqt):
    """Zero-cost path: a receptor that already carries every element is never rewritten."""

    from dock2md.engine import BuildEngine
    from dock2md.utils import BuildConfig, BuildMode

    lines = _ELEMENTLESS_RECEPTOR.splitlines()
    with_elements = []
    for line in lines:
        if line.startswith("ATOM"):
            name = line[12:16].strip()
            element = "".join(c for c in name if c.isalpha())[:1]
            line = list(line)
            line[76:78] = f"{element:>2}"
            line = "".join(line)
        with_elements.append(line)
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("\n".join(with_elements) + "\n")
    output_dir = tmp_path / "output"

    results = BuildEngine(BuildConfig(
        receptor=receptor, docking=toy_ligand_pdbqt, output_directory=output_dir,
        poses="1", mode=BuildMode.VISUALIZATION, engine="vina", quiet=True,
    )).run()

    assert len(results) == 1
    # No "<stem>_elements.pdb" normalized copy should exist -- the
    # original, already-complete receptor was used directly.
    assert not (output_dir / "receptor_elements.pdb").exists()
