"""
test_writer.py

Unit coverage for `sanitize_identifier_for_filesystem` (DD-058F2/
DD-058H, shared by `_retention_subdir`'s directory-side sharding and
`ComplexWriter.write`'s own filename construction) and the real bug
DD-058H fixes: `ComplexWriter.write` previously built its output
filename from the RAW, unsanitized identifier, which could silently
create unintended nested directories (an identifier containing `/`)
or push a path past Windows' `MAX_PATH` (an unbounded-length
identifier) -- see tests/integration/test_run_engine_retention_real.py for
this project's convention of pairing unit coverage with a real
end-to-end proof where one exists.
"""

from __future__ import annotations

from pathlib import Path

from dock2md.models import Atom, Ligand, Protein
from dock2md.writer import ComplexWriter, PDBWriter, sanitize_identifier_for_filesystem


# ---------- sanitize_identifier_for_filesystem ----------


def test_sanitize_replaces_spaces_and_parens():
    assert sanitize_identifier_for_filesystem("My Ligand (1)") == "my_ligand_1"


def test_sanitize_replaces_slashes_and_reserved_windows_characters():
    result = sanitize_identifier_for_filesystem('lig/1\\2:3*4?5"6<7>8|9')
    assert "/" not in result and "\\" not in result
    assert all(c not in result for c in ':*?"<>|')


def test_sanitize_lowercases():
    assert sanitize_identifier_for_filesystem("CMPD1") == "cmpd1"


def test_sanitize_collapses_consecutive_unsafe_characters_into_one_underscore():
    # Hyphens are already filesystem-safe and left untouched; runs of
    # UNSAFE characters (here, three spaces) collapse to one underscore.
    assert sanitize_identifier_for_filesystem("a   b---c") == "a_b---c"


def test_sanitize_strips_leading_trailing_underscores():
    result = sanitize_identifier_for_filesystem("  cmpd1  ")
    assert not result.startswith("_")
    assert not result.endswith("_")


def test_sanitize_falls_back_to_placeholder_for_all_punctuation():
    assert sanitize_identifier_for_filesystem("***???") == "compound"


def test_sanitize_bounds_length():
    result = sanitize_identifier_for_filesystem("a" * 500)
    assert len(result) <= 80


def test_sanitize_preserves_already_safe_identifiers():
    assert sanitize_identifier_for_filesystem("cmpd_1-abc") == "cmpd_1-abc"


# ---------- lowercase=False (DD-185) ----------
#
# Meeko/docking-runner filenames round-trip back into
# CompoundIdentity.from_docking_filename's documented case-preservation
# promise -- lowercase=True (the default) is correct everywhere else
# (e.g. ComplexWriter's human-facing output, nothing re-parses it for
# identity).


def test_sanitize_lowercase_false_preserves_case():
    assert sanitize_identifier_for_filesystem("REFLIG", lowercase=False) == "REFLIG"


def test_sanitize_lowercase_false_still_strips_unsafe_characters():
    result = sanitize_identifier_for_filesystem("My Ligand (1)", lowercase=False)
    assert result == "My_Ligand_1"


def test_sanitize_lowercase_true_is_still_the_default():
    # DD-185 must not change any existing caller's behavior.
    assert sanitize_identifier_for_filesystem("REFLIG") == "reflig"


# ---------- ComplexWriter.write filename sanitization (the real DD-058H fix) ----------


def _protein():
    return Protein(
        filename="r.pdb",
        atoms=[Atom(index=1, name="CA", element="C", residue_name="ALA",
                    residue_index=1, chain_id="A", x=0.0, y=0.0, z=0.0)],
        pdb_lines=[], chain_ids=["A"], segment_count=1,
    )


def _ligand():
    return Ligand(
        filename="l.sdf", name="LIG", rdkit_mol=None,
        atoms=[Atom(index=1, name="C1", element="C", residue_name="LIG",
                    residue_index=1, chain_id="A", x=1.0, y=1.0, z=1.0,
                    record_type="HETATM")],
        bonds=[],
    )


def test_complex_writer_sanitizes_slash_in_identifier_does_not_create_nested_directory(tmp_path):
    """
    The real bug DD-058G's audit reproduced: an identifier containing
    `/` (e.g. a mismapped SMILES fragment like "C/C=C/Cl") previously
    created unintended nested subdirectories silently. The sanitized
    identifier must land as a single file directly inside
    output_directory, never creating a "C" subdirectory.
    """

    writer = ComplexWriter(tmp_path, overwrite=True)
    result = writer.write(protein=_protein(), ligand=_ligand(), identifier="C/C=C/Cl", pose=1)

    assert result.output_file.parent == tmp_path
    assert not (tmp_path / "C").exists()
    assert result.output_file.exists()


def test_complex_writer_bounds_filename_length_from_identifier(tmp_path):
    """A pathological, very long identifier must not produce an unbounded filename."""

    writer = ComplexWriter(tmp_path, overwrite=True)
    result = writer.write(protein=_protein(), ligand=_ligand(), identifier="x" * 500, pose=1)

    assert len(result.output_file.name) < 150  # 80-char cap + "_pose1_complex.pdb"
    assert result.output_file.exists()


def test_complex_writer_preserves_normal_identifier_filename_shape(tmp_path):
    """The common case -- a plain alphanumeric identifier -- is unaffected apart from lowercasing."""

    writer = ComplexWriter(tmp_path, overwrite=True)
    result = writer.write(protein=_protein(), ligand=_ligand(), identifier="CMPD1", pose=1)

    assert result.output_file.name == "cmpd1_pose1_complex.pdb"


# ---------- PDB byte format: LF on every platform ----------


def test_pdb_output_is_lf_terminated_on_every_platform(tmp_path):
    #
    # PDB is a fixed-column, LF-terminated format and the reconstruction
    # fixtures are byte-level (MD5) contracts, so the bytes on disk must
    # not depend on the platform: Windows text mode would otherwise
    # translate every "\n" into "\r\n".
    #
    writer = PDBWriter()
    writer.add_original_protein(_protein())
    out = tmp_path / "complex.pdb"
    writer.write(out)
    raw = out.read_bytes()
    assert b"\r" not in raw
    assert raw.endswith(b"\n") and not raw.endswith(b"\n\n")
    assert raw.splitlines()[-1].strip() == b"END"
