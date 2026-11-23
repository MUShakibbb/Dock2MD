"""
test_pdb_ligand_source.py

Integration tests for DD-094: a small-molecule PDB ligand is accepted as
a `--ligands` input, with bond orders/aromaticity perceived from the real
geometry via Open Babel (real binary required) and identity taken from
the filename.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.ligand_preparer import (
    LigandPreparer,
    discover_ligand_candidates,
    load_pdb_ligand_source,
)

# Ethanol, heavy atoms only with CONECT connectivity -- obabel perceives
# the single C-C / C-O bonds and adds hydrogens, recovering CCO.
_ETHANOL_PDB = """\
HETATM    1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00           C
HETATM    2  C2  LIG A   1       1.520   0.000   0.000  1.00  0.00           C
HETATM    3  O1  LIG A   1       2.030   1.320   0.000  1.00  0.00           O
CONECT    1    2
CONECT    2    1    3
CONECT    3    2
END
"""


@pytest.fixture
def ethanol_pdb(tmp_path) -> Path:
    p = tmp_path / "ethanol_ligand.pdb"
    p.write_text(_ETHANOL_PDB)
    return p


def test_pdb_ligand_loads_with_filename_identity(ethanol_pdb, real_obabel_bin):
    if real_obabel_bin is None:
        pytest.skip("real obabel binary not available")

    candidates = load_pdb_ligand_source(ethanol_pdb)

    assert len(candidates) == 1
    candidate = candidates[0]
    assert candidate.identifier == "ethanol_ligand"   # filename stem, not obabel's path title
    assert candidate.id_source == "filename_stem"
    assert candidate.original_format == "pdb"
    assert candidate.source_table_path == ethanol_pdb
    assert candidate.sdf_block is not None


def test_pdb_ligand_chemistry_is_perceived(ethanol_pdb, real_obabel_bin):
    if real_obabel_bin is None:
        pytest.skip("real obabel binary not available")

    candidate = load_pdb_ligand_source(ethanol_pdb)[0]
    prepared = LigandPreparer().prepare(candidate)

    # Two carbons + one oxygen, correctly bonded.
    assert prepared.provenance.canonical_smiles == "CCO"


def test_pdb_dispatched_by_discover(ethanol_pdb, real_obabel_bin):
    if real_obabel_bin is None:
        pytest.skip("real obabel binary not available")

    candidates = discover_ligand_candidates(ethanol_pdb)
    assert len(candidates) == 1
    assert candidates[0].original_format == "pdb"


def test_pdb_ligand_prepares_with_explicit_hydrogens(ethanol_pdb, real_obabel_bin):
    """Regression: the obabel conversion adds explicit Hs (`-h`), without
    which Meeko ligand prep later rejects the SDF ('Need explicit Hs')."""
    if real_obabel_bin is None:
        pytest.skip("real obabel binary not available")

    candidate = load_pdb_ligand_source(ethanol_pdb)[0]
    assert candidate.sdf_block is not None
    # The written mol block carries hydrogens (H atoms in the atom block).
    assert " H " in candidate.sdf_block or "\nH " in candidate.sdf_block
