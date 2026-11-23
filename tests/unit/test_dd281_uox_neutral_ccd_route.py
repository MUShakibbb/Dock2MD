"""
DD-281: a current-software route to UOX's neutral 8-azaxanthine state that does not depend on Open Babel.

The UOX campaign's neutral comparator was produced by `obabel -p 7.4` under Open Babel 3.2.1, and the Open Babel
build the environment files declare returns a +1 species from that command (EV-UOX-007 addendum). This route takes
the chemistry from the wwPDB CCD ideal for `AZA` -- the species the pre-registration (§3) names -- and the pose from
the crystal coordinates, through `dock2md reconstruct-ligand`. Nothing is perceived from geometry.

These tests pin that the route rebuilds the SAME CHEMICAL SPECIES as the preserved production input (isomorphic
including hydrogens, net 0, hydrogens on N1/N3/N9, heavy atoms on the crystal coordinates), and that it uses no
Open Babel. They do not claim the historical trajectories were produced this way, and they do not claim
byte-identity: hydrogen positions are placed by a different tool.
"""

from __future__ import annotations

import math
import subprocess
import sys
from pathlib import Path

import pytest

Chem = pytest.importorskip("rdkit.Chem")

REPO = Path(__file__).resolve().parents[2]
COMPLEX = REPO / "experiments/UOX_4N3M/receptor_observed_protonation/complex_neutral.pdb"
CCD_AZA = REPO / "tests/fixtures/uox_aza_ccd/AZA_ideal.sdf"
PRODUCTION_NEUTRAL = (REPO / "experiments/UOX_4N3M/provenance/production_inputs/"
                      "02_arm2_conventional_neutral_r1/reference_ligand.sdf")
AZA_INCHIKEY = "KVGVQTOQSNJTJI-UHFFFAOYSA-N"


def _crystal_pose_complex(tmp_path: Path) -> tuple[Path, list[str]]:
    """The production arm-2 complex with the ligand's hydrogens removed: the crystal pose only."""
    lines, heavy_names = [], []
    for line in COMPLEX.read_text(encoding="utf-8").splitlines(True):
        if line.startswith("HETATM") and line[17:20] == "AZ0":
            if line[76:78].strip() == "H":
                continue
            heavy_names.append(line[12:16].strip())
        lines.append(line)
    path = tmp_path / "complex_crystal_pose.pdb"
    path.write_text("".join(lines), encoding="utf-8")
    return path, heavy_names


@pytest.fixture(scope="module")
def rebuilt(tmp_path_factory):
    tmp_path = tmp_path_factory.mktemp("dd281")
    complex_path, heavy_names = _crystal_pose_complex(tmp_path)
    out = tmp_path / "neutral_from_ccd.sdf"
    result = subprocess.run(
        [sys.executable, "-m", "dock2md", "reconstruct-ligand",
         "-c", str(complex_path), "-l", str(CCD_AZA), "-o", str(out), "--ligand-resname", "AZ0"],
        capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr[-2000:]
    return Chem.MolFromMolFile(str(out), removeHs=False), heavy_names, result.stdout


def _h_parents(mol) -> list[int]:
    return sorted(n.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "H" for n in a.GetNeighbors())


def test_the_ccd_reference_is_the_preregistered_neutral_species():
    ccd = Chem.MolFromMolFile(str(CCD_AZA), removeHs=False)
    assert Chem.MolToInchiKey(ccd) == AZA_INCHIKEY
    assert Chem.GetFormalCharge(ccd) == 0
    assert ccd.GetNumAtoms() == 14


def test_route_rebuilds_neutral_aza_with_h_on_n1_n3_n9(rebuilt):
    mol, heavy_names, _ = rebuilt
    assert mol.GetNumAtoms() == 14
    assert Chem.GetFormalCharge(mol) == 0
    assert Chem.MolToInchiKey(mol) == AZA_INCHIKEY
    # heavy atoms keep the complex's order, so each H parent maps to a crystal atom name
    assert sorted(heavy_names[i] for i in _h_parents(mol)) == ["N1", "N3", "N9"]


def test_route_matches_the_preserved_production_species(rebuilt):
    mol, _, _ = rebuilt
    production = Chem.MolFromMolFile(str(PRODUCTION_NEUTRAL), removeHs=False)
    # same species, hydrogens included -- not byte-identity
    assert production.HasSubstructMatch(mol) and mol.HasSubstructMatch(production)
    assert _h_parents(production) == _h_parents(mol)
    heavy_p, heavy_r = Chem.RemoveHs(production), Chem.RemoveHs(mol)
    match = heavy_r.GetSubstructMatch(heavy_p)
    assert len(match) == 11
    deviation = max(
        math.dist(heavy_p.GetConformer().GetAtomPosition(i), heavy_r.GetConformer().GetAtomPosition(j))
        for i, j in enumerate(match)
    )
    assert deviation < 1e-3  # the crystal coordinates, unchanged


def test_route_uses_no_open_babel(rebuilt):
    _, _, stdout = rebuilt
    assert "Dependencies used" in stdout
    assert "Open Babel" not in stdout
