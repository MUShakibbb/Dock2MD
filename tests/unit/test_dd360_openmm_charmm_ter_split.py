"""
DD-360: on the CHARMM-GUI OpenMM route (`prepare_charmm`), DD-303's `TER` remedy must actually work.

Before DD-360 a `TER`-split CHARMM-GUI receptor passed the gap check and then failed in `addHydrogens`
("PRO 258 ... missing 1 C atom. Is the chain missing a terminal capping group?", DN-033 finding 1), because
this route never added the terminal oxygen DD-299 adds on the apo and complex routes. The refusal it raised
also blamed "amber14" on a CHARMM36 route.

The coordinates below are heavy atoms of the real CHARMM-GUI job `charmm-gui-8471736604` (4EY7, chain P),
copied so the test runs in CI without the untracked job: ARG 493-ASP 494 (the residue before 4EY7's second
gap), PRO 498-GLN 499 (the residue after it) and SER 541-ALA 542, the chain's real end, which CHARMM-GUI
itself patched (CTER, written as OT1/OT2). The first two fragments end without a terminal oxygen, as a
fragment cut at a gap does.
"""

from __future__ import annotations

import pytest

pytest.importorskip("openmm")
pytest.importorskip("openmmforcefields")

from openmm import CustomNonbondedForce, NonbondedForce, app  # noqa: E402
from openmm import unit  # noqa: E402

from dock2md.exceptions import PreparationError  # noqa: E402
from dock2md.openmm_backend import _prepare_charmm_receptor  # noqa: E402

_ATOMS = """\
ATOM   7377  N   ARG P 493      23.935 -55.230  35.256  1.00  0.00           N
ATOM   7379  CA  ARG P 493      23.926 -56.318  34.251  1.00  0.00           C
ATOM   7381  CB  ARG P 493      25.184 -56.269  33.370  1.00  0.00           C
ATOM   7384  CG  ARG P 493      25.695 -54.844  33.122  1.00  0.00           C
ATOM   7387  CD  ARG P 493      26.675 -54.779  31.961  1.00  0.00           C
ATOM   7390  NE  ARG P 493      25.909 -54.715  30.706  1.00  0.00           N
ATOM   7392  CZ  ARG P 493      26.443 -54.711  29.484  1.00  0.00           C
ATOM   7393  NH1 ARG P 493      27.756 -54.795  29.317  1.00  0.00           N
ATOM   7396  NH2 ARG P 493      25.673 -54.601  28.411  1.00  0.00           N
ATOM   7399  C   ARG P 493      23.834 -57.709  34.901  1.00  0.00           C
ATOM   7400  O   ARG P 493      24.384 -57.951  35.972  1.00  0.00           O
ATOM   7401  N   ASP P 494      23.141 -58.609  34.203  1.00  0.00           N
ATOM   7403  CA  ASP P 494      22.844 -59.982  34.679  1.00  0.00           C
ATOM   7405  CB  ASP P 494      21.872 -59.899  35.872  1.00  0.00           C
ATOM   7408  CG  ASP P 494      21.522 -61.253  36.502  1.00  0.00           C
ATOM   7409  OD1 ASP P 494      22.332 -62.190  36.336  1.00  0.00           O
ATOM   7410  OD2 ASP P 494      20.413 -61.336  37.068  1.00  0.00           O
ATOM   7411  C   ASP P 494      22.232 -60.853  33.566  1.00  0.00           C
ATOM   7412  O   ASP P 494      22.671 -62.010  33.411  1.00  0.00           O
{after_494}
ATOM   7413  N   PRO P 498      19.092 -59.462  31.312  1.00  0.00           N
ATOM   7414  CD  PRO P 498      18.018 -60.419  31.611  1.00  0.00           C
ATOM   7417  CA  PRO P 498      19.043 -59.005  29.915  1.00  0.00           C
ATOM   7419  CB  PRO P 498      17.840 -59.730  29.307  1.00  0.00           C
ATOM   7422  CG  PRO P 498      17.608 -60.928  30.230  1.00  0.00           C
ATOM   7425  C   PRO P 498      18.780 -57.494  29.944  1.00  0.00           C
ATOM   7426  O   PRO P 498      17.945 -57.017  30.709  1.00  0.00           O
ATOM   7427  N   GLN P 499      19.533 -56.752  29.138  1.00  0.00           N
ATOM   7429  CA  GLN P 499      19.434 -55.277  29.131  1.00  0.00           C
ATOM   7431  CB  GLN P 499      20.785 -54.649  28.764  1.00  0.00           C
ATOM   7434  CG  GLN P 499      21.889 -54.946  29.790  1.00  0.00           C
ATOM   7437  CD  GLN P 499      21.569 -54.416  31.193  1.00  0.00           C
ATOM   7438  OE1 GLN P 499      21.729 -53.247  31.500  1.00  0.00           O
ATOM   7439  NE2 GLN P 499      21.130 -55.294  32.071  1.00  0.00           N
ATOM   7442  C   GLN P 499      18.314 -54.719  28.241  1.00  0.00           C
ATOM   7443  O   GLN P 499      18.014 -55.250  27.173  1.00  0.00           O
TER
ATOM   8129  N   SER P 541      -3.901 -34.586   2.698  1.00  0.00           N
ATOM   8131  CA  SER P 541      -3.426 -33.321   2.095  1.00  0.00           C
ATOM   8133  CB  SER P 541      -1.914 -33.179   2.277  1.00  0.00           C
ATOM   8136  OG  SER P 541      -1.582 -33.242   3.667  1.00  0.00           O
ATOM   8138  C   SER P 541      -3.766 -33.162   0.603  1.00  0.00           C
ATOM   8139  O   SER P 541      -3.444 -32.145  -0.010  1.00  0.00           O
ATOM   8140  N   ALA P 542      -4.357 -34.198   0.015  1.00  0.00           N
ATOM   8142  CA  ALA P 542      -4.792 -34.176  -1.392  1.00  0.00           C
ATOM   8144  CB  ALA P 542      -3.903 -35.151  -2.179  1.00  0.00           C
ATOM   8148  C   ALA P 542      -6.299 -34.473  -1.526  1.00  0.00           C
ATOM   8149  OT1 ALA P 542      -6.955 -34.690  -0.472  1.00  0.00           O
ATOM   8150  OT2 ALA P 542      -6.799 -34.484  -2.682  1.00  0.00           O
TER
END
"""


@pytest.fixture(scope="module")
def charmm36():
    # `prepare_charmm` loads `charmm/charmm36.xml` (protein + CGenFF + water/ions); its protein templates and
    # terminal patches are the ones in `charmm36_protein.xml`, from the same openmmforcefields conversion.
    # The full file makes these tests take 98 s instead of 2 s (patch matching over every CGenFF residue);
    # all three pass with either file (checked 2026-10-11, openmmforcefields 0.16.0). The real-job test in
    # `tests/integration/test_openmm_backend.py` goes through `prepare_charmm` and so uses the full file.
    return app.ForceField("charmm/charmm36_protein.xml")


def _modeller(tmp_path, *, split_at_gap: bool, drop: tuple[str, str] | None = None) -> app.Modeller:
    lines = _ATOMS.replace("{after_494}\n", "TER\n" if split_at_gap else "").splitlines()
    if drop is not None:
        resid, name = drop
        lines = [ln for ln in lines if not (ln.startswith("ATOM") and ln[22:26].strip() == resid
                                            and ln[12:16].strip() == name)]
    path = tmp_path / "fragments.pdb"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    pdb = app.PDBFile(str(path))
    return app.Modeller(pdb.topology, pdb.positions)


def _per_atom_parameters(modeller: app.Modeller, forcefield: app.ForceField):
    """(atom, charge, Lennard-Jones type) per atom. CHARMM36 puts LJ in a CustomNonbondedForce (NBFIX), with
    one per-particle type index; the NonbondedForce carries the charges."""

    system = forcefield.createSystem(modeller.topology, nonbondedMethod=app.NoCutoff, constraints=None)
    nonbonded = next(f for f in system.getForces() if isinstance(f, NonbondedForce))
    lj = next(f for f in system.getForces() if isinstance(f, CustomNonbondedForce))
    out = []
    for atom in modeller.topology.atoms():
        charge = nonbonded.getParticleParameters(atom.index)[0].value_in_unit(unit.elementary_charge)
        out.append((atom, charge, tuple(lj.getParticleParameters(atom.index))))
    return out


def test_ter_split_fragments_prepare_with_charmm36_charged_termini(tmp_path, charmm36):
    """Fails before DD-360 with "ASP 494 (chain P) does not match any residue template ... missing 1 C atom"."""

    modeller = _modeller(tmp_path, split_at_gap=True)
    caps = _prepare_charmm_receptor(modeller, charmm36)

    # Only the two fragment ends cut at a gap are capped; CHARMM-GUI's own patched end (OT1/OT2) is left alone.
    assert [(c["chain"], c["resname"], c["resid"]) for c in caps] == [("P", "ASP", "494"), ("P", "GLN", "499")]

    params = _per_atom_parameters(modeller, charmm36)
    net = {}
    for atom, charge, _ in params:
        key = f"{atom.residue.name}{atom.residue.id}"
        net[key] = net.get(key, 0.0) + charge
    # NTER/PROP add +1 at each fragment start, CTER adds -1 at each fragment end: what CHARMM-GUI's default
    # "first NTER last CTER" gives a segment, and what pdb2gmx gives the same TER-split job on GROMACS (DD-316).
    assert net == pytest.approx({
        "ARG493": 2.0, "ASP494": -2.0, "PRO498": 1.0, "GLN499": -1.0, "SER541": 1.0, "ALA542": -1.0,
    }, abs=1e-6)

    def terminal_carboxylate(resid):
        atoms = {a.name: (q, lj) for a, q, lj in params if a.residue.id == resid}
        return [atoms["C"]] + sorted([atoms["O"], atoms["OXT"]])

    # The added terminus is parameterised exactly as CHARMM-GUI's own C-terminus in the same job: same
    # charges and Lennard-Jones types on C and both oxygens (CTER: C +0.34, OT1/OT2 -0.67).
    reference = terminal_carboxylate("542")
    for resid in ("494", "499"):
        added = terminal_carboxylate(resid)
        assert [lj for _, lj in added] == [lj for _, lj in reference]
        assert [q for q, _ in added] == pytest.approx([q for q, _ in reference])
    assert [q for q, _ in reference] == pytest.approx([0.34, -0.67, -0.67])
    # ...and differently from a mid-chain backbone carbonyl (so the assertion above can fail).
    mid_chain = {a.name: q for a, q, _ in params if a.residue.id == "493"}
    assert mid_chain["C"] != pytest.approx(0.34)


def test_a_gap_without_ter_is_still_refused_and_the_note_names_the_file_this_route_reads(tmp_path, charmm36):
    modeller = _modeller(tmp_path, split_at_gap=False)
    with pytest.raises(PreparationError) as excinfo:
        _prepare_charmm_receptor(modeller, charmm36)

    message = str(excinfo.value)
    assert "chain P ASP 494 -> PRO 498 (4.1 A)" in message
    assert "step1_pdbreader.pdb" in message
    assert "amber14" not in message


def test_a_template_failure_on_the_charmm_route_names_charmm36_not_amber14(tmp_path, charmm36):
    """Before DD-360 the message said the residue was one "amber14 does not define" on this CHARMM36 route."""

    modeller = _modeller(tmp_path, split_at_gap=True, drop=("499", "NE2"))
    with pytest.raises(PreparationError) as excinfo:
        _prepare_charmm_receptor(modeller, charmm36)

    message = str(excinfo.value)
    assert "GLN 499 (chain P)" in message
    assert "CHARMM36" in message
    assert "amber14" not in message
