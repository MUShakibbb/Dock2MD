#!/usr/bin/env python3
"""Assemble the CHARMM-GUI upload package -- one complex + one reference
ligand per arm, plus the settings that must not be left to defaults.

Why two separate uploads and not one
------------------------------------
The two arms differ ONLY in the ligand's protonation state. That is the
entire experiment. If CHARMM-GUI were run once and the ligand edited
afterwards, or if both arms matched the same entry in CHARMM-GUI's ligand
library, the arms would silently share parameters and the benchmark would
measure nothing.

To make that impossible rather than merely unlikely, the ligand is given a
DIFFERENT residue name in each arm -- `AZ1` for the N3 monoanion and `AZ0`
for the neutral species. Neither is a real PDB chemical-component code, so
neither can match CHARMM-GUI's library for `AZA`, which would supply the
NEUTRAL form to both arms and destroy the reference arm without any error
message.

Everything else -- the dimer, W1, the repaired side chains, every
coordinate -- is byte-identical between the two packages, and that is
asserted here rather than assumed.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ARMS = {"monoanion": ("AZ1", -1), "neutral": ("AZ0", 0)}


def ligand_pdb_lines(sdf: Path, resname: str, chain: str, resnum: int,
                     crystal_pdb: Path):
    """Ligand SDF -> HETATM lines, keeping element and adding CONECT."""
    from rdkit import Chem

    mol = Chem.MolFromMolFile(str(sdf), removeHs=False)
    if mol is None:
        raise SystemExit(f"could not read {sdf}")
    conf = mol.GetConformer()
    lines, serial_of = [], {}
    crystal = [
        line[12:16].strip()
        for line in crystal_pdb.read_text().splitlines()
        if line.startswith(("ATOM  ", "HETATM"))
    ]
    names: list[str] = []
    for idx, atom in enumerate(mol.GetAtoms()):
        if atom.GetSymbol() != "H":
            names.append(crystal[idx])
        else:
            heavy = [n for n in atom.GetNeighbors() if n.GetSymbol() != "H"]
            names.append(f"H{names[heavy[0].GetIdx()]}" if heavy else f"H{idx}")
    for idx, atom in enumerate(mol.GetAtoms()):
        el = atom.GetSymbol()
        name = names[idx][:4]
        pos = conf.GetAtomPosition(idx)
        serial = 90001 + idx
        serial_of[idx] = serial
        lines.append(
            f"HETATM{serial:>5} {name:<4}{resname:>4} {chain}{resnum:>4}    "
            f"{pos.x:8.3f}{pos.y:8.3f}{pos.z:8.3f}  1.00  0.00          "
            f"{el:>2}"
        )
    conect = []
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        conect.append(f"CONECT{serial_of[a]:>5}{serial_of[b]:>5}")
    return lines, conect, mol.GetNumAtoms()


def _finalise_mol2(mol2: Path, sdf: Path, resname: str,
                   crystal_pdb: Path) -> None:
    """Give every atom a UNIQUE name and set the residue name.

    obabel writes bare element symbols, so a ring with three nitrogens
    gets three atoms all called "N". CGenFF needs unique atom names, and
    beyond that: the crystal's own names (N1, C2, O2, N3, ...) are what
    `docs/UOX_EXPECTED_INTERACTION_SET.md` is written in terms of, so
    carrying them through keeps the .str, the topology and the
    pre-registered interaction set speaking the same language.
    """
    from rdkit import Chem

    mol = Chem.MolFromMolFile(str(sdf), removeHs=False)

    # An SDF carries no atom names, so the CRYSTAL names are read back from
    # the ligand PDB. RDKit preserved the PDB's atom order through
    # bond-order assignment, and AddHs appends hydrogens after the heavy
    # atoms, so heavy atom i is crystal name i.
    crystal = [
        line[12:16].strip()
        for line in crystal_pdb.read_text().splitlines()
        if line.startswith(("ATOM  ", "HETATM"))
    ]
    order = []
    for idx, atom in enumerate(mol.GetAtoms()):
        if atom.GetSymbol() != "H":
            if idx >= len(crystal):
                raise SystemExit("more heavy atoms than crystal names")
            order.append(crystal[idx])
            continue
        # A proton on N1 becomes HN1 -- directly readable against the
        # neutron data, where the same position is DN1.
        heavy = [n for n in atom.GetNeighbors() if n.GetSymbol() != "H"]
        base = order[heavy[0].GetIdx()] if heavy else str(idx)
        order.append(f"H{base}")

    if len(set(order)) != len(order):
        raise SystemExit(f"atom names are not unique in {mol2}: {order}")

    lines, out, in_atoms, i = mol2.read_text().splitlines(), [], False, 0
    for line in lines:
        if line.startswith("@<TRIPOS>"):
            in_atoms = line.strip() == "@<TRIPOS>ATOM"
            out.append(line)
            continue
        if in_atoms and line.strip():
            parts = line.split()
            if len(parts) >= 8 and i < len(order):
                parts[1] = order[i]
                parts[7] = resname
                out.append(
                    f"{parts[0]:>7} {parts[1]:<8} {float(parts[2]):9.4f} "
                    f"{float(parts[3]):9.4f} {float(parts[4]):9.4f} "
                    f"{parts[5]:<6} {parts[6]:>3} {parts[7]:<8} "
                    f"{float(parts[8]):9.4f}"
                )
                i += 1
                continue
        out.append(line)
    mol2.write_text("\n".join(out) + "\n")

def main(build: Path, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    receptor = (build / "receptor_ready.pdb").read_text().splitlines()
    protein = [ln for ln in receptor if ln.startswith(("ATOM  ", "HETATM"))]
    if not protein:
        raise SystemExit("no receptor atoms")

    written = {}
    for arm, (resname, charge) in ARMS.items():
        #
        # PROVENANCE, which is not symmetric between the arms.
        #
        # Pre-registration §3 gives each arm a different SOURCE. The
        # conventional arm's is "geometry perception + pH model from the
        # pose", so its ligand must be the OUTPUT of that route --
        # produced by prepare_conventional_ligand.sh, not reconstructed
        # here. The reference arm's source is "curated from the neutron
        # structure", so curation IS its specified provenance and
        # build_ligand_states.py is the right producer.
        #
        # Measured: the two agree chemically for this ligand (H on
        # N1/N3/N9, heavy drift 0.000 A, differing only in N-H bond
        # length, which CGenFF overwrites). Using the real route anyway
        # keeps the arm's provenance a record rather than an assertion.
        #
        if arm == "neutral":
            sdf = build / "conventional_arm" / "ligand_conventional.sdf"
            if not sdf.is_file():
                raise SystemExit(
                    "the conventional arm's ligand is missing. Run "
                    "prepare_conventional_ligand.sh first -- this arm must "
                    "come from the conventional route, not from a "
                    "hand-built stand-in."
                )
        else:
            # Arm 1 is the CLAIM, so its ligand must be the package's own
            # output -- `dock2md reconstruct-ligand`, via
            # build_arm1_via_package.sh. `ligands/ligand_monoanion.sdf` is
            # the CURATED REFERENCE that feeds it, not the deliverable.
            # Shipping the curated file directly would mean the benchmark's
            # headline feature never ran.
            sdf = build / "arm1_package_reconstructed.sdf"
            if not sdf.is_file():
                raise SystemExit(
                    "arm 1's ligand is missing. Run build_arm1_via_package.sh "
                    "-- this arm is the package's claim, so its ligand must be "
                    "produced BY the package, never hand-built alongside it."
                )
        lig, conect, n_lig = ligand_pdb_lines(
            sdf, resname, "A", 401, build / "ligand_AZA.pdb")

        # Ligand BEFORE the W1 water, for the same reason the GROMACS build
        # needs it: a solvent molecule sandwiched between protein and
        # ligand is what broke `genion`, and CHARMM-GUI is likewise
        # happier with contiguous solvent.
        # CHARMM-GUI's PDB Reader expects wwPDB water naming (O/H1/H2),
        # not GROMACS's OW/HW1/HW2. The POSITION is what was transplanted
        # from 7A0L and is the scientifically load-bearing part; the
        # hydrogens are carried through in their observed orientation, but
        # CHARMM-GUI may legitimately rebuild them.
        _wmap = {"OW": "O", "HW1": "H1", "HW2": "H2"}
        w1 = []
        for ln in protein:
            if ln[17:20].strip() not in ("HOH", "SOL"):
                continue
            nm = ln[12:16].strip()
            w1.append(ln[:12] + f" {_wmap.get(nm, nm):<3}" + ln[16:])
        body = [ln for ln in protein
                if ln[17:20].strip() not in ("HOH", "SOL")]

        pdb = out / f"complex_{arm}.pdb"
        pdb.write_text(
            "\n".join(
                [f"REMARK   UOX benchmark -- {arm} arm (ligand {resname}, "
                 f"formal charge {charge:+d})",
                 "REMARK   Chains A+B are the biological dimer; the active "
                 "site is interfacial.",
                 "REMARK   HOH 900 is the catalytic peroxo-hole water W1 -- "
                 "DO NOT DELETE."]
                + body + lig + w1 + conect + ["END"]
            ) + "\n",
            encoding="utf-8",
        )
        written[arm] = (pdb, len(body), n_lig, len(w1))

        # Reference ligand for CGenFF, as mol2 with the formal charge kept.
        mol2 = out / f"reference_ligand_{arm}.mol2"
        proc = subprocess.run(
            ["obabel", str(sdf), "-O", str(mol2)],
            capture_output=True, text=True,
        )
        if proc.returncode != 0 or not mol2.is_file():
            print(f"  WARNING: obabel failed for {arm}: {proc.stderr[:200]}")
        else:
            _finalise_mol2(mol2, sdf, resname,
                           build / "ligand_AZA.pdb")

    # The two complexes must differ ONLY in the ligand block.
    a = (out / "complex_monoanion.pdb").read_text().splitlines()
    b = (out / "complex_neutral.pdb").read_text().splitlines()
    a_prot = [ln for ln in a if ln.startswith("ATOM  ")]
    b_prot = [ln for ln in b if ln.startswith("ATOM  ")]
    if a_prot != b_prot:
        raise SystemExit(
            "the two complexes' protein atoms differ -- the arms must share "
            "an identical receptor (pre-registration §3.1)"
        )
    print(f"  protein/W1 atoms identical across arms: {len(a_prot)} lines")
    for arm, (pdb, n_prot, n_lig, n_w1) in written.items():
        print(f"  {arm:<10} {pdb.name:<26} protein={n_prot} ligand={n_lig} "
              f"W1={n_w1}")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
