"""EV-BENCH-222 / DD-242: label-independent stereo check: is the deposited ligand the CCD stereoisomer?

CCD ideal heavy-atom graph (bond orders, charges) is placed on the deposited
heavy-atom coordinates through a substructure match on element+connectivity;
stereo is then read from 3D and the canonical isomeric SMILES compared with the
CCD ideal's own (also read from its 3D). Canonical SMILES does not depend on
which automorphic match was used.

    CASEDIR=<artifact dir> [CCD_CACHE=<ccd ideal sdf dir>] python validation/check_deposit_stereoisomer.py <PDB_CCD> ...

centre_diffs / ez_diffs are per-index labels under one arbitrary match; they
are informative only when same_stereoisomer is False. Differences confined
to symmetric phosphate P are artefacts (DD-217 invariant 4).
"""
import sys
from rdkit import Chem
from rdkit.Chem import rdFMCS

import os
# Data layout root; override off this machine (issue #119).
DATA_ROOT = os.environ.get("DOCK2MD_DATA_ROOT", "/mnt/d/Research_works/Dock2MD")
P = os.environ.get("CASEDIR", f"{DATA_ROOT}/validation_f/population_b_production")
# CCD_CACHE selects another population's cache (Population C); the default is Population B's.
C = os.environ.get("CCD_CACHE", f"{DATA_ROOT}/benchmark_data/validation_f/ccd/cache")


def canon(m):
    m = Chem.Mol(m)
    Chem.AssignStereochemistryFrom3D(m)
    return Chem.MolToSmiles(m, isomericSmiles=True)


def stereo_labels(m):
    m = Chem.Mol(m)
    Chem.AssignStereochemistryFrom3D(m)
    from rdkit.Chem import FindMolChiralCenters
    cc = dict(FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False))
    ez = {(b.GetBeginAtomIdx(), b.GetEndAtomIdx()): str(b.GetStereo())
          for b in m.GetBonds() if b.GetStereo() != Chem.BondStereo.STEREONONE}
    return cc, ez


for sid in sys.argv[1:]:
    pdb, ccd = sid.split("_", 1)
    ref = Chem.MolFromMolFile(f"{C}/{ccd}_ideal.sdf", removeHs=False, sanitize=True)
    ref = Chem.RemoveHs(ref, sanitize=False)
    dep = Chem.MolFromMolFile(f"{P}/{sid}/{sid}_ligand.sdf", removeHs=False, sanitize=False)
    dep = Chem.RemoveHs(dep, sanitize=False)
    def skeleton(m):
        g = Chem.RWMol(m)
        for a in g.GetAtoms():
            a.SetFormalCharge(0); a.SetIsAromatic(False); a.SetNoImplicit(True)
            a.SetNumExplicitHs(0); a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        for b in g.GetBonds():
            b.SetBondType(Chem.BondType.SINGLE); b.SetIsAromatic(False)
        g = g.GetMol(); g.UpdatePropertyCache(strict=False)
        return g
    matches = skeleton(dep).GetSubstructMatches(skeleton(ref), uniquify=False, maxMatches=1)
    if not matches or ref.GetNumAtoms() != dep.GetNumAtoms():
        print(f"{sid}: no full graph match (ref {ref.GetNumAtoms()} heavy, dep {dep.GetNumAtoms()})")
        continue
    mt = matches[0]
    placed = Chem.Mol(ref)
    conf = placed.GetConformer()
    dconf = dep.GetConformer()
    for ri, di in enumerate(mt):
        conf.SetAtomPosition(ri, dconf.GetAtomPosition(di))
    same = canon(ref) == canon(placed)
    rc, rez = stereo_labels(ref)
    pc, pez = stereo_labels(placed)
    diff_c = {ref.GetAtomWithIdx(i).GetSymbol() + str(i): (rc[i], pc.get(i)) for i in rc if rc[i] != pc.get(i)}
    diff_ez = {k: (v, pez.get(k)) for k, v in rez.items() if v != pez.get(k)}
    print(f"{sid}: same_stereoisomer={same}  centre_diffs={diff_c}  ez_diffs={diff_ez}")
