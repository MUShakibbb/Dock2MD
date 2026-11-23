"""Standalone stereo-identity routes for the T4 independent check (2026-11-08, revised before any real run).

Question: do the coordinates of a ligand realise the stereochemistry that the declared
chemistry (the wwPDB CCD ideal SDF) states? Three routes answer it without using
Dock2MD's own gate:

  R1  RDKit: stereo perceived from the 3D coordinates of heavy atoms.
  R2  PoseBusters (published tool): its ``identity`` module with the options of its own
      ``redock`` configuration.
  R3  Open Babel: standard InChI from a 3D heavy-atom SDF; /b, /t, /m layers compared.

Subject of every route: the CCD ideal graph (bond orders and charges as declared) carrying
the heavy-atom coordinates of the ligand under test. The graph is placed on the coordinates
by a substructure match on element and connectivity only, which is the same design as the
gate's own placement: a centre that only bond orders distinguish cannot be observed by any
route here, and is reported as the class ``mapping_dependent``, never as pass or flag.

Verdicts (one vocabulary for all routes):
  same             stereo of every declared element reproduced
  stereo_differs   at least one declared element is definitely inverted
  undetermined     a declared element cannot be read from the coordinates (near-planar,
                   or a stereo layer present on one side only), no element definitely inverted
  mapping_dependent  different placements of the graph give different verdicts
  not_assessable   graph could not be placed or the non-stereo layers differ
  route_error      the route raised an exception

All hydrogens are removed (``RemoveAllHs``): the pre-DD-375 outputs carry hydrogens in the
frame of the reference conformer, and ``RemoveHs`` keeps stereo-defining hydrogens.
Nothing here imports Dock2MD.
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

MAX_MATCHES = 4096  # a cap hit is recorded; verdicts are grouped, so the cost is the match count, not 3 routes per match

# --------------------------------------------------------------------------
# Reading and placing
# --------------------------------------------------------------------------


def read_ccd_ideal(path: Path) -> Chem.Mol:
    mol = Chem.MolFromMolFile(str(path), removeHs=False, sanitize=True)
    if mol is None:
        raise ValueError(f"cannot read CCD ideal {path}")
    # sanitize=True: removing hydrogens without it leaves aromatic N-H atoms that cannot be
    # kekulised, which broke SDF writing for R3 and InChI generation for R2 (Amendment 1)
    return Chem.RemoveAllHs(mol, sanitize=True)


def read_coordinates(path: Path) -> Chem.Mol:
    """Ligand under test from an SDF; bond orders are not used."""
    mol = Chem.MolFromMolFile(str(path), removeHs=False, sanitize=False)
    if mol is None:
        raise ValueError(f"cannot read ligand {path}")
    return Chem.RemoveAllHs(mol, sanitize=False)


def read_pdb_ligand(path: Path, resname: str = "LIG") -> Chem.Mol:
    """Heavy-atom ligand residue of a complex PDB; connectivity from CONECT, no bond orders used."""
    lines = Path(path).read_text().splitlines()
    het = [ln for ln in lines if ln.startswith(("HETATM", "ATOM")) and ln[17:20].strip() == resname]
    if not het:
        raise ValueError(f"no residue {resname} in {path}")
    serials = {int(ln[6:11]) for ln in het}
    con = [ln for ln in lines if ln.startswith("CONECT") and ln[6:11].strip().isdigit() and int(ln[6:11]) in serials]
    mol = Chem.MolFromPDBBlock("\n".join(het + con + ["END"]) + "\n", sanitize=False, removeHs=False, proximityBonding=False)
    if mol is None:
        raise ValueError(f"cannot parse ligand block of {path}")
    return Chem.RemoveAllHs(mol, sanitize=False)


def _skeleton(mol: Chem.Mol) -> Chem.Mol:
    g = Chem.RWMol(mol)
    for a in g.GetAtoms():
        a.SetFormalCharge(0)
        a.SetIsAromatic(False)
        a.SetNoImplicit(True)
        a.SetNumExplicitHs(0)
        a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    for b in g.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetIsAromatic(False)
        b.SetStereo(Chem.BondStereo.STEREONONE)
    out = g.GetMol()
    out.UpdatePropertyCache(strict=False)
    return out


def place_ccd_graph(ref: Chem.Mol, coords: Chem.Mol) -> tuple[Optional[list[Chem.Mol]], str, bool]:
    """Placed molecules (one per skeleton match, up to MAX_MATCHES), status, cap_hit."""
    if ref.GetNumAtoms() != coords.GetNumAtoms():
        return None, f"heavy atom count differs (ccd {ref.GetNumAtoms()}, ligand {coords.GetNumAtoms()})", False
    matches = _skeleton(coords).GetSubstructMatches(_skeleton(ref), uniquify=False, maxMatches=MAX_MATCHES)
    if not matches:
        return None, "no full graph match on element and connectivity", False
    placed_all = []
    dconf = coords.GetConformer()
    for mt in matches:
        placed = Chem.Mol(ref)
        conf = placed.GetConformer()
        for ri, di in enumerate(mt):
            conf.SetAtomPosition(ri, dconf.GetAtomPosition(di))
        placed_all.append(placed)
    cap = len(matches) == MAX_MATCHES
    return placed_all, f"{len(matches)} match(es){' (cap hit)' if cap else ''}", cap


# --------------------------------------------------------------------------
# R1: RDKit
# --------------------------------------------------------------------------


def _perceive(mol: Chem.Mol) -> Chem.Mol:
    m = Chem.Mol(mol)
    Chem.AssignStereochemistryFrom3D(m)
    return m


def _elements(mol: Chem.Mol) -> tuple[dict[int, str], dict[tuple[int, int], str]]:
    """CIP labels (new labeler) of tetrahedral centres and double bonds; '?' where declared but unassigned."""
    m = _perceive(mol)
    rdCIPLabeler.AssignCIPLabels(m)
    cen = {}
    for i, lab in Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False):
        cen[i] = lab
    for a in m.GetAtoms():
        if a.HasProp("_CIPCode"):
            cen[a.GetIdx()] = a.GetProp("_CIPCode")
    ez = {}
    for b in m.GetBonds():
        k = (b.GetBeginAtomIdx(), b.GetEndAtomIdx())
        if b.GetStereo() != Chem.BondStereo.STEREONONE:
            ez[k] = b.GetProp("_CIPCode") if b.HasProp("_CIPCode") else str(b.GetStereo())
    return cen, ez


def route_rdkit(ref: Chem.Mol, placed: Chem.Mol) -> dict:
    smi_ref = Chem.MolToSmiles(_perceive(ref), isomericSmiles=True)
    smi_pl = Chem.MolToSmiles(_perceive(placed), isomericSmiles=True)
    out = {"ref": smi_ref, "placed": smi_pl}
    if smi_ref == smi_pl:
        out["verdict"] = "same"
        return out
    rc, rez = _elements(ref)
    pc, pez = _elements(placed)
    definite, undetermined = {}, {}
    for i, lab in rc.items():
        pl = pc.get(i)
        if lab in ("R", "S") and pl in ("R", "S") and lab != pl:
            definite[f"{ref.GetAtomWithIdx(i).GetSymbol()}{i}"] = [lab, pl]
        elif lab in ("R", "S") and pl not in ("R", "S"):
            undetermined[f"{ref.GetAtomWithIdx(i).GetSymbol()}{i}"] = [lab, pl]
    for k, lab in rez.items():
        pl = pez.get(k)
        if pl is None:
            undetermined[f"{k[0]}={k[1]}"] = [lab, None]
        elif pl != lab:
            definite[f"{k[0]}={k[1]}"] = [lab, pl]
    out["definite_diffs"], out["undetermined_elements"] = definite, undetermined
    out["differing_symbols"] = sorted({k.rstrip("0123456789") for k in definite if "=" not in k})
    if definite:
        out["verdict"] = "stereo_differs"
    elif undetermined:
        out["verdict"] = "undetermined"
    else:
        # canonical SMILES differ but no element label differs: constitution or a symmetry-class artefact
        out["verdict"] = "not_assessable"
        out["why"] = "isomeric SMILES differ without a differing stereo label"
    return out


# --------------------------------------------------------------------------
# InChI layer comparison shared by R2 and R3
# --------------------------------------------------------------------------

_STEREO_LAYERS = ("b", "t", "m")


def inchi_layers(inchi: str) -> dict[str, str]:
    parts = inchi.strip().split("/")
    layers = {"formula": parts[1] if len(parts) > 1 else ""}
    for p in parts[2:]:
        if p:
            layers[p[0]] = p[1:]
    return layers


def compare_inchi(ref_inchi: str, placed_inchi: str) -> dict:
    r, p = inchi_layers(ref_inchi), inchi_layers(placed_inchi)
    if r.get("formula") != p.get("formula") or r.get("c") != p.get("c") or r.get("h") != p.get("h"):
        return {"verdict": "not_assessable", "why": "formula, /c or /h layer differs"}
    differs, missing = {}, {}
    for k in _STEREO_LAYERS:
        a, b = r.get(k), p.get(k)
        if a == b:
            continue
        if a is None or b is None:
            missing[k] = [a, b]
        else:
            differs[k] = [a, b]
    if differs:
        return {"verdict": "stereo_differs", "layer_diffs": differs, "layers_missing_on_one_side": missing}
    if missing:
        return {"verdict": "undetermined", "layers_missing_on_one_side": missing}
    return {"verdict": "same"}


def route_posebusters(ref: Chem.Mol, placed: Chem.Mol) -> dict:
    """R2: PoseBusters identity module, options of its ``redock`` configuration.

    The module's own booleans are kept; the verdict is derived from the InChI strings it
    returns with the layer logic above, so that an absent layer is not read as a flag.
    """
    from posebusters.modules.identity import check_identity

    res = check_identity(mol_pred=Chem.Mol(placed), mol_true=Chem.Mol(ref), inchi_options="w")["results"]
    keep = {k: res.get(k) for k in ("inchi_crystal_valid", "inchi_docked_valid", "formula", "connections", "stereo_dbond", "stereo_tetrahedral", "inchi_crystal", "inchi_docked")}
    if not (res.get("inchi_crystal_valid") and res.get("inchi_docked_valid")):
        keep.update(verdict="not_assessable", why="InChI could not be generated for one molecule")
        return keep
    cmp_ = compare_inchi(res["inchi_crystal"], res["inchi_docked"])
    keep.update(cmp_)
    keep["module_says_stereo_differs"] = not (res.get("stereo_dbond") and res.get("stereo_tetrahedral"))
    return keep


def obabel_version(obabel: str = "obabel") -> str:
    r = subprocess.run([obabel, "-V"], capture_output=True, text=True, timeout=30)
    return r.stdout.strip()


def _obabel_inchi(mol: Chem.Mol, obabel: str) -> str:
    with tempfile.TemporaryDirectory(prefix="t4_ob_") as td:
        sdf = Path(td) / "m.sdf"
        w = Chem.SDWriter(str(sdf))
        w.write(mol)
        w.close()
        r = subprocess.run([obabel, str(sdf), "-oinchi"], capture_output=True, text=True, timeout=60)
    for line in r.stdout.splitlines():
        if line.startswith("InChI="):
            return line.strip()
    raise RuntimeError(f"obabel produced no InChI (rc={r.returncode}): {r.stderr.strip()[:200]}")


def route_openbabel(ref: Chem.Mol, placed: Chem.Mol, obabel: Optional[str] = None) -> dict:
    exe = obabel or shutil.which("obabel") or "obabel"
    ri, pi = _obabel_inchi(ref, exe), _obabel_inchi(placed, exe)
    return {"ref": ri, "placed": pi, **compare_inchi(ri, pi)}


# --------------------------------------------------------------------------
# One subject, all routes
# --------------------------------------------------------------------------


@dataclass
class SubjectResult:
    placement: str
    n_matches: int = 0
    cap_hit: bool = False
    n_distinct_r1_groups: int = 0
    r1: dict = field(default_factory=dict)
    r2: dict = field(default_factory=dict)
    r3: dict = field(default_factory=dict)

    def as_dict(self) -> dict:
        return {"placement": self.placement, "n_matches": self.n_matches, "cap_hit": self.cap_hit,
                "n_distinct_r1_groups": self.n_distinct_r1_groups,
                "R1_rdkit": self.r1, "R2_posebusters": self.r2, "R3_openbabel": self.r3}


def _safe(fn, *a) -> dict:
    try:
        return fn(*a)
    except Exception as exc:  # recorded, never dropped, never pooled with ambiguity
        return {"verdict": "route_error", "why": f"{type(exc).__name__}: {str(exc)[:160]}"}


def _merge(group_results: list[dict]) -> dict:
    """Common verdict over groups; disagreement is ``mapping_dependent``."""
    verdicts = [g["verdict"] for g in group_results]
    uniq = sorted(set(verdicts))
    rec = dict(group_results[0])
    if len(uniq) > 1:
        rec["verdict"] = "mapping_dependent"
        rec["verdicts_over_groups"] = {v: verdicts.count(v) for v in uniq}
    return rec


def evaluate(ref: Chem.Mol, coords: Chem.Mol, obabel: Optional[str] = None) -> SubjectResult:
    """R1 on every placement; R2 and R3 on one representative of each distinct R1 outcome.

    Placements that R1 cannot tell apart give the same molecule up to symmetry, so the
    representative is enough for R2 and R3; the cost stays one R1 per match.
    """
    placed_all, status, cap = place_ccd_graph(ref, coords)
    if placed_all is None:
        na = {"verdict": "not_assessable", "why": status}
        return SubjectResult(placement=status, r1=na, r2=na, r3=na)
    res = SubjectResult(placement=status, n_matches=len(placed_all), cap_hit=cap)
    groups: dict[str, tuple[Chem.Mol, dict]] = {}
    for placed in placed_all:
        r1 = _safe(route_rdkit, ref, placed)
        key = r1.get("placed", "") + "|" + r1["verdict"]
        groups.setdefault(key, (placed, r1))
    res.n_distinct_r1_groups = len(groups)
    reps = list(groups.values())
    res.r1 = _merge([r for _, r in reps])
    res.r2 = _merge([_safe(route_posebusters, ref, p) for p, _ in reps])
    res.r3 = _merge([_safe(route_openbabel, ref, p, obabel) for p, _ in reps])
    return res
