#!/usr/bin/env python
"""
DD-409: does the `export-dataset --pharmacophore` query rank held-out AChE actives above measured
inactives better than ligand size does? The specification is DD-409 (docs/decisions, part 8), fixed
before this script existed; this file implements it and decides nothing. Where the entry is silent
the choice made here is listed under "Choices the entry leaves open" and was fixed before any real
point of the population was read.

Subcommands
-----------
  analyse        the 25-fold test (arms P, H, D, S), after the label-scrambled control
  selfretrieve   validation item 1 on a real training active (query at support 1.0, 50 conformers
                 plus 50 other compounds, AS AMENDED BY DD-415: plus the compound's re-docked pose,
                 which must be retrieved; the conformers retrieved are reported, not required)
  check          the data checks only (checksums, 399/200/199, SMILES, identifiers)

Real data are touched only by these subcommands. The tests in
tests/unit/test_dd409_enrichment_script.py run the same functions on synthetic data with a planted
signal and a fake matcher and need neither the export nor Pharmit.

Choices the entry leaves open (fixed before any real point was read)
-------------------------------------------------------------------
 * Orientation of the one-number arms: H scores a compound by its heavy-atom count (more = more
   likely active); D by the NEGATED Vina score (more negative = better = higher); S by its largest
   ECFP4 Tanimoto to a training active. The entry fixes the direction only for P.
 * The scrambled control is DD-370's: one seeded permutation of ALL labels
   (`random.Random(20261099).sample`), the query built from the permuted training-fold actives, the
   test folds scored against the permuted labels, one repeat, on the same splits as the real run.
   Permuting only the training labels and scoring against the true test labels would not be a null:
   about half of the pseudo-actives would still be real actives, so a real shared pharmacophore
   would partly survive and the control could fail with no leak. The leak this control exists to
   catch (a test-fold compound contributing to the query) shows as an AUC above 0.5 here. The
   tests also assert directly that no test-fold compound is in the query population.
 * Pharmit refuses to search a query with fewer than three enabled points (found while testing the
   build: "Require at least three pharmacophore points", exit 255). DD-385 can write such a query
   without refusing, and the entry does not say what to score. A split whose query has fewer than
   three enabled features is called UNSEARCHABLE: P = 0.5 as for a refused split, no search is run,
   it is reported separately, and it counts with the refused splits toward the "more than 5 of 25"
   limit. This is the conservative reading (it can only make the degenerate reading more likely).
 * DD-415 (written after the first control failed, before any real search): the control above also
   searches the compound's docked pose, and a mean hit rate below MIN_MEAN_HIT_RATE of the test
   compounds reads "low_hit_rate: unanswered". H and D stay the raw count and the negated Vina
   score; a fitted RandomForest on the same number (DD-370's form) gave 0.7006 and 0.6440, the raw
   number 0.7281 and 0.7459, so the raw number is the harder baseline.
 * A hit record in Pharmit's output is a conformer named `<identifier>__c<k>`; a compound's score
   is the lowest `rmsd` over all its records; no record = non-hit.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import os
import platform
import random
import statistics
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent

# ----------------------------------------------------------------------
# Fixed by DD-409. Changing any of these after the result is seen is a deviation.
# ----------------------------------------------------------------------
EXPECTED_SHA_PREFIX = {"compounds.csv": "2cf2ac57", "features_binary.csv": "17ff12c6"}
EXPECTED_COUNTS = {"n": 399, "n_active": 200, "n_inactive": 199}
N_CONFORMERS = 50
CONFORMER_SEED = 20261019
SCRAMBLE_SEED = 20261099
MIN_SUPPORT = 0.5
MAX_ENABLED = 5
MAX_REFUSED_SPLITS = 5          # more than this many refused splits: "unusable defaults"
MIN_MEDIAN_FEATURES = 3         # median switched-on features below this: same reading
MIN_SEARCHABLE = 3              # Pharmit: "Require at least three pharmacophore points" (rc 255)
MIN_MEAN_HIT_RATE = 0.10        # DD-415: below this the P arm retrieves too few test compounds to be read
NON_HIT = -1.0e6                # score of a compound that does not hit (below any -rmsd)
MAX_RESTORED_BOND = 2.0         # DD-426: A; a bond restored at a Meeko ring cut must be this short in the pose
SAME_BOND_LENGTH = 0.05         # DD-425: A; double-bond placements closer than this the pose cannot tell apart
ARMS = ("P", "H", "D", "S")
PRIMARY = ("P", "H")
SECONDARY = (("P", "D"), ("P", "S"))
PHARMIT_DEFAULT = os.path.expanduser("~/tools/pharmit-src/src/build/pharmit")
PHARMIT_LIBS_DEFAULT = os.path.expanduser("~/miniconda3/envs/pharmit-build/lib")


def _load_dd370():
    path = HERE.parent / "model_baseline" / "dd370_baseline.py"
    spec = importlib.util.spec_from_file_location("dd370_baseline", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ----------------------------------------------------------------------
# data
# ----------------------------------------------------------------------


def check_inputs(export_dir: Path, *, expected_prefix=None) -> dict:
    """Validation items 3 and the checksum guard. Refuses (SystemExit) rather than adjusts."""
    expected_prefix = EXPECTED_SHA_PREFIX if expected_prefix is None else expected_prefix
    hashes = {}
    for name, prefix in expected_prefix.items():
        digest = sha256(export_dir / name)
        if not digest.startswith(prefix):
            raise SystemExit(f"STOP: {name} sha256 {digest[:12]}... does not start with {prefix} "
                             "(the file DD-409 records). The run does not start.")
        hashes[name] = digest
    return hashes


def load_population(export_dir: Path, *, expected_counts="spec"):
    dd370 = _load_dd370()
    rows, y, X, groups, report = dd370.load_dataset(export_dir)
    counts = EXPECTED_COUNTS if expected_counts == "spec" else expected_counts   # None: no check (tests)
    got = {k: report[k] for k in ("n", "n_active", "n_inactive")}
    if counts is not None and got != counts:
        raise SystemExit(f"STOP: the analysed set is {got}, DD-409 specifies {counts}.")
    return rows, y, X, groups, report


def make_splits(y, groups, repeats=5, only_repeat=None):
    """The DD-370 splits, regenerated by the same code and seeds (dd370_baseline.run_cv)."""
    import numpy as np
    from sklearn.model_selection import StratifiedGroupKFold

    dd370 = _load_dd370()
    group_ids = {g: i for i, g in enumerate(sorted(set(groups)))}
    g = np.array([group_ids[x] for x in groups])
    splits = []
    for r in range(repeats):
        if only_repeat is not None and r != only_repeat:
            continue
        splitter = StratifiedGroupKFold(n_splits=dd370.FOLDS, shuffle=True, random_state=dd370.CV_SEEDS[r])
        for f, (train, test) in enumerate(splitter.split(np.zeros(len(y)), y, g)):
            if len(set(y[test])) < 2 or len(set(y[train])) < 2:
                raise SystemExit(f"STOP: repeat {r} fold {f} lacks a class (spec: stop, do not re-seed).")
            splits.append({"repeat": r, "fold": f, "train": train, "test": test})
    return splits


def read_points(export_dir: Path) -> list[dict]:
    with (export_dir / "pharmacophore_points.csv").open(newline="") as handle:
        return list(csv.DictReader(handle))


def require_points(point_rows, identifiers):
    """Spec: if a training compound's points are missing, the run stops (no re-docking)."""
    have = {r["identifier"] for r in point_rows if str(r["pose"]) == "1"}
    missing = sorted(set(identifiers) - have)
    if missing:
        raise SystemExit(f"STOP: {len(missing)} training compound(s) have no pose-1 points in "
                         f"pharmacophore_points.csv (first: {missing[:3]}). Regenerate the points "
                         "from the same run output by the same code; do not re-dock.")


# ----------------------------------------------------------------------
# the query and the matcher
# ----------------------------------------------------------------------


def fold_query(point_rows, population: set, rule: str):
    """DD-385's rule with its shipped defaults. Returns (query dict, n enabled) or (None, 0) if refused."""
    from dock2md.exceptions import ModelDatasetError
    from dock2md.pharmacophore_query import build_pharmacophore, pharmit_query

    try:
        result = build_pharmacophore(point_rows, population, rule,
                                     min_support=MIN_SUPPORT, max_enabled=MAX_ENABLED)
    except ModelDatasetError:
        return None, 0
    return pharmit_query(result), sum(1 for f in result.features if f.enabled)


def write_conformers(rows, out_sdf: Path) -> dict:
    """50 ETKDGv3 conformers per compound from the SMILES, hydrogens added. Returns {identifier: n}."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    counts = {}
    writer = Chem.SDWriter(str(out_sdf))
    for c in rows:
        mol = Chem.AddHs(Chem.MolFromSmiles(c["canonical_smiles"]))
        params = AllChem.ETKDGv3()
        params.randomSeed = CONFORMER_SEED
        ids = list(AllChem.EmbedMultipleConfs(mol, N_CONFORMERS, params))
        counts[c["identifier"]] = len(ids)
        for k, cid in enumerate(ids):
            mol.SetProp("_Name", f"{c['identifier']}__c{k}")
            writer.write(mol, confId=cid)
    writer.close()
    return counts


class PharmitMatcher:
    """Pharmit's own search code, run locally on a database built from the conformers."""

    def __init__(self, pharmit=None, libs=None, nthreads=4):
        self.pharmit = pharmit or os.environ.get("PHARMIT", PHARMIT_DEFAULT)
        self.env = dict(os.environ, LD_LIBRARY_PATH=libs or os.environ.get("PHARMIT_LIBS", PHARMIT_LIBS_DEFAULT))
        self.nthreads = nthreads
        self.work = None
        self.last_titles = []

    def _run(self, args):
        r = subprocess.run([self.pharmit, *args], capture_output=True, text=True, env=self.env, cwd=self.work)
        if r.returncode != 0:
            raise SystemExit(f"STOP: pharmit {' '.join(args[:3])} failed (rc {r.returncode}): {(r.stdout + r.stderr)[-400:]}")

    def build(self, conformer_sdf: Path, work: Path):
        self.work = work
        work.mkdir(parents=True, exist_ok=True)
        self._run(["--cmd", "dbcreate", "--dbdir", "db", "--in", str(conformer_sdf)])

    def __call__(self, query: dict) -> dict:
        (self.work / "query.json").write_text(json.dumps(query))
        hits = self.work / "hits.sdf"
        if hits.exists():
            hits.unlink()
        self._run(["--cmd", "dbsearch", "--dbdir", "db", "--in", "query.json", "--out", "hits.sdf",
                   "--max-hits", "100000000", "--nthreads", str(self.nthreads)])
        self.last_titles = parse_titles(hits) if hits.exists() else []
        return parse_hits(hits) if hits.exists() else {}


def parse_titles(path: Path) -> list[str]:
    """The record titles of a Pharmit hit SDF, one per record, in file order."""
    titles, new = [], True
    for line in path.read_text().splitlines():
        if new:
            titles.append(line.strip())
            new = False
        if line.startswith("$$$$"):
            new = True
    return titles


def load_docked_pose(pose_sdf: Path, smiles: str, identifier: str):
    """DD-415: the training active's docked pose as a molecule Pharmit can perceive features on.

    The pose file carries coordinates only (a PDBQT route loses bond orders and aromaticity), so the
    chemistry is restored from the compound's SMILES and hydrogens are added with coordinates.
    Pharmit perceives aromatic features only on a molecule with explicit hydrogens. Named
    `<identifier>__cPOSE`, so its record is told apart from the ETKDG conformers `<identifier>__c<k>`.

    DD-425: the template is matched onto the pose's single-bond heavy-atom graph, where two rings can be
    equivalent (tacrine's benzo and tetrahydro rings). `AllChem.AssignBondOrdersFromTemplate` takes the
    first match and so could put the aromatic bonds on the puckered ring. Every match is tried instead,
    and the one whose template-aromatic rings are flattest in the pose is kept.
    """
    from rdkit import Chem

    template = Chem.MolFromSmiles(smiles)
    pose = Chem.MolFromMolFile(str(pose_sdf), removeHs=True, sanitize=False)
    if pose is None:
        raise SystemExit(f"STOP: {pose_sdf} is not a readable molecule file.")
    pose.UpdatePropertyCache(strict=False)
    fixed = _assign_bond_orders_by_planarity(template, pose, pose_sdf)
    # The Open Babel SDF of a pose fills the molfile valence column, so RDKit reads every atom as having no
    # implicit hydrogens and AddHs would add none (a 35-atom pose instead of 70, with no aromatic feature
    # for Pharmit to perceive). Let the valences be worked out from the restored bond orders.
    for atom in fixed.GetAtoms():
        atom.SetNoImplicit(False)
        atom.SetNumExplicitHs(0)
        atom.SetNumRadicalElectrons(0)
    Chem.SanitizeMol(fixed)
    fixed = Chem.AddHs(fixed, addCoords=True)
    fixed.SetProp("_Name", f"{identifier}__cPOSE")
    return fixed


def ring_out_of_plane(coords) -> float:
    """Largest distance (A) of a ring's atoms from their least-squares plane."""
    import numpy as np

    centred = np.asarray(coords, dtype=float) - np.mean(coords, axis=0)
    normal = np.linalg.svd(centred)[2][-1]
    return float(np.abs(centred @ normal).max())


def _bare(mol):
    """A copy with every bond single and no aromaticity or charge: the graph a PDBQT pose keeps."""
    from rdkit import Chem

    bare = Chem.Mol(mol)
    for bond in bare.GetBonds():
        bond.SetBondType(Chem.BondType.SINGLE)
        bond.SetIsAromatic(False)
    for atom in bare.GetAtoms():
        atom.SetIsAromatic(False)
        atom.SetFormalCharge(0)
    return bare


def _assign_bond_orders_by_planarity(template, pose, pose_sdf: Path):
    """`AssignBondOrdersFromTemplate` (RDKit 2025.09), except that every match is scored and the flattest
    kept rather than the first (DD-425), and that a ring Meeko opened for docking is closed again (DD-426).

    Meeko docks a macrocycle with a C-C ring bond cut; the two cut-end carbons have the PDBQT type `CG<n>`,
    which Open Babel does not know, so the SDF of the pose carries them as `*` with no bonds (and drops
    Meeko's `G` pseudo-atoms). They are read as carbon, the pose's heavy atoms are matched into the
    template, and the template supplies the bonds Open Babel left off them, each of which must be no
    longer than MAX_RESTORED_BOND in the pose. Any other missing bond is refused.
    """
    import numpy as np
    from rdkit import Chem

    if pose.HasSubstructMatch(template):                               # the pose already has its chemistry
        return Chem.Mol(pose)
    fixed = Chem.RWMol(pose)
    cut_ends = {a.GetIdx() for a in fixed.GetAtoms() if a.GetAtomicNum() == 0}
    for idx in cut_ends:
        fixed.GetAtomWithIdx(idx).SetAtomicNum(6)
    heavy = [a.GetIdx() for a in fixed.GetAtoms() if a.GetAtomicNum() > 1]
    no_match = f"STOP: the compound's SMILES does not match the atoms of {pose_sdf}."
    if len(heavy) != template.GetNumAtoms():
        raise SystemExit(no_match)
    query = Chem.RWMol(fixed)
    for idx in sorted((a.GetIdx() for a in query.GetAtoms() if a.GetAtomicNum() == 1), reverse=True):
        query.RemoveAtom(idx)                                          # query atom k is fixed atom heavy[k]
    matches = _bare(template).GetSubstructMatches(_bare(query), uniquify=False, maxMatches=100000)
    if not matches:
        raise SystemExit(no_match)
    positions = fixed.GetConformer().GetPositions()

    def restorable(mapping):
        """Every template bond the pose lacks touches a `*` atom and is a bond's length apart in the pose."""
        for bond in template.GetBonds():
            begin, end = mapping[bond.GetBeginAtomIdx()], mapping[bond.GetEndAtomIdx()]
            if fixed.GetBondBetweenAtoms(begin, end) is None and (
                    not {begin, end} & cut_ends
                    or np.linalg.norm(positions[begin] - positions[end]) > MAX_RESTORED_BOND):
                return False
        return True

    to_pose = []                                                       # template atom -> fixed atom, per match
    for match in matches:
        mapping = [0] * len(heavy)
        for k, template_idx in enumerate(match):
            mapping[template_idx] = heavy[k]
        if restorable(mapping):
            to_pose.append(mapping)
    if not to_pose:
        raise SystemExit(f"STOP: {pose_sdf} lacks a bond of the compound that is not at a Meeko ring cut.")
    aromatic_rings = [ring for ring in template.GetRingInfo().AtomRings()
                      if all(template.GetAtomWithIdx(i).GetIsAromatic() for i in ring)]

    multiple = [bond for bond in template.GetBonds()
                if bond.GetBondType() in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE)]

    def flatness(mapping):
        return round(sum(ring_out_of_plane([positions[mapping[i]] for i in ring]) for ring in aromatic_rings), 3)

    def multiple_bond_length(mapping):
        return sum(np.linalg.norm(positions[mapping[bond.GetBeginAtomIdx()]]
                                  - positions[mapping[bond.GetEndAtomIdx()]]) for bond in multiple)

    # Equally flat matches (a carboxylic acid's two oxygens, an isopropenyl's end carbons) put the double bonds
    # on the shortest pose bonds. Where the pose cannot tell them apart (a nitro group's equal N-O bonds,
    # DD-427), RDKit's first match is kept, as AssignBondOrdersFromTemplate would.
    flattest = min(flatness(mapping) for mapping in to_pose)
    tied = [mapping for mapping in to_pose if flatness(mapping) == flattest]
    shortest = min(multiple_bond_length(mapping) for mapping in tied)
    best = next(mapping for mapping in tied if multiple_bond_length(mapping) < shortest + SAME_BOND_LENGTH)
    for bond in template.GetBonds():
        begin, end = best[bond.GetBeginAtomIdx()], best[bond.GetEndAtomIdx()]
        target = fixed.GetBondBetweenAtoms(begin, end)
        if target is None:
            fixed.AddBond(begin, end, bond.GetBondType())
            target = fixed.GetBondBetweenAtoms(begin, end)
        target.SetBondType(bond.GetBondType())
        target.SetIsAromatic(bond.GetIsAromatic())
    for atom in template.GetAtoms():
        target = fixed.GetAtomWithIdx(best[atom.GetIdx()])
        target.SetHybridization(atom.GetHybridization())
        target.SetIsAromatic(atom.GetIsAromatic())
        target.SetNumExplicitHs(atom.GetNumExplicitHs())
        target.SetFormalCharge(atom.GetFormalCharge())
    return Chem.Mol(fixed)


def parse_hits(path: Path) -> dict:
    """{identifier: lowest rmsd} from a Pharmit hit SDF (title `<identifier>__c<k>`, property `rmsd`)."""
    best, title, lines = {}, None, []
    with path.open() as handle:
        for line in handle:
            if title is None:
                title = line.strip()
            lines.append(line.rstrip("\n"))
            if line.startswith("$$$$"):
                rmsd = None
                for i, text in enumerate(lines):
                    if text.strip() == "> <rmsd>":
                        rmsd = float(lines[i + 1])
                        break
                if rmsd is not None:
                    ident = title.rsplit("__c", 1)[0]
                    best[ident] = min(rmsd, best.get(ident, rmsd))
                title, lines = None, []
    return best


# ----------------------------------------------------------------------
# scoring and statistics
# ----------------------------------------------------------------------


def tanimoto_max(fp_test, fp_train):
    import numpy as np

    a = fp_test.astype(np.int32)
    b = fp_train.astype(np.int32)
    inter = a @ b.T
    union = a.sum(1)[:, None] + b.sum(1)[None, :] - inter
    return (inter / np.maximum(union, 1)).max(axis=1)


def auc(y_true, score):
    from sklearn.metrics import roc_auc_score

    return float(roc_auc_score(y_true, score))


def score_split(split, rows, y, X, point_rows, matcher, labels_for_training, rule):
    """One split: build the query from the training fold's actives, score the test fold on all arms."""
    import numpy as np

    train, test = split["train"], split["test"]
    ident = [c["identifier"] for c in rows]
    population = {ident[i] for i in train if labels_for_training[i] == 1}
    query, n_enabled = fold_query(point_rows, population, rule)
    y_test = y[test]
    unsearchable = query is not None and n_enabled < MIN_SEARCHABLE
    out = {"repeat": split["repeat"], "fold": split["fold"], "n_train": len(train), "n_test": len(test),
           "refused": query is None, "unsearchable": unsearchable, "n_enabled": n_enabled,
           "population": len(population)}
    if query is None or unsearchable:
        out.update({"P": 0.5, "hit_rate": 0.0, "ef": None, "hits": 0})
    else:
        best = matcher(query)
        p = np.array([-best[ident[i]] if ident[i] in best else NON_HIT for i in test])
        hit = np.array([ident[i] in best for i in test])
        out["P"] = auc(y_test, p)
        out["hits"] = int(hit.sum())
        out["hit_rate"] = float(hit.mean())
        out["ef"] = (float((y_test[hit].sum() / hit.sum()) / (y_test.sum() / len(y_test)))
                     if hit.sum() and y_test.sum() else None)
    out["H"] = auc(y_test, X["H"][test, 0])
    out["D"] = auc(y_test, -X["D"][test, 0])
    train_actives = [i for i in train if labels_for_training[i] == 1]
    out["S"] = auc(y_test, tanimoto_max(X["L"][test], X["L"][train_actives]))
    return out


def summarise(folds):
    """The DD-409 statistics: corrected repeated-CV intervals, and the pre-fixed reading."""
    import numpy as np

    dd370 = _load_dd370()
    ratio = float(np.mean([f["n_test"] / f["n_train"] for f in folds]))
    arms = {a: dd370.corrected_interval([f[a] for f in folds], ratio, null=0.5) for a in ARMS}
    contrasts = {f"{a}-{b}": dd370.corrected_interval([f[a] - f[b] for f in folds], ratio)
                 for a, b in (PRIMARY, *SECONDARY)}
    refused = sum(1 for f in folds if f["refused"])
    unsearchable = sum(1 for f in folds if f.get("unsearchable"))
    median_enabled = float(statistics.median(f["n_enabled"] for f in folds))
    mean, lo, hi, p = contrasts[f"{PRIMARY[0]}-{PRIMARY[1]}"]
    mean_hit_rate = float(np.mean([f["hit_rate"] for f in folds]))
    if refused + unsearchable > MAX_REFUSED_SPLITS or median_enabled < MIN_MEDIAN_FEATURES:
        reading = "degenerate"
    elif mean_hit_rate < MIN_MEAN_HIT_RATE:
        # DD-415: a query that retrieves almost no test compound leaves P tied at the bottom, so a
        # negative P - H would say nothing about the query's ranking. Unanswered, not answered no.
        reading = "low_hit_rate"
    elif lo > 0:
        reading = "evidence"
    elif hi < 0:
        reading = "negative"
    else:
        reading = "no_evidence"
    return {"arms_auc": arms, "contrasts_delta_auc": contrasts, "refused_splits": refused,
            "unsearchable_splits": unsearchable, "median_enabled_features": median_enabled, "reading": reading, "n_test_over_n_train": ratio,
            "mean_hit_rate": mean_hit_rate}


def run_folds(rows, y, X, groups, point_rows, matcher, *, scramble=False, repeats=5):
    import numpy as np

    if scramble:
        labels = np.array(random.Random(SCRAMBLE_SEED).sample(list(y), len(y)))
        splits = make_splits(y, groups, repeats=1)
        rule = "label-scrambled training folds (control)"
    else:
        labels = y
        splits = make_splits(y, groups, repeats=repeats)
        rule = "training-fold actives, pose 1"
        ident = [c["identifier"] for c in rows]
        for s in splits:
            require_points(point_rows, [ident[i] for i in s["train"] if y[i] == 1])
    y_eval = labels if scramble else y
    return [score_split(s, rows, y_eval, X, point_rows, matcher, labels, rule) for s in splits]


# ----------------------------------------------------------------------
# commands (real data)
# ----------------------------------------------------------------------


def cmd_check(args):
    hashes = check_inputs(args.export_dir)
    rows, y, X, groups, report = load_population(args.export_dir)
    print(json.dumps({"sha256": hashes, "report": report}, indent=2))
    return 0


def _matcher_for(rows, args):
    matcher = PharmitMatcher(nthreads=args.nthreads)
    work = args.work_dir
    work.mkdir(parents=True, exist_ok=True)
    sdf = work / "conformers.sdf"
    counts = write_conformers(rows, sdf)
    empty = {c["identifier"]: c["activity_class"] for c in rows if counts[c["identifier"]] == 0}
    matcher.build(sdf, work)
    return matcher, counts, empty


def _versions(matcher=None) -> dict:
    """DD-409 fixes the ETKDG seed but not the toolchain, and conformer sets differ between RDKit
    versions (a reviewer saw 14 vs 18 hit conformers on the same smoke test), so the run records it."""
    import numpy as np
    import rdkit
    import sklearn

    v = {"python": platform.python_version(), "numpy": np.__version__, "rdkit": rdkit.__version__,
         "sklearn": sklearn.__version__}
    if matcher is not None and Path(matcher.pharmit).exists():
        v["pharmit_binary"] = str(matcher.pharmit)
        v["pharmit_binary_sha256"] = sha256(Path(matcher.pharmit))
    return v


def cmd_analyse(args):
    import numpy as np

    hashes = check_inputs(args.export_dir)
    rows, y, X, groups, report = load_population(args.export_dir)
    point_rows = read_points(args.export_dir)
    matcher, counts, empty = _matcher_for(rows, args)
    control = run_folds(rows, y, X, groups, point_rows, matcher, scramble=True)
    ctrl = summarise(control)
    lo, hi = ctrl["arms_auc"]["P"][1:3]
    control_pass = lo <= 0.5 <= hi
    print("scrambled control, P AUC", [round(v, 4) for v in ctrl["arms_auc"]["P"]], "PASS" if control_pass else "FAIL")
    if not control_pass:
        print("STOP: the pipeline leaks or is biased; no result is read.")
        return 2
    folds = run_folds(rows, y, X, groups, point_rows, matcher)
    result = summarise(folds)
    result.update({
        "spec": "DD-409", "report": report, "inputs": hashes,
        "scrambled_control": {"P_auc": ctrl["arms_auc"]["P"], "pass": control_pass,
                              "refused_splits": ctrl["refused_splits"]},
        "compounds_without_conformers": empty,
        "script_sha256": sha256(Path(__file__)),
        "versions": _versions(matcher),
    })
    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / "dd409_result.json").write_text(json.dumps(result, indent=2, default=float) + "\n")
    with (args.out_dir / "dd409_folds.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(folds[0]))
        writer.writeheader()
        writer.writerows(folds)
    for a, (m, lo, hi, p) in result["arms_auc"].items():
        print(f"AUC {a}: {m:.4f} [{lo:.4f}, {hi:.4f}] p(vs 0.5)={p:.4g}")
    for name, (m, lo, hi, p) in result["contrasts_delta_auc"].items():
        print(f"dAUC {name}: {m:+.4f} [{lo:+.4f}, {hi:+.4f}] p={p:.4g}")
    print("refused splits:", result["refused_splits"], "| median enabled features:",
          result["median_enabled_features"], "| reading:", result["reading"])
    return 0


def cmd_selfretrieve(args):
    """Validation 1: one real training active, support 1.0, its 50 conformers + 50 other compounds."""
    import numpy as np

    check_inputs(args.export_dir)
    rows, y, X, groups, report = load_population(args.export_dir)
    point_rows = read_points(args.export_dir)
    split = make_splits(y, groups, repeats=1, only_repeat=0)[0]
    ident = [c["identifier"] for c in rows]
    target = next(i for i in split["train"] if y[i] == 1 and any(
        r["identifier"] == ident[i] and str(r["pose"]) == "1" for r in point_rows))
    others = [i for i in range(len(rows)) if i != target][:50]
    from dock2md.pharmacophore_query import build_pharmacophore, pharmit_query
    result = build_pharmacophore(point_rows, {ident[target]}, "single training active (self-retrieval)",
                                 min_support=1.0, max_enabled=MAX_ENABLED)
    query = pharmit_query(result)
    sub = [rows[target]] + [rows[i] for i in others]
    matcher = PharmitMatcher(nthreads=args.nthreads)
    args.work_dir.mkdir(parents=True, exist_ok=True)
    sdf = args.work_dir / "conformers.sdf"
    counts = write_conformers(sub, sdf)
    # DD-415: the compound's docked pose goes into the database next to its conformers.
    from rdkit import Chem

    pose = load_docked_pose(args.pose_sdf, rows[target]["canonical_smiles"], ident[target])
    writer = Chem.SDWriter(str(sdf) + ".pose")
    writer.write(pose)
    writer.close()
    sdf.write_text(sdf.read_text() + Path(str(sdf) + ".pose").read_text())
    matcher.build(sdf, args.work_dir)
    matcher(query)
    pose_title = f"{ident[target]}__cPOSE"
    pose_hit = pose_title in matcher.last_titles
    conformer_hits = sum(1 for t in matcher.last_titles if t.startswith(ident[target] + "__c") and t != pose_title)
    print(json.dumps({"target": ident[target], "n_enabled_features": sum(p["enabled"] for p in query["points"]),
                      "target_conformers": counts[ident[target]], "database_records_for_target": counts[ident[target]] + 1,
                      "database_compounds": len(sub), "pose_hit": pose_hit,
                      "target_conformers_retrieved": conformer_hits,
                      "other_compounds_retrieved": len({t.rsplit("__c", 1)[0] for t in matcher.last_titles} - {ident[target]})},
                     indent=2))
    return 0 if pose_hit else 2


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    for name in ("check", "analyse", "selfretrieve"):
        s = sub.add_parser(name)
        s.add_argument("--export-dir", type=Path, required=True)
        if name != "check":
            s.add_argument("--work-dir", type=Path, required=True)
            s.add_argument("--nthreads", type=int, default=4)
        if name == "analyse":
            s.add_argument("--out-dir", type=Path, required=True)
        if name == "selfretrieve":
            s.add_argument("--pose-sdf", type=Path, required=True,
                           help="the control compound's re-docked pose (DD-415), receptor frame")
    args = parser.parse_args(argv)
    return {"check": cmd_check, "analyse": cmd_analyse, "selfretrieve": cmd_selfretrieve}[args.command](args)


if __name__ == "__main__":
    sys.exit(main())
