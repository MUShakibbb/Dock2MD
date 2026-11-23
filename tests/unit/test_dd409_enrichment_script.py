"""
DD-409 analysis script, on SYNTHETIC data only.

DD-409 requires the script to be smoke-tested on synthetic data with a signal planted in the points
before it touches any real point of the DD-370 population. These tests are that smoke test. They
need neither the export nor Pharmit: the matcher is a stand-in that applies the same rule Pharmit is
specified to apply (every switched-on feature matched by a point of the right class within its
radius; score = alignment RMSD), so what is tested is the script's logic -- which compounds build
the query, how folds are scored, the arms' orientation, refusals, the statistics and the pre-fixed
reading -- not Pharmit.

Planted world: actives share three pharmacophore sites (donor, acceptor, aromatic) in their docked
points and in the stand-in matcher's latent conformer points; inactives have random points. Null
world: nothing is planted.
"""

from __future__ import annotations

import csv
import importlib.util
import itertools
import math
import os
import random
import sys
from pathlib import Path

import numpy as np
import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "benchmark" / "pharmacophore_enrichment" / "dd409_enrichment.py"
spec = importlib.util.spec_from_file_location("dd409_enrichment", SCRIPT)
dd409 = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = dd409
spec.loader.exec_module(dd409)

SITES = {"donor": (0.0, 0.0, 0.0), "acceptor": (4.0, 0.0, 0.0), "aromatic": (2.0, 3.5, 0.0)}
PHARMIT = {"donor": "HydrogenDonor", "acceptor": "HydrogenAcceptor", "aromatic": "Aromatic",
           "hydrophobic": "Hydrophobic"}
RINGS = ["c1ccccc1", "C1CCCCC1", "c1ccncc1", "c1ccsc1", "c1ccoc1", "C1CCCC1", "c1cncnc1", "C1CCNCC1",
         "c1ccc2ccccc2c1", "c1ccc2[nH]ccc2c1"]


def _scaffolds(n):
    singles = list(RINGS)
    pairs = [a + "C" + b.translate(str.maketrans("12", "34")) for a, b in itertools.combinations(RINGS[:8], 2)]
    return (singles + pairs)[:n]


def _jitter(rng, centre, sd):
    return tuple(c + rng.gauss(0, sd) for c in centre)


class World:
    """76 compounds, 38 per class, 2 compounds per scaffold group; optional planted signals."""

    def __init__(self, tmp_path: Path, *, planted_sites: bool, planted_size: bool = False, seed=7):
        rng = random.Random(seed)
        scaffolds = _scaffolds(38)
        self.export = tmp_path / "export"
        self.export.mkdir()
        self.latent, self.point_rows, self.compound_rows = {}, [], []
        feature_rows = []
        for si, scaffold in enumerate(scaffolds):
            active = si % 2 == 0
            for sub_i, sub in enumerate(("CCCC", "CCCCC") if (active and planted_size) else ("C", "CC")):
                ident = f"C{si:02d}{sub_i}"
                score = rng.gauss(-9.0 if (active and planted_size) else -7.0, 0.6)
                self.compound_rows.append({
                    "identifier": ident, "in_feature_matrix": "1", "status": "ok",
                    "activity_class": "active" if active else "inactive",
                    "canonical_smiles": scaffold + sub, "score_value": f"{score:.3f}"})
                feature_rows.append([ident, "1"] + [rng.randint(0, 1) for _ in range(6)])
                if active and planted_sites:
                    pts = [(t, _jitter(rng, c, 0.2)) for t, c in SITES.items()]
                    pts.append(("hydrophobic", tuple(rng.uniform(-8, 8) for _ in range(3))))
                    self.latent[ident] = [(PHARMIT[t], _jitter(rng, SITES[t], 0.15)) for t in SITES]
                else:
                    pts = [(rng.choice(list(PHARMIT)), tuple(rng.uniform(-8, 8) for _ in range(3))) for _ in range(4)]
                    self.latent[ident] = [(PHARMIT[rng.choice(list(PHARMIT))], tuple(rng.uniform(-8, 8) for _ in range(3)))
                                          for _ in range(4)]
                for k, (ftype, xyz) in enumerate(pts):
                    self.point_rows.append({
                        "identifier": ident, "pose": "1", "feature_type": ftype,
                        "x": f"{xyz[0]:.3f}", "y": f"{xyz[1]:.3f}", "z": f"{xyz[2]:.3f}",
                        "partner_x": "", "partner_y": "", "partner_z": "", "feature_key": f"{ident}:{k}",
                        "protein_chain": "A", "protein_resname": "ASP", "protein_resnum": str(10 + k),
                        "interaction_type": "hydrogen_bond"})
        self._write(feature_rows)

    def _write(self, feature_rows):
        with (self.export / "compounds.csv").open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(self.compound_rows[0]))
            w.writeheader(); w.writerows(self.compound_rows)
        with (self.export / "features_binary.csv").open("w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["identifier", "pose"] + [f"f{i}" for i in range(6)])
            w.writerows(feature_rows)
        with (self.export / "pharmacophore_points.csv").open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(self.point_rows[0]))
            w.writeheader(); w.writerows(self.point_rows)

    def matcher(self, record=None):
        """Stand-in for Pharmit's search: {identifier: rmsd} of compounds satisfying every enabled feature."""
        def search(query):
            if record is not None:
                record.append(query)
            enabled = [p for p in query["points"] if p["enabled"]]
            best = {}
            for ident, latent in self.latent.items():
                dists = []
                for p in enabled:
                    ds = [math.dist((p["x"], p["y"], p["z"]), xyz) for cls, xyz in latent if cls == p["name"]]
                    ds = [d for d in ds if d <= p["radius"]]
                    if not ds:
                        break
                    dists.append(min(ds))
                else:
                    if dists:
                        best[ident] = math.sqrt(sum(d * d for d in dists) / len(dists))
            return best
        return search


def _load(world):
    rows, y, X, groups, report = dd409.load_population(world.export, expected_counts=None)
    return rows, y, X, groups, dd409.read_points(world.export)


def test_the_planted_world_is_built_as_intended(tmp_path):
    world = World(tmp_path, planted_sites=True)
    rows, y, X, groups, points = _load(world)
    assert len(rows) == 76 and y.sum() == 38
    assert len(set(groups)) == 38          # one Murcko scaffold per pair of compounds
    # actives only carry the three site classes at the sites
    assert {r["feature_type"] for r in points if r["identifier"] == "C000"} >= {"donor", "acceptor", "aromatic"}


def test_planted_signal_is_found_and_beats_size(tmp_path):
    world = World(tmp_path, planted_sites=True)
    rows, y, X, groups, points = _load(world)
    folds = dd409.run_folds(rows, y, X, groups, points, world.matcher())
    assert len(folds) == 25
    summary = dd409.summarise(folds)
    p_mean, p_lo, _, _ = summary["arms_auc"]["P"]
    assert p_mean > 0.8 and p_lo > 0.5
    assert summary["contrasts_delta_auc"]["P-H"][1] > 0          # interval excludes 0, positive
    assert summary["reading"] == "evidence"
    assert summary["refused_splits"] == 0 and summary["median_enabled_features"] >= 3
    assert all(f["hit_rate"] > 0 for f in folds)


def test_null_world_gives_no_evidence(tmp_path):
    world = World(tmp_path, planted_sites=False)
    rows, y, X, groups, points = _load(world)
    folds = dd409.run_folds(rows, y, X, groups, points, world.matcher())
    summary = dd409.summarise(folds)
    _, lo, hi, _ = summary["arms_auc"]["P"]
    assert lo <= 0.5 <= hi
    assert summary["reading"] in ("no_evidence", "degenerate")


def test_scrambled_control_is_chance_even_in_the_planted_world(tmp_path):
    world = World(tmp_path, planted_sites=True)
    rows, y, X, groups, points = _load(world)
    control = dd409.run_folds(rows, y, X, groups, points, world.matcher(), scramble=True)
    assert len(control) == 5                                      # one repeat
    _, lo, hi, _ = dd409.summarise(control)["arms_auc"]["P"]
    assert lo <= 0.5 <= hi


def test_no_test_fold_compound_contributes_to_the_query(tmp_path, monkeypatch):
    world = World(tmp_path, planted_sites=True)
    rows, y, X, groups, points = _load(world)
    ident = [c["identifier"] for c in rows]
    seen = []
    real = dd409.fold_query

    def spy(point_rows, population, rule):
        seen.append(set(population))
        return real(point_rows, population, rule)

    monkeypatch.setattr(dd409, "fold_query", spy)
    splits = dd409.make_splits(y, groups, repeats=5)
    dd409.run_folds(rows, y, X, groups, points, world.matcher())
    assert len(seen) == len(splits) == 25
    for population, split in zip(seen, splits):
        train_actives = {ident[i] for i in split["train"] if y[i] == 1}
        test = {ident[i] for i in split["test"]}
        assert population == train_actives                         # exactly the training actives, nothing else
        assert not population & test


def test_splits_are_the_dd370_splits(tmp_path):
    world = World(tmp_path, planted_sites=True)
    rows, y, X, groups, points = _load(world)
    dd370 = dd409._load_dd370()
    splits = dd409.make_splits(y, groups)
    assert [s["repeat"] for s in splits] == [r for r in range(5) for _ in range(5)]
    for s in splits:
        assert not set(s["train"]) & set(s["test"])
        assert len(s["train"]) + len(s["test"]) == len(y)
    # the same call the DD-370 script makes yields the same test folds
    from sklearn.model_selection import StratifiedGroupKFold
    ids = {g: i for i, g in enumerate(sorted(set(groups)))}
    g = np.array([ids[x] for x in groups])
    expect = [t.tolist() for _, t in StratifiedGroupKFold(
        n_splits=dd370.FOLDS, shuffle=True, random_state=dd370.CV_SEEDS[0]).split(np.zeros(len(y)), y, g)]
    assert [s["test"].tolist() for s in splits[:5]] == expect


def test_one_number_arms_are_oriented_before_data(tmp_path):
    """H: more heavy atoms = higher; D: more negative Vina = higher; both planted here."""
    world = World(tmp_path, planted_sites=False, planted_size=True)
    rows, y, X, groups, points = _load(world)
    folds = dd409.run_folds(rows, y, X, groups, points, world.matcher())
    mean = lambda a: float(np.mean([f[a] for f in folds]))
    assert mean("H") > 0.8 and mean("D") > 0.8


def test_a_refused_split_scores_chance_and_is_counted(tmp_path, monkeypatch):
    world = World(tmp_path, planted_sites=True)
    rows, y, X, groups, points = _load(world)
    monkeypatch.setattr(dd409, "fold_query", lambda *a, **k: (None, 0))
    folds = dd409.run_folds(rows, y, X, groups, points, world.matcher())
    assert all(f["refused"] and f["P"] == 0.5 and f["hit_rate"] == 0.0 for f in folds)
    summary = dd409.summarise(folds)
    assert summary["refused_splits"] == 25 and summary["reading"] == "degenerate"


def test_a_query_that_matches_nothing_scores_chance_not_an_error(tmp_path):
    world = World(tmp_path, planted_sites=True)
    rows, y, X, groups, points = _load(world)
    folds = dd409.run_folds(rows, y, X, groups, points, lambda query: {})
    assert all(f["P"] == 0.5 and f["hits"] == 0 and f["ef"] is None for f in folds)


def test_a_query_with_fewer_than_three_enabled_features_is_unsearchable_not_a_crash(tmp_path, monkeypatch):
    world = World(tmp_path, planted_sites=True)
    rows, y, X, groups, points = _load(world)
    real = dd409.fold_query

    def two_enabled(*a, **k):
        query, _ = real(*a, **k)
        return query, 2

    monkeypatch.setattr(dd409, "fold_query", two_enabled)
    called = []
    folds = dd409.run_folds(rows, y, X, groups, points, lambda q: called.append(q) or {})
    assert not called                                           # no search is run
    assert all(f["unsearchable"] and not f["refused"] and f["P"] == 0.5 for f in folds)
    summary = dd409.summarise(folds)
    assert summary["unsearchable_splits"] == 25 and summary["reading"] == "degenerate"


def test_refused_and_unsearchable_splits_count_together_toward_the_limit():
    folds = _fake_folds(0.2, refused=2)
    for f in folds[2:5]:
        f["unsearchable"] = True
    assert dd409.summarise(folds)["reading"] == "evidence"        # 2 + 3 = 5 is still allowed
    folds[5]["unsearchable"] = True
    assert dd409.summarise(folds)["reading"] == "degenerate"      # 2 + 4 = 6 is more than 5


def _fake_folds(p_minus_h, refused=0, enabled=3, n=25, jitter=0.01):
    rng = random.Random(1)
    folds = []
    for i in range(n):
        h = 0.6 + rng.gauss(0, jitter)
        folds.append({"n_train": 60, "n_test": 16, "refused": i < refused, "n_enabled": enabled, "hit_rate": 0.3,
                      "P": h + p_minus_h + rng.gauss(0, jitter), "H": h, "D": 0.6, "S": 0.9})
    return folds


@pytest.mark.parametrize("delta,expected", [(0.2, "evidence"), (-0.2, "negative"), (0.0, "no_evidence")])
def test_the_pre_fixed_reading_follows_the_primary_contrast(delta, expected):
    assert dd409.summarise(_fake_folds(delta))["reading"] == expected


def test_degenerate_readings_override_the_contrast():
    assert dd409.summarise(_fake_folds(0.2, refused=6))["reading"] == "degenerate"        # more than 5 refused
    assert dd409.summarise(_fake_folds(0.2, refused=5))["reading"] == "evidence"          # exactly 5 is allowed
    assert dd409.summarise(_fake_folds(0.2, enabled=2))["reading"] == "degenerate"        # median under 3


def _with_hit_rate(folds, rate):
    for f in folds:
        f["hit_rate"] = rate
    return folds


def test_a_query_that_retrieves_almost_no_test_compound_is_unanswered_not_negative():
    """DD-415: with the hit rate this low P is tied at the bottom, and a negative P - H would be an artefact."""
    low = _with_hit_rate(_fake_folds(-0.2), 0.05)
    assert dd409.summarise(low)["reading"] == "low_hit_rate"            # would otherwise read "negative"
    assert dd409.summarise(_with_hit_rate(_fake_folds(0.2), 0.05))["reading"] == "low_hit_rate"   # and not "evidence"
    assert dd409.summarise(low)["mean_hit_rate"] == pytest.approx(0.05)


def test_the_hit_rate_floor_is_exclusive_and_degenerate_still_comes_first():
    assert dd409.summarise(_with_hit_rate(_fake_folds(0.2), dd409.MIN_MEAN_HIT_RATE))["reading"] == "evidence"
    just_under = _with_hit_rate(_fake_folds(0.2), dd409.MIN_MEAN_HIT_RATE - 0.01)
    assert dd409.summarise(just_under)["reading"] == "low_hit_rate"
    degenerate = _with_hit_rate(_fake_folds(0.2, refused=6), 0.01)
    assert dd409.summarise(degenerate)["reading"] == "degenerate"       # the earlier rule wins


def test_parse_titles_lists_every_record_in_file_order(tmp_path):
    def record(name):
        return f"{name}\n  x\n\n  0  0  0  0  0  0  0  0  0  0999 V2000\nM  END\n> <rmsd>\n0.5\n\n$$$$\n"
    path = tmp_path / "hits.sdf"
    path.write_text(record("A__c3") + record("A__cPOSE") + record("B__c0"))
    assert dd409.parse_titles(path) == ["A__c3", "A__cPOSE", "B__c0"]


def test_a_docked_pose_gets_its_chemistry_and_hydrogens_back_and_a_distinct_name(tmp_path):
    """DD-415: the pose file has coordinates but lost bond orders; Pharmit needs aromatic rings and hydrogens."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    smiles = "OC(=O)c1ccccc1"
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=3)
    heavy = Chem.RemoveHs(mol)
    for bond in heavy.GetBonds():                                      # what a PDBQT round trip leaves
        bond.SetBondType(Chem.BondType.SINGLE)
        bond.SetIsAromatic(False)
    for atom in heavy.GetAtoms():
        atom.SetIsAromatic(False)
    pose_file = tmp_path / "pose.sdf"
    Chem.MolToMolFile(heavy, str(pose_file), kekulize=False)

    pose = dd409.load_docked_pose(pose_file, smiles, "CHEMBLX")
    assert pose.GetProp("_Name") == "CHEMBLX__cPOSE"
    assert sum(a.GetIsAromatic() for a in pose.GetAtoms()) == 6
    assert pose.GetNumAtoms() == Chem.AddHs(Chem.MolFromSmiles(smiles)).GetNumAtoms()   # hydrogens are back
    original = heavy.GetConformer().GetPositions()
    restored = pose.GetConformer().GetPositions()[: heavy.GetNumAtoms()]
    assert np.abs(original - restored).max() < 1e-3                    # the coordinates are the pose's


def test_a_pose_file_that_states_atom_valences_still_gets_its_hydrogens(tmp_path):
    """The Open Babel SDF of a docked pose fills the molfile valence column, so RDKit reads every atom as
    having no implicit hydrogens and `AddHs` adds none: the first run of the amended control searched a
    35-atom pose without hydrogens (instead of 70 atoms) and Pharmit perceived no aromatic feature on it."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    smiles = "OC(=O)c1ccccc1"
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=3)
    heavy = Chem.RemoveHs(mol)
    for bond in heavy.GetBonds():
        bond.SetBondType(Chem.BondType.SINGLE)
        bond.SetIsAromatic(False)
    for atom in heavy.GetAtoms():
        atom.SetIsAromatic(False)
    lines = Chem.MolToMolBlock(heavy, kekulize=False).splitlines()
    n_atoms = int(lines[3][:3])
    for i in range(4, 4 + n_atoms):
        line = lines[i]
        lines[i] = line[:48] + "  1" + line[51:]                       # the valence column, as Open Babel writes it
    pose_file = tmp_path / "pose_ob.sdf"
    pose_file.write_text("\n".join(lines) + "\n$$$$\n")

    probe = Chem.MolFromMolFile(str(pose_file), removeHs=True, sanitize=False)
    assert all(a.GetNoImplicit() for a in probe.GetAtoms())            # the situation is reproduced

    pose = dd409.load_docked_pose(pose_file, smiles, "CHEMBLX")
    assert pose.GetNumAtoms() == Chem.AddHs(Chem.MolFromSmiles(smiles)).GetNumAtoms()


POSES = Path(__file__).resolve().parents[1] / "fixtures" / "dd425_pose_loader"
TACRINE_DIMER = "c1ccc2c(NCCCCCSSCCCCCNc3c4c(nc5ccccc35)CCCC4)c3c(nc2c1)CCCC3"   # CHEMBL4208641
BENZIMIDAZOLE = "c1ccc(CCCNc2nc3ccccc3[nH]2)cc1"                                  # CHEMBL2396907
MACROCYCLE = ("CC[C@H]1[C@H]2OC(=O)[C@@](C)(O)[C@H]2[C@]23CC[C@@H]([C@@H]4C[C@H](C)C(=O)O4)N2CCCC[C@H]13")
TACRINE = "Nc1c2c(nc3ccccc13)CCCC2"
ISOPROPENYL = "C=C(C)CN1C(=O)C(=O)c2cc(Br)ccc21"                                    # CHEMBL225169
ACID = "COc1cc(/C=C/C(=O)O)ccc1OCCCCCCN1CCCCC1"                                     # CHEMBL4075021


def _same_compound(mol, smiles):
    from rdkit import Chem

    def flat(m):
        m = Chem.RemoveHs(Chem.Mol(m))
        Chem.RemoveStereochemistry(m)
        return Chem.MolToSmiles(m)
    return (flat(mol) == flat(Chem.MolFromSmiles(smiles))
            and mol.GetNumAtoms() == Chem.AddHs(Chem.MolFromSmiles(smiles)).GetNumAtoms())


def test_the_aromatic_bonds_go_on_the_flat_ring_of_two_equivalent_ones():
    """DD-425: in this real docked pose of a tacrine dimer, the benzo and tetrahydro rings of each half are
    equivalent in the PDBQT pose's single-bond heavy-atom graph, and RDKit's first template match put the
    aromatic bonds on a puckered ring (0.33 A out of plane). The restored aromatic rings must be flat."""
    pose = dd409.load_docked_pose(POSES / "CHEMBL4208641_pose1_raw.sdf", TACRINE_DIMER, "CHEMBL4208641")
    assert _same_compound(pose, TACRINE_DIMER)
    positions = pose.GetConformer().GetPositions()
    rings = pose.GetRingInfo().AtomRings()
    aromatic = [r for r in rings if all(pose.GetAtomWithIdx(i).GetIsAromatic() for i in r)]
    assert len(aromatic) == 4                                          # pyridine and benzo, per half
    assert max(dd409.ring_out_of_plane([positions[i] for i in r]) for r in aromatic) < 0.05
    puckered = [r for r in rings if r not in aromatic]
    assert len(puckered) == 2
    assert min(dd409.ring_out_of_plane([positions[i] for i in r]) for r in puckered) > 0.2


def test_a_pose_with_polar_hydrogens_loads():
    """DD-426: the pose carries Meeko's polar hydrogens; RDKit's AssignBondOrdersFromTemplate sanitised with
    the template's hydrogen count on top of them (nitrogen valence 5) and the compound was dropped."""
    pose = dd409.load_docked_pose(POSES / "CHEMBL2396907_pose1_raw.sdf", BENZIMIDAZOLE, "CHEMBL2396907")
    assert _same_compound(pose, BENZIMIDAZOLE)


def test_a_ring_meeko_cut_for_docking_is_closed_again():
    """DD-426: Meeko docked this compound with a C-C ring bond cut. Open Babel writes the two cut-end carbons
    (type CG0) as unbonded `*` atoms; the template restores them, and the restored bond is a real one."""
    from rdkit import Chem
    from rdkit.Chem import rdMolTransforms

    raw = Chem.MolFromMolFile(str(POSES / "CHEMBL3237634_pose1_raw.sdf"), removeHs=False, sanitize=False)
    assert sum(a.GetAtomicNum() == 0 and a.GetDegree() == 0 for a in raw.GetAtoms()) == 2   # as found
    pose = dd409.load_docked_pose(POSES / "CHEMBL3237634_pose1_raw.sdf", MACROCYCLE, "CHEMBL3237634")
    assert _same_compound(pose, MACROCYCLE)
    lengths = [rdMolTransforms.GetBondLength(pose.GetConformer(), b.GetBeginAtomIdx(), b.GetEndAtomIdx())
               for b in pose.GetBonds() if b.GetBeginAtom().GetAtomicNum() > 1 and b.GetEndAtom().GetAtomicNum() > 1]
    assert max(lengths) < 1.7


def _shuffled_poses(name, tmp_path, n=20):
    """The real pose file rewritten with its atoms in n random orders, so the template matches come in a
    different order each time."""
    import random

    from rdkit import Chem

    raw = Chem.MolFromMolFile(str(POSES / name), removeHs=False, sanitize=False)
    rng = random.Random(11)
    for k in range(n):
        order = list(range(raw.GetNumAtoms()))
        rng.shuffle(order)
        path = tmp_path / f"shuffled_{k}.sdf"
        Chem.MolToMolFile(Chem.RenumberAtoms(raw, order), str(path), kekulize=False)
        yield path


def _double_bond_lengths(pose, elements):
    from rdkit.Chem import rdMolTransforms

    return [rdMolTransforms.GetBondLength(pose.GetConformer(), b.GetBeginAtomIdx(), b.GetEndAtomIdx())
            for b in pose.GetBonds() if str(b.GetBondType()) == "DOUBLE"
            and {b.GetBeginAtom().GetSymbol(), b.GetEndAtom().GetSymbol()} == elements]


@pytest.mark.parametrize("name, smiles, elements, short", [
    ("CHEMBL225169_pose1_raw.sdf", ISOPROPENYL, {"C"}, 1.40),          # C=C 1.345 A, C-CH3 1.504 A
    ("CHEMBL4075021_pose1_raw.sdf", ACID, {"C", "O"}, 1.30),           # C=O 1.216 A, C-OH 1.342 A
])
def test_equally_flat_matches_put_the_double_bond_on_the_short_bond_in_any_atom_order(
        tmp_path, name, smiles, elements, short):
    """DD-425: the two end carbons of an isopropenyl group, or the two oxygens of a carboxylic acid, are
    equivalent in the pose's single-bond graph and equally flat. The double bond goes on the short pose
    bond whatever the atom order: otherwise the methyl sat on the sp2 carbon, or the acid's H was put on
    the carbonyl oxygen and the pose (whose H is on the other one) crashed."""
    for path in _shuffled_poses(name, tmp_path):
        pose = dd409.load_docked_pose(path, smiles, "CHEMBLX")
        assert _same_compound(pose, smiles)
        lengths = _double_bond_lengths(pose, elements)
        assert lengths and max(lengths) < short, (path.name, lengths)


def test_a_missing_bond_away_from_a_ring_cut_stops(tmp_path):
    """DD-426: only bonds to Open Babel's `*` cut-end atoms are restored; any other missing bond refuses."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles(TACRINE))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    heavy = Chem.RWMol(Chem.RemoveHs(mol))
    heavy.RemoveBond(0, 1)                                             # the amine N loses its bond
    for bond in heavy.GetBonds():
        bond.SetBondType(Chem.BondType.SINGLE)
        bond.SetIsAromatic(False)
    for atom in heavy.GetAtoms():
        atom.SetIsAromatic(False)
    pose_file = tmp_path / "pose.sdf"
    Chem.MolToMolFile(heavy.GetMol(), str(pose_file), kekulize=False)
    with pytest.raises(SystemExit, match="not at a Meeko ring cut"):
        dd409.load_docked_pose(pose_file, TACRINE, "CHEMBLX")


def test_a_smiles_that_does_not_match_the_pose_stops(tmp_path):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles("OC(=O)c1ccccc1"))
    AllChem.EmbedMolecule(mol, randomSeed=3)
    pose_file = tmp_path / "pose.sdf"
    Chem.MolToMolFile(Chem.RemoveHs(mol), str(pose_file))
    with pytest.raises(SystemExit, match="does not match the atoms"):
        dd409.load_docked_pose(pose_file, TACRINE, "CHEMBLX")


def test_parse_hits_takes_the_lowest_rmsd_per_compound_over_its_conformers(tmp_path):
    def record(name, rmsd):
        return f"{name}\n  x\n\n  0  0  0  0  0  0  0  0  0  0999 V2000\nM  END\n> <rmsd>\n{rmsd}\n\n$$$$\n"
    path = tmp_path / "hits.sdf"
    path.write_text(record("A__c0", 0.9) + record("A__c7", 0.3) + record("B__c2", 1.1) + record("A__c1", 0.5))
    assert dd409.parse_hits(path) == {"A": 0.3, "B": 1.1}


def test_check_inputs_refuses_a_file_that_is_not_the_one_dd409_records(tmp_path):
    (tmp_path / "compounds.csv").write_text("identifier\nx\n")
    with pytest.raises(SystemExit, match="does not start with"):
        dd409.check_inputs(tmp_path, expected_prefix={"compounds.csv": "2cf2ac57"})


def test_the_real_population_size_is_enforced(tmp_path):
    world = World(tmp_path, planted_sites=True)
    with pytest.raises(SystemExit, match="DD-409 specifies"):
        dd409.load_population(world.export)            # 76 compounds, not 399


def test_missing_training_points_stop_the_run(tmp_path):
    world = World(tmp_path, planted_sites=True)
    rows, y, X, groups, points = _load(world)
    points = [r for r in points if r["identifier"] != "C000"]
    with pytest.raises(SystemExit, match="no pose-1 points"):
        dd409.run_folds(rows, y, X, groups, points, world.matcher())


def test_tanimoto_max_is_the_largest_similarity_to_a_training_active():
    a = np.array([[1, 1, 0, 0], [0, 0, 1, 1]], dtype=np.uint8)
    b = np.array([[1, 1, 0, 0], [1, 0, 0, 0]], dtype=np.uint8)
    assert dd409.tanimoto_max(a, b).tolist() == [1.0, 0.0]


@pytest.mark.slow
@pytest.mark.skipif(not os.path.exists(dd409.PHARMIT_DEFAULT) and "PHARMIT" not in os.environ,
                    reason="a locally built Pharmit is needed")
def test_real_pharmit_groups_conformers_by_compound(tmp_path):
    """Pharmit treats each conformer as a molecule; the script must report one score per compound."""
    from rdkit import Chem, RDConfig
    from rdkit.Chem import AllChem, ChemicalFeatures

    smiles = "OC(=O)c1ccc(cc1)C(=O)NCc1ccccc1N"
    rows = [{"identifier": "AAA", "canonical_smiles": smiles},
            {"identifier": "BBB", "canonical_smiles": "CCCCCC"}]
    sdf = tmp_path / "conformers.sdf"
    counts = dd409.write_conformers(rows, sdf)
    assert counts["AAA"] > 1 and counts["BBB"] > 1

    # a query from AAA's own conformer 0: donor, acceptor and aromatic centres, as DD-385 would write them
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3(); params.randomSeed = dd409.CONFORMER_SEED
    AllChem.EmbedMultipleConfs(mol, dd409.N_CONFORMERS, params)
    factory = ChemicalFeatures.BuildFeatureFactory(os.path.join(RDConfig.RDDataDir, "BaseFeatures.fdef"))
    names = {"Donor": "HydrogenDonor", "Acceptor": "HydrogenAcceptor", "Aromatic": "Aromatic"}
    points, used, atoms = [], {}, set()
    for f in factory.GetFeaturesForMol(mol, confId=0):
        fam, atom = f.GetFamily(), f.GetAtomIds()[0]
        # one feature per family, each on a different atom: Pharmit does not match well when two
        # query points coincide (a hydroxyl is both donor and acceptor), and real queries avoid it
        if fam in names and fam not in used and (fam == "Aromatic" or atom not in atoms):
            used[fam] = True
            atoms.add(atom)
            p = f.GetPos(confId=0)
            points.append({"name": names[fam], "hasvec": False, "x": round(p.x, 3), "y": round(p.y, 3),
                           "z": round(p.z, 3), "radius": 1.1, "enabled": True, "vector_on": 0, "svector": None,
                           "minsize": "", "maxsize": "", "selected": False})
    assert len(points) == 3
    matcher = dd409.PharmitMatcher(nthreads=2)
    matcher.build(sdf, tmp_path / "work")
    hits = matcher({"points": points})
    assert set(hits) == {"AAA"}                                   # hexane has none of the features
    assert hits["AAA"] < 0.05                                     # conformer 0 matches its own query exactly
    titles = []
    new = True
    for line in (tmp_path / "work" / "hits.sdf").read_text().splitlines():
        if new:
            titles.append(line.strip()); new = False
        if line.startswith("$$$$"):
            new = True
    assert len(titles) > 1 and all(t.startswith("AAA__c") for t in titles)   # several records, one score
