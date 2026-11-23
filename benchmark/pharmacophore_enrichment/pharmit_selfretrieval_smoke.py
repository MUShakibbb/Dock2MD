"""Usage: python pharmit_selfretrieval_smoke.py WORKDIR   (needs dock2md importable, RDKit, a built pharmit;
PHARMIT and PHARMIT_LIBS override the default locations).

Hand-made self-retrieval check for a locally built Pharmit (a miniature of DD-409 validation item 1).

Synthetic only: one molecule; the five-feature query is taken from its own conformer 0 (min_support 1.0);
the database holds its 50 ETKDGv3 conformers plus 50 other molecules, a mix of small unrelated molecules
and near-misses that share some but not all of the target's features. No compound of the DD-370
population is used.

It exits non-zero unless: dbcreate and dbsearch return 0, the query has at least one enabled feature,
and at least one target conformer is retrieved. The decoy hit count is REPORTED, not asserted: a
near-miss may legitimately satisfy a query, and the count is information, not a pass condition.
"""
import json, os, subprocess, sys
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import ChemicalFeatures
from rdkit import RDConfig

from dock2md.pharmacophore_query import build_pharmacophore, pharmit_query

WORK = sys.argv[1]
PHARMIT = os.environ.get("PHARMIT", os.path.expanduser("~/tools/pharmit-src/src/build/pharmit"))
PHARMIT_LIBS = os.environ.get("PHARMIT_LIBS", os.path.expanduser("~/miniconda3/envs/pharmit-build/lib"))
os.makedirs(WORK, exist_ok=True)

TARGET = "OC(=O)c1ccc(cc1)C(=O)NCc1ccccc1N"          # acid, amide, two rings, aniline NH2
SMALL = ["CCO", "CC(C)Cc1ccc(cc1)C(C)C(=O)O", "c1ccccc1", "CCN(CC)CC", "CC(=O)Nc1ccc(O)cc1", "C1CCCCC1",
         "CCOC(=O)C", "c1ccc2ccccc2c1", "CC(C)(C)O", "NCCc1ccccc1", "O=C(O)CC(=O)O", "CCCCCCCC"]
NEAR_MISS = ["OC(=O)c1ccccc1", "NCc1ccccc1N", "O=C(NCc1ccccc1)c1ccccc1", "OC(=O)c1ccc(cc1)C(=O)O",
             "OC(=O)c1ccc(cc1)C(=O)NC", "Nc1ccccc1CNC(=O)c1ccccc1", "OC(=O)c1ccc(cc1)CNCc1ccccc1N",
             "OC(=O)c1ccc(cc1)C(=O)NCCc1ccccc1N"]
OTHERS = SMALL + NEAR_MISS          # 20 distinct SMILES, cycled to 50 database entries


def confs(smi, n, seed):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    ps = AllChem.ETKDGv3(); ps.randomSeed = seed
    cids = AllChem.EmbedMultipleConfs(m, n, ps)
    return m, list(cids)


def fail(msg):
    print("FAIL:", msg); sys.exit(1)


# --- query points from conformer 0 of the target (donors, acceptors, aromatic centres) -------------
tm, tc = confs(TARGET, 50, 20261019)
fac = ChemicalFeatures.BuildFeatureFactory(os.path.join(RDConfig.RDDataDir, "BaseFeatures.fdef"))
want = {"Donor": "donor", "Acceptor": "acceptor", "Aromatic": "aromatic"}
rows, seen = [], set()
for f in fac.GetFeaturesForMol(tm, confId=tc[0]):
    fam = f.GetFamily()
    if fam in want and (fam, f.GetAtomIds()[0]) not in seen and sum(r["feature_type"] == want[fam] for r in rows) < 2:
        seen.add((fam, f.GetAtomIds()[0]))
        p = f.GetPos(confId=tc[0])
        rows.append({"identifier": "T1", "pose": "1", "feature_type": want[fam], "x": f"{p.x:.3f}", "y": f"{p.y:.3f}",
                     "z": f"{p.z:.3f}", "partner_x": "", "partner_y": "", "partner_z": "", "feature_key": f"k{len(rows)}",
                     "protein_chain": "A", "protein_resname": "XXX", "protein_resnum": str(len(rows)),
                     "interaction_type": "synthetic"})
res = build_pharmacophore(rows, {"T1"}, "synthetic", min_support=1.0, max_enabled=5)
q = pharmit_query(res)
n_enabled = sum(1 for p in q["points"] if p["enabled"])
json.dump(q, open(f"{WORK}/query.json", "w"), indent=1)
print("query features:", len(q["points"]), "| enabled:", n_enabled)
if n_enabled < 1:
    fail("the query has no enabled feature")

# --- database: 50 conformers of the target + 50 other molecules ------------------------------------
w = Chem.SDWriter(f"{WORK}/db.sdf")
for cid in tc:
    tm.SetProp("_Name", f"TARGET__c{cid}"); w.write(tm, confId=cid)
n_other = 0
for i in range(50):
    smi = OTHERS[i % len(OTHERS)]
    om, oc = confs(smi, 1, 1000 + i)
    if oc:
        om.SetProp("_Name", f"OTHER{i}__c0"); w.write(om, confId=oc[0]); n_other += 1
w.close()
print("database:", len(tc), "target conformers +", n_other, "others,", len(OTHERS), "distinct SMILES (incl.", len(NEAR_MISS), "near-misses)")

env = dict(os.environ, LD_LIBRARY_PATH=PHARMIT_LIBS)


def run(args):
    r = subprocess.run([PHARMIT] + args, capture_output=True, text=True, env=env, cwd=WORK)
    print("$ pharmit", " ".join(args), "-> rc", r.returncode)
    if r.returncode != 0:
        print((r.stdout + r.stderr)[-600:]); fail("pharmit returned non-zero")
    return r.stdout + r.stderr


import shutil
shutil.rmtree(f"{WORK}/db", ignore_errors=True)
if os.path.exists(f"{WORK}/hits.sdf"):
    os.remove(f"{WORK}/hits.sdf")            # a stale file from an earlier run must never be read
run(["--cmd", "dbcreate", "--dbdir", "db", "--in", "db.sdf"])
out = run(["--cmd", "dbsearch", "--dbdir", "db", "--in", "query.json", "--out", "hits.sdf", "--max-hits", "1000", "--nthreads", "2"])
if not os.path.exists(f"{WORK}/hits.sdf"):
    fail("pharmit wrote no hits.sdf")

# one record = title line, then everything up to $$$$; the title is the database molecule's name
titles, new = [], True
for line in open(f"{WORK}/hits.sdf"):
    if new:
        titles.append(line.strip()); new = False
    if line.startswith("$$$$"):
        new = True
target_hits = [t for t in titles if t.startswith("TARGET__")]
other_hits = [t for t in titles if t.startswith("OTHER")]
near = [t for t in other_hits if int(t[5:].split("__")[0]) % len(OTHERS) >= len(SMALL)]
print("hit records:", len(titles), "| target conformers:", len(target_hits), "| other records:", len(other_hits),
      "(of which near-miss molecules:", len(near), ")")
if len(titles) != len(target_hits) + len(other_hits):
    fail("a hit record has an unexpected title")
if not target_hits:
    fail("no conformer of the target was retrieved")
print("PASS: the target is retrieved from its own query")
