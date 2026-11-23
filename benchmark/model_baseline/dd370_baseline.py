#!/usr/bin/env python
"""
DD-370: do docking-interaction features predict AChE activity better than
the ligand's own structure? Specification: docs/decisions (DD-370), fixed
before any of this was computed. This script reads files only and never
imports dock2md, so it checks the package's output rather than reusing it.

  select   build the compound set: every active with a structure, plus an
           equal number of measured inactives drawn at random (seeded) from
           `chembl retrieve`'s inactive SDF; SDF records copied verbatim.
  analyse  repeated scaffold-grouped cross-validation of five feature arms
           (ECFP4 L, interaction fingerprint I, L+I, docking score D, heavy
           atom count H) with one fixed random forest; ROC-AUC per test fold;
           paired contrasts with the corrected repeated-CV t interval.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
import random
import sys
from pathlib import Path

# ----------------------------------------------------------------------
# Fixed by DD-370. Changing any of these after the result is seen is a
# deviation and must be recorded as one.
# ----------------------------------------------------------------------
SELECTION_SEED = 20261014
REPEATS = 5
FOLDS = 5
CV_SEEDS = tuple(20261014 + r for r in range(REPEATS))
SCRAMBLE_SEED = 20261099
ECFP_RADIUS = 2
ECFP_BITS = 2048
RF_PARAMS = dict(n_estimators=500, max_features="sqrt", min_samples_leaf=1,
                 class_weight=None, n_jobs=8)
ARMS = ("L", "I", "LI", "D", "H")
CONTRASTS = (("LI", "L"), ("I", "L"), ("I", "D"), ("I", "H"), ("L", "D"))
PRIMARY = ("LI", "L")
CEILING_AUC = 0.95


def sdf_records(path: Path) -> list[tuple[str, str]]:
    """(title, verbatim record text) for each record, in file order."""
    records, lines = [], []
    with path.open("r", newline="") as handle:
        for line in handle:
            lines.append(line)
            if line.rstrip("\r\n") == "$$$$":
                records.append((lines[0].strip(), "".join(lines)))
                lines = []
    return records


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ----------------------------------------------------------------------
# select
# ----------------------------------------------------------------------


def cmd_select(args) -> int:
    actives = sdf_records(args.actives_sdf)
    inactives = sdf_records(args.inactives_sdf)
    active_ids = [title for title, _ in actives]
    overlap = set(active_ids) & {title for title, _ in inactives}
    if overlap:
        print(f"REFUSED: {len(overlap)} id(s) in both SDFs: {sorted(overlap)[:5]}")
        return 1
    if len(inactives) < len(actives):
        print("REFUSED: fewer inactives than actives; the specified 1:1 draw is impossible.")
        return 1

    drawn = random.Random(SELECTION_SEED).sample(range(len(inactives)), len(actives))
    drawn_inactives = [inactives[i] for i in sorted(drawn)]  # keep file order

    # The SDFs go in their own folder: `run` loads every ligand file in a
    # directory (DD-091), CSV included, so the records must sit beside it.
    ligand_dir = args.out_dir / "ligands"
    ligand_dir.mkdir(parents=True, exist_ok=False)
    (ligand_dir / "actives.sdf").write_text("".join(text for _, text in actives), newline="")
    (ligand_dir / "inactives_drawn.sdf").write_text(
        "".join(text for _, text in drawn_inactives), newline="")
    with (args.out_dir / "selection.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["identifier", "source", "index_in_source"])
        writer.writerows([title, "actives", i] for i, (title, _) in enumerate(actives))
        writer.writerows([inactives[i][0], "inactives", i] for i in sorted(drawn))
    meta = {
        "selection_seed": SELECTION_SEED,
        "actives_sdf": str(args.actives_sdf), "actives_sha256": sha256(args.actives_sdf),
        "inactives_sdf": str(args.inactives_sdf), "inactives_sha256": sha256(args.inactives_sdf),
        "n_actives": len(actives), "n_inactives_available": len(inactives),
        "n_inactives_drawn": len(drawn_inactives),
    }
    (args.out_dir / "selection_manifest.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta, indent=2))
    return 0


# ----------------------------------------------------------------------
# analyse
# ----------------------------------------------------------------------


def load_dataset(export_dir: Path):
    import numpy as np
    from rdkit import Chem
    from rdkit.Chem import rdFingerprintGenerator
    from rdkit.Chem.Scaffolds import MurckoScaffold

    compounds = list(csv.DictReader((export_dir / "compounds.csv").open(newline="")))
    with (export_dir / "features_binary.csv").open(newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        feature_names = header[2:]
        matrix = {row[0]: [int(v) for v in row[2:]] for row in reader}

    rows, report = [], {"excluded": {}}
    for c in compounds:
        reason = None
        if c["in_feature_matrix"] != "1":
            reason = f"status {c['status']}"
        elif c["activity_class"] not in ("active", "inactive"):
            reason = f"label {c['activity_class'] or '(none)'}"
        if reason:
            key = f"{reason} / {c['activity_class'] or 'unlabelled'}"
            report["excluded"][key] = report["excluded"].get(key, 0) + 1
            continue
        rows.append(c)

    generator = rdFingerprintGenerator.GetMorganGenerator(radius=ECFP_RADIUS, fpSize=ECFP_BITS)
    ecfp, scaffolds, heavy = [], [], []
    for c in rows:
        mol = Chem.MolFromSmiles(c["canonical_smiles"])
        if mol is None:
            raise SystemExit(f"STOP: RDKit cannot parse the ChEMBL SMILES of {c['identifier']}.")
        ecfp.append(np.array(generator.GetFingerprintAsNumPy(mol), dtype=np.uint8))
        scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
        scaffolds.append(scaffold if scaffold else f"acyclic:{c['identifier']}")
        heavy.append(mol.GetNumHeavyAtoms())

    y = np.array([1 if c["activity_class"] == "active" else 0 for c in rows])
    X = {
        "L": np.vstack(ecfp),
        "I": np.array([matrix[c["identifier"]] for c in rows], dtype=np.uint8),
        "D": np.array([[float(c["score_value"])] for c in rows]),
        "H": np.array([[h] for h in heavy], dtype=float),
    }
    X["LI"] = np.hstack([X["L"], X["I"]])
    report.update({
        "n": len(rows), "n_active": int(y.sum()), "n_inactive": int(len(y) - y.sum()),
        "n_interaction_features": len(feature_names), "n_scaffolds": len(set(scaffolds)),
    })
    return rows, y, X, scaffolds, report


def run_cv(y, X, groups, labels_override=None, repeats=REPEATS):
    import numpy as np
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.metrics import roc_auc_score
    from sklearn.model_selection import StratifiedGroupKFold

    target = y if labels_override is None else labels_override
    group_ids = {g: i for i, g in enumerate(sorted(set(groups)))}
    g = np.array([group_ids[x] for x in groups])
    folds = []
    for r in range(repeats):
        splitter = StratifiedGroupKFold(n_splits=FOLDS, shuffle=True, random_state=CV_SEEDS[r])
        for f, (train, test) in enumerate(splitter.split(np.zeros(len(target)), target, g)):
            if len(set(target[test])) < 2 or len(set(target[train])) < 2:
                raise SystemExit(f"STOP: repeat {r} fold {f} lacks a class (spec: stop, do not re-seed).")
            entry = {"repeat": r, "fold": f, "n_train": len(train), "n_test": len(test)}
            for arm in X:
                model = RandomForestClassifier(random_state=1000 * r + f, **RF_PARAMS)
                model.fit(X[arm][train], target[train])
                entry[arm] = float(roc_auc_score(target[test], model.predict_proba(X[arm][test])[:, 1]))
            folds.append(entry)
    return folds


def corrected_interval(values, n_test_over_n_train, null=0.0):
    """Mean, 95% interval and two-sided p against `null`, with the corrected
    repeated-CV variance (Nadeau and Bengio 2003; Bouckaert and Frank 2004).
    `null` is 0.0 for a paired delta and 0.5 (chance) for one arm's AUC."""
    from scipy import stats

    k = len(values)
    mean = sum(values) / k
    var = sum((v - mean) ** 2 for v in values) / (k - 1)
    se = math.sqrt((1.0 / k + n_test_over_n_train) * var)
    t = float(stats.t.ppf(0.975, k - 1))
    p = float(2 * stats.t.sf(abs(mean - null) / se, k - 1)) if se > 0 else float("nan")
    return float(mean), float(mean - t * se), float(mean + t * se), p


def cmd_analyse(args) -> int:
    import numpy as np
    import sklearn
    import rdkit

    rows, y, X, groups, report = load_dataset(args.export_dir)
    print(json.dumps(report, indent=2))

    # --- validation before the result is read: label-scrambled control ---
    scrambled = np.array(random.Random(SCRAMBLE_SEED).sample(list(y), len(y)))
    control = run_cv(y, {"I": X["I"], "L": X["L"]}, groups, labels_override=scrambled, repeats=1)
    ratio = np.mean([f["n_test"] / f["n_train"] for f in control])
    control_summary = {arm: corrected_interval([f[arm] for f in control], ratio, null=0.5)
                       for arm in ("I", "L")}
    control_pass = all(lo <= 0.5 <= hi for _, lo, hi, _ in control_summary.values())
    print("scrambled-label control:", {a: [round(v, 4) for v in s] for a, s in control_summary.items()},
          "PASS" if control_pass else "FAIL")

    folds = run_cv(y, X, groups)
    ratio = float(np.mean([f["n_test"] / f["n_train"] for f in folds]))
    arms = {arm: corrected_interval([f[arm] for f in folds], ratio, null=0.5) for arm in ARMS}
    contrasts = {}
    for a, b in CONTRASTS:
        deltas = [f[a] - f[b] for f in folds]
        contrasts[f"{a}-{b}"] = corrected_interval(deltas, ratio)

    out = {
        "spec": "DD-370", "report": report,
        "scrambled_control": {"auc": control_summary, "pass": control_pass},
        "arms_auc": arms, "contrasts_delta_auc": contrasts,
        "primary": f"{PRIMARY[0]}-{PRIMARY[1]}",
        "ceiling_reached": arms["L"][0] >= CEILING_AUC,
        "n_test_over_n_train": ratio,
        "inputs": {name: sha256(args.export_dir / name)
                   for name in ("compounds.csv", "features_binary.csv")},
        "versions": {"python": platform.python_version(), "numpy": np.__version__,
                     "sklearn": sklearn.__version__, "rdkit": rdkit.__version__},
    }
    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / "dd370_result.json").write_text(json.dumps(out, indent=2) + "\n")
    with (args.out_dir / "dd370_folds.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(folds[0]))
        writer.writeheader()
        writer.writerows(folds)
    for arm, (m, lo, hi, p) in arms.items():
        print(f"AUC {arm:>2}: {m:.4f} [{lo:.4f}, {hi:.4f}] p(vs 0.5)={p:.4g}")
    for name, (m, lo, hi, p) in contrasts.items():
        print(f"dAUC {name:>5}: {m:+.4f} [{lo:+.4f}, {hi:+.4f}] p={p:.4g}")
    return 0 if control_pass else 2


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    s = sub.add_parser("select")
    s.add_argument("--actives-sdf", type=Path, required=True)
    s.add_argument("--inactives-sdf", type=Path, required=True)
    s.add_argument("--out-dir", type=Path, required=True)
    a = sub.add_parser("analyse")
    a.add_argument("--export-dir", type=Path, required=True)
    a.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    return cmd_select(args) if args.command == "select" else cmd_analyse(args)


if __name__ == "__main__":
    sys.exit(main())
