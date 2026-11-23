"""
dd207_band_sensitivity.py

DD-207's corpus gate: does declaring an acceptance band on a curated
interaction profile MATERIALLY change ranking or selection on a real
corpus, or does the feature merely parse?

The owner's condition for promoting DD-207 from PROPOSED to IMPLEMENTED
was exactly that question, and explicitly NOT "the parser works". This
script is the record of how it was answered, so the answer can be
re-derived rather than taken on trust.

Method
------
* Real frozen DEKOIS screen output (`interactions.csv` +
  `interactions.summary.csv`), loaded with the package's OWN
  `build_fingerprints`, so the query geometry index is built through
  `geometry_quality.scoring_distance` exactly as production builds it --
  a hydrogen bond therefore carries its donor...acceptor separation, not
  PLIP's H...acceptor one (DD-182). No second interaction path is
  introduced here; that is deliberate.

* The curated profile is derived LABEL-FREE: the most frequently observed
  bandable contacts across the whole screened library, which is what an
  author surveying "what does this pocket actually do" would declare.
  Active/decoy labels are never consulted to build it.

* Arm A -- that profile, presence-only (DD-205 behaviour).
  Arm B -- the same profile with literature-optimum distance bands, the
  same figures `geometry_quality` grades against.

* The two rankings are compared by Spearman rho, by top-k selection
  overlap, and by how many individual scores move.

Enrichment is reported ONLY as a secondary observation, and on these
targets it is not interpretable -- see the warning `main()` prints.

Usage
-----
    python benchmark/dd207_band_sensitivity.py <screen_out_dir> [n_profile]
    python benchmark/dd207_band_sensitivity.py --sweep <campaign_dekois_dir>

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
import statistics
import sys
from pathlib import Path

from dock2md.fingerprint import FeaturePolicy, GeometricBand, InteractionFingerprint
from dock2md.fingerprint_dataset import (
    build_fingerprints,
    read_interaction_rows,
    read_summary_rows,
)
from dock2md.interaction_profile import (
    CURATED_PROFILE_CHEMISTRY_BASIS,
    curated_profile_coverage,
)
from dock2md.retention import parse_feature_key

#: Literature optima, identical to the figures `geometry_quality` grades
#: against. Used as an upper bound (`<=optimum`) -- a deliberately NAIVE
#: band, chosen so the experiment measures the mechanism rather than the
#: authoring skill of whoever picked the numbers.
OPTIMUM = {
    "hydrogen_bond": 3.1,
    "salt_bridge": 4.0,
    "pi_cation": 4.5,
    "halogen_bond": 3.3,
    "metal_complex": 2.4,
    "pi_stacking": 5.5,
}


def load_fingerprints(root: Path) -> list[InteractionFingerprint]:
    fingerprints, _failed = build_fingerprints(
        read_interaction_rows(root / "interactions.csv"),
        read_summary_rows(root / "interactions.summary.csv"),
    )
    return fingerprints


def make_reference(features, bands=None) -> InteractionFingerprint:
    policy = FeaturePolicy.default()
    constraints = ()
    if bands:
        constraints = tuple(sorted((key, band, None) for key, band in bands.items()))
    return InteractionFingerprint(
        identifier="curated", pose=1, score_value=None,
        features=frozenset(features),
        chemistry_basis=CURATED_PROFILE_CHEMISTRY_BASIS,
        ligand_source="curated_profile",
        feature_policy_id=policy.policy_id,
        feature_policy=policy.policy_string,
        constraints=constraints,
    )


def spearman(a: list[float], b: list[float]) -> float:
    """Tie-corrected Spearman rho, so the many equal coverage values
    (coverage is a small set of fractions) do not distort it."""

    def ranks(xs: list[float]) -> list[float]:
        order = sorted(range(len(xs)), key=lambda i: xs[i])
        out = [0.0] * len(xs)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
                j += 1
            average = (i + j) / 2 + 1
            for k in range(i, j + 1):
                out[order[k]] = average
            i = j + 1
        return out

    ra, rb = ranks(a), ranks(b)
    n = len(a)
    ma, mb = sum(ra) / n, sum(rb) / n
    num = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    da = sum((x - ma) ** 2 for x in ra) ** 0.5
    db = sum((y - mb) ** 2 for y in rb) ** 0.5
    return num / (da * db) if da and db else float("nan")


def top_k(scores: dict[str, float], k: int) -> set[str]:
    return {i for i, _ in sorted(scores.items(), key=lambda kv: (-kv[1], kv[0]))[:k]}


def evaluate(root: Path, n_profile: int = 6) -> dict:
    fingerprints = load_fingerprints(root)

    counts: dict[str, int] = {}
    for fingerprint in fingerprints:
        for key in fingerprint.features:
            counts[key] = counts.get(key, 0) + 1
    bandable = sorted(
        (
            (key, n) for key, n in counts.items()
            if parse_feature_key(key).interaction_type in OPTIMUM
        ),
        key=lambda kv: (-kv[1], kv[0]),
    )
    profile = [key for key, _ in bandable[:n_profile]]
    if not profile:
        raise SystemExit(f"{root}: no bandable contacts to build a profile from.")

    bands = {
        key: GeometricBand(
            None, OPTIMUM[parse_feature_key(key).interaction_type],
            True, True, f"<={OPTIMUM[parse_feature_key(key).interaction_type]}",
        )
        for key in profile
    }

    plain_reference = make_reference(profile)
    banded_reference = make_reference(profile, bands)
    plain = {f.identifier: curated_profile_coverage(f, plain_reference) for f in fingerprints}
    banded = {f.identifier: curated_profile_coverage(f, banded_reference) for f in fingerprints}

    ids = sorted(plain)
    changed = sum(1 for i in ids if plain[i] != banded[i])
    k10 = max(1, round(len(ids) * 0.10))
    overlap10 = len(top_k(plain, k10) & top_k(banded, k10)) / k10

    return {
        "target": root.parent.name,
        "n": len(ids),
        "profile": profile,
        "changed": changed,
        "changed_pct": 100 * changed / len(ids),
        "rho": spearman([plain[i] for i in ids], [banded[i] for i in ids]),
        "overlap10": overlap10,
        "plain": plain,
        "banded": banded,
    }


def main() -> None:
    if len(sys.argv) > 1 and sys.argv[1] == "--sweep":
        root = Path(sys.argv[2])
        results = []
        for target in sorted(root.iterdir()):
            screen = target / "screen_out"
            if (screen / "interactions.csv").exists():
                results.append(evaluate(screen))

        print(f"{'target':<12} {'n':>5} {'changed':>16} {'rho':>7} {'top10 overlap':>14}")
        print("-" * 60)
        for r in results:
            print(f"{r['target']:<12} {r['n']:>5} "
                  f"{r['changed']:>6} ({r['changed_pct']:>5.1f}%) "
                  f"{r['rho']:>7.3f} {r['overlap10']:>13.1%}")
        print("-" * 60)
        changed_pct = [r["changed_pct"] for r in results]
        rhos = [r["rho"] for r in results]
        overlaps = [100 * r["overlap10"] for r in results]
        moved = sum(1 for r in results if r["changed"] > 0)
        print(f"targets where a band moved at least one score: {moved}/{len(results)}")
        print(f"scores changed  %: min {min(changed_pct):.1f}  "
              f"median {statistics.median(changed_pct):.1f}  max {max(changed_pct):.1f}")
        print(f"Spearman rho     : min {min(rhos):.3f}  "
              f"median {statistics.median(rhos):.3f}  max {max(rhos):.3f}")
        print(f"top-10% overlap %: min {min(overlaps):.1f}  "
              f"median {statistics.median(overlaps):.1f}  max {max(overlaps):.1f}")
        print(f"  => the selected set changed by "
              f"{100 - max(overlaps):.1f}%-{100 - min(overlaps):.1f}% "
              f"(median {100 - statistics.median(overlaps):.1f}%)")
        return

    root = Path(sys.argv[1])
    n_profile = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    r = evaluate(root, n_profile)
    print(f"target                  : {r['target']}  ({r['n']} ligands)")
    print("curated profile (label-free):")
    for key in r["profile"]:
        print(f"  {key}")
    print(f"scores changed by band  : {r['changed']} ({r['changed_pct']:.1f}%)")
    print(f"Spearman rho(plain,band): {r['rho']:.4f}")
    print(f"top-10% selection overlap: {r['overlap10']:.1%}")

    labels_path = root.parent / "labels.csv"
    if labels_path.exists():
        labels = {}
        for row in csv.DictReader(labels_path.open()):
            identifier = row.get("identifier")
            activity = row.get("activity")
            if identifier is not None and activity is not None:
                labels[identifier] = int(activity.strip() == "1")
        scored = [i for i in r["plain"] if i in labels]
        n_actives = sum(labels[i] for i in scored)
        if n_actives:
            k = max(1, round(len(scored) * 0.01))
            quantum = (1 / k) / (n_actives / len(scored))
            print(f"\nEF1% ({n_actives} actives / {len(scored)}): "
                  f"NOT INTERPRETABLE -- with k={k}, one active entering or "
                  f"leaving the top-{k} moves EF1% by {quantum:.2f}, so every "
                  "attainable value is a small multiple of that. Reported for "
                  "completeness only; it is not evidence that bands help or "
                  "hurt screening.")


if __name__ == "__main__":
    main()
