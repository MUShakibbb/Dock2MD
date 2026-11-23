#!/usr/bin/env python3
"""
run_d4_rank.py -- real D4 ranking execution.

Builds CuratedSite/RankingSpec/RankConfig directly in Python (the YAML
`ranking.curated_site` surface was not wired this session -- disclosed,
not hidden) and drives the REAL RankEngine -- the exact same class
`dock2md rank` itself instantiates -- for every defensible target's real,
frozen gnina_screen_out/interactions.csv. D1's rankings are NOT
recomputed; they already exist, real and frozen, from the completed
DD-197 D0-D3 run.

DD-357: the source tree (--repo-root, default: this script's repository),
campaign root and output directory are arguments; they were hard-coded to a
since-removed worktree. The tree actually imported is recorded in
<out-dir>/d4_rank_provenance.json. The D4 ranking marks no reference;
run_d4_analysis.py excludes it by declaration.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from reference_exclusion import DEFAULT_REFERENCE_ID, DEFAULT_REPO_ROOT, collect_provenance  # noqa: E402

DEFAULT_BASE = Path("/mnt/d/Research_works/Dock2MD/benchmark_data/campaign/DEKOIS")
DEFAULT_OUT_DIR = HERE / "validation_d_output" / "rankings"
RESOLVED_SITES = json.loads((HERE / "curated_sites_resolved.json").read_text())


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description="D4 ranking (DD-198).")
    p.add_argument("--repo-root", type=Path, default=DEFAULT_REPO_ROOT,
                   help="Tree whose src/ is imported (default: this script's repository).")
    p.add_argument("--campaign-root", type=Path, default=DEFAULT_BASE)
    p.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    p.add_argument("--targets", nargs="+", default=None)
    args = p.parse_args(argv)

    sys.path.insert(0, str(args.repo_root.resolve() / "src"))
    from dock2md.curated_site_score import CuratedSite  # noqa: PLC0415
    from dock2md.rank_engine import RankConfig, RankEngine, RankError  # noqa: PLC0415
    from dock2md.ranking import RankingSpec  # noqa: PLC0415

    BASE, OUT_DIR = args.campaign_root, args.out_dir
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    SPEC = RankingSpec(
        strategy="weighted_rank_sum",
        metrics=("docking_score", "curated_site_contact_score"),
        primary_metric="docking_score",
        weights=(0.40, 0.60),
    )

    targets = args.targets or sorted(RESOLVED_SITES)
    print(f"D4 real ranking: {len(targets)} targets: {targets}")

    results = {}
    for target in targets:
        entry = RESOLVED_SITES[target]
        if entry["unresolved_resnums"]:
            print(f"  [{target}] note: {len(entry['unresolved_resnums'])} curated "
                  f"residue(s) structurally unresolved -- {entry['unresolved_resnums']} "
                  "(will contribute 0 automatically, not an error).")
        residue_keys = entry["residue_keys"]
        if not residue_keys:
            print(f"REFUSED: {target} has zero resolvable curated residues.", file=sys.stderr)
            return 2
        site = CuratedSite(residues=frozenset(residue_keys))

        interactions_csv = BASE / target / "gnina_screen_out" / "interactions.csv"
        out_csv = OUT_DIR / f"{target}_D4_final_ranking.csv"
        cfg = RankConfig(
            interactions_csv=interactions_csv,
            final_ranking_csv=out_csv,
            spec=SPEC,
            curated_site=site,
            overwrite=True,
        )
        try:
            RankEngine(cfg).run()
        except RankError as exc:
            print(f"REFUSED: {target}/D4 rank failed: {exc}", file=sys.stderr)
            return 2
        results[target] = str(out_csv)
        print(f"  [{target}] OK -> {out_csv}")

    prov = collect_provenance(
        reference_id=DEFAULT_REFERENCE_ID, repo_root=args.repo_root,
        scripts=[Path(__file__).resolve(), HERE / "reference_exclusion.py"],
        dock2md_env=None, argv=sys.argv if argv is None else list(argv),
    )
    prov["reference_excluded_by_construction"] = False  # ranking only; excluded at analysis
    prov["rankings"] = results
    (OUT_DIR / "d4_rank_provenance.json").write_text(json.dumps(prov, indent=2))
    print(f"\nAll {len(targets)} D4 rankings written to {OUT_DIR}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
