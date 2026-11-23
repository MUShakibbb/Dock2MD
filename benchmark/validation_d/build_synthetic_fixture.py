"""
Builds a small, throwaway synthetic fixture for run_validation_d.py's
--synthetic-test mode: real-schema data (sliced from real, already-frozen
DD-195 output, guaranteeing valid interactions.csv/comparison.csv columns)
but a tiny subset of compounds, in a NEW directory, never overwriting or
even reading FROM the real campaign root's own output paths for writing --
strictly read-only against the real frozen data, write-only into a fresh
throwaway location.
"""
import csv, os, pathlib, shutil

# Data layout root; override off this machine (issue #119).
DATA_ROOT = pathlib.Path(os.environ.get("DOCK2MD_DATA_ROOT", "/mnt/d/Research_works/Dock2MD"))
REAL_ROOT = DATA_ROOT / "benchmark_data/campaign/DEKOIS"
REAL_EXTRACTED = DATA_ROOT / "benchmark_data/extracted/DEKOIS2"

SOURCE_TARGETS = {"synth_a": "cox2", "synth_b": "alr2", "synth_c": "thrombin"}
N_COMPOUNDS = 20  # small, real subset per synthetic target


def build_fixture(out_root: pathlib.Path) -> pathlib.Path:
    if out_root.exists():
        shutil.rmtree(out_root)
    out_root.mkdir(parents=True)

    pool = {"full_screen_pool": list(SOURCE_TARGETS.keys())}
    import json
    (out_root / "EXPANDED_CANDIDATE_POOL.json").write_text(json.dumps(pool))

    for synth_t, real_t in SOURCE_TARGETS.items():
        td = out_root / synth_t
        td.mkdir(parents=True)

        # pick N_COMPOUNDS real identifiers present in BOTH vina and gnina screen (real intersection)
        vina_ids = [r["identifier"] for r in csv.DictReader(open(REAL_ROOT / real_t / "screen_out" / "comparison.csv"))]
        gnina_ids = set(r["identifier"] for r in csv.DictReader(open(REAL_ROOT / real_t / "gnina_screen_out" / "comparison.csv")))
        chosen = [i for i in vina_ids if i in gnina_ids][:N_COMPOUNDS]
        chosen_set = set(chosen)

        for engine_dir, out_name in [("screen_out", "screen_out"), ("gnina_screen_out", "gnina_screen_out")]:
            src = REAL_ROOT / real_t / engine_dir
            dst = td / out_name
            dst.mkdir(parents=True)
            for fname in ["interactions.csv", "interactions.summary.csv", "comparison.csv"]:
                src_f = src / fname
                dst_f = dst / fname
                with open(src_f) as fin, open(dst_f, "w", newline="") as fout:
                    reader = csv.DictReader(fin)
                    writer = csv.DictWriter(fout, fieldnames=reader.fieldnames)
                    writer.writeheader()
                    for row in reader:
                        if row.get("identifier") in chosen_set:
                            writer.writerow(row)

        # labels.csv, restricted to chosen compounds
        real_labels = {r["identifier"]: r["activity"] for r in csv.DictReader(open(REAL_ROOT / real_t / "labels.csv"))}
        with open(td / "labels.csv", "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["identifier", "activity"])
            for cid in chosen:
                w.writerow([cid, real_labels.get(cid, "0")])

        # ref sdf + receptor pdb, copied as-is (small files, real chemistry)
        shutil.copy(REAL_ROOT / real_t / f"{real_t}_ref.sdf", td / f"{synth_t}_ref.sdf")
        shutil.copy(REAL_EXTRACTED / real_t / "protein" / f"{real_t}_protein.pdb", td / f"{synth_t}_protein.pdb")

        # real gate evidence, copied as-is (redock RMSD + run_manifest for coverage)
        (td / "step0_redock").mkdir(parents=True, exist_ok=True)
        shutil.copy(REAL_ROOT / real_t / "step0_redock" / "validation_report.json",
                    td / "step0_redock" / "validation_report.json")
        for engine_dir in ["screen_out", "gnina_screen_out"]:
            src_manifest = REAL_ROOT / real_t / engine_dir / "run_manifest.json"
            if src_manifest.exists():
                shutil.copy(src_manifest, td / engine_dir / "run_manifest.json")

    return out_root


if __name__ == "__main__":
    p = build_fixture(pathlib.Path(__file__).parent / "synthetic_fixture")
    print(f"fixture built at {p}")
    for t in SOURCE_TARGETS:
        n = sum(1 for _ in open(p / t / "labels.csv")) - 1
        print(f"  {t}: {n} compounds")
