# C2 failure-injection study: code, frozen inputs and results

Evidence entry `EV-BENCH-312`; protocol and results in `docs/validation/C2_FAILURE_INJECTION_PROTOCOL_2026-11-19.md` and `C2_FAILURE_INJECTION_RESULTS_2026-11-19.md`. This study repeats, at 24 complexes with more fault classes and a third route, the single-complex comparison of `EV-BENCH-289` (`validation/failure_injection/`, which stays as it is).

**Question.** On real protein-ligand complexes with exactly one injected fault per run, does each route that turns a docked or crystal pose into simulation input files stop and name the fault, or complete without a message? Routes: Dock2MD (`md prepare`, tree `ebb6ff3e`), Lemkul's protein-ligand tutorial scripted unchanged (a baseline from the literature), StreaMD 0.6.1 (`--steps 1`), and PoseBusters 0.6.5 (a checker, descriptive).

## Layout

| Path | What |
|---|---|
| `scripts/select_pool.py` | Structure-only eligibility screen of the 85 Astex complexes (rules E1 to E6). |
| `scripts/make_fixtures_c2.py`, `make_fixtures_c2b.py` | Fixture generators: block 1 (seven classes from the negative-control registry) and block 2 (steric overlap, stretched bond, missing side-chain atoms). No tool is run. |
| `scripts/run_c2.py`, `run_c2b.py` | Driver for the four routes (block 2 patches only the case list and key phrases). Resumable. |
| `scripts/run_baseline_c2.sh`, `em.mdp`, `ions.mdp` | The tutorial route (generalised from `validation/failure_injection/baseline/` only in the ligand residue name and the `pdb2gmx -ter` answers, plus one repair for multi-chain topologies). |
| `scripts/bust_one.py` | PoseBusters call. |
| `scripts/analyse_c2.py`, `analyse_c2b.py`, `identity_c2.py`, `ligand_checker.py` | Classification from the logs, tables, and the control-topology ligand-identity check. |
| `data/pool.json` | Output of the pool screen: 29 of 85 eligible; main set 24; reserves. |
| `data/main_set_and_reserve.txt`, `fixture_sites.txt` | The complexes run and the fault sites chosen per complex. |
| `data/SHA256SUMS_*.txt` | Hashes of the frozen scripts, the generated fixtures, and the two amendments. |
| `data/software_manifest.txt` | Tool versions and machine settings. |
| `data/results/` | Generated classification tables for every complex, case and route; analysis output; control identity; summary table. |

## Reproducing

The scripts carry machine-specific absolute paths (a Windows drive mounted in WSL: `/mnt/d/Research_works/Dock2MD/Claude/...` for the Astex download, the pinned Dock2MD tree and the output folder; conda environments under `~/miniconda3/envs/`). Change the `A`, `ROOT`, `ENVD` and `ENVS` constants at the top of `make_fixtures_c2.py` and `run_c2.py` before use. Order: `select_pool.py`, `make_fixtures_c2.py` (then `make_fixtures_c2b.py`), `run_c2.py` (then `run_c2b.py`), `analyse_c2.py`, `identity_c2.py`. The raw run logs (about 1,144 records) are not in the repository; they are on the machine that ran the study and are to be archived with the release.

## What is and is not claimed

See the results file. In short: Dock2MD stopped on all seven fault classes of the registry and on two of the three added classes; it completed silently on steric overlap outside covalent distance, which it is not designed to check. The tutorial baseline completed silently on missing bond orders, chain gaps, undeclared covalent contact and stretched bonds. All faults are on the user's side of StreaMD's documented contract. Faults are single, constructed and obvious; the baseline author is the Dock2MD author; this is not a rate of faults in real studies and not a ranking of tools.
