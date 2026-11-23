# DD-421 fixture: a real `dock2md run` with `interactions.poses_per_compound: 3`

The four CSVs are the unedited output of one `dock2md run` (2026-10-21). They cover
three AChE compounds (CHEMBL1081032, CHEMBL1082979, CHEMBL1179697) docked with Vina
1.2.5 into VAL-010_4EY7_E20, with `num_modes` 9, `exhaustiveness` 8, `seed` 20261021
and `poses_per_compound` 3. The source was `origin/main` `be2accc`. The run itself
was unaffected by DD-421; only the commands that read its output were.

- `interactions.csv` holds every analysed pose's rows (poses 1-3).
- `interactions.summary.csv` holds one row per compound, for the representative pose (DD-134).
- `interactions.coordinates.csv` is the DD-361 sidecar.
- `final_ranking.csv` is the ranking `run` wrote from memory.

They exist because before DD-421, `rank`, `fingerprint` and `export-dataset` exited 1 on
this output. The test checks that `rank` rebuilds `final_ranking.csv` byte for byte from
the files, against a ranking the pipeline itself wrote rather than one a test built.

The run's directory, with its log and `workflow.yaml`, is
`/mnt/d/Research_works/Dock2MD/Claude/experiments/export_usability_2026-10-21/multipose/`
(outside version control).
