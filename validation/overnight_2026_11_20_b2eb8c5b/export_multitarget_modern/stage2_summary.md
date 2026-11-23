# Stage 2 End-to-End Multi-Target Export & Scaffold-CV Summary (`b2eb8c5b`)

| Target | Labelled Matrix (Act/Inact) | Scaffolds | Features | Matrix Cells Exact | Repeat | Custom ID | `LI - L` (95% CI, $p$) | `L` (ECFP4) | `I` (Inter) | MD Occupancy (`id_check`, frames) |
|---|---|---|---|---:|---:|---:|---|---:|---:|---|
| `CHEMBL220` (`4EY7` AChE, `EV-BENCH-265`) | 399 (200/199) | 271 | 67 | baseline | n/a | n/a | -0.007 ([-0.026, +0.013], p=0.49) | 0.904 | 0.717 | `3/3` in `EV-BENCH-267` (`3/3` re-verified on `b2eb8c5b`, repeat `9/9`) |
| `CHEMBL244` (Coagulation factor X (1LPZ)) | 179 (94/85) | 142 | 57 | 20406/20406 | 7/7 | PASS | +0.003 ([-0.009, +0.015], p=0.57) | 0.944 | 0.762 | `1/1` (`matches`, `101` f, repeat 9/9) |
| `CHEMBL2083` (Fatty acid-binding protein 4 (1TOW)) | 128 (64/64) | 77 | 57 | 14592/14592 | 7/7 | PASS | -0.001 ([-0.006, +0.003], p=0.63) | 0.984 | 0.890 | not run (no local CPU MD) |
