# DD-425 / DD-426 pose-loader fixtures

Five real docked poses from the R arm of DD-424's evaluation (`EV-BENCH-272`, draw 1), as the frozen
evaluation script wrote them: `obabel -ipdbqt output/poses/<id>_out.pdbqt -l 1 -osdf`. Source:
`/mnt/d/Research_works/Dock2MD/Claude/experiments/pharm_fix_eval_2026-10-22/R_d1/evaluation/d1_ev271/poses/`.
The run is AChE (VAL-010 receptor, DD-370 settings), docked with Vina by `dock2md run` at `b1e1483`.

| File | Compound | Why it is here | sha256 |
|---|---|---|---|
| `CHEMBL4208641_pose1_raw.sdf` | tacrine dimer | DD-425: the old loader put aromatic bonds on a saturated ring | `c86741920d71a2b3ef05f9d9109cf92751faadf07916aabc654f1c3cd7c4e568` |
| `CHEMBL2396907_pose1_raw.sdf` | 2-aminobenzimidazole | DD-426: polar hydrogens; the old loader failed with nitrogen valence 5 | `8d6101878d7dabd534e3acf1e2786de87ab2d8a5b406d2c0b27b80fc72fba06c` |
| `CHEMBL3237634_pose1_raw.sdf` | macrocyclic alkaloid | DD-426: Meeko cut a ring; the cut-end carbons are unbonded `*` atoms | `100fce6e7e38ae472292ecdf821c0ce24aba2541b229e1e743051952d12719ae` |
| `CHEMBL225169_pose1_raw.sdf` | N-isopropenylmethyl isatin | DD-425: the isopropenyl end carbons are an equally flat tie; the C=C must go on the short bond | `aa03b82a97325824838970177a2e101c9fd36692edca092adf560639cce3f83c` |
| `CHEMBL4075021_pose1_raw.sdf` | ferulic-acid ether | DD-425: the acid oxygens are an equally flat tie; the C=O must go on the short bond | `f361dc0838cbc4c767e7501e819414733752991fe463c67742fea818f2bd38f3` |

The SMILES the tests use are the `canonical_smiles` of the same run's `export/compounds.csv`.
