# Glide test fixtures

- `pc1_chunk_subset_pv.maegz` is a small excerpt (about 180 KB) of a Schrödinger Glide HTVS pose-viewer output file, `PC1_chunk_00004_htvs_pv.maegz` (ZINC compounds docked into PDB entry 6WHA). The file was provided by Asher Brandt, who gave permission for this excerpt to be included here as a parser test fixture. The full file (about 500 MB compressed) is not part of this repository.
- `6wha_receptor.pdb` is the receptor block of the same file, written to PDB. PDB entry 6WHA is public.

What was checked on the full file, and what was not, is recorded in the evidence ledger (`EV-ADAPT-016` to `EV-ADAPT-021`, `EV-BENCH-285`).

Please do not add further third-party data to `tests/fixtures/` without a note like this one that says where it came from and on what terms it may be redistributed.
