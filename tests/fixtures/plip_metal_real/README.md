# Real-PLIP metal fixtures (R-4)

Used by `tests/integration/test_r4_plip_metal_ownership_real.py`, the first
test in the repository that drives the `metal_complex` converter in
`plip_runner.normalize_interactions` with **genuine PLIP output** rather than a
stubbed `BindingSiteReport`.

Two of the three structures that test uses are corpus assets already pinned by
sha256 in their `assets.yaml` and are **not** copied here:

| System | File | Metal rows PLIP 3.0.0 produces |
|---|---|---|
| VAL-005 (1CIL) | `validation/systems/VAL-005_1CIL_ETS/inputs/complex_generic.pdb` | 3 × Zn–His, `protein.sidechain` |
| VAL-011 (1OYT) | `validation/systems/VAL-011_1OYT_FSN/inputs/1OYT.pdb` | 2 × Ca–backbone O, `protein.mainchain`; 3 × Ca–water, `water` |

The third is here because no corpus system has a metal *inside* a PLIP ligand,
which is the only way PLIP 3.0.0 emits `location == "ligand"`:

- `2CPP_heme_site.pdb` — cytochrome P450cam (RCSB 2CPP): heme `HEM A 417`,
  camphor `CAM A 422`, and every protein residue within 8 Å of either.
  PLIP 3.0.0 reports 4 × Fe–N(pyrrole) rows at `location == "ligand"` and one
  Fe–CYS357 SG row (the proximal thiolate) at `protein.sidechain`.
  - source: `https://files.rcsb.org/download/2CPP.pdb`,
    sha256 `7f36b382dcbc40cda260728463f709551729202ed79981073ebb218c91b7838e`
    (retrieved 2026-09-28)
  - derived with `python derive_2cpp_heme_site.py 2CPP.pdb 2CPP_heme_site.pdb`
  - output sha256 `5cfa6baf5321f3e762ab9ef3f925b5d69cf6d6279939e9b12834330d47dcf89a`

The derivation renumbers serials consecutively and writes a serial-consuming
`TER`. That is not cosmetic: PLIP 3.0.0 rebuilds its "original" atom ids by
counting atoms and adding one per `TER`, so a gap in the serials or a `TER`
without one makes PLIP's ids stop being the file's serials. The test checks
this for every id by comparing the atom each id resolves to against the
coordinates PLIP itself reports in the same row.
