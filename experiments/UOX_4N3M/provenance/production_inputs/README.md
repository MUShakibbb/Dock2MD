# UOX production ligand inputs — preserved byte-identical copies

**Preservation of historical production inputs, 2026-09-29. Not a scientific change to the campaign.** These are
the `reference_ligand.sdf` files the four UOX production trajectories were configured with, copied byte for byte
(`cp -p`) from the staged production set. Nothing was normalised, regenerated or rewritten; the source files
were only read. They are deposited so that the two arms can be defined by, and reproduced from, their actual
inputs (`EV-UOX-007` addendum, `EV-UOX-009` addendum).

**Source:** `D:\Research_works\Dock2MD\uox_production_corrected_2026-09-13\production_configs\<config>\reference_ligand.sdf`
— the set `UOX_4X100NS_RUN_PACKET_2026-09-13.md` designates as "the set to stage".

| config (arm / replica) | species | SHA256 (source = deposited) | independent record tying it to production |
|---|---|---|---|
| `01_arm1_reference_monoanion_r1` | reference: N3 monoanion, net −1, 13 atoms | `3d0290ee4ee78ff34cd95cf44a9f9b67607b8d7c2b9c2401a26f9b5fdd0e1fa7` | md5 `21a6d3873db87678355533a0be122acf`, recorded as the arm-1 ligand input in `UOX_4X100NS_RUN_PACKET_2026-09-13.md` and `UOX_PREFLIGHT_2026-09-13.sh` |
| `02_arm2_conventional_neutral_r1` | conventional: neutral, N3–H, net 0, 14 atoms | `ebfe4c609909016da483bd71f128e0a8358d385bc3b857fe5e7e6221ff333275` | body md5 (after Open Babel's timestamp line) `3ce40f582f8339bef7ad16e66f444840`, recorded for the staged arm-2 ligand in `UOX_ARM2_PROVENANCE_VERIFIED_2026-09-14.md` and `EV-UOX-007` |
| `03_arm1_reference_monoanion_r2` | as 01 | `3d0290ee…` (identical to 01) | as 01 |
| `04_arm2_conventional_neutral_r2` | as 02 | `ebfe4c60…` (identical to 02) | as 02 |

`SHA256SUMS` in this directory lists the deposited files; it equals `sha256sum` of the four source files.

**Producers.** Reference arm: `dock2md reconstruct-ligand` from a neutron-derived chemistry reference.
Conventional arm: `obabel -p 7.4` from the crystal pose under **Open Babel 3.2.1**. The build declared by the
environment files (conda-forge `openbabel` 3.1.1, self-reporting 3.1.0) returns a distinct +1 species from the
same command and input, so the neutral file cannot be regenerated there — which is why the file itself is
deposited. The +1 species is not a UOX arm and was never simulated.
