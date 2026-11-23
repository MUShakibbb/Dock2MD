# Receptor with the neutron-OBSERVED histidine protonation

**This directory, not `../charmm_gui_upload/`, is the receptor source for the
UOX production campaign.** Passing `../charmm_gui_upload/` as the
`<upload-dir>` of `stage_production.sh` stages the pre-§4.2 receptor and is
refused by `validate_production_configs.py` (DD-234).

| File | md5 | Receptor `ATOM` sha256 |
|---|---|---|
| `complex_monoanion.pdb` (arm 1) | `cc17a94249f10ea239c4bfe8ba06c03c` | `f6c9ec078d65fc87` |
| `complex_neutral.pdb` (arm 2) | `548592bbdd1e995e81e9f6b10b4aaaff` | `f6c9ec078d65fc87` |

Both are byte-identical to the receptors the **qualified 25 ns gate actually
ran with** (`vm_rescue_2026-09-07/rescue/uox_gate/<arm>/complex.pdb`), and are
carried here so the production pipeline no longer depends on an untracked
D:-drive copy. The receptor `ATOM` records are byte-identical between arms —
the sha256 above is the value `docs/EVIDENCE_LEDGER.md` records as the
post-correction receptor.

## What "observed" means here

4N3M is a joint neutron/X-ray structure, so its histidine protonation is
*measured*, not predicted: the deposited deuteriums say which nitrogen carries
the proton. `pdb2gmx` cannot see that — the deuteriums are stripped during
system construction, because no force field names a deuterium (DD-209 is the
ligand-side sibling). Left generic, `pdb2gmx`'s hydrogen-bond heuristic assigns
the tautomers, and it gets **His256** wrong: observed with the proton on ND1
(`HID`), the heuristic puts it on NE2 (`HIE`). His256 is the H of the
K10–T57–H256 catalytic triad that pre-registration §2 names as part of the
system definition.

`experiments/UOX_4N3M/apply_observed_protonation.py` derives the states from
the neutron file and writes them in as `HID`/`HIE`/`HIP`. This is receptor
*preparation* — an input to Dock2MD, the same standing as the conventional
arm's ligand prep — so it enters through the template's ordinary
`input.complex` key: no new config key, no template change, no package change.

## Histidine census (identical in both arms)

| State | ATOM lines | Note |
|---|---|---|
| `HID` | 20 | neutral, proton on ND1 |
| `HIE` | 140 | neutral, proton on NE2 |
| `HIP` | 40 | doubly protonated, +1 |
| `HIS` | 20 | **unobserved, deliberately left generic** |

The 20 remaining `HIS` lines are His104 on each protomer — the one histidine
carrying no D on either nitrogen. Its state is *unobserved rather than known*,
so it is left for `pdb2gmx` and disclosed as the single heuristically assigned
residue (§4.2). **A receptor is not expected to have zero generic histidines**;
it is expected to have *some* explicit states. That is what the DD-234 check
tests.

## Regenerating

The neutron source is **not** in this repository, so these files are the
artifact of record rather than a build product. To re-derive them:

```bash
python experiments/UOX_4N3M/apply_observed_protonation.py \
    <4N3M neutron .pdb> \
    ../charmm_gui_upload/complex_monoanion.pdb \
    complex_monoanion.pdb
```

The mapping is read off the neutron file, never transcribed — a hand-copied
table is one typo away from reintroducing the defect this directory exists to
prevent.

## Do not overwrite

This is the input the qualified gate ran with, and the production campaign is
compared against that gate. If the receptor ever needs to change, add a new
directory rather than editing these files, exactly as the gate superseded its
own generic-`HIS` runs instead of deleting them.
