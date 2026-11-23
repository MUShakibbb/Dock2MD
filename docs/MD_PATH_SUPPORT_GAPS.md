# MD Path Support Gaps — Verified Audit

**Written 2026-09-02 against `origin/main`.** Every finding below was
verified directly in source by this audit. Where a claim rests on
someone else's report rather than my own check, it is marked
**[unverified]** and should be treated as a hypothesis.

No code was changed. This is a record to work from, not a plan to
execute.

---

## Status as of 2026-09-03

Re-verified against the merged tree at `a3a8028`. The audit below is
preserved as written; this section records what has since changed.

| Gap | Status | Where |
|---|---|---|
| G1 | **open** — confirmed still true | inventory not yet taken (see below) |
| G2 | **recording half closed** — refusal question open | DD-210 |
| G3 | **closed** | DD-210 |
| G4 | **closed** — see the 2026-09-06 correction below | DD-210, DD-202 |
| G5 | **closed — this document is stale on G5** | PR #73 |

**G5 was already closed when this audit was written up.** `ligand_rmsd`
is a wired capability in `analysis_engine.py`, present in both default
capability lists with its own `RMSDSeries` field and a call site passing
`selection=`. §2's G5 entry should be read as historical.

**G2, G3 and G4 were addressed together as one record**, not as three
patches — see DD-210, which takes §1's instruction literally. That record
closes G3 outright, and closes only the *silence* in G2 and G4: the MD
path now writes a `structure_triage` record naming the heteroatoms it
removed, the ions it kept, and DD-201's gate result, **but it still
strips cofactors and still does not recognise `FE2`/`CU1`** — so DD-201's
gate remains blind to an `FE2` site. *(The `FE2`/`CU1` half of that
sentence stopped being true on 2026-09-06 — see the correction below.)*
What was *not* decided there, and remains open for the project owner:

- whether a stripped cofactor should REFUSE rather than be recorded;
- ~~G4's scope — adding `FE2`/`CU1` to a hand-maintained set versus
  deriving the ion inventory from the active force field;~~ **decided
  and implemented by DD-202** — see the correction below;
- §8's question, which is still the load-bearing one: **which
  docking-path refusals should apply to the MD path.** DD-210 closed the
  recording gap; it did not take the refusal inventory §1 asks for. G1
  cannot be closed before that decision, because G1 *is* that decision.

Two further defects were found during this work, both filed and both now
fixed:

- **DD-211** — `_find_binary` in `tests/conftest.py` returned a vina
  binary for any tool it could not find, so a `real_*_bin` fixture handed
  tests the wrong tool instead of skipping.
- **DD-212** — an explicit `ligand.resname` bypassed DD-054D's covalent /
  multi-`MODEL` / altLoc exclusions, which are the only docking-path
  refusals the MD path inherits at all. This upgrades §3's first
  `[unverified]` item to verified. `docs/MD_PATH_REFUSAL_INVENTORY.md`
  carries the full inventory §8 declined to take.

### Correction (2026-09-06) — G4 is closed; this document asserted otherwise

**G4 is closed.** The paragraph above says the MD path "still does not
recognise `FE2`/`CU1`", and that stopped being true when DD-202 merged.
The sentence is left in place rather than rewritten, with a pointer here,
because it was accurate when written and this document's own convention
is to preserve the audit and record what changed.

Verified at run time against `origin/main`, not read off a comment:

```
METALS_COVERAGE_VERSION = "2"   |  len(METALS) = 56
FE2 in METALS: True   (metal_was_covered("FE2", "1") = False)
CU1 in METALS: True   (metal_was_covered("CU1", "1") = False)
```

`FE2` and `CU1` are in `_METALS_V2_ADDED`, so the MD path's
"single-atom residue whose name is in `METALS`" rule now preserves them
instead of stripping them, and **DD-201's gate is no longer blind to an
`FE2` site.** The `metal_was_covered(..., "1") == False` results are the
same fact from the other side: they record that a run made under
coverage v1 genuinely could not see these ions, which is what makes
older results interpretable rather than silently re-based.

**G4's scope question is also decided, not merely deferred.** This
document framed it as "adding `FE2`/`CU1` to a hand-maintained set
versus deriving the ion inventory from the active force field". DD-202
took neither horn cleanly: it completed the set **and** added a test that
re-derives the expected ion residues from the bundled `amber14sb.ff`, so
the constant is checked against ground truth rather than against a
docstring. The set stays hand-maintained — but a hand-maintained set with
a ground-truth test is a different object from the one this document
objected to, which was a capability whose scope was defined by an
unchecked constant.

**The cofactor half of that sentence is still true and still open.** The
MD path continues to strip cofactors, records that it did, and does not
refuse — which is G2's open question (`R10` in
`MD_PATH_REFUSAL_INVENTORY.md`), not G4's.

---

## 1. The organizing finding — an asymmetry, not a backlog

The individual gaps below are real, but listing them as a feature
backlog misses what connects them.

**Dock2MD's scientific refusals accumulated in the docking preparation
path. The MD path, built later, inherited almost none of them.**

The clearest case, verified: `_has_bonded_disallowed_metal`
(`ligand_preparer.py:1526`) refuses a ligand carrying a bonded
transition or post-transition metal, on the explicit reasoning that UFF
"is not a scientifically defensible fallback for coordination chemistry
(DD-040); rejected explicitly rather than silently optimized with an
inappropriate force field."

A repository-wide search finds that function referenced **only within
`ligand_preparer.py`** — two call sites, both in the docking path, zero
callers anywhere in the MD path. The same ligand entering `md run`
directly is never checked.

DD-201's metal-coordination gate is, as far as this audit found, the
**first scientific refusal written natively for the MD path**. That
reframes DD-201: not a one-off discovery, but the first instance found
of something structural.

**Consequence for planning.** The right response is one audit —
enumerate every refusal in the docking path, decide which belong in the
MD path, and place them once — not a series of individual patches. A
patch-per-symptom approach reproduces the same asymmetry with a longer
list.

## 2. Verified gaps

### G1 — No scientific validation of ligand chemistry in the MD path

**Severity: silent incapability.** **Verified.**

`topology_merge.py:180-209` validates *correspondence*: that the
backend's topology has the same atom count and per-position elements as
the docked molecule. It does not validate *suitability*. A ligand
containing boron, silicon, selenium, a bonded transition metal, a
radical or an unusual valence passes through provided the backend
emitted a matching topology.

The refusal that would catch the metal case exists (§1) and is not
reachable from here.

### G2 — Cofactors are stripped silently

**Severity: silent incapability.** **Verified.**

`md_receptor_extraction.py:234-244`:

```python
if record == PDB_HETATM_RECORD and resname not in METALS:
    continue
```

Every non-metal `HETATM` is dropped — no log line, no count, no entry in
any report. Heme, NAD, FAD, ATP and every crystallographic cofactor are
removed undetected.

The asymmetry is stark and inside a single function: metals are reported
through `_report_metal_scan()`, and everything else vanishes without
record. A cofactor-dependent enzyme silently becomes an apo-like system
that runs to completion.

**This is the same defect class DD-201 was created to close**, in the
same module, and it remains open. Given DD-201 now refuses metal systems
it cannot represent, a reviewer noticing both will reasonably ask why
one is guarded and the other is not.

### G3 — DD-201's own gate discards its result

**Severity: silent incapability (reproducibility).** **Verified.**

`metal_coordination.gate_structure()` returns the list of coordinating
sites on both its capable path and its `acknowledge` path
(`metal_coordination.py:487-508`). Both orchestrators call it as a bare
statement and discard the return —
`md_run_orchestrator.py:501-505`, and the corresponding call in
`md_prepare_orchestrator.py`.

Under `policy=acknowledge`, a run proceeds past a coordination the code
itself describes as "not interpretable," and the only trace is a
`logger.warning` on stderr. Nothing reaches `RunManifest` or
`PROVENANCE.md`. **Downstream, that run is indistinguishable from one
that never had a coordinating metal.**

DD-201 exists because `scan_metal_ions` computed a coordination result
and discarded it. Its own gate now does the same. The fix is narrow —
the sites are already returned; this is threading them into the
manifest, not new detection.

### G4 — `FE2` and `CU1` are stripped while documentation claims otherwise

**Severity: silent incapability.** **Verified.**

`constants.METALS` contains `ZN, MG, MN, CA, FE, CU, CO, NI, NA, K, CD,
HG`. `md_receptor_extraction.py:20` documents the set as including
`FE2` and `CU1`. Both are legitimate PDB component IDs (Fe(II), Cu(I)),
and a structure depositing iron as `FE2` has its metal removed by the
same silent rule as G2 — while the docstring says it is preserved.

DD-201's gate inherits this: it keys off `resname in METALS`, so an
`FE2` site is never scanned for coordination and the gate cannot fire.
Filed as **DD-202 [PROPOSED]**, not implemented.

### G5 — Ligand RMSD is unreachable, not absent

**Severity: missing capability.** **Verified.**

`RMSDAnalyzer.run()` accepts a `selection` argument
(`structural_analysis.py:100-120`), defaulting to
`_DEFAULT_RMSD_SELECTION = "protein and backbone"`. A repository search
finds **no call site passing `selection=`** from `analysis_engine.py`,
and no YAML surface for it.

So ligand RMSD is not a missing analyzer — it is an existing analyzer
with an unwired parameter. `ligand_com` (centre-of-mass drift) is
available and is a weaker proxy: a ligand can rotate or partially
dissociate at constant centre of mass.

This matters beyond feature completeness: ligand RMSD is the
conventional pocket-stability metric, and any capability demonstration
or reviewer will expect it.

## 3. Reported but not verified by this audit

Carried from `PROTEIN_LIGAND_MD_SUPPORT_AUDIT.md` and
`APO_AND_COMPLEX_MD_GAP_ANALYSIS.md`. Plausible and consistent with what
was verified, but **not independently checked here**:

- **[unverified]** Covalent/peptide ligand refusals are docking-path
  only and silent in the MD path (`receptor_ligand_extraction.py`).
  Would be a fourth instance of §1's pattern.
- **[unverified]** No COM-motion control; no ligand-only
  temperature-coupling group.
- **[unverified]** Disulfide `-ss` not passed to `pdb2gmx`; missing
  residues unmodelled without warning.
- **[unverified]** No H-bond occupancy analyzer; no error bars across
  replicas; no MM-PBSA.
- **[unverified]** Charge model and multiplicity not overridable (no
  RESP, no spin-state control).
- **[unverified]** `MD_FEATURE_INVENTORY.md` describes GPU support as
  "not configured or exposed anywhere" while device flags reach `mdrun`.
  If correct, that file is unreliable as a scope reference — which
  matters, because it is the document one would naturally cite when
  stating the package's declared limits.

## 4. What is *not* a gap

**Apo (protein-only) MD.** It ships as a first-class system type under
DD-070, with its own template (`md_apo.yaml`), a runnable example, and
integration tests. Its capability set is *derived* from the complex set
(`DEFAULT_APO_CAPABILITIES = DEFAULT_CAPABILITIES - _LIGAND_REQUIRED_CAPABILITIES`)
rather than separately maintained, so the two cannot drift. VAL-014 is a
validated apo corpus system.

Any effort planned on the assumption that apo support is missing would
be wasted.

**Deliberately unsupported cases.** Four corpus entries are
`current_limitation` by design — ligand with no CONECT and no template,
two equally plausible ligand candidates, covalent inhibitor, non-standard
residue with no force-field entry. These exist to verify *loud refusal*
and are not defects.

## 5. Severity model

The distinction that should drive prioritisation:

| Class | Definition | Manuscript risk |
|---|---|---|
| **Silent incapability** | Produces a system that parses, compiles, runs to completion, and cannot represent the chemistry that defines it | **High** — results look valid and are not |
| **Declared limitation** | Refuses loudly, or is documented and behaves as documented | Low — state the scope |
| **Missing capability** | A feature that does not exist; absence is obvious | Low — state the scope |

G1–G4 are silent incapability. G5 is missing capability. The four
`current_limitation` corpus entries are declared limitations.

**A correction to an earlier assessment of mine:** I previously
classified cofactor handling as a declared limitation on the strength of
`MD_FEATURE_INVENTORY.md` describing it as deferred. G2 shows the
*behaviour* is silent stripping, not documented refusal. Declared in a
document and silent in the code is not a declared limitation — it is the
worst combination, because the documentation provides false assurance.

## 6. Prioritisation

**Tier 1 — silent incapability, publication-relevant.**

1. **G2 (cofactors)** — cheapest and most inconsistent with what already
   shipped. Logging alone closes the worst of it; refusal is the fuller
   answer.
2. **G3 (`acknowledge` provenance)** — narrow, and it is DD-201
   reproducing its own founding defect.
3. **G4 (`FE2`/`CU1`)** — DD-202 already written. Note the doc's own
   caution: adding two names fixes two names, while deriving the ion
   inventory from the active force field at runtime removes the
   hand-maintained-set failure mode. Do not import Dock2MD's set into the
   independent O3 oracle, which deliberately includes them so it can
   expose exactly this defect.
4. **G1 (MD-path chemistry validation)** — largest of the four, and the
   one that should be approached as §1's single audit rather than a
   patch.

**Tier 2 — prerequisite for any capability demonstration.**

5. **G5 (ligand RMSD)** — small, and required before a single-arm
   capability run is worth reporting.

**Not now.** MM-PBSA, batch parallelism, tautomer/pKa enumeration,
charge-model overrides, RESP. All real; none load-bearing for the
claims; each is substantial.

## 7. Why Tier 1 is publication-relevant rather than hygiene

The manuscript's claim, as recorded in
`PUBLICATION_ARGUMENT_CHEMISTRY_FIDELITY.md` (moved out of this repository
2026-10-01; recover with
`git show 0e6c22c:docs/PUBLICATION_ARGUMENT_CHEMISTRY_FIDELITY.md`), is that Dock2MD *detects
and refuses the case other pipelines silently get wrong.*

That claim is materially weaker while three other cases are silently
gotten wrong by the same tool, in the same module, with one of them
being the gate's own provenance. Closing Tier 1 changes the claim from a
single well-defended instance to a general property — which is both more
useful and harder to attack.

## 8. Method and limits of this audit

Verified by reading `origin/main` source directly and by
repository-wide symbol searches for call sites. Nothing here was
established by running the pipeline; no MD was run and no fixture was
built. Claims in §3 are attributed and marked unverified rather than
absorbed.

Two limits worth stating. This audit did **not** enumerate every refusal
in the docking path — §1's asymmetry is established by one verified case
and one unverified case, which is enough to motivate the audit but not
enough to size it. And no attempt was made to determine which
docking-path refusals *should* apply to the MD path; that is a scientific
scope decision, not an inventory question.
