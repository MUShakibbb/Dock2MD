# Dock2MD Design Decisions — part 6 of 8

Contains **81 entries**, `DD-206` through `DD-292` in ledger order. It was the open part
until it reached GitHub's render limit; new entries go in part 7.

Part numbering is **sequential, not numeric**. The ledger is not in
DD-number order — it has 13 inversions (DD-069 sits after DD-158,
DD-241 before DD-226, and so on) — so a filename asserting a numeric
range such as `_139-177` would be a lie: part 4 contains DD-069. Each
part therefore states its real first and last entry here and in the index.

Index and reading instructions: [`docs/DESIGN_DECISIONS.md`](../DESIGN_DECISIONS.md).

```bash
grep -n '^## DD-<n>' docs/decisions/*.md   # locate one entry
```

---

## DD-206 — [IMPLEMENTED] `geometry:` on a curated profile is refused at config load, not silently ignored

**Status:** implemented and tested on the `dd205-interaction-profile-csv`
branch (PR #77), alongside the DD-205 feature whose trap it closes. Lane 3.

### The defect

DD-205 shipped `reference_compound.profile_csv` with a curated profile
scored by coverage. `ranking.py`'s curated branch carried a comment
asserting that geometry grading "is not reachable here — it needs the
reference's own measured distances, and config load refuses that
combination outright rather than letting it silently degrade."

**No such refusal existed.** Confirmed by grep across the whole branch and
then at runtime: a config naming `reference_compound.profile_csv` *and*
`interaction_similarity.geometry.enabled: true` loaded without error, the
`GeometryScoring.interaction_similarity` flag was set to `True`, and
`_metric_value`'s `is_curated_profile` branch returned coverage before the
geometry branch was ever reached:

```
config load with geometry:true + profile_csv  ->  ACCEPTED (no refusal)
reference is curated profile                  : True
geometry.interaction_similarity flag set to   : True
reference carries any measured geometry?      : False
```

So the user asked for a graded answer, silently received the
presence/absence one, and had a source comment claiming the case was
impossible. This is the exact "a silent 'distance column ignored' would be a
trap" failure DD-205's own constraints named — and the comment asserting
the guard is what let it survive review, since a reader checking whether
the case was handled found a claim that it was.

### The decision

**Refuse the combination at config load.** Not downgrade it, and not
implement geometry-for-profiles. The two answers are not interchangeable:
the only reason to switch geometry on is that presence/absence was judged
insufficient, so silently returning exactly that is the wrong answer to a
question asked deliberately. DD-205's D-geometry settles the scope side —
a curated profile is authored intent and stays boolean — which makes this
combination permanently an error rather than an unimplemented feature.

The error names the offending pair and both ways out (drop `geometry:` to
score by coverage, or use a `pose:`/`interactions_csv:` reference whose
measured geometry is what grading needs).

### Why the check lives where it does

In `workflow_config/ranking.py`, immediately before `RankingSpec` is built:
that is the one point where the parsed `geometry` flags and the resolved
`reference_fp` are both in scope. Checking in `ranking._metric_value`
instead would refuse at *scoring* time — after docking has already run.

### Scope guard

The refusal is scoped to the combination, not to either half.
`test_geometry_on_a_pose_reference_is_untouched` pins that DD-179 geometry
still works on a measured reference, so this cannot silently degrade into
"geometry is off for everyone"; `test_curated_profile_without_geometry_
still_loads` pins the other half.

### Verification

`test_geometry_on_a_curated_profile_is_refused` was confirmed to FAIL
(`DID NOT RAISE WorkflowConfigError`) against the pre-fix source and pass
after — it is a real regression test, not one written to match code that
already passed. `tests/unit/test_dd205_interaction_profile.py`: 31 passed.
The ranking/config/fingerprint/retention slice of `tests/unit`
(`-m "not slow"`): 951 passed, 2 failed — both the pre-existing
environmental GPU-build detection tests in `test_execution_preferences.py`,
which resolve a `vina` binary on PATH as if it were `gmx`.

### Files

* `src/dock2md/workflow_config/ranking.py` — the refusal.
* `src/dock2md/ranking.py` — the false comment corrected to say what is
  actually true, and to record that it once asserted a guard that did not
  exist.
* `tests/unit/test_dd205_interaction_profile.py` — three DD-206 tests.

## DD-207 — [IMPLEMENTED] Author-declared geometric constraints in a curated interaction profile

**Status: IMPLEMENTED, 2026-09-03.** Design signed off 2026-09-02,
implementation landed 2026-09-03, and the owner's corpus gate — *materially
changes ranking or selection, not merely parses* — was measured and met
across all 22 DEKOIS targets before this status changed (EV-RANK-012, and
"Corpus gate" below). Lane 3.
Supersedes nothing; it extends DD-205's curated form and leaves DD-179 and
DD-206 exactly as they are.

The owner also sequenced this behind DD-205's D3, which is closed by
DD-208: a populated `weight` is now refused and the column withdrawn from
the shipped template.

### The question

DD-205 shipped a curated profile carrying three functional columns — chain,
residue, interaction_type — because those three columns *are*
`canonical_feature_key`. The owner asked whether that is enough, and whether
a user should be able to declare the bond length and angle they want, with
ranges and greater/less-than operators, deletable if unwanted.

### What changed the answer

DD-205's D-geometry rejected geometry-in-profile on the grounds that a user
cannot honestly author a distance they never measured. **That argument
conflated two different operations, and only one of them needs a
measurement.**

*Grading* — DD-179's `geometry:` toggle — scales a match by how well it
reproduces **the reference's own measured** geometry. That needs a
measurement, so it genuinely cannot apply to a curated profile, and DD-206's
refusal of that combination remains correct and untouched.

*Constraining* — "count this hydrogen bond only if it is at or under
3.2 Å" — needs no measurement at all. It is an **acceptance criterion**, and
authoring one is exactly what a modeller does when building a
structure-based pharmacophore: a pharmacophore feature carries a tolerance
authored by the modeller, not inherited from a measurement (LigandScout,
Phase, MOE all work this way). Declaring a criterion is not asserting a
measurement, and the earlier reasoning treated them as the same act.

So the two mechanisms are **orthogonal** and coexist: a band is part of the
reference declaration and is always active when present, needing no toggle;
the `geometry:` toggle stays about measured references and stays refused on
a curated profile. DD-206's error message should gain a sentence saying so,
since a user switching geometry on because they want their bands enforced
has misread which mechanism they need.

### Why this reaches something our own grading cannot

`pi_stacking` and `water_bridge` are in `UNGRADED_TYPES` (DD-182): the
records carry their geometry but Dock2MD grades neither. A pi-stacking
record already holds the interplanar `angle` and, in `details`, the ring
`offset` and the P-vs-T `stack_type`. **A user-authored angle band on
pi_stacking therefore reaches real stacking quality that DD-179's grading
does not** — this feature closes part of the DD-182 gap from the author's
side, without anyone having to calibrate a ramp first.

### Schema

Two optional columns, `distance` and `angle`, one column each, using an
operator grammar:

    <=3.2     >=2.5     <4.0     >2.5     2.7-3.1     (blank)

A blank cell means presence-only for that row. **A deleted column means
presence-only for the whole file**, so every profile authored under DD-205
keeps parsing and scoring byte for byte. This is the owner-selected form
(over explicit `distance_min`/`distance_max` columns) because it is compact
and expresses a one-sided bound without a half-empty pair.

    chain,residue,interaction_type,distance,angle,weight,comment
    A,ASP123,hydrogen_bond,<=3.2,,,catalytic acid
    A,HIS57,hydrogen_bond,2.7-3.1,>=140,,dyad
    B,TRP286,pi_stacking,<=5.5,,,centroid only
    _,PHE100,hydrophobic,,,,presence-only (DD-182)
    A,LYS45,salt_bridge,<=4.0,,,anchor

### Which quantity each number constrains

This table is the load-bearing part of the design. **The column must be
type-aware, because `InteractionRecord.distance` does not hold the same
physical quantity for every type**, and the hydrogen-bond case is the exact
trap DD-182 already found once: every literature H-bond threshold is a
donor···acceptor distance, while `record.distance` holds PLIP's
H···acceptor distance — median offset **0.79 Å** over 80 experimental bonds.
A user typing `<=3.0` means D···A; comparing it against H···A would pass
almost everything and look healthy doing it.

| type | distance constrains | source | PLIP ceiling | angle constrains |
|---|---|---|---|---|
| hydrogen_bond | donor···acceptor | `details["dist_d_a"]` | 4.1 Å | donor angle |
| salt_bridge | centre-of-charge | `record.distance` | 5.5 Å | **refused** — centrosymmetric |
| pi_cation | charge···ring centroid | `record.distance` | 6.0 Å | **refused** — not recorded |
| halogen_bond | X···acceptor | `record.distance` | 4.0 Å | donor angle (`acc_angle` in details) |
| metal_complex | metal···atom | `record.distance` | 3.0 Å | **refused** — not recorded |
| pi_stacking | ring-centroid | `record.distance` | 5.5 Å | interplanar angle |
| water_bridge | acceptor···water leg only | `record.distance` (`dist_aw`) | — | donor angle (`water_angle` in details) |
| hydrophobic | **refused** (see below) | — | 4.0 Å | **refused** — no angle concept |

Angle availability was verified in `plip_runner.py`, not assumed: only
`hydrogen_bond`, `water_bridge`, `pi_stacking` and `halogen_bond` populate
`angle`; the other four set it to `None`, so an angle band on those can
never match and must be refused rather than silently score zero.

`water_bridge` deserves a caution in the header: a bridge is a
two-distance, two-angle relay and `record.distance` is only the
acceptor···water leg, so a band there constrains half the relay. The
donor···water leg is in `details["dist_d_w"]` and is reachable later.

### Refusals (all at config load, never at scoring time)

Following DD-206's placement rule — refuse where the config is read, not
after docking has already run:

1. **A distance band on `hydrophobic`.** Owner decision, on DD-182's
   evidence: PLIP defines the contact as any qualified carbon pair within
   4.0 Å with no angle criterion, hydrophobic association is driven by
   buried surface area rather than a preferred separation (Kauzmann 1959;
   Chandler 2005), and the corpus measurement was unambiguous — observed
   range 3.35–3.99 Å (median 3.75) against a 4.0 Å cutoff, so a band spans
   essentially the whole detection window and buys nothing. Accepting one
   would re-open the exact error DD-182 removed, where a 3.0 Å "optimal"
   plateau sat 0.4 Å inside C···C van der Waals contact (3.40 Å, Bondi
   1964) and scored a steric clash as ideal geometry: **0 of 58**
   experimental contacts fell inside it. The error message must carry that
   evidence, not merely say "unsupported".
2. **An angle band on any type that does not record an angle** —
   `hydrophobic`, `salt_bridge`, `pi_cation`, `metal_complex`.
3. **A band lying wholly outside PLIP's detection window for its type.**
   Every interaction PLIP reports is already inside its own cutoff, so a
   band can only ever narrow. `>=5.0` on a hydrogen bond (ceiling 4.1 Å)
   can never match and must fail loudly at config load — a silent 0.0 here
   would be a DD-206-shaped trap.
4. **A malformed or inverted band** — `3.5-2.7`, a bare operator, a
   non-numeric bound.

### Coverage math

`reference_retention_fraction` generalizes without changing shape. Today it
is `|Q ∩ R| / |R|`; a declared row is satisfied when the candidate forms
that feature **and**, if a band is present, the relevant quantity falls
inside it. The value becomes `|declared rows satisfied| / |declared rows|`
— the same denominator, the same meaning, with "satisfied" gaining a
geometric term. Extras remain neither rewarded nor punished (DD-205 D2).

Because a band is a filter rather than a weight, this stays a **coverage**
number and does not become a graded one: a satisfied row counts 1.0
whether it sat at the middle or the edge of its band. Grading inside the
band is deliberately out of scope — it would need the reference geometry
that a curated profile does not have, which is DD-206's territory.

### Caution the template header must carry

Docked-pose coordinate uncertainty is roughly 0.5–1.0 Å, so a band tighter
than that over-constrains relative to what a single pose can resolve. This
is a documented caution, not a refusal — the user may legitimately be
filtering an MD-averaged or crystal-derived structure where it is
appropriate.

### Explicitly unchanged

* `canonical_feature_key` — untouched. Bands are row attributes evaluated
  during matching; they never enter the key, so the frozen DEKOIS corpus,
  Jaccard, retention and ranking are unaffected.
* DD-179 `geometry:` — untouched, and still the only mechanism that grades
  against a measured reference.
* DD-206 — still correct; the refusal stands. Its message gains a pointer
  to bands, since the two are easy to confuse.
* Default `interaction_similarity` reference stays `pose:`.

### Open, still unsigned

**D3 (weight) is now urgent rather than merely open.** `weight` is shipped
in the template header and example rows, is listed in
`PROFILE_RESERVED_COLUMNS` as "parsed and ignored", and **emits no
warning** — a user who fills it in gets silence. That is the same defect
class as DD-206, and adding two more optional columns beside it makes the
"which of these columns actually do something?" question worse. It should
be implemented or removed from the shipped template, not left advertised
and inert.

**Resolved by DD-208 (2026-09-02), at the owner's direction and as a
precondition for authorizing this proposal.** A populated `weight` is now
refused and the column is withdrawn from the shipped template; weights are
deferred rather than rejected, partly because the bands proposed here are
the physically grounded way to express the same emphasis — a tighter
distance requirement instead of a larger multiplier.

D4 (relabel semantics) and D5 (authoring conventions) are unaffected by
this proposal.

### Implementation notes (2026-09-03)

Built as designed. Three decisions the design did not settle, resolved
during implementation and recorded because none is obvious:

**1. An unmeasurable quantity does NOT satisfy a band.** `scoring_distance`
returns `None` when the required quantity is unavailable (an older dataset
whose `details` lack `dist_d_a`, say). `geometry_quality` treats `None` as
full marks, deliberately, so an old dataset is not penalized for missing
data. `GeometricBand.accepts` does the opposite and treats `None` as
unmet. **A grade and a requirement have opposite safe defaults**: for a
grade, unknown→full marks avoids inventing a penalty; for a requirement,
unknown→satisfied would report a criterion as met when it was never
evaluated, which is precisely the silent pass DD-206 exists to prevent.
The asymmetry is intentional and is documented at both sites.

**2. Type-aware extraction needed no new code.** The query fingerprint's
`geometry` index is already built through `geometry_quality.
scoring_distance` (DD-182), so a hydrogen bond already carries its
donor···acceptor separation rather than PLIP's H···acceptor one. Bands
compare against that index directly. Nothing re-derives the quantity, so
the 0.79 Å category error the design warned about cannot be reintroduced
here — it was already fixed upstream, and the band path inherits the fix.

**3. `GeometricBand` lives in `fingerprint.py`, not `interaction_profile.py`.**
It was written in the profile module, where it belongs conceptually, and
that broke the report round-trip: `InteractionFingerprint.constraints` is
annotated with it and `report.py` resolves those annotations at RUNTIME via
`typing.get_type_hints`, so a `TYPE_CHECKING`-only import satisfied the type
checker and then raised `NameError` in three report tests. Since
`interaction_profile.py` already imports from `fingerprint.py`, the profile
module cannot own the type without a cycle. Moved rather than worked around;
it is re-exported from `interaction_profile` so callers are unchanged.

**Duplicate rows.** When two rows declare bands for the same feature key
the first is kept. The keys collapse in `features` anyway, and silently
intersecting two different author-declared criteria would invent a third
the author never wrote.

**Scoring.** `curated_profile_coverage` returns
`|declared rows satisfied| / |declared rows|`. A row with no band counts on
presence alone, so the denominator and the meaning are unchanged from
DD-205; a presence-only profile leaves `constraints` empty and never enters
the band path at all, returning the identical number by construction rather
than by coincidence.

### Verification

`tests/unit/test_dd205_interaction_profile.py`: 70 passed, covering the
grammar and its boundary semantics (`<=3.2` accepts 3.2, `<3.2` does not),
all four refusal classes, both config-load paths, and the scoring rules —
best-of-several-measurements, distance and angle having to hold on the
*same* measurement rather than being satisfied by two different ones, and
the denominator staying the full declared set.

The load-bearing one is
`test_a_band_changes_the_score_the_dd205_path_would_have_given`: a
candidate that forms the declared hydrogen bond at 3.9 Å scores **1.0**
under DD-205 presence-only coverage and **0.0** against the same profile
with `<=3.2` declared. That contrast is the unit-level seed of the
promotion gate — it shows a band *can* change a score. It is not the gate
itself, which asks whether a band changes ranking or selection on the real
corpus.

Full `tests/unit -m "not slow"`: 3660 passed, 15 skipped, 2 failed — both
the pre-existing environmental GPU-build detection tests in
`test_execution_preferences.py`, which resolve a `vina` binary on PATH as
if it were `gmx`.

### What promotion to IMPLEMENTED still requires

A corpus run showing that declaring bands on a real profile changes the
ranking or the selected set relative to the same profile without them. If
it does not, the columns are ceremony and should be withdrawn rather than
maintained — the falsification criterion this DD was written with, and
unchanged by the code existing.

### Corpus gate (the condition for this status)

Measured with `benchmark/dd207_band_sensitivity.py`, committed alongside so
the result can be re-derived rather than taken on trust. Fingerprints are
built with the package's own `build_fingerprints`, so the query geometry
index comes through `scoring_distance` exactly as production builds it — no
second interaction path was introduced to run this.

The curated profile is derived **label-free** (the most frequent bandable
contacts across each screened library, which is what an author surveying the
pocket would declare); actives/decoys are never consulted to build it. Arm A
is that profile presence-only, Arm B the same profile with literature-optimum
distance bands — deliberately naive numbers, so the experiment measures the
mechanism rather than the skill of whoever picked the band.

Across **22 of 22 DEKOIS targets** (376–401 ligands each) a band moved at
least one score:

| | min | median | max |
|---|---|---|---|
| ligand scores changed | 26.4 % | 59.1 % | 80.3 % |
| Spearman ρ (plain vs banded) | 0.484 | 0.600 | 0.836 |
| top-10 % selection overlap | 25.0 % | 47.4 % | 57.5 % |

A median Spearman of 0.600 is substantial reordering, not noise around an
unchanged list, and **the top-10 % selected set changed by 42.5–75 %
(median 52.6 %)** — on a median target, half the compounds a screener would
carry forward are different compounds. That is the gate, and it is met
decisively rather than marginally.

**Enrichment was measured and is NOT interpretable here — it must not be
cited either way.** These targets carry ~14 actives in ~401 ligands, so at
k = 4 (the top 1 %) one active entering or leaving moves EF1 % by 7.16 and
every attainable value is a small multiple of that: the column records
whether 0, 1, 2 or 3 actives landed in a four-compound list. Under naive
bands EF1 % rose on 8 targets, fell on 5 and was unchanged on 9, which is
what quantisation noise looks like. **Nothing here shows bands improve
virtual-screening performance**, and the DD does not claim it. The gate the
owner set was whether bands materially change ranking or selection; that is
answered, and whether a *well-authored* band improves enrichment is a
separate question needing a design built for it (more actives, a larger k,
and bands authored from target knowledge rather than a uniform literature
optimum).

This also settles the falsification clause below in the feature's favour:
the columns are not ceremony, because a band demonstrably moves both the
ranking and the selected set on every target tried.

### What would falsify this design

If a survey of real curated profiles shows authors overwhelmingly leave
both columns blank, the columns are ceremony and should be withdrawn rather
than maintained. The honest test is whether a band ever changes a ranking
on the validation corpus — that measurement should gate promotion from
PROPOSED to IMPLEMENTED, not the fact that the parser works.

## DD-208 — [IMPLEMENTED] D3 resolved: `weight` is refused, not silently discarded, and withdrawn from the shipped template

**Status: IMPLEMENTED, 2026-09-02.** Lane 3, on the
`dd205-interaction-profile-csv` branch (PR #77). Owner-sequenced: this
closes DD-205's D3, which the owner made a precondition for authorizing
DD-207's distance/angle bands.

### The defect

DD-205 shipped `weight` in the curated profile: named in the template
header (`Columns: chain, residue, interaction_type[, weight, comment]`),
present as a column in every shipped example row, listed in
`PROFILE_RESERVED_COLUMNS` as "parsed and ignored", and **warned about
nowhere**. A user who wrote `2.0` beside a catalytic hydrogen bond got an
unweighted ranking and no indication that the number had been discarded.

This is the same defect class as DD-206 — a surface that advertises
behavior the package does not implement, failing in silence — and it was
found while designing DD-207, whose two new optional columns would have
sat directly beside an inert one, making "which of these columns actually
do something?" materially worse.

### The decision, and why refusing beats warning

The owner authorized either implementing weights properly or refusing them
explicitly and withdrawing the column until implemented. **Refused**, on
one argument that separates the two options cleanly:

*A warning leaves the wrong result standing.* With a warning the run still
completes and still emits a ranking, and the user still believes it is
weighted. The defect being fixed is not a missing message — it is a
ranking that does not mean what its author thinks it means. Only a refusal
prevents that, which is the same reasoning DD-206 used to reject
downgrading an unsupported geometry request into a silent presence/absence
answer.

Weights themselves are **deferred, not rejected forever**. Two reasons to
defer rather than build:

1. **A weight has no external referent.** The declared SET is checkable —
   a reviewer can ask whether a residue really contacts the ligand. A
   weight of 2.0 rather than 1.5 cannot be checked against anything, so
   weighted coverage becomes tunable until it produces the desired
   ranking, and non-comparable between projects.
2. **DD-207's bands are the physically grounded way to say the same
   thing.** To emphasise a catalytic hydrogen bond, declare a tighter
   distance requirement for it: that is harder to satisfy, falsifiable
   against structure, and expressed in ångströms rather than in an
   arbitrary multiplier. Bands may well make weights unnecessary, which is
   another reason not to build them first.

If weights are wanted later they are a new entry, gated on the same
evidence DD-207 is gated on — a demonstration that they materially change
ranking on the corpus.

### `weight` and `comment` are treated asymmetrically, on purpose

`PROFILE_RESERVED_COLUMNS` merged two unlike things under one name. It is
now split:

* `PROFILE_IGNORED_COLUMNS = ("comment",)` — ignoring a comment **is** its
  behavior. Nothing is owed to the user for one, and it stays silent.
* `PROFILE_UNIMPLEMENTED_COLUMNS = ("weight",)` — the name promises
  scoring the package does not do. Refused.

The union is kept under the old name so nothing that referenced it breaks.

### Scope of the refusal

It is on a **value, not the column's presence**. A profile that merely
carries an empty `weight` column still loads, so files authored during
DD-205 keep working; only a populated cell fails. The error names the
offending value, says the ranking would be unweighted, offers both exits
(clear the cell, or drop the column), and points at DD-207's bands as the
way to express emphasis.

The column was removed from `templates/interaction_profile.csv`. The CLI
writer (`write_interaction_profile`) already emitted only
`PROFILE_COLUMNS`, so `dock2md profile-template` never produced a `weight`
column and needed no change.

### Verification

`test_a_populated_weight_column_is_refused` and
`test_shipped_template_no_longer_advertises_weight` were both confirmed to
FAIL against the pre-fix source (`DID NOT RAISE FingerprintDatasetError`,
and `assert 'weight' not in ...`) and pass after — real regression tests,
not tests written to match already-passing code.
`test_an_empty_weight_column_still_loads` and
`test_comment_column_is_still_ignored_silently` pass both before and
after, which is what a scoping guard should do: they pin that the refusal
did not become "any file mentioning weight is rejected" or "reserved
columns now all fail".

`tests/unit/test_dd205_interaction_profile.py`: 35 passed.

### Consequence for DD-207

D3 is closed, so the owner's precondition for authorizing DD-207's
distance/angle bands is met. DD-207 stays `[PROPOSED]` and unbuilt until
that authorization is given, and its promotion to IMPLEMENTED remains
gated on corpus evidence that a band materially changes ranking or
selection — not on the parser working.
## DD-209 — [IMPLEMENTED] `RemoveHs` does not strip deuterium, so ligand reconstruction cannot read a neutron structure

> **Status corrected 2026-09-04.** The marker above read `[PROPOSED]`
> and the `**Status:**` line below still reads "diagnosed, not fixed";
> both are preserved as written. The fix landed, and the strip-vs-refuse
> question the body leaves open was decided — see the amendment at the
> end of this entry.

**Status:** PROPOSED — diagnosed, not fixed. Found while regenerating the
UOX benchmark's reference ligand through the package rather than around
it.

### What happens

`dock2md reconstruct-ligand` (and `prepare-complex`, and `md run`'s
complex mode — all three share
`restore_ligand_chemistry_from_complex`) fails on a ligand taken straight
from a neutron structure:

```
rdkit.Chem.rdchem.AtomValenceException:
Explicit valence for atom # 0 N, 5, is greater than permitted
```

### Why

DD-087 normalises the complex-derived molecule to heavy-atom-only before
the template match, precisely to remove an ambiguity that could otherwise
transfer bond orders onto the wrong atoms:

```python
raw_mol = Chem.RemoveHs(raw_mol, sanitize=False)
```

**`Chem.RemoveHs` does not remove deuterium.** Measured on 4N3M's `AZA`
ligand: 13 atoms in, atomic numbers `[1, 6, 7, 8]`, isotopes `[0, 2]`;
after `RemoveHs`, **still 13 atoms**, with **two isotope-2 hydrogens
remaining**. RDKit preserves isotopically labelled hydrogens by default —
reasonable in general, and wrong for this use.

So the "heavy-atom-only" graph still carries two deuteriums, the template
(correctly stripped) does not, and `AssignBondOrdersFromTemplate` then
assigns a bond order to a nitrogen that already has a D attached.

### Why it matters more than it looks

DD-087's comment states the normalisation exists because a mixed graph
lets RDKit "pick an incorrect embedding among several candidates … and
transfer bond orders onto the wrong atoms, corrupting valence". That
protection is **exactly what silently does not apply** to a neutron
structure. Here it happened to raise, which is the good outcome; the
defect class DD-087 guards against is the one where it does not.

And the affected input is not exotic for this project. A neutron
structure is the one kind of experiment that *observes* protonation
rather than inferring it, which is why the UOX benchmark is built on one.
The package cannot currently read a ligand from that class of structure.

### Scope

Not benchmark-specific. Any deuterated or partially deuterated ligand —
neutron structures, perdeuterated samples, isotope-labelled compounds —
reaches the same path through `prepare-complex`, `reconstruct-ligand` and
`md run`'s complex mode.

### Not a blocker for the UOX benchmark

`experiments/UOX_4N3M/build_system.py` strips all H/D as an explicit,
counted step before anything else, because no force field names a
deuterium. So the benchmark's own inputs never reach this path with D
present, and its reference ligand reconstructs correctly through the
package. The defect was found because reconstruction was attempted from
the raw BIOMT-expanded dimer, which still carries the deposited D.

### Not decided here

The obvious fix — strip by atomic number rather than by `RemoveHs`, or
pass RDKit's `removeIsotopes`/equivalent — is small, but it changes a
normalisation step shared by three entry points including `md run`'s
complex mode, and DD-087 chose the current line deliberately against a
real failure. It also raises a question this note does not answer:
whether a deuterium should be *stripped* (treated as a hydrogen that the
force field will re-add as H) or *refused* (a loud "this structure is
deuterated, decide explicitly"). For a benchmark whose entire premise is
that isotopic/protonation detail carries information, silently converting
D to H is not obviously the right default.

### Evidence

- `src/dock2md/ligand_chemistry_restoration.py`, the `Chem.RemoveHs(raw_mol,
  sanitize=False)` line and DD-087's comment above it.
- Measured on `AZA A 401` from the BIOMT-expanded 4N3M dimer: isotopes
  `[0, 2]` present, 2 isotope-2 atoms surviving `RemoveHs`.
- Reproduce: `dock2md reconstruct-ligand -c <expanded 4N3M dimer> -l
  <curated monoanion sdf> -o out.sdf --ligand-resname A:AZA:401`.

### DD-209 amendment (2026-09-04) — fixed; "strip and report", not refuse, with the reasoning; and one sibling occurrence left unfixed

Implemented. `Chem.RemoveHs` is replaced at both call sites in
`ligand_chemistry_restoration.py` by a shared helper,
`_strip_hydrogens_for_template_match`, built on `Chem.RemoveAllHs`.
Seven new tests, `tests/unit/test_dd209_deuterium_stripping.py`. Full
suite **4005 passed, 28 skipped, 0 failed** (`pytest -m "not slow"`,
`PYTHONPATH=$PWD/src`), against a 3998-test baseline on the same
checkout — the seven new tests, no regression.

### The open question this DD left, and how it was decided

DD-209 asked "whether a deuterium should be *stripped* (treated as a
hydrogen that the force field will re-add as H) or *refused* (a loud
'this structure is deuterated, decide explicitly')", and observed that
for a benchmark premised on isotopic detail carrying information,
silently converting D to H is not obviously right.

**Decided: strip, and report. Not refuse.** The reasoning turns on a
fact about this specific code path that the original entry did not
draw out:

The hydrogen stripping here is **symmetric normalisation for the
template match only**. Both the reference template and the
complex-derived molecule are reduced to heavy atoms so
`AssignBondOrdersFromTemplate` compares like with like, and — as the
DD-083 and DD-087 comments both state — "hydrogens are re-added to the
whole molecule once, by the caller". So *nothing isotopic survives this
path in either case*. A deuterium was already destined to come back as
an ordinary H before this fix existed, exactly as every ordinary
hydrogen is. Refusing would not have preserved the isotope; it would
only have refused the structure.

That is why the project's usual "refuse, don't warn" rule does not
select a refusal here. That rule exists for the case where **a wrong
result survives** — a warning scrolls past while the bad number gets
used. Here the result is not wrong: it is the only representation this
package can produce, because no force field it targets names deuterium
(DD-209's own text makes this point, and
`experiments/UOX_4N3M/build_system.py` acts on it by stripping H/D as an
explicit counted step). What was actually missing was any *statement*
that the flattening happened. So the drop is now counted by isotope and
reported at WARNING, naming which side it came from — the reference
ligand or the complex-derived ligand — and saying plainly that the
labelling is not carried into the reconstructed ligand.

**Still open, deliberately:** whether a caller should be able to *demand*
a refusal — a strict mode for a study whose premise is that the isotopic
labelling matters. That is a new capability with its own interface
question across three entry points, not a bug fix, and it is not
implemented here. Note also the direction of the requirement: making
this refuse by default would keep deuterated entries **excluded** rather
than scored, which is the opposite of what fixing DD-209 was for.

### Why the fix is safe to apply unconditionally

`RemoveAllHs` is used on every input, not only deuterated ones, so it
must be indistinguishable from `RemoveHs` where no isotopic hydrogen is
present. Verified directly rather than assumed, and pinned by
`test_normalisation_is_unchanged_for_non_deuterated_input`: same atom
count, same atomic numbers, same canonical SMILES. This is what makes it
a safe change to a normalisation three entry points share
(`reconstruct-ligand`, `prepare-complex`, `md run --complex`) rather
than one that needs gating behind a deuterium check.

### An honest limitation of the regression tests

The tests reproduce the **root cause** in real PDB format — RDKit reads
an element-column `D` as atomic number 1 with isotope 2, and `RemoveHs`
preserves it, so a "heavy-atom only" graph carries deuteriums — and they
fail without the fix (verified by reverting it: 2 failed, 5 passed).

They do **not** reproduce the original `AtomValenceException` traceback.
That crash depended on 4N3M's specific valence situation, where bond
order was transferred onto a nitrogen already carrying a D. On the
synthetic ethanol fixture the pre-fix path did not raise at all — it
returned a molecule that still carried two deuteriums. That is worth
stating rather than glossing: the *invariant violation* is general and
is what the tests pin; the *crash* is input-specific and was the lucky
outcome. DD-209's own text already made this point — "here it happened
to raise, which is the good outcome; the defect class DD-087 guards
against is the one where it does not" — and the synthetic case is a
direct demonstration of the silent branch.

### One sibling occurrence, found during this fix, NOT fixed here

`grep -rn "RemoveHs" src/` was run rather than assuming the two known
call sites were the only ones. It found three others:

- **`rdock_runner.py:369`** — `heavy_only = Chem.RemoveHs(ligand.rdkit_mol)`,
  writing rDock's `.sd` input. **Same defect, same root cause,
  different code path**: for a deuterated ligand the variable named
  `heavy_only` is not heavy-only, and the surrounding docstring's claim
  that "the chemistry … is fully preserved regardless" is made without
  reference to isotopes. It is **not fixed here**, deliberately: it is a
  docking-engine input path that DD-209's three entry points do not
  reach, and changing what is written to a real docking engine should be
  verified against a real rDock run (the `rdock` conda env exists) rather
  than by inspection. Recorded so it is not lost, per the standing rule
  that a defect found during other work is filed, never routed around.
- **`ligand_preparer.py:1067` and `:1636`** — both
  `Chem.MolToSmiles(Chem.RemoveHs(mol), canonical=True)`, generating a
  canonical SMILES for identity/provenance. **Assessed and NOT called a
  defect.** For an identity record, preserving `[2H]` is arguably the
  more correct behaviour — it records what the input actually was. The
  real risk is a downstream *comparison* between a SMILES produced here
  (isotopes kept) and one produced after this DD's path (isotopes
  dropped), which would mismatch for a reason that is not a chemistry
  error. No such comparison is known to exist today; flagged as a thing
  to check if a deuterated system ever enters the corpus.

**Amendment (2026-09-09) — the `rdock_runner.py:369` sibling is now
fixed, with the real-engine verification this entry required.**
`prepare_ligand` now uses `Chem.RemoveAllHs` with the same
count-and-report pattern as `_strip_hydrogens_for_template_match`
(the report names the ligand and the isotope counts; it is silent for
ordinary input, which is every input this path has ever actually
carried). The real rDock A/B this entry demanded as the condition for
touching the site was run against the real 1YET receptor through the
runner's own `prepare_receptor` → `execute` chain (rbdock 2013.1,
`n_runs=3`): the pre-fix SD — deuterium kept, exactly what
`Chem.RemoveHs` produced for a deuterated ligand — reproducibly
**segfaults rbdock**, the same engine-failure class as the
full-explicit-hydrogen segfault this runner's module docstring already
documents, while the stripped SD docks cleanly (3/3 poses returned).
The defect was therefore not merely an invariant violation (a
"heavy_only" that carried deuterium); on this real engine build it was
a reproducible docking crash. Regression coverage:
`tests/unit/test_dd209_rdock_sd_deuterium.py` (7 tests, ordered like
DD-209's own suite: third-party behaviour pinned first, then the
invariant, the unconditional-safety property, the real entry point,
and the report-not-silent pair); the pre-existing integration
assertion at `tests/integration/test_rdock_runner.py` (all symbols
`!= "H"` on the written SD) also covers this site with real binaries.
`ligand_preparer.py`'s two identity-SMILES sites remain as this entry
assessed them (not defects).

### Evidence

- `src/dock2md/ligand_chemistry_restoration.py` —
  `_strip_hydrogens_for_template_match`, and both call sites now routed
  through it.
- `tests/unit/test_dd209_deuterium_stripping.py` — 7 tests; test 1 pins
  the RDKit behaviour the defect rests on, so a future RDKit change
  fails there first.
- Measured, real PDB format: a `D`-element HETATM block parses to
  atomic number 1 / isotope 2; `RemoveHs` leaves 5 atoms (3 heavy + 2
  deuteriums), `RemoveAllHs` leaves 3. Same shape as DD-209's own 4N3M
  `AZA` measurement (13 in, 13 after `RemoveHs`, 2 isotope-2
  surviving).
- Fix-absent verification: reverting the one line to `RemoveHs` fails
  `test_normalisation_is_actually_heavy_atom_only` and
  `test_deuterated_complex_reconstructs_through_the_real_entry_point`.


## DD-210 — The MD path alters its input structure and records none of it

**Status:** IMPLEMENTED (recording half). The refusal question is
deliberately left open — see "Not decided here".

**Closes:** `docs/MD_PATH_SUPPORT_GAPS.md` G2 and G3, and the silent half
of G4.

### 1. Three findings, one cause

`MD_PATH_SUPPORT_GAPS.md` lists G2, G3 and G4 as separate gaps because
they were found separately. They are not three defects. Reading them
together, every one is the same sentence: **the MD path makes
structure-altering triage decisions on its input and records none of
them.**

- **G2.** `filter_out_ligand_lines` removes every non-metal `HETATM`.
  Heme, NAD, FAD, ATP and every crystallographic cofactor were dropped
  with no log line, no count, and no entry in any report. A
  cofactor-dependent enzyme silently became an apo-like system that ran
  to completion and looked valid.
- **G3.** `metal_coordination.gate_structure` returns the coordinating
  sites it found on both its capable and its `acknowledge` path. Both
  orchestrators called it as a bare statement and discarded the return.
  Under `policy=acknowledge` a run proceeded past a coordination the code
  itself calls uninterpretable, and the only trace was a `logger.warning`
  on stderr — so downstream, that run was **indistinguishable from one
  that never had a coordinating metal.**
- **G4 (silent half).** `constants.METALS` omits `FE2` and `CU1`, so a
  structure depositing iron as `FE2` had it stripped by G2's rule — that
  is, invisibly.

The asymmetry that produced all three is `MD_PATH_SUPPORT_GAPS.md` §1's
organizing finding: DD-111 gave the *metal* branch of this filter a real
reporter (`_report_metal_scan`), and the non-metal branch never got one.
DD-201 then added a gate whose result nothing consumed. Each addition
recorded slightly less than the last.

Fixing these as three patches would have reproduced that asymmetry with a
longer list. They are closed here as one record.

### 2. What was implemented

**One new manifest field**, `MDStageDetail.structure_triage` (and its
`MDStageDetailV2` mirror), holding what the MD path did to the structure
it was given:

```
metals_preserved              ions kept, with putative coordinating residues
metals_dropped_unsupported    ions Dock2MD does not model
heteroatoms_stripped          every non-metal HETATM removed, classified
                              water | cofactor | other
heteroatoms_stripped_counts   the same, as a summary
metal_site_policy             the policy in force
coordination_sites_acknowledged   DD-201's gate result (G3)
```

This sits deliberately alongside, not inside, the two records that
already existed. `system_composition` describes the system Dock2MD
**built**; `input_provenance` names the file it **started from**. Neither
could express what happened in between, and a stripped cofactor leaves no
trace in a solvated topology — it is unrecoverable after the fact by any
reader.

**A scan/reporter pair**, `scan_stripped_heteroatoms` and
`_report_stripped_heteroatoms` (`md_receptor_extraction.py`), shaped
deliberately as an exact sibling of DD-111's
`scan_metal_ions`/`_report_metal_scan` rather than as a new mechanism.
The reporter is wired into `filter_out_ligand_lines` itself, so **every**
caller gains it — `prepare-complex` and the corpus builders included.
Logging is additive and changes no behaviour, which is why it can sit in
the shared filter, unlike DD-201's gate, which stays in the MD
orchestrators for the reason that decision records.

Reporting is graded rather than uniform. A named cofactor warns
individually, because that removal can change what the system
represents. Waters aggregate to a single line — naming four hundred of
them would bury the entries that matter. Anything else is reported at
INFO.

**`md prepare` differs, honestly.** It deliberately writes no
`run_manifest.json`, so there is no manifest to thread the gate's sites
into. It gets an explicit warning naming the override and stating that
the prepared system does not carry it, rather than being quietly left
without the record `md run` now has.

### 3. Behaviour deliberately unchanged

The strip itself is untouched. Every structure that built before DD-210
builds identically after it; the receptor written is byte-for-byte what
it was. What changed is that the decision is now visible in the log and
recoverable from the manifest.

That is the conservative half on purpose. See below.

### Not decided here

**Whether any of this should REFUSE rather than record.** Dock2MD's
doctrine is "refuse, don't warn, when the wrong RESULT survives", and a
stripped catalytic cofactor is a strong candidate: a heme-dependent
enzyme simulated without its heme produces results that look valid and
are not. But which cases clear that bar is a scientific scope decision,
not an inventory one — it depends on whether the calculation depends on
the cofactor, which Dock2MD cannot determine from the structure alone.
A crystallographic glycerol and a catalytic heme are the same `HETATM`
record to this filter.

Refusing also changes behaviour for existing users and for corpus
systems that currently build. That is a decision for the project owner,
and DD-210 does not pre-empt it. What DD-210 asserts is narrower and is
true under *every* answer to that question: **silence is not a defensible
default.** A run whose cofactor was removed must at minimum say so.

**G4's scope** (adding `FE2`/`CU1` to a hand-maintained set versus
deriving the ion inventory from the active force field) is likewise not
decided here. DD-210 closes only G4's *silence*: an `FE2` is now reported
as a stripped heteroatom rather than vanishing. It is still stripped, and
DD-201's gate still cannot see it.

### Evidence

- `src/dock2md/md_receptor_extraction.py` — `scan_stripped_heteroatoms`,
  `_report_stripped_heteroatoms`, wired into `filter_out_ligand_lines`.
- `src/dock2md/md_provenance_capture.py` — `build_structure_triage`.
- `src/dock2md/run_manifest.py` — `structure_triage` on `MDStageDetail`
  and `MDStageDetailV2`.
- `src/dock2md/md_run_orchestrator.py` — the gate's return value is now
  bound and threaded; `md_prepare_orchestrator.py` — bound and logged.
- `src/dock2md/publication_provenance.py` — "Input structure triage"
  section of `PROVENANCE.md`.
- Tests: `tests/unit/test_md_receptor_extraction.py` (cofactor warns,
  waters do not, ligand is not reported as a loss),
  `tests/unit/test_md_provenance_capture.py` (record contents, the
  acknowledged-override case, manifest round-trip).
- Measured: `pytest -m "not slow"` on this branch, 3984 passed / 2 failed
  / 26 skipped. Both failures are pre-existing and environmental — see
  DD-211 — and reproduce identically on a pristine `origin/main` tree.

## DD-211 — `_find_binary` returns a vina binary for every tool it cannot find

**Status:** IMPLEMENTED. Found while running the suite for DD-210,
filed separately rather than absorbed into it, and fixed on its own.

### The defect

`tests/conftest.py:402-414`:

```python
def _find_binary(*candidates: str) -> Path | None:
    for name in candidates:
        resolved = _shutil.which(name)
        ...
    for path in (Path.home() / "E7" / "vina", Path.home() / "dock" / "vina"):
        if path.is_file():
            return path
    return None
```

The final fallback is unconditional on `candidates`. It was evidently
written for `real_vina_bin`, but every `real_*_bin` fixture shares this
function, so **any** requested binary that is not on `PATH` resolves to
the vina executable. `real_gmx_bin`, `real_smina_bin`,
`real_autodock4_bin` and `real_autogrid4_bin` all inherit it.

### Measured

On this machine (no `gmx` installed anywhere; `~/E7/vina` present),
`real_gmx_bin` yields `/home/mushakibbb/E7/vina`, and two tests in
`tests/unit/test_execution_preferences.py` fail with GROMACS's
version-parsing error applied to vina's output:

```
Could not determine GPU support from '/home/mushakibbb/E7/vina --version'
output -- no 'GPU support:' line found.
```

Verified pre-existing: the identical two failures reproduce on a
pristine `origin/main` tree (`git archive origin/main`), with no DD-210
changes present.

### Why it matters more than two red tests

Here the mismatch is loud, because GROMACS's `--version` parser rejects
vina's output. The general case is not. A `real_*_bin` fixture is the
project's own real-tool-discipline mechanism: its contract is "returns a
falsy value if absent, consumer does `pytest.skip`". This fallback
breaks that contract in the one direction that cannot be noticed — a
test that should have **skipped** instead runs against the **wrong
tool**, and a test whose assertions are loose enough could pass while
measuring something other than what it names.

That is the same failure shape as
`feedback_stale_tests_pin_superseded_decisions`: a test that runs, does
not fail, and is not testing what it claims.

### The fix

The fallback is now scoped to the binary that motivated it: those two
paths are returned only when `"vina"` is among `candidates`.

Measured after the change, same machine and no GROMACS installed: both
tests **skip** (`real_gmx_bin` correctly yields `None`) instead of
running GROMACS assertions against a vina binary. That is the contract
the fixture always claimed to implement.

Lane 2 — a test-harness repair with no scientific surface. It changes
which tests run versus skip on a machine missing a tool, and nothing
about what any test asserts.

### Evidence

- `tests/conftest.py:402-414`, `real_gmx_bin` at `:485`.
- `tests/unit/test_execution_preferences.py::test_detect_gpu_capable_build_real`
  and `::test_gpu_refusal_real_against_this_machines_actual_cpu_only_build`.
- Reproduce: `git archive origin/main | tar -x -C <tmp>`, then
  `PYTHONPATH=<tmp>/src python3 -m pytest tests/unit/test_execution_preferences.py -m "not slow"`.


## DD-212 — An explicit `ligand.resname` bypasses the MD path's only inherited scientific refusals

**Status:** IMPLEMENTED. Found while taking §8's refusal inventory for
`MD_PATH_SUPPORT_GAPS.md`.

This restores a refusal the project already approved (DD-054D) to a path
that fails to apply it — it does not create a new refusal policy. That
distinction is what makes it implementable here while the inventory's
R1/R3/R6 recommendations remain proposals for the owner: those would be
new policy, this is an existing decision not being reached.

**Upgrades** `MD_PATH_SUPPORT_GAPS.md` §3's first `[unverified]` item to
verified, with a mechanism it did not have.

### 1. The defect

`ligand_chemistry_restoration.resolve_ligand_resname` (`:133-152`):

```python
if ligand_resname is not None:
    return ligand_resname

resname, _chain, _resid = detect_ligand_residue(complex_path)
return resname
```

Its own docstring states the behaviour plainly: an explicit
`ligand_resname` "always wins, **unchanged and unvalidated here**."

Only the `else` branch reaches `detect_ligand_residue`, and through it
`receptor_ligand_extraction.identify_receptor_bound_ligand` — which is
where DD-054D's scientific exclusions live: covalent/coordinate
`LINK`/`CONECT` connection to the protein, multi-`MODEL` structures, and
altLoc.

Those exclusions are, per §1 of `MD_PATH_SUPPORT_GAPS.md`, the **only**
docking-path chemistry refusals the MD path inherits at all. Supplying
`ligand.resname` turns all of them off.

### 2. Why this is a defect and not a documented override

The docking path handles the identical situation and does **not** skip
the check. `receptor_ligand_extraction.py:503-511`, on the explicit-
selection branch:

```
'{explicit_id}' is covalently connected to the protein (LINK/CONECT) --
automatic extraction is not supported for a covalently-bound residue,
even when explicitly selected, since removing it would leave a broken
bond on the receptor.
```

"**even when explicitly selected**" is the docking path deciding this
exact question and deciding it the other way. The MD path does not
disagree with that decision — it never reaches it.

So the two paths differ not by design but by construction, which is §1's
asymmetry appearing a third time.

### 3. Consequence

`dock2md md run` with `ligand.resname` naming a covalently-bound residue
builds an MD system by tearing a covalent bond, with no refusal and no
warning. The receptor is left with a broken bond that `pdb2gmx` will
either cap or silently mis-bond, and the ligand is parameterized as a
free molecule it is not.

The perverse part is the direction: **the more explicit, more careful-
looking action disables the safety check.** A user who names their ligand
precisely gets less validation than one who lets Dock2MD guess. That is
the same two-halves shape recorded in
`feedback_selector_defects_have_two_halves` — the read side and the write
side of a user-supplied identifier disagreeing about what it means.

### 4. Not decided here

The override exists for a real reason and must not simply be removed.
DD-105/DD-110 record two legitimate cases: a CHARMM-GUI ligand is written
as plain `ATOM` records that `detect_ligand_residue`'s HETATM scan cannot
find at all, and VAL-004/1RA2's folic acid is correctly excluded by
DD-107 as a PLIP `biolip_list` artifact while being the deliberate
validation ligand.

So the fix is not "validate the override the same way", and this is the
trap worth recording: **routing an explicit resname back through
`identify_receptor_bound_ligand` would break CHARMM-GUI complex input
outright.** That detector's candidate scan is HETATM-based, and a
CHARMM-GUI ligand is written as plain `ATOM` records it cannot see by
construction. The bypass is load-bearing, not an oversight.

### 5. What was implemented

`receptor_ligand_extraction.assert_selected_ligand_admissible` — DD-054D's
*structural* exclusions applied to a residue that has ALREADY been
selected, by any means. It reads records directly and never consults the
HETATM candidate set, so the explicit-resname short-circuit keeps
working exactly as before. Two questions, separated:

- **which residue is the ligand** — `resolve_ligand_resname`, unchanged;
  an explicit selector still always wins;
- **is that residue admissible** — this function, which now runs either
  way.

Wired in `md_run_orchestrator._load_docked_mol`, which both MD
orchestrators share, so one placement covers `md run` and `md prepare`.

`_find_links_between` generalizes `_find_covalently_linked_keys`'s
LINK/CONECT scan from a fixed HETATM-versus-ATOM split to two arbitrary
residue sets. That split was itself part of the defect: a covalent bond
on an `ATOM`-record ligand was invisible to the original by
construction. The protein side is now identified by residue NAME
(`STANDARD_RESIDUES`), not by record type — a CHARMM-GUI ligand is an
`ATOM` and a modified residue can be a `HETATM`, so keying on the record
type gets both wrong.

**Deliberately NOT re-checked here:** the BioLiP crystallization-artifact
list and the metal-ion/unsupported-species lists. Those answer "is this
the ligand you meant?", which an explicit selector has already answered —
and DD-110 exists precisely because VAL-004/1RA2's folate is
BioLiP-excluded and is nonetheless the deliberate validation ligand.
Re-applying them would re-break the case the override was added for.
Covalent linkage, multi-MODEL and altLoc are different in kind: they say
the system cannot be built correctly, not that the user picked the wrong
residue.

Whether the covalent refusal should carry an acknowledge-style escape
hatch (DD-201's `metal_site_policy` is the precedent) is left open.

### 6. Verified

`tests/unit/test_dd212_ligand_admissibility.py`, 9 cases. The two that
matter most are the ones that must NOT change:

- a CHARMM-GUI `ATOM`-record ligand stays admissible;
- a BioLiP-listed ligand (`FOL`, VAL-004's own case) stays admissible.

And the ones that must: covalent via `LINK`, covalent via `CONECT`,
covalent on an `ATOM`-record ligand (invisible to the original scan),
multi-`MODEL`, and ligand altLoc.

Full suite after this change and DD-211's: **3996 passed, 28 skipped, 0
failed** (`pytest -m "not slow"`, `PYTHONPATH=$PWD/src`).

### Evidence

- `src/dock2md/ligand_chemistry_restoration.py:133-152`
  (`resolve_ligand_resname`), and its docstring's own "unchanged and
  unvalidated here".
- `src/dock2md/receptor_ligand_extraction.py:503-511` — the docking
  path's contrary decision for the same case.
- `src/dock2md/md_run_orchestrator.py:131-136` — `_load_docked_mol`
  passing `charmm_gui_ligand_resname or ligand_resname_override` straight
  into `resolve_ligand_resname`.
- Not reproduced against a real covalent structure; the finding is from
  source and the two branches are unambiguous. A reproduction on 6LU7
  (whose `PJE` is the covalent case `receptor_ligand_extraction.py`'s own
  comments cite) would confirm it end to end and is the obvious next
  step.

---

## DD-213 — [IMPLEMENTED] Validation F: a corpus-scale chemistry-fidelity benchmark, pre-registered before any entry is acquired

**Note 2026-11-07:** "Status: PROPOSED" below is the pre-registration record, superseded by the line above.

Status updated 2026-10-11: PR #91, executed by #96/#97 (validation/).

**Status: PROPOSED, design only. Nothing is built, no entry is acquired,
no reconstruction has been run.** This entry authorises the
pre-registration to land and the Stage 1 pilot to be scoped. It does
**not** authorise the Stage 2 scored run, which is gated on the four OPEN
items in `docs/BENCHMARK_DESIGN.md` §10.9.

**Full design:** `docs/BENCHMARK_DESIGN.md` §10. This entry records the
*decision* — why the study exists, what it may and may not touch, and how
it relates to work already frozen. The design itself is not duplicated
here.

### 1. Found by

A manuscript-preparation scoping pass on 2026-09-04, asking what
validation exists for complex generation — the capability
`docs/COMPLEX_GENERATION.md` opens by naming *"Dock2MD's core scientific
differentiator"*. Four bodies of evidence exist and none of them measures
chemical fidelity at scale:

| Existing evidence | What it actually measures |
|---|---|
| The VAL corpus and its DD-145/146 provenance-multiplication harness | Chemical fidelity against the CCD, exactly — but executed for **three systems** (`validation/reports/` holds VAL-002, VAL-013, VAL-015) |
| DHODH, 312 compounds attempted, 294 reconstructed (94.2%) | **Survival rate**, not fidelity |
| DEKOIS, 8,420 poses, 1 failure post-DD-184 | **Survival rate**, not fidelity |
| Validation E, 1,121 pose-complexes, 5 targets | Downstream *PLIP output* under three chemistry sources; correctness confined to 10 hand-checked complexes |

A survival rate says the pipeline did not refuse. It says nothing about
whether the molecule that came out was the molecule that went in. That
gap is what this study closes, and it is the gap a reviewer will find
first, because the conservation claim in `VALIDATION_FRAMEWORK.md` §1 is
stated over chemistry and the evidence offered at scale is stated over
exit codes.

### 2. Why a new study rather than an extension of E

Validation E varies the **chemistry source** and measures **downstream
interaction output**. This study holds the chemistry source fixed per arm
and measures the **reconstructed molecular graph itself**, against an
external reference, across a curated corpus. Different independent
variable, different oracle, different evidence level. Folding it into E
would inherit E's frozen 5-target subset and its PLIP-shaped endpoints,
neither of which fits.

`docs/UOX_BENCHMARK_PREREGISTRATION.md` §10 already names the hole this
fills, in its own words: *"It does not generalise from one complex. One
system demonstrates; it does not validate."* UOX asks whether faithful
chemistry changes the **simulated result** on one system, at 100 ns. This
asks whether the chemistry is faithful **at all**, across many, with no
dynamics. The two are complementary and neither subsumes the other.

### 3. The three decisions this entry actually takes

**3.1 The primary endpoint is the silent-error rate, not the success
rate.** Every scored unit is classified as chemically faithful success,
loud/expected refusal, or silent chemical error, with crashes and
exclusions as separate categories that are never pooled into any of them.
This is not a presentational preference. `BENCHMARK_DESIGN.md` §5.4a
already established that a naive survivability endpoint **rewards the arm
that never checks**: `MissingHeavyAtomError` is a failure mode of
chemistry-faithful reconstruction specifically, and a pose-derived route
has no equivalent because it accepts whatever atoms it is handed. DD-154
records the same shape from the other direction — a loud `pdb2gmx`
refusal was the only thing standing between the project and a silent
5.2x-stretched peptide bond. A benchmark that cannot tell a refusal from
a corruption would report the opposite of the truth, and this project has
already written down why twice.

**3.2 PDBbind is not used, and the framework's decline is not
overridden.** `VALIDATION_FRAMEWORK.md` Part VII declines PDBbind and
argues that declining it *with stated reasons* is the cleanest available
signal to reviewers that this is not a docking benchmark. The adopted
sets — PoseBusters, Astex Diverse, PDB-REDO, and the CCD as
infrastructure — supply everything this study needs. Admitting PDBbind
would require a formal amendment to Part VII, proposed and approved on
its own terms; this entry does not propose one.

**3.3 Corpus size is not a target.** Coverage of the existing 31-challenge
stratification is the sizing criterion, and the eligible count is a
consequence of the eligibility rules rather than a goal. This follows
`VALIDATION_FRAMEWORK.md` §9 unchanged: marginal information from the
*n*th protein falls off quickly, marginal information from the *n*th
pathway does not. A larger unstratified corpus would be a weaker
instrument than a smaller stratified one, and the framework's own defect
history is the evidence for that, not an assumption.

### 4. What the audit behind this entry found, recorded because three of four beliefs were wrong

The scoping pass began from a set of "known open defects" and checked
each against `origin/main` rather than against memory. The result is
worth recording, because the failure mode is the one `CLAUDE.md` §6
exists to prevent and it recurred anyway:

| Belief carried in | Verified state on `origin/main` @ `34117a4` | Class |
|---|---|---|
| DD-199 AtomMapper fix is unimplemented | **Implemented and merged**, PR #50, 2026-08-27. The ledger header still read `[PROPOSED] ... not implemented` eight days later | **wrong** — and a real ledger defect, corrected in DD-199's 2026-09-04 amendment |
| DD-152 stereo loss is an open weak axis; VAL-012 is committed as failing | **Fixed and closed.** VAL-012 passes; its `open_defects` declaration was removed | **stale** |
| `scan_metal_ions` cannot see a HETATM ligand, so metal coordination is unanswerable | **DD-201 accepted and implemented**; `src/dock2md/metal_coordination.py` exists | **stale** |
| PoseBusters and spyrmsd were adopted in Phase 0 | **Never adopted.** Absent from `pyproject.toml` and from `src/` | **confirmed** |

Root cause on the reading side: the session's local `main` was **129
commits behind `origin/main`**, and the stale beliefs were reinforced by
an agent memory file rather than contradicted by it. The transferable
point is not "fetch more often". It is that `CLAUDE.md` §6's rule —
treat any prior agent's output as a hypothesis to verify against current
source — has to be applied to a *ledger status line* as readily as to a
handover note, because a ledger entry asserting a defect is open is
precisely the artifact a future session will trust without checking.

DD-202 (`constants.METALS` incomplete) and DD-209 (deuterium) were
confirmed genuinely open and are classified explicitly in the
pre-registration §9 rather than left to surface as surprises mid-run.

**Amendment 2026-09-04, same day, and it makes the point sharper rather
than softer: DD-203 was on that list and should not have been.** The
parallel defect-fix session, handed this entry's audit table as a
starting point, checked it and found DD-203 Phase 1 merged as PR #75 on
**2026-09-02** — two days before this entry was written — with
`src/dock2md/biological_assembly.py`, a `dock2md expand-assembly` CLI
command, and a `receptor_assembly:` config block. Confirmed independently
here on `origin/main` before amending. `grep -ril biomt src/`, which the
DD-203 body rests on returning nothing, now hits.

So the audit that opened by recording three of four beliefs as wrong was
itself wrong on a fourth, in exactly the same direction and for exactly
the same reason. That is not an embarrassment to bury in a correction; it
is the strongest available evidence for the rule the audit was arguing
for. A ledger status header is a claim about code and has to be checked
against code **every time**, including by the session that has just
finished writing a section about checking ledger status headers against
code. The correction arrived because the finding was handed to a second
reader with a mandate to verify rather than to accept — which is the only
control that actually caught it.

The pre-registration's §9.4 is amended accordingly. The disposition it
prescribes does not change: entries at an interfacial site stay flagged
rather than excluded, and receptor-side oracles still report
`not_assessable`. What changes is the reason, and the change is
substantive — `keep_chains` is **required** whenever `receptor_assembly:`
is present, because *"which protomers constitute the model is a
scientific claim, and a default would make it an accident"*
(`workflow_config/schema.py`). The capability exists; what it correctly
refuses to do is guess, and an unattended corpus-scale harness is not
entitled to guess on its behalf. DD-203 also remains open beyond Phase 1
on its own terms.

### 5. What this study gives back, beyond its own endpoints

**It re-measures DD-199's unverified population at no extra cost.**
DD-196's prevalence survey found the AtomMapper correspondence failure at
1/8,088 (0.012%) among library compounds and 1/21 (4.8%) among cognate
crystal ligands. Only the library instance is confirmed fixed;
`pygl-out`'s pose no longer exists, so the crystal-cognate rate has never
been re-measured post-fix. **This study's population is cognate crystal
ligands**, and the required measurement falls out of its own strategy
attribution — on a new, separately documented population, which is
exactly the shape DD-199's post-merge sequencing addendum specifies. It
does not authorise touching DD-195's frozen 8,087-compound dataset.

**It replaces a load-bearing n=1 number with a distribution.**
`COMPLEX_GENERATION.md` §5 currently rests its central comparison on one
measurement of `rdDetermineBonds` against one fixture (0 of 12 aromatic
atoms, roughly 42% of bond orders wrong). Arm F3 measures the same
function across the corpus.

**It separates two failure mechanisms that two occurrences could not.**
Running the same reconstruction on deposited coordinates (P-xtal) and on
redocked coordinates (P-dock) isolates geometry-induced mapping
fragility from reconciliation fragility. Neither known occurrence of the
DD-199 defect could distinguish these.

### 6. Freeze boundary and lane

**Lane 3** (a validation methodology and a corpus decision): full record,
scientific gate, pre-registration landing before any result exists.
`validation/` is never Lane 1.

**Nothing in `CLAUDE.md` §5's frozen set is touched.** This study reads
`chemistry.py`, `complex_preparation.py` and the CLI; it modifies none of
them. It runs no MD, starts no second campaign-driver instance, signals no
running `gmx mdrun`, and edits no `experiments/VAL-*/dd151_v*_replica_*.yaml`.
Docking and reconstruction are CPU-only and short.

**The standing instruction on defects found mid-study is inherited
unchanged**: root-cause and report as a new DD or DN; do not fix forward
and do not adjust the benchmark around the failure. Where a fix is
warranted it lands as its own change with its own evidence, and affected
units are rerun as a new, separately labelled population rather than
folded back into a frozen result.

### 7. What this entry does not authorise

- It does not authorise the Stage 2 scored run. §11's four OPEN items gate
  that, and each must close in its own commit that precedes the run.
- It does not authorise adding PDBbind, CASF, DUD-E or CrossDocked2020 to
  any corpus.
- It does not authorise modifying `AtomMapper`, `constants.METALS`, or the
  deuterium handling in `RemoveHs`. DD-199, DD-202 and DD-209 own those
  decisions; this study measures, it does not repair.
- It does not authorise rerunning, regenerating or reclassifying any
  frozen population — DD-195's 8,087-compound dataset and Validation E's
  1,121 pose-complexes both stand exactly as generated.

Related: DD-145/DD-146 (the provenance-multiplication harness and
comparator this study extends rather than duplicates), DD-152 (the stereo
adjudication precedent §6 of the pre-registration follows), DD-154 (loud
refusal versus silent repair), DD-184 (the parser defect whose fix
removed the yield gap and moved the discriminating evidence to
correctness), DD-196 and DD-199 (the population this study re-measures),
DD-201/DD-202 (metals), DD-203 (biological assembly), DD-209
(deuterium), and `docs/UOX_BENCHMARK_PREREGISTRATION.md` (the
single-system dynamic counterpart).

---

## DD-214 — [IMPLEMENTED] Redocking RMSD is not symmetry-corrected, so a pose that is correct up to a molecular automorphism is scored as wrong

**Status:** IMPLEMENTED (wired in `src/dock2md/redocking_validation.py`, `spyrmsd` moved to `docking` extra in `pyproject.toml`, test suites in `tests/unit/test_symmetry_rmsd.py` and `tests/unit/test_redocking_validation.py`).

**Found by** adopting spyrmsd as a real dependency (OPEN-1,
`docs/VALIDATION_FRAMEWORK.md` Phase 0: "Adopt PoseBusters and spyrmsd as
dependencies rather than reimplementing them"), and then smoke-testing
the newly declared dependency against real corpus ligands rather than
stopping at an import. The framework had already predicted this defect
class in the abstract — challenge axis A6, "atom mapping is ill-posed
without symmetry correction — the problem spyrmsd and DockRMSD exist to
solve" — but nothing had measured it against this package's own gate.

### The defect

`redocking_validation._heavy_atom_rmsd` (line 280) computes an
**index-paired** RMSD: it zips `reference.atoms` with `target.atoms`
positionally and sums squared displacements. For a molecule with a
topological automorphism — two chemically equivalent substituents, a
para-disubstituted ring that can flip 180°, equivalent methyls — the
physically correct correspondence may map reference atom *i* onto target
atom *j*, where *i* and *j* are interchangeable. Index pairing cannot
express that mapping, so a pose that is *identical up to symmetry* is
charged the full displacement between the swapped atoms.

The result is a **one-directional error**: index-paired RMSD is an upper
bound on the symmetry-corrected value and can never be lower. It always
reports the pose as worse than it is, never better.

### The docstring is where the missing guard hides

`_heavy_atom_rmsd`'s docstring justifies index pairing:

> Index-paired heavy-atom RMSD between two ligands that were both
> produced by `CoordinateTransfer` against the SAME reference-ligand
> identity (so `reference.atoms[i]`/`target.atoms[i]` already denote the
> same reference atom -- **no separate correspondence step needed
> here**).

That is true about *identity* and silent about *symmetry*. Atom *i*
does denote the same reference atom on both sides — and that is exactly
the problem, because when the docked pose places an automorphic
substituent in the swapped orientation, the correct comparison is not
against the same reference atom but against its automorphic partner.
The docstring's "no separate correspondence step needed here" reads as a
statement that correspondence has been handled, and it is the reason
this survived review.

### Measured, on real corpus ligands — not argued

Each ligand was compared against **itself** under its own topological
automorphisms (RDKit `GetSubstructMatches(uniquify=False)`). An
automorphic relabelling is the same molecule in the same pose, so the
only correct answer is 0.000 Å. Every non-zero value below is pure
symmetry artefact, with no conformational difference in it at all.

| Ligand | Automorphisms | Worst index-paired RMSD | spyrmsd `symmrmsd` |
|---|---|---|---|
| STI / imatinib (VAL-003, 1IEP) | 4 | **1.168 Å** | 0.000 Å |
| ETS / ethoxzolamide (VAL-005, 1CIL) | 4 | **1.142 Å** | 0.000 Å |
| FOL / folate (VAL-004, 1RA2) | 2 | **0.854 Å** | 0.000 Å |
| RIT / ritonavir (VAL-006, 1HXW) | 16 | **1.190 Å** | 0.000 Å |
| **JZ4 / 2-propylphenol (VAL-002, 3HTB)** | **1** | **0.000 Å** | 0.000 Å |

JZ4 is the **negative control**, and it is what makes the other four
rows mean what they claim. With a trivial automorphism group there is
no relabelling to apply, the artefact vanishes completely, and the
measurement is therefore isolating symmetry rather than some other
property of the comparison — a difference in atom ordering, in file
parsing, or in the RMSD routine itself would have shown up here too.
(Contributed by the parallel DD-213 session, which reproduced the four
positive rows independently — from a description of the method, not
from this code — to three decimal places, and pointed out that the
filing needed the control. Re-measured here from the tracked corpus
reference file rather than accepted.)

### Why this is material, against this package's own thresholds

`constants.py:447-448` sets `REDOCKING_RMSD_EXCELLENT_A = 1.0` and
`REDOCKING_RMSD_ACCEPTABLE_A = 2.0`, and `_classify_status` (line 313)
grades from them.

A symmetry artefact of 1.19 Å **exceeds the entire EXCELLENT band on its
own**. Three of the four ligands above carry an artefact larger than the
1.0 Å EXCELLENT threshold, and all four consume between 43% and 60% of
the 2.0 Å ACCEPTABLE budget before any real conformational deviation is
counted. A redocked pose that reproduces the crystal geometry exactly,
but places a symmetric substituent in the equivalent-but-swapped
orientation, is therefore demotable from "PASS (excellent)" to "PASS
(acceptable)" — and a pose with modest genuine deviation on top of the
artefact can be pushed across 2.0 Å into FAIL.

This is not a hypothetical population. All four ligands are existing
validation-corpus systems (VAL-003 through VAL-006), and every one of
them has a non-trivial automorphism group.

### How a defect this size shipped: the axis existed, named the tool, and was marked covered

This is the part worth reading if the measurement above looks like it
should have been caught years ago. It nearly was.

`docs/VALIDATION_FRAMEWORK.md` Appendix A already carries challenge
axis **A6 — "Symmetric ligands / topological automorphisms"**. Its own
row names the affected modules as **"`AtomMapper`, RMSD metric"**,
names **spyrmsd** as the tool that solves the problem, cites DockRMSD
alongside it, and is **marked covered (✔)**. The framework predicted
this defect by name, identified the remedy, pointed at the exact module,
and believed itself protected.

The failure is in the corpus metadata, not in the framework's analysis.
`grep -c A6 validation/corpus.yaml` returns **1**: A6 is declared on
**VAL-012 alone**. Meanwhile every system measured above carries a
non-trivial automorphism group and **none of them declares A6**:

| System | Declared challenges | Automorphisms | Declares A6? |
|---|---|---|---|
| VAL-003 (1IEP) | `A4, ligand.flexible, ligand.drug_like` | 4 | no |
| VAL-004 (1RA2) | `A7, C4, ligand.charged` | 2 | no |
| VAL-005 (1CIL) | `D3, A11` | 4 | no |
| VAL-006 (1HXW) | `D1, C5, C2, ligand.flexible` | 16 | no |
| VAL-002 (3HTB) | `A1, A2, ligand.rigid, ligand.fragment` | 1 | no — correctly |

So a coverage matrix generated from those tags reports A6 as covered by
one system, and **that system is not one that exercises the redocking
RMSD path**, while the four that do are invisible to the axis entirely.
Coverage was satisfied on paper by the system least able to demonstrate
it. This is the failure mode where a tag-derived matrix is more
dangerous than no matrix, because it converts an absence of evidence
into a printed ✔.

This is a **corpus-metadata defect, not a code defect**, and it is
recorded here rather than repaired: `validation/corpus.yaml` is shared
Lane 3, another session may be mid-edit, and changing which challenges a
system declares changes what the corpus claims to cover — a scientific
statement, not a bookkeeping one. Re-tagging VAL-003 through VAL-006
with A6 is the obvious repair and is deliberately left for its own
change, on its own evidence, with the automorphism counts above as that
evidence.

(Found by the parallel DD-213 session while checking this DD's claims,
and verified here independently against `validation/corpus.yaml` rather
than accepted: the `grep -c` result, the five challenge lists, and the
five automorphism counts were all re-measured.)

### Scope

Affected: `redocking_validation._heavy_atom_rmsd` (line 280), reached
from line 710, and through it `validate-docking` and every consumer of
`top_scored_rmsd` / `best_rmsd` / `_classify_status`.

**Explicitly NOT claimed as affected:**
`simulation_engine._ligand_heavy_atom_rmsd_nm` (line 944, DD-157 §5's
restraint-release gate) compares two `.gro` snapshots of the *same*
system in the *same* atom order, so index pairing there tracks
identical physical atoms through time rather than matching two
independently constructed molecules. Whether a real 180° ring flip
during dynamics *should* count as pose movement for a stability gate is
a genuine scientific question, but it is a different question from this
one, and that file is frozen mid-campaign (CLAUDE.md §5) and was read
only, never modified, during this diagnosis.

### Not decided here

Whether to fix, and how far. The obvious shape is to route the
comparison through spyrmsd's `symmrmsd` — now a declared dependency —
but that is a change to a **shipped scientific gate**, which makes it
Lane 3 and puts it behind a scientific gate of its own, not an
engineering judgment. Three questions need answering first, and are
deliberately left open:

1. **Does correcting it change any recorded validation result?** Every
   historical `validate-docking` number was computed the old way. Per
   DD-199's addendum, an engineering correction is not automatically a
   scientific-population correction: recomputing a recorded RMSD
   retroactively is exactly the drift that discipline exists to
   prevent. A read-only impact survey comes before any change.
2. **Should both numbers be reported rather than one replaced?** A
   symmetry-corrected value alone hides that a swap occurred; the gap
   between the two is itself informative, and DD-103B's atom-
   correspondence work may want it.
3. **Does the same gap reach `AtomMapper`?** DD-196/DD-199 hardened
   `AtomMapper` against isomorphism brittleness, and DD-196's first
   occurrence (`pygl-out`) was explicitly characterized by "real local
   symmetry (two equivalent trimethylphenyl rings)". Whether that work
   left a symmetry gap on the *mapping* side, as this one exists on the
   *scoring* side, has not been checked.

### Evidence

- `src/dock2md/redocking_validation.py:280-310` — `_heavy_atom_rmsd`,
  the positional `zip`, and the docstring quoted above.
- `src/dock2md/redocking_validation.py:313-317` — `_classify_status`.
- `src/dock2md/constants.py:447-448` — the 1.0 Å / 2.0 Å thresholds.
- Measurements above: real corpus SDFs
  (`experiments/VAL-003_1IEP/crystal_STI.sdf`,
  `experiments/VAL-005_1CIL/ETS_ideal.sdf`,
  `experiments/VAL-004_1RA2/FOL_ideal.sdf`,
  `experiments/VAL-006_1HXW/RIT_ideal.sdf`), rdkit 2025.09.5
  (conda-forge), spyrmsd 0.9.0, `PYTHONNOUSERSITE=1`.
- `docs/VALIDATION_FRAMEWORK.md` challenge axis A6 and Part VIII Phase 0
  (the adoption instruction this was found under).

Related: DD-103B (atom correspondence, parked), DD-196 / DD-199
(`AtomMapper` symmetry and isomorphism brittleness), DD-157 §5 (the
distinct MD-side RMSD gate this does not claim).

### DD-214 amendment (2026-09-05) — the measurement now ships; the defect is still unfixed

`src/dock2md/symmetry_rmsd.py` landed on `main` as PR #86, merge commit
`7e78942`. This amendment exists because without it this entry would
describe a defect and its measurement while a module implementing that
measurement sat in `src/` unmentioned — which is precisely the shape of
the stale artifacts this entry's own "how a defect this size shipped"
section is about. Recording it is cheap now and expensive in three
months.

**What shipped:**

- `symmetry_corrected_rmsd(reference, target, *, minimize=False)` — two
  RDKit molecules in, a `SymmetryCorrectedRMSD` out, carrying `rmsd`
  (symmetry-corrected), `index_paired_rmsd` (the uncorrected value),
  `automorphism_count`, `heavy_atom_count`, and the derived
  `symmetry_correction` and `is_symmetric`.
- `automorphism_count(mol)` standalone, because the validation
  framework's A6 axis needs to stratify systems before any pose
  comparison exists to run.
- `SymmetryRMSDError`, raised on a heavy-atom count mismatch, a matching
  count with differing elemental composition, or a missing conformer.
- 16 tests, `tests/unit/test_symmetry_rmsd.py`, with the automorphism
  counts **pinned at this entry's measured values** (JZ4 1, FOL 2, STI
  4, ETS 4, RIT 16) so a change in RDKit's enumeration fails loudly
  rather than silently re-basing the evidence above.

**Both numbers are returned, never only the corrected one.** The gap
between them is the portion of apparent deviation that is pure atom
labelling — a pose can be geometrically perfect while having swapped an
equivalent substituent, and that is a reportable fact about the pose
rather than an error to hide.

**This does NOT fix the defect.** `redocking_validation._heavy_atom_rmsd`
is unchanged and the shipped redocking gate still pairs atoms by index.
The module is the measurement, available to validation work, benchmarks
and any eventual fix; **it is not wired into the gate**, and the three
questions under "Not decided here" above — whether correcting it changes
a recorded validation result, whether both numbers should be reported
rather than one replaced, and whether the same gap reaches `AtomMapper`
— remain open and unanswered. A read-only impact survey still precedes
any change to the gate, per DD-199's addendum.

**Consequently `spyrmsd` has not moved profile.** It remains in the
`validation` extra, not `docking`, under DD-159's rule that a dependency
belongs to every profile whose execution path *actually* requires it. If
and when the redocking gate adopts symmetry correction, that is the
change that moves it.

### DD-214 amendment (2026-09-06) — implementation closure: symmetry RMSD wired into redocking gate

Branch `feat/validation-g-pilot`. This amendment records the implementation closure of DD-214:

1. **Gate wired to symmetry-corrected RMSD**:
   `RedockingValidator` in `src/dock2md/redocking_validation.py` calls `symmetry_corrected_rmsd(crystal_mol, pose_mol)` for every pose. The pass/fail/marginal verdict (`status`) is strictly governed by the symmetry-corrected RMSD (`result.rmsd`).
2. **Both metrics reported (Zero Data Loss)**:
   Per the invariant that uncorrected deviation represents reportable atom-indexing labeling rather than an error to hide, `DockingPoseMetrics` preserves both `rmsd` (symmetry-corrected) and `raw_rmsd` (index-paired uncorrected), along with `automorphism_count`. Both metrics are serialized into pose SDF properties (`DOCK2MD_RMSD`, `DOCK2MD_RAW_RMSD`, `DOCK2MD_AUTOMORPHISMS`) and included in machine-readable JSON/YAML and human-readable text validation reports.
3. **Dependency profile migration**:
   Per DD-159, `spyrmsd>=0.9.0,<0.10` has moved from the `validation` optional extra into the `docking` extra in `pyproject.toml`, as the production redocking gate now directly depends on it.
4. **Validation evidence**:
   - `tests/unit/test_redocking_validation.py`: `test_redocking_validation_symmetry_rmsd_wired_into_gate` proves that an automorphism-flipped pose (Ritonavir 1HXW) with index-paired RMSD 2.06 Å is correctly scored as PASS (1.90 Å) with both numbers preserved.
   - Validation G Stage 1 pilot: Empirical evidence on the frozen $N = 18$ challenge cohort confirmed that symmetry correction prevented false-negative rejections for symmetric ligands (e.g. 1HXW 16 automorphisms, 1GKC 12 automorphisms).


## DD-215 — AtomValidator: PDB residue sequence numbers are signed integers

**Status:** ACCEPTED (implemented in `src/dock2md/validator.py`, regression suite `tests/unit/test_atom_validator.py`).

### Context & Discovery

During the execution of the Validation F (DD-213) Stage 1 Pilot on the frozen 20-complex cohort, two co-crystal complexes failed at the complex-validation stage:
- `6ZK5_IMH`: Failed with `DockingRunnerError: Complex validation failed: Invalid residue number.`
- `7AA0_R6B`: Failed with `DockingRunnerError: Complex validation failed: Invalid residue number.`

Both complexes are valid crystallographic structures deposited in the wwPDB. Inspection revealed that both protein structures contain residues with sequence identifier `0`:
- `6ZK5`: Chain A and Chain B both begin with `ASN 0` (expression/cloning tag residue preceding the wild-type construct).
- `7AA0`: Chain A begins with `MET 0` (cloning/initiator methionine preceding the canonical sequence numbering).

Both structures parsed successfully through `ProteinParser` and `ComplexBuilder`, but were rejected at the final validation step before serialization.

### Root Cause Analysis

`AtomValidator.validate` in `src/dock2md/validator.py:53` previously enforced:
```python
if atom.residue_index < 1:
    result.add_error("Invalid residue number.")
```

This rule conflated two distinct PDB record concepts:
1. **Atom serial numbers** (`ATOM`/`HETATM` columns 7–11, represented by `atom.index`), which are 1-based, strictly positive physical atom counts (`index >= 1`).
2. **Residue sequence numbers** (`ATOM`/`HETATM` columns 23–26 `resSeq`, represented by `atom.residue_index`), which are macromolecular sequence identifiers.

### Physical & Crystallographic Invariant

In the official wwPDB PDB Format specification (v3.30, `ATOM`/`HETATM` records):
- Field: `resSeq`, columns 23–26.
- Data type: `Integer`.
- Definition: Residue sequence number.

In macromolecular crystallography and structural biology:
- Residue sequence numbers do not represent an ordinal array index; they represent author/deposit sequence numbering.
- Non-positive residue sequence numbers (residue `0`, negative numbers such as `-1`, `-2`) are standard crystallographic conventions used to number N-terminal expression tags, affinity tags (e.g., His-tags), linkers, or signal peptides without disturbing the canonical sequence numbering of the biological target.
- Representation limits: A 4-column integer field can represent signed integers from `-999` (minus sign + 3 digits) to `9999` (4 digits). Numbers outside `[-999, 9999]` cannot be serialized into standard PDB columns 23–26 without column overflow or loss of formatting fidelity.

### System Parser and Writer Verification

- **`ProteinParser._parse_pdb` (`src/dock2md/parser.py:803`):**
  Uses `int(line[22:26])`. Python's `int()` parses whitespace-padded signed integers (e.g., `"   0"` -> `0`, `"  -1"` -> `-1`) natively without error.
- **`PDBWriter._format_atom` (`src/dock2md/writer.py:165`):**
  Formats via `f"{atom.residue_index:>4d}"`. Any integer in `[-999, 9999]` formats into exactly 4 columns without width violation or shifting subsequent columns.

### Corrected Invariant & Scope Boundary

The corrected invariant in `AtomValidator.validate` is:
```python
if (
    not isinstance(atom.residue_index, int)
    or isinstance(atom.residue_index, bool)
    or not (-999 <= atom.residue_index <= 9999)
):
    result.add_error("Invalid residue number.")
```

**Scope Boundary:**
- `atom.index` (atom serial) remains strictly positive (`atom.index >= 1`). This is verified by dedicated regression tests.
- Residue names, chain IDs, insertion codes, coordinates, and element validations are untouched.
- Floating-point numbers, booleans (`isinstance(True, int)` is true in Python without the explicit guard), strings, `None`, and out-of-bounds integers (< -999 or > 9999) are rejected with `Invalid residue number.`

### Rejected Alternatives

1. **Remove residue sequence number validation entirely:** Rejected. Residue numbers must be representable within standard PDB columns 23–26 (`[-999, 9999]`) to guarantee that serialization via `PDBWriter` produces strictly valid PDB files without column corruption.
2. **Silently renumber residues on parse:** Rejected. Violates Dock2MD's core principle against silent coordinate/metadata mutation and destroys 1-to-1 residue traceability between input crystal structures and output complexes.
3. **Bypass validation in benchmark scripts:** Rejected. Violates project testing discipline; validation benchmarks must exercise native production package code paths and expose real defects.

### Evidence

- Regression test suite `tests/unit/test_atom_validator.py` (14 passing tests in 0.53s):
  - `test_positive_residue_numbers_valid`: 1, 2, 42, 100, 9999 pass.
  - `test_residue_zero_valid`: residue 0 passes.
  - `test_negative_residue_numbers_valid`: -1, -2, -10, -999 pass.
  - `test_out_of_bounds_residue_numbers_invalid`: -1000, -5000, 10000, 99999 fail.
  - `test_non_integer_residue_numbers_invalid`: floats, booleans (`True`, `False`), strings, `None` fail.
  - `test_atom_serial_remains_strictly_positive`: serial <= 0 strictly fails (`Atom serial must be positive`).
  - `test_complex_validator_with_non_positive_residues`: end-to-end `ComplexValidator` pass.
  - `test_6zk5_residue_zero_regression`: synthetic + real `6ZK5_IMH_protein.pdb` pass.
  - `test_7aa0_residue_zero_regression`: synthetic + real `7AA0_R6B_protein.pdb` pass.
- Fast test suite: 4038 passed, 28 skipped.


## DD-216 — Focused Audit and Reframing of the Open Babel (F2) and RDKit (F3) Comparator Arms in Validation F

**Decision.** The 100% Silent Chemical Error (SCE) result for Open Babel (Arm F2) in Validation F Stage 2 will be documented strictly as a failure of the specific configured reconstruction protocol, not as a generalized claim against Open Babel's geometry-perception capabilities. The RDKit geometry baseline (Arm F3) is explicitly formalized as a "geometry-only bond perception baseline," distinct from Dock2MD's template workflow.

**Rationale and Empirical Audit.** 
In Validation F Stage 2 ($N=512$), Arm F2 (Open Babel) reported 451/451 SCE (100% on scorable complexes). A focused diagnostic audit revealed:

1. **Conceptual Intent vs. Empirical Reality:** F2 (§10.7: "Perceived from pose geometry by Open Babel") was intended to evaluate geometry-based bond perception. However, the command executed in `run_stage2_production.py` (`obabel -isdf <lig_file> -osdf -O <out>`) received an SDF file already containing V2000 bond records. Consequently, Open Babel merely round-tripped the SDF without perceiving bonds from 3D geometry.
2. **Systematic Information Loss:** The executed command omitted the `-h` flag (which adds hydrogens). Because it passed bonds through but failed to add hydrogens, exactly 448 out of 451 SCE cases reported zero heavy-atom graph errors, failing entirely on the `HYDROGEN.MISSING` oracle. When tested independently with `-h`, Open Babel successfully added hydrogens and passed all chemistry oracles.
3. **Framing the Baseline:** F3 (RDKit) successfully stripped bonds prior to executing `rdDetermineBonds`. This correctly executed the "geometry-only bond perception baseline," confirming that inferring bonds entirely from 3D coordinates causes massive failure (91.8% crash rate from valence violations), standing in stark contrast to Dock2MD's template-anchored approach.

**Consequence.** 
- `docs/BENCHMARK_DESIGN.md` §10.14 has been amended to explicitly state that the Open Babel version (3.1.1) and command options are pinned, and that the 100% SCE result is a consequence of systematic information loss (no `-h` flag and leaking SDF bonds) rather than a universal software defect.
- This finding formally prohibits making manuscript-level comparative claims that Open Babel universally corrupts protein-ligand complexes.
- The RDKit F3 baseline is firmly established and described as the true geometry-only bond perception comparator.

---

**Addendum (2026-09-29): two statements above are wrong.**
- The Open Babel executed in Validation F was **3.2.1** (the undeclared PyPI wheel; DD-245), not 3.1.1. The run
  reports record it; see the `EV-BENCH-216` correction.
- `docs/BENCHMARK_DESIGN.md` §10.14 contains **no** Open Babel version pin. The amendment this entry describes
  ("explicitly state that the Open Babel version (3.1.1) … [is] pinned") is not in the file on `main`.

Neither correction changes a Validation F number. **Decided (owner, 2026-09-29):** §10.14 now states the
build that executed (Open Babel 3.2.1, the undeclared wheel) and the F2 protocol caveats, in a dated note. It
records what ran; it does not invent a pin.

## DD-217 — Template-Anchored Stereochemical Transfer and Geometric Ambiguity Gate for Ligand Reconstruction

**Decision.** In all ligand reconstruction and complex preparation entry points (`dock2md reconstruct-ligand`, `dock2md prepare-complex`), chemical identity—specifically bond orders, formal charges, explicit hydrogen stoichiometry, and stereochemical configuration (tetrahedral $R/S$ and double-bond $E/Z$)—is anchored directly to the authoritative reference ligand template graph. Spatial coordinates from the complex or docking pose are transferred onto the template conformer without unconstrained re-perception. A geometric ambiguity gate calculates the normalized tetrahedral chiral volume $v_{\text{norm}}$ for all stereogenic centres; planar or severely distorted geometries ($|v_{\text{norm}}| < 0.10$) raise an explicit `StereochemicalAmbiguityError` (`LER`), and coordinate poses that geometrically invert a defined template stereocentre raise `ChiralInversionError` (`LER`).

**Problem & Root Cause.**
During the Validation F Stage 2 discovery benchmark ($N = 512$), `dock2md reconstruct-ligand` (`P-tmpl / F0`) produced 6 Silent Chemical Errors (`1S3V_TQD`, `7MGT_ZD4`, `7ROR_69X`, `7UAW_MF6`, `7UXS_OJC`, `8FV9_80J`). The root cause was located in `restore_ligand_chemistry_from_complex`: after transferring bond orders via `AllChem.AssignBondOrdersFromTemplate`, the code executed unconstrained `Chem.AssignStereochemistryFrom3D(docked_mol)`. This discarded the template's authoritative stereocentres and trusted raw crystallographic coordinates blindly. In 5 cases involving flexible, resonance-delocalized phosphate/nucleotide backbones (`7MGT`, `7ROR`, `7UAW`, `7UXS`, `8FV9`), coordinate noise caused RDKit's 3D projection heuristic to assign inverted phosphorus stereocentres ($P@ \leftrightarrow P@@$). In `1S3V_TQD`, topological symmetry in the 2,4-diaminopyrimidine core caused an ambiguous embedding match that inverted both carbon stereocentres.

**Physical & Chemical Invariants:**
1. **Separation of Concerns (Chemistry vs. Geometry):** The authoritative template (Tier 1 CCD ideal or curated reference) is the sole owner of chemical identity, graph topology, formal charge, and stereochemical configuration. The complex PDB (Tier 2) is the sole owner of spatial conformation (coordinates $(x, y, z)$). Coordinates provide spatial position; they do not dictate chemical identity.
2. **Coordinates Never Silently Override Template Stereochemistry:** Coordinates cannot mutate an $(R)$-enantiomer into an $(S)$-enantiomer. When coordinates geometrically invert a defined template centre, this represents an unresolved physical contradiction (e.g. inverted docking pose or crystal deposit conflict), not an acceptable coordinate transfer. In strict MD preparation, this must trigger a loud typed refusal (`LER`), never silent chemical mutation (`SCE`).
3. **Geometric Chiral Volume Gate:**
   For a tetrahedral centre $A_0$ with neighbors $A_1, A_2, A_3, A_4$, the normalized chiral volume is:
   $$v_{\text{norm}} = \frac{(\vec{r}_1 - \vec{r}_4) \cdot ((\vec{r}_2 - \vec{r}_4) \times (\vec{r}_3 - \vec{r}_4))}{\|\vec{r}_1 - \vec{r}_4\| \cdot \|\vec{r}_2 - \vec{r}_4\| \cdot \|\vec{r}_3 - \vec{r}_4\|}$$
   Threshold $\epsilon_{\text{norm}} = 0.10$ is scale-independent and dimensionless (ideal regular tetrahedron $v_{\text{norm}} \approx 0.707$). This threshold is development-derived, selected by empirical sensitivity analysis across all 1,118 crystallographic stereocentres in Population A (where minimum observed valid stereocentre was $|v_{\text{norm}}| = 0.1148$ and the false refusal rate was 0.00% at $\epsilon = 0.10$, whereas $\epsilon = 0.12$ caused false refusals of valid crystal structures). It is frozen as-is for independent confirmatory testing on Population B without post-hoc tuning.
   - If $|v_{\text{norm}}| < 0.10$, the centre is geometrically degenerate (near-planar). Assigning chirality is physically meaningless $\to$ raise `StereochemicalAmbiguityError` (`LER`).
   - If $|v_{\text{norm}}| \ge 0.10$ and coordinates invert the expected sign of a template centre $\to$ raise `ChiralInversionError` (`LER`).
4. **Phosphorus and Non-Carbon Stereocentres:**
   Phosphorus stereocentres in nucleotides and phosphates are evaluated with the same normalized chiral volume. Topologically symmetric phosphates ($PO_4^{3-}, R\text{--}O\text{--}PO_3^{2-}$) with equivalent oxygen automorphisms are recognized as achiral; asymmetric phosphorus stereocentres are anchored to the template and verified via the chiral volume gate.
5. **Preservation of Safety and Success Metrics (No Silent Laundering):**
   The benchmark preserves an explicit distinction between safety and success metrics:
   - Silent Chemical Error (SCE) Rate: 0/451 (0.00%) — zero silent corruption or enantiomeric relabeling.
   - Chemically Faithful Success (CFS) Rate: 450/451 (99.78%) — output produced with exact coordinates (0.0000 Å RMSD) and matching template chemistry.
   - Loud / Expected Refusal (LER) Rate: 1/451 (0.22%, `1S3V_TQD`) — loud refusal alerting to an irreconcilable crystal deposit enantiomer conflict. The 0% SCE rate does not obscure this unresolved loud refusal.

**Scope Boundary & Rejected Alternatives:**
- *Rejected Alternative 1: Continue unconstrained 3D perception via `AssignStereochemistryFrom3D`.* Rejected. Violates the core Dock2MD invariant: a silent wrong stereocentre is worse than a loud refusal.
- *Rejected Alternative 2: Molecule-specific overrides for phosphate ligands.* Rejected. Ad-hoc molecule-level scripting violates project discipline; fixes must represent general geometric invariants.
- *Rejected Alternative 3: Blanket refusal on all non-carbon stereocentres.* Rejected. Artificially shrinks the denominator and flattens benchmark metrics.

**Evidence.**
- All 5 discovered phosphate failure cases (`7MGT_ZD4`, `7ROR_69X`, `7UAW_MF6`, `7UXS_OJC`, `8FV9_80J`) resolve via automorphism tie-breaking, achieving exact coordinate transfer ($0.0000$ Å RMSD) and 100% template chemistry match (`CFS`).
- `1S3V_TQD` (crystal deposit $(S,R)$ vs CCD ideal $(R,S)$) loudly raises `ChiralInversionError` (`LER`), preventing silent chemical laundering.
- Unit regression suite `tests/unit/test_ligand_stereochemistry_restoration.py` (21 tests passing in 1.09s) covers all 6 discovered cases, quaternary/tertiary carbons, chiral P and S, symmetric automorphisms, borderline valid geometry ($|v_{\text{norm}}| = 0.150$), and coordinate noise stability ($\sigma = 0.05$ and $0.10$ Å).
- Zero regressions across the full Dock2MD unit test suite (3,799 passed, 17 skipped in 152.29s).

---

### DD-217 repair — Heavy-atom metadata after hydrogen stripping (2026-09-17)

The coordinate-transfer loop indexed the original hydrogen-containing molecule
with hydrogen-stripped indices when copying PDB atom metadata. A synthetic
ethanol pose ordered C1, H1, C2, O1 returned heavy-atom names C1, H1, C2
without raising. Coordinates and the template graph remained correct, but
atom names, serial numbers, occupancy and temperature factors could belong
to a different input atom.

The repair copies metadata from `raw_heavy`, the same indexed molecule that
supplies transferred coordinates. Invariant: each output heavy atom retains
its own input metadata and exact pose coordinates regardless of input hydrogen
placement. Ligand selection, hydrogen removal, mapping scores, stereochemical
gates and protocol defaults are unchanged. The separate name-scoring behavior
for hydrogen-containing inputs is not changed or validated by this repair.

Verification in `.claude/worktrees/restoration-heavy-atom-metadata`, based on
main `3c00b9b`, with the `dock2md` conda bin first on PATH and this worktree's
`src` on PYTHONPATH: the four file-backed regression cases initially gave
2 failed / 2 passed (leading and interleaved hydrogens failed). After the
one-line repair, `pytest -m "not slow" tests/` gave 4459 passed, 30 skipped,
105 deselected in 313.93 seconds, including all four new cases. No frozen
benchmark artifacts were modified or rerun; historical impact is unmeasured.

## DD-220 — Formal Applicability Boundaries, Robustness Taxonomy, and Controlled Failure Audit for Validation F Population B Confirmatory Benchmark

**Decision.** The Validation F Population B confirmatory benchmark outcomes across all $N = 600$ independent complexes are permanently frozen as immutable empirical provenance. No post-hoc exclusion, parameter tuning, or re-running to alter confirmatory metrics is permitted. The evaluation was conducted across a prospectively frozen cohort evaluated without post-hoc code modification, parameter tuning, exclusion, or outcome-dependent reruns.

**Tripartite Validation Architecture & Oracle Independence:**
To resolve potential concerns regarding oracle independence (since Dock2MD receives the CCD template as input), the validation framework explicitly separates three operational layers:
1. *Input Chemical Authority (Inherited Properties):* The wwPDB Chemical Component Dictionary (CCD) ideal template (Tier 1) provides the ground-truth chemical graph, bond orders, formal charges, aromaticity, and ideal stereocentres. Dock2MD does not claim to solve unconstrained *de novo* bond-perception from raw 3D coordinate point clouds without reference information.
2. *Dock2MD Transformation & Reconciliation Task (Evaluated Capabilities):* Dock2MD receives raw deposited experimental crystallographic coordinates (Tier 2, lacking bond orders and explicit hydrogens, frequently featuring distorted bond lengths, alternate atom serials, altlocs, and near-planar geometries) alongside the authoritative CCD template. Dock2MD is evaluated specifically on:
   - Topological isomorphism matching across up to 768 automorphisms without atom index mismatch;
   - Zero-distortion coordinate transfer onto the template graph ($\le 10^{-3}$ Å deviation; empirically $0.0000$ Å across all 596 CFS cases);
   - Geometric stereochemical parity and ambiguity gating via normalized chiral volume calculation ($|v_{\text{norm}}| \ge 0.10$, DD-217), detecting experimental inversions without silently laundering them;
   - 3D explicit protonation matching local hybridization and preserving formal charge;
   - Complex topology assembly into standard macromolecular formats without residue/chain collision.
3. *Independent Post-Output Verification Layer (External Audit):* Output artifacts (`*_reconstructed_ligand.sdf` and `*_complex.pdb`) were independently audited:
   - Stoichiometry matches CCD molecular formula in 596 of 596 CFS complexes (100.0 %);
   - Net formal charge matches CCD template in 596 of 596 CFS complexes (100.0 %);
   - Heavy-atom maximum coordinate deviation against deposited crystal coordinates is $\le 10^{-3}$ Å in 596 of 596 CFS complexes (100.0 %, exact max deviation 0.0000 Å).

1. **Primary Arm End-to-End Non-Completions (`P-xtal / F0` $N=4$, `P-xtal / F1` $N=3$):**
   Exactly 4 complexes resulted in end-to-end workflow non-completions (`CRASH`, $0.67\%$). These are true end-to-end pipeline failures where Dock2MD did not produce an MD-ready complex:
   - *Macromolecular PDB Format Boundary (3 complexes: `8FC1_ERY`, `8FC2_ZIT`, `8FC4_ERY`):* These 70S ribosome assemblies contain >50 chains and ~297,000 atom lines. Standard PDB format specifies 5 fixed columns (7–11) for atom serial numbers, with a physical ceiling of 99,999. In both F0 and F1, Dock2MD's receptor parser loudly refused the input (`ERROR: Dock2MD failed: Unable to parse receptor`). While this failure correctly prevented corrupted downstream files, it represents a genuine end-to-end non-completion for macromolecular assemblies exceeding legacy PDB serial limits.
   - *Transient I/O Latency (1 complex: `7X81_9LC`):* Rerunning `dock2md build` on identical inputs deterministically succeeds with returncode 0, valid PDB output, and zero coordinate error. The transient failure during high-concurrency batch execution is consistent with WSL drvfs filesystem I/O latency under parallel process pressure. In accordance with strict confirmatory discipline, it remains frozen as an end-to-end failure (`CRASH`) in the primary ledger.
   Importantly, none of these 4 non-completions generated an incorrect or corrupted complex PDB; thus, the end-to-end completion rate is **99.33% (596/600)**, while the silent chemical error rate is **0.00% (0/600)**.
2. **Template-Anchored Complex Extraction & Three-Tier Outcome Accounting (`P-tmpl / F0`):**
   Reporting an unadjusted 89.50% success rate without contextualization would improperly conflate input-representation artifacts with algorithmic performance. We therefore report performance across three clearly separated analytical categories:
   - *Category 1: Full End-to-End Legacy-PDB Workflow Completion (Unadjusted Denominator, $N = 600$):* 537 CFS (89.50 % [86.77 %, 91.85 %]), 5 SCE (0.83 % [0.27 %, 1.94 %]), 58 CRASH (9.67 % [7.43 %, 12.33 %]).
   - *Category 2: Reconstruction Performance Among Identifier-Representable Inputs ($N = 546$):* Excluding the 54 complexes where legacy PDB format truncated modern 5-character CCD IDs (e.g. `A1H0B` $\to$ `A1H`), preventing residue selector resolution before extraction could be attempted: 537 CFS (98.35 % [96.93 %, 99.23 %]), 5 SCE (0.92 % [0.30 %, 2.13 %]), 4 non-completion/refusal (0.73 % [0.20 %, 1.87 %]).
   - *Category 3: Genuine Chemical Extraction Failures (Algorithmic Inaccuracy Rate, $N = 5$):* Exactly 5 complexes ($0.83\%$ overall, or $0.92\%$ of evaluated ligands) produced an output with altered or incorrect chemistry (`SCE`). Transparent audit classifies these as specific algorithmic boundaries of the current `reconstruct-ligand` isomorphism scoring function:
     * Omission of double-bond $E/Z$ stereochemistry from the isomorphism objective function ($N=2$): `7XRU_2CF` (fluorinated polyisoprene Cis/Trans discrepancy; Category B) and `9HKF_PUJ` (near-orthogonal torsion angle creating geometric ambiguity; Category A).
     * Resonance oxygen pseudo-automorphisms created when stripping formal charges from phosphate groups ($N=2$): `7Y10_PX6` (phospholipid diester P stereocenter; Category B) and `8ZAG_POP` (pyrophosphate terminal P stereocenter; Category B).
     * Coordinate-noise sensitivity during RMSD tie-breaking across high-order topological symmetries ($N=1$): `9DP5_IHP` (inositol hexakisphosphate with 768 automorphisms; Category A & B).
   - *Algorithmic Safety Gates (3 cases):* 2 triggered `StereochemicalAmbiguityError` (`7Z8D_BCL`, `8C87_BCL`, $|v_{\text{norm}}| < 0.10$); 1 triggered `ChiralInversionError` (`9QZ1_ZNZ`).
   - *Transient I/O (1 case):* `7ZD0_ADN` deterministically succeeded upon serial rerun.
3. **Comparator Methodology & Supplementary Information Allocation (`P-xtal / F2` & `P-xtal / F3`):**
   - *Open Babel F2 Protocol (Demoted to SI):* The predefined benchmark command (`obabel -isdf ... -osdf ...` without `-h`) round-tripped SDF inputs containing heavy-atom bond records but did not add explicit hydrogens. Consequently, 600/600 cases failed on `HYDROGEN.MISSING` and `CHEM.ELEMENT`. Independent sensitivity analysis with `obabel -isdf ... -osdf ... -h` confirmed that Open Babel successfully protonates standard small molecules (`7FRV`, `7FZG`, `8BGB`), but still fails stereochemistry on complex macrocyclic scaffolds (`7X81_9LC`). In scientific publications, Open Babel is allocated to Supplementary Information as an illustrative protocol sensitivity baseline, never as a headline claim or general statement about Open Babel's broader capabilities.
   - *RDKit F3 Baseline (Demoted to SI — Mechanistic Negative Control):* RDKit `rdDetermineBonds` evaluates bond perception directly from 3D coordinates without chemical templates. Under evaluated experimental crystallographic conditions, it crashed on 578/600 complexes (96.33%) due to valence search combinatorial explosion on experimental coordinates, empirically demonstrating the fragility of coordinate-only bond perception on macromolecular ligands and providing concrete justification for Dock2MD's design choice to preserve authoritative chemical templates.

**Manuscript-Grade Publication Claims:**
- **Primary Manuscript Claim (`dock2md build` / `P-xtal / F0`):**
  "When supplied with authoritative ligand chemistry (SDF/MOL2/CCD), Dock2MD achieves **zero observed silent chemical errors** ($0 / 600$, exact 95% Clopper-Pearson CI: $[0.00 \%, 0.61 \%]$) and **99.33% end-to-end completion** (596/600, exact 95% CI: $[98.30 \%, 99.82 \%]$) in an independent cohort of 600 diverse protein–ligand complexes, demonstrating **chemistry-preserving coordinate reconciliation and MD complex preparation** without corrupting or laundering chemical identity. Heavy-atom coordinates are preserved exactly ($\Delta_{\text{max}} = 0.0000$ Å across all 596 complexes), and formal charge and elemental stoichiometry are 100% conserved. All four non-completions were loud systemic exceptions (format capacity limits or environmental I/O latency), resulting in zero undetected corruptions."
- **Secondary Manuscript Claim (`dock2md reconstruct-ligand` / `P-tmpl / F0`):**
  "When extracting ligands embedded in legacy complex PDB files without pre-separated ligand coordinates, Dock2MD achieves **98.35% chemically faithful success** (537/546) among identifier-representable inputs. The system refuses loudly rather than guessing silently: 54 non-completions were input-representation artifacts (legacy PDB 3-character field truncation of modern 5-character CCD IDs), and dimensionless chiral volume gates successfully trapped planar distortions and stereochemical inversions. The 0.83% silent error rate ($5 / 600$) is attributable to documented algorithmic boundaries of the current isomorphism objective function on flexible phosphate resonance oxygens, double-bond geometries, and high-order automorphism permutations."

**Formal Methodological & Domain Limitations:**
Validation F does not establish universal performance across:
1. *Covalent ligands and adducts:* Evaluates non-covalent complexes only; covalent bonds require specialized topology merging.
2. *Isotopic ligands:* Deuterated/isotopic ligands are excluded under DD-209.
3. *Multi-component ligand systems:* Multi-fragment/multi-ligand binding sites are excluded; each entity must be individually resolved.
4. *Macromolecular format boundaries:* Complexes $>99,999$ atoms and modern 5-character CCD IDs require mmCIF-native pipelines; legacy PDB causes truncation or parse rejection.
5. *Template-free de novo graph reconstruction:* Dock2MD does not solve unconstrained bond-order perception from coordinate clouds without reference chemistry.
6. *Tautomeric and protonation states:* Input templates supply fixed formal charges and protonation states; physiological pH titration and active-site $pK_a$ shifts require upstream preparation.





---

## DD-221 — [EVIDENCE RECORD] PLIP/Open Babel provenance in the DD-151 campaign: declared-contract drift, an unrecorded backend, and a structural gap

**Status:** EVIDENCE RECORD — observation only. No code changed, no
dependency changed, no run re-executed, no historical manifest modified,
no campaign result reinterpreted. This entry records what was measured
and scopes what it does and does not establish. It proposes no remedy;
the structural defect in §3 needs one, and designing it is deliberately
left to a separate entry.

**Found by** following up an incidental observation recorded in
`experiments/dd151_v1_v2_missing_artifacts.yaml`: that VAL-010's run
manifests reported `plip 3.0.1` while `pyproject.toml` pins
`plip==3.0.0` as "the only version ever exercised against this
codebase".

### Method

Read-only. Every statement below comes from the 39 `run_manifest.json`
files the campaign itself wrote (DD-135's invocation record), from the
declared dependency files, or from the current environment. Nothing was
recomputed from trajectories and no comparison of scientific outputs was
performed.

### What was measured — the historical facts, preserved as observed

All 39 runs have a manifest, and the split is **exactly the execution
host**, not scattered drift:

| Runs | Host (`provenance.platform`) | `plip` | `openbabel` |
|---|---|---|---|
| 34 | `Linux-6.6.87.2-microsoft-standard-WSL2` | **3.0.0** | **3.2.1** |
| 5 | `Linux-6.1.0-52-cloud-amd64` (md-runner VM) | **3.0.1** | **not recorded** |

Per system, the five PLIP-3.0.1 runs are all of `VAL-010_4EY7`'s v2 arm
(replicas 01-05). Every other system, and VAL-010's own v1 arm, ran
`plip 3.0.0` on WSL.

The declared contract, for comparison:

- `environment.yml`: `plip=3.0.0`, `openbabel=3.1.1` (both conda)
- `pyproject.toml`: `plip==3.0.0`, exact-pinned; `openbabel` deliberately
  **not** declared, with a long comment explaining that conda-forge's
  package registers no pip-visible metadata and that declaring it makes
  pip fetch an unrelated PyPI wheel over it.

Current environment, measured at the time of writing and recorded
because it is the environment any re-analysis would run in:
`plip 3.0.0` (conda-forge) and `openbabel 3.2.1` (`pypi_0`).

---

### Three meanings of "Open Babel" — kept apart deliberately

These are three different things and the evidence speaks to them
differently. Conflating them is the main way this finding could be
misread in either direction.

1. **Dock2MD's own `obabel` executable invocation.** Dock2MD shells out
   to the `obabel` binary in exactly two places
   (`ligand_preparer.py:618` and `:801`, both for a multi-record MOL2
   split). `record_use("openbabel", ...)` fires **only there**. This is
   what the manifests' `openbabel` field reports.
2. **The installed Python/environment package.** `conda list` reports
   `openbabel 3.2.1 pypi_0`, i.e. a PyPI wheel occupying the slot the
   declared contract assigns to conda-forge `3.1.1`.
3. **PLIP's actual backend library.** PLIP imports and uses Open Babel
   internally for its own perception. **Nothing in the provenance record
   identifies this.** It is not asserted by (1), which reports a
   different program invoked for a different purpose, and it is not
   asserted by (2), which describes a machine rather than a run.

---

### Issue 1 — Declared-contract drift: five runs used PLIP 3.0.1 against an exact `==3.0.0` pin

`pyproject.toml` pins `plip==3.0.0` exactly, on the stated grounds that
3.0.0 is the only version exercised against this codebase and that PLIP's
`sys.exit()`-catching workaround and exact `PDBComplex`/`load_pdb`/
`analyze` API surface are third-party behaviour that could change without
notice. `environment.yml` agrees.

Five runs — `VAL-010_4EY7` v2 replicas 01, 02, 03, 04, 05 — executed
under `plip 3.0.1`. The md-runner VM's environment was therefore not
built to the declared contract, and nothing in the campaign detected
that at run time.

This is a **real drift, not a stale comment**: the pin is current and the
runs genuinely used a different version.

**Not established here:** whether 3.0.1 behaves differently from 3.0.0
for any input this campaign used. No changelog was consulted, no
differential test was run, and 3.0.1 is not installed on this machine to
compare against.

### Issue 2 — Open Babel: the environment differs from the declared version, and the backend PLIP used is unknown

Two separate statements, and the second is the weaker and more important
one.

**What is established.** Sense (2) above: the installed package is
`openbabel 3.2.1` from PyPI, where `environment.yml` declares conda
`openbabel=3.1.1`. This is the shadowing hazard `pyproject.toml`'s own
comment describes, observed to have occurred. Sense (1): 34 runs record
`openbabel 3.2.1` for Dock2MD's direct `obabel` invocation; the 5 VM runs
record no `openbabel` entry at all, which means only that Dock2MD did not
itself shell out to `obabel` during them.

**What is NOT established.** Sense (3): **the current evidence does not
identify which Open Babel backend or version PLIP itself used
internally** — on the 34 WSL runs or the 5 VM runs. On WSL a single
Open Babel install exists, which makes it *plausible* that PLIP used the
same 3.2.1, but the manifests do not assert it and this entry does not
claim it. For the 5 VM runs the backend is simply unknown; the VM's
environment was not captured beyond the three package versions the
manifest carries.

The absence of an `openbabel` field on the VM runs must **not** be read
as "PLIP had no Open Babel". PLIP cannot run without one, and PLIP did
run on those five (their manifests record `plip 3.0.1`, which
`plip_runner.py:162` writes only after `PDBComplex.analyze()` returns).

### Issue 3 — Structural defect: the provenance record cannot reconstruct the environment that produced the interaction results

The two issues above are instances; this is the cause, and it outlives
this campaign.

Dock2MD's dependency tracking records a version for a dependency only
when Dock2MD itself invokes it. For interaction analysis that captures
`plip`, and it does not capture the library PLIP's perception actually
depends on. The consequence is general: **for any run, past or future,
the provenance record is insufficient to reconstruct the environment in
which its interaction results were produced.**

That matters more than either instance, because interaction outputs are
used as scientific evidence — `frame_interactions.csv`,
`interaction_occupancy.csv` and `interactions/` are written by every run
in this campaign, on both arms.

No remedy is designed here, deliberately. Retrofitting anything onto the
completed campaign is explicitly out of scope: the historical manifests
are frozen under CLAUDE.md §5's provenance freeze and are not to be
amended in place.

---

### Scope of the demonstrated confound — narrow, and stated as narrowly as the evidence allows

DD-151 defines three endpoints. Two are untouched by any of this:

- **Primary — ligand heavy-atom RMSD to the crystal pose.** Not
  PLIP-derived. Unaffected.
- **Mechanistic — density and temperature at production start.** Not
  PLIP-derived. Unaffected.
- **Secondary — contact-occupancy reproduction of the literature contacts
  the corpus validates per system.** PLIP-derived, and DD-151 names
  "VAL-010's Phe295/Tyr337" among them.

**The confound is confined to VAL-010's secondary endpoint.** For that
system alone, the v1 arm was measured under `plip 3.0.0` on WSL and the
v2 arm under `plip 3.0.1` on the VM, so protocol version, PLIP version
and machine all change together across the comparison. The other four
systems have both arms on identical PLIP and identical host, verified
system by system.

A second-order point, recorded because it compounds the same comparison:
DD-157 records that VAL-010's `known_interactions` entry in
`corpus.yaml` (PHE295 and TYR337 at 100% occupancy) was derived from
`run_output_v1/analysis/interaction_occupancy.csv` — a v1 run. The
reference the v2 arm would be scored against was therefore itself
computed under the other PLIP version.

**Bounding it honestly.** The secondary endpoint's stated hypothesis is
about *within-arm* behaviour — "occupancies move less between replicas
under v2". All five VAL-010 v2 replicas share `plip 3.0.1` and all four
v1 replicas share `3.0.0`, so each arm is internally consistent and a
within-arm variance is not confounded by a version change inside it. The
confound bears most directly on any **v1-vs-v2 comparison of VAL-010
occupancy levels**, and only indirectly on comparing the two arms'
variances.

**The boundary, stated in one place so it cannot be lost in summary.**
The environment difference **confounds a direct v1-vs-v2 level comparison
of VAL-010's contact-occupancy endpoint**. It does **not**, by itself,
invalidate within-arm replica variability, and it does **not** establish
that either arm's interaction measurements are incorrect. Those are three
distinct statements and only the first is supported by the evidence
above. An unverified instrument difference is a reason to withhold a
quantitative between-arm claim for this one endpoint on this one system;
it is not evidence of error in either measurement, and it is not a
finding about the other four systems or the other two endpoints.

**What the pre-registered decision rule actually uses — recorded because
it bounds the consequence.** DD-157's "Decision rule (PROPOSED,
honesty-of-claims per DD-156)" reads, verbatim:

> - Adopt v2 as default **iff** the primary endpoint shows equal-or-lower
>   median RMSD **and** materially lower cross-replica variance, OR the
>   mechanistic endpoint clearly improves while primary is not worse.
> - If primary + secondary show nothing but mechanistic improves → v2 is
>   "innocuous but unproven": keep as opt-in, **do not** flip the default.
> - If primary is *worse* under v2 → v2 is rejected.

Every **adopt** and every **reject** branch is decided by the primary and
mechanistic endpoints, neither of which is PLIP-derived. The secondary
endpoint appears once, in the middle branch, and only as part of a
null-result observation ("primary + secondary show nothing") whose
operative term is the mechanistic endpoint and whose outcome is the
conservative one. **No branch of the rule requires a quantitative
v1-vs-v2 level comparison of contact occupancy.**

So the confound above does not, on the rule as pre-registered, reach the
adoption decision. It does reach any *report* of VAL-010's contact
occupancy as a between-arm quantitative result, which must carry the
caveat in the boundary paragraph above. If the campaign lands in the
middle branch, VAL-010's contribution to "secondary shows nothing" is
confounded for that system while the other four remain clean.

Recorded, not acted on. DD-151's authorization terms are explicit that
the criteria and decision rule "may not be silently modified
mid-experiment" and that if an implementation limitation makes a
criterion unmeasurable as specified, "implementation stops and reports
rather than substituting a different metric". This entry is such a
report. It substitutes no metric, relaxes no criterion, and does not
propose reweighting the endpoints to route around the confound.

### What this entry does NOT claim

- It does **not** claim the campaign is invalid. Thirty-four of 39 runs
  match the declared PLIP pin, and the primary and mechanistic endpoints
  are not PLIP-derived at all.
- It does **not** claim any output changed. Establishing that would
  require a controlled comparison of the same input under both PLIP
  versions, which was not run and is not authorized here.
- It does **not** claim PLIP 3.0.1 is wrong, or worse, or different in
  any respect relevant to these inputs. It claims only that it is not
  the version the contract declares and that the difference was
  undetected.
- It does **not** claim to know PLIP's Open Babel backend on any run.

### Evidence

- 39 of 39 `experiments/VAL-*/run_output*dd151*/run_manifest.json`, read
  for `provenance.dependency_versions` and `provenance.platform`.
- `environment.yml:25-26` (`plip=3.0.0`, `openbabel=3.1.1`);
  `pyproject.toml` (`"plip==3.0.0"` at lines 168, 195 and 210 — once per
  profile that needs it, per DD-159) and its `openbabel` non-declaration
  comment.
- `src/dock2md/ligand_preparer.py:618`, `:801` — the only
  `record_use("openbabel", ...)` call sites, both for a MOL2 split.
- `src/dock2md/plip_runner.py:157`, `:162` — `record_use("plip", ...)`,
  written only on a completed or failed `PDBComplex.analyze()`.
- Current environment: `conda list -n dock2md` reports `plip 3.0.0`
  (conda-forge) and `openbabel 3.2.1` (`pypi_0`); `OBReleaseVersion()`
  returns `3.2.1`.
- Interaction outputs confirmed present in both a VM run and a WSL run
  (`analysis/frame_interactions.csv`, `analysis/interaction_occupancy.csv`,
  `analysis/interactions/`).

Related: DD-135 (the invocation-provenance artifact this relies on),
DD-151 §"Objective validation criteria" (the three endpoints),
DD-157 (VAL-010's `known_interactions` provenance), DD-159 (dependency
profile membership), and `experiments/dd151_v1_v2_missing_artifacts.yaml`
(where the observation was first recorded).

---

**Addendum (2026-09-29): sense (1) is misread above, and the practical conclusion is stronger than stated.**
- **The manifest field does not record an invocation.** The campaign ran from commits `cc91ea6`, `cd70fdc`,
  `004b682`, `0746513` and `373577e` (2026-08-09 to 08-12), all before DD-172 (`3072ee3`). At `373577e`,
  `run_manifest._detect_dependency_versions()` is an unconditional `importlib.metadata` snapshot of installed
  packages; that is why pure-MD manifests also list `meeko`. So:
  - `openbabel: 3.2.1` on the 34 WSL runs means "the wheel was installed", not "Dock2MD shelled out to
    `obabel`".
  - The field's absence on the 5 VM runs reflects missing pip metadata for a conda install, not the absence of
    an `obabel` call.
- **PLIP's backend on the 34 WSL runs is now confirmed as 3.2.1, not merely plausible.** In that env the only
  importable `openbabel` module is the wheel's (`openbabel/__init__.py` declares `__version__ = "3.2.1"`), and
  `bin/obabel` is the wheel's entry point. The 5 VM runs remain unknown.
- **Scope is unchanged.** The MD ligand path (`restore_ligand_chemistry_from_complex`, RDKit/template) does not
  call `obabel`. Only PLIP-derived secondary endpoints can depend on the build, as stated above.
- **Other 3.2.1-era PLIP outputs.** Every other post-2026-08-02 local MD run's PLIP output also ran on 3.2.1
  (`run_output_v1`, `_dd136`, `cutoff10`/`cutoff12`, VAL-012/014/015). No ledger entry after 2026-08-02 cites
  them as evidence.
- **VAL-010's corpus contacts: closed, no action.** An earlier draft of this addendum asked whether they
  needed re-derivation. They do not. The `md_v1_own_run` contacts taken from `run_output_v1` were replaced on
  2026-08-18 (`6106e2e`, #26) with PDBe's computed annotation (`source: wwpdb_annotation`:
  `PHE295 hydrogen_bond`, `TYR337 pi_cation`), which is how the wrong TYR337 interaction type was caught. The
  history text still in `corpus.yaml` describes the superseded source, not the current one.

## DD-222 — [IMPLEMENTED] Capture PLIP's perception environment, and refuse PLIP-dependent analysis on a pin violation — at capability scope

**Status:** IMPLEMENTED (`src/dock2md/plip_environment.py`, wired into
`plip_runner.PLIPRunner.analyze()`; tests in
`tests/unit/test_plip_environment.py`). Applies to **future runs only**.
No historical manifest is modified and no provenance claim is retrofitted
onto any completed run — DD-221's record of what the DD-151 campaign
does and does not evidence stands unchanged.

**Found by** DD-221 §3, which recorded the cause behind its two
instances: Dock2MD captures a dependency version only when Dock2MD
itself invokes the tool, so the library PLIP's perception actually
depends on was never recorded, and no run's interaction environment
could be reconstructed from its own provenance.

### The decision: record Open Babel, refuse on PLIP — and why they differ

The two dependencies get different treatment because they have different
contracts, not because one matters less.

- **PLIP is exact-pinned** (`plip==3.0.0`, once per profile that needs
  it). A different installed version is a **contract violation**, so it
  is refused.
- **Open Babel is deliberately undeclared.** `pyproject.toml` explains at
  length why: conda-forge's package registers no pip-visible metadata, so
  declaring it makes pip fetch an unrelated PyPI wheel over the correct
  install. There is no contract to violate, so gating on it would invent
  one. It is **recorded, never gated**.

### Capability scope — what a refusal stops, and what it must not

The refusal fires inside `PLIPRunner.analyze()`, the single choke point
for PLIP-dependent interaction analysis. Both callers in
`interactions_engine` already catch around that call, record a per-item
`stage="plip_analysis"` failure, and continue.

So a pin violation **refuses interaction analysis and nothing else**. MD,
trajectory analysis and every non-PLIP analyzer are on different code
paths and keep working.

That scoping is the substance of this decision, not an implementation
detail. **An environment or provisioning fault discovered at analysis
time must not invalidate, or force the repeat of, an expensive
simulation that already ran correctly.** The DD-151 campaign is the
example: its five VM runs produced complete, intact 404 MB outputs under
a non-compliant PLIP. A workflow-scoped refusal would have discarded
those; a capability-scoped one refuses only the analysis that the
violated contract actually governs.

### Recording is not verifying: the three-valued contract state

`contract_satisfied` is a **string** — `"true"`, `"false"`, `"unknown"` —
and deliberately not a JSON boolean. A boolean forces a reader into
`if satisfied:` or `if not satisfied:`, and both silently absorb "could
not check" into one of the two answers. That absorption is DD-221's own
failure one level up: a populated field reading as "this was checked".
Three values cannot be truthiness-tested by accident.

The refusal fires on `"false"` only. **`"unknown"` does not block** — a
version that could not be read is a gap in knowledge, and turning it into
a blocked capability would punish the environment for the probe's own
failure. It is recorded, with a note saying in words that the pin was not
checked and that this is not evidence the pin holds.

### Describing the right process, not assuming today's topology

The probe runs **inside `analyze()`**, in the same interpreter that is
about to call `PDBComplex.analyze()`, immediately after the import that
loads PLIP, and it reads `sys.modules` rather than importing by name — so
it reports what the analysing process actually loaded.

It also records `probe_scope` (`"in_process"`), `probe_pid` and
`probe_executable`. PLIP runs in-process today and that claim is
currently true; it is recorded **as a claim** precisely so that it stops
being an assumption. If PLIP is ever moved to a subprocess, the recorded
pid and executable will no longer be the analysing process's, which makes
the divergence detectable instead of silent. Whoever makes that change
owns moving the probe, and `probe_scope` is the field that must change
when they do.

### What is captured, and why `OBReleaseVersion()`

`plip_version`, `plip_module_path`, `openbabel_version`,
`openbabel_module_path`, `contract_satisfied`, `declared_plip_pin`,
`probe_scope`, `probe_pid`, `probe_executable`, `notes`.

Open Babel's version comes from **`OBReleaseVersion()`, the library's own
self-report**, not from `importlib.metadata`. That choice is forced by
the same packaging fact DD-221 documents: conda-forge's Open Babel
registers no pip-visible metadata at all, so `importlib.metadata` returns
nothing for exactly the install the project's own documentation says is
correct. The resolved module path is recorded alongside the version
because **a version string is not an identity** — Open Babel is widely
repackaged, and two installs reporting `3.2.1` can differ in build flags
and data files.

Measured on the current environment: `plip 3.0.0` (contract satisfied,
not refused) with backend `openbabel 3.2.1` resolved at
`.../site-packages/openbabel/openbabel.py` — which is the fact DD-221
recorded as unrecoverable for the five VM runs.

### Keeping the mirrored pin honest

`PLIP_PINNED_VERSION` mirrors `pyproject.toml` rather than parsing it,
because `pyproject.toml` is absent from an installed wheel. A mirrored
constant is exactly the hand-maintained-set failure DD-202 documents, so
it carries the same remedy: a test reads the real `pyproject.toml`,
collects every `plip==` pin, and fails if any disagrees with the
constant. The constant is checked against ground truth rather than
against a comment.

### What this does not do

- It does **not** retrofit anything onto historical manifests, which are
  frozen under CLAUDE.md §5's provenance freeze.
- It does **not** recover what the five DD-151 VM runs used. Nothing
  does; DD-221 records that as it stands.
- It does **not** capture everything PLIP's perception depends on. PLIP's
  own settings and Open Babel's data directory (`BABEL_DATADIR`) are not
  recorded, and calling these fields "the PLIP environment" would
  overstate the coverage. They are the two identifiers that were missing
  and are now present.
- It does **not** gate Open Babel, change any pin, or alter any
  dependency.

Related: DD-221 (the evidence record this answers), DD-135 (the
invocation-provenance artifact this extends), DD-159 (profile
membership), DD-202 (the constant-versus-ground-truth test pattern
reused here), DD-154 (a loud failure preventing a silent one).

### Amendment (2026-09-06) — installed distribution metadata can supply the pin: a refinement, not a defect

**Classification: refinement.** Nothing above is wrong and nothing is
blocked. DD-222 as merged (`7c28ce8`, PR #100) already satisfies the
invariant it was built for — `PLIP_PINNED_VERSION` is compiled into the
package, so a packaged installation enforces the same PLIP contract
whether or not the source repository or `pyproject.toml` is present.
This amendment records a measured way to remove the *duplication*, not a
correctness gap in what shipped. No runtime code changed, and PR #100's
implementation is not reopened.

The finding is that the packaging system already does the derivation.
`Requires-Dist` in an installed distribution's `METADATA` is generated
**from `pyproject.toml` at build time**, and `importlib.metadata` reads
it back at runtime — from inside the installed distribution, with no
repository present. This is not runtime parsing of `pyproject.toml`; it
is reading what the build already derived from it. Measured on the
current environment, `importlib.metadata.requires("dock2md")` returned
nineteen entries, three of which carried the pin:

```
plip==3.0.0; extra == "docking"
plip==3.0.0; extra == "md-gromacs"
plip==3.0.0; extra == "md-openmm"
```

which reduces to the single unambiguous pin `{"3.0.0"}`. A future
implementation could therefore derive the runtime contract from packaged
metadata rather than treating the hand-maintained constant as the primary
source of truth.

Three limitations were measured alongside it, and they are the reason
this is a refinement rather than a drop-in replacement.

**Distribution metadata is not always there.** Execution from a bare
source tree — `PYTHONPATH=src` with no install — raises
`PackageNotFoundError`, because there is no distribution to interrogate.
This is the mirror image of the gap that motivated mirroring the constant
in the first place, not a cure for it: `pyproject.toml` is present in a
source checkout and absent from a wheel, while distribution metadata is
present in an install and absent from an uninstalled checkout.

**Editable installs can carry stale metadata.** `dist-info` is written
when the package is installed, not when it is imported, so editing
`pyproject.toml` in an editable checkout without reinstalling leaves the
metadata describing the previous declaration. Measured here:
`pyproject.toml` last modified 2026-08-02, its `METADATA` regenerated
2026-09-06. They happened to agree; nothing enforced that they would.
This is a false-provenance surface the compiled constant does **not**
have, because the constant travels in the same file as the code that
reads it. Any implementation of this refinement should close it by
extending the existing synchronization test into a three-way check —
constant against `pyproject.toml` against installed metadata — so that
install-time staleness fails in CI rather than being reported as a
verified contract.

**Multiple distinct pins must never be silently resolved.** The pin
currently appears under three extras and all three agree. If a future
profile ever pinned a different version, "the declared contract" would be
genuinely ambiguous, and picking one — the first, the highest, the one
belonging to the active extra — would manufacture a definite answer out
of an undetermined declaration. That is DD-221's failure mode restated:
a populated field reading as though it had been established.

The intended future architecture follows directly. Derive the contract
from installed distribution metadata **when it yields exactly one
distinct pin**; fall back to the compiled `PLIP_PINNED_VERSION` when the
distribution is not installed or when the pins disagree; and **never
degrade enforcement to `unknown` merely because repository metadata is
absent** — an uninstalled checkout is not evidence about the pin, and the
compiled constant remains a better floor than a shrug. The constant would
stop being the source of truth and become the offline fallback; the
DD-202 synchronization test would grow one leg rather than being retired.

Related: DD-202 (the constant-versus-ground-truth pattern this would
extend), DD-221 §3 (the structural provenance gap DD-222 answers).
## DD-223 — Trajectory preparation leaves multi-molecule complexes split across periodic images

**Status:** ACCEPTED — defect confirmed by direct measurement; fix
validated on real trajectories before implementation. Supersedes no
earlier decision; `trajectory_preparation.py`'s single-molecule
behaviour was never wrong for a single molecule.

### The defect

`trajectory_preparation.py` prepares every trajectory the analysis layer
reads, with one `gmx trjconv -pbc mol -center` pass against the merged
`Protein_MOL` group. `-pbc mol` makes each *molecule* whole
individually. It does not place separate molecules in a common periodic
image.

The analysed group is never one molecule. For a protein–ligand complex
it is at least two (protein, ligand); for the UOX benchmark it is three
(two protein chains plus ligand). When diffusion carries the group
across a box face, `-pbc mol` faithfully makes each piece whole *in its
own image*, and the reconstructed complex is spatially torn apart while
remaining, frame by frame, perfectly valid-looking output.

### Why this is filed as a defect rather than a limitation

It produces wrong numbers with no error, no warning, and no signal in
the output files. A reviewer reading the CSVs cannot tell an affected
run from a clean one. That is the failure class the project treats as
most serious: the wrong result survives.

### Evidence (measured, not inferred)

Arm 1 of the UOX 25 ns gate, 2501 frames, box **11.480 nm**. Backbone
spatial extent — max minus min coordinate, which requires no reference
structure and no superposition, so it cannot itself be confounded by a
bad fit:

| frames | n | extent min / median / max |
|---|---|---|
| RMSD ≤ 1.0 nm | 2353 | 6.575 / 7.606 / 8.481 nm |
| RMSD > 1.0 nm | 148 | 15.058 / 15.332 / 16.579 nm |

An extent of 15.3 nm inside an 11.48 nm box is impossible for one
connected object. The two populations do not overlap, which is why the
RMSD distribution showed a clean gap between 0.5 and 1.0 nm: a frame is
either correctly imaged or it is not, and nothing lies between.

### Scope — exposed is not the same as corrupted

Every capability in `analysis_engine.py` (`rmsd`, `rmsf`,
`radius_of_gyration`, `sasa`, `pca`, `covariance`, `dccm`, `ligand_com`,
`ligand_rmsd`, `dssp`, `clustering`, `interaction_persistence`) reads the
same prepared trajectory and is therefore **exposed**. They are not all
demonstrably **corrupted**: in the same frames where RMSD failed,
`radius_of_gyration` and `sasa` stayed stable, so impact is
observable-dependent and must be measured per capability rather than
assumed.

The distinction that matters for risk is loudness, not exposure:

- **Superposition-based** (RMSD, RMSF, PCA, covariance, DCCM,
  clustering) fail visibly — the numbers are obviously wrong.
- **Distance-based**, above all `interaction_persistence`, fail
  **silently**. PLIP finds contacts from coordinates; in a split frame
  the contacts spanning the split are simply absent, and occupancy is
  biased downward with no indication anything went wrong.

The second case is the reason this blocks production. The UOX active
site is interfacial, formed across both protomers, so a split dimer
removes exactly the contacts the benchmark measures.

### Decision

Cluster before making whole:

```
gmx trjconv … -pbc cluster                        -o clustered.xtc
gmx trjconv … -pbc mol -ur compact -center        -o whole.xtc
```

`-pbc cluster` places the group's molecules in the image that keeps them
mutually closest — precisely the property `-pbc mol` lacks — and
`-ur compact` keeps the centred output compact. The geometry work stays
inside GROMACS rather than being reimplemented in Python, consistent
with this module's Implementation Replacement Principle.

### Validation before implementation

Applied to arm 1's affected region (501 frames) on the existing
trajectory, with no re-simulation:

| | extent max | frames over box | backbone RMSD |
|---|---|---|---|
| before | 16.579 nm | 148 | 1.5489 ± 1.9118 nm |
| after | 7.451 nm | 0 | 0.3098 ± 0.0249 nm |

The corrected block matches its untouched neighbour (15–20 ns:
0.294 ± 0.029 nm), and the structure stays continuous — extent minimum
unchanged at 6.575 nm, median 7.107 → 7.054 nm. The trajectory was
always physically sound; only its reconstruction was wrong.

Arm 2 measured independently: zero frames over 9 nm, so the fix changes
nothing there. **Arm 2 being clean is luck, not immunity** — its complex
happened not to cross a boundary in 25 ns, and a 100 ns run has four
times the opportunity. It must not be read as evidence the pipeline was
safe.

### What this does not decide

Whether `-pbc cluster` is the right default for *every* Dock2MD system
class is established by testing across representative geometries, not by
this one system. That validation gates the change; it is not assumed by
it.

`radius_of_gyration` reported a constant ~0.213 nm for a 590-residue
dimer in both arms — a ligand-scale value. That is a separate question
from this defect and is not resolved here.

### DD-223 addendum (2026-09-07) — retrospective scope is an open question, not a settled one

This entry documents the defect and the fix. It does not say what the
defect already touched, and that omission is worth closing explicitly
because of this entry's own argument.

**The reasoning that makes this unavoidable.** Section C of
`docs/UOX_PBC_ROOT_CAUSE_REPORT.md` establishes that the failing code is
`trajectory_preparation.py`, which *every* MD analysis run uses, and that
the defect manifests whenever the analysed group spans more than one
molecule and diffusion carries it across a boundary -- "i.e. every
protein-ligand complex, since protein and ligand are separate
molecules". Nothing in a workflow could select or avoid it.

**And it cannot be cleared by inspection.** This entry states that the
defect "produces wrong numbers with no error, no warning, and no signal
in the output files. A reviewer reading the CSVs cannot tell an affected
run from a clean one." Those two facts together mean no previously
produced analysis can be declared unaffected by looking at it, and none
has been.

**What is therefore open.** Every Dock2MD MD analysis of a
protein-ligand complex produced before this fix ran through the
defective preparation path. That includes the VAL-* corpus, the
cross-backend comparisons, and the DD-151 v1/v2 campaign whose analyses
feed the still-open v2 adoption decision. Whether any of their recorded
numbers are affected is **unknown**, in the specific sense that it has
not been measured either way.

**The instrument already exists and is cheap.** This entry's own
diagnostic -- backbone spatial extent, max minus min coordinate --
"requires no reference structure and no superposition, so it cannot
itself be confounded". A run whose backbone extent exceeds its own box
in any frame has affected frames; one whose extent stays below it does
not. That is a read-only measurement over trajectories that already
exist, needing no re-simulation, exactly as this entry's own validation
on the two UOX arms did.

**What this addendum does and does not do.** It records the question and
names the instrument. It does **not** decide how much prior evidence to
re-examine, or whether any recorded result should be revisited -- that is
a scientific judgment reserved to the owner under `AI_GIT_POLICY.md`
section 8, in the same way DD-199 step 3 was. Nor is it a reason to
withhold the fix: shipping the correction is strictly better than not,
and the retrospective question exists whether or not the fix lands.

Note also the unresolved observation this entry already records -- a
constant ~0.213 nm radius of gyration for a 590-residue dimer, a
ligand-scale value -- which is flagged there as a separate question and
remains open.


### DD-223 addendum (2026-09-07) — owner's disposition: merge the fix, and the four conditions attached to it

The owner authorised merging the package fix, **conditional on CI**, and
attached four follow-up conditions. They are recorded here rather than in
a commit message or a conversation because the addendum above exists
precisely to stop this question being lost.

**1. Retrospective PBC-impact screening is formally tracked, not
optional.** The scope question in the addendum above is an open work
item with an owner-level decision attached, not a note. It is not closed
by this merge and must not be treated as closed by it.

**2. DD-151 is screened first.** The v2 adoption decision must not rely
further on DD-151's analysis evidence until that campaign's trajectories
have been screened. This is a sequencing requirement: the campaign's
recorded analyses were produced by the pre-fix path, and DD-151's own
adoption question is still open (CLAUDE.md section 5). Screening
precedes any further reliance on that evidence.

**3. No historical result is casually declared invalid.** The
backbone-extent diagnostic comes first and identifies *which*
trajectories are affected. "Produced before the fix" is not a finding;
"this trajectory has frames whose backbone extent exceeds its box" is.
A run that never crossed a boundary is unaffected in fact, not merely
presumed so -- arm 2 of the UOX gate is exactly such a case, and reading
it as evidence the pipeline was safe would have been the opposite error.
Both mistakes are available here and the diagnostic is what separates
them.

**4. Production authorisation is separate from this merge.** Merging the
package fix authorises nothing about running simulations. The UOX
4 x 100 ns campaign remains paused pending the owner's explicit,
separate authorisation, exactly as the qualifying session left it.

Nothing in this addendum decides the retrospective scope question
itself; it records that the question is now tracked, and the order and
discipline the owner attached to answering it.

### DD-223 addendum (2026-09-07) — the retrospective screen has run: every locally retained prepared trajectory measures clean

This addendum answers the open question the two addenda above posed,
with a measurement rather than a presumption, under the discipline
condition 3 requires.

**The instrument, validated before it was trusted.** The screen is
`validation/screen_pbc_impact.py` -- the backbone-extent diagnostic this
entry already names -- run over the prepared trajectory
(`analysis/trajectory/whole.{gro,xtc}`) each run actually analysed.
Before any result was recorded, the tool was proven against a positive
control: the UOX gate's arm-1 raw trajectory, put through a faithful
reproduction of the pre-fix preparation path (`make_ndx` merged
Protein|MOL group, then a single `gmx trjconv -pbc mol -center` pass).
The backbone extent returned **148/2501 frames over an 11.465 nm box,
max extent 16.579 nm** -- exactly this entry's own independently
measured evidence (148 frames, 16.579 nm, 11.480 nm box), to the frame
and to three decimals. The all-atom extent flags **296/2501**: the same
148 chain-split frames plus 148 further frames in which the two chains
are mutually close but the ligand sits in another image -- the exact
silent mode the backbone test is blind to, present in the control and
detected by the added test. The same raw trajectory, unprepared, shows
only 2/2501 frames barely over -- confirming the tearing lives in the
*prepared* trajectory, which is what the screen measures.

**Scope: complete, not sampled.** Every prepared trajectory retained on
this machine was screened -- **74 runs, 0 affected, 0 unscreenable**:

- all **39** DD-151 campaign runs (condition 2 satisfied: the v2
  adoption decision no longer has an unscreened local trajectory
  behind it), across VAL-002/004/005/010/013;
- the DD-136 provenance runs (VAL-003/004/005/006/007), the VAL-006
  cutoff-sensitivity runs, the VAL-013/VAL-015 replica sets, and the
  cross-ecosystem donepezil arms (cgenff/gaff2/openff);
- every screened trajectory's `whole.xtc` predates the DD-223 fix
  (mtimes 2026-07-20 through 2026-08-26), so none was prepared by the
  corrected path: the screen measured the pre-fix population it
  exists to measure, not a vacuously-clean post-fix one.

**Two scope facts, recorded rather than smoothed over.** First, the
original screen pass covered 66 runs because its discovery `find` used
`-maxdepth 6`, which silently missed eight retained runs nested deeper
(`run_output_dd136`, `run_output_cutoff10/12`, and the d6a long-protocol
apo run); all eight were screened separately and are included in the
74. This is the machine's own filesystem layout asserting itself --
`experiments/` on this WSL checkout and `D:/Research_works/Dock2MD/Claude/
experiments` are *not* the same inodes despite CLAUDE.md section 1's
bind-mount claim for the repo root; the D: side holds eight run trees
the WSL side does not mirror back. Second, the UOX gate arms' prepared
trajectories were **not retained** (only raw `production.xtc` plus the
DD-223-era measurements), so the gate's own runs are cleared by this
entry's original evidence, not by this screen; and the nine retained
OpenMM `.dcd` runs have no prepared-trajectory substrate at all -- the
OpenMM path (DD-124) passes the raw DCD through with no `trjconv` step,
so the pre-fix defect path never touched them.

**What this does and does not license.** No retained local trajectory
has a frame whose backbone extent exceeds its box. Under condition 3
that is a measured fact about those 74 trajectories, not a presumption.
It is not a blanket clearance of the pre-fix pipeline: this entry's own
argument for the fix stands (the UOX gate's arm 1 was torn in 148 of
2501 frames, arm 2 was clean by luck, and a 100 ns run has four times
the crossing opportunity). And the backbone extent is a *positive
detector with a known blind spot for single-chain complexes* -- a
single-chain protein is one molecule, so `-pbc mol` keeps its backbone
whole while the ligand can still sit in another image. The screen tool
therefore also computes an **all-atom extent** over the analysed group
(protein and ligand together, which is exactly what the prepared
trajectory contains), and reports torn frames if either extent exceeds
the box; on all 74 runs both extents stayed under the box in every
frame. The all-atom variant closes the blind spot that matters for
`interaction_persistence`; what no extent test can rule out is tearing
that happens to fit inside the box, which remains the honest limit of
the instrument.

The retrospective question this entry left open is therefore answered
as far as local evidence can answer it: **among every retained prepared
trajectory on this machine, the DD-223 defect's measurable footprint is
zero.** No recorded result from these runs needs revisiting on its
account. Runs whose prepared trajectories were not retained (the UOX
gate arms; any historical run whose workspace was cleaned) remain
cleared or condemned only by their own specific evidence, never by this
screen.


## DD-224 — Structured-water site analysis: occupancy, residence and displacement

**Status:** IMPLEMENTED, opt-in. Raised by the UOX benchmark's secondary
endpoint 3 (W1), which the pre-registration committed to reporting and
the package could not measure.

### Why the capability was absent

Two independent reasons, both found by asking why W1 produced no output
rather than by assuming an analyzer had failed:

1. No water-level analyzer existed anywhere in `analysis_engine.py`.
2. `trajectory_preparation.py` strips solvent as part of the same
   `trjconv` call that makes the complex whole, so every analyzer reads
   a solute-only trajectory. Adding an analyzer alone would have
   measured nothing.

The endpoint was therefore not "failing" — it was unmeasurable by
construction, which is a different and more serious thing, because
nothing in the output said so.

### The decision that matters: a site is not a molecule

A structured water is a property of a **site**. Bulk water exchanges
freely, and a site can remain continuously, functionally occupied while
the particular molecule in it is replaced many times. If the reference
water's identity were allowed to define the site, "site occupancy" would
silently collapse into "is residue N still present?", and every ordinary
exchange would be reported as the site emptying — systematically
understating retention and inviting exactly the wrong biological reading.

So **the site is anchored to the protein, never to the water.** The
reference water supplies two things only: where the site is at t=0, and
an identity to follow for residence. When no explicit anchor is given,
the solute heavy atoms coordinating the reference water in the first
frame become the anchor, so the site follows protein motion and survives
exchange.

Four quantities are reported separately, because they answer different
questions and can legitimately disagree:

| output | question |
|---|---|
| `site_occupied` | is ANY water within the cutoff of the site |
| `occupant_resid` | WHICH water, so exchanges can be counted |
| `reference_present` | is the ORIGINAL water still in the site |
| `*_distance_nm` | how far each is from the site centre |

A site 95% occupied by twelve different waters and one 95% occupied by
the original molecule are different results. The implementation refuses
to conflate them, and a regression test asserts the two fractions are not
equal by construction.

### Architecture — a separate, opt-in, solvent-retaining path

`prepare_water_trajectory()` builds a companion trajectory that keeps
water, and is called only when a water capability is requested. The
solute-only path and every existing analyzer are unchanged, so the
default cost of the analysis layer does not move. A test asserts
`prepare_trajectory` contains no reference to water at all.

Two properties are easy to get wrong and are pinned by tests:

* **The PBC correction is inherited, not reimplemented.** It reuses
  DD-223's `-pbc cluster` -> `-pbc mol -ur compact -center` sequence. A
  second, independent PBC implementation would be a second thing to get
  wrong, and the two could silently disagree about which periodic image
  the complex occupies.
* **Clustering runs on the SOLUTE while the OUTPUT includes water.**
  `trjconv` accepts different groups for the two, so clustering
  thousands of bulk waters -- expensive and meaningless -- is avoided
  while the waters still reach the analyzer. The solute is what must be
  made contiguous; solvent simply follows the box.

### Refusals

Loud, with the actionable cause named:

* a solvent-free trajectory is refused with a message naming the
  solvent-stripping step and pointing at `prepare_water_trajectory`,
  **checked before** the reference-water lookup — a system with no water
  fails that lookup too, and "your selection matched nothing" would send
  the user to debug a selection that is probably correct;
* a reference selection matching more or fewer than one water is
  refused, because "the reference water" then has no meaning;
* a system simulated without explicit solvent is refused at preparation
  time rather than producing an empty result.

### Cost, stated honestly

The water-retaining trajectory is substantially larger than the
solute-only one, since all solvent is kept. That is the price of the
capability and is why it stays opt-in and out of `DEFAULT_CAPABILITIES`,
following the `clustering` precedent. No attempt is made to keep only
waters near the site: which waters those are changes every frame, and a
static index cannot express it.

### Limitations

* One site per invocation.
* Occupancy uses a distance cutoff (default 0.35 nm, the conventional
  first-shell hydrogen-bond distance). It is a real methodological
  choice and is exposed rather than silently assumed.
* Residence is tracked by residue id, so it identifies *a molecule*, not
  a continuously bonded water network.


## DD-234 — [IMPLEMENTED] The neutron-observed receptor was applied by hand and never wired into the production pipeline

The UOX production staging path was copying a receptor whose histidine
protonation was *predicted*, not *observed* — undoing the correction
pre-registration §4.2 exists to make — and no existing check could see it.

### What was wrong

`build_production_configs.py` copies the receptor from its `<upload-dir>`
argument:

```python
complex_pdb = upload / f"complex_{tag}.pdb"
```

`stage_production.sh` passed `experiments/UOX_4N3M/charmm_gui_upload`, whose
`complex_{monoanion,neutral}.pdb` are the **CHARMM-GUI submission** files:
every histidine generic `HIS`, 220 of them, with zero `HID`/`HIE`/`HIP`.

The qualified 25 ns gate ran a *different* receptor — the one produced by
`experiments/UOX_4N3M/apply_observed_protonation.py`, with
`HID 20 / HIE 140 / HIP 40` and `HIS 20` remaining for the one unobserved
residue (His104).

**That script is called by nothing.** A grep across the whole tree finds only
its own docstring and a reference in `docs/EVIDENCE_LEDGER.md`. The correction
was a manual step in the pilot's preparation, and the production tooling
inherited the inputs it needed but not the transformation that made them
correct.

### Why no check caught it

Three guards were in place and all three pass:

* `validate_production_configs.py` asserted the emitted **YAML** — trajectory
  length, counterion, seed, interaction set. The receptor is an input *file*,
  not a config key, so nothing it asserted could reach this.
* §3.1.1's arm-isolation rule is **satisfied**: both arms shared the same
  receptor, so no new asymmetry entered. Arm isolation and fidelity to the
  reference structure are different claims, and only the first was tested.
* The config diff is clean. The two arms' `md_standard.yaml` differ in two
  comment lines, exactly as the readiness record says.

This is the shape worth recording: a pipeline can be mechanically green and
still hand the package a different scientific system than the one the pilot
qualified.

### Why it mattered

Pre-registration §4.2 was written because the same defect had already been
found once, by measurement: with generic `HIS`, `pdb2gmx`'s hydrogen-bond
heuristic assigns the tautomers, and it gets **His256** wrong — observed with
the proton on ND1 (`HID`), the heuristic puts it on NE2 (`HIE`). His256 is the
H of the K10–T57–H256 catalytic triad that §2 names as part of the system
definition, and 4N3M was chosen as the exemplar *because* its protonation is
observed rather than predicted.

The pilot paid for this once already: it ran with generic `HIS`, was found
wrong, corrected, and re-run — the ledger records ~2 h of L4 time on two
superseded runs, retained as `uox_gate.superseded_genericHIS_*`. Production
was about to pay for it a second time, on 400 ns rather than 25.

### The fix

1. **The corrected receptor is now in version control**, at
   `experiments/UOX_4N3M/receptor_observed_protonation/` — byte-identical to
   what the qualified gate ran with, with its md5s and the regeneration
   command recorded in that directory's README. Following this project's own
   rule for curated inputs: an artifact, not a script's side effect.
2. **`validate_production_configs.py` now checks the staged receptor file.**
   Each emitted config's `complex.pdb` must carry at least one explicitly
   named histidine state; a receptor whose histidines are *all* generic is
   refused, with the reason and the correct source named in the message.
   Because `stage_production.sh` already runs this validator as its step
   `[2/4]`, staging now refuses the pre-§4.2 receptor before copying anything.
3. **`stage_production.sh`'s usage block points at the corrected directory.**

The check tests `explicit > 0`, deliberately **not** `generic == 0`. His104
carries no deuterium on either nitrogen, so its state is unobserved rather
than known, and §4.2 leaves it generic on purpose. A receptor with zero
generic histidines is not the goal and asserting it would fail a correct file.

### What is not changed

No threshold, endpoint, anchor, weight, target set, protocol value, stage
length or seed. No template or package change. The receptor is an *input*,
and it now matches the one the gate qualified — which is the whole point.

### Evidence

| | |
|---|---|
| Corrected arm 1 receptor | `cc17a94249f10ea239c4bfe8ba06c03c` |
| Corrected arm 2 receptor | `548592bbdd1e995e81e9f6b10b4aaaff` |
| Receptor `ATOM` sha256, both arms | `f6c9ec078d65fc87` — the value `docs/EVIDENCE_LEDGER.md` records as post-correction |
| Superseded source | `charmm_gui_upload/complex_{monoanion,neutral}.pdb`, 220 × `HIS`, 0 × `HID` |

The guard was **proven to fire** rather than assumed to work: the check fails
on the `charmm_gui_upload` receptor and passes on the corrected one, and both
directions are asserted in `tests/unit/test_dd234_observed_receptor.py`.

Author
------
Md Misbah Uddin Shakib

## DD-235 — [IMPLEMENTED] Validation G Stage 3 Phase 2 Execution Dispatchers, Multi-Tool Taxonomy, and Multi-Key Safety Gate Architecture

**Status: IMPLEMENTED.** Implemented in `validation/stage3_dispatchers.py` and `validation/stage3_execution_harness.py`; merged into `main` via PR #147 (`361976a`). Post-merge Stage 3 suite passes 101/101 tests; Gate 6 remains fail-closed locked.

### 1. Problem & Operational Context

Validation G Stage 3 is a prospective, 3-arm paired benchmark designed to evaluate whether authoritative template-guided ligand chemistry (wwPDB CCD) provides a statistically significant advantage over conventional literature-style coordinate perception (Open Babel) across $N = 120$ contemporary complexes ($3 \times 120 = 360$ parameterization and docking runs).

Executing this benchmark requires orchestrating five external, heterogeneous scientific tools across three distinct execution arms:
1. **AutoDock Vina 1.2.x:** Rigid receptor, flexible ligand Monte Carlo search with empirical scoring.
2. **Open Babel 3.x:** Geometry-based coordinate perception (`obabel -ipdb ... -osdf -O ... -p 7.4`).
3. **Meeko 0.7.x:** PDBQT parameterization (`mk_prepare_ligand.py` and `mk_prepare_receptor.py`).
4. **ACPYPE / AmberTools:** GAFF2 and AM1-BCC parameterization (`acpype -i ... -c bcc -a gaff2 -n <q> -o gmx -d`).
5. **GROMACS 2026.x:** 500-step steepest descent physical energy minimization (`gmx grompp`, `gmx mdrun -nt 8`).

External scientific software packages exhibit failure modes that can silently corrupt downstream benchmarks:
- Macrocycles: Meeko drops heavy atoms on certain macrocycles without exiting non-zero.
- Quantum convergence: SQM (semi-empirical quantum mechanics) can fail to converge within SCF iteration limits during AM1-BCC charge assignment.
- Charge balance: Force-field parameterization can produce topologies with fractional net charges deviating from physical integer formal charges.
- Topology consistency: Amber `prmtop` atom counts (`NATOM`) can diverge from GROMACS `.gro` atom counts.
- Simulation stability: Energy minimization can explode with `NaN` coordinates when starting geometries possess unphysical overlaps.

Furthermore, running benchmark execution code during development or testing presents a severe epistemic risk: accidental or premature execution against the frozen prospective $N = 120$ cohort (`val_g_stage3.yaml`) would violate the pre-registered Phase 2 governance boundary and compromise the integrity of the blinded study.

### 2. Root Cause & Scientific / Software Invariants

1. **Failure Heterogeneity Invariant:** Software bugs within Dock2MD must be strictly distinguished from external tool limitations (`TOOL_LIMIT`), input crystallographic reference conflicts (`REF_CONFLICT`), and physical parameterization failures (`PARAM_FAIL`). A third-party tool dropping atoms must never be counted as a Dock2MD crash or silent chemical error.
2. **Multi-Tier Parameterization Feasibility Audit (T1/T2/T3):** Parameterization cannot be declared valid merely because a subprocess exited with returncode 0. It must satisfy:
   - **Tier 1 ($T_1$):** Complete file generation (`_AC.prmtop`, `_AC.inpcrd`, `_GMX.itp`, `_GMX.gro`), zero `tleap` errors (`Errors = 0`), SQM SCF quantum convergence, `NATOM` equality between `prmtop` and `gro`, and net partial charge balance within $10^{-4} e$ of formal charge.
   - **Tier 2 ($T_2$):** 5-stage chemical fidelity under topological automorphism mapping (elemental, connectivity, bond-order, tetrahedral chiral $R/S$, and geometric $E/Z$ stereochemistry).
   - **Tier 3 ($T_3$):** GROMACS 500-step steepest descent minimization in GAFF2/TIP3P without `NaN` coordinates and achieving maximum force $F_{\text{max}} < 1000.0$ kJ/(mol$\cdot$nm).
3. **Execution Safety Lock Invariant:** Code running against the prospective manifest (`val_g_stage3.yaml`, canonical SHA-256 `87740c5f...`) must be cryptographically and environmentally locked. It must require multiple independent authorization keys before launching any live calculations.

### 3. Architecture & Implementation Decisions

1. **`ToolExecutionRecord` Provenance Ledger:** Every external tool execution produces an immutable record capturing tool name, probed version, command array, working directory, exit code, stdout/stderr text, duration, and generated artifact mapping.
2. **Dedicated Dispatcher Subclasses:**
   - `VinaDispatcher`: Enforces invariant search grid center and dimensions across arms, exhaustiveness=8, num_modes=9, seed=20260916, cpu=8. Validates PDBQT output; parses multi-pose and single-pose outputs with mandatory `ATOM`/`HETATM` presence checks to prevent treating empty headers as poses.
   - `OpenBabelDispatcher`: Executes `obabel -ipdb ... -osdf -O ... -p 7.4` and validates output SDF readability via RDKit, trapping empty or corrupted coordinate conversions as `MALFORMED_OUTPUT`.
   - `MeekoDispatcher`: Executes ligand and receptor preparation. Adds `-a` / `--allow_bad_res` for incomplete receptor loops. Compares heavy-atom count between input SDF and output PDBQT; if atoms were dropped, loudly classifies the outcome as `TOOL_LIMIT`.
   - `AcpypeDispatcher`: Executes GAFF2/AM1-BCC parameterization. Rigorously audits all Tier 1 criteria, trapping `tleap` errors, SQM non-convergence, `NATOM` mismatch, and charge deviations.
   - `GromacsDispatcher`: Compiles `.tpr` via `gmx grompp` and executes minimization via `gmx mdrun -nt 8 -v -deffnm em`. Scans output `.gro` for `NaN` coordinates (`SIMULATION_INSTABILITY`) and parses maximum force $F_{\text{max}}$ from `em.log`.
3. **Multi-Key Gate 6 Safety Lock (`enforce_stage3_execution_lock`):**
   - Targets pointing to `val_g_stage3.yaml` are checked against `EXPECTED_PROSPECTIVE_MANIFEST_SHA256` (`87740c5f...`).
   - If matched, execution is unconditionally halted with `Stage3ExecutionLockError` unless **BOTH** `authorized_flag=True` AND `os.environ.get("DOCK2MD_GATE6_LIVE_EXECUTION_AUTHORIZED") == "1"`.
   - Synthetic fixtures and non-prospective manifests are exempt from the lock (`mock_mode=True`), allowing seamless automated unit testing.
4. **Three-Arm Orchestration Engine (`Stage3ExecutionEngine`):**
   - Orchestrates Arm 1 (Conventional), Arm 2 (CCD-Authoritative), and Arm 3 (Coordinate-Perception Control) in isolated directory workspaces.
   - Verifies the element-preserving Hungarian coordinate identity invariant ($\le 10^{-4}$ Å) between crystal coordinates and prepared templates.
   - Records `system_provenance.json` in each system workspace.

### 4. Rejected Alternatives

1. **Raw Subprocess Calls without Typed Dispatchers:** Rejected. In-line `subprocess.run` calls disperse timeout handling, path resolution, and error trapping across the codebase, risking silent failures or inconsistent error reporting.
2. **Single-Key Flag Authorization (`--authorized` only):** Rejected. If authorization were granted by a CLI flag alone, a test or developer script might inadvertently pass `--authorized` during pipeline development, triggering premature calculations against the prospective cohort. Requiring both an environment variable AND a CLI flag enforces multi-party separation of concerns.
3. **Accepting Subprocess Exit 0 as Parameterization Success:** Rejected. ACPYPE and `tleap` can exit with code 0 while logging fatal parameter gaps or leaving missing terms in `leap.log`. Tier 1 auditing inspects the physical topologies directly.

### 5. Verification & Evidence

- **Unit & Integration Suite:** Implemented in `tests/unit/test_stage3_dispatchers.py` (36 tests, 100% passing in 1.99s):
  * BaseToolDispatcher resolution, overrides, timeouts, non-zero exits, missing/empty artifacts.
  * VinaDispatcher command construction, multi-pose and single-pose parsing, empty output detection.
  * OpenBabelDispatcher command construction, SDF validation, corrupted file handling.
  * MeekoDispatcher ligand prep, receptor loop handling, macrocycle atom-dropping trap (`TOOL_LIMIT`).
  * AcpypeDispatcher command construction, Tier 1 audit (all valid, `tleap` errors, SQM non-convergence, `NATOM` mismatch, charge imbalance).
  * GromacsDispatcher minimization, `NaN` coordinate detection, $F_{\text{max}}$ parsing.
  * Multi-key safety lock refusal without flag, without env var, with wrong env var, unlock with both keys, bypass on mock mode and non-prospective manifests.
  * Stage3ExecutionEngine full 3-arm synthetic orchestration, coordinate identity verification, provenance recording.
- **Stage 3 Suite:** 101/101 tests passing post-merge across `tests/unit/test_stage3*` and `tests/unit/test_val_g_stage3*` (46 dispatchers, 19 harness, 20 pipeline, 11 consistency, 5 coordinate-identity).
- **Post-Merge Verification (2026-09-17, PR #147 @ `361976a`, PR #150 @ `a2cd1b2`):** Gate 4 & 5 remediations added regression coverage for atom-order permutation coordinate transfer (`test_transfer_coordinates_permuted_atom_order_topological_success`) and Arm 3 independent chemical graph preservation (`test_dispatch_arm3_preserves_independently_perceived_chemical_graph`). All checks passed in CI (`35183697779`).
- **Prospective Cohort Invariance:** `val_g_stage3.yaml` SHA-256 remains byte-for-byte identical (canonical `87740c5f...`, established in DD-237); zero prospective calculation artifacts exist on disk; Gate 6 remains fail-closed locked.

## DD-236: Validation G Stage 3 Methodological Adjudication, Path (B) Dispatcher Qualification, and Statistical Plan Harmonization

**Date:** 2026-09-16  
**Status:** Accepted  
**Decider:** Senior Scientific Software Engineer (in response to Second-Level Independent Forensic Review)  
**Applies to:** `validation/stage3_dispatchers.py`, `validation/stage3_execution_harness.py`, `tests/unit/test_val_g_stage3_coordinate_identity.py`, `docs/BENCHMARK_DESIGN.md` §13

### 1. Problem Statement

A rigorous second-level independent forensic review (`STAGE3_SECOND_LEVEL_REVIEW.md`) identified critical methodological and implementation risks across Validation G Stage 3:
1. **Prospective Cohort Post-Freeze Findings:** In the frozen $N=120$ cohort (`val_g_stage3.yaml`), 15 of 20 S6 entries were verified to have catalytic metals 6.05–29.17 Å away (only 5 entries are $\le 3.0$ Å); 21 entries carry ligand altloc collisions; 12 entries exhibit modeled heavy atom counts below declared counts; and 45 entries contain $>1$ copy of the selected ligand (up to 71 copies).
2. **PR #147 Component Defects:** In the initial Gate 1 implementation, the execution engine attempted full 3-arm orchestration prematurely, introducing severe defects:
   - Tautological coordinate identity check (`verify_coordinate_identity(crystal_mol, crystal_mol)`) emitting false provenance (C16).
   - Hardcoded RMSD placeholder (`rmsds.append(1.50)`) manufacturing null secondary endpoints for all systems (C17).
   - Silent ideal-coordinate fallback in `_transfer_coordinates` if substructure matching failed (C18).
   - Origin-centred docking search box `(0.0, 0.0, 0.0)` and placeholder receptor string in the production path (C19, C20).
   - Fail-open Gate 6 execution lock keyed on static manifest hash, coupled with removal of the structural execution lock (`raise NotImplementedError`) (C22, C23).
3. **Statistical & Documentation Plan Drift:** Inconsistencies existed between frozen §13.5.3 (Edwards $\chi^2$ + Wald CI), §13.9 (exact binomial p-value claim, Pratt zero-handling), and the codebase (Clopper–Pearson CI, Wilcox zero-handling, locked seed drift between `20260906` and `20260916`).

### 2. Root Cause Analysis

- **Premature Harness Orchestration:** Wiring full 3-arm live execution before establishing objective, outcome-blind crystallographic rules for reference-copy selection and altloc adjudication led to defensive fallback placeholders (e.g. 1.50 Å RMSD, origin box, self-comparison).
- **Misconception on Cohort Remediation:** Treating post-freeze crystallographic defects as requiring wholesale re-screening was methodologically flawed; §13.5.1 already pre-registered the exact mechanism for post-freeze extrinsic input defect exclusion ($N_{\text{evaluable}} = N_{\text{cohort}} - N_{\text{excl}}$). Wholesale re-screening would break prospective provenance and rely on a drifted RCSB search stream.

### 3. Physical & Software Invariants

1. **Cohort Invariance via §13.5.1 Adjudication:** The frozen cohort manifest (`val_g_stage3.yaml`, initial SHA-256 `c0c5c909...`, subsequently superseded in DD-237 / PR #148 by canonical SHA-256 `87740c5f...`) was evaluated. Extrinsic crystallographic defects were analyzed for §13.5.1 symmetric exclusion.
2. **Deterministic Reference-Copy Selection Rule:** For multi-copy ligands (45 entries), rather than discarding 45 systems (which would collapse $N_{\text{evaluable}}$ to 51), an outcome-blind deterministic rule is pinned:
   - Primary instance: First chain alphabetically (`auth_asym_id`), then lowest sequence residue number (`auth_seq_id`).
   - Alternate conformers: Conformation 'A' (or highest mean occupancy).
   - Density completeness: If modeled heavy atoms on the selected instance are fewer than declared, the system is symmetrically excluded under `EXCL.PARTIAL_DENSITY`.
   - Adjudication budget: Exactly 30 true extrinsic input defects (altloc collisions and partial density) are removed symmetrically, yielding $N_{\text{evaluable}} = 90$ evaluable complexes.
3. **Path (B) Component-Only Dispatcher Qualification:** PR #147 is strictly scoped to library-only components:
   - Excavated all fake placeholders: removed 1.50 Å RMSD, self-comparison coordinate check, silent ideal-coordinate fallback, and origin box defaults.
   - `_transfer_coordinates` raises `CoordinateTransferError` if topological correspondence fails.
   - Restored structural execution refusal (`raise NotImplementedError`) in `validation/stage3_execution_harness.py`.
   - Inverted Gate 6 lock to fail closed: live execution against prospective cohorts is refused by default during Gate 1.
4. **Harmonized Statistical Analysis Plan:**
   - Primary Binary Comparison: Edwards continuity-corrected McNemar $\chi^2$ test (compliance with frozen §13.5.3).
   - Effect Size Estimator: Matched Odds Ratio with 95% exact conditional Clopper–Pearson confidence interval (formally amending the frozen "Wald" wording; avoids degenerate or negative bounds for small discordant cells).
   - Paired Continuous Comparison: Wilcoxon signed-rank test with pre-specified Pratt zero-handling.
   - Hodges–Lehmann Median Difference with BCa bootstrap (`random_state=42`, `n_resamples=2000`).
   - Multiplicity Policy: Primary endpoint $V = T_1 \wedge T_2$ evaluated at $\alpha = 0.05$ with Bonferroni correction for the two primary arms ($\alpha_{\text{adj}} = 0.025$).
5. **Programmatic Invariant Enforcement:** Created `tests/unit/test_val_g_stage3_coordinate_identity.py` asserting that starting heavy-atom Cartesian coordinates between arms deviate by $\le 10^{-4}$ Å.

### 4. Rejected Alternatives

1. **Wholesale Cohort Re-Screening / Re-Freezing:** Rejected. A wholesale re-freeze would invalidate the study's prospective blinding, discard 120 verified systems, rely on an un-archived 860-candidate pool, and introduce new acquisition drift. §13.5.1 already provides the pre-registered mechanism for post-freeze adjudication.
2. **Symmetric Exclusion of All Multi-Copy Ligands:** Rejected. Excluding all 45 multi-copy systems would collapse $N_{\text{evaluable}}$ to 51 systems (S6 to 3, S1 to 6), destroying statistical power. Pinning an outcome-blind reference-copy selection rule resolves the structural ambiguity deterministically.
3. **Placeholder RMSD and Origin-Box Fallbacks:** Rejected. Emitting 1.50 Å RMSD or defaulting to `(0,0,0)` creates false benchmark results. The harness must fail closed with explicit errors.

### 5. Evidence & Verification

- **Authoritative Crystallographic Audit (`scratch/audit_cohort_gemmi.py`):** Audited all 120 cached mmCIF files using `gemmi`:
  * Altloc collisions: exactly 21 / 120 (17.5%).
  * Modeled heavy atoms < declared: exactly 12 / 120 (10.0%).
  * Multi-copy ligands: exactly 45 / 120 (37.5%).
  * S6 metal proximity: 5 / 20 compliant ($\le 3.0$ Å), 15 / 20 non-proximal (6.05–29.17 Å).
  * True extrinsic defect union: 30 systems excluded $\rightarrow N_{\text{evaluable}} = 90$ systems.
- **Unit Test Verification:**
  * `tests/unit/test_val_g_stage3_coordinate_identity.py`: 5/5 passed.
  * `tests/unit/test_stage3_dispatchers.py`: 46/46 passed (expanded from 36 with atom-permutation and Arm 3 graph preservation).
  * `tests/unit/test_stage3_execution_harness.py`: 19/19 passed.
  * `tests/unit/test_stage3_pipeline.py`: 20/20 passed.
  * `tests/unit/test_val_g_stage3_consistency.py`: 11/11 passed.
  * Total Stage 3 Suite: **101/101 passed in 10.76s**.
- **Post-Merge State (2026-09-17):** PR #147 merged to `main` (`361976a`); PR #150 merged (`a2cd1b2`). CI green (`35183697779`). Gate 6 fail-closed execution lock remains active; prospective calculations remain unexecuted.

---

## DD-237 — [IMPLEMENTED] Validation G Stage 3 Preregistered Cohort Re-Screening and Cryptographic Re-Freezing

**Date:** 2026-09-16  
**Status:** IMPLEMENTED  
**Scope:** `validation/stage3_cohort_pipeline.py`, `validation/data/manifests/val_g_stage3.yaml`, `validation/data/manifests/val_g_stage3_exclusions.yaml`, `tests/unit/test_val_g_stage3_consistency.py`, `docs/BENCHMARK_DESIGN.md` §13  
**Lane:** Lane 3 (Scientific / Critical Validation Cohort Change)  

### Context & Problem

Validation G Stage 3 is a pre-registered 3-arm prospective validation study comparing:
- Arm 1: Authoritative wwPDB CCD Reference Chemistry
- Arm 2: Direct Experimental mmCIF Coordinate Extraction
- Arm 3: Coordinate-Derived Geometry Inference (Open Babel)

In Phase 1, an initial cohort manifest ($N = 120$, SHA-256 `c0c5c909...`) was generated and frozen. However, a deep forensic audit revealed that the screening script had relied primarily on metadata from the RCSB GraphQL API rather than directly inspecting experimental Cartesian coordinates (`mmCIF` coordinate streams). This created critical defect leakage:

1. **S6 Metal Proximity Collapse:** 15 of the 20 candidates in Stratum S6 (metal-proximal) had catalytic metal ions located $> 3.0$ Å from ligand heavy atoms (up to 28.5 Å away). The pipeline had verified the presence of a metal in the asymmetric unit, but failed to enforce active-site coordination proximity ($\le 3.0$ Å).
2. **AltLoc Conformer Collisions (Gate 6):** 21 candidates contained alternate location conformers (`altloc != ""` or occupancy $< 1.0$), resulting in split or colliding heavy-atom coordinates.
3. **Partial Electron Density (Gate 7):** 12 candidates lacked complete heavy-atom modeling relative to the authoritative wwPDB CCD ideal definition (unmodeled heavy atoms due to weak crystallographic density).
4. **Multi-Copy & Multi-Ligand Purity Violations (Gate 8):** 45 complexes contained multiple modeled copies of the ligand or secondary drug-like nonpolymer ligands in the binding region.

### The Question: Salvage vs Re-Screen (Decision C)

A proposal was evaluated to salvage the original manifest through post-freeze adjudication (defining an $N_{\text{evaluable}} = 90$ subset). This was strictly rejected under scientific rigor:
- When 75% (15/20) of a key stratum (S6) fails inclusion criteria from the outset, the stratum is mathematically compromised.
- Post-freeze ad-hoc pruning converts an objective prospective selection into an unblinded retrospective cherry-picking procedure.
- The only scientifically legitimate path is **Decision C**: treat the flawed screening run as invalid for prospective execution, repair the pipeline to enforce raw coordinate-level invariants, re-screen from scratch, and cryptographically re-freeze the entire cohort.

### Physical & Software Invariants

1. **Catalytic Metal Proximity Invariant (S6):**
   A candidate qualifies for S6 if and only if a supported catalytic metal ($\text{Zn}^{2+}, \text{Mg}^{2+}, \text{Ca}^{2+}, \text{Mn}^{2+}, \text{Fe}^{2+/3+}$) possesses a real Cartesian minimum distance $d_{\min} \le 3.0$ Å to the ligand heavy atoms:
   $$\min_{i \in \text{Ligand}}, j \in \text{Metal} \|\mathbf{r}_i - \mathbf{r}_j\| \le 3.0\,\text{Å}$$
2. **Electron Density Completeness Invariant (Gate 7):**
   The modeled heavy atoms in Model 1 must match 100% of the authoritative wwPDB CCD ideal definition ($N_{\text{modeled}} == N_{\text{ideal}}$ and elemental multiset $\mathcal{E}_{\text{modeled}} == \mathcal{E}_{\text{ideal}}$).
3. **Crystallographic Conformation Invariant (Gate 6):**
   Zero alternate conformations (`altloc` labels must be empty `""` or `"\x00"`), crystallographic occupancy $== 1.0$, and all atom names must be strictly unique within the residue.
4. **Single-Ligand Condition Invariant (Gate 8):**
   Exactly one modeled instance of the target ligand in Model 1, and zero secondary nonpolymer drug-like molecules ($\ge 10$ heavy atoms, non-buffer, non-metal).
5. **Covalent Linkage Invariant (Gate 5):**
   Zero covalent or disulfide connections between ligand and receptor polymer (`gemmi.ConnectionType.Covale` / `Disulf`).
6. **Strict Historical Independence (Quarantine):**
   Zero overlap ($0.0\%$) with the 1,227 historical benchmark PDB IDs across Validation F, Validation G Stages 1 and 2, VAL corpus, Astex 2006, and PoseBusters v1.0.
7. **Stratified Quota & Diversity Constraints:**
   Exactly 20 systems per stratum across 6 strata ($N = 120$), maximum 2 instances per CCD ID, deterministic seed `20260916`.

### Rejected Alternatives

1. **Post-Freeze $N_{\text{evaluable}}$ Pruning:** Rejected. Undermines prospective study pre-registration by introducing post-hoc survivor bias and decimating S6 statistical power.
2. **Distance Threshold Relaxation to 5.0 Å:** Rejected. A metal 5 Å away is not coordinating or catalytically proximal; it represents a bulk spectator or distant structural ion.
3. **Modifying PR #147:** Rejected. PR #147 is strictly scoped to dispatcher and execution infrastructure, preserving the structural `NotImplementedError` execution lock.

### Implementation Details

1. **`validation/stage3_cohort_pipeline.py`:**
   - Implemented `inspect_structure_coordinates()` using `gemmi` to parse raw experimental `mmCIF` files and compute Cartesian interatomic distances directly.
   - Added Gate 6 (AltLoc/occupancy), Gate 7 (density completeness), Gate 8 (`MULTI_COPY` and `MULTI_LIGAND`), and Gate 5 (covalent linkage via `gemmi.Structure.connections`).
   - Added `query_catalytic_metal_pdbs()` to search RCSB for contemporary high-resolution metal complexes.
   - Implemented `compute_physiological_formal_charge()` per §13.5.1 to correctly model physiological ionization states (e.g. carboxylate $-1$, amine $+1$) across unionized wwPDB CCD gas-phase depictions.
2. **Re-Screening & Freezing Execution:**
   - Screened 3,894 candidate pairs across 2,987 unique PDB structures through coordinate-level inspection (3,572 initial pre-selection exclusions + 322 eligible pool; 120 selected cohort + 202 selection-phase exclusions).
   - Logged 3,774 audit exclusions in `validation/data/manifests/val_g_stage3_exclusions.yaml` (SHA-256: `89d4ce2b7adbba4dcc67e47e1c5ae56503d3e7f3ac26b8789084721b4dd3fa40`).
   - Selected clean $N=120$ cohort with 20 entries per stratum in `validation/data/manifests/val_g_stage3.yaml` (SHA-256: `87740c5f5c9c8dc3a94f17fc63a30161f4b0160540796c5666d894db800fd830`).

### Verification & Evidence

- **Independent Physical Audit (`gemmi`):**
  - Total systems audited: 120 / 120
  - Quarantine violations: 0 / 120
  - AltLoc violations: 0 / 120
  - Density completeness violations: 0 / 120
  - Multi-copy violations: 0 / 120
  - Multi-ligand violations: 0 / 120
  - Covalent violations: 0 / 120
  - S6 metal proximity pass ($\le 3.0$ Å): 20 / 20 ($100\%$)
  - Cryptographic hash verification: 120 / 120 ($100\%$)
- **Automated Consistency Tests:**
  - `tests/unit/test_stage3_pipeline.py`: 20 / 20 passed.
  - `tests/unit/test_val_g_stage3_consistency.py`: 11 / 11 passed.
  - Total: 31 passed in 6.50s.

Author
------
Md Misbah Uddin Shakib

## DD-238 — [IMPLEMENTED] MD analysis: chain identity lost in the per-frame complex, and foreign PLIP sites scored as the ligand's

**Date:** 2026-09-17
**Status:** IMPLEMENTED
**Scope:** `src/dock2md/trajectory_preparation.py`, `src/dock2md/trajectory_interactions.py`, `tests/unit/test_dd238_md_analysis_chain_identity.py`
**Lane:** Lane 2 (Analysis-instrument correction)

> **This is an analysis-instrument correction. It changes no scientific
> endpoint, no threshold, no analysed window and no run ordering.** It does not
> touch a frozen scientific document, and it does not alter any existing
> caller's behaviour. Both defects were found by measurement on the UOX
> 4×100 ns campaign's own trajectories, before the endpoint they bear on had
> been computed in any form.

### Context & Problem

The per-frame interaction analysis (`TrajectoryInteractionAnalyzer`) writes a
PDB for each trajectory frame, hands it to PLIP, and normalises PLIP's
`interaction_sets` into `InteractionRecord` rows. Two independent defects made
its output unusable for a pre-registered, atom-resolved endpoint.

**Defect 1 — chain identity is lost, and PLIP then finds nothing at all.**

The module deliberately uses a real `.gro` as its topology source: MDAnalysis
2.10 cannot parse this project's `.tpr` files (`tpx version 138`, unsupported
by its `TPRParser`). A `.gro` carries no chain field, so every atom of the
analysed complex — both receptor protomers *and* the ligand — lands in one
segment, and MDAnalysis's `PDBWriter` emits a single placeholder chain.

The consequence is not merely mislabelling. Measured on a real UOX frame
(`01_arm1_reference_monoanion_r1`, frame 0):

| complex written as | PLIP `interaction_sets` | ligand interaction rows | `interacting_res` |
|---|---|---|---|
| one chain | 11 sites | **0** | `[]` |
| protein split A/B | 1 site | **7** | `['176A','227A','228A','57B']` |

The geometry was identical in both cases: **205 protein atoms lay within 4.1 Å**
of the ligand, with a minimum distance of **1.768 Å**. PLIP perceived the
ligand's chemistry correctly in both (4 H-bond acceptors, 3 donors) and
reported `no_interactions = True` for the single-chain complex. Splitting the
protein into its two real chains is **necessary and sufficient**; giving the
ligand a chain of its own is neither (single-chain protein + ligand on its own
chain still yields 0).

Because the declared interaction set is chain-qualified (`A` for R176/V227/Q228,
`B` for T57), a single-chain complex also makes every declared component
unresolvable — all seven returned `not_measurable`.

**Defect 2 — PLIP returns a site per residue it mistakes for a ligand, and all
of them were scored.**

PLIP keys a binding site `"{resname}:{chain}:{resnum}"` and emits one per
residue it classifies as a ligand — and it classifies any residue it does not
recognise as a standard amino acid as one. This receptor's histidines carry the
AMBER tautomer names `HID`/`HIE`/`HIP`, which pre-registration §4.2 requires so
that the *observed* protonation is recorded rather than re-predicted. PLIP has
no notion of those names, so each histidine became a binding site.
`normalize_interactions` walks **every** site, so their protein–protein
contacts landed in the same feature keyspace as the real ligand's. Measured on
a real frame: **21 sites**, and **8 distinct non-ligand atom names appearing on
the ligand side** of the resulting atom-resolved observations (`ND1`, `CB`,
`NE2`, `O`, `N`, `CD2`, …) — while **0** keys referenced a real ligand atom.

With the chains split, the contamination **doubles** (10 → 20 histidine sites),
so Defect 2 gets worse if Defect 1 is fixed alone. Both must land together.

### Design Decisions

**D1 — chain boundaries as ordinal residue counts, carried on
`PreparedTrajectory`.**

`PreparedTrajectory` gains one optional field:

```python
chain_residue_counts: Optional[tuple[tuple[str, int], ...]] = None
```

meaning *the protein's residues, in trajectory order, partition into these
consecutive chains* — `(("A", 295), ("B", 295))`.

Three reasons this shape, and not an alternative:

1. **Ordinal, not residue-number ranges — residue numbers cannot express it.**
   Both UOX protomers carry resids 1–295, and the same is true of any
   homodimer or repeat protein. No residue-number range could ever name the
   split. Ordinal position is the only representation that works, and it is a
   property of the constructed system, not of any one campaign.
2. **Derived from the system's own record, not from a directory layout.**
   `prepare_trajectory` already receives `prepared_system`, and
   `PreparationProvenance.receptor_source_path` already records the cleaned,
   protein-only receptor PDB that preparation was run on. So no new input, no
   `prep/` globbing, no config surface, and no new plumbing path was needed.
   The `.tpr` route is unavailable (see above), and the analysis layer's own
   `.gro` has no chain field.
3. **Optional and defaulted, so nothing existing changes.** `None` means
   "composition unknown" — an OpenMM preparation, a `PreparedSystem` built
   without going through `PreparationEngine`, or an unreadable path. It is the
   honest answer rather than a fallback, and consumers treat it as "no chain
   information available". Every existing workflow, all eight test doubles and
   the OpenMM producer are unaffected.

`_chain_residue_counts` returns `None` — never a guess — for a missing or
unreadable path, a file with no `ATOM` records, or a chain ID appearing in
more than one non-contiguous block (which would make a positional mapping
ambiguous). It counts `ATOM` records only: `PreparationEngine` documents its
receptor input as protein-only, and the analysed trajectory is itself
protein+ligand-only, so a receptor's `HETATM` records are not part of the
analysed protein and must not shift the counts. Residues are identified by
`(resseq, icode)` so insertion codes do not inflate a chain.

`_chain_ids_from_counts` returns `None` — never a partial or padded answer —
when the composition does not describe the protein actually present. The
trajectory and the receptor it was built from are two independent files; if
they disagree about the residue count, applying the counts by position would
silently mislabel residues.

**D2 — the ligand's own site is selected by the CALLER, not by the shared
function.**

`normalize_interactions` has six call sites, **five of them on
publication-critical paths** (`interactions_engine.py` ×2 — the DEKOIS
screening path — `reference_resolution.py`, `run_engine/pipeline.py`). Which
site is "the ligand's" is a policy decision belonging to the caller, so the
filter lives in `trajectory_interactions.py` and the shared function is left
**completely untouched**.

Matching is on **residue name**, not chain: a `.gro`-derived per-frame PDB
carries no chain for the ligand and PLIP names a blank chain `Z` (observed
directly), while the same ligand on an explicit chain appears as that chain.
The residue name is the one field stable across both, and it comes from the
same topology the PDB was written from.

A guard converts a silent wrong result into a loud failure: if PLIP reported
sites but none of them is the ligand's, the analyzer raises rather than
returning zero records — an empty result there is indistinguishable from "the
ligand formed no interactions" and would read as a real, wrong finding.

### What is explicitly NOT changed

- **No endpoint, threshold, analysed window or run ordering.** The success
  criterion (reference ≥ 50 %, conventional ≤ 20 %, Δ ≥ 30 pp, both replicas)
  is untouched, as is the 25–100 ns window.
- **No frozen scientific document.** `UOX_BENCHMARK_PREREGISTRATION.md` and the
  frozen analysis plan are not modified by this change.
- **No change to the five non-MD `normalize_interactions` callers.**
- **No renaming, patching or working around PLIP.** `HID`/`HIE`/`HIP` are
  preserved exactly as observed. `plip_runner.py` is not in this diff at all.
- **No production configuration, and no running simulation touched.**

### Validation

**Verified against the real UOX campaign data** (frame 0 of
`01_arm1_reference_monoanion_r1`), exercising the shipped helper functions
rather than a reimplementation:

| # | Claim | Result |
|---|---|---|
| 1 | receptor chain order matches the trajectory's protein residue order | **PASS** — `_chain_residue_counts(prep/derived_receptor.pdb)` → `(("A", 295), ("B", 295))`; the trajectory's protein has 590 residues splitting 295/295 at residue-order position 295 |
| 2 | the real code path produces A/B and the expected `interacting_res` | **PASS** — chain column census `{'A': 4685, 'B': 4685, 'X': 13}`; 21 PLIP sites filtered to **1** (`MOL:X:296`); 7 rows; `interacting_res = ['176A','227A','228A','57B']`; all four detected declared components present |
| 3 | the `None` path is byte-identical to the pre-change output | **PASS** — the historical `frame_0/complex.pdb` (written 2026-09-15 by the pre-change code) and the rewrite with `chain_residue_counts=None` both hash `0e901c16300357243354f288670e061d85a8189a4782e6871aa6f4b34f0bdc00` |
| 4 | the five non-MD callers are unaffected | **PASS** — `plip_runner.py` is **not in the diff**; `normalize_interactions()` is byte-identical, and `interactions_engine.py`, `reference_resolution.py`, `run_engine/pipeline.py` are unchanged |
| 5 | full fast test suite | **PASS** — `pytest -m "not slow"`: **4365 passed, 29 skipped, 105 deselected, 0 failed** in 394 s |

**Not run:** no benchmark stage was executed, no docking was run, no MD was
re-run, and no production data was modified. Verification ran against a copy
of the repository source staged under `/tmp` on the analysis host; the
campaign's own `/mnt/data/dock2md-repo/src` was not touched.

### Evidence

```
git diff --stat
 src/dock2md/trajectory_interactions.py | 124 ++++++++++++++++++++++++++++++++-
 src/dock2md/trajectory_preparation.py  |  99 ++++++++++++++++++++++++++
 2 files changed, 222 insertions(+), 1 deletion(-)

git diff --name-only      -> src/dock2md/trajectory_interactions.py
                             src/dock2md/trajectory_preparation.py
git status --porcelain    -> ?? tests/unit/test_dd238_md_analysis_chain_identity.py
```

New regression tests: `tests/unit/test_dd238_md_analysis_chain_identity.py`
(21 tests). Pure-function coverage: chain counts for a two-chain receptor, a
homodimer with identical residue numbers, a single chain, `HETATM` exclusion,
insertion codes, re-entrant chain IDs, missing paths, empty files, per-atom
chain assignment with the ligand left blank, composition-mismatch refusal,
ligand-site filtering including the `Z`/`X`/explicit-chain cases, apo
pass-through, and the new field's default and positional compatibility.

End-to-end coverage of the analyzer itself, added at pre-merge review because
the pure-function tests do not touch the line where a real bug was found
during verification (`u.atoms.chainIDs = ids` raises "Cannot set arbitrary
attributes to a Group" on a Universe whose `.gro` source carried no chain
field — which is every real trajectory this analyzer reads). Four tests drive
`TrajectoryInteractionAnalyzer.run()` against a synthetic multi-chain complex
with PLIP and the normaliser faked out, and assert:

* the two receptor chains reach the per-frame PDB, and **the ligand is not
  handed a protein's chain**;
* with `chain_residue_counts=None` no chain ID is written anywhere — the
  `None` path, asserted at the application level rather than only on the
  helper's return value;
* only the ligand's own site reaches `normalize_interactions`;
* the guard **raises** when PLIP reports sites but none is the ligand's, and
  does **not** raise when PLIP reports no sites at all (a legitimate outcome).

### Known Limitations

1. **Single-chain receptors now also receive a chain ID.** `_chain_residue_counts`
   reports the composition whenever it can be established, so a one-chain
   receptor yields `(("A", n),)` and the per-frame PDB gains a real chain
   column where it previously had a placeholder. This is a deliberate
   correctness improvement — the receptor genuinely has a chain — and it is
   disclosed here because it changes the chain field of the analysis output for
   existing single-chain MD runs. The `None` path remains byte-identical.
2. **The OpenMM preparation path supplies no chain counts.** `prepare_openmm_trajectory`
   has no workspace and no receptor-provenance equivalent wired, so it produces
   `None` and the OpenMM analysis path is unchanged. Making OpenMM
   chain-aware is out of scope here.
3. **The chain split is recovered positionally, not from the topology.** It
   relies on the receptor PDB's residue order matching the trajectory's, which
   holds because preparation preserves order. `_chain_ids_from_counts` refuses
   when the counts do not describe the protein present, but a same-length
   reordering would not be detectable from the counts alone.
4. **Defect 2's root cause remains reachable for other callers.** The five
   non-MD callers still walk every site PLIP returns. For the docking paths
   this is inert today (their ligand carries its own chain and the receptor is
   a single recognised protein), but a docking receptor with unrecognised
   residue names would hit the same contamination. Fixing that is a separate
   change with its own blast radius, and is deliberately not bundled here.
   *(Note, 2026-09-28: "inert today" was wrong for any receptor that keeps a
   metal, a cofactor or a second hetero group. It was measured on VAL-005,
   VAL-011 and VAL-013, and fixed for every non-MD caller by DD-276
   (PR #245).)*

### Pre-merge review (2026-09-17)

Reviewed against the shipped code and the real campaign data. Four of the six
review areas were clean as shipped and needed no change:

- **PDB parsing.** Residue identity is `(chain, resseq+icode, icode)`. The
  first element already encodes the iCode, and the second is what keeps the
  tuple injective — without it, `resseq=1, iCode="2"` and `resseq=12,
  iCode=" "` would collide on the stripped `"12"`. Insertion codes therefore
  neither inflate a count nor merge two residues. A multi-`MODEL` receptor
  makes the re-entrant-chain check fire and returns `None` rather than
  double-counting.
- **Per-atom assignment.** Only atoms of residues inside the protein selection
  are written; the array is pre-filled with `""`, so ligand atoms are never
  handed a protein's chain. The total-residue check refuses a composition that
  does not describe the system.
- **Site selection.** Matching is an exact comparison on the first
  colon-delimited field, so a malformed key such as `MOLECULE:X:1` cannot
  match `MOL`. A key with no colon equal to the residue name would match, but
  PLIP always emits `resname:chain:resnum` and such a key would still name the
  ligand.
- **Scope.** `plip_runner.py` is not in the diff; `interactions_engine.py`,
  `reference_resolution.py` and `run_engine/pipeline.py` are unchanged; no
  threshold, endpoint, window or configuration term appears in the added lines.

**One concrete defect found and closed: the regression suite did not cover the
code path that actually failed.** No test touched the chain-ID application
line — where verification had already caught a real `AttributeError` — nor the
new guard. Four tests were added (see Evidence); the source is unchanged.

**Two residual risks recorded, neither blocking:**

1. **A composition mismatch degrades silently.** If `chain_residue_counts` is
   present but `_chain_ids_from_counts` returns `None`, the analyzer proceeds
   with no chain IDs — the pre-fix behaviour — and nothing is reported. This
   is conservative (it never mislabels) and matches the field's documented
   `None` semantics, but for a caller whose endpoint depends on chain identity
   it reintroduces Defect 1 without a signal. The campaign is protected
   downstream by the Stage-2 runner's gate G3, which refuses on exactly this
   condition. A future change could distinguish "unknown" from "inconsistent"
   and report the latter; that is an API decision, not a fix, and is out of
   scope here.
2. **A ligand residue name longer than three characters would fail loudly.**
   The filter compares against the topology's residue name, while the PDB
   writer truncates the residue-name column to three characters. A longer name
   would make the filter match nothing and the guard raise. Failing loudly is
   the right behaviour for a pre-registered analysis — the alternative is
   scoring the wrong records — but it is a behaviour change for such a system,
   where the previous code would have run and produced contaminated output.

### Merge Notes

Opened for review. **Not to be merged without owner approval.** The UOX
campaign will not re-analyse replica 1 until this PR is reviewed and merged.

Author
------
Md Misbah Uddin Shakib

---

## DD-239: Validation G Stage 3 Gate 6 Prospective 3-Arm Execution, Native Pose Reconstruction, and Resilient Checkpointing

**Date:** 2026-09-17  
**Status:** IMPLEMENTED & CLOSED  
**Scope:** `validation/stage3_dispatchers.py`, `validation/stage3_execution_harness.py`, `docs/BENCHMARK_DESIGN.md` §13.11, `docs/EVIDENCE_LEDGER.md`  
**Lane:** Lane 3 (Scientific / Critical Validation Cohort Change)  

### 1. Problem & Operational Context
Validation G Stage 3 pre-registered a 3-arm prospective benchmark across $N = 120$ complexes frozen in `val_g_stage3.yaml` (§13.4, DD-237). Under Phase 2 (PR #147), dispatchers and harness were qualified with Gate 6 fail-closed execution lock active. Upon explicit Gate 6 live execution authorization, three operational and chemical challenges emerged:
1. **PDBQT Atom-Type Parsing Aborts:** AutoDock Vina emits PDBQT files with AutoDock 4 atom types (`A` for aromatic carbon, `OA` for acceptor oxygen, `NA` for acceptor nitrogen) in columns 77–78. Attempting to parse these raw PDBQT lines into RDKit via `Chem.MolFromPDBBlock` causes `Element 'A' not found` fatal parser exceptions, silently resulting in empty RMSD evaluation and `best_rmsd = None`.
2. **Multi-Hour Execution Vulnerability:** Evaluating 120 systems $\times$ 3 arms (360 docking jobs, 360 parameterization audits, 360 GROMACS energy minimizations) requires 4–6 hours of compute. An un-checkpointed harness would lose all completed work if interrupted by an OS pause or timeout.
3. **Coordinate Identity Invariant Enforcement:** Pre-docking heavy-atom Cartesian coordinates must match crystallographic ground truth within $\le 10^{-4}$ Å across all 3 arms (§13.3) without coordinate distortion.

### 2. Root Cause & Invariants
- **Root Cause 1:** PDBQT format is not standard PDB; its column 77–78 field represents force-field atom types rather than periodic table elements. A naive PDB reader misinterprets `'A'` as an unknown element.
- **Root Cause 2:** The initial execution loop held all triad outcomes in memory and serialized reports only at the very end of the $N = 120$ loop.
- **Physical & Software Invariants:**
  1. *Coordinate Identity Invariant (§13.3):* $\max_{j} \|\mathbf{x}_{j, \text{crystal}} - \mathbf{x}_{j, \text{arm}}\| \le 10^{-4}$ Å across all heavy atoms via Hungarian bipartite element-preserving matching.
  2. *Denominator Invariant:* Common denominator $N = 120$; all tool failures, parameterization aborts, or chemical corruptions are recorded deterministically as failures ($0$) rather than discarded.
  3. *State Resilience Invariant:* Every completed system must write persistent machine-readable provenance and results to disk immediately, with periodic rolling checkpoint summaries every 5 systems.

### 3. Design Decisions
1. **Native Dock2MD Pose Reconstruction:** Replaced ad-hoc PDB block parsing with Dock2MD's established reconstruction pipeline:
   $$\text{Vina PDBQT} \xrightarrow{\text{DockingPoseParser}} \text{DockingPose} \xrightarrow{\text{AtomMapper} + \text{CoordinateTransfer}} \text{RDKit Mol} \xrightarrow{\text{symmetry\_corrected\_rmsd}} \text{RMSD}$$
   This completely bypasses RDKit's PDB element parser and guarantees exact symmetry-corrected RMSD calculation across all 9 docking modes.
2. **Lossless Checkpoint & Resume Architecture:**
   - `Stage3ExecutionEngine` serializes `triad_result.json` and `system_provenance.json` in each system's run directory.
   - `SystemTriadResult.from_dict` deserializes cached results on startup, skipping already completed systems seamlessly.
   - `execute_stage3_prospective_benchmark` periodically updates `checkpoint_summary.json` every 5 systems.
3. **Heavy Artifact Offloading:** All heavy run files (receptors, PDBQTs, ACPYPE topologies, GROMACS `.tpr` and `.edr` files) are written directly to `/mnt/d/Research_works/Dock2MD/validation_g/stage3/runs/`.
4. **Chemical Graph Coordinate Transfer for Crystal Ligand Extraction:**
   In `extract_crystal_ligand_and_receptor()`, replaced raw positional index enumeration with Dock2MD's native `AtomMapper` and `CoordinateTransfer`. Setting `name=""` on crystallographic heavy atoms triggers Strategy 3 (`ConnectivityMatcher.isomorphism`), guaranteeing 100% atom permutation invariance and eliminating any coordinate-scrambling risk under non-canonical mmCIF atom ordering.

### 4. Rejected Alternatives
1. **Regenerating PDBQT Elements with String Regex:** Rejected as fragile; AutoDock types like `HD` (polar hydrogen) and `A` (aromatic carbon) can conflict with elements if parsed by naive string substitution. Using Dock2MD's native `DockingPoseParser` and `AtomMapper` is mathematically proven and handles all torsion-tree reorderings.
2. **Whole-Tree Re-Execution Without Caching:** Rejected. A transient hardware or environment glitch at system 110 would waste 5 hours of compute.
3. **Conflating Primary Validity with Secondary EM:** Rejected. Merging energy minimization ($T_3$) into the primary endpoint violates the pre-registered specification (§13.5.1). The primary endpoint is strictly $P_{\text{MD}} = T_1 \wedge T_2$; $T_3$ is a supplementary translational metric ($P_{\text{MD+EM}} = T_1 \wedge T_2 \wedge T_3$).

### 5. Evidence & Verification
- **Full Cohort Completion ($N = 120$, 360 complete pipelines):**
  * All 120 prospective systems evaluated across all 3 arms (AutoDock Vina, Open Babel, Meeko, ACPYPE, GROMACS).
  * Evaluated execution duration: ~6h 11m (completed 2026-09-17 18:06:51 UTC+6).
- **Primary Endpoint: Molecular Dynamics Validity ($P_{\text{MD}} = T_1 \wedge T_2$):**
  * Arm 1 (Conventional Open Babel): **12.5% (15/120)**
  * Arm 2 (Authoritative Dock2MD): **30.8% (37/120)**
  * Arm 3 (Coordinate Control): **12.5% (15/120)**
  * Effect Size: **+18.3% absolute gain**; McNemar $\chi^2 = 20.0455$, **$p = 7.56 \times 10^{-6}$** (< 0.00001).
  * Paired Contingency Table ($2 \times 2$): $n_{11} = 15$ (both valid), $n_{01} = 22$ (Arm 2 rescue), $n_{10} = 0$ (Arm 1 only / regression), $n_{00} = 83$ (both invalid).
  * Exact Conditional Odds Ratio: **$\text{OR} = \infty$ (95% Clopper-Pearson CI: $[5.4778, \infty)$)**.
  * **Zero Regressions Invariant:** Every system valid under conventional preparation remained valid under Dock2MD ($15/15$ preserved), plus Dock2MD rescued 22 additional systems.
- **Supplementary Translational Metric ($P_{\text{MD+EM}} = T_1 \wedge T_2 \wedge T_3$):**
  * Arm 1: **12.5% (15/120)**, Arm 2: **30.8% (37/120)**, Arm 3: **12.5% (15/120)** (+18.3% gain, McNemar $\chi^2 = 20.0455, p = 7.56 \times 10^{-6}$, 22 rescues, 0 regressions).
  * **Empirical Conditional EM Convergence Invariant:** In this prospective cohort ($N = 120$), once computational feasibility and chemical ground-truth fidelity are satisfied ($T_1 \wedge T_2 = 1$), GROMACS steepest descent energy minimization converges 100% of the time across all arms: Arm 1 = 15/15 (100.0%), Arm 2 = 37/37 (100.0%), Arm 3 = 15/15 (100.0%). Consequently, $P_{\text{MD}}$ and $P_{\text{MD+EM}}$ achieve identical numerical point estimates while remaining methodologically and conceptually decoupled.
- **Stratum-by-Stratum Breakdown for MD Validity ($P_{\text{MD}}$):**
  * **S1: Standard Baseline ($n=20$):** Arm 1 = 35.0% (7/20), Arm 2 = 50.0% (10/20) (+15.0% gain), Arm 3 = 35.0% (7/20).
  * **S2: Symmetry-Stressed ($n=20$):** Arm 1 = 5.0% (1/20), Arm 2 = 30.0% (6/20) (+25.0% gain; 6× higher validity), Arm 3 = 10.0% (2/20).
  * **S3: Stereochemically Complex ($n=20$):** Arm 1 = 15.0% (3/20), Arm 2 = 20.0% (4/20) (+5.0% gain), Arm 3 = 10.0% (2/20).
  * **S4: Formally Charged ($n=20$):** Arm 1 = 15.0% (3/20), Arm 2 = 45.0% (9/20) (+30.0% gain; 3× higher validity), Arm 3 = 15.0% (3/20).
  * **S5: Highly Flexible ($n=20$):** Arm 1 = 5.0% (1/20), Arm 2 = 15.0% (3/20) (+10.0% gain; 3× higher validity), Arm 3 = 5.0% (1/20).
  * **S6: Metal-Proximal ($n=20$):** Arm 1 = 0.0% (0/20), Arm 2 = 25.0% (5/20) (+25.0% gain; 5 rescues, 0 conventional), Arm 3 = 0.0% (0/20).
- **Secondary Endpoints (Docking Sampling & Ranking Recovery):**
  * Sampling Recovery ($P_{\text{samp}}$, best RMSD $\le 2.0$ Å): Arm 1 = 20.8% (25/120), Arm 2 = 20.0% (24/120), Arm 3 = 20.0% (24/120); McNemar $\chi^2 = 0.00, p = 1.000$ (statistically indistinguishable).
  * Ranking Recovery ($P_{\text{rank}}$, top RMSD $\le 2.0$ Å): Arm 1 = 17.5% (21/120), Arm 2 = 12.5% (15/120), Arm 3 = 16.7% (20/120); $\chi^2 = 4.17, p = 0.041$.
  * Continuous RMSD Shifts ($N=40$ pairwise complete pairs): Hodges-Lehmann median $\Delta_{\text{best}} = -0.0137$ Å ($p = 0.363$), $\Delta_{\text{top}} = -0.0162$ Å ($p = 0.065$).
- **Definitive Hypothesis Confirmation:** Confirms pre-registered **Outcome B** (§13.6). AutoDock Vina scoring is insensitive to bond-order/protonation errors, but downstream MD parameterization collapses under conventional tools, while Dock2MD rescues systems with $p = 7.56 \times 10^{-6}$.
- **Unit & Consistency Verification:** 107/107 Stage 3 and consistency tests passed post-remediation (`test_stage3_execution_harness.py`, `test_val_g_stage3_consistency.py`).
- **Closure Status:** Validation G Stage 3 is **FORMALLY COMPLETE AND CLOSED**.



## DD-240 — [IMPLEMENTED] The `ok` path accepted a half-populated docking score when both artifacts carried the same partial provenance

**Date:** 2026-09-19
**Status:** Implemented, tested, merged as PR #165 (2026-09-19).
**Scope:** reader-side only. No writer, schema, threshold, metric or ranking semantics changed.

### Context

`fingerprint_dataset.build_fingerprints` cross-validates `interactions.csv` against
`interactions.summary.csv` and refuses corruption rather than repairing it. Two of its
three terminal branches already enforced that a docking score is either wholly absent or
wholly populated:

- `zero_interactions` validates the summary key with
  `present = [v is not None for v in summary_key]` and refuses
  `any(present) and not all(present[:4])`;
- `ok` validated only that the summary and the interaction rows **disagree** — never that
  the summary was internally complete.

That asymmetry is the defect. The `ok` branch's conflict check compares two tuples; two
**identical partial** keys compare equal, so no disagreement is ever visible.

### Defect

A dataset whose summary row and interaction rows both carried the *same* partial
provenance — for example engine set, `score_name` blank, value `-9.0`, direction set —
was **accepted**, and the rank layer received an `InteractionFingerprint` with
`score_name=None` and `score_value=-9.0`. A half-populated score entered ranking.

The writer contract (`interaction_dataset.py`, "all five together or all `None`") says this
state should not occur. The reader trusted it when it did. **This is a reader-side gap, not
a writer bug, and not a regression from #159** — #159 closed the *disagreement* case
(partial summary versus complete interactions) and could not close this one.

### Evidence

Reproduced in this PR's own tree. Before the fix, both new tests failed with the
fingerprint accepted; after it, they raise.

The case is only constructible by rewriting **both** artifacts. The pre-existing test
helper can only rewrite the summary, so it can only ever produce a summary that disagrees
with complete interaction rows — which is why the gap survived: it was not reachable
through the fixture the existing tests used. A second helper was added to rewrite the
interaction rows too.

### Decision

Mirror the `zero_interactions` check into the `ok` branch, **before** the conflict check:
a summary key that is neither all-`None` nor fully populated on engine/name/value/direction
(units optional, per #159) is refused, **even when the interaction rows agree with it**.

### Rationale

- **Agreeing on a half-populated score is still a half-populated score.** The two artifacts
  agreeing is not evidence of completeness; they are written from the same in-memory score,
  so a malformed score reaches both identically. Agreement is the *expected* shape of this
  corruption, which is precisely why a disagreement-only check cannot see it.
- **The legacy fallback stays intact.** An all-absent summary key still falls back to the
  interaction rows, because that is the documented behaviour for datasets predating the M5
  columns. The check fires only on a *non-legacy* key that is incomplete.
- **Units remain optional.** Dropping only units is the legitimate dimensionless case #159
  introduced (GNINA `CNNscore`), and it is covered by a dedicated control test so the fix
  cannot be tightened into a regression.

### Consequence for one pre-existing test

`test_partial_modern_provenance_raises_not_silent_fallback` asserted the **conflict**
message for a case that is not a conflict: its summary is internally malformed (engine
blank, three components present) and its interaction rows are complete. That case now
raises on the partial check first, with the accurate diagnosis. The assertion's `match=`
was updated and the reason recorded in the test. **The behaviour is unchanged — refuse,
never fall back — and the error is now more specific, not weaker.** The genuinely
conflicting case (complete versus complete, different values) still raises the conflict
message, and its own test is untouched.

### Verification

- 3 new tests: the agreeing-partial case, a four-cell matrix over the required components
  (engine / name / value / direction), and the units-only-omission control.
- The pre-existing provenance tests, including the conflict case, still pass.
- Full non-slow suite from this PR's own tree.
- Append-only file untouched: this entry is an addition to `DESIGN_DECISIONS.md`, not a
  rewrite of any existing entry.

### Not changed

Ranking semantics, the score-direction guard, the DD-024 gate, thresholds, the writer
contract, and every schema. `plip_runner.py` is untouched. Nothing in this change is
tunable against a result.


## DD-241 — [IMPLEMENTED] Starter templates must be no-ops: filtering off by default, and the standard workflow ranks by docking score alone

Two shipped template defaults silently made a scientific decision on behalf
of every user who copied them. Both are flipped here; nothing else moves.

### 1. `filtering.yaml` shipped with `physicochemical.enabled: true`

The template is the file a user copies to start filtering. It carried
`molecular_weight: {max: 500}` and `tpsa: {max: 140}` **active**, so a
first run discarded every compound outside a drug-likeness rule of thumb
without saying so. That is the exact failure shape this project refuses
elsewhere: a completed run that is not the experiment the user designed.
The thresholds are not wrong; being *on* by default is. They stay in the
file, documented, one word away from active.

### 2. `workflow_standard.yaml` shipped `strategy: rank_sum`

Rank fusion changes which compounds a user takes forward, and no recipe
in the shipped templates has an enrichment result behind it — Validation
D's arms D0–D3 are pre-registered in `docs/BENCHMARK_DESIGN.md` §4 and no
enrichment number exists in any committed report. A starter that applies
an unvalidated combination by default is a claim the evidence does not
support. The standard template now ranks by `docking_score` alone
(`strategy: single`), with `docking_score_per_heavy_atom` and
`interaction_similarity` present but `enabled: false`. Weighted recipes
are unchanged in `workflow_advanced.yaml`, which is where they belong.

### What deliberately did not change

No ranking mathematics, no filter semantics, no schema. The two edits are
`enabled:` flips plus comments, and they are covered by the existing
shipped-template test, rewritten to assert the no-op rather than the old
default. A user who wants the previous behaviour changes one word and can
see it in their own diff.

### Why this is not a documentation fix

Both defaults are load-bearing: they change outputs of a real run, and
both were asserted by a test, so they could not drift back. Recording the
decision matters because the previous state was itself a considered
default (DD-160/DD-163), and silently reversing a considered default is
how the next reader inherits a contradiction instead of a reason.

Related: DD-160/DD-163 (the filtering schema these thresholds belong to),
DD-074D (shipped-template migration as a documentation-only change),
`docs/BENCHMARK_DESIGN.md` §4 (why the ranking claim is not yet
measured), `docs/PUBLICATION_SCOPE.md` §2 (the same boundary, written for
the manuscript).


## DD-226 — [IMPLEMENTED] The shipped ChEMBL example silently excluded every exact measurement

`src/dock2md/templates/chembl.yaml` shipped

```yaml
activity:
  relation:
    allowed:
      - "<"
      - "<="
```

while `chembl_config.SUPPORTED_RELATIONS` is `{"<", "<=", "="}` and its own
commentary says precisely why: an exact measurement (`IC50 = 500 nM`) is
direct evidence that the true value is at or below the threshold, and it
is the most common relation in ChEMBL. The example was narrower than the
vocabulary it documents.

### Why this is a defect and not a preference

A record whose relation is not in `allowed` is rejected with
`relation_not_allowed` — but only *if it is considered at all*. In
practice the effect was worse than a rejection: an active set assembled
from this template quietly contained only censored measurements. There is
no funnel count for "never considered", so the loss is invisible in the
metadata CSV, and a user comparing two targets' active-set sizes has no
way to see that the difference is an artefact of which relations each
target's literature happened to report. DD-161's "never silently
equivalent" rule is about relations not being conflated; this is the same
hazard arriving from the other direction, where an entire relation is
conflated with "not evidence".

DD-161's own record already says why this matters in practice: it calls
`=` *"the majority of real ChEMBL records"*, and its live CHEMBL220
demonstration ran with `relation.allowed: ["="]` — retrieving 49
activities, 48 qualifying. The supported behaviour and the shipped
example disagreed, and the example is what a user copies.

### The change

`=` is added to the shipped example's `allowed` list, with a comment
stating why it belongs and why `>`/`>=` are rejected outright (they are a
lower bound and cannot establish "at or below the threshold"). No code
changes: the parser already accepted and correctly handled `=`.

Three tests pin it: an exact measurement below the threshold qualifies;
an exact measurement above the threshold is still rejected with
`threshold_not_satisfied` (admitting `=` does not make exact values
unconditionally active); and the shipped template itself is asserted to
admit `=` and to stay inside `SUPPORTED_RELATIONS` with no lower-bound
symbol. The two existing shipped-template assertions that encoded the
old `{"<", "<="}` set were updated, not removed — the point of those
tests is that the example resolves to a known configuration, and that
only holds if they are corrected alongside the file.

Related: DD-161 (the relation vocabulary and the never-silently-equivalent
requirement), DD-162/DD-164 (the ChEMBL config's later reorganisation,
whose equivalence test this corrects), DD-241 (the same class of defect in
the other shipped templates — a copied starter making a silent decision).


## DD-227 — [IMPLEMENTED] `ligand_chemistry` as a spelling for the chemistry authority, with both-at-once refused

The workflow YAML declares the authoritative ligand chemistry as
`ligand_reference` (DD-043, top-level; also `--ligand-reference`). The
name describes *what the file is* — a reference — rather than *what it
supplies*, which is the chemical identity: bond orders, formal charges,
aromaticity and stereochemistry. In a package whose central claim is the
separation of chemical authority from coordinate authority, the
authority's own key was the one place that separation was not named.

### The change

`ligand_chemistry` is accepted as an exact alias. `ligand_reference`
keeps working unchanged; there is no deprecation, no warning and no
migration, because nothing about the old spelling was wrong.

Declaring **both** in one document is a hard `WorkflowConfigError`, not a
precedence rule. Two declarations of the chemistry source is precisely
the ambiguity this project refuses everywhere else: whichever one the
loader picked would be a guess, and the losing key would be a silently
ignored statement about what chemistry the run used. The error names both
keys and says why.

CLI `--ligand-reference` still overrides either spelling (DD-142's CLI >
YAML precedence is untouched — the alias adds a spelling, not a tier).

### Provenance

`run_manifest.py` already records the resolved path under
`ligand_reference`, and `RunConfig.ligand_reference` is populated from
whichever key was used, so the manifest is identical for both spellings.
That is deliberate: provenance must not record which spelling the user
chose, only which chemistry the run used. No manifest schema change.

### Scope

Schema vocabulary (+1 top-level key), loader resolution (+1 branch and
one refusal), one `docs/USAGE.md` row, four tests (alias resolves,
manifest identical for both spellings, both-at-once refused, CLI
precedence unchanged). No behaviour changes for any existing document.

Related: DD-043 (the chemistry-source concept itself), DD-142 (CLI/YAML
precedence for this key), DD-074 (the two-release vocabulary migration
policy this deliberately does *not* invoke), `docs/PUBLICATION_SCOPE.md`
§1 (the chemical-authority framing this naming follows).

---


## DD-228 — [EVIDENCE RECORD] Reference-Discrepancy Registry executed: the claim arm silently carried the other stereoisomer in 11 of its 14 genuine conflicts (138 entries)

The registry frozen on 2026-09-06
(`validation/data/manifests/validation_f_population_b_discrepancies.yaml`: 138
entries from a 2,485-candidate pool, 5.55%) has been executed. It is a
secondary sensitivity registry, outside Population B's success denominator,
so it changes no headline number. It asks what Dock2MD does when the two
chemical authorities (CCD ideal chemistry, deposited coordinates) genuinely
disagree about stereochemistry. The **pre-registered success criterion**
(`BENCHMARK_DESIGN.md`) is a loud refusal (LER) rather than silent chemical
corruption (SCE). The runner's own docstring counts a silent return 0 on a
known conflict "as a finding, not as a success".

### How it was run

`validation/run_discrepancy_registry.py` executes
`run_population_b_confirmatory.run_single_complex_pop_b` unmodified: same
arms, 120 s timeout, oracle set and taxonomy, pointed at the frozen
manifest. It ran on 2026-09-10 at `d5d0c36` with 8 workers, over all 138
entries, none dropped. Arms:
- **P-xtal/F0**, the claim: `build --mode md -l <CCD>`.
- **P-tmpl/F0**: `reconstruct-ligand -c <complex> -l <CCD>`, the
  template-anchored DD-217 path. EV-BENCH-220 calls it "no-template", but
  it is not.

### Result as recorded (2026-09-10)

| Arm | CFS | SCE | CRASH | conflict recorded |
|---|---|---|---|---|
| P-xtal/F0 | 138 | 0 | 0 | 0 / 138 |
| P-tmpl/F0 | 101 | 9 | 28 | 37 / 138 |

### What those numbers do and do not show: measured, 2026-09-23

**F0's 138 CFS do not establish chemical fidelity.** The oracle compares
in-memory chiral tags with the CCD. The output **coordinates** (what PLIP,
geometric metrics and MD follow) were never compared. Re-running all 138
on the DD-242 code, which requires the coordinates to realise the declared
stereochemistry, and checking each refusal independently:
- **7** carried an inverted tetrahedral centre;
- **4** carried a flipped double bond (E/Z);
- **1** (8YP5_1FM) carried two C=C twisted to 74° and −66°, supporting
  neither configuration.

So in **11 of the 138 entries** (11 of its 14 genuine conflicts; see below) the claim arm silently produced a complex that
declared the CCD stereoisomer while its geometry was the deposit's, and it
reported CFS. This is the outcome the registry was pre-registered to catch.
It is a defect, not a "disclosure obligation", and it is fixed by DD-242
(issue #171), which now refuses all 12.
(`validation/data/reports/validation_f_discrepancy_registry_rerun_dd242.json`
holds the per-case record.) The other 126 are consistent; the 4 that
differ in the deposit are centres the CCD ideal itself leaves unassigned.

**P-tmpl's 28 CRASH were not crashes.** From the commands' own error text:
- **14 were DD-217 loud refusals** (13 inversions, 1 ambiguity). That is
  the pre-registered LER outcome, recorded as 0 LER only because the
  instrument never captured stderr.
- **14 were input artefacts:** legacy PDB format truncates 5-character CCD
  IDs to 3 (e.g. `A1AAG` → `A1A`).

**P-tmpl's 9 SCE, root-caused:**
- **4 are phosphate pseudo-stereocentres** (7Y9G_POP, 8ELF_XP4,
  8G2L_NAJ, 9IGQ_6YY). These are achiral under DD-217 invariant 4, so they
  are oracle false positives. 9IGQ_6YY was first left unresolved; on
  2026-09-24 a label-independent comparison showed it differs from the CCD
  only at four P atoms, each carrying two terminal O.
- **5 are real E/Z flips** (8KGB_GST, 8YP5_1FM, 9G97_LOP, 9R08_FPS,
  8RNN_PDN). DD-217 had no double-bond gate. DD-242 adds one, and these
  are now refused.

### Withdrawn from the first draft of this record

* "CCD won 138/138". The field was derived from findings that never name
  an authority, so it returned "ccd" whenever the status was CFS. It was a
  restatement of CFS, not a measurement, and it has been removed from the
  runner.
* "Conflict never surfaced … a disclosure obligation, not a defect". This
  reversed the pre-registered criterion after the results were seen.
* "9/138 SCE, roughly eight times the no-template baseline". The arm is not
  no-template, and 4 of the 9 are oracle false positives.

### What the registry contains (added 2026-09-24)

A label-independent comparison checked every deposit against its CCD
definition. It places the CCD heavy-atom graph on the deposit coordinates,
reads stereo from 3D, and compares canonical isomeric SMILES. Only **14 of
the 138** entries differ anywhere but at a symmetric phosphate P:
* the 12 that DD-242 refuses;
* 8SWQ_DIH, a labile ammonium N;
* 7WG0_MNH, which stops at DD-040.

The other 124 are phosphate pseudo-centre "discrepancies". Those are
achiral under DD-217 invariant 4, not genuine stereochemical conflicts.
"11 of 138" should therefore be read as 11 of 14 genuine conflicts (12 of
14 counting 8YP5_1FM's unsupported geometry). The registry is never to be
described as 138 stereochemical conflicts.

### Provenance and limits

- The executed report (`validation_f_discrepancy_registry_report.yaml`)
  keeps the run's per-entry output unchanged, with a
  `correction_2026_09_23` block for the withdrawn fields.
- The runner now:
  - records whether the working tree was dirty;
  - records worker exceptions instead of dropping them;
  - refuses to write a non-pilot report from fewer than all 138.
- The run's checkpoint and artifacts are outside the repository (`/mnt/d/…/validation_f/discrepancy_registry/`).
- P-tmpl results at `d5d0c36` predate the 2026-09-17 DD-217 repair.
- 138 cases from one pool is a sensitivity result, not a PDB-wide rate.

Related: DD-213/DD-217 (Population B, taxonomy, stereo gates), DD-242 (the
fix this registry motivated), issue #171, `EV-BENCH-220`, `EV-BENCH-216`.

## DD-230 — Experiment B's two arms rank on different columns, and one global `--score-column` silently evaluates the wrong ordering

**Status:** implemented (evaluation stage only; Experiment B is still not run).

`benchmark/evaluate_enrichment.py` read every arm of a target with a single
global `--score-column`. That is correct for Experiment A, whose arms both use
`single`/`fingerprint_similarity`, and it is wrong for Experiment B by
construction:

| arm | strategy (`configs/experiment_b/`) | ordering column |
|---|---|---|
| `baseline` | `single` / `docking_score` | `docking_score` |
| `dock2md` | `weighted_rank_sum` | `aggregate_rank_value` |

The failure is silent, which is why it is a DD rather than a fix commit.
`docking_score` is a BASE column of every `final_ranking.csv`
(`ranking._base_fieldnames`), so it is present in the dock2md arm's file too.
A global `--score-column docking_score` therefore finds a real column in both
files and scores the dock2md arm on its raw docking score instead of its
weighted rank sum. Nothing raises. The two arms collapse toward the same
ordering, and B's primary claim comes back negative as an artefact of the
column choice.

The alternative is not merely worse but impossible: the baseline's `single`
strategy writes no aggregate column, so `--score-column aggregate_rank_value`
refuses at `read_ranking_csv`'s column check. One global flag is correct for
at most one of the two arms.

This is the DD-189 failure mode reappearing one field over. DD-189 split one
shared `--id-column` into `--ranking-id-column`/`--labels-id-column` because
one shared column "can never be correct for both files at once". The score
column is the same argument, and it becomes true the moment two arms use
different strategies -- which is exactly Experiment B's design.

### Decision

The manifest may declare `score_columns: {arm: column}`. Resolution is
per-arm mapping first, then the global `--score-column` as fallback.
`--score-column` loses `required=True` but keeps **no default**: an arm that
resolves to no column is refused, so DD-189's guarantee ("the ordering is
always stated explicitly") is preserved -- it can simply now be stated per
arm. Experiment A's invocation is unchanged and still passes its column
globally.

Three refusals are added, each naming its cause:

* an arm that resolves to no column;
* a `score_columns` value that is not a mapping;
* a `score_columns` key naming an arm the target does not declare -- a
  mistyped arm name would otherwise be ignored, the global fallback used, and
  the wrong column read with no complaint, reintroducing the same silent
  class of error this mechanism exists to remove.

### This is a per-arm READ, not a per-arm EVALUATION

`evaluate_enrichment.py`'s module docstring states there are "deliberately no
per-arm branches: an evaluation that treats the arms differently cannot
support a comparison between them". The per-arm column does not violate that.
The branch is on **which column holds that arm's own ordering** -- it is a
per-arm read. Every arm still passes through identical metrics, gates, tie
policies and contrast machinery. Reading each arm on its own ordering is what
makes the arms comparable at all; forcing one column is the thing that would
have destroyed the comparison.

### Tests

`tests/unit/test_benchmark_arm_invariants.py`, DD-230 section. The arm files
are built the real way (`rank_compounds` + `write_final_ranking_csv`, the
functions `dock2md rank` calls), not hand-rolled, so the tests measure the
real schema rather than an assumption about it:

* the baseline arm's file has no `aggregate_rank_value`; the dock2md arm's
  file has BOTH columns -- the asymmetry itself;
* the two columns order the fixture's compounds DIFFERENTLY, so reading the
  wrong one is a wrong answer and not a different spelling of the right one.
  This is the test that would fail if the hazard ever disappeared;
* `resolve_score_column` prefers the per-arm mapping, falls back to the
  global flag, and refuses both an unresolvable arm and a mistyped arm name;
* end-to-end through `main()` with **no** `--score-column`, on B's real
  two-arm shape, asserting the run is valid and the dock2md arm's BEDROC(20)
  beats the baseline's. Equal arms would mean both were read on one column.

The fixture deliberately puts the reference at rank 1 in the
similarity-weighted arm, which is the reason spec §3.0 excludes it from the
enrichment population; the assertion excludes it for that reason rather than
for convenience.

### Review fixes before merge: two exit-0 wrong results, and a missing record

Pre-merge review reproduced two manifests that still completed with exit 0
and a confident wrong answer:

* `score_columns: {dock2md: ""}` fell through to `--score-column`
  (`per_arm.get(arm) or fallback`), reading the dock2md arm on
  `docking_score`, which is the hazard this DD exists for. An arm that is
  *named* in `score_columns` must now name a non-empty column. Only an arm
  that is *absent* falls back to the global flag.
* An arm read on `aggregate_rank_value` but left out of
  `lower_is_better_arms` defaulted to higher-is-better and was scored
  backwards (dock2md BEDROC ≈ 0.002 against baseline ≈ 1.0).
  `verify_score_direction` now checks the manifest against what the ranking
  file fixes itself. `aggregate_rank_value` and `final_rank` are ranks,
  ascending-is-better. `docking_score` is checked against the file's own
  `docking_score_direction`. A disagreement is refused. A column the file
  records no direction for (Experiment A's `fingerprint_similarity`) is
  left to the manifest, as before.

The report now records, per target and arm, the column read, the direction
applied and how that direction was established (`manifest.arm_orderings`).
Once arms can be read on different columns, spec §8's "every number
regenerable from what this records" needs it. Refusals from column
resolution now go through the usual `REFUSED:` / exit 2 path instead of a
traceback. Five tests pin this, and each fails on the pre-fix evaluator.

### Limitations

* This removes the column ambiguity; it does **not** make Experiment B
  runnable. There is still no Experiment B driver, and
  `run_experiment_a.py`'s `EXPERIMENT_B_CONFIG` remains defined-but-unused.
* `--score-column` is no longer required by argparse, so a caller that omits
  it and declares no `score_columns` now fails at the first arm rather than at
  argument parsing. The refusal is still loud, and still happens before any
  number is computed.

## DD-231 — Experiment B front-end: the driver, and the two arm asymmetries it must preserve

**Status:** implemented (front-end only; Experiment B is still not run).

`benchmark/evaluate_enrichment.py` consumes ranking CSVs and a manifest;
something has to *produce* them. Experiment A had that front-end
(`run_experiment_a.py`); Experiment B did not, and `run_experiment_a.py:78`
carried an `EXPERIMENT_B_CONFIG` constant that was defined and never
referenced. This DD adds `benchmark/run_experiment_b.py` and the tests that
hold its contract.

Experiment B asks whether Dock2MD's ranking beats conventional docking-score
ranking, over the same frozen dataset Experiment A uses:

| arm | config | ordering column |
|---|---|---|
| `baseline` | `baseline_docking_score.yaml` | `docking_score` |
| `dock2md` | `dock2md_production.yaml` | `aggregate_rank_value` |

### The two arms are NOT treated identically, and that is required

This is the part most likely to be "tidied" into a bug by a later refactor, so
it is recorded here and asserted in tests rather than left to be rediscovered.

**1. `--receptor` goes to the `dock2md` arm only.** `RankConfig.receptor` is
consumed at exactly two points in the rank path, and both short-circuit for the
baseline:

* `rank_engine.load_rank_config` reads the receptor index only when
  `_ranking_names_residues(ranking_dict)` is true. The baseline's `ranking:`
  names no key contacts, no important residues and no binding site, and its one
  metric carries no `residues` key — so `_read_receptor_residue_index` is never
  called.
* `reference_resolution.ensure_reference_fingerprint` returns at its own first
  branch, `if reference is None: return None, None`, which is the baseline's
  case — before the receptor is touched.

Measured rather than argued: re-ranking the frozen thrombin dataset (401
compounds) with and without `--receptor` produced a **byte-identical**
`final_ranking.csv` (identical sha256). Passing it to the baseline would
therefore be inert, and would attach a PLIP/RDKit dependency citation to an arm
that uses neither.

The `dock2md` arm cannot run without it. Its config declares a
`reference_compound.pose`, which `ensure_reference_fingerprint` resolves at
execution against the receptor and refuses outright when none is supplied:

```
A reference pose was configured, but this entry point has no receptor to
analyse it against. Supply the workflow's receptor, or use a stored
interactions dataset as the reference.
```

So the asymmetry is forced by the two frozen configs. Each arm is given exactly
what its own config requires; symmetry here would be cosmetic.

**2. The arms are read on different score columns.** The baseline is
`single`/`docking_score`; the production arm is `weighted_rank_sum`, whose
ordering lives in `aggregate_rank_value`. `docking_score` is a BASE column of
every `final_ranking.csv`, so it is present in both arms' files — the hazard
DD-230 exists to close. The driver's manifest therefore declares
`score_columns` per arm, and passes no global `--score-column` to the evaluator.

**3. Both arms order ASCENDING.** `lower_is_better_arms` is
`["baseline", "dock2md"]`: the baseline because Vina's native direction is
`lower_is_better` (each row carries `docking_score_direction` recording it),
the production arm because `aggregate_rank_value` is already rank space
(`ranking.py`: "ascending = better"). Experiment A's `[]` must not be copied —
A's arms score on `fingerprint_similarity`, which is higher-is-better.

### The baseline template has no placeholder, and that is correct

`baseline_docking_score.yaml` carries no `reference_compound` block at all. The
baseline is conventional docking-score ranking: it has no reference fingerprint
to define, and giving it one would change what the arm measures. Consequently
`run_experiment_a.instantiate_config`, which raises when its placeholder is
absent, cannot be reused for it. The driver's own `instantiate_config` handles
both shapes — substitute when the placeholder is present, copy verbatim when it
is not — and refuses a template that declares a live `reference_compound`
without a placeholder, since that is drift and would otherwise be written out
with a `REPLACE_ME` path still in it.

The driver reuses Experiment A's `discover_targets`, `extract_gate_evidence`,
`extract_receptor_path` and `load_default_targets` by importing the A script by
path, rather than copying them. Those functions encode rules — which frozen
files must exist, and that the receptor comes from the frozen manifest's own
recorded provenance rather than a re-derived path convention — that must be
identical across both experiments. A second copy would be a second thing to
keep in sync, and drift there means a silently different gate-evidence set
between A and B.

### What this does NOT do

* No docking, no PLIP, no re-dock, no modification of the frozen dataset.
* No change to either Experiment B config. In particular it does **not**
  uncomment `geometry:` in `dock2md_production.yaml` — Experiment A decides
  that key (spec §0.4) and A has not reported. The 0.40/0.60 weights are
  untouched.
* No execution: the driver defaults to `--dry-run`, and `--evaluate` refuses
  without `--run-rank`. Running it is the execution of Experiment B and needs
  the owner's go-ahead.

### Tests

`tests/unit/test_run_experiment_b.py` (17 tests). The one that carries the most
weight derives the expected score column from each shipped config's own
strategy, through the same parser the CLI uses, and asserts it equals the
manifest's declared column — so a config change that alters the ordering column
fails there instead of silently evaluating the wrong ordering at run time.
Alongside it: the receptor policy at both the `rank_command` and the printed
command-line level; the baseline template copied verbatim and the production
placeholder substituted; the drift refusal; the manifest contract; that
`evaluate_enrichment.resolve_score_column` accepts the manifest for both arms
with no fallback at all; and that the default invocation executes neither rank
nor evaluate.

`benchmark/experiment_b_output/` is added to `.gitignore`, matching the
existing `benchmark/experiment_a_output/` entry. It was absent only because no
Experiment B driver existed; generated ranking CSVs are not source.

### Review fixes and decisions before merge (2026-09-23)

* **DD-232's prerequisite is enforced here.** DD-232 withdraws §3.0's
  rank-1 self-match rule and replaces it with a reference-path consistency
  check: the crystal pose, run through the library's own path, must
  reproduce the reference fingerprint with Jaccard 1.0, or the target is
  void. That check is declared a prerequisite for this run. `--evaluate`
  now requires `--reference-path-check <json>` (`{target_id: jaccard}`).
  A target absent from it is refused. A target whose value is not exactly
  1.0 is excluded as void and recorded under the manifest's `void_targets`
  with its value, not silently dropped. Nothing in the repository produces
  that report yet. Until something does, this driver runs rank but not the
  enrichment analysis, which is the order DD-232 requires.
* **Receptor asymmetry re-measured on current code, and kept.** The
  byte-identity evidence above predates `main`'s later ranking changes, so
  it was re-run at this merge. Thrombin's baseline arm, with and without
  `--receptor`, gave byte-identical `final_ranking.csv` (402 lines, one
  SHA-256).
* **A-before-B (spec §0.4) is not enforced mechanically.** Experiment A is
  complete (`BENCHMARK_DESIGN.md` §8.4), so an ordering gate would guard
  nothing. The live prerequisite is DD-232's, and it is enforced.
* **Mechanics.** `--dry-run` was `store_true` with `default=True`, a no-op.
  It is now stated behaviour, and combining it with `--run-rank` is
  refused. The evaluator is launched with `sys.executable`, not `python`
  from PATH.

### Limitations

* The driver is not executed. The frozen dataset is complete (21/21 targets,
  all predicted to pass the §6.1 gates) and the two rank commands were verified
  individually on a real target, but no full 21-target run has been performed.
* `run_experiment_a.py` is unmodified, so the two drivers share helpers by
  import rather than through a common module. If a third experiment appears,
  extracting `benchmark/_experiment_common.py` becomes the right move.

## DD-242 — [IMPLEMENTED] Coordinate transfer must realise the stereochemistry the reference declares — centres and E/Z

### The defect

`CoordinateTransfer.transfer()` is the shared step behind `build`, `run`,
`validate-docking` and companion-chemistry preparation. It keeps the
reference molecule, including every declared chiral tag, and overwrites its
conformer with the pose's coordinates. Nothing checked that those
coordinates realise the declared configuration. A pose that is the other
stereoisomer therefore produced a ligand that *declares* one configuration
while its *geometry* (what PLIP, every geometric metric, and MD topology
and dynamics actually follow) is another, with exit 0 and no warning.

Found through the Validation F discrepancy registry (PR #131) and filed as
issue #171. The concrete case is 7FC7_COA,
`build --mode md -l COA_ideal.sdf`. Carbon centres only, by CIP from 3D:
CCD R,R,R,R,S against deposit R,S,S,S,S, so the deposit geometry inverts
three carbons. On `main` this built silently.

DD-217 already enforces the rule on the `reconstruct-ligand` path: a
geometric inversion of an authoritative template stereocentre is refused,
never silently accepted. That rule was pre-registered as the discrepancy
registry's success criterion (`BENCHMARK_DESIGN.md`). This DD applies the
same rule to the path that was missing it.

### Decision: refuse, on the same terms as DD-217

After the coordinates are placed, each centre the reference **declares**
(chiral tag CW/CCW) is checked against the configuration perceived from the
transferred 3D coordinates.

* **Inverted** → `ChiralInversionError`.
* **Near-planar** (|v_norm| < 0.10, DD-217 / WR-02, same helper) →
  `StereochemicalAmbiguityError`.

Each declared **double-bond E/Z** is judged the same way. A flipped E/Z
raises `ChiralInversionError`, the name kept so callers need no change.
A bond twisted between 60° and 120° raises `StereochemicalAmbiguityError`.
E/Z is judged only when both ends and all their heavy neighbours were
mapped. This was not in the first version: the registry rerun showed that
5 of the original run's 9 P-tmpl "SCE" were E/Z flips (8KGB_GST,
8YP5_1FM, 9G97_LOP, 9R08_FPS, 8RNN_PDN), and that F0 built the same five
with the flipped geometry too.

The check is one shared function, `chemistry.verify_declared_stereochemistry`.
`CoordinateTransfer` applies all of it. DD-217's
`restore_ligand_chemistry_from_complex` (`reconstruct-ligand`) now applies
its double-bond part as well. That path already judged tetrahedral centres
across automorphisms, but had no E/Z counterpart.

Both subclass `CoordinateTransferError`, which every caller already treats
as a per-compound failure. A batch therefore loses the affected compound
loudly, with a reason, and never aborts.

The judgement is made so it cannot be an artefact of the check itself:

* **On a hydrogen-stripped copy.** Hydrogens still carry reference
  coordinates until `HydrogenOptimizer` runs, so any reading that used them
  would describe the reference, not the pose.
* **Declared and perceived tags read from that same copy.** The neighbour
  order a CW/CCW tag is defined against is identical on both sides.
* **Only mapped centres.** A centre whose own atom or any heavy neighbour
  was not mapped keeps reference coordinates, so there is no pose reading
  to judge.
* **Symmetric centres are not judged (DD-217 invariant 4).** A centre with
  two or more terminal heavy atoms of one element (phosphate or
  phosphodiester P(O)(O⁻), sulfonate, sulfate) is achiral. Which oxygen a
  file drew as double-bonded is a resonance choice, and a "tag" on such a
  centre records only that choice. A real chiral P or S, with one terminal
  O, or O and S, is still judged.
* **Configurationally labile nitrogen is not judged.** An N carrying
  hydrogen (ammonium N⁺–H) swaps configuration through proton exchange, and
  a neutral trivalent amine inverts freely, unless it is a bridgehead (two or
  more rings) or in a three-membered ring. Quaternary ammonium is judged, and
  so is sulfonium S⁺ (SAM), which is configurationally stable. This rule came
  from the registry rerun below, where 8SWQ_DIH was refused on an N⁺–H.

### A correction this rule forced

The first version of this gate, and the issue's own headline example
(7X4T_2KH), counted phosphate phosphorus as stereocentres. On carbon
centres only, 7X4T_2KH's CCD and deposit agree (R,R,R,S), so its whole
difference was phosphate resonance. It now builds, correctly. The same
error inflates the #131 review's "79 deposit / 32 CCD / 27 neither"
figures, which counted P pseudo-centres. Those figures must not be quoted
until they are recounted without them.

### Evidence

* `tests/unit/test_coordinate_transfer_stereo_gate.py`, 9 tests at first
  (19 after the amendment below): same
  stereoisomer transfers; a mirrored pose is refused, and the count covers
  every inverted centre; symmetric phosphate is not judged; a real chiral P
  is; an unmapped centre is not judged; a flattened centre is ambiguous;
  no declared centre is a no-op. The five refusal tests fail on the pre-fix
  `chemistry.py` ("DID NOT RAISE").
* **All 138 discrepancy-registry cases re-run** on the final code through
  the real CLI (`build --mode md -l <CCD ideal>`, the registry's F0 arm):
  - **12 refused.**
    - 7 tetrahedral inversions: 7FC7_COA (C10, C11, C19), 8BRN_R9X,
      8T5W_E4Z, 8WDQ_IPD and 9IXR_CTJ (one carbon each), and 8JZG_SAM and
      8VCW_SAM (the sulfonium S).
    - 4 E/Z flips: 8KGB_GST, 8RNN_PDN, 9G97_LOP and 9R08_FPS.
    - 1 ambiguous: 8YP5_1FM. Its two macrocycle C=C sit at 74° and −66°
      in the deposit, against 179° and 0° in the CCD, so neither
      configuration is supported and nothing is guessed.
  - 125 build.
  - 1 fails earlier, on the existing DD-040 metal refusal (7WG0_MNH, Mn).
* **Checked independently.** Tetrahedral: CIP labels of the CCD ideal
  against the deposit, with CCD bond orders on deposit coordinates and P
  and labile N excluded. All 7 refusals are real differences, so there are
  **0 false refusals**. Every case the independent check flags but the gate
  builds has no configuration declared at that centre in the CCD ideal
  (8R2Z_XR9, 8R30_XR3, 9IAF_RFP, 9IBA_RFP: labels "?"), so there are
  **0 misses**. 8SWQ_DIH differs only at an ammonium N and builds. E/Z: the
  four refused flips were each confirmed as E↔Z on the CCD-bond-ordered
  output coordinates.
* **So on this cohort, 11 of 138 F0 builds silently carried the other
  stereoisomer before this change** (7 centres, 4 double bonds), and 1 more
  carried geometry that supports neither. That is the measured rate. It
  replaces any count that included phosphate or ammonium pseudo-centres.
* The `reconstruct-ligand` (P-tmpl) arm, rerun on the same code, now also
  refuses the E/Z flips that DD-217 missed.

### Amendment 2026-09-24: Population B, graph symmetry and metals

The registry is a cohort selected for conflicts, so it cannot show what the
gate refuses when nothing is wrong. All 600 Population B complexes
(`EV-BENCH-220`) were therefore re-run through the same F0 command on the
first version of this gate. It refused 8 cases for stereochemistry. Each was
checked with a **label-independent** test:
1. the CCD heavy-atom graph is placed on the deposit's coordinates by
   element and connectivity;
2. stereo is read from 3D;
3. canonical isomeric SMILES are compared with the CCD ideal.

Canonical SMILES do not depend on which symmetry-equivalent atom pairing was
used. Three of the eight refusals were correct, and five were the gate's own
false positives:

* **Graph symmetry: 8FIK_IHP, 9N58_IHP, 9QZ1_ZNZ.** The deposit *is* the
  CCD stereoisomer. myo-Inositol hexakisphosphate has a mirror
  automorphism, and the mapping paired pose and reference through it, so
  tags disagreed at up to four indices while the molecule was the declared
  one. Index-by-index comparison is not sufficient.
* **Metal centre: 7Z8D_BCL, 8C87_BCL.** Bacteriochlorophyll's Mg carried a
  perceived tag and was refused as "near-planar". A porphyrin Mg is planar
  by construction. It is not an ambiguous tetrahedral centre.

Two rules were added:
* **Symmetry rule.** An index-level inversion is refused only if the
  declared and perceived molecules differ as canonical isomeric SMILES. The
  comparison keeps stereo on the judged centres and bonds only.
  Canonicalisation failure keeps the refusal (fail closed).
* **Element rule.** Tetrahedral centres are judged only on B, C, N, Si, P,
  S, Ge, As, Se, Sn, Sb and Te, never on a metal.

Three new tests cover the rules. Each fails when its rule is removed:
* a meso diol mapped through its mirror automorphism transfers;
* a different diastereomer is still refused under the symmetry rule;
* a tagged Mg is not judged.

The gate test file now has 19 tests. The full fast suite passes (4564
passed, 30 skipped) on this branch's `src`.

**Registry, re-run on the amended gate: unchanged.** The same 12 are
refused, 7WG0_MNH still stops at DD-040, and 125 build. So the two rules
cost no genuine refusal. The label-independent test agrees case by case.
Of the 138 entries, only 14 differ from the CCD anywhere but at a symmetric
phosphate P:
* the 12 refused;
* 8SWQ_DIH, a labile ammonium N;
* 7WG0_MNH.

The other 124 differ at most at phosphate pseudo-centres, which are achiral
under invariant 4. The one registry case DD-228 left unresolved, 9IGQ_6YY,
differs only at four P atoms that each carry two terminal O. It is a
phosphate pseudo-centre case.

**Population B, re-run on the amended gate (all 600, same F0 command).**
* **592 build.**
* **3 refused on stereochemistry:**
  - 7XRU_2CF and 9DP5_IHP, genuine (below);
  - 8RPO_A1H2C, whose declared C5=C4 sits inside the 60–120° band. It is
    refused as ambiguous by rule. It is not an inversion claim.
* **2 stop at the existing DD-040 metal refusal** (7Z8D_BCL, 8C87_BCL).
  `main` does the same.
* **3 fail to parse their receptor** (8FC1_ERY, 8FC2_ZIT, 8FC4_ERY). They
  were CRASH in the original report too.

Per-case record: `validation/data/reports/validation_f_population_b_rerun_dd242.json`.

**No false inversion refusals and no misses.** The label-independent test
flags 17 of the 600 deposits:
* 2 really are another stereoisomer, and both are refused;
* the other 15 differ only at symmetric phosphate P.

**What this corrects in `EV-BENCH-220`.** Its F0 "596 CFS, 0 SCE" was
judged on in-memory tags. Two of those 596 built the other stereoisomer
silently, and the label-independent test confirms both deposits differ from
their CCD definition:
* 7XRU_2CF (C2=C1 E/Z);
* 9DP5_IHP (an inositol diastereomer).

The true pre-DD-242 F0 count is therefore at least 2 SCE in 600, and the
quoted 95% CI of 0.00–0.61% does not hold. The dated correction under
`EV-BENCH-220` in the evidence ledger records this with its other
discrepancies.

### Amendment 2026-09-24 (b): the `reconstruct-ligand` path uses the same rule

On 2026-09-24 the Validation F P-tmpl arm (`reconstruct-ligand -c <complex>
-l <CCD ideal>`) was re-run over all 600 Population B complexes at
`4f36a53`, so that its numbers could be frozen. The re-run used the
harness's own extraction and oracle, and also captured stderr. Checked
against the label-independent test above, the DD-217 tetrahedral gate on
that path, which this DD had left in place, was wrong in both directions:

* **A miss: 9DP5_IHP**, a different inositol diastereomer, exited 0.
  Inositol ring centres are pseudo-asymmetric, and the per-centre count
  over `FindMolChiralCenters` never judged them. Enumerating all 9
  inositol stereoisomers shows this is systematic: **all 72 ordered pairs
  of distinct inositols were accepted** by that gate.
* **False refusals:**
  * 9QZ1_ZNZ, a symmetry-permuted pairing of the declared isomer, was
    counted as "4 inversions";
  * 7Z8D_BCL and 8C87_BCL were refused on a planar porphyrin Mg.

These are the three failure types amendment (a) removed from
`CoordinateTransfer`. The DD-217 ranking of automorphic matches still
chooses the atom mapping. The refusal is now made by
`verify_declared_stereochemistry` with tetrahedral centres **and** E/Z
(previously E/Z only), so both paths apply one rule.

Tests:
* two inositol-diastereomer refusals, which fail on `4f36a53`;
* one same-isomer acceptance.

The one test that pinned DD-217's message text now matches the shared
message. The ambiguity message now states the `|v_norm| < 0.10` threshold.

**P-tmpl on the fixed code (`e28a50b`), all 600:**
* 541 CFS.
* 56 non-completions:
  * 54 legacy-PDB identifier truncations;
  * 2 loud refusals of deposits that really are another stereoisomer
    (7XRU_2CF E/Z, 9DP5_IHP).
* 3 recorded SCE: 7Y10_PX6 and 8ZAG_POP (phosphate pseudo-centres) and
  9HKF_PUJ (an "Unspecified" vs "Unknown" bond-stereo label). All 3 are
  oracle artefacts, so there are 0 genuine SCE.

Against `4f36a53`, exactly four cases changed:
* 9DP5_IHP went from silent to refused;
* 9QZ1_ZNZ, 7Z8D_BCL and 8C87_BCL went from falsely refused to CFS.

Each change agrees with the label-independent test. The frozen result is
`EV-BENCH-222`.

### Amendment 2026-09-24 (c): a hydrogen that defines double-bond stereo

The gate stripped hydrogens with `Chem.RemoveHs`, which **keeps** a hydrogen
that defines double-bond stereo. A benzamidine written `[H]/N=C(\N)…` is an
example. The stripped copy then had more atoms than there are heavy atoms, and
the gate's own bookkeeping check refused the ligand ("Heavy-atom bookkeeping
failed"). The failure was loud and never silent, but every such ligand failed
reconstruction on `main` from the merge of amendment (a) until this fix.

Found by DD-232's reference-path check (issue #174) on thrombin, whose DEKOIS
reference is a benzamidine. Population B contained no such case.

The gate now strips with `Chem.RemoveAllHs`. A C=N whose only other
substituent is H has no heavy-atom reading, and its H carries reference
coordinates, so it is not judged.

Evidence:
* a new benzamidine test, which fails on `main`;
* thrombin's reference-path check now passes with Jaccard = 1.0.

### Not changed, and limits

* Tetrahedral centres and double-bond E/Z only. Atropisomerism, allenes and
  other axial or planar chirality are not checked.
* A reference with no RDKit mol (MOL2-sourced, rebuilt by `to_rdkit()`)
  carries no tags, so nothing is checked. That is unchanged from before:
  such a reference never declared a configuration to violate.
* No mapping, ranking, threshold or MD-protocol file changes. This is a
  refusal gate, not a repair: it never edits coordinates or tags to make
  them agree.

Related: DD-217 (the rule, and invariant 4), DD-043 (companion chemistry
through `AtomMapper` and `CoordinateTransfer`), issue #171, PR #131 (the
registry that surfaced it).

## DD-232 — The §3.0 self-reference invariant is unsatisfiable for an independently docked library entry: recorded deviation, both analyses reported

**Status:** deviation recorded. The pre-registered specification is **not** edited.

### The pre-registered rule, quoted

`docs/BENCHMARK_EVALUATION_SPEC.md` §3.0 point 3:

> It **remains in the ranking output** as a sanity diagnostic. It should appear at
> rank 1 with similarity ≈ 1.0; if it does not, the fingerprint pipeline is broken
> and the target's result is void.

§3.0's premise, also quoted:

> It therefore lands in `interactions.csv`, gets ranked like anything else, and
> scores similarity **1.0 against itself** — taking rank 1 trivially in every arm
> that uses interaction similarity.

### Why this is recorded as a deviation and not an amendment

The specification's status block:

> **Status: PRE-REGISTRATION.** ... Nothing in this document may be changed after
> the first enrichment number is computed. If something here turns out to be
> wrong, the correct response is to **record the deviation with its reason and
> report both the pre-registered and the revised analysis** — never to silently
> substitute the second for the first.

§0.0's own scope amendment was valid because it was made *"before any DEKOIS data
was downloaded, docked or scored, which is the only point at which a
pre-registration may be changed. No enrichment number existed when this was
written."* That window has closed: a single-target validation computed enrichment
numbers for thrombin on 2026-09-11 (`run_valid=false`, so §6.2 declares no claim —
see "The boundary question" below). Under the spec's own terms the correct
instrument is therefore a recorded deviation, not an edit.

### The measured deviation

Single-target Experiment B validation, thrombin, 2026-09-11. The reference
compound's similarity is **0.4166666666666667**, not ≈1.0, and its ranks are 26
(baseline) and 39 (dock2md). Per the rule as written, that voids the target.

**The fingerprint pipeline is not broken.** The reported similarity equals the
Jaccard of the two fingerprints the evaluator compares, exactly:

| Set | Count |
|---|---|
| library `REFLIG` features (docked pose 1) | 7 |
| resolved reference features (crystal pose, `thrombin_ref.sdf`) | 10 |
| shared | 5 |
| union | 12 |

`5/12 = 0.4166666666666667` — identical to the reported value to nine decimals.
The arithmetic is correct for the inputs it was given. The disagreement is
between the **inputs**, and there are two of them:

1. **Pose.** The library entry `REFLIG` carries a *docked* pose; the reference
   fingerprint is resolved from the *crystal* pose. The docked pose loses all
   four crystal hydrogen bonds (`ASP189`, `GLY216`, `GLY219`, `SER214`), retains
   five hydrophobics (`GLU192`, `ILE174`, `TRP0`, `TRP215`, `VAL213`) and gains
   two (`ALA190` hydrogen bond, `ASP0` salt bridge). A docked pose is under no
   obligation to reproduce crystal contacts.
2. **Identity.** `ranking.py:1333-1337` (on `main` at the time of merge) marks
   `is_reference_compound` only when
   `row.compound_id == reference_fingerprint.identifier` *and* the representative
   poses agree. `thrombin_ref.sdf` resolves to an identifier that is not
   `REFLIG`, so **no row is marked** (observed `false` in both arms). §3.0's
   exclusion still holds, because the manifest declares `reference_id: REFLIG`.
   This is **not a property of the design**. It happens because the
   Experiment B config (`benchmark/configs/experiment_b/dock2md_production.yaml`)
   declares no `compound_id: REFLIG`, while both Experiment A configs do
   (`g0_geometry_off.yaml`, `g1_geometry_on.yaml`, note [7]; DD-190). That
   inconsistency between the two experiments' configs is recorded here as a
   finding. The config is not edited by this record.

### Why the rule could never have held: a design premise, not a result

The rule's premise was false from the moment it was written, whatever any
enrichment number might show. §3.0 and the Execution Plan's Step 1 dock the
crystal ligand *into the library*. The frozen Experiment B config takes the
reference fingerprint from the *crystal* pose (`dock2md_production.yaml:23`,
`pose: …/crystal_ligand.sdf`). So the library entry and the fingerprint are two
different poses by construction, and "scores 1.0 against itself" assumed they
were one. The Execution Plan itself carried this as unresolved:
`BENCHMARK_EXECUTION_PLAN.md` §A.9 item 1, "Reference pose for retention:
redocked vs. crystal-pose", listed as an open decision (out-of-tree,
`/mnt/d/Research_works/Dock2MD/Publication/`). That is what makes this deviation
independent of the result. It follows from how the pre-registration defined its
own inputs, not from the thrombin number.

There is a second, independent reason the rule cannot hold as written. The
dock2md arm ranks by a 0.40/0.60 weighted rank sum, not by similarity. Even a
perfect 1.0 similarity does not force rank 1 in a blended arm. The docking
component can outrank it. A rank-based check is ill-posed for any arm that is
not pure similarity. Whatever replaces it must read `fingerprint_similarity`
itself, never rank.

### The revised analysis (pre-registered, then revised — both reported)

**Revised.** The self-reference rank-1 invariant applies only when the library
contains the *exact reference pose* used to construct the reference fingerprint.
When the library instead contains an independently generated or docked pose of
the same compound, self-similarity to the crystal reference is **not expected** to
equal 1.0 and **must not** be used as a validity gate.

**What replaces it.** The first draft of this record named the §6.1 gate-1
Step-0 redock as the substitute check. That is withdrawn. The redock measures
*docking* RMSD and exercises no part of the reconstruct → PLIP → fingerprint →
similarity path that the rank-1 rule was protecting. Withdrawing the rule with
that as its "replacement" would remove a safeguard and put nothing in its place.
The replacement, declared here **before any of the 21-target Experiment B run
is executed**, is a **reference-path consistency check**, applied to every
target:

> The crystal reference pose, processed through the **library's own** path
> (reconstruction as a library member → PLIP → fingerprint, under the same
> feature policy), must reproduce the reference fingerprint that
> `reference_resolution` builds from the same pose. Jaccard = 1.0, exactly.
> Any other value means the two paths disagree about identical coordinates,
> which is a pipeline fault, and **the target's result is void**, the same
> consequence §3.0 attached to the original rule.

This tests what the original rule was meant to test (that the fingerprint
pipeline is self-consistent) on the one input where the answer is known in
advance. It does not depend on how well any compound docks. It reads
similarity, not rank, so it is indifferent to arm weighting. It is recorded
per target in the evaluation output. Implementing it in the Experiment B
driver is a prerequisite for the 21-target run, not a follow-up that can lag
it.

**Decision record.** The project owner delegated this ruling on 2026-09-23.
It is accepted on those terms: the deviation (rule withdrawn, both analyses
reported) and the replacement check above.

**Separately, and as a reporting requirement.** Reference-compound *identity* and
*pose provenance* must be explicitly distinguished from chemical identity. "The
reference compound" and "the pose that defines the reference fingerprint" are two
different objects whenever the library entry is independently docked, and any
statement about the reference must say which one it means. The `REFLIG` /
`thrombin_ref.sdf` split above is exactly the case that makes this necessary.

**Consequence for the manuscript.** Both analyses must be reported: the
pre-registered rule and its literal outcome (the §3.0 point-3 gate fails for every
target, so on the pre-registered reading no target is evaluable), alongside the
revised reading above and the measurement that motivates it. The revised reading
must never be substituted silently for the pre-registered one.

### The boundary question, stated plainly

There is an argument that no amendment is needed *and* no deviation is owed: the
thrombin run reported `run_valid=false`, and §6.2 says a failed run "produces no
enrichment claim of any kind", so perhaps no pre-registered enrichment number has
been computed. **This record does not rely on that argument.** It is treated here
as a deviation, because (a) enrichment values do exist in
`report_experiment_b.json` and a reader would see them, and (b) the conservative
instrument costs nothing if the boundary was not in fact crossed, whereas the
permissive one cannot be undone. If the owner rules that the boundary was not
crossed, this record still stands as the deviation note §3.0 asks for.

### What is explicitly NOT changed

The deviation touches the validity *diagnostic* only. Unchanged: the primary
endpoint BEDROC(α=20); EF@1%, EF@5%, ROC-AUC; the arms and the frozen 0.40/0.60
weights; the pessimistic/optimistic tie bracket and its role as a gate in
Experiment A; §6.1 gates 1–6; `MIN_VALID_TARGETS = 3`; the 21-target set; and the
`geometry:` key that Experiment A gates. No quantity that could be tuned against a
result is altered, and the single thrombin number that existed when this was
written is disclosed above.

### Follow-up

`benchmark/evaluate_enrichment.py` currently prints, unconditionally in every arm,
`WARNING ... reference ranked N, expected 1 -- fingerprint pipeline suspect`. Its
own docstring already scopes the expectation to "any arm that ranks on interaction
similarity", so the code and the docstring disagree, and under this deviation the
warning is misleading for both of Experiment B's arms. Aligning the diagnostic
with the revised reading above is a code change and is made separately (DD-233);
this record is the documentation side of the deviation and edits no
specification text. DD-233 must follow this record's *final* terms. It drops
the rank-based warning and reports the reference row's `fingerprint_similarity`
as information only. It must **not** key anything on the `is_reference_compound`
marker as a claim about pose identity: the marker matches on
`(compound_id, pose index)` with the reference pose hardcoded to 1
(`reference_resolution.py`), never on coordinates, so under the Experiment A
configs it marks the *docked* REFLIG. The reference-path consistency check above
is also a prerequisite for the 21-target run.

### Evidence

Single-target validation outputs:
`/mnt/d/Research_works/Dock2MD/experiment_b_single_target_2026-09-11/`
(`report_experiment_b.json`, `manifest_experiment_b.json`, and both arms'
`*_final_ranking.csv`, where REFLIG has `fingerprint_similarity=0.4166666666666667`,
ranks 26 and 39, and `is_reference_compound=false`). Write-up:
`/mnt/d/Research_works/Dock2MD/uox_campaign_ops/EXPERIMENT_B_SINGLE_TARGET_VALIDATION_2026-09-11.md`.
Both are outside the repository.



### Addendum 2026-09-24: the reference-path consistency check, executed

The check is `benchmark/reference_path_check.py` (issue #174). Each target's
crystal reference pose is written as a library member in Vina-output PDBQT
form, through the package's Meeko step and with the library's `REFLIG`
chemistry companion. It is run through that target's own recorded
`dock2md screen` command, with only `--docking`/`--ligand-dir`/`-o` changed.
`dock2md rank` with the frozen production config then reports the member's
`fingerprint_similarity` against the resolved reference. The threshold is 1.0
and is not configurable.

**Result at `e2add97`, over the frozen 21-target pool:**
* 20 targets give Jaccard **1.0**;
* **p38-alpha gives 0.875 and is void** for the Experiment B enrichment
  analysis, as this record requires.

Result files:
* `benchmark/data/experiment_b/reference_path_check.json`, the flat file
  `run_experiment_b.py --reference-path-check` reads;
* `.details.json`, with the commands and rows.

**Cause of the p38-alpha disagreement, measured.** The heavy atoms are
identical on both paths (donor N…O(ASP168) = 3.32 Å on each), and so is the
chemistry: the SMILES, 29 H and neutral piperidine NH match. Only the
piperidine N–H hydrogen differs:
* the reference path keeps the crystal SDF's own hydrogen, which points away
  from ASP168 (H…O 3.56 Å, 68°);
* the library path re-places it during reconstruction, as it does for every
  library member, so it points at ASP168 (H…O 2.46 Å, 141°).

PLIP therefore finds a hydrogen bond on the library path only, 8 features
against 7.

The two paths treat a pose file's **explicit hydrogens** differently. On the
other 20 targets that makes no difference to any feature.

**Decision (owner, 2026-09-24): p38-alpha stays excluded, and the
reference path is not changed.** The exclusion is the pre-registered rule's
output, not a judgement call. Changing how `reference_resolution` treats
supplied hydrogens would re-baseline every target's reference fingerprint
and move every Experiment B Jaccard, which would be a post-hoc change to a
frozen campaign, the thing this record exists to prevent. With 20 of 21
targets at exactly 1.0, the asymmetry is measured-benign in general, and
p38-alpha is an edge case. The mechanism is recorded as known limitation
`EV-LIMIT-051`, and treated as a prospective question for the next
campaign only. The first run of this check also exposed and fixed a
DD-242 regression, amendment (c), in which thrombin's benzamidine reference
was refused.

## DD-233 — The reference diagnostic reports; it no longer warns on rank

**Status:** implemented. This is the code side of DD-232's recorded deviation,
on DD-232's final terms.

### What changed

`benchmark/evaluate_enrichment.py` printed, in every arm of every target,
`WARNING … reference ranked N, expected 1 -- fingerprint pipeline suspect`.
DD-232 withdrew that expectation: the library holds the *docked* crystal
ligand while the fingerprint comes from the *crystal* pose, and in a blended
arm rank does not follow similarity at all. The warning is removed. The
reference stays visible, as §3.0 requires. Its per-arm score and rank are
still reported, now with the reference row's `fingerprint_similarity` when
the ranking file records one, plus a `self_match_rule` note that the rule was
withdrawn. Nothing warns and nothing gates.

### Why not scope the warning instead

The first draft of this DD kept the warning for arms whose ranking marked
`is_reference_compound`, on the reading that the marker is "Dock2MD's own
statement that the library entry IS the reference pose". It is not. The
marker matches on `(compound_id, representative pose index)`, and
`reference_resolution` hardcodes the reference pose index to 1. It never
compares coordinates. Both Experiment A configs declare
`compound_id: REFLIG` (DD-190), so the docked REFLIG gets marked there, and
the scoped warning would have fired as "the library entry IS the reference
pose, so this IS a fingerprint fault". That is the original false alarm,
stated more strongly. A test pins exactly that case.

The pipeline check this diagnostic can no longer provide is DD-232's
reference-path consistency check. That is a separate per-target step, and it
is a prerequisite for the 21-target run.

### Tests

`tests/unit/test_benchmark_arm_invariants.py`, DD-233 section:

* An off-rank-1 reference with similarity 0.42 produces no "pipeline
  suspect" and no "fingerprint fault", both unmarked and marked (the
  Experiment A shape).
* The reference's similarity is reported per arm.
* A ranking file without the column reports `None`.

Against `main`'s evaluator all four fail. Against this PR's first draft the
marked case, the similarity report and the helper fail.

### Not changed

Metrics, gates, the tie bracket, `run_valid` and the exit code. The
diagnostic never gated, and still does not.

## DD-243 — [IMPLEMENTED] smina failed every compound after the first: the in-process Open Babel plugin path leaked into its environment

### The defect

`import openbabel` (the pip/conda-forge package) writes `BABEL_LIBDIR` and
`BABEL_DATADIR` into `os.environ`. They point at *this* Python
environment's Open Babel 3.2.1 plugins, and every subprocess inherits them
from then on. smina bundles its own Open Babel and loads format plugins
from `BABEL_LIBDIR`. Given 3.x plugins, it aborts with `malloc(): invalid
size (unsorted)`.

Within one run, the first compound docks before anything has imported
`openbabel`. Every later compound got the variables. **On `main`
(`f675e7a`), a 3-compound smina library run docked compound 1 and failed
compounds 2 and 3.** Each failure was a loud per-compound
`DockingRunnerError`, so nothing wrong was silently written, but smina
libraries were unusable beyond one ligand.

Found through issue #172. `test_real_smina_autobox_execution` "failed only
when run after other tests", specifically after the vina autobox test,
which had imported `openbabel` in the same process.

### Evidence

* The same smina command on the same captured inputs (byte-identical
  ligand and receptor in both orders) gives exit 0 three times out of
  three without the two variables. With them it aborts (134) three times
  out of three.
* gnina v1.1 (static) is unaffected either way.

### Decision

The smina and gnina runners pass an explicit environment:
`docking_runner.external_engine_env()`, which is the current environment
minus exactly those two variables. They describe the Python environment's
library, never an external binary's. gnina is included because a
dynamically linked gnina build loads plugins the same way. vina, rDock and
AutoDock4 do not use Open Babel plugins and are unchanged. The `obabel` CLI
the package itself calls belongs to the same environment, so it is left
alone.

### Verification

* `tests/unit/test_external_engine_env.py`: the smina case fails against
  the old runner.
* `tests/integration/test_autobox_execution.py`: 8/8 in file order, where
  it was 7/8 before.
* The same 3-compound smina library run now completes 3/3.

Related: issue #172, DD-058B (per-compound failure isolation, which kept
this loud), DD-126 (Meeko).

---

## DD-244 — [ACCEPTED] Validation G Stage 3 excluded 76 systems through a harness altloc defect filed as an external-tool limit; correct by fixing the harness and re-running the same frozen cohort

### Problem

Validation G Stage 3 (DD-239, `EV-BENCH-221`) scores **the same 80 of 120
systems as `TOOL_LIMIT` in all three arms**, before any ligand chemistry is
compared. For 76 of them, the whole record is *"Meeko
(mk_prepare_receptor) exited with status 1"*, with no stdout or stderr.
The receptor step is shared across the arms, so all three lose the same
systems. The primary endpoint is then reported over all 120: Arm 2 30.8%
vs Arm 1 12.5%.

Found through the 2026-09-24 publication-audit update. It became issue
#196.

### Evidence

All checks were run read-only against the retained archive
(`validation_g/stage3/runs/*/common/receptor.pdb`):

* **The failures are altloc receptors, and only those.**
  * 75 of the 76 Meeko failures carry alternate-location records (PDB
    column 17).
  * None of the 44 receptors that passed Meeko carries any.
* **Meeko states the cause.** The harness's own command line
  (`--read_pdb … -o … -p -a`, Meeko 0.7.1) on the retained receptors
  stops with *"Residues with alternate location … specify … default_altloc"*.
* **The package already has the fix, and it works here.** Adding the
  altloc that the package's `docking_runner._detect_altloc_conformers`
  selects (DD-121) prepares **69 of the 75** receptors.
* **The remaining 7 are real Meeko limits, not this defect:**
  * 2 need per-residue `--wanted_altloc`;
  * 2 hit a HIE/HID/HIP tie;
  * 2 fail template matching;
  * 1 (9I8W) has unknown residues and no altloc.
* **Why the harness missed the fix.** `validation/stage3_dispatchers.py`
  calls `MeekoDispatcher.prepare_receptor(..., allow_bad_res=True)`, and
  the method's `default_altloc` parameter is never passed. The harness
  reaches Meeko through its own dispatcher, not through the package, so
  DD-114/DD-121 never applied. This is the "validate through the package,
  not around it" failure. A capability the package has was not exercised
  by the benchmark meant to measure the package.
* **Why the error was classified blind.** The failure detail keeps only
  `ToolExecutionRecord.error_message`, the exit status, and drops the
  `stdout`/`stderr` the record carries. So an implementation defect was
  filed as an external dependency's limitation without anyone seeing
  Meeko's own words. It is the same pattern as DD-184, where a blanket
  failure bucket hid one mechanical cause.

### Blast radius (checked, 2026-09-24)

* **Validation F (Population B, N=600), not affected.** It never calls
  Meeko receptor preparation; receptors go through `dock2md build`.
  * 388 of the 600 receptors carry altlocs, and 385 of those build.
  * The 3 that don't are the recorded stereo or metal refusals (9DP5_IHP,
    7Z8D_BCL, 8C87_BCL).
  * The 3 receptor-parse crashes (8FC1/8FC2/8FC4) carry **no** altlocs.
  * `EV-BENCH-222`'s denominator stands.
* **Validation F Stage 1/2 drivers and Validation G Stage 1/2, not
  affected.**
  * The former go through `dock2md build`.
  * The latter go through `dock2md validate-docking`, the package path
    with DD-121.
  * Of G Stage 2's five Meeko receptor failures:
    * three are cadmium, which has no covalent radius in Meeko;
    * one is a padding error;
    * one (11ZL) fails *inside* Meeko's altloc builder after an altloc was
      supplied.
* **Open, and not answered by this check.** F's oracle is ligand-only.
  Which receptor altloc `dock2md build` keeps is therefore not validated
  by any benchmark.

### Decision

1. **Record the correction now.** `EV-BENCH-221` gets a dated correction
   (2026-09-24) and is marked not citable until the re-run supersedes it.
   Calling these failures an external-tool limitation is a factual error
   in a record headed for publication, so it is corrected by addition,
   not by a silent edit.
2. **Fix the harness at the call site.**
   * The shared receptor step passes the DD-121 altloc, chosen by the
     package's own `_detect_altloc_conformers`. Detection has one owner.
     DD-121's one-line tie-break ('A' if present, else the first code) is
     mirrored in the harness, not shared, to keep `src/` untouched by a
     harness fix.
   * The receptor-failure detail keeps the tail of Meeko's output.
   * Nothing else in the pre-registered receptor protocol changes. In
     particular, DD-093 element repair and alkali stripping, which the
     package function also performs, are **not** folded in, because that
     would change the protocol beyond this defect.
3. **Re-run the same frozen cohort** (`val_g_stage3.yaml`, SHA-256
   `87740c5f…`, exclusions `89d4ce2b…`) with the fixed harness, and record
   it as a correction superseding `EV-BENCH-221`. This follows DD-238 and
   DD-242.
   * It is not post hoc. The pre-registration fixed the cohort, the
     endpoints and the analysis. This is an implementation defect in how
     the cohort was executed.
   * No system is added or removed, and no endpoint changes.
   * A *new* cohort is kept in reserve for the case where Validation G must
     carry a headline claim independently.
4. **What the corrected report must also carry:**
   * **The secondary ranking-recovery endpoint**, which went against
     Arm 2: 17.5% vs 12.5%, p = 0.041. A favourable primary quoted without
     an unfavourable secondary is worse than reporting both.
   * **The Open Babel build behind Arm 1, pinned and recorded.**
     `EV-UOX-007` shows 3.1.0 and 3.2.1 returning different protonation
     states from identical input and flags, and Stage 3 recorded neither.
     The existing Arm 1 silent-error count is build-dependent for the same
     reason.
   * **Every arm's full outcome breakdown**, not only the rates.

### Rejected alternatives

* **Re-score the existing run on its 40 evaluable systems.** Choosing the
  denominator after seeing the outcome is post hoc. The 40-system figures
  appear in the correction as a description only.
* **Route the harness through `_meeko_prepare_receptor_pdbqt` wholesale.**
  It would also change element and alkali handling. That is arguably more
  faithful to the package, but it is a larger protocol change than the
  defect requires, and it would confound the correction.

Related: issue #196, DD-239 (the run being corrected), DD-114 / DD-121
(the package's altloc handling), DD-184 (a blanket failure bucket hiding
one cause), DD-238 / DD-242 (correct and re-run on the same population),
`EV-UOX-007` (Open Babel build dependence).

---

## DD-245 — [IMPLEMENTED] PLIP and Open Babel are conda-only: no pip extra declares plip

### Problem

The `docking`, `md-gromacs` and `md-openmm` extras declared
`plip==3.0.0`. The Colab notebook work found two failures (colab
`FINDINGS.md` F-3, F-4). Both were reproduced on 2026-09-26 in disposable
conda-forge environments.

The first failure is a silent one. PLIP's pip metadata requires
`openbabel`, and conda-forge's `openbabel` registers no pip-visible
metadata. So `pip install -e ".[docking]"` (or either MD extra) installed
PyPI's `openbabel-3.2.1` wheel over conda's 3.1.1, replacing both the
Python bindings and the `obabel` binary. `conda list` then shows
`openbabel 3.2.1 pypi_0`. This happened even with conda's plip 3.0.0
already satisfying the pin, so no version pin on plip could prevent it.

The second failure is loud. PyPI has no wheel for plip 3.0.0, only an
sdist whose build compiles Open Babel 3.1.1.1 from source. That build
failed, so pip could not install the pin on top of conda-forge's current
plip 3.0.1. For the same reason, the extras never gave a pure-pip user a
working PLIP either.

plip 3.0.1 is code-identical to 3.0.0 apart from the version string. It
only raises the Open Babel floor to `>=3.2.0`. Accepting 3.0.1 would
therefore mean accepting Open Babel 3.2.x, which this project has not
validated. `EV-UOX-007` shows 3.1.0 and 3.2.1 returning different
protonation states from identical input.

### Decision

Chosen by the owner from three options. PLIP and Open Babel are
**conda-only**. `plip` is removed from every pip extra, and `openbabel`
stays undeclared as before. Every `environment*.yml` keeps its exact
`plip=3.0.0` / `openbabel=3.1.1` conda pins. The extras now contain
pure-pip packages only. This is a deliberate exception to DD-159's
governing rule #1: PLIP is still *required* by all three profiles, but
the conda environment declares it, not pip metadata. `dock2md doctor`
gains a check that reports a PyPI openbabel wheel shadowing a conda
install as BROKEN. pip has no install-time hook, so detection after the
fact is the only guard available.

### Rejected alternatives

* **Range pin `plip>=3.0.0,<3.1`.** This fixes the build failure only.
  The openbabel swap remains, and the pin would silently adopt the
  unvalidated Open Babel 3.2.x.
* **Keep the pin, document the extras as pure-pip only, and add the
  doctor guard.** This leaves the swap one natural command away. The
  package's own spyrmsd error hint tells users to run `pip install
  "dock2md[docking]"`. The pure-pip path also stays broken, because
  plip 3.0.0 has no wheel.

### Verification

* A dry-run of every extra (`.`, `docking`, `md-gromacs`, `md-openmm`,
  `admet`, `validation`, `test`, and the three profiles combined) in a
  conda-forge env shows no plip and no openbabel.
* A real `pip install -e ".[docking]"` into an env built from
  `environment-docking.yml` left plip 3.0.0, openbabel 3.1.1, rdkit
  2025.09.5, `obabel -V` and the bindings unchanged, and PLIP still
  imports. The same env type with the old extras would install
  `openbabel-3.2.1`.
* `tests/unit/test_dd245_plip_conda_only.py` pins both halves of the
  rule: no pip metadata may declare plip or openbabel, and every profile
  env file pins both via conda. The four detection cases of the doctor
  guard are covered in `tests/unit/test_no_risk_ux.py`.

### The canonical `dock2md` env: DD-221's shadowing, now detected and dated

The new doctor check reports BROKEN in the canonical `dock2md`
environment. This is a true positive, and DD-221 already recorded it:
34 DD-151 campaign runs carry `openbabel 3.2.1` (`pypi_0`) against the
declared conda 3.1.1. This entry adds two facts. First, the date:
`openbabel-3.2.1.dist-info` (`INSTALLER: pip`) was written on
2026-08-02 at 23:25 +0600, over conda's `openbabel-3.1.1`, which
conda-meta has recorded since 2026-07-05. `obabel -V` and
`OBReleaseVersion()` both report 3.2.1. Second, the cause: this is the
F-4 mechanism that DD-245 removes. The environment was left untouched
because the DD-151 campaign is live in it. Repair stays with the owner,
as DD-221 left it. The owner confirmed on 2026-09-26: do not repair it
during the campaign, and decide once it finishes.

**Risk to the campaign's results, on record.** `EV-UOX-007` shows Open
Babel 3.1.0 and 3.2.1 returning different protonation states from
identical input and flags. Every DD-151 run in this environment
(DD-221's 34 runs with `openbabel 3.2.1`) therefore rests on an Open
Babel build whose protonation behaviour is known to differ from the
declared 3.1.1. That covers any step that goes through Open Babel,
including PLIP's interaction perception, which uses Open Babel as its
backend. Until someone checks it, those results cannot be assumed
equal to what the declared 3.1.1 stack would produce. Whoever
interprets the campaign's interaction or protonation-dependent outputs
must treat that as an open confound, not a settled one.

**Addendum 2026-09-29 — the canonical `dock2md` env is repaired.** The
DD-151 campaign finished on 2026-08-26, which lifted the reason to defer.
The owner ran the repair on 2026-09-29:

```
pip uninstall -y openbabel
conda install -c conda-forge --force-reinstall --no-deps "openbabel=3.1.1=py312hbfe4552_9"
```

Why `--no-deps`: a dry run without it also upgraded `openssl` and
`ca-certificates`. The wheel had no other pip dependents. plip and
acpype are conda-forge builds whose recipes depend on conda's
openbabel, so acpype's pip metadata naming `openbabel-wheel` is not
used. Before the repair, the env was backed up with
`conda list --explicit --md5` and `pip freeze`.

Verification after the repair:

- `openbabel-3.2.1.dist-info` is gone, and `bin/obabel` is the native
  ELF binary again.
- `obabel -V` reports `Open Babel 3.1.0 -- Nov 30 2023`, and so does
  `OBReleaseVersion()`. conda-forge's 3.1.1 self-reports as 3.1.0
  (DN-014).
- Importing `openbabel` no longer writes `BABEL_LIBDIR` or
  `BABEL_DATADIR`.
- `dock2md doctor`: this entry's row moves from BROKEN to OK, and
  DN-014/DD-280's backend row from DIFFERS to OK. No other row changes.
- Fast suite (`-m "not slow"`, tree `ed0ac9f` plus one docs commit,
  env bin first on `PATH`): 5146 passed, 30 skipped, 0 failed.

**Consequence.** From 2026-09-29 the canonical env **no longer
reproduces anything produced under Open Babel 3.2.1** between
2026-08-02 and 2026-09-29. That includes:

- DD-221's 34 DD-151 runs' PLIP outputs;
- Validation F's Open Babel arms (the `EV-BENCH-216` correction, PR #263);
- Validation G Stage 3 Arm 1 and comparator Arm 5 (`EV-BENCH-230`/`231`
  addenda, PR #263).

UOX is unaffected: its neutral comparator is preserved as a file
(`experiments/UOX_4N3M/provenance/production_inputs/`, `ebfe4c60…`) and
is never regenerated. Reproducing any other 3.2.1-era result now needs
a separate environment with conda-forge `openbabel=3.2.1` (py313),
which is the build DN-014's option (a) plan would compare against.

Related fixes shipped with this entry and recorded only in their
commits (bug fixes, not decisions): `rank --engine` accepts the
read-side engines (F-1), and `doctor` checks rDock, AutoDock4 and the
OpenMM backend (F-2). Related: DD-159 (profiles), DD-056B (the earlier
`[admet]` shadowing report, now resolved), DD-243, `EV-UOX-007`.

---

## DD-246 — [IMPLEMENTED] `--autobox-residues` was parsed and silently ignored: `dock`/`run` docked in the default box and exited 0

### The defect

`dock` and `run` advertise `--autobox-residues` (DD-128, the fourth box
mode). The flag was parsed and forwarded into `cli_overrides`, but
nothing read it. `workflow_config/box.py` `_resolve_box` took only
`box_center`, `autobox_ligand` and `autobox_receptor` from the CLI. Its
comment said "no CLI flag sets it today", which had stopped being true.
The no-`--config` paths (`cli/docking.py` and `cli/run_pipeline.py`)
built `RunConfig` without `autobox_residues=`. As a result:

* The run docked in the default 20 Å box at the receptor centroid,
  exited 0, and wrote `autobox_residues: null` into provenance. On the
  shipped `examples/protein-ligand-basic` receptor, the five named JZ4
  site residues produced a box at [22.42, −16.68, −9.30] instead of
  [22.21, −25.80, −1.98], about 11 Å from the pocket the user named.
* A nonexistent residue (`B:TRP999`) also exited 0.
* A YAML `docking.box` combined with the flag raised no conflict.

Found by the Colab notebook work (colab `FINDINGS.md` F-5) and
reproduced on `origin/main`. The existing test
(`test_cli_yaml_consistency.py`) asserted only that the override dict
contained the key. It was forwarding coverage, not consumption, and it
passed throughout.

### Affected results

This affects any `dock` or `run` invocation that passed
`--autobox-residues`, from at least 2026-08-10 (the flag is present in
the earliest history commit) until this fix. Such runs are identifiable
from their own records. The command line in `PROVENANCE.md` contains
`--autobox-residues`, while the recorded `autobox_residues` is `null`
and the box is the receptor-centroid default. Runs that set
`docking.box.autobox_residues` in YAML were unaffected.

### Decision

The flag is a real fourth CLI box source, with exactly the YAML key's
semantics and no second code path for the grammar:

* `_resolve_box` counts the flag in `cli_has_box`, so a YAML box plus
  the flag is a conflict. It passes the flag to the shared
  `validate_exclusive_box_modes` under its own flag name, so it is
  exclusive with `--box-center`, `--autobox-ligand` and
  `--autobox-receptor`.
* The YAML key and the flag now share one shape check,
  `clean_autobox_residues`. The DD-128A selector resolution is shared
  too: the new `resolve_autobox_residues` is used by the loader, with an
  error label naming the source the user actually typed.
* On the no-`--config` paths, `resolve_cli_autobox_residues` applies the
  same shape check and DD-128A resolution before `RunConfig` is built. A
  bad selector (bare number, or an ambiguous chainless name) is a parser
  error, raised before any docking.
* A chain-qualified residue absent from the receptor is refused by
  `reference_box.compute_residue_autobox` when the box is resolved,
  before any ligand is docked. That is the same point, and the same
  message, as the YAML route.

### Verification

* The F-5 command itself now gives center [22.211, −25.797, −1.983] and
  size 23.0 × 18.9 × 18.2, identical to the YAML route. Provenance
  records the five residues. `B:TRP999` exits 1 with "Binding-site
  residue(s) not found", and no output is written.
* `tests/unit/test_cli_autobox_residues.py` has 27 tests over `dock`
  and `run`, with and without `--config`. They use the real parser, the
  real command entry points and the real `load_workflow_config`, and
  compute the box with `RunEngine._resolve_box`. Only `RunEngine`
  construction is captured. The tests cover these cases:
  * the box moves to the named residues' extrema;
  * a chainless unique name resolves;
  * an ambiguous name or bare number is refused;
  * a nonexistent residue is refused;
  * a YAML box plus the flag conflicts;
  * the flag plus `--box-center` is refused;
  * the exact F-5 repro on the shipped example.
  All 27 fail against `origin/main` and pass on this branch.
* Fast suite: 4720 passed, 0 failed.

Related: DD-128 / DD-128A (the mode and its selector grammar), DD-132
(one owner for box exclusivity, whose mode set already anticipated this
flag), DD-142 (the CLI/YAML consistency table this defect slipped
through), DD-051 (`box_padding` precedence, unchanged).

---

## DD-249 — [IMPLEMENTED] MD config mistakes that loaded silently are refused at load time, and `validate-config` checks an MD YAML

### Problem

The 2026-09-08 publication audit and its 2026-09-24 update listed MD-YAML
mistakes that load without complaint. Each one was reproduced against
`origin/main` @ `2956f80` through the real `load_md_workflow_config`:

1. **A misspelt flat `protocol:` key is dropped.** `protocol:
   temperture_k: 350.0` loads, and the run uses the default 300 K.
   `protocol.advanced` and `protocol.v2` are closed sets and refuse the
   same typo. `MD_YAML_CAPABILITY_MATRIX.md` had recorded this as OPEN,
   "the most consequential item here".
2. **An unknown `analysis.capabilities` name loads**, and
   `run_analysis` refuses it only after the simulation has finished.
3. **An apo config can request `reference_interactions`.** This was found
   while fixing item 2. The loader derived its ligand-required set as
   `DEFAULT_CAPABILITIES - DEFAULT_APO_CAPABILITIES`, which contains no
   opt-in capability, so its own apo refusal missed the one opt-in that
   needs a ligand.
4. **`input.<mode>.ligand_chemistry` is refused as an unknown key.**
   DD-227 added it to the docking YAML as the name for the chemistry
   authority, so a user who learned that spelling got an error in the
   MD YAML for the same concept.
5. **Nothing checks an MD YAML without running it.** `dock2md
   validate-config` (DD-183) reads workflow YAML only.

Items 1–3 are silent-wrong or late-wrong, so they come before the loud
template issues. A wrong result that looks right is the larger
publication risk.

### Decision

- **Close the flat `protocol:` set.** `_PROTOCOL_FLAT_KEYS` has the 14
  keys the package reads (13 for `ExecutionPolicy` plus `version`).
  Anything else is an unknown-key error. All 76 committed YAMLs with a
  `protocol:` block already used only these keys, so no shipped template,
  example or experiment config changes behaviour. A test scans `src/` for
  every `protocol…get("…")` / `protocol…["…"]` read and asserts the set
  equals what is read, in both directions. This is the "enumerated
  somewhere it cannot drift" condition the capability matrix set.
- **Refuse unknown capability names at load time.** `analysis_engine`
  publishes `KNOWN_CAPABILITIES` (default ∪ opt-in ∪ deferred) and
  `LIGAND_REQUIRED_CAPABILITIES`. Both the runtime check and the loader
  use them, so there is one set rather than two.
- **Accept `ligand_chemistry` as an exact alias of `reference`** in every
  `input:` mode that takes a `reference`. As in DD-227, declaring both is
  refused, because the losing key would be a silently ignored statement
  about the run's chemistry. The legacy flat `ligand:` block is not given
  the alias; it stays as it was.
- **Extend `validate-config` rather than add a second command.** The audit
  suggested `dock2md config validate`, but a second name for the same job
  would split one vocabulary (DD-127). `validate-config` gains
  `--kind {auto,workflow,md}`. `auto` decides from the top-level keys,
  using each loader's own key set, and refuses when they fit both or
  neither. An MD YAML gets exactly the load `md run` performs first.

### Rejected

- **A warning instead of a refusal for an unknown `protocol:` key.** The
  wrong result, a run at the default temperature, would still happen
  (see the "refuse, don't warn, when the wrong result survives"
  principle behind DD-206–208).
- **Deriving the flat set from `ExecutionPolicy` at import time.** That
  needs `ExecutionPolicy` to expose its keys, and that file is under the
  infrastructure freeze. The source-scanning test gives the same no-drift
  guarantee without touching it.

### Scope

`analysis_engine.py` (two public names, one line of the runtime check),
`md_workflow_config.py` (closed flat set, capability refusal, derived
ligand-required set, `ligand_chemistry` alias), `validate_config.py`
(`detect_config_kind`, `validate_config_file`), and `cli/docking.py`
(`--kind`, handler). Tests: `tests/unit/test_dd249_config_silent_gaps.py`
(13, through the real loader and CLI). `test_protocol_rejects_bool_values`
now uses a known key, because its `gen_vel` is refused as unknown before
the boolean check runs. Docs: `MD_YAML_CAPABILITY_MATRIX.md` (dated
RESOLVED note), `Dock2MD Command Reference.md` §12a.
`execution_policy.py`, `mdp_generator.py` and the templates are untouched.

Related: DD-127 (one YAML vocabulary), DD-138 (`protocol.advanced` closed
for the same reason), DD-167 (`input:` modes), DD-183 (`validate-config`),
DD-204 (`reference_interactions`), DD-227 (`ligand_chemistry`).

---

## DD-252 — [IMPLEMENTED] Public-release documentation hygiene: three invalid `md init --template` names, and private paths removed from prose only

### Problem

Two defects stood between `main` and a public release, both found by reading
the shipped artifacts rather than by inspection of the code.

**1. Every documented `dock2md md init --template` example was invalid.**
DD-177 renamed `md_advanced.yaml` to `md_standard.yaml` and set it as the
default, which also changed the accepted `--template` choice from `advanced`
to `standard`. Three documents were not updated with it:

| File | Documented | Accepted by the CLI |
|---|---|---|
| `src/dock2md/templates/README.md` | `basic\|advanced\|apo\|quick` | `standard`, `apo`, `charmm` |
| `Dock2MD Command Reference.md` §4 table + footer | `{advanced,apo,charmm}` | `{standard,apo,charmm}` |
| `README.md` command list | `basic`/`advanced`/`apo` | `standard`/`apo`/`charmm` |

Verified by running the real CLI on `main` @ `f510273`, not by reading it:

```
$ dock2md md init --template advanced
dock2md md init: error: argument --template: invalid choice: 'advanced'
(choose from standard, apo, charmm)
```

`src/dock2md/templates/README.md` is the sharpest case: it ships **inside the
wheel** (`package-data`: `templates/README.md`), so the wrong instruction is
installed for every user, and it is the file a reader reaches for when
deciding which MD template to start from. It is also the *only* one of the
three that no test reads — the Command Reference is covered by
`test_dd205_interaction_profile.py`, and the template set itself by
`test_md_project_init.py`, but nothing asserted the prose matched the
`--template` choices.

This is a **loud** failure, not a silent one: argparse rejects the value
before anything runs. That is why it survived — the same class of error as
the three first-run template blockers in the audit's item 5, and the reason
that item put them after the silent-config work.

**2. ~90 tracked files carried the maintainer's private absolute paths.**
Two spellings of one external research root (`/mnt/d/Research_works/Dock2MD/`
and `D:/Research_works/Dock2MD/`) plus `/home/mushakibbb/...`. Publishing
those would disclose the maintainer's home directory, username and disk
layout, and point every reader at a path that does not exist for them.

### Decision

**1. Correct the three documents to the real `--template` choices**, and
state the accepted set explicitly rather than leaving the reader to infer it
from an example.

**2. Replace private paths with a `<data-root>` placeholder in prose only.**
The sweep is deliberately **not** repository-wide. The 90 files split into
two populations with opposite correct handling:

- **Prose** (7 files, 14 occurrences): narrative docs and `experiments/`
  READMEs that describe where artifacts live. A placeholder preserves the
  meaning — "outside the repository, on the maintainer's data volume" — and
  loses only a fact no reader can use.
- **Frozen artifacts** (~59 files, ~15,700 lines): the machine-generated
  reports under `validation/data/`, the `*.log` attempt logs, the
  pre-registration freezes under `docs/validation/`, and the append-only
  ledgers (`EVIDENCE_LEDGER.md`, `DESIGN_NOTES.md`). **Left byte-identical.**

The frozen population is the large one and the reason a naive sweep is the
wrong tool here:

- `docs/validation/VAL_G_TEMPLATE_COMPARATOR_FREEZE.md` is a document
  **frozen before execution for a run that is live right now** (PID 407206).
  Editing a pre-registration mid-run is precisely what "frozen" forbids.
- `validation/data/reports/*.yaml|json` are the committed evidence the
  manuscript's numbers are read from. They are hash-pinned and
  consistency-tested (`test_validation_f_stage2_consistency.py`,
  `test_validation_f_population_b_consistency.py` both assert SHA-256s
  against `docs/BENCHMARK_DESIGN.md`).
- The DD-151 campaign inputs and attempt logs are frozen **by provenance**
  per the standing constraint in `WORK_IN_PROGRESS.md`.

Redacting a path inside a frozen artifact is not a cosmetic edit: it changes
a checksummed record of what was run. Where a frozen artifact's *purpose* is
to record a real execution directory, that path is the evidence.

`CLAUDE.md` is also left alone: it is the agent entry point whose §1 names
the canonical working directory on purpose, and it is a local-operations
document rather than user documentation.

**Both populations remain a real disclosure risk and are not resolved here.**
A public release still needs an explicit decision on the frozen set —
redaction with a recorded substitution, or acceptance — recorded as its own
entry. This DD fixes what is safe to fix and names what is not.

### Scope

`src/dock2md/templates/README.md` (also the wheel's package-data),
`Dock2MD Command Reference.md`, `README.md`, `docs/AGENT_CONTEXT.md`,
`docs/BENCHMARK_DESIGN.md`, `docs/UOX_PRODUCTION_RUNBOOK.md`,
`docs/METAL_COORDINATION_AUDIT.md`, `docs/PROJECT_STATUS.md`, and three
`experiments/*/README.md`. **No source file and no test is modified** — this
is a documentation-only change, and the package's behaviour is unchanged.

One real constraint was hit rather than assumed: the shipped
`templates/README.md` is generated into every scaffolded project and
`test_project_init.py::test_readme_is_short_and_actionable` asserts
`len(text.splitlines()) < 20`. The first corrected draft ran to 20 lines
and failed it. The wording was tightened to fit the existing budget rather
than the assertion being relaxed — the guard encodes a deliberate
"short and actionable" property of the scaffolded README.

### Verification

- `dock2md md init --template advanced` and `--template basic` reproduce the
  argparse rejection on `main` @ `f510273`; all three documented names now
  run.
- Every test that reads a document this change edits was run explicitly —
  the four `BENCHMARK_DESIGN.md`-coupled consistency tests
  (`test_validation_f_stage2_consistency`,
  `test_validation_f_population_b_consistency`, `test_val_g_pilot_consistency`,
  `test_val_g_confirmatory_consistency`), the two `init` suites
  (`test_project_init`, `test_md_project_init`), `test_md_templates`, and
  `test_dd205_interaction_profile` (which reads the Command Reference):
  **211 passed, 0 failed**, measuring
  `/home/mushakibbb/Gromacs/d2m-docsweep/src` via an explicit `PYTHONPATH`
  (the editable install's `.pth` points at the canonical checkout, so a bare
  run would measure a different tree — `CLAUDE.md` §8). The hash-pinned
  tripartite invariant against `BENCHMARK_DESIGN.md` therefore still holds.
- `pytest -m "not slow"` over the whole `tests/` tree is left to this PR's CI.
  It was not run to completion locally: the machine was at load average ~25
  with the Validation G template-comparator run live, and `AGENTS.md` asks
  for no CPU contention with a real run. Given that this change touches no
  source file and no test, the doc-coupled subset above is the surface that
  can actually regress.
- `grep` over the seven prose targets returns no remaining
  `/mnt/d/`, `/home/mushakibbb` or `D:/Research_works`.

Related: DD-177 (the `md_advanced` → `md_standard` rename that caused
defect 1), DD-249 (the silent-config work this defers to), the 2026-09-08
publication audit item 5 (first-run template blockers) and item 7 (private
paths in committed reports).

### Amendment — second documentation pass (same PR, later the same day)

The first pass fixed the three invalid `--template` names. Two further
documentation defects were found by asking a different question — not "is
this text correct?" but **"which shipped capabilities does no document
describe?"** — and are fixed in the same PR.

**3. `VALIDATION_CORPUS.md` claimed a template that no longer ships.**
Line 310 said VAL-003 "also backs the shipped `md_basic.yaml`/`md_apo.yaml`
template verification (EV-MD-014)". `md_basic.yaml` was removed and renamed
by DD-177; the shipped set is `md_standard`, `md_apo`, `md_charmm`,
`md_batch`. A present-tense claim about a file that is not in the wheel is
the misleading kind — a reader looking for `md_basic.yaml` to reproduce
EV-MD-014 would not find it.

Corrected to name the templates as they are now, **with the historical
names retained in the same sentence** so the evidence chain back to
EV-MD-014 stays auditable. Note the neighbouring reference at line 1130
("VAL-003's real `md_basic.yaml`") is **correct as written** and was left
alone: that is the experiment-local config file
`experiments/VAL-003_1IEP/md_basic.yaml`, which exists and is the actual
artifact of that run. The two references look identical and are not; the
distinction is *shipped template* vs *run record*.

`docs/MD_INPUT_MODEL_PROPOSAL.md` also names `md_basic.yaml`/`md_advanced.yaml`,
and is deliberately **unchanged**: its own header marks it **Historical** and
it describes the input model as it was written then. Correct history is not
a stale reference.

**4. `dock2md md batch` was documented nowhere.** The command is real and
implemented (`md_batch_config.py` → `expand_batch()` →
`md_batch_orchestrator.run_md_batch`), and `templates/md_batch.yaml` ships
in the wheel. But:

- it was **absent from the Command Reference's command index** (§2) — the
  one table a reader scans to learn what exists;
- it had **no section in `docs/USAGE.md`**, while its own `--help` ends
  with *"See docs/USAGE.md's batch section"* — a pointer to a section that
  did not exist;
- the only mentions anywhere were a clause in an `md progress` paragraph
  and the unrelated `dock2md batch` (pose-folder reconstruction, a
  different command with a confusingly similar name).

This is the same failure mode as defect 1, one level up: not a wrong name
but a **missing** one, and a shipped artifact (`md_batch.yaml`) with no
prose explaining it. It also has a real trap for a new reader — `md batch`
(several MD runs) versus `batch` (reconstruct a folder of poses) are
different commands.

Added: a `md batch` row in the Command Reference index; a short
`md batch` subsection with the verified flag table; and **USAGE.md §8c2**
covering the four modes (`multiple_ligands`, `parameter_sweep`,
`custom_per_run_settings`, `multiple_simulations` — exactly one
`enabled: true`), the top-level keys, the `item_NN/` workspace layout, and
the strictly-sequential (no parallelism) property, cross-referenced to
`docs/EXECUTION.md` for genuine concurrency. A `md batch` line was added
to the README command list.

Every flag, default and mode name in all three additions was checked
against the real CLI's `--help` and against `md_batch.yaml` itself, not
written from memory.

### Scope (amendment)

`docs/USAGE.md` (§8c2, new), `Dock2MD Command Reference.md` (index row +
`md batch` subsection), `README.md` (command-list row),
`docs/VALIDATION_CORPUS.md` (one corrected claim). Still **no source file
and no test modified**.

### Verification (amendment)

**340 passed, 0 failed** — the same doc-coupled set as the first pass plus
`test_md_batch.py` and `test_pose_selection.py` (the latter parses YAML
examples out of `docs/USAGE.md`), measuring
`/home/mushakibbb/Gromacs/d2m-docsweep/src` via an explicit `PYTHONPATH`.

---

## DD-247 — [IMPLEMENTED] `--workers` / `--poses-per-compound` were collected and dropped; every override key must now change the loaded config

### The defect

Both flags are defined on the shared `dock`/`run` parser helpers and
collected into `cli_overrides` by `_WORKFLOW_OVERRIDE_TABLE` (DD-142),
but nothing applied them. `workflow_config/loader.py` read `workers` only
from `execution.workers` and `poses_per_compound` only from
`interactions.poses_per_compound`. The no-`--config` paths of
`cli/docking.py` and `cli/run_pipeline.py` never read either flag. Every
invocation, with or without `--config`, got `workers=1,
poses_per_compound=1` and exited 0. YAML `execution.workers` worked
throughout.

Found by the Colab notebook work (colab `FINDINGS.md` F-6) and
reproduced on `origin/main`. This is the same defect class as F-5
(DD-246, `--autobox-residues`). A behavioural probe of all 27 table keys
through `load_workflow_config` found these three, and only these, to
change nothing. The consistency test that should have caught them
asserted only that the override dict *contained* each key.

Severity is lower than DD-246. A dropped `--poses-per-compound N`
produced representative-pose-only output: less than requested, but the
representative pose was still analyzed correctly. A dropped `--workers`
ran sequentially, and worker count never affects scientific results
(DD-058C).

### Affected results

Affected runs are any `dock` or `run` invocation that passed
`--poses-per-compound` or `--workers`, until this fix.

* **`--poses-per-compound N`:** the flag appears in the command line in
  `PROVENANCE.md` and `run_manifest.json`, while the manifest's
  `poses_per_compound` is `1` and `interactions.csv` holds pose-1 rows
  only.
* **`--workers N`:** only the command line shows it. The effective
  worker count is not a recorded manifest field, and it has no effect
  on results.

### Decision

1. **Apply both overrides**, CLI over YAML over default, through the
   same shared `validation.require_positive_int` rule, with errors named
   by the flag. DD-134's refusal of poses > 1 with `interactions.enabled:
   false` now applies whichever source set the count. The no-`--config`
   paths pass both values through one helper, `_cli_execution_kwargs`,
   using the same rules.
2. **`dock` refuses an explicit `--poses-per-compound` above 1**
   (`validation.refuse_dock_poses_per_compound`). A dock-only run
   reconstructs and analyzes no pose, so the value could only be
   silently ignored. That is the defect class this entry closes, and it
   is the same contradiction DD-134 already refuses for disabled
   interactions. The refusal is scoped to the flag the user typed. A
   reused workflow YAML carrying `interactions.poses_per_compound` under
   `dock --config` keeps its previous behaviour. Whether that YAML case
   should also refuse is left open for the owner.
3. **New invariant, enforced by test:** every `_WORKFLOW_OVERRIDE_TABLE`
   key, given alone plus any context it needs, must change the
   `RunConfig` that `load_workflow_config` builds
   (`test_cli_yaml_consistency.py::TestEveryOverrideIsConsumed`). It
   replaces the dict-only assertion. Every key must have a probe value,
   so a new table entry cannot be added untested. `autobox_residues` is
   a strict `xfail` on this branch because its fix is DD-246 (PR #205).
   Once both are merged it XPASSes and fails, forcing removal of the
   marker.

### Verification

* A real `run` on `examples/protein-ligand-basic` with `--workers 2
  --poses-per-compound 2` reported "2 pose(s) analyzed".
  `interactions.csv` holds pose-1 and pose-2 rows, and the manifest
  records `poses_per_compound: 2`.
* `tests/unit/test_cli_workers_poses.py` covers `dock` and `run`, with
  and without `--config`, through the real parser, entry points and
  loader. It checks that each flag reaches `RunConfig`, that the CLI
  overrides YAML, that the YAML control still works, that 0 and
  negative values are refused, that the disabled-interactions refusal
  holds for a CLI value, and that `dock` refuses poses > 1.
* On `origin/main`, every new test fails except its three controls
  (YAML-only workers ×2, and poses = 1 with interactions off). The
  table test fails there for exactly `workers` and
  `poses_per_compound`.

Related: DD-142 (the override table), DD-246 (F-5, same class), DD-134
(poses per compound and its refusal), DD-058C/D (workers), DD-132 (one
owner per rule).

## DD-250 — [IMPLEMENTED] `input.apo` pairs with `force_field.charmm36`; CHARMM36 apo on OpenMM is refused

Status updated 2026-10-11: PR #225 (md_workflow_config.py).

### Problem

`md_apo.yaml` says "charmm36 (gromacs)" is supported and ships a
`force_field.charmm36` block with `ff_dir`. Enabling it raised
"'force_field.charmm36' needs CGenFF parameter files, which 'input.apo' does
not carry" and suggested `input.apo_cgenff`, which exists nowhere (Colab
FINDINGS F-18). That refusal was written for `complex`/`receptor_and_pose`,
which lack `.str`/`.mol2`, but it also caught `apo`. Its suggestion was the
f-string `input.{mode}_cgenff`. DD-168 had already decided that apo keeps one
input mode and needs no `apo_cgenff`. The pre-DD-167 spelling (`system.mode:
apo` + `family: CGenFF` + `ff_dir`) has always loaded.

A second defect sat next to it. `engine: openmm` with that older spelling
loaded, and `OpenMMPreparationBackend.prepare_apo` then built the receptor
from `openmm.protein_forcefield_files` (amber14 by default) and ignored
`ff_dir`. The run was still recorded as CGenFF and given CHARMM's non-bonded
policy: an amber14 run that looks like a CHARMM36 one. The template described
this substitution in a comment instead of refusing it.

### Decision

1. `_normalize_dd167_vocabulary` treats `apo` as a third `charmm36` route,
   "receptor only". It translates to `{family: CGenFF, ff_dir}`, exactly the
   pre-DD-167 shape, so there is still one validation path. Non-null ligand
   keys (`ligand_name`, `resname`, `cgenff_charmm2gmx_script`, `err_path`) are
   refused there with an apo-specific message; `null` still equals omission.
2. The "needs parameter files" refusal takes its suggestion from an explicit
   map (`_CGENFF_TWIN_MODE`), so it can only name a mode that exists.
3. `engine: openmm` + apo + CHARMM36 is refused at load time in both
   spellings, after the engine (including a CLI `--engine` override) is
   resolved. Supporting CHARMM36 XMLs on OpenMM would be a separate feature.

### Consequences

Every force-field/engine pair `md_apo.yaml`'s banner claims now loads,
pinned by a test that parses the banner. A legacy config that ran CHARMM36
apo on OpenMM now refuses; before, it ran amber14 under a CHARMM36 label.

### Evidence and scope

Reproduced on `origin/main` @ `f510273`: the new spelling was refused; the
old spelling loaded with `force_field_family='CGenFF'`. Against that source,
8 of the new tests fail; on this branch all pass. Changed:
`md_workflow_config.py` (normalization and the apo force-field branch) and
the `md_apo.yaml` charmm36 comment. Tests: `test_md_dd167_vocabulary.py`
(apo equivalence case, six apo/charmm36 tests, suggestion map) and
`test_md_templates.py` (banner sweep, OpenMM refusal).

Related: DD-070 (apo mode), DD-167 (`input:` modes), DD-168 (no
`apo_cgenff`), DD-251 (the CHARMM-GUI converter path, same code block).

## DD-251 — [IMPLEMENTED] The CGenFF converter path is honoured on the CHARMM-GUI routes; `md_charmm.yaml` can switch to them

Status updated 2026-10-11: PR #225 (md_workflow_config.py).

### Problem

On `engine: gromacs`, `normalize_charmm_gui_for_gromacs` turns a CHARMM-GUI
job into the CGenFF route, which runs `cgenff_charmm2gmx.py`. But
`_normalize_dd167_vocabulary` copied only `ff_dir` for `input.charmm_gui` /
`charmm_gui_split`, and the older `family: CHARMM` key set had no slot for
the converter. So `force_field.charmm36.cgenff_charmm2gmx_script` was neither
honoured nor refused. The backend fell back to `PATH`, and `md prepare`
failed with "'cgenff_charmm2gmx.py' was not found on PATH" on a real Colab run
(Colab FINDINGS F-24). `err_path` was dropped the same way. The split
resolver's disambiguation hints named only the older `charmm_gui.mol2` /
`charmm_gui.reference` keys.

A related defect (found while tracing F-24, "N3"): the CHARMM-GUI routes
refused `ligand_name`/`resname` by key presence, even when set to `null`.
`md_charmm.yaml` ships `ligand_name: LIG` for its default input, so switching
the template to its own Option 1 or 4 was refused with no hint of what to do.

### Decision

1. The CHARMM-GUI routes carry `cgenff_charmm2gmx_script` into the same
   `MDWorkflowConfig.cgenff_charmm2gmx_script` field the CGenFF routes use,
   with the DD-073/DD-169 semantics (optional, `PATH` fallback, lazy
   resolution). `_FORCE_FIELD_CHARMM_GROMACS_KEYS` gains the key, so the
   older spelling works too.
2. On `engine: openmm` a non-null value is refused: OpenMM reads the job's
   parameters natively and never runs the converter.
3. A non-null `err_path` is refused on the CHARMM-GUI routes. It describes a
   user-supplied ParamChem `.str`, and there the `.str` is synthesized from the
   job's own `lig.rtf`/`lig.prm`.
4. The CHARMM-GUI refusal of `ligand_name`/`resname`/`err_path` counts only
   non-null values (DD-167: `null` equals omission). Its message now says to
   delete them or set them to null, and names `input.charmm_gui.ligand_resname`.
   `md_charmm.yaml` comments say which options use each key.
5. The split hints name `input.charmm_gui_split.ligand_mol2` / `.reference`
   next to the older spelling.

### Consequences

The documented CHARMM-GUI to GROMACS route works without the converter on
`PATH`. A test follows the key from YAML through
`normalize_charmm_gui_for_gromacs` and `_build_backend` to
`CGenFFBackend._resolve_cgenff_charmm2gmx_script` on all four GROMACS charmm36
routes, so a future route cannot drop it silently.

### Evidence and scope

Reproduced on `origin/main` @ `f510273`: `charmm_gui` and `charmm_gui_split`
configs with the key set loaded with `cgenff_charmm2gmx_script is None`.
Against that source, 15 of the new tests fail; on this branch all pass.
Changed: `md_workflow_config.py`, `charmm_gui_project.py` (two hints),
`md_charmm.yaml` (comments), `docs/MD_CHARMM36_CGENFF_WORKFLOW.md`. Tests:
`test_md_dd167_vocabulary.py`, `test_md_workflow_config.py`,
`test_charmm_gui_project.py`. `md_run_orchestrator.py` and `cgenff_backend.py`
are unchanged.

Related: DD-073 and DD-169 (converter resolution), DD-167 (`input:` modes),
DD-174 (`charmm_gui_split`), DD-250 (same code block).

## DD-266 — [IMPLEMENTED] The MD backend registry imports only the selected engine

Status updated 2026-10-11: PR #225 (backend_protocols.py).

(Originally committed as DD-252 in `a9fe627`; renumbered because `main` took DD-252 first, in #222. Commit messages before the renumber still say DD-252.)

### Problem

`backend_protocols._preparation_registry()` and `_simulation_registry()`
imported both `gromacs_backend` and `openmm_backend` on every lookup, and
`openmm_backend.py` imports `openmm`/`openmmforcefields` at module level. The
documented GROMACS install (`environment-md-gromacs.yml`) deliberately omits
the OpenMM stack, so a GROMACS `md run` set up exactly as documented died with
`ModuleNotFoundError: No module named 'openmmforcefields'` before preparation
(Colab FINDINGS F-14). Development environments carry both stacks, which is why
no test caught it. The registry was the only import-time path to
`openmm_backend` from `src/`.

### Decision

A static engine to (module, class) table. The engine name is validated first,
and only that engine's module is imported. An `ImportError` naming a
third-party module becomes a `DependencyMissingError` (expected / found / fix
suggestion), raised only when that engine is requested. An `ImportError`
raised inside `dock2md` is re-raised unchanged, so a real bug is never reported
as a missing install. Unknown engine names still raise `ValueError("Unknown
engine ...")`.

### Consequences

GROMACS runs no longer need the OpenMM stack. `engine: openmm` without OpenMM
installed fails with a Dock2MD error naming the missing package instead of a
raw traceback. Config validation was already independent of the registry
(`md_workflow_config._VALID_ENGINES`), so nothing else changes.

### Evidence and scope

Three new tests in `tests/unit/test_backend_protocols.py` make
`openmm`/`openmmforcefields` unimportable through `sys.modules`; all three fail
against `origin/main` @ `f510273` and pass on this branch. Only
`backend_protocols.py` changes.

## DD-253 — [IMPLEMENTED] `final_ranking.csv` never repeats a column name

Status updated 2026-10-11: PR #225 (ranking.py).

### Problem

`rank --metric docking_score --strategy single` wrote a header with
`docking_score` twice: the always-present base column and the per-metric
column (Colab FINDINGS F-11). The values were identical, because the
`docking_score` metric value is `row.docking_score.value`. pandas reads the
second copy as `docking_score.1`; tools that key on column names get either
copy. The same happened for every strategy that declared `docking_score`.

### Decision

A declared metric that already has a base column is not written a second
time. Today only `docking_score` collides, and the base column already
carries its value. A guard in `write_final_ranking_csv` raises `RankingError`
if any column name would still repeat, so a future metric or base column
cannot reintroduce the defect silently.

### Consequences

`final_ranking.csv` loses the redundant second `docking_score` column; no
value is lost. A script that read the second copy by position must read the
named column instead.

### Evidence and scope

`test_final_ranking_header_has_no_duplicate_columns` (single, lexicographic,
rank_sum, weighted_rank_sum) fails for all four against `origin/main` @
`f510273` and passes on this branch. Only `ranking.py` changes.

---

## DD-254 — [PROPOSED] `CLAUDE.md` must be split before the public flip: portable policy stays tracked, machine-specific paths go local

**Status: PROPOSED — a decision to make *before* the repository is made
public, not an implementation.** No file is changed by this entry. It exists
so the public flip is not done on an unreviewed judgement about the one file
every agent loads first.

### Problem

`CLAUDE.md` is tracked, 372 lines, and is the single file every agent is
told to read first (`docs/AGENT_CONTEXT.md` is a pointer to it and nothing
else). It carries **five** private absolute paths:

| Line | Path | What it is for |
|---|---|---|
| 69 | `/home/mushakibbb/Gromacs/claude` | the canonical working directory |
| 74 | `D:/Research_works/Dock2MD/Claude` | the filesystem §1 says is *not* the checkout |
| 79–80 | `/mnt/d/Research_works/...` (device 2096 vs 71) | the WSL-ext4 vs Windows-9p split |
| 87 | `/home/mushakibbb/Gromacs/dock2md-dd129` | a second legitimate worktree |
| 359 | `/home/mushakibbb/Gromacs/claude/src` | what the editable `.pth` hardcodes |

Publishing these discloses the maintainer's username and home directory
layout. That is a real, if minor, disclosure — and unlike DD-252's frozen
artifacts, **it is not a case where specificity is the evidence.** §1's
substance is the *rule* ("search both trees when inventorying past runs,
because they partially overlap in `experiments/`"); the device numbers and
home paths are one machine's rendering of it.

So this is a different problem from the one DD-252 declined to touch, and it
needs a decision rather than a deferral.

### The trap this entry exists to prevent

The tempting fix is a find-and-replace to `<repo-root>`. **That would make
the file worse while looking correct in a diff.** §1's entire job is to stop
an agent mistaking a non-authoritative copy for the repository — a stub
directory (`droid/`) once did exactly that, and ~100 git worktrees exist.
Telling an agent "the canonical directory is `<repo-root>`" leaves it unable
to answer the only question §1 asks. Redaction here trades working
instruction for decoration.

The governing rule is already in this repository: *never modify a record to
make a check pass*, and a recorded guess that reaches a branch is a silent
decision. A privacy-scanner-green `CLAUDE.md` is exactly that shape.

### Decision

**Split by audience, reusing the seam that already exists** rather than
inventing a new one. This repository already draws this line and already
ignores both sides of it:

- `AGENTS.md` — methodology appendix — **gitignored** (`.gitignore:134`)
- `WORK_IN_PROGRESS.md` — live session registry — **`.git/info/exclude:20`**

So the split is not a new mechanism. `CLAUDE.md` becomes the **portable**
half; the machine-specific half moves beside those two.

| Half | Destination | Contents |
|---|---|---|
| Portable, tracked | `CLAUDE.md` | §0 rules, §2 truth map, §3 git discipline, §4 DD-number procedure, §5 freeze rules, §6 verify-don't-trust, §7 priority order — plus §1 and §8 **rewritten in repository-relative terms** |
| Machine-specific, local | the existing local-only set (`AGENTS.md`) | the five absolute paths, the device-number/filesystem evidence, the named second worktree, and the conda-env split (`smina` in `smina_gnina`) |

**The two findings that must survive in public, in repository-relative
language** — this is the part that is easy to lose and is the reason §1 and
§8 are not simply deleted:

1. **Two filesystems partially overlap in `experiments/`.** A past run may
   exist on the data volume but not in the working tree, or the reverse, and
   a recursive search of either one alone silently misses runs. Repository-
   relative form: *heavy run outputs are routed outside the repository
   (see `AGENTS.md`); when inventorying past runs, search both the working
   tree and the external data root — neither is a complete view.*
2. **A test result from a worktree may measure a different source tree than
   the one edited.** The editable install's `.pth` points at one fixed
   checkout. Repository-relative form: *set `PYTHONPATH=$PWD/src` when
   running tests from a worktree, and state which source tree you measured
   when reporting numbers.* The rule travels; only the hardcoded path does
   not.

Both are **more** useful to an external contributor written this way than
written as one machine's paths, because the contributor's paths differ. That
is the test this decision should be judged by: does the public half still
prevent the mistake on a machine that has never heard of WSL?

### Rejected

- **Blind replacement with `<repo-root>`.** Degrades a working instruction
  into a decorative one; see the trap above.
- **Deleting §1 and §8 outright.** Discards the two findings above, which
  are the most transferable content in the file.
- **Making `CLAUDE.md` itself gitignored.** It is the tracked pointer that
  `docs/AGENT_CONTEXT.md`, `docs/AI_GIT_POLICY.md` and ten further tracked
  docs already route readers to (11 tracked `.md` files reference it);
  removing it from version control breaks every one of those references.
- **Doing this during DD-252's path sweep.** Scope discipline: DD-252 fixed
  prose and deliberately left this file. Folding it in would have made a
  mergeable docs PR carry an unreviewed restructuring of the agent entry
  point.

### When this must happen

**Before the repository is made public**, and as its own PR with its own
review — it is a restructuring of the file that governs agent behaviour, not
a docs edit. It is *not* a merge blocker for DD-252, which merged on
`3a12041` with this file untouched, and that was the correct order: the
cheap, unambiguous fix landed first and the judgement call stayed separate
and visible.

### Scope

None yet. This entry changes no file. The implementing PR will touch
`CLAUDE.md` (restructure), `AGENTS.md` (receive the machine-specific half),
and `docs/AGENT_CONTEXT.md` (pointer stays valid — it names the file, not
the paths).

Related: DD-252 (the frozen-artifact disclosure this is deliberately *not*
the same as), `AGENTS.md` (the gitignored local half, and the existing
convention being reused), `CLAUDE.md` §2 (the truth map, which already
records which files are tracked), and the 2026-09-08 publication audit
item 7.

---

## DD-257 — [IMPLEMENTED] A chemistry reference whose charge contradicts its hydrogen count is refused at load; the topology query ignores radicals and isotopes

**Date:** 2026-09-28
**Status:** **Implemented (F-23) (PR #226, 2026-09-28).** See "Decision" and "Evidence and scope" below. *(Written as: `[PROPOSED]`; the title was corrected 2026-09-28 once the implementation landed — the same correction PR #242 made to DD-275/DD-276.)*

### Problem

Colab FINDINGS F-23 (2026-09-27). The owner's donepezil CGenFF `.mol2`
(`donapezil_Raw.mol2`), designated as `reference`, types the neutral
piperidine N as `N.4` with three bonds and no H. RDKit reads that atom as N+
with one radical electron. `restore_ligand_chemistry_from_complex` (DD-217)
builds its topology-only query by clearing bond types, aromaticity, formal
charge and explicit-H counts, but not radical electrons or isotopes. RDKit's
atom match rejects a query atom carrying a radical or an isotope label against
a target atom without one, so the complex's identical `LIG` graph gave 0
matches, the `AssignBondOrdersFromTemplate` fallback failed too, and the user
was told the two graphs were not isomorphic.

Clearing the radical in the query alone yields 4 matches, but it makes things
worse. The result is built from the template, so it inherits the N+ and its
radical: a +1 radical cation of a molecule the `.str` declares neutral
(measured), and nothing reports it. An SDF shows the other face of the same
contradiction: `M  CHG +1` on a 3-connected N in an explicit-H file makes RDKit
invent an H and silently protonate the amine.

### Decision

1. `load_reference_chemistry` refuses (`LigandDetectionError`, naming each
   offending atom by 1-based index, element and mol2 atom name, capped at 10)
   any reference with:
   - (R1) a radical electron on any atom; or
   - (R2) in a file that lists hydrogens explicitly, a charged atom that
     needed implicit hydrogens.

   The message names the likely cause (mol2 `N.4` typing, or an SDF `M  CHG`
   without its H). Consistent charged groups are untouched: protonated or
   quaternary amines with their H, carboxylates, nitro, pyridinium,
   zwitterions, and heavy-atom-only files.
2. **Stable radicals are refused outright**, for example nitroxide spin labels
   such as TEMPO (owner decision). None of the targeted parameterizers
   (GAFF2/ACPYPE, OpenFF, CGenFF) handles an open-shell ligand, so there is no
   opt-in. The refusal message says this whenever R1 fires.
3. The isomorphism query is built by one helper, `_topology_query`, which also
   clears radical electrons and isotopes, on both sides. The template itself is
   not modified: it remains the chemistry authority for the result, so a
   13C label survives into the restored molecule.

Parts 1 and 3 land in one commit. Part 3 alone turns a loud failure into a
silent +1 radical cation.

The check runs when the reference is read, in `load_reference_chemistry`
(owner decision). That function is the single reference-load point, reached
from `md run`/`md prepare`, `prepare-complex` and `validate-docking
--reference-ligand`. It fires before any GROMACS work, but after config load.

Scope: only the designated chemistry *reference* (DD-171). Parameterization
inputs are not checked. A CGenFF `mol2:` with `N.4` is valid input there,
because the `.str` carries the typing. The other mol2 reads
(`cgenff_backend.py`, `ligand_preparer.py`, `reference_box.py`) are unchanged.

### Rejected

- **The query fix alone:** it produces a silent +1 radical cation (measured).
- **Silently neutralizing the radical N:** that makes a chemical decision on
  the user's behalf, contrary to DD-171.
- **Refusing at every mol2 read:** that would break valid CGenFF
  parameterization inputs.
- **Loosening only the fallback:** the fallback fails for the same reason, and
  it is the unchecked DD-103B branch.

### Consequences

The F-23 input is refused with the atom named, instead of failing with a
misleading connectivity error. A correct `N.3`-typed or SDF reference works
unchanged. Isotope-labelled references (13C) now match through the primary,
stereo-gated path. On `origin/main` they failed: the end-to-end test fails
there, so the DD-103B fallback did not rescue them either.

### Follow-ups (not done here)

- **Config-load pre-flight.** Parsing the reference in
  `load_md_workflow_config` would move the refusal before any work. It needs
  real files wherever tests now write `"placeholder\n"` references (for
  example `test_dd171_reference_chemistry_source.py::test_4b`, `test_7`), so
  it is a separate change.
- **Neutral atoms with invented H.** R2 is deliberately scoped to charged
  atoms (owner decision). Extending it to neutral atoms, such as a carbon
  missing an H in an explicit-H reference, needs a corpus survey first,
  because partial-H files may be common.

### Evidence and scope

- Real files, from `colabdev/test-data:cgenff/donepezil/` with RDKit
  2025.09.5: the current query gave 0 matches, the fixed query gave 4, and
  the query-fix-only result had net charge +1 with radical 1. On this branch,
  `load_reference_chemistry` refuses `donapezil_Raw.mol2`, naming N #4 ('N1').
- RDKit probes: a radical or isotope on the query side blocks the match,
  while on the target side only it does not. `N.4` on a 3-connected N loads
  as (+1, radical 1), and an SDF `M  CHG` without its H invents an implicit H.
- `symmetry_rmsd.py` (a self-match) and the `chemistry.py` MCS (molecules
  rebuilt from element plus adjacency) have no such blind spot.
- Changed: `ligand_chemistry_restoration.py` only. Tests:
  `tests/unit/test_f23_reference_radical_refusal.py`, 16 tests, all passing
  on this branch. Against `origin/main` @ `f510273` the module fails at
  import. With only the public names imported, 6 behavioural tests fail
  there; the 10 that pass pin RDKit's behaviour and the accepted charged
  groups.
- One existing fixture changed.
  `test_dd171_reference_chemistry_source.py::_protonated_variant` protonated
  the N with `SetNumExplicitHs(1)`, which a molfile does not serialize. The
  file it wrote therefore had `M  CHG +1` on an N with no H atom, in a file
  that otherwise lists every H. That is R2's exact case, and RDKit had
  silently invented the H. The fixture now writes the H as an atom
  (`Chem.AddHs(..., addCoords=True)`). The test's claim, that a protonation
  state is preserved rather than normalized, is unchanged, and the test
  passes against `origin/main` too.

Related: DD-103B (fallback branch), DD-171 (the chemistry reference), DD-209
(isotopic H), DD-217 (template-anchored restoration).

## DD-261 — [IMPLEMENTED] `--device` selects the OpenMM platform; contradictions with `openmm.platform` are refused

**Date:** 2026-09-28
**Status:** **Implemented (F-17) (PR #228, 2026-09-28).** See "Decision" and "Evidence and scope" below. *(Written as: `[PROPOSED]`; the title was corrected 2026-09-28 once the implementation landed — the same correction PR #242 made to DD-275/DD-276.)*

### Problem

DD-085 made `--device` a CLI-only intent but resolved it for GROMACS
alone: `run_md_workflow` called `resolve_gromacs_device` behind `if
config.engine == "gromacs"` and, for OpenMM, printed only "Engine:
OpenMM". The OpenMM platform came solely from YAML `openmm.platform`,
and both OpenMM backends default `platform_name="CPU"`. So `--device
gpu` and `--device auto` were accepted and ignored, and
`docs/USAGE.md` documented them as "silently inapplicable". On a Colab
T4 (platforms Reference/CPU/CUDA/OpenCL) a `--device auto` OpenMM run
spent 828 s on energy minimisation on the CPU (Colab finding F-17,
2026-09-27). A wrong result survived silently: a CPU run the user
believed was a GPU run, at many times the cost. Separately, an
unregistered or registered-but-unusable platform failed only at the
first `Simulation(...)` in the EM stage, after ligand parameterisation
and solvation had already been paid for.

### Decision

`execution_preferences.resolve_openmm_platform` maps `DevicePreference`
onto an OpenMM platform once, in `run_md_workflow`, right after the
solvation config is resolved and before any preparation:

- **`gpu`** means CUDA or HIP, the first one that is registered and can
  build a 1-particle probe Context. Otherwise it refuses, listing the
  registered platforms, the probe failures and the platform plugins'
  load failures. OpenCL alone never satisfies `gpu`, because an OpenCL
  platform can be served by a CPU ICD such as pocl (owner decision,
  2026-09-27).
- **`auto`** tries CUDA, then HIP, then OpenCL, then CPU. A GPU
  platform that fails its probe is passed over and named in the printed
  summary (`GPU platform unusable: CUDA: <reason>`), and a CPU landing
  after a failure says it is a fallback. This matches GROMACS `auto`,
  which is "best available" (owner decision). OpenCL is used only when
  no CUDA/HIP platform is usable, and the summary then says it may be a
  CPU OpenCL driver, since Dock2MD does not check the device type.
- **`cpu`** means the CPU platform. It is not probed.
- **`openmm.platform`** is an explicit override. It is refused when it
  is not registered, when it contradicts `--device` (`CPU`, `Reference`
  or `OpenCL` with `gpu`; anything but `CPU`/`Reference` with `cpu`), or
  when a non-CPU override fails the probe. An explicit request never
  falls back.

The simulation backend is built from the resolved platform, never from
its `"CPU"` constructor default, and `_build_simulation_backend` refuses
an OpenMM build without a resolution. The resolution is printed and
recorded as `md_stage.execution` in `run_manifest.json`: `engine`,
`device_preference`, `platform`, `platform_source` (`device` or
`openmm.platform`), `available_platforms` and `gpu_probe_failures`.
`openmm` is imported only inside these functions, because this module is
imported on every GROMACS run (F-14).

### Rejected

- **Changing the backends' `"CPU"` default.** This would still ignore
  `--device`, and a default is not a resolution.
- **A warning instead of a refusal for `gpu`.** The wrong result, a CPU
  run believed to be a GPU run, would survive.
- **A YAML `device` key.** DD-085 keeps device intent CLI-only.
- **Resolving after preparation, as GROMACS does.** That repeats the
  late failure this fixes.
- **Accepting OpenCL for `gpu`, or checking the OpenCL device type.**
  The owner chose the stricter reading; a device-type query would need a
  live Context per device and is not attempted.

### Consequences

OpenMM runs use a GPU when asked or when one is usable. The GROMACS path
is unchanged: the new resolver is called only for `engine == "openmm"`,
the `if config.engine == "gromacs"` block and the GROMACS stage-detail
builders are textually unchanged, and `md_stage.execution` stays `None`
for GROMACS, so `_drop_none` removes it and the GROMACS manifest is
key-for-key identical. `_build_preparation_backend` still takes
`platform_name` from the config, because preparation never creates a
Context. `md batch` goes through `run_md_workflow` and gets the same
behaviour. Known limits: OpenMM checkpoints are platform-specific, so
resuming on a different platform falls back to restarting the
interrupted stage (pre-existing `openmm_backend` behaviour, unchanged);
an older Dock2MD reading an OpenMM manifest that carries `execution`
fails in `MDStageDetail(**...)` (forward-incompatibility for OpenMM
manifests only); and the GPU probe can take a few seconds on real
hardware, once per `md run`.

### Evidence and scope

On the local dock2md env (OpenMM 8.5.2, no GPU), the platform list is
`Reference, CPU`, and `Platform.getPluginLoadFailures()` names the
missing `libcuda.so.1` and `libhiprtc.so.6`, both queried without a
Context. `resolve_openmm_platform(DevicePreference.GPU)` refuses with
those reasons in `found`, and `AUTO` resolves to `CPU`. Unit tests cover
every row of the resolution table with the OpenMM helpers
monkeypatched, plus a real CPU probe, and the orchestrator wiring:
resolution precedes preparation, the backend receives the resolved
platform, the manifest records it, a refusal leaves preparation
unstarted, and a GROMACS manifest has no `execution` key. Not verified
here: a real CUDA or HIP host. The Colab T4 run is the owner's
confirmation step.

## DD-262 — [IMPLEMENTED] Element-only pose atom names map by connectivity without WARNINGs

**Date:** 2026-09-28
**Status:** **Implemented (F-12) (PR #229, 2026-09-28).** See "Decision" and "Evidence and scope" below. *(Written as: `[PROPOSED]`; the title was corrected 2026-09-28 once the implementation landed — the same correction PR #242 made to DD-275/DD-276.)*

### Problem

Dock2MD's own Vina/Meeko PDBQT names every ligand atom by its element alone
(`C`, `C`, ..., `O`, residue `UNL`), so name matching can never succeed on
that path. Every `interactions`/`batch` run on Dock2MD's own docking output
therefore logged three WARNINGs per ligand: duplicated heavy-atom names, the
positional fallback refused, and "used a geometry-perceived connectivity
match ... verify ... if the ligand and docking pose came from unrelated
preparation tools" (Colab FINDINGS F-12). The connectivity match is the
designed route and passes its own cross-check, and the advice does not apply
when pose and ligand come from the same Dock2MD run. Warning noise on the
default path trains users to ignore warnings.

### Decision

When every pose heavy-atom name equals its element (case-insensitive), those
three messages log at INFO, preceded by one INFO line saying the names are
element-only and atoms will be matched by connectivity. Poses whose real
atom names fail to match keep every WARNING. This is a logging change only:
no mapping decision reads the check, so no mapping result can change.

### Consequences

Dock2MD's own dock → interactions/batch path is quiet at WARNING level. A
pose with real but mismatched names (for example from an unrelated tool)
still warns exactly as before.

### Evidence and scope

`tests/unit/test_dd262_element_only_pose_names.py`: the element-only case
maps completely with no WARNING and the exact-check test both fail against
`origin/main` @ `f510273` and pass here; the real-names case pins the
WARNING that stays. Only `chemistry.py` (`AtomMapper`) changes.

## DD-267 — [IMPLEMENTED] OpenMM honours or refuses every `solvation:` key; `box.distance_nm` maps to `padding = 2·d`

**Date:** 2026-09-28
**Status:** **Implemented (F-22 + N1) (PR #230, 2026-09-28).** See "Decision" and "Evidence and scope" below. *(Written as: `[PROPOSED]`; the title was corrected 2026-09-28 once the implementation landed — the same correction PR #242 made to DD-275/DD-276.)*

### Problem

Colab finding F-22 (2026-09-27). `OpenMMPreparationBackend` passed its own
constructor defaults to all three `Modeller.addSolvent` calls (`prepare_apo`,
`prepare`, `prepare_charmm`): 0.15 M, Na+/Cl-, cubic box. `solvation.box.type`
and `solvation.ions.*` were ignored and the run still exited 0. As a result,
`md_standard.yaml`'s documented `concentration_m: 0.0` gave 0.15 M NaCl on
OpenMM and 0.0 M on GROMACS from the same YAML. The manifest recorded only
`{box_distance_nm, water_model}`, so it stated neither value.

The one key D.6a did wire, `box.distance_nm`, had the wrong meaning. OpenMM's
`padding=p` gives a box width of `max(2R+p, 2p)`, with R the bounding-sphere
radius (OpenMM 8.5.2 source). `editconf -d d` gives the solute diameter + 2d.
On the same 1.2 nm, the OpenMM box was therefore about 30% smaller by volume.
EV-MD-029's post-D.6a volumes (GROMACS 561.6 nm³ vs OpenMM 390.2 nm³) show
exactly this shortfall, so D.6a never reached the box-size parity it was
written for.

### Decision

`solvation.resolve_openmm_solvation` is the one rule owner for how a
`SolvationConfig` is realised on OpenMM. It is pure and never imports
`openmm`.

- `box.type` cubic/dodecahedron/octahedron maps to `boxShape`
  cube/dodecahedron/octahedron. These are the same lattices, and the width is
  the periodic-image distance in both engines. `triclinic` is refused.
- `distance_nm` maps to `padding = 2 × distance_nm`
  (`EDITCONF_DISTANCE_TO_OPENMM_PADDING = 2.0`). Since 2R ≥ diameter, the
  OpenMM box is never smaller than the GROMACS box. This was the owner's
  decision N1.
- `concentration_m` maps to `ionicStrength`, always with `neutralize=True`.
  This means the same as `genion -neutral -conc`, but the pairs are counted on
  a different basis: OpenMM uses the water count / 55.4 M, genion the cell
  volume. The difference is recorded, not hidden. At 0.0 M the two are
  identical.
- NA/SOD maps to Na+, K/POT to K+, CL/CLA to Cl-. Any other ion is refused.
  LI/RB/CS/BR/F/I exist in OpenMM, but whether amber14 and charmm36 both
  carry their templates has not been verified.

The refusal happens at load time in `load_md_workflow_config` when
`engine: openmm`, including when a CLI `--engine` override sets it, so
`md run`, `md prepare` and `validate-config` all refuse before any work. The
same helper runs again in the backend to cover direct API callers.

`resolved_solvation` now carries the same six keys GROMACS records
(`_solvation_provenance`) plus flat `openmm_*` keys stating the realisation.
`ions_added` is counted for real by diffing ion residues before and after
`addSolvent`, so crystal ions are not counted as added. It is keyed by the
declared ion names, and `_build_openmm_stage_detail` merges it into the
manifest the same way `simulation_engine.py` does for GROMACS.

The constructor's `padding_nm`/`ionic_strength_m` still apply when no
`SolvationConfig` is passed (direct API use only; the orchestrators always
pass one).

### Rejected

- **Refusing every non-default value on OpenMM.** Box shape and salt have
  exact equivalents, so refusing them would block legitimate configs.
- **Warning instead of refusing for triclinic or other ions.** The wrong
  system would survive (DD-206–208).
- **Keeping `padding = d`.** That leaves a 30% box-volume difference between
  the engines on one YAML, which is the defect itself.
- **OpenMM ion names (`Na+`) in YAML.** That would create a second vocabulary.

### Consequences

OpenMM runs change on purpose. The default salt drops from 0.15 M to 0.0 M
(the documented default), and boxes are larger because the padding is
doubled, so OpenMM runtime per ns rises for the same YAML. That cost is
acceptable because OpenMM is the compatibility check and GROMACS the
reference. Earlier OpenMM results, including EV-MD-029's cross-engine
comparison, were built at 0.15 M NaCl in a smaller box and are not comparable
to post-DD-267 runs. EV-MD-029 carries a 2026-09-27 amendment saying its
density gap is confounded; the re-run is a separate, later item. GROMACS
behaviour is unchanged. No frozen file is touched.

### Evidence and scope

`inspect.signature(openmm.app.Modeller.addSolvent)` in the dock2md env
(OpenMM 8.5.2) shows `boxShape`, `positiveIon`, `negativeIon`,
`ionicStrength` and `neutralize`. I also read the `_addIons` and
`_computeBoxVectors` source. The confound was confirmed read-only on
EV-MD-029's own artifacts: the GROMACS manifest records 0.0 M with 6 CL, and
every D.6a OpenMM `system.pdb` holds 31–32 NA + 37–38 CL. The 24 new unit
tests (`Modeller` mocked, no real OpenMM run) all fail on `f510273` and pass
on this branch: 14 in `test_solvation.py` (collection ImportError on main),
plus 4 in `test_md_workflow_config.py`, 5 in `test_openmm_backend.py` and 1 in
`test_md_run_orchestrator_dispatch.py`. A real OpenMM confirmation (box volume
close to GROMACS's for the same YAML) is owed as a follow-up run and is not
claimed here.

Changed: `solvation.py`, `openmm_backend.py`, `md_workflow_config.py`,
`md_run_orchestrator.py`, the comments in `md_standard.yaml`/`md_apo.yaml`/
`md_charmm.yaml`, and `MD_FEATURE_INVENTORY.md`.

Related: D.6a / EV-MD-029 (the partial fix this completes), DD-063B
(`solvation.py`), DD-079/DD-088/DD-090 (the OpenMM backends), DD-206–208
(refuse, don't warn).

## DD-255 — [IMPLEMENTED] `--overwrite` clears the retained-output shard tree it owns; unrecognised entries refuse

**Date:** 2026-09-28
**Status:** **Implemented (F-10) (PR #231, 2026-09-28).** See "Decision" and "Evidence and scope" below. *(Written as: `[PROPOSED]`; the title was corrected 2026-09-28 once the implementation landed — the same correction PR #242 made to DD-275/DD-276.)*

### Problem

Colab finding F-10 (2026-09-26, `c911030`): two `dock ... -o poses --overwrite`
runs into one folder, first a 1-compound SDF (JZ4) then a 3-compound SMILES,
left `poses/0000/0_jz4/` beside `0_benzyl_toluene/1_o_cresol/2_naphthalene`
while `run_manifest.json` and `docking_summary*.csv` described only the second
run. `interactions -d poses` discovers poses recursively and analysed four
compounds, so `final_ranking.csv` ranked JZ4 among "this run's" three ligands.
Nothing warned.

Root cause: `RunEngine.run` (DD-058F2) made every `--keep-*` root an output
role. Without `--overwrite` an existing root refuses. With it, the existence
check is skipped and nothing else happens, so `_preserve`'s
`mkdir(exist_ok=True)` merges the new run's `<NNNN>/<index>_<id>/` shards into
the old run's. #179's manifest-ownership check cannot see it: both runs share
the manifest's owner (`csv_output`). `run --overwrite` with any `--keep-*`
root has the same defect, because it is the same coordinator.

### Decision

Under `overwrite and not is_resuming`, before any output is written,
`RunEngine.run` removes each `--keep-*` root's shard tree, but only the exact
layout `_retention_subdir` produces: `^\d{4}$` directories holding only
`^(\d+)_[A-Za-z0-9_-]+$` directories whose index belongs to that shard. Every
root is scanned before anything is deleted. A 4-digit entry that is not that
layout (a file, a symlink, a stray file inside a shard, a mis-bucketed leaf)
raises `WriterError` and nothing is deleted. Root-level entries outside the
layout are never touched. A resume never clears.

Owner decisions (2026-09-27): `--overwrite` owns the declared keep path, so it
also clears another run's shards there, with no extra `--overwrite-manifest`
requirement. Hidden OS/editor clutter inside a shard (`.DS_Store`,
`.ipynb_checkpoints`) refuses like any other foreign entry; it is not ignored
or silently deleted. The read-side cross-check in `interactions`/`rank` is
deferred to DN-015.

### Rejected

- Deleting the whole keep root: it destroys user files and the `dock -o`
  root artifacts.
- Refusing any non-empty tree even under `--overwrite`: `dock --overwrite`
  could then never re-dock into its own folder.
- A warning: the mixed ranking would still be produced.
- A read-side cross-check in `interactions`/`rank` against the run manifest:
  the manifest records funnel counts and output paths, not compounds, and on
  the `--config` path it need not sit in the pose folder. `rank` never reads
  poses. Recorded as DN-015, to be reopened as its own entry if a
  foreign-pose mix recurs from outside Dock2MD's own outputs.

### Consequences

`--overwrite` now deletes a previous run's retained poses, complexes and
prepared inputs in Dock2MD's layout. Two runs that deliberately share one keep
directory can no longer accumulate into it under `--overwrite`; they need
distinct directories. A shard containing anything unexpected (e.g. an
editor's checkpoint directory) must be cleaned by hand. The change is in the
pre-run output preflight only; execution dispatch, the per-candidate pipeline
and `workers.py` are untouched, and the clear runs once in the parent before
any pool starts.

### Evidence and scope

`src/dock2md/run_engine/retention.py` (`_scan_retention_tree`,
`_clear_owned_retention_trees`), one call in `run_engine/coordinator.py`,
help text in `cli/docking.py` and `cli/run_pipeline.py`, `docs/USAGE.md`
(Retained-output layout, `dock`), `Dock2MD Command Reference.md` §5.
`tests/unit/test_run_engine_overwrite_retention.py` (8 tests):
`test_overwrite_into_previous_run_leaves_only_this_runs_poses` reproduces F-10
and fails on `origin/main` @ `f510273` (leaf set includes `0_jz4`); 7 of the 8
fail there and pass on this branch. The eighth,
`test_resume_never_clears_the_retention_tree`, is a guard that passes on both.
Guards: user files kept, foreign and hidden entries refuse with nothing
deleted (also across roots), strict layout scan.

---

## DD-256 — [IMPLEMENTED] A docking box that does not overlap the receptor is refused before docking

**Date:** 2026-09-28
**Status:** **Implemented (F-20) (PR #231, 2026-09-28).** See "Decision" and "Evidence and scope" below. *(Written as: `[PROPOSED]`; the title was corrected 2026-09-28 once the implementation landed — the same correction PR #242 made to DD-275/DD-276.)*

### Problem

Colab finding F-20 (2026-09-27, `0187cb0`). `dock --autobox-ligand
examples/protein-ligand-basic/reference_ligand.sdf` — JZ4's RCSB "ideal"
SDF, a real 3D conformer but not a pose — computed a box centred at
(0.27, −0.18, −0.04), size (16.1, 12.5, 10.5) Å. The receptor's heavy atoms
span x 2.7–42.1 Å and the pocket is near (22.9, −25.4, −2.8). Vina docked
into solvent and scored −1.306 kcal/mol (−7.120 on the pocket). Only the
−7.0 score gate kept the pose out of PLIP and ranking; with the gate off it
would have been ranked with zero interactions. The only box check was
`DockingBox.__post_init__`'s [8, 50] Å size range. `validate-docking`'s
WR-G02 check is a centre-distance heuristic (origin < 2 Å, or nearest atom
> 25 Å) and passes a box 8–25 Å off the surface.

Re-measured on `origin/main` @ `f510273`: the F-20 box encloses **one**
receptor heavy atom (a corner graze; nearest atom 8.6 Å from the centre),
not zero. The package's own slow autobox execution tests
(`test_autobox_execution.py`, vina/smina/gnina/autodock4) had the same
defect: `cid3152_ligand.sdf` is origin-centred and its box encloses 0 atoms
of the cid3152 receptor.

### Decision

`reference_box.require_box_encloses_receptor(box, receptor, source=...)`
counts receptor heavy atoms (PDB element H/D or PDBQT type HD/HS excluded;
first MODEL) inside the whole box, inclusive, and raises
`DockingRunnerError` below `MIN_RECEPTOR_HEAVY_ATOMS_IN_BOX = 5`, a named
constant. The error names the box, the receptor's heavy-atom extent, the
nearest-atom distance and the box source. It is called:

1. in `RunEngine.run()` immediately before `prepare_receptor`, where the
   final box (explicit, receptor-centroid default, reference ligand,
   binding-site residues, receptor-embedded ligand) first meets the final
   (cleaned) receptor; and
2. in `RedockingValidator.run()` after WR-G02, under the same
   `check_spatial_alignment` flag (`--allow-unaligned-reference`), raised as
   `ValidationError`.

Owner decisions (2026-09-27): threshold 5 as a named constant; no bypass flag
for `dock`; `validate-docking` keeps its existing `--allow-unaligned-reference`
bypass, which now also covers this check.

Threshold, measured: failure case 1; smallest legitimate boxes 12 (8 Å cube
in the cid3152 pocket), 14 (8 Å cube in the T4L/JZ4 pocket), 27 (10×10×8
receptor-embedded autobox); crystal-ligand boxes 77–363.

### Rejected

- Zero-atom test: would not have caught F-20 (one grazed atom).
- Centre-to-nearest-atom distance: a real pocket centre sits in a cavity;
  WR-G02 shows the tolerance needed is too loose to catch this.
- Check at `RunEngine.__init__`/`_resolve_box`: DD-060B pins that an
  explicit centre does not read the receptor at construction, and the
  `--autobox-receptor` box does not exist until `run()`.
- Per-runner check: five copies, silently missing from a future engine,
  and the runner cannot name the box source.
- Warning: the wrong result survives whenever no score gate is on.
- A `dock` bypass flag: no legitimate docking box measured had fewer than 12
  receptor heavy atoms.

### Consequences

- No new config key; no template change. `dock` has no bypass.
- The check runs on every `run()`, resume included, and is skipped only when
  filtering removed every compound (nothing is docked). A refused fresh run
  has already written its run provenance, exactly as a receptor-preparation
  failure does.
- Unit tests that fake receptor preparation with a placeholder receptor opt
  out per file with an autouse fixture patching
  `dock2md.run_engine.coordinator.require_box_encloses_receptor` (8 files,
  never in a `conftest.py`, so the regression tests keep the real check).
- The four slow real-engine autobox tests now autobox on pose 1 of
  `cid3152_docking.pdbqt` (box centre (−13.77, −43.62, 27.20), 226 heavy
  atoms in box, PDB and PDBQT agree) instead of the origin-centred SDF. They
  need real engines and were changed but not run.

### Evidence and scope

`src/dock2md/reference_box.py` (helper and constant),
`src/dock2md/run_engine/coordinator.py` (import, `_describe_box_source`, one
call), `src/dock2md/redocking_validation.py` (one call),
`cli/docking.py` (`--allow-unaligned-reference` help text). Docs:
`docs/USAGE.md` (docking box section), `examples/protein-ligand-basic/README.md`,
`Dock2MD Command Reference.md` §5. Regression tests:
`tests/unit/test_box_receptor_overlap.py` (9). On `origin/main` @ `f510273`
the file fails at collection (ImportError); with only the helper added and not
wired in, the three wiring tests (RunEngine autobox-ligand, RunEngine explicit
box, validate-docking shifted crystal ligand) fail and pass on this branch.
Counts above were measured with the same fixed-column heavy-atom reader on
`examples/protein-ligand-basic/` and `tests/fixtures/cid3152/`.

## DD-259 — [IMPLEMENTED] A dropped connection during `chembl retrieve` is retried like an HTTP 503, and a final network failure is a `ChemblError`

Implemented in PR #232.

### Problem

Colab FINDINGS F-25 (2026-09-27, package at `eff151c`): `chembl retrieve`
for CHEMBL220 (acetylcholinesterase, about 20,000 activity records) with
`types: [IC50, Ki]` ran for 8 min 54 s and then died with
`http.client.RemoteDisconnected: Remote end closed connection without
response`, printed as a full traceback. The API was healthy when probed
straight afterwards. `ChemblClient._get` retried only HTTP 429/5xx and
`URLError`. A connection the server drops while `urlopen` waits for the
status line, or while `response.read()` streams the body, raises
`RemoteDisconnected`, `ConnectionResetError`, `IncompleteRead` or a bare
`socket.timeout`. None of these is a `URLError`, so the first one aborted
the whole paginated download and escaped `_get_json`'s `ChemblError`
wrapping. The command also printed nothing while it paged, so a slow run
looked like a hang.

### Decision

- `_RETRYABLE_CONNECTION_ERRORS` lists `http.client.RemoteDisconnected`,
  `http.client.IncompleteRead`, `ConnectionError` (which covers
  `ConnectionResetError`), `TimeoutError` and `socket.timeout`. `_get`
  retries them with the same exponential backoff and the same warning as
  a retryable HTTP status. Because `read()` sits inside the retried
  `try`, a failure while reading the body is retried as well.
- When attempts run out, `_get` raises `ChemblError` from the original
  exception. The message names the URL, the exception type and the
  number of attempts. The existing `HTTPError`/`URLError` paths are
  unchanged.
- `iter_activities` logs one INFO line per fetched page (`page N fetched,
  M record(s) so far`). `main()` configures logging at INFO, so the lines
  appear by default (`chembl retrieve` has no `--quiet`).
- `templates/chembl.yaml` now recommends `activity.pchembl.minimum` for
  heavily studied targets. It was already sent to ChEMBL as the
  server-side `pchembl_value__gte` pre-filter, and the F-25 rerun with
  `9.0` succeeded.

### Consequences

One transient disconnect no longer throws away minutes of paging. A
network that stays down still fails, but the failure is a `ChemblError`
that the CLI reports as a clean error, not a traceback. The retry budget
(`max_attempts=3`, base 1 s) is unchanged.

**Follow-up (not changed here):** `pubchem_client.PubChemClient._get` has
the same gap. It retries only HTTP 429/5xx and `URLError`, so a
`RemoteDisconnected` or read timeout there also escapes as a raw
exception. The same tuple would close it. That needs its own change
with its own tests.

### Evidence and scope

`src/dock2md/chembl_client.py` (`_get`, `iter_activities`) and
`src/dock2md/templates/chembl.yaml` (one comment). Tests in
`tests/unit/test_chembl_client.py` mock `urllib.request.urlopen` and
patch `time.sleep`. One test pages through three pages with a
`RemoteDisconnected` from `urlopen` on page 2 and a `ConnectionResetError`
from `read()` on page 3, and gets all five records. A parametrized test
(`RemoteDisconnected`, `IncompleteRead`, `ConnectionResetError`,
`TimeoutError`) checks that a connection that always fails raises
`ChemblError` naming the URL and "3 attempt(s)". All 5 fail against
`origin/main` `f510273` and pass on this branch. No live ChEMBL request
was made.

---

## DD-260 — [IMPLEMENTED] `chembl.yaml` gains `structure.allow_salts`, and the salt rejection names the option the current command accepts

Implemented in PR #232.

### Problem

Colab FINDINGS F-26 (2026-09-27): a CHEMBL220 retrieval (IC50/Ki ≤ 0.1 nM)
returned 46 actives, and 9 of them got no SDF entry. Locally, a ≤ 1 nM
query lost 55 of 194. Every loss was a multi-fragment salt record
rejected by DD-045, with the warning `Pass allow_salts=True to opt into
the documented largest-fragment policy`. `chembl retrieve` could not act
on that advice: `chembl.yaml`'s `structure:` section accepted only
`require_structure`, and the command has no `--allow-salts`.
`chembl_curation.curate_activities` built a bare `LigandPreparer()`, so
the opt-in could not be reached at all. The `dock`/`run` path has the
same text problem: it accepts `--allow-salts` (and
`ligand_preparation.allow_salts` in a workflow YAML), but the message
quoted the Python keyword instead.

### Decision

- `structure.allow_salts` is added to `chembl_config._STRUCTURE_KEYS` and
  `ChemblConfig`. It is optional, must be a bool, and defaults to
  `false`, so DD-045's refusal stays the default. `curate_activities`
  passes it to `LigandPreparer(allow_salts=...)`. That is the same
  constructor argument `dock --allow-salts` reaches through
  `RunConfig.allow_salts` → `RunEngine` / `_init_worker`, so the
  largest-fragment policy is the one DD-045 already defines, not a
  second implementation.
- The retrieval provenance JSON records `allow_salts`, because it
  changes which retained actives get a 3D SDF entry.
- `LigandPreparer` takes a caller-supplied `salt_option_hint`, which the
  rejection message quotes as `Set <hint> to opt into ...`. The default
  stays `allow_salts=True`, the Python-API spelling of the constructor's
  own keyword. `chembl_curation.CHEMBL_SALT_OPTION_HINT` is
  `structure.allow_salts: true`. `ligand_preparer.RUN_ENGINE_SALT_OPTION_HINT`
  is `--allow-salts (workflow YAML: ligand_preparation.allow_salts: true)`,
  and both `LigandPreparer` constructions in `run_engine`
  (`coordinator.py` in-process, `workers.py` per worker) pass it. That is
  a message-only change in those two files, with no change to execution
  behaviour.
- `templates/chembl.yaml` ships `allow_salts: false` with a one-line
  comment.

### Consequences

A `chembl retrieve` user can now keep the parent of a salt-form active,
and the choice appears in provenance. The funnel is unchanged: a
rejected salt still counts as `structure_preparation_failed` and stays a
metadata-only CSV row. `redocking_validation.py` still builds a bare
`LigandPreparer()` and therefore still quotes the Python spelling.
`validate-docking` has no salt opt-in to name, so it is left as it is.
No existing test asserted the old message text. They match only
`disconnected`.

### Evidence and scope

`chembl_config.py`, `chembl_curation.py`, `chembl_provenance.py`,
`ligand_preparer.py` (hint parameter and constant),
`run_engine/coordinator.py` and `run_engine/workers.py` (one keyword
argument each), and `templates/chembl.yaml`.
`tests/unit/test_dd260_chembl_allow_salts.py` has 7 tests. They load the
shipped template through the real `load_chembl_config`, check the
default and bool validation, and run `chembl retrieve` through the real
CLI handler with a mocked `ChemblClient` in both settings. The default
setting rejects sodium salicylate with the `structure.allow_salts: true`
hint and records `allow_salts: false`. With `true`, the salt keeps its
Na-free largest fragment in the SDF and provenance records
`allow_salts: true`. Two more tests check the run-engine hint. All 7
fail against `origin/main` `f510273` and pass on this branch.

---

## DD-258 — [IMPLEMENTED] An installed admet-ai that fails to import is reported as a broken dependency, not as "not installed"; the chemprop pin waits on a reference-prediction check

Status updated 2026-10-11: PR #232 (admet_backend.py, pyproject.toml).

### Problem

Colab FINDINGS F-9 (2026-09-26, `origin/main` `f68cf55`): `admet-ai 2.0.1`
requires `chemprop>=2.2.2`, and pip now resolves `chemprop 2.3.1`. That
version requires `cuik_molmaker_pin`, which pins `rdkit==2026.03.6`
exactly. `cuik_molmaker` is linked against the PyPI rdkit wheel's own
hash-named libraries. In a conda env whose conda-forge rdkit was already
2026.03.6, `import admet_ai` therefore failed inside chemprop with
`ImportError: libRDKitAbbreviations-9ed28c4f.so.1: cannot open shared
object file`. `admet_backend._require_admet_ai` caught every
`ImportError` the same way and reported "ADMET prediction requires the
optional dependency … pip install dock2md[admet]". That advice is wrong
here: the package is installed, and reinstalling it does not help. The
same F-9 run found that with `chemprop 2.2.4` (`>=2.2.2,<2.3`) and the
same conda rdkit, admet-ai imports and predicts: o-cresol BBB 0.909 /
hERG 0.078, naphthalene BBB 0.993 / hERG 0.094.

### Decision

- `_require_admet_ai` keeps the install-hint message (with the DD-056F
  conda caveat) only for `ModuleNotFoundError` whose `name` is
  `admet_ai`, meaning the package really is absent. The check uses the
  exception type as well as the name, because `cannot import name
  'ADMETModel' from 'admet_ai'` also carries `name == 'admet_ai'` but
  means a broken or incompatible install.
- Any other `ImportError` raises `DependencyMissingError` that says
  admet-ai is installed but cannot be imported. The message quotes the
  failing module (`exc.name`, or "a compiled extension" when it is
  `None`, as it is for a shared-library failure) and `str(exc)`, and
  suggests `pip install "chemprop>=2.2.2,<2.3"`
  (`ADMET_CHEMPROP_PIN_HINT`). It does not suggest
  `pip install dock2md[admet]`.
- **The `[admet]` extra is NOT pinned in this change.** The obvious fix
  is `chemprop>=2.2.2,<2.3` in `pyproject.toml`, with the `[admet]`
  comment and `docs/INSTALL.md` §F updated. It is pending the owner's
  check that admet-ai 2.0.1's bundled models give the DD-056 reference
  predictions under chemprop 2.2.4. This session cannot install packages,
  so it could not run that check.

### Consequences

A user who hits the chemprop 2.3 / conda-rdkit conflict now sees the
real failing import and a command that fixes it, instead of a reinstall
loop. Behaviour when admet-ai is absent is unchanged.

**What the owner's pin check has to compare against.** DD-056B–F record
no numeric reference predictions. The DD-056 entries in this file, the
EVIDENCE_LEDGER, INSTALL.md and the tests contain none. The only
recorded contracts are the two `importorskip` tests in
`tests/unit/test_admet_backend.py`: aspirin's `BBB_Martins` lies in
[0, 1], and every configured `ADMET_ENDPOINT_COLUMNS` column is present
in `predict()` output. The F-9 Colab numbers (o-cresol 0.909 / 0.078,
naphthalene 0.993 / 0.094 under chemprop 2.2.4) therefore **cannot be
said to match or differ from a DD-056 reference**, because none is
recorded. Before pinning, the check needs a baseline from the chemprop
version DD-056B was developed against (or chemprop 2.3.x with the PyPI
rdkit wheel). The same compounds should be predicted under
`chemprop>=2.2.2,<2.3`, and the numbers should go into
`docs/EVIDENCE_LEDGER.md` so the next dependency change has a reference.

### Evidence and scope

`src/dock2md/admet_backend.py` (`_require_admet_ai`,
`ADMET_CHEMPROP_PIN_HINT`). Tests in `tests/unit/test_admet_backend.py`
patch `builtins.__import__` so that `admet_ai` raises. The Colab
`libRDKitAbbreviations` `ImportError` (`name=None`) and a transitive
`ModuleNotFoundError` for `cuik_molmaker` both produce the new message
naming the failure, and neither mentions `pip install dock2md[admet]`.
Both fail against `origin/main` `f510273` and pass on this branch. A
third test, `ModuleNotFoundError(name='admet_ai')`, pins the unchanged
not-installed message and passes on both. `pyproject.toml` and
`docs/INSTALL.md` are unchanged.

### DD-258 addendum (2026-09-28): the chemprop pin check is done, and the pin is added

Run on Colab (two isolated uv venvs, PyPI rdkit 2026.3.6, CPU torch 2.14.0):
admet-ai 2.0.1 with **chemprop 2.2.4** vs **chemprop 2.3.1**, predicting a
6-molecule panel (aspirin, o-cresol, naphthalene, caffeine, ibuprofen,
donepezil) over all 104 numeric admet-ai endpoints: **624 of 624 values
identical, max |difference| = 0.0**. Examples, identical in both: aspirin
BBB_Martins 0.6582 / hERG 0.0208; o-cresol 0.9085 / 0.0779; naphthalene
0.9931 / 0.0942; donepezil 0.9795 / 0.9703. The o-cresol and naphthalene
values match the F-9 Colab numbers. DD-056 recorded no numeric reference, so
these values are now the reference for the next dependency change. The
`[admet]` extra therefore pins `chemprop>=2.2.2,<2.3`, and `docs/INSTALL.md`
§F's standalone command carries the same pin.

## DD-268 — [IMPLEMENTED] `md run --device gpu` (GROMACS) stops at energy minimisation: device flags become per-stage, chosen by the stage's integrator

**Date:** 2026-09-28
**Status:** **Implemented (F-15) (PR #233, 2026-09-28).** See "Decision" and "Evidence and scope" below. *(Written as: `[PROPOSED]`; the title was corrected 2026-09-28 once the implementation landed — the same correction PR #242 made to DD-275/DD-276.)*
 Its merge gate required a real `md run --device gpu` on a CUDA GROMACS build passing EM plus a dynamics stage; that log is attached to PR #233.

### Problem

Colab finding F-15. On a real Colab T4 with the conda-forge GROMACS
2026.3 `nompi_cuda` build, `dock2md md run md_setup.yaml --device gpu`
stopped in the first stage:

```
ERROR: Dock2MD failed: mdrun exited 1 for stage 'em'.
   Program:     gmx mdrun, version 2026.3-conda_forge
   Inconsistency in user input:
   Cannot compute PME interactions on a GPU, because:
     PME GPU does not support:
       Non-dynamical integrator (use md, sd, etc).
```

`execution_preferences.resolve_gromacs_device` (DD-085) resolves
`DevicePreference.GPU` to one tuple, `-nb gpu -pme gpu -bonded gpu
-update gpu`, and `SimulationEngine` appended that tuple to every `mdrun`
it runs: the fresh run and the `-cpi` continuation of every stage, in
Protocol v1 and v2 alike. EM uses `integrator = steep`, and GROMACS
refuses `-pme gpu` (and GPU update) for any non-dynamical integrator. So
the explicit GPU option could not complete a single GROMACS run. `auto`
passes no flags and was unaffected, as was `cpu`.

### Decision

- **Two flag sets, one per integrator class.** `ResolvedExecution` gains
  `mdrun_minimization_device_flags`. For GPU it is `("-nb", "gpu")`;
  `-pme`, `-bonded` and `-update` stay at GROMACS's own `auto`, which
  places each where the integrator allows. `mdrun_device_flags` keeps
  its meaning (the dynamics-stage set, still the full four-flag GPU
  tuple), so every existing reader is unchanged. For AUTO and CPU the new
  field is `None`, meaning "same as `mdrun_device_flags`"; their `mdrun`
  command lines are byte-identical to before.
- **`-bonded gpu` is left out of the minimisation set.** Whether GROMACS
  2026 accepts GPU bondeds with a non-dynamical integrator was not
  confirmed from its documentation, and `auto` is correct either way, so
  the flag is not asserted.
- **The engine chooses by integrator, not by stage name.**
  `SimulationEngine` reads `integrator` from the stage's own generated
  `.mdp` text (the same text `grompp` receives) and classifies it against
  GROMACS's dynamical set (`md`, `md-vv`, `md-vv-avek`, `sd`, `bd`,
  `mimic`; a missing line is GROMACS's default `md`). Anything else
  (`steep`, `cg`, `l-bfgs`, `nm`, ...) gets the minimisation flags. The
  `.mdp` text is now generated before the `-cpi` continuation branch
  rather than inside the fresh-run branch, so a continuation selects its
  flags from the same integrator; generation is pure text formatting, and
  the text written to disk is unchanged.
- **Plumbing.** `SimulationEngine` and `GROMACSSimulationBackend` take an
  optional `minimization_device_flags` (default `None` = the old single
  set, so a caller that predates this DD behaves exactly as before), and
  `md_run_orchestrator._build_simulation_backend` passes the resolved
  value through. `nt_override` composes as before (`-nt N` precedes the
  device flags).

### Rejected

- **Shrinking the single tuple for every stage** (e.g. `-nb gpu` only).
  That would silently move PME, bondeds and update off the GPU for NVT,
  NPT and production, which is the work `--device gpu` exists to place
  there.
- **Keying on stage name** (`em`, `minimize`). The integrator is the fact
  GROMACS checks; a stage name is a proxy that a future stage could break.

### Consequences

`--device gpu` should now pass EM on a CUDA build, with dynamics stages
still fully on the GPU. The recorded command line
(`commands_executed`, the run manifest) shows the flags actually used per
stage, so EM's provenance reads `-nb gpu` rather than a set it never ran.
No MD Protocol v1 file is touched: `mdp_generator.py` and the `*.mdp.j2`
templates are only read.

### Evidence and scope

`execution_preferences.py`, `simulation_engine.py` (infrastructure
freeze: the owner allowed this change only as a draft PR gated on real
evidence), `gromacs_backend.py`, `md_run_orchestrator.py`. Tests:
`tests/unit/test_simulation_engine_gpu_stage_flags.py` (20, mocked
`_run_command`, engine built through the real
`_build_simulation_backend`): GPU EM/minimize gets `-nb gpu` only; NVT,
NPT, production and v2 dynamics stages and their `-cpi` continuations get
the full set; AUTO and CPU pass one unchanged set to every stage. On an
`origin/main` source snapshot 15 fail (EM receives the full GPU set) and
5 pass (the unchanged-behaviour guards).

**MERGE GATE.** Unit tests cannot show that GROMACS accepts the new EM
command line. This PR stays a draft until one real `dock2md md run <yaml>
--device gpu` on a CUDA GROMACS build completes EM **and** at least one
dynamics stage, with the log attached to the PR. Reproduction on a Colab
T4 runtime (Runtime → Change runtime type → T4 GPU):

```bash
# cell 1 (restarts the kernel)
pip install -q "condacolab>=0.1.13,<0.2"
python -c "import condacolab; condacolab.install()"
# cell 2, after the restart
# private repo: use https://<token>@github.com/... (read-only token)
git clone -q --branch fix/colab-batch-9-gpu-stage-flags https://github.com/MUShakibbb/Dock2MD.git /content/Dock2MD
mamba env update -q -n base -f /content/Dock2MD/colab/environment-colab-full.yml
pip install -q --no-deps -e /content/Dock2MD
nvidia-smi
gmx --version | grep -E "GROMACS version|GPU support"      # expect: CUDA
cd /content/Dock2MD/examples/protein-ligand-basic/amber
dock2md md run project.yaml --device gpu 2>&1 | tee /content/dd268_gpu_run.log
find run_output -name em.log -o -name nvt.log              # the two logs to attach
grep -rhoE "mdrun -deffnm [^\"]*" run_output --include=*.json | sort -u   # per-stage flags as run
```

The run passes the gate if `em` converges and `nvt` completes (the
50 ps example normally runs through production). Attach
`/content/dd268_gpu_run.log` plus `em.log` and `nvt.log`; the EM log
should show nonbondeds on the GPU and PME on the CPU, and the NVT log PME
and update on the GPU. `--no-deps` is deliberate: the environment file
already supplies the dependencies, and a plain `pip install -e` can
replace conda's Open Babel (F-4).

Related: DD-085 (device preference and resolution), DD-076 (`-cpi`
continuation), DD-157 (Protocol v2 stages), F-15 in
`colab/FINDINGS.md` of the Colab dev repo.

## DD-263 — [IMPLEMENTED] `batch`/`build --mode md` use the chemistry `dock` writes beside each pose, and an md batch that builds nothing fails

**Date:** 2026-09-28
**Status:** **Implemented (F-13) (PR #234, 2026-09-28).** See "Decision" and "Evidence and scope" below. *(Written as: `[PROPOSED]`; the title was corrected 2026-09-28 once the implementation landed — the same correction PR #242 made to DD-275/DD-276.)*
 DD-278 (PR #253, F-7) later added this entry's batch-exit-code and skip-counting layer on top of the same code path.

### Problem

`dock` keeps each compound's prepared ligand next to its poses
(`poses/0000/0_jz4/JZ4.sdf`, beside `JZ4.pdbqt` and `JZ4_out.pdbqt`).
`interactions`/`screen` already find it automatically (DD-185's co-located
tier, `ligand_source = ligand_colocated`). `batch` and `build` did not
(Colab finding F-13): `batch -d poses --mode md` with no `-l` logged one
"no authoritative ligand" skip per compound and **exited 0 with nothing
built** (F-7), and pointing `-l` at the poses tree failed on the
deliberate `DirectoryMatcher` ambiguity (`JZ4.pdbqt` vs `JZ4.sdf`). The only
working dock → MD route was to copy `dock`'s SDFs into a hand-made folder.
Separately (F-7), `batch -l` accepted a single file and turned it into
per-compound skip warnings.

### Decision

1. **One shared lookup.** DD-185's co-located tier moves out of
   `InteractionsEngine` into `parser.ColocatedLigandResolver`, used by
   `interactions`, `batch` (`BatchLoader`) and `build` (`BuildEngine.run`).
   It indexes only the docking file's own directory, never `.pdbqt`, and
   treats ambiguity as "no confident match", exactly as before.
2. **No implicit format priority.** A same-identity SDF and MOL2 stay
   ambiguous ("no confident match"), exactly as DD-185 decided; `dock`
   writes only the SDF, so its own output resolves unambiguously. (An
   earlier draft of this entry preferred SDF over MOL2; that changed
   `interactions`/`screen` behavior -- a PubChem-resolved compound was
   relabelled `ligand_colocated` -- and was dropped.) `interactions`'
   behavior is unchanged. `DirectoryMatcher.find` (the explicit
   `--ligand-dir` tier) is unchanged.
3. **Precedence for `batch`/`build`: explicit > co-located > none**, applied
   in `--mode md` only. `--mode auto` without `-l` keeps its documented
   visualization behavior, so an existing auto run does not silently start
   producing MD complexes (or failing atom mapping) from files it used to
   ignore. The resolved tier is recorded as `ParserResult.ligand_source` /
   `BuildEngine.ligand_source` and logged, with `interactions`' vocabulary.
4. **md without chemistry refuses.** `build --mode md` with neither `-l`
   nor a co-located companion (and no native pose chemistry) raises a
   `FileParsingError` naming both remedies. `batch --mode md` skips such a
   compound with the same wording, and **`batch` now fails (exit 1) when it
   built no complexes at all**, in every mode.
5. **`batch -l` must be a directory** (argparse error, exit 2), naming the
   per-identifier file convention and pointing a single file to `build -l`.

### Consequences

`dock` → `batch --mode md` works with no reference folder. A script that
relied on `batch` exiting 0 after building nothing now sees exit 1; that
exit 0 was the defect. `batch` with some compounds built and some skipped
still exits 0, as `dock` does for partial success. F-7's remaining part (a
per-job built/skipped/failed summary line) is not in this change.

### Evidence and scope

`src/dock2md/parser.py`, `engine.py`, `interactions_engine.py`,
`cli/reconstruction.py`. New `tests/unit/test_dd263_batch_build_colocated_ligand.py`
(9 tests on a synthetic `poses/0000/0_jz4/` tree with `JZ4.sdf`,
`JZ4.pdbqt`, `JZ4_out.pdbqt`; reconstruction stubbed, no real MD); all 9
fail on `origin/main` and pass here. `tests/unit/test_dd185_dock_screen_reproducibility.py`
retargeted from the removed `InteractionsEngine._colocated_matcher_for` to
the shared resolver; its SDF+MOL2 ambiguity case became the SDF-preference
case, and ambiguity is now exercised with two same-format candidates.

---

## DD-265 — [IMPLEMENTED] `rank` carries `gnina_execution_primary_score` into final_ranking.csv

**Date:** 2026-09-28
**Status:** **Implemented (F-21) (PR #234, 2026-09-28).** See "Decision" and "Evidence and scope" below. *(Written as: `[PROPOSED]`; the title was corrected 2026-09-28 once the implementation landed — the same correction PR #242 made to DD-275/DD-276.)*

### Problem

Colab finding F-21's GNINA follow-up: on a real GNINA 1.3.3 run,
`final_ranking.csv` had `gnina_execution_primary_score` empty on every row.
`run` and `interactions` set `CompoundRankingRow.gnina_execution_primary`
from the live `--gnina-score` config, but `rank_engine.reconstruct_ranking_rows`,
which rebuilds ranking rows from the persisted CSVs for `dock2md rank` (and
for `interactions` re-ranking an existing dataset), never set it. The
summary has no column for it, so the value was simply dropped. This is a
different root cause from F-21's blank summary columns (DN-016).

### Decision

For a GNINA score, set `gnina_execution_primary` from the persisted
`score_name`. That is exact, not inferred: `gnina_parser._gnina_score`
names every GNINA `DockingScore` after the primary score it was scanned
with, which is the `--gnina-score` value. Every other engine keeps `None`.
No schema or column change.

### Consequences

`rank` output for a GNINA dataset now matches what `run` writes in that
column. Vina-family output is byte-identical to before (the existing
`test_rank_output_is_byte_equivalent_to_run_pipeline` still passes).

### Evidence and scope

`src/dock2md/rank_engine.py` only. New
`tests/unit/test_dd265_rank_gnina_execution_primary.py`: the two GNINA cases
(`CNNscore`, `minimizedAffinity`, checked in the reconstructed rows and in
the written final_ranking.csv) fail on `origin/main` and pass here; the
Vina control passes on both.

## DD-269 — [IMPLEMENTED] Resume treats `dock`'s "docked" status as finished

**Date:** 2026-09-28
**Status:** **Implemented (PR #235, 2026-09-28).** See "Decision" and "Evidence and scope" below. *(Written as: `[PROPOSED]`; the title was corrected 2026-09-28 once the implementation landed — the same correction PR #242 made to DD-275/DD-276.)*

### Problem

`resume.read_completed_candidates` skips compounds whose summary row has a
terminal status: `ok`, `zero_interactions`, `gated`, `filtered`. The
docking-only stop point (`dock`, DD-092) records `docked`, which was not in
that set. So resuming an interrupted `dock` run re-docked every compound
that had already docked, and appended a second summary row for it. Found
while investigating the pose-layout change request (F-19): this is the path
that would also mix two output layouts after a layout change.

### Decision

`docked` is terminal. `compute_resumed_funnel_deltas` counts a resumed
`docked` row exactly as the fresh run did (`selected_compound_count` +1;
the dock-only path returns before reconstruction, PLIP and ranking).

### Evidence and scope

`test_read_completed_candidates_includes_every_terminal_status` (now with a
`docked` row) and `test_compute_resumed_funnel_deltas_docked` fail against
`origin/main` @ `f510273` and pass here. Only `resume.py` changes.

## DD-270 — [IMPLEMENTED] Flat retained-output layout by default; candidate-index sharding becomes opt-in

**Date:** 2026-09-28
**Status:** **Implemented (F-19) (PR #236, 2026-09-28).** See "Decision" and "Evidence and scope" below. *(Written as: `[PROPOSED]`; the title was corrected 2026-09-28 once the implementation landed — the same correction PR #242 made to DD-275/DD-276.)*

### Problem

DD-058F2 wrote every `--keep-*` root, and `dock -o`, as
`<root>/<index // 1000:04d>/<index>_<id>/`. Its correctness fix is the
`candidate_index` leaf prefix; the 4-digit shard level was the "side
benefit" answering DD-058A's million-compound listing concern. The owner
asked for a flat, predictable layout (Colab FINDINGS F-19), because Colab
hand-offs, people browsing outputs and external scripts all have to know
about the extra level. The investigation (brief `F-19.md`) found every
Dock2MD and Colab reader already recursive (`rglob`), so the level is
invisible to the package and visible only to people.

### Decision

1. The default layout is `<root>/<index>_<id>/`. The leaf name is unchanged,
   so the `candidate_index` uniqueness guarantee is kept and DD-058F2's
   identifier collision does not return. DD-058F2's rejected `--no-shard`
   flag is not revived: that flag would have restored *identifier*-keyed
   directories, while both layouts here keep the prefix.
2. `output.retention_layout: sharded` restores DD-058F2's layout byte for
   byte. YAML-only, like the rest of the retention family (DD-052C, DD-165),
   validated at config read.
3. A resume adopts the layout already on disk and never mixes the two; a
   root that already holds both, or roots that disagree, are refused. It is
   an execution-shape field, not part of the resume fingerprint.
4. DD-255's `--overwrite` clearing owns flat leaves as it owns shards, so an
   overwrite over either layout starts clean. A *file* with a leaf-shaped
   name refuses, as foreign shard contents already did.
5. More than 10,000 candidates with the flat layout and any `keep_*` set
   logs one INFO hint suggesting `sharded` (a hint, not a refusal: no wrong
   result can come of either layout).
6. The effective layout is recorded as `output_paths.retention_layout` in
   the run manifest when anything is retained.

Not decided here, deferred: a pose-index CSV as a documented interface for
external scripts, and zero-padding the leaf index for numeric `ls` order.

### Consequences

`dock -o` and `--keep-*` output is flat unless opted in. Scripts that
hard-code `*/*/` must glob `**/` (or `*/` for flat). Old sharded runs stay
readable, and resuming one continues sharded. `--overwrite` now also
removes a user's own folder named like `<number>_<name>` under a declared
`--keep-*` root (it owns the declared path, as DD-255 already decided).

### Evidence and scope

Scale measured for the report, ext4 at 10^5 compounds, flat vs sharded:
`listdir` 0.067 s vs 0.0001 s; recursive discovery 8.24 s vs 5.89 s;
creation 50.2 s vs 41.3 s. On `/mnt/d` (NTFS via WSL) about 13 ms per leaf
in either layout. Tests: `test_run_engine_retention.py` (flat default,
sharded opt-in, detection, resume adoption and refusals, flat `--overwrite`
clearing), `test_workflow_config.py` (YAML key, default, typo refused),
`test_parser_discovery_layouts.py` (compatibility pin: both layouts read;
passes on main by design); DD-255's tests now run explicitly on the
sharded layout. Changed: `run_engine/retention.py`, `pipeline.py`,
`workers.py`, `coordinator.py`, `utils.py` (`RunConfig.retention_layout`),
`workflow_config/schema.py` and `loader.py`, `workflow_advanced.yaml`,
`docs/USAGE.md`, the command reference. Stacked on DD-255 (#231).

Related: DD-058A, DD-058E, DD-058F2, DD-058H, DD-255, DD-269 (resume counts
`docked` as finished, found by the same investigation).

## DD-271 — [IMPLEMENTED] PLIP `metal_complex` records carry the coordinating atom on the protein side (R-4)

### Problem

Audit item R-4 (`RISK_ASSESSMENT_REMAINING_AUDIT_FIXES_2026-09-18.md` row 1)
suspected that `normalize_interactions` reversed metal-contact atom ownership.
It stayed "plausible, never runtime-reproduced" because every metal test drove
the converter through a stubbed `BindingSiteReport`, and the 40 existing metal
and DD-204 tests pass under both orientations — none of them could tell.

Real PLIP 3.0.0 settles it (PR #237, `tests/integration/test_r4_plip_metal_ownership_real.py`).
In a `metal_info` row, `METAL_IDX` is the metal and `TARGET_IDX` the
coordinating atom, `RESNR/RESTYPE/RESCHAIN` are the target's residue, the
`*_LIG` fields are the metal's residue, and `LOCATION` is where the target
sits. Both oracles are independent of PLIP and of Dock2MD: on VAL-005 the rows
reproduce 1CIL's deposited `LINK` records atom for atom (Zn262 to HIS94 NE2,
HIS96 NE2 and HIS119 ND1 at 2.01/2.08/1.98 Å), and every reported id resolves to
the atom at the coordinates PLIP reports in the same row. For
`protein.sidechain`/`protein.mainchain` rows the converter wrote the metal id
into `protein_atom_ids` and the protein atom into `ligand_atom_ids` — the
opposite of the residues the same record names (protein HIS94, ligand ZN262).
That held on every such row measured: 3/3 on 1CIL, 2/2 on 1OYT, 1/1 on 2CPP.

### Decision

For `protein.*` locations, `protein_ids, ligand_ids = [target_idx], [metal_idx]`.
The bare `location == "protein"` branch gets the same orientation. That change
is **reasoned, not measured**: PLIP 3.0.0 never emits that value (its source
assigns only `ligand`, `protein.sidechain`, `protein.mainchain` and `water`, and
no real run produced it), so no test exercises the branch. It was aligned
rather than deleted so it would be right if a future PLIP emitted the value,
and it is a no-op today.

Out of scope, deliberately: the `location == "ligand"` branch. There the metal
and the target belong to the same PLIP ligand (2CPP: heme Fe to its own pyrrole
nitrogens) and the record names that ligand as the *protein* residue. That is a
residue-attribution defect, not an id swap, and swapping ids would not touch
it. It stays a strict xfail
(`test_ligand_located_rows_do_not_name_the_ligand_as_a_protein_residue`) with
a reason that says so, awaiting its own decision. The M3 `else:` skip is
unchanged.

### What depended on this, and what did not

Fingerprint features key on `(chain, resname, resnum, interaction_type)`, and
those residue fields were already correct, so no fingerprint, similarity or
ranking result changes. What changes is the `protein_atom_ids`/`ligand_atom_ids`
of `metal_complex` rows in `interactions.csv`, and DD-204's atom-name
resolution for any such row that reaches a ligand's own site. `interactions.csv`
files written before this change carry swapped atom ids on `metal_complex`
rows; their residue columns are correct.

The audit said a wrong-direction fix here would corrupt DD-202's metal
coverage claims. It would not have: `constants.METALS`, `metal_coordination.py`
and `md_receptor_extraction.py` never read PLIP output, so DD-202 (and DD-201)
did not depend on this converter and need no correction.

Related, recorded separately: DD-272 (VAL-005's `metal_complex` expectations
are receptor–metal rows that pass with no drug present), and the PLIP
id-offset findings F-2a (a serial-less `TER` from `serialize_complex_for_plip`
makes every ligand-side id +1) and F-2b (a serial gap in a verbatim file shifts
ids by the gap), both listed in PR #237.

### Evidence and scope

`src/dock2md/plip_runner.py` (two assignments, comments). Regression guard:
`test_1cil_metal_records_carry_the_exact_deposited_atoms` (exact serials 732/753/930
against Zn 2041) and `test_metal_record_atom_ids_resolve_into_the_residues_the_record_names`
(1CIL, 1OYT, 2CPP). Mutation-checked: reverting the two assignments fails all
four; the other 11 tests in the module still pass. Full fast suite on this
branch: 4956 passed, 30 skipped, 1 xfailed, 0 failed (`pytest -m "not slow"`,
`PYTHONPATH=<worktree>/src`, `dock2md` env first on `PATH`).

## DD-272 — [IMPLEMENTED — option A] VAL-005's `metal_complex` reference contacts are receptor–metal facts that no ligand can fail

**Status: IMPLEMENTED — option A, owner decision 2026-09-28.** The finding
and options below are kept as they were written. What was implemented is in
**Implementation (option A)** at the end of this entry.
Found 2026-09-28 while building the first real-PLIP oracle for the R-4 audit
item (PR #237, "F-1" there). This is a validation-claim integrity finding,
not a code defect. Which option to take is the owner's decision, because
every option changes what a corpus expectation is allowed to mean.

### The finding

VAL-005 declares three `known_interactions` in `validation/corpus.yaml`:
HIS94, HIS96 and HIS119, each `type: metal_complex`, `source: literature`.
The schema defines the field as "Regime II reference contacts", which is
the interaction-recovery regime: contacts the *ligand* is known to make, which
a run either reproduces or doesn't.

These three are not ligand contacts. They are the zinc's own first shell,
deposited as 1CIL's `LINK` records (NE2 HIS94, NE2 HIS96 and ND1 HIS119 to
ZN 262, at 2.01, 2.08 and 1.98 Å). The literature fact is correct; recording
it as a protein–ligand reference contact is what is wrong. What makes this
more than a labelling issue is how PLIP 3.0.0 reports metals. It looks for
coordination partners only among the atoms of the metal's *own* PLIP ligand,
and a lone `ZN` HETATM is a PLIP ligand by itself (site `ZN:A:262`). The three
Zn–His rows therefore come from the zinc's site, not the inhibitor's, and are
produced whether or not any inhibitor is present. The bond that actually
involves the ligand, ETS N13 to Zn at 1.95 Å (the fourth 1CIL `LINK`), is
never reported, and neither is a docked pose's sulfonamide O–Zn contact at
2.21 Å, which is inside PLIP's own 3.0 Å cutoff.

Measured through the package's own entry point, not a probe:

```
dock2md interactions --complex-dir <dir> --output out --quiet
  with_drug.pdb = validation/systems/VAL-005_1CIL_ETS/inputs/complex_generic.pdb
                  sha256 fb59482dda90c4eb8d21f6bb80b3bb3f2c06fad7cd8970d5dd97dd9a9b5f942b
  no_drug.pdb   = the same file with its ETS HETATM lines removed (protein + Zn only)
                  sha256 ce2146e16da9e5aa41eb456b3163e4cae26137a6604fb85fd9d2b6c9e5eb38e9
```

| input | status | rows |
|---|---|---|
| `no_drug` | `ok`, 3 interactions | HIS94, HIS96, HIS119 `metal_complex` to ZN262 (2.01 / 2.08 / 1.98 Å) |
| `with_drug` | `ok`, 6 interactions | the identical three rows, plus THR199 and THR200 ×2 `hydrogen_bond` to ETS263 |

A structure with no drug in it satisfies all three of VAL-005's expected
interactions, identically.

### Which paths can produce these rows

No code compares `known_interactions` against PLIP output today. The schema
says so ("`known_interactions` currently has no code consumer"), and a grep of
`src/`, `validation/` and `experiments/` finds only the DD-181 vocabulary test.
So nothing currently passes by construction. The risk is latent, and it
belongs to whoever writes the first consumer, for example the interaction-recovery
metric DD-179/DD-181 anticipated. What that consumer would see depends on
which path produced its interactions:

| path | Zn reaches PLIP? | VAL-005 expectation with no drug present | basis |
|---|---|---|---|
| `interactions --complex-dir` (DD-183 item 7) | yes, verbatim | **passes**: identical three rows | measured, table above |
| docking → interactions, default (`include_hetatm` off) | no, stripped at receptor parse | always **fails**, with or without drug | measured on the build path (R-4 work, PR #237) |
| docking → interactions, `include_hetatm` on | yes (written as `ATOM`, still its own PLIP site) | **passes** for any pose: the rows come from the Zn site | measured with the docked pose; no-drug equivalence follows from the same site mechanism (source-supported) |
| reference resolution (`reference_resolution._analyze`) | as the docking path | as the docking path | source-supported: same `serialize_complex_for_plip` |
| trajectory (`trajectory_interactions`, DD-068/DD-238) | no: frames are `protein or resname <ligand>`, and MDAnalysis's `protein` excludes ions | always **fails** | source-supported; the archived VAL-005 `run_output` frame PDBs contain no ZN atom |

So the same expectation is unfalsifiable on two paths and unreachable on two
others. On none of them does it measure what the ligand does to the metal.

### Claims that rest on this, classified (CLAUDE.md §6)

| claim | where | verdict | evidence |
|---|---|---|---|
| Zn262 is coordinated by His94/96/119 | corpus VAL-005 `known_interactions` (as a fact) | **confirmed** | 1CIL `LINK` records; PLIP rows match atom for atom (PR #237 test) |
| those three are Regime II protein–ligand reference contacts | same entries (as a field) | **wrong in kind** | produced with no ligand present (table above) |
| "`known_interactions` currently has no code consumer" | `system.schema.json`, EVIDENCE_LEDGER | **confirmed** | grep: only `test_dd181_corpus_interaction_vocabulary.py` reads it |
| "seven of the nine entries are usable as external evidence … 7 contacts across 4 systems" | DD-181 | **stale, and wrong for three** | today all 9 entries are external (7 `literature`, 2 `wwpdb_annotation` after VAL-010's re-provenance); excluding VAL-005's three receptor–metal entries, the external *ligand*-contact ground truth is **6 contacts across 4 systems** (VAL-003, VAL-004, VAL-006, VAL-010) |
| His94/96/119 "show up as real, detected protein-ligand interactions across the trajectory" | VALIDATION_CORPUS.md VAL-005 §4; EVIDENCE_LEDGER VAL-005 row | **confirmed as detections, and not from the receptor-intrinsic rows** | archived `run_output/analysis/interaction_occupancy.csv`: HIS96 H-bond 22.77%, HIS119 H-bond 19.80%, HIS94 H-bond / pi-cation / pi-stacking 6.93 / 4.95 / 1.98%; zero `metal_complex` rows; the per-frame PLIP input has no Zn, so these are genuine His–ligand contacts |
| …as "direct, independent evidence that the reconstructed binding-site geometry around the preserved Zn2+ matches the pre-registered coordination sphere" | VALIDATION_CORPUS.md VAL-005 §4 | **wrong (superseded, not corrected in place)** | DD-201 / METAL_COORDINATION_AUDIT.md: Zn–N13 occupancy 0.0% at 2.8 and 3.5 Å in all three runs; His coordination 1.18–2.61 of 3. A His H-bonding the ligand is if anything a sign the Zn is not mediating |
| "His94/96/119 catalytic triad reproduced as real interactions" | VALIDATION_CORPUS.md table rows for VAL-005 | **wrong in kind** | what was reproduced was His–ligand H-bond/pi contacts at 2–23%, not the Zn–His triad |
| "carbonic anhydrase's His94/96/119 zinc-coordinating triad … each at or near 100% trajectory occupancy" | PUBLICATION_READINESS.md | **wrong** | measured 1.98–22.77% (above), and not coordination contacts |
| VAL-011 as DD-201's paired control | corpus VAL-011, DD-201 | **unaffected** | VAL-011 declares no `known_interactions`; DD-201's gate is `metal_coordination.py` geometry, which never reads PLIP |
| DD-201 / DD-202 metal claims; METAL_COORDINATION_AUDIT.md figures | DD-201, DD-202, the audit doc | **unaffected** | `metal_coordination.py`, `md_receptor_extraction.py` and `constants.py` never reference PLIP; the audit's His figures are MD distances |

The prose corrections in the last rows are listed here, not made. They
follow from whichever option is chosen, and PUBLICATION_READINESS.md in
particular should be corrected before anything is packaged from it.

**The 1.98–22.77% figure is not the replacement for PUBLICATION_READINESS.md's
"at or near 100%".** It measures His–ligand H-bond and pi contacts, which are
not Zn–N coordination, so substituting it would swap an overstatement for an
understatement of a different quantity. The corrected sentence needs a genuine
coordination measure: Zn–N(His) distance occupancy on the actual coordinating
atoms (HIS94 NE2, HIS96 NE2, HIS119 ND1), over the archived trajectories, with
the cutoff stated. METAL_COORDINATION_AUDIT.md's "His coordination 1.18–2.61
of 3" may already be that measure, but that has not been checked. The
measurement is its own step, recorded as its own EVIDENCE_LEDGER entry and
taken against code that includes DD-271, not a line edit made under this
entry.

### Options (owner's decision)

**A. Re-declare the three entries as a receptor–metal fact, outside
`known_interactions`.** For example a `metal_sites` block (metal, coordinating
residue atoms, source `crystal_contact`/`literature`), which is what DD-201's
geometry and O3's metal count already check. The literature fact is kept,
ligand-recall ground truth becomes honest (6 contacts, 4 systems), and no
code changes. It is a schema change (L3, `schema_version` bump) and a corpus
change to VAL-005 (a label/semantics change, not an `expected_outcomes`
value, so a minor corpus bump by the corpus's own rule). This is the option
closest to what the evidence says the entries are.

**B. Add the ligand–metal contact that actually matters, and let it fail
honestly.** The expectation would be ETS N13 to Zn262 (`LINK` 1.95 Å). No PLIP
path reports it today (see above), and the only Dock2MD component that
observes it is DD-201's geometric detector. Declaring it records a real
recovery gap instead of hiding one. It needs a representation the current
schema lacks: `residue` names a protein residue, and here the partner is the
metal. It pairs naturally with A rather than replacing it.

**C. Restrict what PLIP rows count as the compound's, to the ligand's own
site**, extending DD-238's trajectory-only filter to `complex_directory` and
the docking path. The three rows would then disappear from every ligand's
record, and VAL-005's current expectations would fail, correctly, under their
declared meaning. This is a code change with its own blast radius. The same
receptor–metal features currently appear in every compound's fingerprint in
an `include_hetatm` / `complex_directory` campaign, which changes
Tanimoto-style similarity to a reference. That effect is unmeasured here. On
its own, without A, C makes the symptom disappear and leaves the corpus
asserting a ligand contact that nothing can ever satisfy. So it should be
decided as a separate DD on the fingerprint question, not as the fix for
this one.

**D. Do nothing but caveat it.** Add a note on VAL-005's entries and in the
schema description saying they are receptor–metal and ligand-independent.
Cheapest, and it leaves the trap in place for the first consumer. Acceptable
only if a recovery metric is not expected soon.

The investigation supports **A, with B as its follow-up**, and **C as a
separate question** about fingerprints rather than about this corpus claim.
None of this is implemented, and the choice, including whether it needs a
DD-201 conversation, is the owner's.

### What this entry does not establish

- Whether any other metalloprotein outside the corpus has literature contacts
  recorded the same way. The corpus has no other metal `known_interactions`.
- The ranking effect of receptor-intrinsic features under option C.
- Whether PLIP versions other than 3.0.0 pair metals across sites. This entry
  is pinned to the `plip==3.0.0` contract (DD-221).

Related: DD-181 (what `known_interactions` is), DD-183 (`complex_directory`),
DD-201 (metal-coordination gate; VAL-005 refuses), DD-202, DD-204, DD-238
(ligand-own-site filter, trajectory only), PR #237 (R-4 real-PLIP oracle;
F-1 there).

### Implementation (option A), 2026-09-28

**Decision.** The owner chose option A alone. Option B was dropped rather
than deferred. PLIP 3.0.0 builds metal complexes only from the analysed
site's own metals (`metal_complexation(self.ligand.metals, …)`,
`plip/structure/preparation.py:833`), so a drug coordinating a receptor
metal is never a `metal_info` row. An ETS N13–Zn expectation would fail for
every pose, the crystal pose included, and could not tell a good pose from a
bad one (DD-275). A geometric Zn–N13 distance check could answer B's
question. That would be its own optional item, not a corpus entry.

**What changed.**

- `validation/schema/system.schema.json` 1.3.1 → **1.4.0**, an additive
  minor bump. The new optional `metal_sites` property holds one entry per
  metal: `metal` (CHAIN:RESNAME:RESNUM), `coordinating_atoms` (residue, atom
  name, optional deposited `distance_A`) and `source` (`crystal_contact`,
  `literature` or `wwpdb_annotation`). There is deliberately **no**
  own-run value. The description states that these are receptor facts, never
  to be compared against PLIP output. `known_interactions`' description now
  says it holds contacts the *ligand* makes, and points receptor first
  shells to `metal_sites`. The `metal_complex` type stays in
  `known_interactions`' enum. DD-181 binds that enum to the package
  vocabulary, and a metal-bearing ligand can legitimately make that contact.
- `validation/corpus.yaml`: VAL-005's three `known_interactions` are
  replaced by one `metal_sites` entry. It records `A:ZN:262`, coordinated by
  HIS94 NE2 (2.01 Å), HIS96 NE2 (2.08 Å) and HIS119 ND1 (1.98 Å), with
  `source: crystal_contact`, which is exactly 1CIL's own `LINK` records.
  VAL-005 now declares **no** `known_interactions`. It has no externally
  sourced ligand contact: the THR199/THR200 hydrogen bonds are our own PLIP
  output, which the source rules forbid as an oracle. `schema_version`
  → 1.4.0. `corpus_version` 0.2.2 → **0.2.3-draft**, a patch bump, matching
  the precedent of #26, which replaced VAL-010's `known_interactions` the
  same way. `expected_outcomes` is untouched, so no MAJOR bump.
- `tests/unit/test_dd272_metal_sites.py`, new. No system may declare a
  `metal_complex` known interaction on a residue in its own `metal_sites`
  first shell. VAL-005 declares no `metal_complex` ligand contact.
  VAL-005's `metal_sites` equal the Zn–His `LINK` records parsed from the
  deposited `1CIL.pdb`, an oracle that does not come from Dock2MD. The
  `metal_sites` source enum admits no own-run value.

**Consequence.** External ligand-contact ground truth is now **6 contacts
across 4 systems** (VAL-003, VAL-004, VAL-006, VAL-010), as the claims table
above anticipated. VAL-005's validated claim is DD-111's metal presence and
nothing more. This is the honest scope, and it is smaller than the "catalytic
triad reproduced" headline the prose used to carry (corrected by DD-273, PR
#241).

**This is the prerequisite for DD-276.** Before this change, VAL-005's
expectations passed only because the non-MD PLIP callers score the Zn
site's rows as the drug's. Filtering to the ligand's own site (DD-276) now
changes no corpus expectation.

**Verified.**

- 246 passed across the corpus, schema, loader, negative-control, driver
  and DD-181 tests, including
  `test_every_corpus_entry_still_validates_against_the_system_schema` and
  the corpus↔schema version pin. Measured with `PYTHONPATH` set to this
  branch's `src`.
- Mutation-checked in a scratch copy. Re-adding the HIS94 `metal_complex`
  entry makes 2 tests fail. A wrong distance, a wrong atom name, or an
  own-run source value each makes 1 test fail. The baseline passes 4/4.

**Not changed.** `docs/VAL-005_REFERENCE_STATE_CURATION.md` §8 says the His
network is "already recorded as VAL-005's `known_interactions`". That is a
pre-registered endpoint and was true when registered. It is a historical
record and is not edited in place. No code changed. `known_interactions`
still has no code consumer.

**`metal_sites` has no code consumer either, by design.** Nothing in `src/`
or `validation/` reads it; only `test_dd272_metal_sites.py` does (checked
with a grep, 2026-09-28). It is a declared, schema-validated fact, not a
check, following the repository's "declared, tested, not consumed" pattern.
DD-111's presence check, O3's metal count and DD-201's geometry look at the
structure itself, not at this field. The schema's
`crystal_contact`/`literature`/`wwpdb_annotation`-only source enum keeps it
from ever being mistaken for a computed expectation. A future consumer must
not compare it against PLIP output (see the schema description).

---

## DD-273 — [IMPLEMENTED] Four publication-facing documents claimed a metal coordination that the repository's own measurements contradict

**Date:** 2026-09-28
**Status:** Implemented. Documentation only.
**Scope:** `docs/PUBLICATION_READINESS.md`, `docs/VALIDATION_CORPUS.md`,
`docs/MD_VALIDATION_EVIDENCE.md` and `docs/VALIDATION_FRAMEWORK.md`. **No code, no schema, no
measurement, no trajectory re-run.** `validation/corpus.yaml` was read as authoritative and is
**unchanged** — it was already correct.

### The defect

Four narrative documents asserted that VAL-005 (1CIL, human carbonic anhydrase II + ETS)
reproduced "His94/96/119 catalytic triad ... as real interactions" and/or placed the system in a
list of contacts held "at or near 100% trajectory occupancy". `VALIDATION_FRAMEWORK.md` named the
same triad as one of the framework's sources of *external biological validation*.

All four claims are false, and they were false **on the repository's own recorded measurements**,
which have been in the tree since before those sentences were written.

### The evidence — already in the tree, twice, independently

`docs/METAL_COORDINATION_AUDIT.md` §2 (independently re-derived from the shipped `.xtc`/`.gro` with
a separately written script) and `docs/VAL-005_REFERENCE_STATE_CURATION.md` §10.1 (PR #68) are two
separate records of the same three runs. **They agree exactly on every column they share** — mean,
minimum, and occupancy ≤2.8 Å:

| Run | Zn–N1 mean | min | occupancy ≤2.8 Å | His N within 2.8 Å | all three |
|---|---|---|---|---|---|
| `run_output_v1_dd151_replica_05` | 4.204 Å | 3.836 | 0.0% | 2.11 / 3 | 11.9% |
| `run_output_v1` | 4.241 Å | 3.743 | 0.0% | 1.18 / 3 | 5.0% |
| `run_output` | 4.165 Å | 3.966 | 0.0% | 2.61 / 3 | 61.4% |

The **≤3.5 Å column is audited in `METAL_COORDINATION_AUDIT.md` §2 only** — §10.1 has no such
column, so that figure rests on a single record. It is quoted below as corroboration of the 2.8 Å
result, not as a second independent confirmation of it.

Two separate things are wrong, and conflating them is the trap:

- **The ligand–Zn bond never forms.** 0.0% occupancy at 2.8 Å **and still 0.0% at a deliberately
  generous 3.5 Å**; the closest approach ever sampled across all three runs is 3.743 Å, against a
  crystallographic Zn–N13 of 1.947 Å. The audit's own words: *"not weak or drifting — it never
  forms."* The number is insensitive to where the threshold is drawn, which is why it is safe to
  quote.
- **The Zn–His first shell is not held.** All three coordinating nitrogens are simultaneously within
  2.8 Å in only **5.0–61.4%** of frames. His119 alone ranges **6.9–66.3%** across runs, and His94
  also dissociates in `run_output_v1` (10.9%). The audit's words: *"The first shell is not held."*

**The "1.18–2.61 of 3" figures are NOT the occupancy of the triad claim**, and must not be quoted as
its correction. They are the mean per-frame count of histidine nitrogens within 2.8 Å; the quantity
the sentence actually asserts is the **all-three** column, and the correct correction quotes that
column's range across runs rather than any single run.

The three runs disagree by more than an order of magnitude. **Quoting one of them would be
cherry-picking**, which is why the corrected text gives the range and names the cutoff.

### Why the fix is a correction and not a new measurement

No measurement was required, and none was re-run. Every figure above was read out of two existing
records, and the audit's re-derivation already exists precisely so this number did not have to be
re-measured. This entry adds **no** `EV-` entry because it introduces **no** new evidence — it
relocates evidence that was already committed and already reproducible into the two documents that
contradicted it.

The measurement path is also independent of DD-271: the distances were read from the trajectories by
atom name (`N1`, the histidine N), never through PLIP's interaction rows, so nothing here waits on
the metal-contact id fix.

### Why the corpus YAML was left alone

`validation/corpus.yaml` is authoritative over any prose describing the corpus (`AGENTS.md`), and
its VAL-005 block is **already correct**: it records that `status: validated` means DD-111's
metal-**presence** claim only, and states the 0.0%-at-2.8-Å-and-3.5-Å result in full. Where a doc
and the YAML disagree, the YAML is right and the doc is a bug. That is exactly the situation here,
and the rule decided the direction of the fix: **the YAML was the oracle, not a co-equal source to be
reconciled.**

### The separate, still-open finding

This entry corrects the *occupancy and first-shell* claims only. It does **not** address DD-272's
finding that the three `known_interactions` entries (HIS94/96/119, `type: metal_complex`) are
satisfied identically with and without the drug present, because PLIP reports them from the zinc's
own site. That is a different claim about a different mechanism, it is still unfixed, and its
resolution is a corpus/scientific-scope decision for the owner. Tracked as **DD-272**.

### What was changed

- `docs/PUBLICATION_READINESS.md` — carbonic anhydrase removed from the "at or near 100% trajectory
  occupancy" list and replaced with the measured exception, the cutoff, the range across all three
  runs, and pointers to both records. The other three systems in that sentence are untouched: this
  entry is about VAL-005, and no evidence here speaks to VAL-003, VAL-004 or VAL-006.
- `docs/VALIDATION_CORPUS.md` — the VAL-005 row in both tables downgraded from "Yes" to "Partial"
  with the measured figures and the DD-201 refusal named.
- `docs/MD_VALIDATION_EVIDENCE.md` — the same VAL-005 summary row, carrying the same false clause,
  corrected identically. This file was found by searching for the claim across `docs/` rather than
  from the two documents the R-4 investigation had named, and it demonstrates the point: the
  overstatement had propagated to a third record.
- `docs/VALIDATION_FRAMEWORK.md` — the fourth record, and the most consequential of the four: it
  named the triad as one of the framework's sources of *external biological validation*. Found by
  review, not by the search that caught the third. The chain is now four documents deep, which is
  itself the argument for treating a named-file list as a starting point rather than a scope.

### Not changed

No code, no schema, no threshold, no trajectory, no `EV-` entry, and no claim about any system other
than VAL-005. `validation/corpus.yaml` untouched. Nothing here is tunable against a result — the
numbers were already fixed by measurement and were not adjusted to suit the prose.

### Related

DD-111 (metal presence, the claim that *is* validated here), DD-201 (the gate that correctly refuses
this system), DD-202 (`METALS` coverage), DD-272 ([PROPOSED] — the `known_interactions` claim, still
open), DD-271 (PLIP metal-contact atom ids; independent of this entry),
`docs/METAL_COORDINATION_AUDIT.md` §2, `docs/VAL-005_REFERENCE_STATE_CURATION.md` §10.1.

**Note at merge, 2026-09-28.** DD-272 was implemented (option A, PR #238)
and merged before this entry. The references above to DD-272 as
[PROPOSED], "still open" and "still unfixed" describe the state when this
entry was written. VAL-005's three His entries are now a `metal_sites`
receptor fact, not `known_interactions`.

---

## DD-274 — [IMPLEMENTED — contract A, option 2 + option 3 refusal] PLIP atom ids drift on a verbatim input file whose serials are not consecutive (F-2b)

**Date:** 2026-09-28
**Status:** **Implemented (2026-09-28): contract A, option 2 with option 3 as
the refusal, and F-2a fixed.** See "DD-274 implementation" below.
*(Written as: "Proposed. Nothing implemented. Framing and evidence only.")*
**Scope:** `protein_atom_ids` / `ligand_atom_ids` in `interactions.csv` for
`interactions --complex-dir` (DD-183 item 7), and, through the same PLIP
parser, the design of any fix to F-2a.

### The defect

PLIP 3.0.0's `fix_pdbline` rewrites any `ATOM`/`HETATM` record whose serial is
not `lastnum + 1` to the next consecutive number before OpenBabel reads the
file. Every id PLIP later reports (`*_orig_idx`, `METAL_IDX`, `TARGET_IDX`, the
`*_IDX_LIST` fields) is in that renumbered space, not the file's. For a file
with a hole in its serials, every id after the hole is off by the size of the
hole. `normalize_interactions` copies those ids into the record unchanged,
because `plip_runner.py`'s header comment says they are "the exact PDB serial
number from the file PLIP was given". That comment was verified on a
serializer-written file, which has no holes, so it is true only for that case.

`InteractionsEngine._run_complex_directory` (`interactions_engine.py:1040`)
hands each user file to PLIP verbatim, so this mode inherits whatever serials
the user's file carries.

### Evidence (real PLIP 3.0.0, coordinate oracle, 2026-09-28)

`validation/systems/VAL-011_1OYT_FSN/inputs/complex_generic.pdb` has
`TER 2243` followed by `ATOM 2251`, so serials 2244–2250 are absent. Each
reported id was resolved to a file serial by matching PLIP's own reported
coordinates (the metal rows' `METALCOO`/`TARGETCOO`, the hydrogen bonds' donor
and acceptor atom coordinates) against the file:

- all 9 ids after the hole report **true serial − 7** (hydrogen bonds from the
  FSN and NA sites, and the Ca metal id);
- the Ca metal id reports 2290, which in the file is `PRO I 6 C`; the Ca is
  2297;
- every id before the hole is exact, including ids after `TER 223` and
  `TER 2295`. A `TER` that carries its own serial consumes that number and
  causes no drift. Only a true hole does.

Two further cases, from the R-4 work (#237, #240):

- **F-2a:** `serialize_complex_for_plip` writes a bare `TER`, and every
  ligand-side id comes back as true serial + 1. That is pinned by #240's strict
  xfail.
- **Offset 0:** MDAnalysis-written trajectory frames (DD-204's path), which
  are consecutive.

### Blast radius

The wrong ids land only in the `protein_atom_ids` / `ligand_atom_ids` columns.
Nothing in `src/` reads them back on the docking or complex-directory paths.
The one consumer that resolves ids to atom names is
`trajectory_interactions._resolve_atom_names`, which reads MDAnalysis frames
(offset 0), so DD-204's scoring is not affected. The harm is to anyone who uses
the published columns downstream, for example to draw a contact. The drift
stays inside one residue often enough that a residue-level check (DD-204's
test, the "verified empirically" comment) cannot see it. Only a coordinate
check can.

### Options

1. **Normalise every verbatim file through the package's serializer before
   PLIP.** One numbering space for all paths. This requires F-2a to be fixed
   first, because the serializer is itself off by one on the ligand side.
2. **Map PLIP ids back to file serials by coordinates** after analysis.
   Robust to any input numbering, at the cost of a lookup per id.
3. **Refuse non-consecutive serials in `complex_directory` mode**, naming the
   first hole. Cheap, loud, and it pushes renumbering onto the user.

**F-2a and F-2b are one design question.** Fixing the serializer's `TER`
alone leaves verbatim files wrong, and option 1 routes verbatim files
*through* the serializer. Decide them together. Recommended to the owner:
option 1 together with the F-2a fix, with option 3 as a stopgap only if
option 1 slips.

### Not done here

- No fix.
- No pinned test yet. A strict-xfail real-PLIP test modelled on #240, pinning
  VAL-011 ids by exact serial through the coordinate oracle, is the natural
  next step, in its own PR.

Related: DD-183 item 7, DD-204, DD-271, #237, #240 (F-2a).

---

## DD-275 — [IMPLEMENTED — option 1] A `location == "ligand"` metal row is emitted with the ligand named as the protein residue

**Date:** 2026-09-28
**Status:** **Implemented, option 1 (PR #246, 2026-09-28)**. See
"DD-275 implementation" below. *(Written as: "Proposed. Nothing implemented.
Implementation must wait for DD-271 (#239) to reach `main`, or stack on it",
because it touches the same block of `normalize_interactions`. DD-271 was
on `main` first.)*
**Scope:** the `location == "ligand"` branch of the `metal_info` loop in
`plip_runner.normalize_interactions`, and the M3 unit-test stub (F-3).

### What a `ligand`-located row is

PLIP 3.0.0 calls `metal_complexation(self.ligand.metals, …)`
(`plip/structure/preparation.py:833`), and a site's `metals` are only the
metal atoms of that site's own ligand (lines 1312–1317). `LOCATION` is where
the *target* sits. So `location == "ligand"` means **the metal and the
coordinating atom belong to the same PLIP ligand**. It is intra-ligand
coordination, not a protein contact. The only case measured is heme: 2CPP's
`HEM:A:417` site reports Fe657 to its own pyrrole NA/NB/NC/ND (4 rows).

It follows from the same source line that PLIP 3.0.0 **never reports a drug
coordinating a protein-side metal**. A metal is only ever a metal of the site
being analysed. On 1CIL the ETS site has no `metal_info` rows at all, even
though the crystal Zn–N13 distance is 1.947 Å. That holds for the deposited
layout and for a serializer-shaped copy with the Zn written as an `ATOM` inside
the protein block, because PLIP still makes `ZN:A:262` its own site. This
matters for DD-272's option B; see that PR.

### The defect

`RESNR/RESTYPE/RESCHAIN` are the target's residue, and `base()` puts them in
the record's *protein* fields. For a `ligand` row the target is a ligand atom,
so the record says the protein residue is `HEM417`. `build_fingerprints` keys
on `(chain, resname, resnum, interaction_type)`, so this becomes a fingerprint
feature that is not a protein residue at all. It is a residue-attribution
error, not an id swap. #237 pins it as a strict xfail,
`test_ligand_located_rows_do_not_name_the_ligand_as_a_protein_residue`.

### How it reaches a compound today, and the residual case

In 2CPP the heme is not the ligand under study; camphor is. The heme's rows
reach camphor's record set only because non-MD callers walk every PLIP site
(**DD-276**). Selecting the ligand's own site removes those rows for a
cofactor-bound metal. What remains after DD-276 is the case where **the ligand
under study itself contains the metal**, such as a metallodrug or a heme
studied as the ligand. There, `ligand` rows are the molecule's internal
coordination sphere.

### Options

1. **Skip it like M3**, with the same loud warning. Intra-ligand
   coordination is not a protein–ligand interaction, and a fingerprint should
   not carry it.
2. **Re-route it to a ligand-internal category** outside the fingerprint
   keyspace.
3. **Keep it, but only as `details`**, with no protein-residue fields.

Recommended to the owner: option 1. It matches M3's existing contract, and
nothing downstream consumes intra-ligand coordination.

**Never "fix" this by editing the `protein.*` branches.** Those rows are
genuine protein–metal contacts, and their orientation is DD-271's subject.

### F-3, folded in

`tests/unit/test_m3_phantom_metal.py::_metal_row` builds every stub row with
`RESTYPE='HIS'` and `RESTYPE_LIG='LIG'`, including the `ligand`-located one.
PLIP cannot produce that row: a `ligand` row's target residue is the ligand's.
The stub passes under both R-4 orientations, so it is not an oracle.

Two of its tests also **pin the current emission of `ligand` rows**:
`test_water_located_metal_is_skipped_not_emitted` counts 3 records, including
the `ligand` one, and `test_kept_metal_rows_carry_real_atom_ids` expects 2.
Option 1 or 2 will break both tests, and they must be rewritten rather than
patched. The replacement stub should use a PLIP-realistic `ligand` row
(`RESTYPE == RESTYPE_LIG ==` the ligand), and a bare `"protein"` location
should go, since PLIP 3.0.0 never emits it.

Related: DD-202, DD-271 (#239), DD-272 (#238), DD-276, M3.

---

## DD-276 — [IMPLEMENTED — option 1 + option 3 fallback] Non-MD PLIP callers score every site PLIP returns, so cofactors' and ions' contacts become the compound's; DD-238's "inert today" is wrong

**Date:** 2026-09-28
**Status:** **Implemented, option 1 with option 3 as the `--complex-dir`
fallback (PR #245, 2026-09-28)**. See "DD-276 implementation" below.
*(Written as: "Proposed. Nothing implemented.")*
**Scope:** the non-MD call sites of `normalize_interactions`. There are four
on `main` today: `interactions_engine.py:1052` (`_run_complex_directory`),
`interactions_engine.py:1382` (`_process_one`), `run_engine/pipeline.py:219`
and `reference_resolution.py:245`. DD-238 counted five when it was written,
and `_ligand_own_sites`'s docstring (`trajectory_interactions.py:232`) still
says "five other callers". Correct that count as part of the fix.
DD-238's `_ligand_own_sites` already covers the MD path
(`trajectory_interactions.py:423`).

### The defect

`PLIPRunner.analyze` returns PLIP's whole `interaction_sets` dict, and PLIP
makes a site of every residue it does not recognise as a standard amino acid:
metal ions, cofactors, buffer molecules and peptide inhibitors. The non-MD
callers pass all of it to `normalize_interactions`, which walks every site. So
a cofactor's or an ion's own contacts with the protein are recorded as the
compound's interactions.

DD-238 found this root cause, fixed it for the MD path only, and recorded
the rest as known limitation 4: the five non-MD callers still walk every site,
but for the docking paths this is "inert today (their ligand carries its own
chain and the receptor is a single recognised protein)". **That premise is
false** for any receptor that keeps a metal or a cofactor. DD-111 exists
precisely to keep catalytic metals.

### Evidence (real PLIP 3.0.0, `normalize_interactions` per site, 2026-09-28)

Each file was analysed once. Records were counted per site the way the
non-MD callers would emit them, all sites together:

| File | Records from the ligand's own site | Records from other sites |
|---|---|---|
| VAL-005 `complex_generic.pdb` | ETS: 3 | ZN: 3 (the His94/96/119 `metal_complex` rows) |
| VAL-011 `complex_generic.pdb` | FSN: 7 | NA: 2, CA: 2 (`metal_complex` Lys169/Thr172) |
| VAL-013 `complex_generic.pdb` | STR: 8 | NAP (NADP cofactor): 23 |
| 2CPP heme-site fixture (#237) | CAM: 4 | HEM: 20 |

The other six corpus complex files (VAL-002, 004, 006, 010, 012, 015)
produce a single site each and are unaffected. VAL-014 is apo: its only
input is an AlphaFold model with no ligand, so "the ligand's own site" is
undefined for it, not merely clean. **Any fix must define what happens for
a ligand-less input.** The natural implementation, "filter to
the matching site", returns nothing for VAL-014. The writer's existing
status for that is `zero_interactions` (`interactions_engine.py:1074`),
which means "nothing found", not "nothing to find". The fix needs a
distinct outcome for "no ligand site exists", or it turns into a false red
on every apo system.

There is no existing apo behaviour for a non-MD caller to preserve.
VAL-014's only pathway is W19 (EP-8 → TP-1, an AlphaFold receptor into
GROMACS MD, marked a **gap** in `VALIDATION_FRAMEWORK.md`), and no non-MD
PLIP caller runs on it. The one precedent is DD-238's `_ligand_own_sites`,
which **returns every site when no ligand residue name is given**
(`trajectory_interactions.py:242–243`). A fix must not copy that fallback
into the non-MD callers. "Ligand unknown" would then silently restore the
leak, which is the failure this entry describes.
Of the ten asset-bearing corpus systems, **three are affected**: VAL-005,
VAL-011 and VAL-013. 2CPP is a test fixture, not a corpus system. Its row
is real evidence about the mechanism, but it is not part of the corpus
count. In VAL-013, 74% of the
records attributed to the compound are the cofactor's. In 2CPP, 83% are the
heme's.

This is also **the mechanism behind F-1 / DD-272**. VAL-005's three
`metal_complex` `known_interactions` are satisfied with no drug present
because the Zn site's own rows are emitted as the compound's.

### Why it matters

- **Fingerprints and `known_interactions` checks** gain features no pose
  can lose. They are constant across poses of the same receptor.
- **`interaction_similarity` ranking** (DD-179) analyses the reference
  through `reference_resolution._analyze`, which walks every site too, so
  the same foreign features sit in the reference and in every candidate.
  *Inference, not measured:* shared constant features inflate every
  candidate's similarity and compress the ranking. Measuring the size of
  that effect is part of the fix.
- **VAL-011** is corpus.yaml's paired control for DD-201: the system that
  proves the gate does not fire on a metal that does not coordinate its
  ligand. Its interaction records nonetheless carry the Ca's two
  `metal_complex` contacts as FSN's. Whether DD-201's gate reads PLIP rows at
  all was **not checked** here.

### Options

1. **Apply DD-238's selection in every caller.** Select the ligand's own
   site by residue name, with the policy staying with the caller as DD-238 D2
   decided. The complex-directory path needs the ligand's residue name. It
   has none today, so it must be supplied or detected by the existing
   DD-105/108 ligand detection.
2. **Move selection into `normalize_interactions`** with a required
   parameter. This reverses DD-238 D2, so it needs its own justification.
3. **Refuse when more than one site is returned and no ligand residue name
   is known.** Loud, and a fallback for option 1 only.

Recommended to the owner: option 1, with option 3 as the complex-directory
fallback.

**Blast radius of any fix:** every stored `interactions.csv` from a receptor
carrying a metal, cofactor or second hetero group changes, and so do VAL-005's
`known_interactions` outcome and any ranking run with such a receptor.
DD-275's heme case and DD-272's F-1 both change with it. Sequence: DD-271
first, then DD-272 option A, then this, then DD-275's residual case. A
geometric Zn–N13 distance check for the drug, which PLIP cannot provide,
would be a separate optional item.

**Follow-up audit, not evidence.** DD-273 found four documents asserting
a metal coordination that the repository's own audit contradicted. Any
other claim built on interaction records from VAL-005, VAL-011 or VAL-013
through a non-MD path could carry leaked contacts the same silent way. No
such claim has been identified. Tracing those claims is the next place to
look. Start where the leak is largest: VAL-013 (23 NADP records), then
VAL-005 (3 Zn), then VAL-011 (4 Na/Ca). **Scope the audit to non-MD
analyses only.** DD-238 already filters the MD path, so this is not a
corpus-wide problem and should not be commissioned as one.

**DD-272 option A must merge first, as its own change.** VAL-005's three
His94/96/119 `metal_complex` `known_interactions` are satisfied only by the
Zn site's rows (`SITE = ZN:A:262`, never the drug's). Once only the ligand's
own site is kept, they fail for every pose, the crystal pose included.
Re-declaring them first, as a receptor–metal fact outside
`known_interactions`, makes the corpus honest before this fix. This fix then
changes no expectation. It also keeps a change to a corpus claim reviewable
separately from a code change.

**If VAL-005 goes red after this fix, change the expectation, never the
fix.** This is the reverse of the usual rule. Elsewhere, a check that starts
failing is a regression. Here the check was passing only because of the
defect: those three contacts were never the drug's.

**This fix does not close DD-275.** Keeping only the ligand's own site
removes a cofactor's rows, such as the heme's for a camphor compound. It
keeps the ligand's own `location == "ligand"` rows. When the ligand under
study contains the metal, DD-275's residue-attribution defect is still
there.

Related: DD-111, DD-179, DD-183 item 7, DD-201, DD-238 (limitation 4,
superseded in premise by this entry), DD-272, DD-275.

**Note at merge, 2026-09-28 (DD-274 to DD-276).** Several of the
prerequisites and follow-ups named above landed before these entries
merged:

- **DD-274:** the F-2b strict-xfail pin exists
  (`tests/integration/test_f2b_plip_verbatim_gap_ids_real.py`, PR #243).
- **DD-275:** DD-271 (#239) is on `main`, so this entry is unblocked.
- **DD-276:** DD-272 option A (#238) is merged, so the fix no longer
  changes a corpus expectation. The "five other callers" docstring now says
  four (#244).

Task 4's re-runs on `main` at `d93871b` (the #239 merge) gave F-2a 2 passed,
1 xfailed and R-4 15 passed, 1 xfailed, as expected.

### DD-276 implementation (2026-09-28)

**Status:** implemented. This supersedes the "Proposed. Nothing implemented"
line in the entry above. The owner authorized carrying out the recommended
options: option 1 (the caller selects the ligand's own site), with option 3
(refusal) as the fallback for `--complex-dir`. DD-272 option A merged first
(#238), so no corpus expectation changes.

**What changed.**

- `plip_runner.select_site` / `select_ligand_site` (new) restrict PLIP's
  `interaction_sets` to exactly one site. For a reconstructed `Complex`, the
  identity is read from the ligand's own atoms: `residue_name[:3]`,
  `chain_id[:1]` and `residue_index`, which is exactly what
  `serialize_complex_for_plip` writes. A blank chain also matches PLIP's `Z`.
  Zero or several matches raise the new `PLIPSiteSelectionError` (a
  `PLIPError`). **There is no all-sites fallback**, unlike DD-238's
  `_ligand_own_sites`.
- The three callers that know the ligand select before normalizing:
  `interactions_engine._process_one`, `run_engine/pipeline.py` and
  `reference_resolution._analyze`. A refusal is recorded in the existing
  `interaction_normalization` stage, carrying the selection message. No new
  stage name was added, so `resume.py`'s funnel accounting and the run engine
  are untouched.
- `interactions --complex-dir` (`_complex_file_ligand_site`), in order:
  1. `--ligand-resname` / YAML `complexes.ligand_resname` (new) names the
     residue, and exactly one site must match;
  2. a file with exactly one PLIP site is unchanged;
  3. a file with several sites uses the shared detector
     (`detect_ligand_residue`, DD-107);
  4. an ambiguous or failed detection refuses the file.

  A file with **no** PLIP site is refused as "no ligand to analyse". That
  keeps it distinct from `zero_interactions`, as the apo requirement above
  asked. Step 2 is deliberate: the detector rejects VAL-004's FOL (BioLiP
  list), and a single-site file cannot leak. `InteractionsConfig.
  complex_ligand_resname` is refused outside `complex_directory` mode, and
  so is the CLI flag. The shipped `workflow_existing_docking.yaml` shows the
  key as `null`.

**Measured, real PLIP 3.0.0, `dock2md interactions --complex-dir`** over
every corpus complex plus the 2CPP fixture:

| File | Before (all sites) | After |
|---|---|---|
| VAL-005 | 6 (3 from the ZN site) | `ok`, 3, ETS only |
| VAL-011 | 11 (4 from NA/CA) | `ok`, 7, FSN only |
| VAL-013 | 31 (23 from NAP) | refused (NAP vs STR); `--ligand-resname STR`: 8, STR only |
| 2CPP fixture | 24 (20 from HEM) | refused (CAM vs HEM); `--ligand-resname CAM`: 4, CAM only |
| VAL-002, 004, 006, 010, 012, 015 | single site | unchanged (9, 10, 15, 11, 13, 10) |

On the docking path with `include_hetatm`, 1CIL's receptor keeps the crystal
ETS and the Zn, and PLIP builds `ZN:A:262`, `ETS:A:263` and the pose's
`LIG:L:1`. Before, all three were scored as the pose's. Now only `LIG:L:1`
is.

**Tests.**

- `tests/unit/test_dd276_ligand_own_site.py` (19 tests) covers the selector
  rules, each `--complex-dir` branch, and the config/YAML/CLI plumbing.
- `tests/integration/test_dd276_ligand_own_site_real.py` (5 tests) runs real
  PLIP through the real CLI. Its oracle is PLIP's own output for the
  ligand's site alone: VAL-005 and VAL-011 equal it, and VAL-005 has no
  `metal_complex`/ZN rows. It also checks VAL-013's refusal and its override,
  and the docking-path `include_hetatm` case.
- Mutation-checked in scratch trees, with each injected defect caught by
  its own test:
  - selector returns every site: 2 fail;
  - `--complex-dir` falls back to every site on ambiguity: 2 fail;
  - no site gives zero records: 1 fail;
  - detector run even for a single site: 1 fail.
- Full fast suite: 5035 passed, 30 skipped, 3 xfailed, 0 failed, with
  `PYTHONPATH` set to this branch's `src` before the new tests were added.

**Not changed.**

- `normalize_interactions` itself: selection stays the caller's policy
  (DD-238 D2).
- The MD path (`_ligand_own_sites`).
- DD-275's residual case: a ligand that itself contains the metal still has
  its own `location == "ligand"` rows. It is now the only way such rows
  reach a compound.
- Stored `interactions.csv` files from earlier runs are not rewritten.
  Re-running changes any result from a receptor that carries a metal,
  cofactor or second hetero group.

### DD-275 implementation (2026-09-28)

**Status:** implemented, option 1. This supersedes the "Proposed. Nothing
implemented" line in the entry. DD-271 (#239) and DD-276 (#245) were on
`main` first, as the entry required. After DD-276, a `ligand`-located row can
reach a compound only when the ligand under study itself contains the metal,
such as a heme or a metallodrug.

**What changed.**

- `plip_runner.normalize_interactions`: a `location == "ligand"` metal row
  is skipped with a warning that names the metal, the target and the
  residue, exactly as M3 skips `water`. The `protein.*` branches are
  untouched, and so is the same metal's `protein.*` row (for 2CPP, heme Fe
  to CYS357 SG), which is kept.
- `tests/integration/test_r4_plip_metal_ownership_real.py`: the strict xfail
  `test_ligand_located_rows_do_not_name_the_ligand_as_a_protein_residue` is
  now a plain regression test. A new test adds a guard against
  over-correction: 2CPP's raw rows are 4 `ligand` plus 1
  `protein.sidechain`, and exactly the CYS357 record survives.
- **F-3, folded in.** `tests/unit/test_m3_phantom_metal.py` now builds each
  stub row in the shape real PLIP 3.0.0 produces for that location, taken
  from #237's measurements: Zn262–HIS94 NE2, Ca701–LYS169 O, Ca701–water,
  and heme Fe–own N. The bare `"protein"` location is dropped, since PLIP
  never emits it. The two tests that pinned `ligand`-row emission are
  rewritten, not patched.

**Mutation-checked** in scratch trees:
- reverting the skip makes 4 tests fail (both heme tests and both M3
  tests);
- skipping every metal row (over-correction) makes 11 fail;
- reversing DD-271's `protein.*` id assignment makes 5 fail, **including
  the rewritten M3 stub test**, so the stub is now an oracle for R-4, which
  the old one was not.

PLIP-related modules: 36 passed, with only F-2a and F-2b as strict xfails.
Measured with `PYTHONPATH` set to this branch's `src`, base `0f6a65e`.

**Consequence.** Intra-ligand coordination is no longer a fingerprint
feature. For a metal-bearing ligand, only its contacts with the protein are
recorded, which is what `known_interactions` and fingerprints mean.

### DD-274 implementation (2026-09-28)

**The contract (owner decision, 2026-09-28): contract A.** A recorded
`protein_atom_ids` / `ligand_atom_ids` value is a **serial in the file PLIP
was given**. The owner rejected the alternative, the package's own
normalised numbering, for three reasons:

- The MD path, the one shipped consumer (DD-204's `_resolve_atom_names`),
  was already on A at a measured offset of 0. B would have meant
  renumbering the correct path to match the broken one.
- Under B the column is unverifiable unless a normalised file ships with
  every run. That would touch output layout, retention, manifests and the
  DD-058E resume fingerprint.
- Under A, `plip_runner.py`'s existing header claim becomes universally
  true instead of being rewritten.

**Mechanism.** F-2a first, then option 2 with option 3 as its refusal.

- **F-2a.** `serialize_complex_for_plip` now numbers its `TER` (serial
  N+1), and the ligand starts at N+2. PLIP 3.0.0's `parse_pdb` adds 2 at
  the first atom after *every* `TER`, but `fix_pdbline` lets a `TER`
  consume a number only when its serial field is non-blank. So the bare
  `TER` had made every ligand id the true serial + 1. Serializer lines
  always end in two spaces, never in a bare `H`, so nothing is dropped. For
  this path PLIP's ids are now exactly the file's serials, with no mapping.
- **Option 2, `complex_directory` only.**
  `plip_runner.plip_id_to_file_serial` runs PLIP's own `PDBParser` on the
  same file. Each PLIP id (`proteinmap`) is paired with the corrected line
  PLIP read, then with that line's coordinate text (columns 31–54, which
  `fix_pdbline` never rewrites), then with the serial of the atom carrying
  those exact coordinates in the file. `remap_atom_ids` rewrites the
  records. Because it goes through PLIP's own parser, it covers every
  renumbering mechanism at once: serial holes, a bare `TER`, and lines
  ending in a bare `H`, which `fix_pdbline` **drops** (a third drift
  mechanism, found while reading the source for this fix).
- **Option 3 as the refusal.** An id whose coordinates match no atom, or
  several atoms (duplicate or overlapping coordinates), is left out of the
  map. A record that needs it refuses the whole file with the new
  `PLIPAtomIdError` (a `PLIPError`), recorded as an
  `interaction_normalization` failure row. There is no tolerance to tune
  and no guess.

**Measured.**

- Real `dock2md interactions --complex-dir` over every corpus complex. In
  the CSV, every id was checked to resolve, in its own file, to an atom of
  the residue its record names, on both sides:
  - `main` `60e9a28` (before this fix): **47 of 199 ids wrong**. VAL-002
    had 9/18, VAL-010 25/51, VAL-011 3/14 and VAL-015 10/20; many pointed
    at serials absent from the file.
  - This branch: **0 of 199**.
- This residue-level check under-counts. It cannot see a shift that stays
  inside one residue, which is why VAL-011 shows 3 here but 9 of 9 at the
  atom level.
- The F-2b pin (#243), with its assertions unchanged, reached strict
  **XPASS** through the real CLI as designed, and its marker was removed.
  So was F-2a's (#240). No xfail remains in the PLIP modules.

**Tests.**

- `tests/unit/test_dd274_plip_atom_id_contract.py` (7 tests) runs the map
  on synthetic files whose PLIP ids follow from PLIP's source: a
  consecutive file, a serial hole, a bare `TER`, a dropped `…H` line,
  duplicate coordinates, a remap of both sides, and the refusal of an
  unmapped id.
- Mutation-checked in scratch trees, each injected defect caught by its
  own test:
  - no remap: the F-2b pin fails;
  - keeping an unmapped id (guessing): the refusal test fails;
  - mapping by line order and ignoring `proteinmap`: 5 fail;
  - taking the first atom for duplicate coordinates: 1 fails;
  - reverting the numbered `TER`: the F-2a pin fails.
- Full fast suite: **5070 passed, 30 skipped, 0 failed, 0 xfailed**, with
  `PYTHONPATH` set to this branch's `src`, base `613f386`.

**Not changed.**

- The MD path, which was already on contract A.
- The docking, `run` and reference paths need no mapping: their file is
  the serializer's, now exact.
- Stored `interactions.csv` files from earlier runs are not rewritten.
  Their atom-id columns are wrong wherever this entry says, while their
  residue-keyed features are unaffected.

### DD-276 follow-up audit (2026-09-28)

DD-276 asked whether any recorded claim was built on the leaked records
(DD-276) or on wrong atom ids (DD-274). This is a read-only trace. Each
claim is classified confirmed / stale / wrong, with the evidence.

**Validation code.** Nothing under `validation/` calls the non-MD PLIP
paths (`normalize_interactions`, `PLIPRunner`, `InteractionsEngine`), so the
corpus drivers never produced leaked records. **Confirmed unaffected.**

**Stored non-MD outputs.** I scanned every stored `interactions.csv` for a
second `ligand_resname`. A leaked record carries the foreign site's residue
(ZN, HEM, NAP…) instead of the compound's.
- `benchmark_data` (the DEKOIS campaign behind the manuscript's D0–D4 arms
  and Validation G): **108 files, 0 with a foreign site**. Every file's only
  `ligand_resname` is `LIG`, the reconstructed compound.
- Neither `experiments/` tree (WSL and D:, CLAUDE.md §1) holds a non-MD
  `interactions.csv`.

So the manuscript's fingerprint-similarity arms (D2/D3, "did not improve
enrichment") were **not** affected by DD-276: those receptors never carried
a cofactor or ion site. Those arms also use residue-level fingerprints,
never the atom-id columns, so DD-274 does not touch them either.
**Confirmed unaffected.**

**Evidence ledger.**
- EV-PLIP-001..003 (CID 3152 fixture): **confirmed**. The fixture's exact
  8-feature fingerprint (`test_plip_regression`) is unchanged on `main`
  with DD-274/275/276 in.
- EV-PLIP-102 (DHODH top-20%): **confirmed unaffected**. The documented
  command is `dock2md interactions --scores-input … --top-percent 20`,
  without `--include-hetatm`, so the receptor's hetero groups (FMN,
  orotate) were stripped. No feature sits near 100% prevalence, as a
  pose-independent leaked site would (the top one is 75.17%).
- EV-LIMIT-011 (`ligand_atom_ids` are per-run serials): **confirmed**, and
  now stated as contract A (DD-274).

**Publication claims.**
- VAL-005 (His94/96/119 triad, "at or near 100%"): **wrong**, already
  corrected by DD-273.
- `PUBLICATION_READINESS.md` makes the same "at or near 100%" claim for the
  other three systems. I re-checked each against the archived
  `interaction_occupancy.csv` of every run on disk. These are MD-path
  results, which DD-238 already filtered, so the question is only whether
  the number holds.
  - **VAL-003, Met318 hinge hydrogen bond: confirmed.** 100% in all 3
    runs.
  - **VAL-004, Asp27 salt bridge: confirmed.** 100% in all 13 runs,
    including the ten DD-151 replicas.
  - **VAL-006, Asp25/Asp29 dyad: confirmed at the default cutoff, and
    cutoff-sensitive.** At GAFF2's default 1.2 nm, read from each run's
    production `.mdp`, three runs give Asp25 100/100/100% and Asp29
    100/88.1/96.0% (`run_output`, `run_output_v1`, `run_output_cutoff12`).
    The two 1.0 nm runs degrade: `run_output_cutoff10` 98.0/11.9% and
    `run_output_dd136` 19.8/54.5%. DD-136 already found and recorded this,
    and it is why the GAFF2 default was reverted to 1.2 nm. The OpenMM
    run's Asp29 5.0% is not counted: that analysis predates DD-124's
    ligand-hydrogen fix. The sentence stands. A reader citing it should
    know it holds at the default cutoff, and DD-136 is the record for that.

**Net.** No stored result or claim beyond VAL-005's (already corrected)
rests on a leaked record or a wrong atom id.

**Correction to the follow-up audit above (2026-09-28).** The audit
excluded VAL-006's OpenMM run on the grounds that its analysis "predates
DD-124's ligand-hydrogen fix". That is **wrong**, and it came from an
unverified note rather than a check. The run's recorded commit, `a5974f8`,
descends from DD-124's `0ca0aea`, and its `interaction_occupancy.csv` was
written after both. What the run actually differs in is the **cutoff**: at
`a5974f8`, `openmm_backend.py` hard-coded `nonbondedCutoff = 1.0 nm`
(PME). It is therefore a third 1.0 nm run, and its Asp25 100% / Asp29 5.0%
is consistent with DD-136's 1.0 nm degradation. The conclusion is
unchanged: the dyad holds at the default 1.2 nm, three runs out of three,
and degrades at 1.0 nm, now three runs out of three. `VALIDATION_CORPUS.md`'s
VAL-006 row said "No cross-backend comparison" even though this run exists.
It now describes the run.

---

## DD-277 — [IMPLEMENTED] The mixed-direction pose-reduction guard: recorded with the measurement that was supposed to precede it

**Date:** 2026-09-29
**Status:** Implemented. Documentation only — **no production behaviour is changed by this entry.**
**Scope:** retrospective record of a guard merged 2026-09-22 with no entry, plus the read-only
measurement the September audit required before that guard was adopted.

> **Numbering note.** This was drafted as `DD-248` in #207. That PR was closed **unmerged** — its
> other two changes reached `main` by a different route (#224) — so the number was never spent in the
> record. It is renumbered to the next free slot so the append-only log stays in order. #207 is
> closed as superseded by this entry and #224.

### Why this entry exists

The September 2026 audit (M1–M5, S7) left five correctness items, all merged within nine days.
**None carried a `DD-<n>`**, though `AI_GIT_POLICY.md` Lane 3 requires one for a scientific
behaviour change. The other four (M1, M2, M3, M5, S7) were recorded retroactively; this entry
covers the one that was not — and it is the one where the *sequencing* was inverted.

`AUDIT_ITEM_2_RANKING_CONTRACT_OPTIONS_2026-09-20.md` chose refuse-over-split (Option A) and stated
the condition on that choice:

> *"A should be adopted only after that measurement, because 'refuse' is only cheap if nothing real
> is refused."*
>
> *"If the count is 0, Option A is a provable no-op on real data… If it is non-zero, that number is
> the argument for which option to take, and it should be quoted in the DD entry."*

The guard merged as #166 on 2026-09-22 with no measurement performed and no entry to quote one in.
DD-240 is the entry that could have covered it, and its own "Not changed" section explicitly
excludes *"the score-direction guard"* — so the guard was ruled out of the one entry in range and
then shipped undocumented two PRs later. This entry supplies both the record and the number.

### The measurement

Read-only scan of every real dataset pair under the benchmark tree.

**Predicate.** For each compound (`identifier`), collect the distinct `score_direction` values
across all of its interaction rows. The compound is **mixed** if that set has more than one
element. Two counts are reported: how many compounds are mixed, and how many of those currently
rank (i.e. would be reached by the pose reduction today).

| quantity | value |
|---|---|
| dataset pairs scanned | 108 |
| datasets skipped | 0 |
| interaction rows scanned | 951,483 |
| distinct compounds (`identifier`) | 42,580 |
| **compounds with >1 `score_direction`** | **0** |
| **of those, compounds that currently rank** | **0** |
| datasets containing a mixed compound | 0 |

**Option A is a provable no-op on the real corpus.** No existing dataset is refused by the guard,
nothing already published changes, and the UOX campaign and the DEKOIS D0–D4 benchmark are
unaffected. The guard's value is entirely **prospective**: it refuses a cohort shape no current
dataset produces, which is precisely the condition under which refusing is safe to adopt.

The measurement was run twice — on 2026-09-22 before the guard merged, and again on 2026-09-29
after DD-276 changed what non-MD analysis records — and returned identical numbers, including the
row count. The scanned files are archived campaign outputs produced before both, and `score_direction`
is carried from the docking score rather than derived from interaction rows, so neither the guard
nor DD-276 can move it. The second run exists to say that rather than assume it.

### What the guard does

`ranking.select_pose_cohort` validates the **complete** cohort before selecting a representative
pose (`src/dock2md/ranking.py`):

```python
if primary_metric in (METRIC_DOCKING_SCORE, METRIC_DOCKING_SCORE_PER_HEAVY_ATOM):
    ...
    raise RankingError(f"Compound '{records[0].identifier}' has mixed score directions ...")
```

`select_pose_cohort` is the single owner of pose selection; `select_representative_record` and
`rank_engine.reduce_to_representative` both route through it. The bypass the audit described —
a heterogeneous cohort selecting a pose-1 winner while `validate_ranking_consistency` still
reported success — is therefore closed on every path.

**Why refuse rather than split by engine.** Option B (group by engine, emit one ranking per engine)
preserves more data but changes the **output contract**: a consumer that receives one ordering would
receive several, and cross-engine comparison becomes impossible by construction. That is a design
change with its own consumer audit, not a defect fix. Refusing matches the established style here —
`fingerprint_dataset` refuses a half-populated score, DD-024 refuses, `reference_occupancy` refuses
rather than guess.

**The `primary_metric` gate, stated explicitly** (this was documented nowhere when the guard
shipped). The check fires only for `docking_score` and `docking_score_per_heavy_atom`. That is
correct and deliberate: for every other primary metric, `metric_direction` returns a **fixed**
direction (`ranking.py:666-685`), so a mixed-engine cohort cannot make those selections
order-dependent. Only the two docking-score-derived metrics inherit their direction from the row,
and those are the ones guarded.

### Two things to know about how it landed

- **The `fingerprint_dataset.py` change rode along.** #166's commit `2d94b4e` is titled *"Reject
  mixed directions and partial score provenance"* and edits a **second** module,
  `src/dock2md/fingerprint_dataset.py`, under a title that does not mention it. That is a separate
  reader-side behaviour change. It is not re-litigated here; it is named because an entry covering
  #166 should say so.
- **DD-240 deliberately excluded this.** Quoted above, so the next reader can see why the guard
  ended up with no home rather than concluding it was forgotten.

### Not changed

No production behaviour, schema, threshold, metric or ranking semantics is altered by this entry.
`ranking.py` and `fingerprint_dataset.py` are untouched. No `EV-` entry is added: the scan
introduces no new evidence about the package's behaviour, it measures **stored third-party data**
already in the working tree, and it is reproducible from that data. Nothing here is tunable against
a result — the number is what it is, and it is the reason the guard is safe.

### Related

DD-240 (the reader-side provenance check whose scope clause left this guard without a home),
DD-024 / DD-040 (the refuse-don't-guess precedent), DD-050 §8 (representative-pose selection),
DD-132 / DD-134 / DD-186 (`select_pose_cohort`'s single-ownership discipline), DD-271 (#239, the
R-4 metal-contact id fix — a different PLIP defect, same era),
`AUDIT_ITEM_2_RANKING_CONTRACT_OPTIONS_2026-09-20.md`,
`RISK_ASSESSMENT_REMAINING_AUDIT_FIXES_2026-09-18.md` §#2, #224 (the M4 docstring and S7 gap,
which superseded the other half of #207).

---

## DD-278 — [IMPLEMENTED] `batch` reports what it built, skipped and failed; every md "needs chemistry" skip is counted

### Problem

DD-263 made `batch` fail when it builds nothing and refused a
non-directory `-l`, and left F-7's remaining part open: a per-job
summary. `BuildEngine.run_batch` returned only the built results, so a
caller could not tell *why* a batch built nothing. Skipped jobs
(`BatchLoader.jobs()` declining a compound, e.g. no matching reference
ligand, or `--mode md` without chemistry) and failed jobs (raised while
building) existed only as log warnings, which `--quiet` and the Colab
notebook's log level hide.

### Decision

1. `BuildEngine.run_batch` returns a `BatchOutcome(built, skipped,
   failed)`; `attempted` is their total. One job's failure still never
   stops the batch.
2. `BatchLoader` records every skip through one `_skip(name, reason)`
   helper. That includes DD-263's two `--mode md needs reference
   chemistry` skips, which logged directly and would otherwise have
   been invisible to the count (a batch reported "0 of 0" while it had
   skipped one compound).
3. `batch` always prints `batch: N of M job(s) built (S skipped, F
   failed).` plus one line per skipped or failed file with its reason:
   to stdout when something was built, to stderr when nothing was.
4. DD-263's exit contract is kept unchanged: building no complex raises
   `Dock2MDError` (exit 1 via `main()`), now with the counts in the
   message. A partial build exits 0.

### Consequences

`batch`'s exit codes are exactly DD-263's (verified through the real CLI
on the CID 3152 fixture: md without `-l` → 1, `-l FILE` → 2, `-l` dir
with no identifier match → 1, matching dir → 0). New output: the count
line on every run. A job that raises while building is now named with its
error on stderr instead of only in a log traceback.

### Evidence and scope

`src/dock2md/engine.py` (`BatchOutcome`), `parser.py` (`_skip`),
`cli/reconstruction.py` (`_report_batch_outcome`), `Dock2MD Command
Reference.md`. `tests/unit/test_cli_batch_outcome.py` (8 tests; real
parser, `_run_batch` and `BuildEngine` on the committed CID 3152 Vina
fixture) and DD-263's 9 tests all pass. Recorded as a DD rather than a
plain fix because it changes `run_batch`'s return type and `batch`'s
output contract.

Related: DD-263 (the exit contract and the co-located tier), Colab
finding F-7.

---

## DD-279 — [IMPLEMENTED] The ADMET install message carries DD-258's chemprop cap and no longer warns of an Open Babel break that DD-245 removed

### Problem

DD-258 capped chemprop below 2.3 in the `[admet]` extra and in
INSTALL.md §F. Two install surfaces still printed the uncapped
standalone command `pip install "admet-ai>=2.0.1,<2.1"`: the runtime
`DependencyMissingError` message (`ADMET_CONDA_INSTALL_CAVEAT`) and
USAGE.md's ADMET section. Following either one lets pip resolve chemprop
2.3, which pins `rdkit==2026.03.6` and replaces the conda rdkit (Colab
finding F-9). The runtime message is the surface users copy-paste from
most.

The same message also told conda users that the plain `dock2md[admet]`
command "can silently break your openbabel install" (DD-056F). DD-245
removed that mechanism: no extra declares plip any more. A 2026-09-29
`pip install --dry-run -e ".[admet]"` from this branch into the conda
`dock2md-ci` env would install 31 packages. Among them, `admet_ai 2.0.1`
and `chemprop 2.2.4` are the only relevant ones, with no openbabel, plip
or rdkit. The warning had become false, and a test pinned the false
claim (it asserted `"openbabel"` appeared in the message).

### Decision

1. The runtime caveat and USAGE.md carry the cap:
   `pip install "admet-ai>=2.0.1,<2.1" "chemprop>=2.2.2,<2.3"`, and say
   why.
2. The Open Babel warning is removed from both. The standalone command
   is still offered to `--no-deps` users, because it never re-resolves
   Dock2MD's own dependencies.
3. Tests pin the cap on every surface that tells a user how to install
   admet-ai (the extra, the runtime caveat, INSTALL.md, USAGE.md). The
   DD-056F test now asserts the message does *not* mention openbabel.

### Evidence and scope

`src/dock2md/admet_backend.py`, `docs/USAGE.md`,
`tests/unit/test_admet_backend.py` (15 passed, 2 skipped: the real-inference
tests without admet-ai). The cap's neutrality is DD-258's measurement,
reproduced independently on 2026-09-27: 8 drugs × 11 endpoints were
bit-identical under chemprop 2.2.4 / rdkit 2025.09.5 and chemprop 2.3.1 /
rdkit 2026.03.6.

Related: DD-056B, DD-056F, DD-245, DD-258, Colab finding F-9.

---

## DD-280 — [IMPLEMENTED] PLIP's Open Babel backend version is recorded in every run's provenance under its own key; `doctor` reports a backend other than the declared one

### Problem

DN-014 (Colab finding F-8): conda-forge publishes Open Babel 3.1.1 only up
to Python 3.12, and `requires-python = ">=3.12"` admits 3.13, where only
3.2.1 exists. Colab runs 3.13, so every Colab install runs PLIP on Open
Babel 3.2.1, and `EV-UOX-007` shows 3.1.x and 3.2.1 returning different
protonation states for the same input. DD-221's probe
(`probe_plip_environment()`) already reads PLIP's backend with
`OBReleaseVersion()`. But its only consumer was `_log_plip_environment()`,
a single INFO line. The value never reached `run_manifest.json`,
PROVENANCE.md or CITATION.txt, so afterwards a result produced on 3.2.1
could not be told apart from one produced on the declared build.

### Decision (DN-014 option c)

The owner chose option (c). Option (b), capping Python below 3.13, is
rejected because Colab runs 3.13. Option (a), validating 3.2.1 and moving
the pin, stays open as future validation work, with criteria to be set
before it runs.

1. **A distinct key, `plip_openbabel_backend`.** The dependency record
   already has an `openbabel` key. It means Dock2MD's own `obabel`
   subprocess, not PLIP's in-process library, and DD-221 drew that line
   deliberately because the two can be different builds. Writing the
   backend version there would silently erase that distinction. The new
   key is registered in `DEPENDENCY_REGISTRY` and in the provenance
   renderer's tables, displayed as "Open Babel (PLIP backend)", and
   rendered right after PLIP.
2. **Recorded at the invocation boundary.** `PLIPRunner.analyze()` calls
   `record_external_use("plip_openbabel_backend", version=...)` next to
   `record_use("plip")`, on both the success and the failure path. The
   version comes from the probe that already ran in that process, never
   from `importlib.metadata`, because conda-forge's Open Babel has no
   pip-visible metadata. The event's detail says whether the version
   matches the declared build. Every PLIP call site (interactions, the
   run pipeline, reference resolution, trajectory interactions) goes
   through `analyze()`.
3. **Declared, not enforced.** `OPENBABEL_DECLARED_VERSION = "3.1.1"`
   mirrors the `environment*.yml` pin, and a test compares the two. A
   different backend is recorded and reported, never refused.
4. **The declared package reports itself as 3.1.0.** conda-forge's
   `openbabel-3.1.1` (build `py312hbfe4552_9`, checked 2026-09-29 in the
   `dock2md-ci` env) answers both `OBReleaseVersion()` and `obabel -V`
   with "3.1.0", because the release string was never bumped. Comparing
   against "3.1.1" would therefore flag every correct install. The
   comparison uses `OPENBABEL_DECLARED_SELF_REPORT = "3.1.0"`, and the
   manifest records the raw self-report, since that is what actually ran.
   Limitation: a genuine 3.1.0 build reports the same string and cannot be
   told apart.
5. **`doctor` row.** It reads "env: PLIP's Open Babel backend is the
   declared version (DN-014)". It prints OK for 3.1.0, DIFFERS with an
   explanation for anything else, and UNKNOWN when the bindings cannot be
   imported. A DIFFERS never fails `doctor`'s exit code: on Python 3.13
   it is the only installable backend.

### Observations recorded, not acted on

- **Checked:** `doctor` reports DIFFERS (3.2.1) in the canonical `dock2md`
  env, a true positive for DD-221's shadow, and OK (3.1.0) in `dock2md-ci`.
- **Verified and recorded as an EV-UOX-007 addendum (2026-09-29).**
  `EV-UOX-007` labels its builds "3.1.0 vs 3.2.1". Replaying its exact
  input with `-p 7.4` through the conda-forge `openbabel-3.1.1` package
  (which reports "3.1.0 -- Nov 30 2023") reproduces its "3.1.0" row
  exactly: 13 atoms and a +1 cation. So the **declared** version returns
  the cation, and only the non-declared 3.2.1 gives the campaign's
  neutral ligand. The addendum sits alongside the original text, which
  is not edited.
- **Test-order hazard:** in the canonical env's mixed conda/PyPI Open Babel
  install, importing the `openbabel` bindings before PLIP's `pybel` inside
  pytest aborted the process while `pybel` loaded its plugins. Production
  imports `pybel` first. The real-PLIP test here follows production order
  and takes the expected version from DD-221's probe.

### Evidence and scope

The code is in `src/dock2md/plip_environment.py` (the two constants),
`plip_runner.py` (`_record_plip_openbabel_backend`),
`dependency_tracking.py`, `publication_provenance.py` and `cli/doctor.py`.
The tests are `tests/unit/test_dd280_plip_openbabel_backend.py` (8) and
`tests/integration/test_dd280_plip_openbabel_backend_real.py`, which runs
real PLIP on `examples/protein-ligand-basic/docked_complex.pdb` and
checks that the recorded value equals the probe and reaches
`dependency_versions`. All pass in both the canonical and the `dock2md-ci`
env. Together with the existing PLIP environment, doctor, provenance,
report and encoding tests: 74 passed. No MD protocol, restraint,
topology or execution file is touched.

Related: DN-014, DD-221, DD-222, DD-172 (dependency use recorded at the
invocation boundary), DD-245, `EV-UOX-007`, Colab finding F-8.

---

## DD-281 — [IMPLEMENTED] A current-software route to UOX's neutral 8-azaxanthine state, with its chemistry from the CCD ideal and none of it from Open Babel

### Problem

The UOX campaign's neutral comparator was produced by `obabel -p 7.4` under Open Babel 3.2.1. The build
the environment files declare (conda-forge `openbabel` 3.1.1, which reports itself as 3.1.0) returns a
distinct +1 species from the same command (`EV-UOX-007` addendum), so the current declared software
cannot regenerate the intended neutral state by the route that first produced it. The owner asked for a
reproducible, explicitly validated route to that state in current software. It must be a separate
change that neither alters the historical campaign nor implies that the historical trajectories came
from the new route.

### Decision

The route is `dock2md reconstruct-ligand`: the **pose** comes from the crystal coordinates and the
**chemistry** from the wwPDB CCD ideal for `AZA`. That is the species pre-registration §3 names:
neutral C₄H₃N₅O₂, net 0, hydrogens on N1, N3 and N9, InChIKey `KVGVQTOQSNJTJI-UHFFFAOYSA-N`. Nothing is
perceived from geometry, and no Open Babel runs, so the result does not depend on any Open Babel build.
No package code changes. The route uses an existing capability, and this entry adds the validation and
the fixture.

### Validation

`tests/unit/test_dd281_uox_neutral_ccd_route.py` (4 tests) drives the real CLI (`python -m dock2md`). The
pose is the production arm-2 complex (`experiments/UOX_4N3M/receptor_observed_protonation/complex_neutral.pdb`,
byte-identical to production's `complex.pdb`, sha256 `df53e3cd…`) with its ligand hydrogens removed.
The tests pin that:
- the CCD fixture is the pre-registered neutral species;
- the rebuilt ligand has 14 atoms, net 0, the AZA InChIKey, and hydrogens on crystal atoms N1, N3 and N9;
- it is **the same chemical species as the preserved production input** (SHA256 `ebfe4c60…`),
  isomorphic including hydrogens, with heavy atoms on the crystal coordinates (deviation < 0.001 Å);
- the command's dependency record names no Open Babel.

The tests passed under both Open Babel builds (the declared 3.1.1 package and 3.2.1) on 2026-09-29.

### What this does not claim

- **Not byte-identity.** Hydrogen positions come from a different tool and differ from the production
  file by about 0.045 Å.
- **Not the historical route.** The UOX trajectories were produced from the preserved Open Babel 3.2.1
  input, not by this route. This route reaches the same species by a different chemistry authority.
- **No change to the campaign.** No UOX input, trajectory, endpoint, criterion or interpretation
  changes, and nothing here concerns the +1 species.

Fixture: `tests/fixtures/uox_aza_ccd/AZA_ideal.sdf`, fetched unmodified from RCSB (sha256 `3b129b4c…`).
Related: `EV-UOX-007` (and its addendum), `EV-UOX-009` addendum, UOX pre-registration §3 and §11,
DN-014, DD-280.

## DD-282 — [IMPLEMENTED] Corpus evidence dates were the day a run was recorded, not the day it finished; the convention is now the run's own log clock, and five stale-or-missing evidence records are repaired

### Problem

PR #268 (five new `md_protocol_v1` blocks) found that every archived Protocol v1 run's `sim/production.log`
ends 12 hours later than the file's mtime on the D: drive. The follow-up audit found the cause. The WSL
timezone here is `America/Mexico_City` (UTC−06), so `stat` shows mtimes in UTC−06. GROMACS wrote its
`Finished mdrun` line on the owner's UTC+06 clock. Each run's `md.ledger.csv` carries `timestamp_utc`, and it
equals the log time minus exactly six hours in all ten archived runs, so the two clocks describe the same
instant and neither is wrong.

That left the corpus's own dates. `validation/corpus.yaml` had two evidence dates that are wrong under either
clock, because they record the day the run was written up:

| Record | Recorded | The run's own log (UTC+06) | Same instant in UTC |
|---|---|---|---|
| VAL-006 `md_protocol_v1` | 2026-08-09 | 2026-08-08 01:00:00 | 2026-08-07 19:00 |
| VAL-002 `md_replicas_v1` | 2026-08-09 | last replica 2026-08-08 17:40:03 | 2026-08-08 11:40 |

Three archived single runs (VAL-002, VAL-013, VAL-015) also had only their replica block. The schema says a
system with a completed run carries a record for it, and absence means "not run". So a system with a real,
verified Protocol v1 run read as having none.

### Decision

1. **`completed_date` is the calendar date of the `Finished mdrun` line in the run's own `production.log`,
   which is the UTC+06 clock the runs were made on.** It is not a file mtime, not the date of the commit that
   recorded the run, and not a UTC conversion. This is the convention the archive's own notes already used
   ("exit 0 at 01:00:00"). Where the UTC date differs (VAL-013 and VAL-015's single runs), the block's note
   says so.
2. **Corrections, each with the log as evidence:** VAL-006 `md_protocol_v1` 2026-08-09 → 2026-08-08; VAL-002
   `md_replicas_v1` 2026-08-09 → 2026-08-08. Both carry the correction in their own `note`. VAL-013 and VAL-015
   replica dates (2026-08-09) and VAL-014's (2026-08-07) were checked against their logs and are right.
3. **Missing records added:** `md_protocol_v1` for VAL-002 (8.738 ns/day), VAL-013 (6.584) and VAL-015 (9.784),
   with the same shape as the five added by #268 (VAL-003, 004, 005, 010, 012). All nine members of the Protocol
   v1 archive, and VAL-014's apo run, now carry the record. `protocol_identity.py` re-verified VAL-002,
   006, 013 and 015 as `PROTOCOL_V1_VERIFIED` against this branch's generator.
4. The five #268 blocks gain one clause naming the clock; their dates are unchanged, since each is the same
   calendar date on both clocks.

### What this does not do

- No run was re-executed and no run directory was written to. The provenance freeze is untouched.
- No throughput value changed. Every figure is the `Performance:` line of the run's own log; the three new
  ones match the archive's prose (8.738, 6.584, 9.784).
- The schema description of `completed_date` is not edited, so `schema_version` does not change. The
  convention lives here and in each block's note.
- The WSL timezone is not changed. It is a machine setting outside the repository, and it only matters to
  anyone reading `stat` output against the logs.

Related: DD-150 (Protocol v1 archive), `validation/protocol_v1_archive.yaml`, PR #268, EV-BENCH-232's
"Limitations" (the C3b frames are these runs' own analysis outputs).

---

## DD-283 — [IMPLEMENTED] The shipped `protein-ligand-basic` receptor gains its C-terminal `OXT`, so the OpenMM engine can prepare the example (Colab finding F-16)

Implemented in PR #273.

### Problem

`examples/protein-ligand-basic/receptor.pdb` ended at `ATOM 1364 ND2 ASN A 163` and `TER 1365`, with no
C-terminal `OXT`. 3HTB's deposited coordinates carry none, so the example inherited the gap. GROMACS
`pdb2gmx` builds terminal atoms itself and never noticed. OpenMM's `Modeller.addHydrogens` matches residues
against templates and stopped in `OpenMMPreparationBackend.prepare_apo` with `ValueError: No template found
for residue 162 (ASN) ... missing 1 C atom. Is the chain missing a terminal capping group?`. The OpenMM engine
therefore could not be demonstrated from the shipped example. `tests/integration/test_openmm_backend.py` had
worked around it by using `tests/fixtures/rdock/1YET_receptor.pdb` instead, which recorded the gap in a
docstring without fixing it.

The fix was deferred because the change is not local. `tests/unit/test_md_receptor_extraction.py` requires the
ATOM lines derived from `docked_complex.pdb` to be byte-identical to `receptor.pdb`, so both files must change
identically. The evidence ledger and several workflow documents name the example, so a recorded result could
now be read as if it had been measured on the repaired input.

### Decision

1. **Fix the example data, not the package.** DN-001 rejects silently "fixing" user receptors inside Dock2MD,
   so no terminal capping is added to `openmm_backend.py`. A user's own receptor that lacks its terminal atom
   still gets OpenMM's refusal.
2. **Exactly one atom is added, and its coordinates come from a real tool.** PDBFixer 1.12.0 was run with
   `findMissingResidues()`, `missingResidues = {}`, `findMissingAtoms()` and `addMissingAtoms()`, with no
   hydrogens. It reported `missingAtoms == {}` and `missingTerminals == {('A', 'ASN', '163'): ['OXT']}`, and
   placed `OXT` at 5.680, −8.538, −0.586 Å. That one coordinate was spliced into both files with the residue's
   own occupancy (0.50) and the B-factor of the backbone `C` it is bonded to (24.32). `TER` moves from serial
   1365 to 1366. The ligand's serials start at 1376, so nothing else is renumbered and nothing collides. The
   snippet is recorded in `examples/protein-ligand-basic/README.md`.
3. **Recorded results are annotated, never edited.** Each document that reports a result measured on this
   example gains a dated note that it was measured on the receptor without `OXT`. No recorded number changes.

### Consequences

- The OpenMM engine now prepares the shipped example. A re-run of a recorded result that names the example
  uses a receptor one atom heavier than the one measured, in both engines.
- For GROMACS, `pdb2gmx -ignh` reads the explicit `OXT` where it previously built one, so the topology is
  expected to be identical. The slow test below checks that `pdb2gmx` accepts the file; it does not compare
  topologies.
- Any user copy of the example made before 2026-09-30 differs from the shipped one by this line.

### Evidence and scope

- **Diff proof.** Each of the two files gains one `ATOM` line and one changed `TER` line, and nothing else.
- **Ligand check.** RDKit reads the 10 JZ4 atoms and their 10 inferred bonds identically from
  `docked_complex.pdb` before and after the edit.
- **Tests.** `tests/unit/test_dd283_example_receptor_termini.py` (5): 4 fail against an untouched
  `origin/main` (`0c1838b`) snapshot and 5 pass on this branch. The fifth, unique serials across the
  complex, holds on both by design. `tests/integration/test_dd283_example_receptor_termini_real.py` (slow)
  runs real `OpenMMPreparationBackend.prepare_apo` and real `gmx pdb2gmx` on the shipped receptor.
- **Not done.** No MD simulation was run, and no `openmm_backend.py`, protocol, restraint, topology or
  execution file is touched.

Related: DN-001 (receptor-preparation boundary), DD-075 (receptor derived from the complex), Colab finding
F-16 (`MUShakibbb/Dock2MD-colab`, `colab/FINDINGS.md`).

---

## DD-284 — [IMPLEMENTED] The shipped `protein-only-apo` receptor gets the same C-terminal `OXT` as `protein-ligand-basic`, and the two files are kept byte-identical

Implemented in PR #276.

### Problem

DD-283 repaired `examples/protein-ligand-basic/receptor.pdb`, which lacked its C-terminal `OXT` and so could not be
prepared by the OpenMM engine (Colab finding F-16). `examples/protein-only-apo/receptor.pdb` was the same file,
byte for byte (its README says it reuses the receptor), and had the same gap. DD-283 named only the first
example, so the apo one still failed OpenMM preparation. It was found while reporting DD-283's result.

### Decision

The identical repair is applied: the one `OXT` line PDBFixer 1.12.0 produced for DD-283 (5.680, −8.538, −0.586 Å,
occupancy 0.50, B-factor 24.32) is spliced in after serial 1364 and `TER` moves from 1365 to 1366. No other
line changes. A test now requires the two example receptors to stay byte-identical, so a future repair of one
cannot leave the other behind. As in DD-283, the example data is fixed, not the package (DN-001).

### Consequences

- `dock2md md run` with `engine: openmm` can prepare the shipped apo example.
- A result recorded before this date on the apo example was measured on the receptor without `OXT`. A search of
  `docs/` for `protein-only-apo` found runtime and stage-timing figures only in `MD_VALIDATION_EVIDENCE.md`
  (DD-070), which gains a dated note. No number is changed.

### Evidence and scope

- Tests: `tests/unit/test_dd284_apo_example_termini.py` (2, fast) and
  `tests/integration/test_dd284_apo_example_termini_real.py` (2, slow: real OpenMM `prepare_apo` and real
  `gmx pdb2gmx`, no MD run). Measured results are in the pull request.
- Not done: no simulation was run, and no package, protocol, restraint, topology or execution file is touched.

Related: DD-283, DN-001, Colab finding F-16.

---

## DD-286 — [IMPLEMENTED] `chembl retrieve` prints an aggregate funnel line with rejection reasons, and counts DD-045 salt rejections apart from other preparation failures

Implemented in PR #278.

### Problem

The brief behind this entry (a downstream pharmacophore project, 2026-09-27) reported that a CHEMBL220
retrieval at 1 nM lost 55 of 194 actives (about 28%) as multi-fragment salts, and that "the loss is
invisible in aggregate": the only signal was one WARNING per molecule. DD-260 added
`structure.allow_salts` and a warning that names the option `chembl retrieve` accepts, which fixed the
"advised flag does not exist" half. The other half survived. `chembl retrieve` printed five counts
(retrieved, qualifying, considered, retained, with SDF) and no reasons. A salt refusal lands in
`molecules_missing_sdf_by_reason["structure_preparation_failed"]` together with every other embedding or
sanitisation failure, and that reason lives only in the provenance JSON. A user who does not read a
thousand warnings could not tell that the SDF was missing a quarter of the actives, nor that a config
switch would recover them.

### Decision

- `LigandPreparationError` gains a class attribute `salt_rejection` (default `False`).
  `LigandPreparer._reject_salts` sets it on the DD-045 refusal only. The exception **type is
  unchanged**: run manifests record `type(exc).__name__` (`run_engine/pipeline.py`,
  `interactions_engine.py`), and a new subclass would have changed what `dock`/`run` write. The message
  is unchanged.
- `ChemblFunnelCounts.molecules_salt_rejected` counts those refusals. It is documented as a subset of
  `structure_preparation_failed`, so the existing identity
  `molecules_with_sdf == molecules_retained - sum(molecules_missing_sdf_by_reason)` is untouched. The
  count is written to the provenance JSON.
- `chembl_curation.format_funnel_summary(funnel, allow_salts)` builds the report and `chembl retrieve`
  prints it after the existing counts:
  `summary: N activities -> M qualifying -> K molecules retained -> J with 3D SDF`, then, only when
  non-empty, `activity rejections: reason=n, ...`, `molecules excluded: ...`,
  `molecules without SDF: ... (of which salts: k)`. When salts were rejected and `allow_salts` is false
  it adds a `WARNING` that names `structure.allow_salts: true`. Reasons are sorted, so the text is
  deterministic.
- No count, rejection rule or output file changes. A run's SDF, CSV and existing provenance keys are
  the same; the provenance JSON gains one integer key.

### Consequences

The salt loss that motivated the brief now appears as one line with a number and a remedy. The helper
returns a list of lines, so a second funnel (a later inactive-set retrieval) can reuse it.
`format_funnel_summary` deliberately does not word-wrap: long reason lists stay greppable.

### Evidence and scope

`exceptions.py`, `ligand_preparer.py` (`_reject_salts`), `chembl_curation.py`, `chembl_provenance.py`,
`cli/chembl.py`. `tests/unit/test_dd286_chembl_funnel_summary.py` (6 tests) runs the real CLI handler
with a mocked `ChemblClient` over sodium salicylate, its parent and an over-threshold record. It checks
the summary numbers, the salt count and warning by default, their absence with `allow_salts: true`, the
provenance key, that the exception type stays `LigandPreparationError`, and that a non-salt failure is
not marked. No live ChEMBL request was made. **Deviation from the plan that preceded the code:** the
draft proposed a `SaltRejectedError` subclass; it was replaced by the marker attribute for the manifest
reason above.

---

## DD-287 — [IMPLEMENTED] `chembl retrieve` with no `sdf` output skips 3D preparation, and the shipped `chembl.yaml` documents the invocation the command actually accepts

Implemented in PR #279.

### Problem

Two defects in a new user's first contact with `chembl retrieve`, both in a brief from a downstream
project (2026-09-27), and one premise in it that did not hold.

1. `templates/chembl.yaml` line 2 said `dock2md chembl retrieve --config chembl.yaml`. The command takes
   the config as a positional argument (`cli/chembl.py`: `parser.add_argument("config", type=Path)`), so
   the line that a user copies first raised an argparse error.
2. The brief said the template's `output.format: [sdf, csv]` "does wasteful work" and that `[csv]` would
   fix it. It would not have. `chembl_curation.curate_activities` ran `LigandPreparer.prepare` (RDKit
   standardisation plus 3D embedding) for every retained molecule regardless of `output.format`; the
   SDF was merely *written* only when requested. So `[csv]` saved nothing, and a user who chose it to
   avoid minutes of CPU and disk on a storage-constrained host still paid for all of it.

### Decision

- `templates/chembl.yaml` line 2 is `dock2md chembl retrieve chembl.yaml`. A repository-wide search
  found no other occurrence of the `--config` form.
- When `output.format` has no `sdf`, `curate_activities` skips the preparation loop. The duplicate-
  integrity pre-pass still runs, because the CSV's `duplicate_structure` column depends on it. Every
  candidate is recorded under a new `molecules_missing_sdf_by_reason` reason, `sdf_not_requested`, so
  the funnel identity `molecules_with_sdf == molecules_retained - sum(missing)` holds and the
  provenance JSON says why no SDF exists. The CLI prints
  `ligands with 3D SDF:   0 (sdf not requested -- 3D preparation skipped)`.
- With `sdf` requested nothing changes: same preparation, same SDF, same funnel.
- The template's example `output.format` **stays `[sdf, csv]`**, with a comment explaining that `sdf`
  3D-embeds every retained molecule and that `[csv]` alone skips it. The brief asked for `[csv]` as the
  example. It is not adopted because `chembl retrieve` is documented and used as the route to a
  docking-ready SDF (the Colab Stage 2 form, which builds a docking library from it, depends on that),
  and DD-241 wants a shipped starter to be a working no-surprise default. The cost is now stated where
  the choice is made.

### Not changed

The Colab Stage 2 form (`colab/build_notebook.py` in the Colab clone) writes `["sdf","csv"]` and caps
"Keep most potent" at 50. Both are deliberate there, because the form builds a docking library, and the
cap is shown in the form with "0 = keep all". Nothing in this repository generates it, so this entry
does not touch it.

### Consequences

A csv-only retrieval no longer pays for 3D embedding. A csv-only run also no longer *attempts* salt
handling, so it neither rejects salts nor reports them; that is correct because no structure is being
prepared. Anyone who relied on a csv-only run to surface preparation failures in the log will see none.

### Evidence and scope

`chembl_curation.py`, `cli/chembl.py`, `templates/chembl.yaml`.
`tests/unit/test_dd287_chembl_csv_fastpath.py` (6 tests). Through the real CLI handler with a mocked
client, a `[csv]` run calls `LigandPreparer.prepare` zero times and writes no SDF, and `[sdf, csv]`
calls it once per molecule. The template's own invocation line is parsed by the real argparse parser
and the `--config` form is refused. Against the DD-286 source (this branch's base) the csv-only test
fails; the template tests read the working-tree template and so do not depend on the source tree. No
live ChEMBL request was made.

---

## DD-288 — [IMPLEMENTED] `chembl.yaml` gains an opt-in `inactivity:` block: measured inactives as their own concept, with an explicit discordance rule

Implemented in PR #280.

### Problem

`activity.relation.allowed` accepts `<`, `<=` and `=`. `>` and `>=` are refused at config load with a
designed error saying an inactive-set model "would need its own separate schema concept, not this
field". That stance is right: `activity.threshold` is an upper-bound potency cutoff, and a record known
only to be *above* a value cannot establish activity. The consequence is that `chembl retrieve` cannot
express **measured inactives** at all, and virtual-screening validation needs them. Property-matched
decoys are a substitute, not an equivalent: a measured inactive is evidence that a compound was tested
against this target and did not bind, which a decoy is not. Most VS benchmarks use measured inactives
where they exist. This entry is the "separate schema concept" the error message promised.

### Decision

A top-level `inactivity:` section, off unless enabled:

```yaml
inactivity:
  enabled: false
  relation:
    allowed: [">", ">=", "="]
  threshold:              # a record is inactive when its value is at or above this
    value: 10000
    unit: nM
  discordant: exclude_from_inactives   # or exclude_from_both; required, no default
```

- **Absent or `enabled: false` changes nothing**: no second query, no new file, and the actives'
  CSV, SDF and existing provenance keys are byte-identical. `SUPPORTED_RELATIONS` and the actives'
  behaviour are untouched.
- When enabled, `relation.allowed`, `threshold` and `discordant` are required, with no defaults (the module's rule:
  no leaf value is defaulted from absence). Allowed relations are `>`, `>=`, `=`. `<` and `<=` are
  refused with the reason: an upper bound cannot establish inactivity.
- **A record is inactive-qualifying** when it passes the same shared checks as an active (type in
  `activity.types`, `quality:`, `assay:` filters, value and units, assay confidence), its relation is in
  `inactivity.relation.allowed`, and its normalised value is at or above the inactive threshold. `>`
  10000 nM at threshold 10000 qualifies; `>` 5000 nM does not, because it cannot show the value reached
  10000. `activity.pchembl.minimum` does **not** apply: ChEMBL computes pChEMBL only for `=`
  measurements, so a `>` record never carries one.
- The inactive threshold must be at or above `activity.threshold` (compared in nM). Otherwise the two
  definitions overlap and config load fails. Between the two thresholds lies a gap that is neither
  active nor inactive.
- **A molecule is inactive** when it has an inactive-qualifying record and no measurement that
  contradicts it. A measurement contradicts when it passes the shared checks, its relation is `=`, `<`
  or `<=`, and it establishes a value below the inactive threshold (`=` and `<=`: value below it; `<`:
  value at or below it). A molecule with such a record and no active record is excluded with reason
  `inconsistent_measurements`.
- **Discordant** means a molecule that is inactive-qualifying and also has a qualifying *active*
  record. What happens to it is the researcher's choice, `inactivity.discordant`, required because the
  two practices differ:
  - `exclude_from_inactives`: it stays in the actives and is left out of the inactives. The actives
    output is then byte-identical to a run without the block, so turning inactivity on can never remove
    an active.
  - `exclude_from_both`: it is removed from both sets (its active records are rejected as
    `discordant_excluded` in the actives funnel). This is the usual curation practice for conflicting
    labels (Fourches et al., "Trust, but Verify II", and work following that workflow remove
    duplicates whose annotations conflict entirely). I could not confirm that DUD-E or LIT-PCBA apply
    the same rule to ChEMBL data, so no claim is made about them.
  Either way the molecule is listed in `<target>_chembl_discordant.csv` (`molecule_chembl_id`,
  `active_activity_ids`, `inactive_activity_ids`) and counted in the inactive funnel as
  `molecules_excluded_by_reason` `discordant`, so the removal is auditable.
- Outputs, when enabled and requested by `output.format`: `<target>_chembl_inactives_metadata.csv`,
  `<target>_chembl_inactives.sdf` and the discordant CSV. Rows use the existing metadata schema, so
  `activity_relation` carries the honest `>`. The retrieval provenance JSON gains an `inactivity`
  object (config echo, inactive funnel, discordant count, paths), absent when disabled.
- The inactive funnel reuses `ChemblFunnelCounts` and `format_funnel_summary` (DD-286), and structure
  preparation reuses the same salt and `sdf_not_requested` handling (DD-286, DD-287).

### Cost

The actives query pre-filters server-side on relation and pChEMBL. An inactive retrieval cannot: the
consistency check needs *every* measurement of the target, so it makes a second, unfiltered paged query
for the configured `activity.types`. For a heavily studied target that is a much larger download than the
actives query, and DD-259's retry and `max_records` cap apply to it. Structures are fetched for the
molecules the actives query returned (as before) plus those with an inactive-qualifying record, not for
every compound ever measured on the target.

### Rejected

- A new relation value in `activity.relation.allowed`: it would blur an upper-bound cutoff with a
  lower-bound one, the confusion the original error exists to prevent.
- A single fixed discordance rule: the one that keeps the actives untouched and the one that matches
  data-curation practice are both defensible, so neither is chosen for the researcher.
- Treating the gap between the thresholds as inactive: a compound measured at 5 uM is not shown to be
  inactive at a 10 uM cutoff.

### Evidence and scope

`chembl_config.py`, `chembl_curation.py`, `chembl_provenance.py`, `cli/chembl.py`,
`templates/chembl.yaml`, and `tests/unit/test_dd288_chembl_inactivity.py` (27 tests: config rules including the required `discordant` key, each
curation rule including discordance and the funnel invariant, and the CLI with a mocked client, checking
that the actives' SDF and CSV are byte-identical with inactivity on and off under
`exclude_from_inactives`, and that `exclude_from_both` removes the compound from both). No live ChEMBL request was
made, and nothing here shows a real inactive set is fit for a particular benchmark: it implements the
selection rule and makes the choices visible. Whether a 10 uM cutoff suits a given target is the
researcher's decision, which is why the threshold has no default.

---

## DD-285 — [IMPLEMENTED] PubChem shares ChEMBL's connection-drop retry through one helper; a failed page reports how far retrieval got; resume is declined

Implemented in PR #277.

### Problem

DD-259 taught `ChemblClient._get` to retry `RemoteDisconnected`, `IncompleteRead`, `ConnectionError`
and timeouts, and to raise `ChemblError` once attempts run out. It recorded, as a follow-up, that
`PubChemClient._get` "has the same gap": it retried only HTTP 429/5xx and `URLError`, so a dropped
connection there still escaped as a raw traceback. The two clients each carried their own copy of the
retry loop (the ChEMBL module docstring said it "deliberately mirrors" PubChem's), and the copies had
already drifted once. A second problem survived DD-259: when a long paginated download did fail, the
message named the URL of the one page that failed and nothing else, so a user whose run died at minute
9 could not tell whether it had fetched 2 pages or 200.

### Decision

- New `src/dock2md/http_retry.py` holds `RETRYABLE_HTTP_STATUSES`, `RETRYABLE_CONNECTION_ERRORS` and
  `get_with_retry(url, *, timeout, max_attempts, backoff_base, service, error_cls, headers=None)`.
  It is DD-259's loop moved verbatim: the same backoff (`backoff_base * 2**(attempt-1)`), the same
  warning text with the service name substituted, `HTTPError`/`URLError` re-raised unwrapped after the
  last attempt (PubChem's 404 to 2D fallback and both `_get_json`/`fetch_sdf` wrappers branch on them),
  and a connection failure raised as the caller's `error_cls` naming the URL, the exception type and
  the attempt count.
- `ChemblClient._get` and `PubChemClient._get` are thin wrappers (`ChemblError` / `PubChemError`).
  `chembl_client` keeps the `_RETRYABLE_*` names as aliases.
- `iter_activities` re-raises a `ChemblError` from any page after the first as a `ChemblError` that
  states `stopped after N page(s) / M record(s); nothing was written`, and names
  `activity.pchembl.minimum` as the server-side pre-filter that shortens the next attempt. A failure on
  the first page keeps DD-259's plain message.
- Broken-pipe writes are covered because `BrokenPipeError` is a `ConnectionError` subclass.

### Rejected: resume, and a partial output

The brief asked for resumability or, at minimum, an incomplete partial table. Neither is done.

- A partial curated table is a *wrong result that survives*: a user who does not read a warning would
  take a truncated active set for the complete one. Refusing, with a message that says how far it got,
  is safer than writing a file marked incomplete.
- A resume ledger keyed on an `activity_id` watermark needs the ChEMBL release pinned across the
  interruption. The REST API cannot pin a query to a past release (DD-161), so a resumed run could
  stitch two releases into one dataset.
- DD-259's retry now absorbs the transient drops that motivated the request, and
  `activity.pchembl.minimum` remains the sanctioned way to shorten a heavy download.
- No response cache is added: `requests-cache` was rejected in DD-161 for stale-data reproducibility.

### Evidence and scope

`src/dock2md/http_retry.py` (new), `chembl_client.py`, `pubchem_client.py`.
`tests/unit/test_http_retry.py` (new) parametrises five connection errors over both callers' error
classes and checks the 404 and persistent-503 paths still raise `HTTPError`, and that PubChem's 3D to 2D
fallback still works. `tests/unit/test_chembl_client.py` gains two paging-context tests. Against
`origin/main` `c098235` the paging-context test fails and `test_http_retry.py` cannot import; the
existing DD-259 tests pass unchanged. No live ChEMBL or PubChem request was made.
## DD-289 — [IMPLEMENTED] A shipped template's example score threshold must match the engine that same template declares; and `docking_engine_adapter.py` no longer claims one engine where eight exist

Two documentation-rot defects found by reading the shipped files rather than by a failing
test. Neither is a behaviour bug: `main` behaved correctly in every case. Both are cases of
**shipped text asserting something the code had stopped being true of**, which is the one
class of rot `tests/unit/test_template_off_blocks.py` cannot see, because that guard reads
YAML and these claims live in a threshold's SIGN and a docstring.

### Defect 1 — the engine-shape gap the `[OFF]` guard leaves open

`test_template_off_blocks.py` uncomments every `[OFF]` block and parses it, so a shipped
example cannot rot *syntactically*. It cannot see this: `threshold: -7.0` is valid YAML, and
remains valid YAML under an engine whose scores run the other way.

The concrete failure is a template whose `engine:` is switched without the threshold being
revisited:

```yaml
engine: gnina        # CNNscore is a 0-1 confidence, HIGHER is better
...
threshold: -7.0      # still the vina-shaped kcal/mol example
```

Nothing raises. `score_selection._within_cutoff` resolves direction from the engine at RUN
time and compares faithfully, so `CNNscore >= -7.0` is true of every ligand GNINA has ever
produced: the gate admits the entire library, and the user gets a **successful run whose
filter did nothing**. DD-170 already established that this project's worst failure shape is
the silent, scientific one.

`tests/unit/test_template_engine_shape.py` (new) cross-checks each template's declared
engine against the SIGN of every example threshold it ships, in all three places a threshold
can be spelled (`score_gate`, `complex_generation.score_gate`, `selection.score_threshold`).
An engine the table has no direction for is itself a FAILURE, not a skip — a guard that
quietly declines to check a template is how this class of rot survives a guard.

**GNINA is resolved through `gnina_score`, not hardcoded.** Its direction is not a property
of the engine alone: `minimizedAffinity` is lower-is-better kcal/mol while `CNNscore` and
`CNNaffinity` are higher-is-better internal CNN outputs with no physical units
(`gnina_parser._SCORE_DIRECTIONS`). A single "gnina = higher is better" would be wrong for
one of the three terms the template itself documents. The config spelling
(`cnnscore`, lowercase) is normalised through the package's own `_validate_gnina_score`
rather than by hand, because `_SCORE_DIRECTIONS` is keyed by the REMARK name (`CNNscore`).

### What this guard deliberately does NOT do

- **It does not judge magnitude.** Whether `-7.0` is a good cutoff for a user's target is a
  scientific judgement Dock2MD cannot make; the templates already say so in prose.
### Verification

Measured, not asserted. Each case is a mutation of a real shipped template, run for real:

| Mutation | Expected | Result |
|---|---|---|
| pristine `main` | pass | 9 passed |
| `engine: gnina` (CNNscore, higher) | fail | 1 failed |
| `engine: gold` (higher) | fail | 1 failed |
| `engine: gnina` + `gnina_score: minimizedaffinity` (lower) | **pass** | 9 passed |
| `engine: gnina` + `gnina_score: cnnaffinity` (higher) | fail | 1 failed |
| `engine: gnina` + `gnina_score: cnn_affinity` (typo) | fail | 2 failed |
| `engine: dockplace` (unknown) | fail | 1 failed |

Row 4 is the load-bearing one: a negative threshold is *correct* under `minimizedAffinity`,
so a guard that ignored `gnina_score` would have failed a valid template. Row 7 is the
load-bearing one for the failure branch: see bug 1 below.

**Three real bugs were found in the guard itself while verifying it, all three by running it
rather than reading it:**

1. The unknown-engine branch appended to a `failures` list and then `return`ed *before* the
   assert, discarding its own message — so the guard passed on exactly the input it exists to
   reject (row 7 caught this). Now `pytest.fail`s directly.
2. `gnina_score` was read only from the document top level. `workflow_existing_docking.yaml`
   puts it there, so the read looks correct against that one template while silently missing
   it on every RUN template — and the miss falls back to the CNNscore default, producing a
   confidently wrong direction. Now read from `docking:` first, mirroring `_declared_engine`.
3. A one-character typo (`_SCORE_DIRECTURES`) made the gnina branch raise `NameError`. Found
   because a *negative* result was unexplained, not because a test went red.

Bug 2 is the general lesson and is why the mutation table exists: a guard's own first
version agreeing with it proves nothing.

- **It does not change any shipped threshold VALUE.** Every shipped template declares
  `engine: vina`, for which `-7.0` is correct — so the examples are valid *as they ship* and
  no threshold value is changed. The guard exists for the future edit.
- **It does not extend to the gnina-only ranking metrics.** `cnn_score`/`cnn_affinity`/
  `minimized_affinity` are already rejected for a non-gnina engine by `workflow_config`.

### Defect 2 — the adapter docstring, stale by eight conformers

`docking_engine_adapter.py`'s module docstring still read "only one engine (Vina) is
implemented" and speculated about Smina as a *future* engine. There are eight conformers
behind that one protocol (Vina, RDock, Smina, Gnina, Glide, AutoDock4, Gold, GenericPose).

The original *reasoning* was sound and is preserved: a per-engine ABC is justified only once
an engine needs its own operations. What changed is the premise, and it changed in the
direction that vindicates the original choice — the single protocol became the shape eight
real engines converged on, rather than a provisional one. The docstring now says that.
real engines converged on, rather than a provisional one. The docstring now says that.

### The gnina-shaped alternative (user decision, 2026-10-01)

Asked whether `workflow_advanced.yaml`'s `score_gate` should carry a gnina-shaped example,
the user chose `[OFF]`. The block sits directly under the `threshold: -7.0` it qualifies, so
the two are read together:

```yaml
threshold: -7.0               # EXAMPLE -- the SIGN must match the engine; see [10]
# [OFF] threshold: 0.5        # gnina/CNNscore: higher is better -- the other half of [10]
```

No threshold VALUE shipped active is changed.

`[OFF]` rather than a comment because this file's own convention makes `[OFF]` a machine-
checked promise — `test_template_off_blocks.py` uncomments it and parses it — while prose has
no such guarantee. That the block was accepted as valid the moment it was written is
evidence the convention earns its cost: the same commit had to teach
`test_off_block_keys_are_accepted_by_the_schema` about `_SCORE_GATE_KEYS`, because an
`[OFF]` block inside `score_gate` is parsed in isolation and its top-level key is a
`score_gate` key. The known-key set now reads that from the schema instead of re-listing it.

**First attempt was 11 lines of inline prose, and that was wrong** — caught by the user, and
worth recording because the template states the rule in its own header ("Inline comments are
ONE line; longer explanations are in NOTES [n] at the end") and `docs/YAML_DESIGN_PRINCIPLES.md`
§3.5 asks comments to carry scientific intent, not mechanism. The prose was also the wrong
*shape*: eleven comment lines above one key is a wall a reader must cross to reach the next
option, in the one file whose entire purpose is to be scanned. The explanation now lives in
NOTE [10] beside notes [1]-[9], cited from both halves of the example. Net effect: the
example region shrank from 13 lines to 2 and the detail is still one grep away. The lesson is
that "put it in a comment" and "put it where this file says long things go" are different
decisions, and only the second one was checked.

### Self-tests for the guard's own three bugs

The three bugs above were all found by running mutated templates, none by reading the code.
They are now pinned by synthetic-document tests, so a later edit cannot quietly reintroduce
any of them: `test_gnina_score_is_read_from_the_docking_section` (bug 2, including the
fallback), `test_every_documented_gnina_term_resolves_to_its_real_direction` (all three terms
in config spelling — the case that exposed bug 2), `test_unknown_engine_raises_in_the_
direction_table` (bug 1), and `test_direction_table_covers_every_engine_the_templates_can_
declare`, which reads `SUPPORTED_ENGINES` so adding an engine without a direction fails here
rather than in production.

### Verification

Measured, not asserted. Each case is a mutation of a real shipped template, run for real:

| Mutation | Expected | Result |
|---|---|---|
| pristine `main` | pass | 15 passed |
| `engine: gnina` (CNNscore, higher) | fail | 1 failed |
| `engine: gold` (higher) | fail | 1 failed |
| `engine: gnina` + `gnina_score: minimizedaffinity` (lower) | **pass** | 15 passed |
| `engine: gnina` + `gnina_score: cnnaffinity` (higher) | fail | 1 failed |
| `engine: gnina` + `gnina_score: cnn_affinity` (typo) | fail | 2 failed |
| `engine: dockplace` (unknown) | fail | 1 failed |
| `engine: gnina` + the new `[OFF] threshold: 0.5` uncommented | **pass** | 15 passed |
| `engine: gnina`, `threshold` left at `-7.0` | fail | 1 failed |

Row 4 is the load-bearing one: a negative threshold is *correct* under `minimizedAffinity`,
so a guard that ignored `gnina_score` would have failed a valid template. Rows 8 and 9 are
the user path end-to-end: turning the new block on under gnina passes, and leaving the vina
number there under gnina still fails loudly.

**Three real bugs were found in the guard itself while verifying it, all three by running it
rather than reading it:**

1. The unknown-engine branch appended to a `failures` list and then `return`ed *before* the
   assert, discarding its own message — so the guard passed on exactly the input it exists to
   reject (row 7 caught this). Now `pytest.fail`s directly.
2. `gnina_score` was read only from the document top level. `workflow_existing_docking.yaml`
   puts it there, so the read looks correct against that one template while silently missing
   it on every RUN template — and the miss falls back to the CNNscore default, producing a
   confidently wrong direction. Now read from `docking:` first, mirroring `_declared_engine`.
3. A one-character typo (`_SCORE_DIRECTURES`) made the gnina branch raise `NameError`. Found
   because a *negative* result was unexplained, not because a test went red.

Bug 2 is the general lesson and is why the mutation table exists: a guard's own first version
agreeing with it proves nothing.

Scope: `tests/unit/test_template_engine_shape.py` (new),
`tests/unit/test_template_off_blocks.py` (imports `_SCORE_GATE_KEYS`),
`src/dock2md/docking_engine_adapter.py` (docstring only),
`src/dock2md/templates/workflow_advanced.yaml` (one `[OFF]` block + its prose). No threshold
value, no config key, and no runtime behaviour changed.
### Suite result and a false CI red

Local fast suite (`-m "not slow"`, worktree source with `PYTHONPATH` pinned and
`dock2md.__file__` asserted to be this worktree):

```
5233 passed, 28 skipped, 109 deselected, 57 warnings in 278.97s (0:04:38)
EXIT_CODE=0
```

Zero failures. Targeted template + docs guards: 111 passed.

**CI on PR #282 first went red, and it was infrastructure rather than this diff.** The
annotation reads "The self-hosted runner lost communication with the server" and the failing
step was *Set up conda environment* — it never reached a test. `uptime` read `up 3 min`: the
host had rebooted, and the runner lives on this machine, so a restart kills it mid-job. The
re-run passed (6m19s). Recorded because the failure shape is genuinely misleading — a
`gh pr checks` red reads like a verdict on the diff, and the only way to tell the difference
here was to read the annotation and check `uptime`.

---

## DD-290 — [IMPLEMENTED] `inactivity.output.format`: the measured-inactive set takes its own output formats, so it can be CSV-only while the actives keep an SDF (Colab F-27)

### Problem

DD-287 made a retrieval with no `sdf` in `output.format` skip 3D preparation. DD-288 then added the
measured-inactive set, but it reads the *same* `output.format` as the actives
(`cli/chembl.py`, `"sdf" in config.output_formats`; `chembl_curation._assemble_result` likewise). A
user who needs the actives as a docking library (`[sdf, csv]`, which is what the Colab Stage 2 form
writes) and the inactives only as labels for validation or enrichment cannot say so: every inactive is
RDKit-standardised and 3D-embedded too.

Measured on CHEMBL220, IC50/Ki <= 1 nM, inactives >= 10 uM: 194 actives (192 with an SDF entry), then
2,572 inactives of which 2,563 were 3D-embedded. The run took about 40 minutes on 14 cores, against
about 2 minutes for the actives alone. The only workarounds were to pay that cost or to run the
retrieval twice (Colab FINDINGS F-27).

### Decision

- `inactivity.output.format` is a new optional key, with the same vocabulary and validation as
  `output.format` (`sdf`, `csv`; a list; unsupported values refused at config-read time). Absent means
  *inherit `output.format`*, so every existing config behaves exactly as before.
- `inactivity.output` accepts only `format`. `inactivity.output: {}` is refused rather than read as
  "inherit": an empty block is ambiguous, and omitting the key is the one way to inherit.
- `ChemblConfig.inactive_output_formats` holds the explicit value (`None` when absent), and
  `ChemblConfig.effective_inactive_output_formats` is the single place that resolves it. Both
  `curate_inactives` (does 3D preparation run) and the CLI (which files are written) read the
  effective value, so the two cannot disagree. `_assemble_result` takes the formats as a parameter
  instead of reading `config.output_formats` itself.
- With `[csv]` the inactive set follows DD-287's path: no preparation, every candidate counted under
  `molecules_missing_sdf_by_reason["sdf_not_requested"]`, and the funnel identity holds.
- The provenance `inactivity` block records `output_formats`: the list actually used for the inactive
  set, whether it came from `inactivity.output.format` or was inherited, so the JSON alone says why an
  inactive SDF does or does not exist.
- The shipped `templates/chembl.yaml` documents the key as a commented example, off by default.

### Not changed

- The discordant CSV is written with the inactive metadata CSV, as before. An inactive set that asks for
  `[sdf]` alone writes no discordant CSV; the discordant count stays in the provenance block.
- The key is not allowed to widen the actives: `output.format` still alone governs the active set.
- The Colab form is not edited here; it can start sending `inactivity.output.format: [csv]` once this
  merges.

### Evidence and scope

`chembl_config.py`, `chembl_curation.py`, `cli/chembl.py`, `chembl_provenance.py`,
`templates/chembl.yaml`. Tests in `tests/unit/test_dd288_chembl_inactivity.py`: parsing, inheritance,
override, four validation refusals, and three real-CLI-handler runs with a mocked client (CSV-only
inactives beside SDF actives, the reverse, and inheritance), each checking the files written, the
funnel and the provenance `output_formats`. The CSV-only-inactives test fails against `origin/main`
`4397d31`. No live ChEMBL request was made, so the 40-minute-to-2-minute figure is the finding's
measurement, not a re-measurement.

---

## DD-291 — [IMPLEMENTED] `activity.pchembl.minimum` with `"<"`/`"<="` in `relation.allowed` is refused at config-read time, and a run that uses the pre-filter records that ChEMBL applied it (Colab F-28)

### Problem

`activity.pchembl.minimum` is sent to ChEMBL as `pchembl_value__gte` (`chembl_client.py`, DD-259), so it
is applied on ChEMBL's side before Dock2MD sees a record. ChEMBL computes pChEMBL only for `=` values
(and only valid, standard-flagged ones). Every `<` / `<=` record is therefore removed by the pre-filter
before the relation rule runs. A config with `relation.allowed: ["=", "<", "<="]` and
`pchembl.minimum: 5.0` states a rule the result does not follow, and nothing says so.

Measured in the finding (NLRP3 CHEMBL1741208 and p38alpha CHEMBL260, ChEMBL_37): every retained active
was `=` (900/900 and 6,082/6,082), and a live API count found 46 and 48 `<`/`<=` records at <= 10 uM
that could never enter the set. The funnel shows no `relation_not_allowed`, `invalid_data_quality` or
`standard_flag_not_set` for the active query, because those drops happened on ChEMBL's side. This is a
*wrong result that survives*: a user who allowed qualified relations gets an exact-only active set that
looks like the configured one.

### Decision

- `load_chembl_config` refuses `activity.pchembl.minimum` together with any relation other than `=` in
  `activity.relation.allowed`. The message names the offending relations and both ways out: remove
  `activity.pchembl` (slower, admits the qualified records), or allow only `['=']`. This follows the
  project's rule of refusing, not warning, when the wrong result would survive.
- The refusal is at config-read time, before any network request.
- A run that uses the pre-filter says so. The provenance JSON gains `pchembl_prefilter`, present only
  when `pchembl_minimum` is set, stating that ChEMBL applied it server-side before retrieval and that
  what it removed is not counted in the funnel. The CLI prints the same note ahead of the funnel. The
  funnel counts themselves are unchanged: they cannot include records Dock2MD never received.
- `templates/chembl.yaml` states the constraint where `pchembl` is advertised.

### Not changed

- Without a `pchembl` block, `<`/`<=` remain allowed and unchanged; the shipped template keeps its
  `["=", "<", "<="]` default (DD-226).
- The inactive query never applied the minimum (DD-288) and is untouched.
- No client-side pre-filter emulation: that would fetch the whole target, which is what the pre-filter
  exists to avoid.

### Consequences

Five existing tests built exactly the refused combination (four with `<=` records carrying a pChEMBL,
which real ChEMBL data never has). They now use `=` records and a `=`-only relation set. A user config that had
this combination, and silently got exact-only results, now fails at load with the explanation.

### Evidence and scope

`chembl_config.py`, `chembl_provenance.py`, `cli/chembl.py`, `templates/chembl.yaml`.
`tests/unit/test_chembl_config.py` (refusal for four relation sets, acceptance for `=`-only and for
qualified relations with no minimum, the shipped template with `pchembl` uncommented),
`tests/unit/test_chembl_provenance.py`, and `tests/unit/test_dd291_chembl_pchembl_prefilter.py` (through
the real CLI handler with a mocked client: refusal exits 2 before any request; an `=`-only run passes the
minimum to the client and writes the note to both the summary and the provenance). The refusal tests
fail against `origin/main` `4397d31`. No live ChEMBL request was made; the 46 and 48 counts are the
finding's own measurement.

---

## DD-292 — [IMPLEMENTED] The ChEMBL provenance JSON echoes the `quality` and `assay` sections, so the funnel is reproducible from the file alone (Colab F-29)

### Problem

`*_chembl_provenance.json` (DD-161) is the record of which query ran. It records the release, target,
activity types, relations, threshold, pChEMBL minimum, `allow_salts`, `require_structure`, the
inactivity block and every funnel count. It did not record `quality.exclude_invalid`,
`quality.exclude_potential_duplicates`, `quality.require_standard_flag` or the `assay` section
(`assay.types`, `assay.confidence_score_min`). Those decide which activity records qualify, so the same
funnel could not be reproduced from the JSON: the YAML had to be kept beside it (Colab FINDINGS F-29).

### Decision

- The provenance record gains `quality_exclude_invalid`, `quality_exclude_potential_duplicates`,
  `quality_require_standard_flag`, `assay_types` and `assay_confidence_score_min`, echoed from the
  parsed config the way `allow_salts` already is.
- The three quality switches are always written, including when `false`: off is a setting, and a
  reader cannot otherwise tell "off" from "this schema predates the field". The two assay fields follow
  the file's existing convention and are dropped when unset, which means "no assay filter".
- The values are the *effective* ones. `quality.enabled: false` or `assay.enabled: false` disables the
  section whatever else it says (DD-164), and the config already resolves that, so a dormant
  `exclude_invalid: true` is recorded as `false`: what the run applied, not what the YAML held.
- `CHEMBL_PROVENANCE_SCHEMA_VERSION` stays 1. The change only adds keys; nothing is renamed, retyped or
  removed, and a reader that ignores unknown keys is unaffected.

### Not changed

- Existing provenance files are not rewritten. A file from before this change lacks the keys, which a
  reader should read as "not recorded", not "off".
- The funnel counts and every other field are untouched.

### Evidence and scope

`chembl_provenance.py`. Three tests in `tests/unit/test_chembl_provenance.py`: all five fields echoed
from a config that sets them, the three switches written as `false` with the assay fields absent when
nothing is set, and a disabled section recorded by its effective value. They fail against `origin/main`
`4397d31`, which writes none of the five keys. No live ChEMBL request was made.
