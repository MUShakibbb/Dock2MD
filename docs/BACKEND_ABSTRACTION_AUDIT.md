# Backend-Abstraction Audit (Phase B, feeds DD-080)

**Status: research input to DD-080, not itself a Design Decision.**
Answers one question: *what lessons from existing multi-backend MD
frameworks should influence DD-080's engine-independent vocabulary,
and which should explicitly not influence it?* Source-level
investigation of OpenMMDL, briefer confirmatory investigation of
BioBB, conducted 2026-07-20.

**Key finding, stated up front so the shape of this document doesn't
read as incomplete:** this audit did not identify an existing engine-
independent MD abstraction suitable for adoption. OpenMMDL targets a
single engine (OpenMM) by generating engine-native scripts; BioBB
exposes engine-native wrappers under a shared packaging ecosystem, not
a shared vocabulary. Consequently, this document primarily identifies
design pitfalls and one small transferable practice, rather than an
existing abstraction model to draw from — that imbalance is the
finding, not a gap in the research.

## 1. Scope

This audit evaluates **backend/engine abstraction only** — how (or
whether) a framework represents MD configuration independently of a
specific simulation engine, translates concepts across engines,
exposes engine-native escape hatches, declares what it does and
doesn't support, and fails when asked for something it can't do.

It explicitly does **not** evaluate scientific quality, performance,
GPU scaling, installation, tutorials, general workflow design, or
adoption/publication metrics — `docs/COMPETITIVE_LANDSCAPE.md` already
covers capability comparison and positioning; this document doesn't
repeat it. [`COMPETITIVE_LANDSCAPE.md` was moved out of this repository on
2026-10-01; recover it with `git show 0e6c22c:docs/COMPETITIVE_LANDSCAPE.md`.]

Method: direct source inspection (OpenMMDL's `openmmdlsetup.py`,
BioBB's `biobb_md` `grompp.py` wrapper and its own documented
`simulation_type`/`mdp` contract), not documentation or marketing
claims alone. Where the source didn't settle a question, that's
recorded as "not identified in the reviewed sources," not assumed
absent.

## 2. Backend model

**OpenMMDL has no abstraction layer.** Its web form
(`openmmdl_setup/openmmdlsetup.py`) collects parameters into a plain
session dictionary (`session["temperature"] = "300"`,
`session["dt"] = "0.002"`, ...), then **generates a literal Python
script** that calls OpenMM's own classes directly
(`LangevinMiddleIntegrator`, `MonteCarloBarostat`, `app.Simulation`).
There is no intermediate config object, Protocol, or engine-neutral
representation between the form and OpenMM's own API — the
"abstraction" is a code generator targeting one engine, not a runtime
interface designed to support more than one. That's consistent with
what it is: OpenMMDL only ever targets OpenMM. It was never built to
solve the problem DD-080 exists to solve.

**BioBB has no shared vocabulary either.** `biobb_md`'s `grompp.py`
wrapper takes GROMACS's own native `.mdp` keys directly through a
`properties['mdp']` dict, merged verbatim into a real `.mdp` file.
`biobb_amber` separately takes AMBER's own native parameter names.
BioBB's own documentation describes preset `simulation_type` values
(`minimization`/`nvt`/`npt`/`free`/`ions`) as convenience shortcuts for
GROMACS's own stage names, not an engine-neutral vocabulary — and as
"mutually exclusive" with raw `.mdp` keys, not a translation layer
sitting in front of them. `biobb_gromacs` and `biobb_amber` are
independent, engine-native wrappers under one packaging umbrella, not
unified by a shared configuration model.

**Contrast worth naming plainly**: Dock2MD's own DD-078 (three
orthogonal axes — simulation engine / protein force field / ligand
parameterization backend, currently coupled but explicitly frozen as
independent concepts) is already a more ambitious architectural
commitment than either comparator has attempted. Neither prior-art
system offers a working example of what DD-078 is asking DD-080 to
finish designing.

## 3. Semantic translation

OpenMMDL's numeric parameters are mostly 1:1, unit-tagged pass-
throughs (`dt = %s*unit.picoseconds`), not translations between
engine semantics — there's only one engine, so there's nothing to
translate *to*. One real, concrete instance of lossy mapping was
found: the `constraints` field collapses two conceptually distinct
user choices onto the same underlying value —

```python
constraintMethods = {"none": "None", "water": "None", "hbonds": "HBonds", "allbonds": "AllBonds"}
```

A user selecting "no constraints" and a user selecting "constrain
water only" both silently produce OpenMM's `constraints=None`. Whether
that's scientifically consequential depends on the rest of the
generated script (a separate water model/rigid-water setting may
compensate) — the point for DD-080 isn't the specific case, it's the
*pattern*: an abstraction quietly discarding a distinction the user
believed they were making.

No thermostat/barostat *algorithm* translation exists to study either
way — OpenMMDL exposes exactly one thermostat (Langevin) and one
barostat (MonteCarloBarostat) natively. There's no second engine's
algorithm to map to or from.

**Bottom line**: no real precedent exists, in either system, for how
to translate a concept like "barostat algorithm identity" across
engines with genuinely different available algorithms. DD-080 is not
choosing between competing prior implementations of this — it's
solving a problem neither comparator has actually faced.

## 4. Escape hatches

OpenMMDL's are narrow, not general: a free-text "other force field"
name field, and an optional XML dump of the constructed `system`/
`integrator` objects after the fact. **No raw-parameter-override or
script-injection mechanism exists** — if the web form doesn't expose
an OpenMM option, there is no supported way to set it through
OpenMMDL at all.

BioBB's own escape hatch is effectively total, in the other direction:
since `biobb_md` passes `.mdp` keys straight through, a user can set
*any* GROMACS option BioBB itself never explicitly modeled — but this
isn't a designed escape hatch alongside an abstraction, it's the
absence of an abstraction to escape from.

**Contrast worth naming**: Dock2MD already has a working, real escape-
hatch pattern of its own — `resolve_binary()`-style overrides
(`--gmx-bin`, `force_field.cgenff_charmm2gmx_script`, DD-073) — for
*binaries*. Neither comparator demonstrates what the equivalent
pattern should look like for *scientific parameters* specifically
(an engine-native option DD-080's vocabulary doesn't cover). That's
open territory, not something to import from prior art.

## 5. Capability declaration

Neither system can say "I don't support this" as a first-class,
programmatic statement. OpenMMDL's form simply doesn't offer options
it doesn't support — there's no declaration mechanism, just omission.
BioBB wasn't investigated further here once its "no shared vocabulary"
finding was confirmed (§2) — there's no cross-engine capability
question to declare against when each wrapper only ever speaks its
own engine's native language.

This is a real gap DD-080 would be introducing something neither
comparator has, not adapting something they already do well.

## 6. Failure semantics

No numeric/scientific validation was found at OpenMMDL's own boundary.
The only guards identified are file-presence checks and a residue-
name uniqueness check (`raise ValueError("Ligand topology codes must
be unique.")`). Invalid numeric parameters (a bad temperature, a bad
cutoff) flow straight into the generated script with no pre-flight
check — they fail, if at all, deep inside OpenMM itself, not at
OpenMMDL's own boundary, and the failure mode a user actually sees is
whatever OpenMM's own exception happens to say.

One specific pattern is worth flagging as a real anti-pattern rather
than a neutral data point: a `NotImplementedError` case (glycoprotein
detection) is caught and **silently downgraded to a comment in the
generated script** rather than raised or surfaced to the user. A real
limitation becomes invisible unless the user happens to read generated
code they didn't write.

This maps directly onto DD-063C's already-frozen four-type validation
taxonomy (Type A refuse / B preserve / C disclose, citation-gated / D
refuse-by-scope) — and Dock2MD's own existing doctrine is already
stricter than what's observed here. OpenMMDL's pattern (silent
downgrade to a comment) is closest to a Type C disclosure done wrong —
disclosed to no one, since a generated script isn't user-facing
documentation.

## 7. Lessons

**Adopt (1 item)** — deliberately short. Neither comparator offers a
working multi-engine abstraction to adopt patterns from.

- Explicit unit-tagging on every numeric value (OpenMMDL attaches
  `unit.picoseconds`/`unit.kelvin`/etc. to every quantity, never a
  bare float with implicit units). A small, concrete, genuinely
  adoptable detail for DD-080's own vocabulary design, independent of
  the larger translation problem.
- DD-063C's own taxonomy, as already frozen, is more rigorous than
  anything found in either system — reinforce it as DD-080's actual
  frame, not something to loosen toward observed industry practice.

**Avoid (3 observed anti-patterns)**

- Silent semantic collapse (OpenMMDL's `none`/`water` → `None` case).
  Directly validates the concern raised earlier this session:
  "substitute the nearest equivalent" is the most dangerous of the
  candidate cross-engine-mismatch policies, and this is a real,
  observed instance of exactly that failure mode in comparable
  software.
- Deferring all failure to deep inside the engine, with no pre-flight
  validation at the abstraction's own boundary (OpenMMDL's pattern).
  DD-063C's four types already exist specifically to prevent this —
  the audit found real motivation to apply them consistently to
  cross-engine translation too, not just within one engine.
- Silently downgrading a known-unsupported case to a code comment
  instead of a raised, user-visible error. Directly in tension with
  DD-045's no-silent-correction doctrine.
- A narrow, form-field-only escape hatch bolted on after the fact,
  leaving no path when the abstraction doesn't cover a real case.
  DD-080 should design its own escape hatch as a first-class part of
  the vocabulary from the start, in the same spirit as the existing
  `resolve_binary()` override convention — not add one later once
  users hit the wall OpenMMDL's form represents.

**Open questions for DD-080** — genuinely its own work, not resolved
by this audit:

- Since no real precedent exists for cross-engine semantic
  translation, DD-080 can't benchmark its vocabulary against a
  battle-tested prior design — it has to be built from Dock2MD's own
  real two-engine target set (GROMACS, OpenMM), grounded in DD-063C,
  not validated against external practice.
- The per-concept classification exercise itself (which DD-063C type
  governs each engine-independent concept's translation — timestep,
  target temperature, barostat/thermostat identity, cutoff scheme,
  electrostatics) is still entirely DD-080's own job; this audit
  didn't find an existing answer to import for any of them.
- Whether Dock2MD's own binary-override escape-hatch convention
  generalizes cleanly to scientific *parameters* (not paths) is
  untested territory — neither comparator demonstrates a working
  version of this to check against.

## Bottom line

**Within the systems reviewed, no comparable engine-independent
vocabulary was identified.** OpenMMDL is a single-engine code
generator; BioBB is a set of independent, engine-native wrappers under
shared packaging. As a result, DD-080 will primarily synthesize
Dock2MD's own existing architectural principles (DD-063C's taxonomy,
DD-045's no-silent-correction policy) rather than adapting an
established external abstraction — a conclusion scoped to the two
systems this audit actually reviewed, not a claim that no such
abstraction exists anywhere. The concrete value this audit does
provide is negative/cautionary: two real, observed failure patterns
(silent semantic collapse, deferred-to-the-engine failure with no
pre-flight check) to explicitly design against, and confirmation that
Dock2MD's own existing validation discipline is already ahead of what
was observed in either system reviewed here.
