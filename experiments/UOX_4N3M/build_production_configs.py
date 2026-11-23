"""Build the UOX 4 x 100 ns PRODUCTION configs, in the pre-registered order.

Separate from `build_gate_configs.py` on purpose. That script is the
record of what the 25 ns technical gate actually ran; a completed run's
config is provenance, so it is not edited to serve a different run.

WHAT THIS EMITS

Four run directories, numerically prefixed so the pre-registered
execution order cannot be lost by reading them in directory order:

    01_arm1_reference_monoanion_r1     seed S
    02_arm2_conventional_neutral_r1    seed S
    --- interim inspection (pre-registration section 8.1) ---
    03_arm1_reference_monoanion_r2     seed S+1
    04_arm2_conventional_neutral_r2    seed S+1

WHY FOUR SINGLE-REPLICA CONFIGS AND NOT `replicas: 2`

Section 8.1 fixes the order as Arm1-R1 -> Arm2-R1 -> [interim] ->
Arm1-R2 -> Arm2-R2. A single config with `replicas: 2` runs both of one
arm's replicas together, which yields Arm1-R1, Arm1-R2, Arm2-R1,
Arm2-R2 -- a different order.

The seeds are identical either way, and that is checked rather than
assumed. `md_replicas.resolve_replica_seeds` returns
`[declared_seed + offset for offset in range(replicas)]`, so replica k
of a `replicas: 2` run receives `seed + k - 1`. A `replicas: 1` config
with an explicit seed of `S` therefore receives exactly replica 1's
seed, and one with `S + 1` receives exactly replica 2's. Splitting the
run changes the schedule and nothing about the trajectories.

THE SEED IS THE GATE'S SEED, DELIBERATELY. Replica 1 carries the same
seed the qualified 25 ns gate ran under. With `resume: true` and the
gate's completed equilibration, replica 1 continues the trajectory the
gate qualified rather than starting a statistically unrelated one --
and the pre-registration discards the first 25 ns as conditioning, which
is exactly the window the gate already covered. Replica 2 gets `S + 1`
and is genuinely independent, which is what the replicate is for.

EDITS TO THE SHIPPED TEMPLATE

Same discipline as the gate: start from the shipped `md_standard.yaml`
so a template flaw surfaces here instead of being edited around.

    protocol.production_length_ns: 10.0 -> 100.0   (section 5 table)
    protocol.seed:                 set explicitly  (section 3.1)
    solvation.ions.positive:       NA -> K         (gate precedent)
    execution.resume:              false -> true   (execution key only)
    analysis.capabilities:         + reference_interactions
    analysis.expected_interactions: the pre-registered set

THE LAST TWO ARE THE PRODUCTION/GATE DIFFERENCE THAT MATTERS. The gate
builder *asserts* `reference_interactions` is absent, because section 6
forbids scoring the pre-registered interaction set during a technical
gate. Production is the run that scores it, so the assertion inverts:
production refuses to emit a config that does NOT score the set, since
that config could not measure primary endpoint 1 at all.

Author
------
Md Misbah Uddin Shakib
"""
from __future__ import annotations

import re
import shutil
import sys
from pathlib import Path

# --- pre-registered constants (cross-checked against the document by
# --- validate_production_configs.py, never trusted from here alone) ---
PROD_NS = "100.0"
REPLICAS_PER_ARM = 2
SEED_R1 = 20260903          # the seed the qualified gate ran under
POSITIVE_ION = "K"

ARMS = {
    "arm1_reference_monoanion": ("arm1_package_reconstructed.sdf", -1, "monoanion"),
    "arm2_conventional_neutral": ("ligand_conventional.sdf", 0, "neutral"),
}

# Section 8.1's order, as data rather than as a comment.
LAUNCH_ORDER = [
    ("01", "arm1_reference_monoanion", 1),
    ("02", "arm2_conventional_neutral", 1),
    ("03", "arm1_reference_monoanion", 2),
    ("04", "arm2_conventional_neutral", 2),
]
INTERIM_AFTER = "02"

HEADER = """\
# ---------------------------------------------------------------------
# UOX chemistry-fidelity benchmark -- {arm}, replica {rep} of 2
# PRODUCTION, {ns} ns (pre-registration section 5).
#
# Launch position {pos} of 4. The pre-registered order (section 8.1) is
#   01 arm1-R1 -> 02 arm2-R1 -> [interim inspection] -> 03 arm1-R2 -> 04 arm2-R2
# and it is a scheduling property, not a trajectory property: replica
# seeds are deterministic, so each run is identical whatever order the
# four are launched in.
#
# This file is the shipped `md_standard.yaml` with the deliberate edits
# listed in build_production_configs.py's docstring. Everything else is
# the template verbatim, so a flaw in the template surfaces here rather
# than being edited around.
#
# seed {seed}. Replica 1 carries the qualified gate's seed; replica 2
# carries seed+1 and is independent. Both arms share a replica's seed,
# which is what section 3.1 requires.
#
# Ligand formal charge {charge:+d}. The arms' configs are identical apart
# from these comments; the entire difference between them is the
# contents of reference_ligand.sdf.
# ---------------------------------------------------------------------
"""


def _edit_template(original: str, seed: int, expected_rel: str) -> str:
    """Apply every deliberate edit, refusing if any does not bite."""

    text = original

    def sub(pattern, repl, what, expect=1):
        nonlocal text
        text, n = re.subn(pattern, repl, text, flags=re.M)
        if n != expect:
            raise SystemExit(
                f"edit '{what}' matched {n} line(s), expected {expect} -- "
                "the shipped template has changed shape; stopping rather "
                "than emitting a config whose edits silently did nothing"
            )

    sub(r"^(\s*production_length_ns:\s*)10\.0(.*)$",
        lambda m: f"{m.group(1)}{PROD_NS}{m.group(2)}", "production length")

    # seed: the template leaves it commented out, which randomises it.
    if re.search(r"^\s*#\s*seed:", text, flags=re.M):
        sub(r"^(\s*)#\s*seed:.*$", lambda m: f"{m.group(1)}seed: {seed}", "seed")
    elif re.search(r"^\s*seed:", text, flags=re.M):
        sub(r"^(\s*seed:\s*).*$", lambda m: f"{m.group(1)}{seed}", "seed")
    else:
        raise SystemExit("no `seed:` line, commented or otherwise, in template")

    sub(r"^(\s*positive:\s*)NA(.*)$",
        lambda m: f"{m.group(1)}{POSITIVE_ION}{m.group(2)}", "counterion")

    sub(r"^(\s*resume:\s*)false(.*)$",
        lambda m: f"{m.group(1)}true{m.group(2)}", "resume")

    # Production scores the pre-registered interaction set (primary
    # endpoint 1). The template deliberately ships without it -- the
    # gate asserted its ABSENCE (section 6) -- so the edit is an
    # insertion, not a substitution, and it must insert BOTH halves:
    # the capability line AND the `expected_interactions` path key the
    # loader requires alongside it (`md_workflow_config.py` refuses
    # `reference_interactions` without `expected_interactions`, so a
    # half-edit could not even load).
    sub(r"^(\s*)- dssp(\s*#.*)?$",
        lambda m: (f"{m.group(1)}- dssp{m.group(2) or ''}\n"
                   f"{m.group(1)}- reference_interactions   # PRIMARY ENDPOINT 1:"
                   f" scores the pre-registered set (production-only)"),
        "reference_interactions capability")

    # `expected_interactions` is a SIBLING of `capabilities:` under
    # `analysis:` (DD-204: an external path, not an inline list), so the
    # insertion anchors on the `analysis:` key itself -- anchoring on
    # the `capabilities:` line would drop the key inside the item list
    # and produce YAML that cannot parse.
    sub(r"^(analysis:)\s*$",
        lambda m: (f"{m.group(1)}\n"
                   f"  # The pre-registered interaction set this run scores"
                   f" (primary endpoint 1).\n"
                   f"  expected_interactions: {expected_rel}"),
        "expected_interactions key")

    return text


def main(build: Path, upload: Path, out: Path, template: Path,
         expected_set: Path) -> None:
    original = template.read_text(encoding="utf-8")
    if not expected_set.is_file():
        raise SystemExit(
            f"missing the pre-registered interaction set: {expected_set}. "
            "Production cannot measure primary endpoint 1 without it."
        )

    out.mkdir(parents=True, exist_ok=True)
    emitted = []

    for pos, arm, rep in LAUNCH_ORDER:
        ligand, charge, tag = ARMS[arm]
        seed = SEED_R1 + (rep - 1)
        d = out / f"{pos}_{arm}_r{rep}"
        d.mkdir(exist_ok=True)

        complex_pdb = upload / f"complex_{tag}.pdb"
        ref = (build / ligand if (build / ligand).is_file()
               else build / "conventional_arm" / ligand)
        for src, dst in ((complex_pdb, d / "complex.pdb"),
                         (ref, d / "reference_ligand.sdf")):
            if not src.is_file():
                raise SystemExit(
                    f"missing input: {src}. Refusing to emit a config whose "
                    "inputs are absent -- a config that cannot run is worse "
                    "than no config, because it looks ready."
                )
            shutil.copy(src, dst)
        shutil.copy(expected_set, d / "expected_interactions.yaml")

        patched = _edit_template(original, seed, "expected_interactions.yaml")
        if patched == original:
            raise SystemExit("template unchanged; refusing to emit an unedited config")

        (d / "md_standard.yaml").write_text(
            HEADER.format(arm=arm, rep=rep, ns=PROD_NS, pos=pos,
                          seed=seed, charge=charge) + patched,
            encoding="utf-8",
        )
        emitted.append(d)
        print(f"  {d.name}: seed {seed}, {PROD_NS} ns")

    (out / "LAUNCH_ORDER").write_text(
        "\n".join(
            f"{pos} {arm} replica {rep} seed {SEED_R1 + rep - 1}"
            + ("\n--- interim inspection (section 8.1) ---" if pos == INTERIM_AFTER else "")
            for pos, arm, rep in LAUNCH_ORDER
        ) + "\n",
        encoding="utf-8",
    )
    print(f"  wrote {out/'LAUNCH_ORDER'}")
    print(f"\n  {len(emitted)} configs = {len(ARMS)} arms x {REPLICAS_PER_ARM} replicas")


if __name__ == "__main__":
    a = sys.argv[1:]
    root = Path(__file__).resolve().parents[2]
    main(Path(a[0]), Path(a[1]), Path(a[2]),
         Path(a[3]) if len(a) > 3 else root / "src/dock2md/templates/md_standard.yaml",
         Path(a[4]) if len(a) > 4 else Path(__file__).parent / "expected_interactions.yaml")
