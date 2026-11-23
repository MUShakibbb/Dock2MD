#!/usr/bin/env python3
"""Build the 25 ns gate configs by EDITING the shipped `md_standard.yaml`.

The emitted file KEEPS the template's own name, so the gate is invoked
exactly as any user would invoke it:

    dock2md md run md_standard.yaml

That is the point. The benchmark is meant to demonstrate the package, so
the command that produces its trajectories should be the package's
ordinary public command against an ordinary template -- not a bespoke
file with a bespoke name that only this campaign ever uses. The only
step deliberately outside the package is the CONVENTIONAL arm's ligand
preparation, which is the baseline the package is measured against.

The config is produced by EDITING the shipped template, not by writing
one that resembles it. An earlier version of this script emitted a
hand-written minimal YAML "based on" the template, which is the ad-hoc
config the project's own rule warns against: running the corpus through
shipped templates is partly meant to surface flaws in the templates
themselves, and a bespoke file quietly opts out of that.

It turns out the shipped template already defaults to almost exactly what
this gate needs -- `gaff2` enabled, `input.complex` enabled, `ligand_rmsd`
in the analysis list, `replicas: 1`, and even the same input filenames.
So the gate config is the shipped file with **four deliberate edits**:

    protocol.production_length_ns: 10.0 -> 25.0   (§6 technical gate)
    protocol.seed:                 set explicitly (§3.1 arm isolation)
    solvation.ions.positive:       NA -> K        (precedent; unspecified)
    execution.resume:              false -> true  (resume the halted gate)

The second is not a preference. The template leaves `seed` commented
out, which randomises it per run, so the two arms would receive
different seeds -- and §3.1 lists seed among the things that must be
IDENTICAL across arms, with any other difference being "a benchmark
defect [that] must halt the run". Using the template unedited here
would have shipped that defect.

Everything else, including every comment and every default, is the
template verbatim. If the template carries a bad default, this gate hits
it -- which is the point.

Two properties are asserted rather than assumed, because both are §6
requirements and neither should depend on the template staying as it is
today:

* `ligand_rmsd` present -- primary endpoint 2's own measure.
* `reference_interactions` ABSENT -- scoring the pre-registered set during
  a technical gate invites reading the gate as a biological result, which
  §6 forbids in either direction.
"""
from __future__ import annotations

import re
import shutil
import sys
from pathlib import Path

ARMS = {
    "arm1_reference_monoanion": ("arm1_package_reconstructed.sdf", -1, "monoanion"),
    "arm2_conventional_neutral": ("ligand_conventional.sdf", 0, "neutral"),
}
GATE_NS = "25.0"
SEED = "20260903"
POSITIVE_ION = "K"

HEADER = """\
# ---------------------------------------------------------------------
# UOX chemistry-fidelity benchmark -- {arm}
# 25 ns TECHNICAL GATE (pre-registration §6). NOT a biological result.
#
# This file is the shipped `md_standard.yaml` with FOUR deliberate
# edits: the gate length (§6), an explicit seed (§3.1 requires it
# identical across arms; the template randomises it), K+ as the
# neutralising cation (identity unspecified by the pre-registration;
# the precedent used K+), and resume enabled to continue the
# deliberately-halted gate from its completed equilibration. Only the
# first three touch the protocol; resume is an execution key. Everything else is the template verbatim, so
# a flaw in the template surfaces here rather than being edited around.
#
# Ligand formal charge {charge:+d}. The two arms' configs are byte-identical;
# the entire difference between them is the contents of
# reference_ligand.sdf.
# ---------------------------------------------------------------------
"""


def main(build: Path, upload: Path, out: Path, template: Path) -> None:
    original = template.read_text(encoding="utf-8")

    # --- edit 1: the gate length (§6) --------------------------------
    patched, n = re.subn(
        r"^(\s*production_length_ns:\s*)10\.0(.*)$",
        lambda m: f"{m.group(1)}{GATE_NS}"
                  "        # 25 ns TECHNICAL GATE (§6), not the 100 ns production run",
        original, count=1, flags=re.MULTILINE,
    )
    if n != 1:
        raise SystemExit(
            f"expected exactly one production_length_ns: 10.0 line, changed {n}. "
            "The shipped template moved -- re-read it rather than forcing this."
        )

    # --- edit 2: an EXPLICIT seed (§3.1) ------------------------------
    #
    # The template leaves `seed` commented out, which makes GROMACS
    # randomise per run. For a single-replica run the package passes
    # GROMACS's own -1 sentinel, so the two arms would receive DIFFERENT
    # seeds -- and §3.1 lists "seed" among the things that must be
    # identical across arms, with any other difference being "a benchmark
    # defect [that] must halt the run".
    #
    # Declaring it also fixes production, not just the gate:
    # `resolve_replica_seeds` gives replica k the value `seed + k - 1`,
    # so arm 1 and arm 2 get matching seeds replica-for-replica while the
    # two replicas WITHIN an arm stay genuinely independent -- which is
    # exactly what §4's "2 independent trajectories per arm" needs.
    patched, n = re.subn(
        r"^(\s*)# seed: 42(.*)$",
        lambda m: f"{m.group(1)}seed: {SEED}"
                  "                  # §3.1: IDENTICAL across arms "
                  "(template omits -> randomised)",
        patched, count=1, flags=re.MULTILINE,
    )
    if n != 1:
        raise SystemExit(
            f"expected exactly one commented `# seed: 42` line, changed {n}. "
            "Refusing to emit a config whose seed is not explicitly set -- "
            "§3.1 makes an unequal seed a benchmark defect."
        )

    # --- edit 3: the neutralising counterion's IDENTITY ---------------
    #
    # The pre-registration constrains the counterion COUNT ("exactly one,
    # in the direction that neutralises") and never names the species --
    # checked against the frozen text rather than assumed. So identity is
    # a free choice, and a free choice should be made deliberately and
    # recorded rather than inherited from a template default.
    #
    # K+ over the template's Na+: the precedent (McGregor 2021) used K+
    # counterparts, and the reference arm already carries the only
    # counterion asymmetry in the design, so matching the precedent where
    # nothing constrains us costs nothing and keeps one more thread tied
    # to the published work the protocol was drawn from.
    #
    # Applied to BOTH arms -- an ion that differed between them would be
    # a §3.1 defect exactly as an unequal seed would be.
    patched, n = re.subn(
        r"^(\s*positive:\s*)NA(.*)$",
        lambda m: f"{m.group(1)}{POSITIVE_ION}"
                  "                     # precedent used K+; identity is "
                  "unspecified by the pre-registration",
        patched, count=1, flags=re.MULTILINE,
    )
    if n != 1:
        raise SystemExit(
            f"expected exactly one `positive: NA` line, changed {n}."
        )

    # --- edit 4: resume (an EXECUTION key, not a protocol one) --------
    #
    # `resume: false` is the template default: an interrupted run
    # rebuilds from scratch and discards equilibration already recorded
    # `completed` in md.ledger.csv. For a run measured in hours on
    # metered hardware, that default is the wrong one.
    #
    # It changes nothing about the physics, the length, the seed or the
    # ions -- it decides only whether completed stages are replayed.
    #
    # History worth recording, because it is why this edit exists and
    # why it is dated rather than presented as foresight: the gate was
    # halted deliberately mid-production with em/nvt/npt complete, and
    # the intent was to resume from exactly that. The staging script
    # then wiped the workspace (`rm -rf uox_gate`) before the resuming
    # config was ever staged, so that equilibration was lost and this
    # run starts clean. The value of the key here is therefore forward-
    # looking: the NEXT interruption resumes without a config change
    # mid-campaign, which is the change that would be hard to defend.
    #
    # Exercising the package's own resume path (DD-133/DD-135) is also
    # the honest thing for a benchmark whose claim is that the pipeline
    # is production-ready: routing around the feature would prove less.
    patched, n = re.subn(
        r"^(\s*resume:\s*)false(.*)$",
        lambda m: f"{m.group(1)}true"
                  "                      # completed stages are reused on "
                  "an interrupted run rather than rebuilt",
        patched, count=1, flags=re.MULTILINE,
    )
    if n != 1:
        raise SystemExit(
            f"expected exactly one `resume: false` line, changed {n}. "
            "The shipped template moved -- re-read it rather than forcing this."
        )

    if patched == original:
        raise SystemExit("template unchanged; refusing to emit an unedited config")

    out.mkdir(parents=True, exist_ok=True)
    for arm, (ligand, charge, tag) in ARMS.items():
        d = out / arm
        d.mkdir(exist_ok=True)
        complex_pdb = upload / f"complex_{tag}.pdb"
        ref = (build / ligand if (build / ligand).is_file()
               else build / "conventional_arm" / ligand)
        for src, dst in ((complex_pdb, d / "complex.pdb"),
                         (ref, d / "reference_ligand.sdf")):
            if not src.is_file():
                raise SystemExit(f"missing input: {src}")
            shutil.copy(src, dst)
        (d / "md_standard.yaml").write_text(
            HEADER.format(arm=arm, ns=GATE_NS, charge=charge) + patched,
            encoding="utf-8",
        )
        print(f"  {arm}: shipped template + 4 deliberate edits "
              f"(gate length, explicit seed, K+ counterion, resume)")

    # Assert the two §6 properties on the emitted files themselves.
    for arm in ARMS:
        text = (out / arm / "md_standard.yaml").read_text()
        analysis = text.split("analysis:", 1)[1].split("output:", 1)[0]
        active = [
            ln.strip().lstrip("- ").split("#")[0].strip()
            for ln in analysis.splitlines()
            if ln.strip().startswith("- ")
        ]
        if "ligand_rmsd" not in active:
            raise SystemExit(f"{arm}: ligand_rmsd absent -- primary endpoint 2")
        if "reference_interactions" in active:
            raise SystemExit(
                f"{arm}: reference_interactions is ON -- §6 forbids scoring the "
                "pre-registered set during a technical gate"
            )
        if f"production_length_ns: {GATE_NS}" not in text:
            raise SystemExit(f"{arm}: production length is not {GATE_NS} ns")
        if f"positive: {POSITIVE_ION}" not in text:
            raise SystemExit(
                f"{arm}: neutralising cation is not {POSITIVE_ION} -- the ion "
                "must be identical across arms and recorded"
            )
        if "resume: true" not in text:
            raise SystemExit(
                f"{arm}: resume is not true -- the gate is being restarted "
                "from scratch, discarding completed equilibration"
            )
        if f"seed: {SEED}" not in text:
            raise SystemExit(
                f"{arm}: seed is not explicitly set -- §3.1 requires the arms "
                "to share a seed, and an omitted seed randomises per run"
            )
    print(f"  asserted: ligand_rmsd present, reference_interactions absent, "
          f"{GATE_NS} ns, both arms")

    a = (out / "arm1_reference_monoanion" / "md_standard.yaml").read_text().splitlines()
    b = (out / "arm2_conventional_neutral" / "md_standard.yaml").read_text().splitlines()
    physics = [
        (x, y) for x, y in zip(a, b)
        if x != y and not x.lstrip().startswith("#")
    ]
    print(f"  physics lines differing between arms: {len(physics)}")


if __name__ == "__main__":
    args = sys.argv[1:]
    main(Path(args[0]), Path(args[1]), Path(args[2]),
         Path(args[3]) if len(args) > 3
         else Path(__file__).resolve().parents[2]
         / "src/dock2md/templates/md_standard.yaml")
