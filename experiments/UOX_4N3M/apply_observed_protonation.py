"""Name the receptor's histidines after the neutron OBSERVATION.

Why this exists
---------------
4N3M was chosen as the exemplar because it is a neutron structure: its
histidine protonation is *observed*, not predicted. The gate was
nevertheless feeding `pdb2gmx` a receptor in which every histidine was
the generic `HIS`, which leaves the choice to pdb2gmx's hydrogen-bond
heuristic. Nine of eleven agreed with the neutron data by luck. One did
not: **His256, the H of the K10-T57-H256 catalytic triad**, is observed
with the proton on ND1 and was being assigned NE2-H.

Discarding the measurement that motivated the exemplar, at the
catalytic residue, is not something to disclose as a limitation. So the
observed states are written into the receptor instead.

This is receptor PREPARATION, which is an input to Dock2MD rather than
one of its claimed capabilities -- the same standing as the conventional
arm's ligand prep. The output is fed through the template's ordinary
`input.complex` key: no new config key, no template change, no package
change. What the package accepts is unchanged; only the receptor handed
to it is now correct.

The mapping is DERIVED from the neutron file, never typed in. A
hand-copied table is one transcription slip away from silently
reintroducing exactly the defect this fixes.

Unobserved is not the same as unknown-so-guess
----------------------------------------------
A histidine with no hydrogen or deuterium on either nitrogen has not
been measured. Absence of observation is not evidence of a state, so
such a residue is deliberately LEFT as `HIS` for pdb2gmx to assign, and
reported as heuristic. That keeps what was measured and what was
inferred separable in the Methods section instead of blurring them.

Usage:
    python apply_observed_protonation.py NEUTRON.pdb IN.pdb OUT.pdb
"""
from __future__ import annotations

import sys
from collections import defaultdict
from pathlib import Path

# GROMACS AMBER ports name the variants HID/HIE/HIP. The CHARMM ports
# call the same three states HSD/HSE/HSP; the gate runs amber14sb.
ND1_ONLY = "HID"   # neutral, proton on ND1
NE2_ONLY = "HIE"   # neutral, proton on NE2
BOTH = "HIP"       # doubly protonated, +1
UNOBSERVED = "HIS"  # left generic on purpose -- see module docstring


def observed_states(neutron_pdb: Path) -> dict[int, str]:
    """Read each histidine's state off the deuteriums/hydrogens."""
    donors: dict[int, set[str]] = defaultdict(set)
    seen: set[int] = set()
    for line in neutron_pdb.read_text().splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        if line[17:20].strip() != "HIS":
            continue
        resi = int(line[22:26])
        seen.add(resi)
        atom = line[12:16].strip()
        # DD1/HD1 sits on ND1; DE2/HE2 sits on NE2.
        if atom in ("DD1", "HD1"):
            donors[resi].add("ND1")
        elif atom in ("DE2", "HE2"):
            donors[resi].add("NE2")

    states: dict[int, str] = {}
    for resi in sorted(seen):
        d = donors.get(resi, set())
        if d == {"ND1", "NE2"}:
            states[resi] = BOTH
        elif d == {"ND1"}:
            states[resi] = ND1_ONLY
        elif d == {"NE2"}:
            states[resi] = NE2_ONLY
        else:
            states[resi] = UNOBSERVED
    return states


def main(neutron: Path, src: Path, dst: Path) -> None:
    states = observed_states(neutron)
    if not states:
        raise SystemExit(f"no histidines found in {neutron} -- wrong file?")

    lines = src.read_text().splitlines(keepends=True)
    complex_his: set[tuple[str, int]] = set()
    for line in lines:
        if line.startswith("ATOM  ") and line[17:20].strip() == "HIS":
            complex_his.add((line[21], int(line[22:26])))

    # Refuse rather than silently skipping a residue the neutron file
    # does not cover: a histidine left generic because it was missed is
    # indistinguishable, downstream, from one left generic on purpose.
    missing = sorted({r for _, r in complex_his} - set(states))
    if missing:
        raise SystemExit(
            f"histidines {missing} are in the receptor but absent from "
            f"{neutron.name}; refusing to emit a partly-observed receptor"
        )

    out, changed = [], defaultdict(int)
    for line in lines:
        if line.startswith("ATOM  ") and line[17:20].strip() == "HIS":
            state = states[int(line[22:26])]
            if state != UNOBSERVED:
                line = line[:17] + f"{state:<3}" + line[20:]
                changed[state] += 1
        out.append(line)
    dst.write_text("".join(out))

    print(f"  {src.name} -> {dst.name}")
    for resi in sorted(states):
        chains = sorted(c for c, r in complex_his if r == resi)
        note = "  <- UNOBSERVED, left to pdb2gmx" if states[resi] == UNOBSERVED else ""
        print(f"    HIS{resi:<4} {states[resi]}  chains {''.join(chains)}{note}")
    print(f"    atoms renamed: {dict(changed)}")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]))
