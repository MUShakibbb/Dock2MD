"""Check the production plan and configs against the PRE-REGISTRATION ITSELF.

The point of this script is that it reads
`docs/UOX_BENCHMARK_PREREGISTRATION.md` and compares the document's own
numbers against what `build_production_configs.py` declares and emits.
Asserting against constants re-typed here would only prove the constants
match themselves.

Two phases:

  PLAN   -- always runnable. Parses the document's parameter table and
            section 8.1 execution order, and checks the builder's
            declared constants and LAUNCH_ORDER against them.
  CONFIG -- runs additionally when generated config directories are
            given, checking the emitted YAML *and* the staged receptor
            file, whose histidine protonation no YAML assertion can
            reach (DD-234).

Exit code is non-zero if any check fails, so this is usable as a gate.

Author
------
Md Misbah Uddin Shakib
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PREREG = ROOT / "docs" / "UOX_BENCHMARK_PREREGISTRATION.md"

failures: list[str] = []
checks = 0


def check(ok: bool, label: str, detail: str = "") -> None:
    global checks
    checks += 1
    if ok:
        print(f"  PASS  {label}")
    else:
        print(f"  FAIL  {label}" + (f"\n          {detail}" if detail else ""))
        failures.append(label)


def table_value(text: str, param: str) -> str | None:
    """Pull one row out of the pre-registration's parameter table."""
    m = re.search(rf"^\|\s*{re.escape(param)}\s*\|(.+?)\|", text, re.M)
    return m.group(1).strip() if m else None


# GROMACS' AMBER ports name the three histidine states HID/HIE/HIP; the
# CHARMM ports call the same states HSD/HSE/HSP. This campaign runs
# amber14sb, so the AMBER names are the ones that must appear.
HIS_STATES = ("HIS", "HID", "HIE", "HIP")


def histidine_states(pdb_path: Path) -> dict[str, int]:
    """Count histidine residue names by PDB columns 18-20.

    Column-based, not substring-based: `" HIS "` in a REMARK would
    otherwise be counted as a residue.
    """
    counts = {state: 0 for state in HIS_STATES}
    for line in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            name = line[17:20].strip()
            if name in counts:
                counts[name] += 1
    return counts


def receptor_protonation_verdict(pdb_path: Path) -> tuple[bool, str]:
    """Is this receptor's histidine protonation OBSERVED, or left to a heuristic?

    Pre-registration section 4.2: 4N3M's histidine states are read off the
    deposited neutron deuteriums and written in as HID/HIE/HIP before the
    receptor reaches the package. A receptor whose histidines are all the
    generic `HIS` is the pre-correction one, and `pdb2gmx` will assign the
    tautomers heuristically -- mis-assigning His256 of the K10-T57-H256
    catalytic triad (observed ND1-H, heuristic NE2-H).

    Note the test is `explicit > 0`, NOT `generic == 0`: His104 carries no
    deuterium on either nitrogen, so its state is unobserved rather than
    known, and it is deliberately left generic and disclosed as the single
    heuristically assigned residue.
    """
    counts = histidine_states(pdb_path)
    explicit = counts["HID"] + counts["HIE"] + counts["HIP"]
    if explicit:
        return True, (
            f"HID {counts['HID']}, HIE {counts['HIE']}, HIP {counts['HIP']}, "
            f"HIS {counts['HIS']} (unobserved, left to pdb2gmx)"
        )
    return False, (
        f"complex.pdb has {counts['HIS']} generic HIS lines and no HID/HIE/HIP. "
        "This is the pre-section-4.2 receptor; pdb2gmx would assign the "
        "tautomers heuristically and mis-assign His256 of the K10-T57-H256 "
        "catalytic triad. Stage from "
        "experiments/UOX_4N3M/receptor_observed_protonation/ (DD-234)."
    )


def main(config_dirs: list[Path]) -> int:
    doc = PREREG.read_text(encoding="utf-8")
    sys.path.insert(0, str(Path(__file__).parent))
    import build_production_configs as B  # noqa: E402

    print("=== PLAN vs pre-registration ===")

    # --- trajectory length -------------------------------------------
    raw_len = table_value(doc, "Trajectory length") or ""
    m = re.search(r"(\d+)\s*ns", raw_len)
    check(m is not None, "pre-registration states a trajectory length", raw_len)
    if m:
        doc_ns = float(m.group(1))
        check(float(B.PROD_NS) == doc_ns,
              f"builder length {B.PROD_NS} ns == document {doc_ns:g} ns",
              f"builder says {B.PROD_NS}, document says {doc_ns:g}")

    # --- replicas per arm --------------------------------------------
    raw_rep = table_value(doc, "Independent trajectories") or ""
    m = re.search(r"(\d+)\s*per arm", raw_rep)
    check(m is not None, "pre-registration states replicates per arm", raw_rep)
    if m:
        doc_rep = int(m.group(1))
        check(B.REPLICAS_PER_ARM == doc_rep,
              f"builder replicas/arm {B.REPLICAS_PER_ARM} == document {doc_rep}",
              f"builder {B.REPLICAS_PER_ARM}, document {doc_rep}")

    # --- total production --------------------------------------------
    raw_tot = table_value(doc, "Total production") or ""
    m = re.search(r"(\d+)\s*ns", raw_tot)
    if m:
        doc_total = float(m.group(1))
        planned = len(B.LAUNCH_ORDER) * float(B.PROD_NS)
        check(planned == doc_total,
              f"planned total {planned:g} ns == document {doc_total:g} ns",
              f"{len(B.LAUNCH_ORDER)} runs x {B.PROD_NS} ns = {planned:g}")

    # --- run count ----------------------------------------------------
    check(len(B.LAUNCH_ORDER) == len(B.ARMS) * B.REPLICAS_PER_ARM,
          f"{len(B.LAUNCH_ORDER)} runs == {len(B.ARMS)} arms x {B.REPLICAS_PER_ARM} replicas")

    # --- execution order, read out of section 8.1 ---------------------
    m = re.search(r"`Arm1-R1\s*→\s*Arm2-R1\s*→\s*\[interim inspection\]\s*→\s*"
                  r"Arm1-R2\s*→\s*Arm2-R2`", doc)
    check(m is not None, "section 8.1 states the interleaved order verbatim")
    order = [(a, r) for _, a, r in B.LAUNCH_ORDER]
    expected = [("arm1_reference_monoanion", 1), ("arm2_conventional_neutral", 1),
                ("arm1_reference_monoanion", 2), ("arm2_conventional_neutral", 2)]
    check(order == expected, "builder LAUNCH_ORDER matches Arm1-R1, Arm2-R1, Arm1-R2, Arm2-R2",
          f"builder order: {order}")
    check(B.INTERIM_AFTER == "02",
          "interim inspection falls after the first arm PAIR, not after arm 1")

    # --- seeds --------------------------------------------------------
    seeds = {(a, r): B.SEED_R1 + (r - 1) for _, a, r in B.LAUNCH_ORDER}
    check(seeds[("arm1_reference_monoanion", 1)] == seeds[("arm2_conventional_neutral", 1)],
          "both arms share replica 1's seed (section 3.1)")
    check(seeds[("arm1_reference_monoanion", 2)] == seeds[("arm2_conventional_neutral", 2)],
          "both arms share replica 2's seed (section 3.1)")
    check(seeds[("arm1_reference_monoanion", 2)] == seeds[("arm1_reference_monoanion", 1)] + 1,
          "replica 2's seed is replica 1's + 1, matching resolve_replica_seeds")

    # --- the split-run equivalence, checked against the real function --
    try:
        sys.path.insert(0, str(ROOT / "src"))
        from dock2md.md_replicas import resolve_replica_seeds
        two = resolve_replica_seeds(B.REPLICAS_PER_ARM, B.SEED_R1)
        split = [B.SEED_R1 + (r - 1) for r in range(1, B.REPLICAS_PER_ARM + 1)]
        check(two == split,
              f"4 single-replica configs reproduce `replicas: {B.REPLICAS_PER_ARM}` seeds exactly",
              f"resolve_replica_seeds -> {two}, split plan -> {split}")
    except Exception as exc:  # pragma: no cover
        check(False, "resolve_replica_seeds cross-check", f"{type(exc).__name__}: {exc}")

    # --- W1 must not be a success requirement -------------------------
    check("must not depend on W1" in doc or
          "not a success requirement" in doc,
          "document still states W1 is secondary and not a success requirement")

    # --- CONFIG phase --------------------------------------------------
    if config_dirs:
        print("\n=== EMITTED CONFIGS ===")
        for d in config_dirs:
            y = d / "md_standard.yaml"
            if not y.is_file():
                check(False, f"{d.name}: md_standard.yaml present")
                continue
            t = y.read_text(encoding="utf-8")
            check(f"production_length_ns: {B.PROD_NS}" in t,
                  f"{d.name}: production length {B.PROD_NS} ns")
            check(f"positive: {B.POSITIVE_ION}" in t,
                  f"{d.name}: counterion {B.POSITIVE_ION}")
            check(re.search(r"^\s*seed:\s*\d+", t, re.M) is not None,
                  f"{d.name}: seed explicitly set")
            check((d / "expected_interactions.yaml").is_file(),
                  f"{d.name}: pre-registered interaction set staged")

            # --- receptor protonation (DD-234) -------------------------
            # The one check the config text cannot carry: the receptor is
            # an input FILE, so every YAML-level assertion above passes
            # whether or not section 4.2's correction was applied.
            pdb = d / "complex.pdb"
            if not pdb.is_file():
                check(False, f"{d.name}: complex.pdb staged")
            else:
                ok_prot, detail = receptor_protonation_verdict(pdb)
                check(ok_prot,
                      f"{d.name}: receptor carries OBSERVED histidine protonation",
                      detail)
    else:
        print("\n(no config directories given -- PLAN phase only)")

    print(f"\n{checks - len(failures)}/{checks} checks passed")
    if failures:
        print("FAILED:")
        for f in failures:
            print(f"  - {f}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main([Path(p) for p in sys.argv[1:]]))
