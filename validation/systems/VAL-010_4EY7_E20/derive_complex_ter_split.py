"""Derive VAL-010's `complex_ter_split.pdb` from `complex_generic.pdb` (DD-311 route, DD-438 pattern).

The 4EY7 deposit has two `REMARK 465` gaps in chain A, PRO 258 to ASN 265 (0.711 nm between C and N) and
ASP 494 to PRO 498 (0.405 nm); `complex_generic.pdb` carries them as two chain breaks with no `TER`. Since
DD-311 Dock2MD refuses that input, loudly and correctly, because `gmx pdb2gmx` would otherwise bridge each gap
with a real peptide bond. Dock2MD does not build atoms (DN-001), so a run that needs this receptor starts from a
provenance-labelled input prepared outside the package, as DD-438 did for VAL-011.

This script writes that input: `complex_generic.pdb` plus exactly two `TER` records, one after the last atom of
chain A residue 258 and one after residue 494. No residue is modelled and no atom is added, moved or removed.
GROMACS then sees three fragments of the chain and writes no bond across either gap; the cut leaves PRO 258 and
ASP 494 with terminal carboxylates and ASN 265 and PRO 498 with N termini (the TER route DD-316 describes: a
modelling choice, not a repair). Both gaps sit 2.3 to 3.1 nm from donepezil (corpus.yaml, VAL-010 notes).

The output is byte-identical to `variants/A_ter_split.pdb` of the 2026-10-03 gap-route check
(`experiments/VAL-010_4EY7/gap_route_check_2026-10-03/`, DD-316's evidence), whose `md prepare` was measured to
succeed on GROMACS (3 moleculetypes, 104,245 atoms in the later archive comparison); the script asserts the hash.

Usage (from anywhere, in the dock2md environment):
    python derive_complex_ter_split.py [--out PATH]
Writes `inputs/complex_ter_split.pdb` next to this script by default and prints a JSON report. Exits non-zero if
any check fails.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "inputs" / "complex_generic.pdb"
EXPECTED_SOURCE_SHA256 = "34b90c960ba9d3c5637158b79b1a782bf29a45810e6bd4ed532ee019ebbc6357"
# The 2026-10-03 route check's variant A, whose `md prepare` was measured. Same bytes expected here.
EXPECTED_OUTPUT_SHA256 = "04c2470393cbed6914d44d3b61133caa6c6a56004a244d962c9850accc752041"

CHAIN = "A"
CUT_AFTER_RESIDUES = (258, 494)   # a TER follows the last ATOM of each; the next residues are 265 and 498


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _resnum(line: str) -> int:
    return int(line[22:26])


def derive(out_path: Path) -> dict:
    sys.path.insert(0, str(HERE.parents[2] / "src"))
    from dock2md.receptor_gaps import find_chain_gaps

    report: dict = {}
    checks: dict[str, bool] = {}

    report["source_sha256"] = _sha256(SOURCE)
    checks["source_hash_matches_asset"] = report["source_sha256"] == EXPECTED_SOURCE_SHA256
    lines = SOURCE.read_text().splitlines()

    last_atom: dict[int, int] = {}
    for i, ln in enumerate(lines):
        if ln.startswith("ATOM  ") and ln[21] == CHAIN and _resnum(ln) in CUT_AFTER_RESIDUES:
            last_atom[_resnum(ln)] = i
    checks["both_cut_residues_found"] = set(last_atom) == set(CUT_AFTER_RESIDUES)
    if not checks["both_cut_residues_found"]:
        report["checks"] = checks
        report["all_checks_pass"] = False
        return report

    out = list(lines)
    for resn in sorted(CUT_AFTER_RESIDUES, reverse=True):   # later cut first so the earlier index stays valid
        i = last_atom[resn]
        ref = lines[i]
        ter = f"TER   {int(ref[6:11]) + 1:5d}      {ref[17:20]} {ref[21]}{resn:4d}"
        out.insert(i + 1, ter.ljust(80))

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(out) + "\n")
    report["output"] = str(out_path)
    report["output_sha256"] = _sha256(out_path)

    new_lines = out_path.read_text().splitlines()
    checks["exactly_two_added_lines"] = len(new_lines) - len(lines) == 2
    added = [ln for ln in new_lines if ln not in lines]
    checks["added_lines_are_two_ter"] = len(added) == 2 and all(ln.startswith("TER") for ln in added)
    checks["source_lines_unchanged_and_in_order"] = [ln for ln in new_lines if not ln.startswith("TER")] == \
        [ln for ln in lines if not ln.startswith("TER")]
    checks["output_matches_gap_route_check_variant_A"] = report["output_sha256"] == EXPECTED_OUTPUT_SHA256

    gaps_in = find_chain_gaps(SOURCE)
    gaps_out = find_chain_gaps(out_path)
    report["chain_gaps_complex_generic"] = [
        f"{g.chain}: {g.from_residue} -> {g.to_residue} {g.distance_nm * 10:.2f} A" for g in gaps_in]
    report["chain_gaps_complex_ter_split"] = [f"{g.chain}: {g.from_residue} -> {g.to_residue}" for g in gaps_out]
    checks["unsplit_input_still_has_both_gaps"] = len(gaps_in) == 2
    checks["ter_split_has_no_gap"] = not gaps_out

    report["checks"] = checks
    report["all_checks_pass"] = all(checks.values())
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--out", type=Path, default=HERE / "inputs" / "complex_ter_split.pdb")
    args = parser.parse_args(argv)
    report = derive(args.out)
    print(json.dumps(report, indent=2))
    return 0 if report.get("all_checks_pass") else 1


if __name__ == "__main__":
    raise SystemExit(main())
