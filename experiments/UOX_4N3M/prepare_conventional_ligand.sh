#!/usr/bin/env bash
#
# ==========================================================================
# PROVENANCE WARNING (added 2026-09-29; comment only, behaviour unchanged).
# This route's output depends on the Open Babel BUILD. The UOX production
# conventional ligand was generated here under Open Babel 3.2.1 (neutral,
# 14 atoms, net 0). Under the build the environment files declare
# (conda-forge openbabel 3.1.1, which reports itself as "3.1.0"), the same
# `-p 7.4` on the same input returns a +1 species (13 atoms) with no warning
# (EV-UOX-007 addendum). The "measured 2026-09-03 ... unambiguous" note
# below was true of the build it was measured on, not of every build.
# Check `obabel -V` before running. Do NOT use this script to regenerate
# the historical arm: its production input is preserved byte-identically
# in experiments/UOX_4N3M/provenance/production_inputs/ (SHA256 ebfe4c60...).
# ==========================================================================
#
# The CONVENTIONAL arm's ligand, produced by the conventional route itself.
#
# Pre-registration §3 defines this arm's source as "geometry perception +
# pH model from the pose", and names the tools: `obabel -h`,
# `obabel -p 7.0`, `obabel -p 7.4`.
#
# This script exists so that the conventional arm is the OUTPUT of that
# route rather than a reconstruction of what the route would produce. The
# distinction matters even when the two agree: the benchmark's claim is
# about conventional preparation, so the conventional ligand has to have
# actually come from it. A hand-built stand-in would make the arm's
# provenance an assertion instead of a record, and would mask any future
# change in the tool's behaviour.
#
# Measured 2026-09-03: all three variants give an identical answer for
# this ligand -- 11 heavy atoms unchanged from the crystal (drift
# 0.000 A), 3 hydrogens on N1/N3/N9, net charge 0. So the choice among
# them is immaterial here, and `-p 7.4` is used as the physiological
# default. That agreement is itself a small result: the conventional
# route is unambiguous for 8-azaxanthine, which means the arm difference
# cannot be blamed on an arbitrary tool choice.
#
# The REFERENCE arm is deliberately NOT produced here. Its source, per the
# same table, is "curated from the neutron structure" -- so curation is
# its specified provenance, not a shortcut, and it is built by
# `build_ligand_states.py` from the observed DN1/DN9 positions.
set -o pipefail
LIGAND_PDB=$1          # crystal ligand, heavy atoms, from build_system.py
OUT_DIR=$2
MODE=${3:--p 7.4}
mkdir -p "$OUT_DIR" || exit 1

echo "conventional route: obabel $MODE"
obabel "$LIGAND_PDB" -O "$OUT_DIR/ligand_conventional.mol2" $MODE \
    > "$OUT_DIR/obabel.log" 2>&1 || { cat "$OUT_DIR/obabel.log"; exit 1; }
obabel "$LIGAND_PDB" -O "$OUT_DIR/ligand_conventional.sdf" $MODE \
    >> "$OUT_DIR/obabel.log" 2>&1 || { cat "$OUT_DIR/obabel.log"; exit 1; }

# Record every variant's answer, so "all three agree" stays a measurement
# rather than a claim in a comment.
for variant in "-h" "-p 7.0" "-p 7.4"; do
  tag=$(echo "$variant" | tr -d ' .-')
  obabel "$LIGAND_PDB" -O "$OUT_DIR/variant_${tag}.mol2" $variant \
      >> "$OUT_DIR/obabel.log" 2>&1
done
echo "  wrote $OUT_DIR/ligand_conventional.{mol2,sdf} and three variants"
