#!/usr/bin/env bash
#
# ARM 1 (reference) -- the ligand, produced BY THE PACKAGE.
#
# This benchmark exists to prove the package. Chemistry-aware ligand
# reconstruction from a reference is the package's headline feature, so
# arm 1's ligand has to come out of `dock2md reconstruct-ligand` -- not
# out of a script alongside it that happens to produce the same answer.
# A hand-built artifact that matches demonstrates nothing about the
# package, which is the only thing under test.
#
# The asymmetry is deliberate and is the rule, not an exception:
#
#   arm 1 = the CLAIM     -> must run through the package
#   arm 2 = the BASELINE  -> conventional preparation is explicitly NOT a
#                            package feature, so prepare_conventional_ligand.sh
#                            uses obabel directly, and using the package
#                            there would be the error.
#
# The curated reference SDF is a legitimate hand-made INPUT: pre-registration
# §3 names the reference arm's source as "curated from the neutron
# structure", so the N3-monoanion chemistry is curated, and the package
# then applies it to the crystal pose. Curation defines the chemistry;
# the package does the reconstruction.
#
# Note (DD-209): do NOT pass the raw BIOMT-expanded dimer here. It still
# carries the deposited deuteriums, and `Chem.RemoveHs` does not strip
# deuterium, so reconstruction over-valences. Use the D-stripped complex
# that build_system.py produces.
set -o pipefail
COMPLEX=$1            # D-stripped complex containing the ligand
CURATED_REF=$2        # curated monoanion chemistry (neutron-derived)
OUT=$3
RESNAME=${4:-AZ1}

python3 -m dock2md reconstruct-ligand \
    -c "$COMPLEX" -l "$CURATED_REF" -o "$OUT" --ligand-resname "$RESNAME" \
    || { echo "arm 1 reconstruction FAILED -- do not substitute a hand-built"; \
         echo "ligand; the package producing it is the point."; exit 1; }
echo "arm 1 ligand produced by the package: $OUT"
