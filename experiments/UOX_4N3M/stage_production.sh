#!/usr/bin/env bash
#
# Build the four production configs locally, validate them against the
# pre-registration, and stage them on the VM. Run this BEFORE
# launch_production.sh so that launching is a single command.
#
# Staging is not launching. This script copies files and starts nothing.
#
# Usage: stage_production.sh <build-dir> <upload-dir> [instance] [zone]
#   build-dir   holds arm1_package_reconstructed.sdf and ligand_conventional.sdf
#   upload-dir  holds complex_monoanion.pdb and complex_neutral.pdb
#
#               USE experiments/UOX_4N3M/receptor_observed_protonation/
#               -- NOT charmm_gui_upload/, which holds the PRE-section-4.2
#               receptor with all-generic `HIS` histidines. Staging from
#               there is refused at step [2/4] below (DD-234); see that
#               directory's README for why.
set -euo pipefail
BUILD="${1:?usage: stage_production.sh <build-dir> <upload-dir> [instance] [zone]}"
UPLOAD="${2:?upload dir required}"
VM="${3:-md-runner}"
ZONE="${4:-us-central1-b}"
HERE="$(cd "$(dirname "$0")" && pwd)"
OUT="$HERE/production_configs"
REMOTE=/mnt/data/uox_production

echo "=== [1/4] build the four configs ==="
python3 "$HERE/build_production_configs.py" "$BUILD" "$UPLOAD" "$OUT"

echo "=== [2/4] validate against the pre-registration ==="
python3 "$HERE/validate_production_configs.py" \
    "$OUT"/01_* "$OUT"/02_* "$OUT"/03_* "$OUT"/04_* \
  || { echo "REFUSING TO STAGE: configs do not match the pre-registration."; exit 1; }

echo "=== [3/4] stage on $VM ==="
gcloud compute ssh "$VM" --zone "$ZONE" --command "
  if [ -d $REMOTE ]; then
    echo '  REFUSING: $REMOTE already exists.'
    echo '  A completed or in-flight production run is provenance; this'
    echo '  script will not overwrite it. Move it aside deliberately, with'
    echo '  a timestamped name, exactly as the gate did'
    echo '  (uox_gate.superseded_genericHIS_<timestamp>).'
    exit 1
  fi
  mkdir -p $REMOTE
" || { echo "REFUSING TO STAGE."; exit 1; }

TGZ=$(mktemp /tmp/uox_prod_XXXX.tgz)
tar czf "$TGZ" -C "$OUT" .
gcloud compute scp "$TGZ" "$VM:$REMOTE/configs.tgz" --zone "$ZONE" >/dev/null
rm -f "$TGZ"
gcloud compute ssh "$VM" --zone "$ZONE" --command "
  cd $REMOTE && tar xzf configs.tgz && rm -f configs.tgz
  ls -1d $REMOTE/0*
"

echo "=== [4/4] staged ==="
echo "Launch phase 1 with:"
echo "  experiments/UOX_4N3M/launch_production.sh \$(git rev-parse origin/main) 1"
echo
echo "Staging started nothing. Production authorisation remains separate."
