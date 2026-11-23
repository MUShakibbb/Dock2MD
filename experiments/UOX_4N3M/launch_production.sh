#!/usr/bin/env bash
#
# Launch UOX PRODUCTION (4 x 100 ns) on md-runner, in the pre-registered
# order, with execution provenance verified rather than asserted.
#
# THIS SCRIPT DOES NOT DECIDE TO RUN PRODUCTION. Production authorisation
# is a separate decision (DD-223 owner-disposition addendum). Running
# this script IS the act of launching; do not run it speculatively.
#
# TWO PHASES, because section 8.1 puts an interim inspection between them:
#
#   phase 1:  01 arm1-R1  ->  02 arm2-R1     then HALT
#   ---- interim inspection (section 8.1) ----
#   phase 2:  03 arm1-R2  ->  04 arm2-R2
#
# Phase 2 REFUSES to start unless INTERIM_INSPECTION_DONE exists on the
# VM. That file is the record that the inspection happened; a comment
# saying "remember to inspect" would not be.
#
# The required provenance chain, and the script refuses at any break:
#   merged commit -> VM re-synced FROM that commit -> VM verified
#   byte-identical -> SHA + manifest digest recorded -> storage preflight
#   -> config sanity -> launch
#
# Usage: launch_production.sh <merged-sha> <phase:1|2> [instance] [zone]
set -euo pipefail
SHA_IN="${1:?usage: launch_production.sh <merged-sha> <phase:1|2> [instance] [zone]}"
PHASE="${2:?phase must be 1 or 2}"
VM="${3:-md-runner}"
ZONE="${4:-us-central1-b}"
HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
REMOTE=/mnt/data/uox_production
PY=/mnt/data/envs/dock2md_clean/bin/python

case "$PHASE" in
  1) RUNS="01_arm1_reference_monoanion_r1 02_arm2_conventional_neutral_r1" ;;
  2) RUNS="03_arm1_reference_monoanion_r2 04_arm2_conventional_neutral_r2" ;;
  *) echo "REFUSING: phase must be 1 or 2, got '$PHASE'"; exit 1 ;;
esac

cd "$REPO"
SHA=$(git rev-parse "$SHA_IN^{commit}")
echo "=== [1/6] target commit ==="
echo "  $SHA"
echo "  $(git log -1 --format='%s' "$SHA")"
if ! git merge-base --is-ancestor "$SHA" origin/main 2>/dev/null && \
   [ "$SHA" != "$(git rev-parse origin/main)" ]; then
  echo "REFUSING: $SHA is not on origin/main."; exit 1
fi

echo "=== [2/6] export that exact commit and re-sync the VM ==="
TGZ=$(mktemp /tmp/dock2md_XXXX.tgz)
git archive --format=tar.gz -o "$TGZ" "$SHA" src pyproject.toml
gcloud compute scp "$TGZ" "$VM:/mnt/data/dock2md_sync.tgz" --zone "$ZONE" >/dev/null
rm -f "$TGZ"
gcloud compute ssh "$VM" --zone "$ZONE" --command '
  set -e
  cd /mnt/data
  rm -rf dock2md-repo.prev
  [ -d dock2md-repo ] && mv dock2md-repo dock2md-repo.prev
  mkdir -p dock2md-repo && cd dock2md-repo
  tar xzf ../dock2md_sync.tgz
  /mnt/data/envs/dock2md_clean/bin/pip install -e . --no-deps -q 2>&1 | tail -1
' >/dev/null
echo "  re-synced"

echo "=== [3/6] VERIFY the VM is byte-identical to that commit ==="
bash "$HERE/verify_vm_at_sha.sh" "$SHA" "$VM" "$ZONE" || {
  echo "REFUSING TO LAUNCH: verification failed."; exit 1; }

echo "=== [3b/6] record provenance beside the run (the gate's step 4) ==="
# The 25 ns gate recorded commit + manifest digest into environment.txt
# beside the run; production trajectories deserve the same record. The
# launcher's earlier draft verified but never persisted -- fixed here so
# the campaign's execution provenance is a file beside the data, not a
# claim in a transcript.
MANIFEST=$(git ls-tree -r --name-only "$SHA" -- src | LC_ALL=C sort \
  | while IFS= read -r f; do
      printf '%s  %s\n' "$(git show "$SHA:$f" | sha256sum | cut -d' ' -f1)" "$f"
    done | sha256sum | cut -d' ' -f1)
gcloud compute ssh "$VM" --zone "$ZONE" --command "
  cd $REMOTE
  {
    echo ''
    echo '# --- execution provenance (verified, not asserted) ---'
    echo 'dock2md_commit:      $SHA'
    echo 'src_manifest_sha256: $MANIFEST'
    echo 'verified_at:         '\$(date -u +%Y-%m-%dT%H:%M:%SZ)
    echo 'verification:        src/ byte-identical to the commit above'
  } >> environment.txt
  tail -6 environment.txt
" 2>&1 | tail -7

echo "=== [4/6] storage preflight ==="
# A 25 ns arm consumed 13 GB of run_output/. At 100 ns each run is ~4x,
# so ~52 GB per run. Refusing here costs a minute; discovering it at 80%
# of a multi-day run costs the run.
NEED_GB=$(( 52 * $(echo "$RUNS" | wc -w) ))
gcloud compute ssh "$VM" --zone "$ZONE" --command "
  AVAIL=\$(df -BG --output=avail /mnt/data | tail -1 | tr -dc '0-9')
  echo \"  available: \${AVAIL} GB   this phase needs: ~${NEED_GB} GB\"
  if [ \"\$AVAIL\" -lt ${NEED_GB} ]; then
    echo '  REFUSING: insufficient space. Grow md-data, offload completed'
    echo '  runs, or decide on water_site (see docs/DOC_INDEX.md, Removed documents).'
    exit 1
  fi
" || { echo "REFUSING TO LAUNCH: storage preflight failed."; exit 1; }

if [ "$PHASE" = "2" ]; then
  echo "=== [4b] interim inspection gate (section 8.1) ==="
  gcloud compute ssh "$VM" --zone "$ZONE" --command "
    if [ ! -f $REMOTE/INTERIM_INSPECTION_DONE ]; then
      echo '  REFUSING: $REMOTE/INTERIM_INSPECTION_DONE is absent.'
      echo '  Section 8.1 places an interim inspection between the first and'
      echo '  second replica pair. Phase 2 must not start before it happens.'
      exit 1
    fi
    echo '  interim inspection recorded:'; cat $REMOTE/INTERIM_INSPECTION_DONE
  " || { echo "REFUSING TO LAUNCH PHASE 2."; exit 1; }
fi

echo "=== [5/6] pre-launch config sanity ==="
# NOTE the inversion from the gate: production REQUIRES
# reference_interactions, because that is how primary endpoint 1 is
# scored. The gate asserted its ABSENCE (section 6).
for d in $RUNS; do
  gcloud compute ssh "$VM" --zone "$ZONE" --command "
    set -e
    cd $REMOTE/$d
    $PY -c \"
from pathlib import Path
from dock2md.md_workflow_config import load_md_workflow_config
c = load_md_workflow_config(Path('md_standard.yaml'))
caps = sorted(c.analysis_capabilities)
ns = c.protocol.get('production_length_ns')
assert 'ligand_rmsd' in caps, 'ligand_rmsd MISSING -- primary endpoint 2'
assert 'reference_interactions' in caps, 'reference_interactions MISSING -- primary endpoint 1 cannot be scored'
assert c.replicas == 1, f'replicas={c.replicas}, production stages one replica per directory'
assert float(ns) == 100.0, f'production_length_ns={ns}, expected 100.0'
print(f'  $d: OK  {ns} ns, replicas {c.replicas}, {len(caps)} capabilities')
\"
  " 2>&1 | tail -2
done

echo "=== [6/6] launching phase $PHASE ==="
# ONE background driver running the runs in sequence -- never concurrently.
# There is a single L4; running two at once halves each run's GPU, makes
# the measured throughput meaningless, and puts the arms in contention,
# which is a poor property for a comparison whose premise is that they
# differ in exactly one thing.
gcloud compute ssh "$VM" --zone "$ZONE" --command "
  cat > $REMOTE/run_phase${PHASE}.sh <<'EOS'
#!/usr/bin/env bash
# NOTE: no apostrophes in this block -- it lives inside a quoted
# ssh --command and one apostrophe would close the quote.
export PATH=\"/mnt/data/envs/dock2md_clean/bin:\$PATH\"
for d in $RUNS; do
  cd \"$REMOTE/\$d\"
  echo \"=== \$d starting \$(date -u +%Y-%m-%dT%H:%M:%SZ) ===\" >> $REMOTE/production_progress.log
  /mnt/data/envs/dock2md_clean/bin/python -m dock2md md run md_standard.yaml \\
      > production_run.log 2>&1
  echo \"=== \$d exited \$? at \$(date -u +%Y-%m-%dT%H:%M:%SZ) ===\" >> $REMOTE/production_progress.log
done
echo \"=== PHASE ${PHASE} DONE \$(date -u +%Y-%m-%dT%H:%M:%SZ) ===\" >> $REMOTE/production_progress.log
EOS
  chmod +x $REMOTE/run_phase${PHASE}.sh
  cd $REMOTE
  setsid nohup ./run_phase${PHASE}.sh > driver_phase${PHASE}.log 2>&1 < /dev/null &
  echo \"  driver pid \$!\"
  sleep 8
  tail -3 $REMOTE/production_progress.log 2>/dev/null
" 2>&1 | tail -6

echo
echo "Phase $PHASE launched. Runs execute SEQUENTIALLY on the single L4."
echo "At the gate's measured 76.6-98 ns/day, each 100 ns run is ~24-31 h,"
echo "so a phase of two runs is roughly 2-3 days."
echo "Progress: $REMOTE/production_progress.log"
if [ "$PHASE" = "1" ]; then
  echo
  echo "WHEN PHASE 1 COMPLETES: the section 8.1 interim inspection is due."
  echo "See docs/UOX_CAMPAIGN.md, Part 6, 'Interim inspection' (the former UOX_ANALYSIS_PLAN.md)."
  echo "Phase 2 will refuse to start until INTERIM_INSPECTION_DONE exists."
fi
