#!/usr/bin/env bash
#
# Launch the 25 ns technical gate on md-runner, with execution provenance
# that is verified rather than asserted.
#
# The required chain, in order, and the script REFUSES at any break:
#
#   merged commit -> VM re-synced FROM that commit -> VM verified
#   byte-identical to it -> SHA + manifest digest recorded -> capability
#   and config sanity check -> launch
#
# "Latest main around the time the PR merged" is explicitly not good
# enough: the point is that the trajectory can be traced to one commit.
#
# Per pre-registration §6 this is a TECHNICAL gate. It confirms the run
# executes, is stable, produces its outputs, and that ligand_rmsd is
# produced. It does NOT look at H5 occupancy or any biological endpoint,
# and nothing it shows may reopen OPEN-2.
#
# Usage: launch_gate.sh <merged-sha> [instance] [zone]
set -euo pipefail
SHA_IN="${1:?usage: launch_gate.sh <merged-sha> [instance] [zone]}"
VM="${2:-md-runner}"
ZONE="${3:-us-central1-b}"
HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"

cd "$REPO"
SHA=$(git rev-parse "$SHA_IN^{commit}")
echo "=== [1/6] target commit ==="
echo "  $SHA"
echo "  $(git log -1 --format='%s' "$SHA")"

# The commit must actually contain the merge, not merely be near it.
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

echo "=== [4/6] record provenance beside the run ==="
MANIFEST=$(git ls-tree -r --name-only "$SHA" -- src | LC_ALL=C sort \
  | while IFS= read -r f; do
      printf '%s  %s\n' "$(git show "$SHA:$f" | sha256sum | cut -d' ' -f1)" "$f"
    done | sha256sum | cut -d' ' -f1)
gcloud compute ssh "$VM" --zone "$ZONE" --command "
  cd /mnt/data/uox_gate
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

echo "=== [5/6] pre-launch sanity check ==="
gcloud compute ssh "$VM" --zone "$ZONE" --command '
  set -e
  cd /mnt/data/uox_gate
  PY=/mnt/data/envs/dock2md_clean/bin/python
  for d in arm1_reference_monoanion arm2_conventional_neutral; do
    cd "/mnt/data/uox_gate/$d"
    $PY -c "
from pathlib import Path
from dock2md.md_workflow_config import load_md_workflow_config
c = load_md_workflow_config(Path(\"md_standard.yaml\"))
caps = sorted(c.analysis_capabilities)
assert \"ligand_rmsd\" in caps, \"ligand_rmsd MISSING -- primary endpoint 2\"
assert \"reference_interactions\" not in caps, \"reference_interactions must be OFF for a technical gate\"
assert c.replicas == 1, f\"replicas={c.replicas}, gate expects 1\"
print(f\"  $d: OK  {c.protocol.get(\"production_length_ns\")} ns, replicas {c.replicas}, {len(caps)} capabilities\")
"
  done' 2>&1 | tail -4

echo "=== [6/6] launching ==="
# ONE background driver running the arms in sequence -- not two
# concurrent jobs. There is a single L4: running both at once would halve
# each arm's GPU, make the measured 76.6 ns/day estimate meaningless, and
# put the two arms in contention with each other, which is a poor
# property for a comparison whose whole premise is that the arms differ
# in exactly one thing.
gcloud compute ssh "$VM" --zone "$ZONE" --command '
  cat > /mnt/data/uox_gate/run_arms.sh <<"EOS"
#!/usr/bin/env bash
# Arms in sequence on the single L4. Each arm is timed so the wall-clock
# can be checked against the 76.6 ns/day benchmark afterwards.
# Put the declared env bin directory on PATH. acpype needs more than
# its own binary -- it shells out to antechamber, parmchk2, sqm and
# obabel, and wiring those one at a time treats symptoms. The env built
# from environment.yml carries all of them together.
# NOTE: no apostrophes in this block -- it lives inside a single-quoted
# ssh --command, and one apostrophe closes that quote.
export PATH="/mnt/data/envs/dock2md_clean/bin:$PATH"
cd /mnt/data/uox_gate
for d in arm1_reference_monoanion arm2_conventional_neutral; do
  cd "/mnt/data/uox_gate/$d"
  echo "=== $d starting $(date -u +%Y-%m-%dT%H:%M:%SZ) ===" >> ../gate_progress.log
  /mnt/data/envs/dock2md_clean/bin/python -m dock2md md run md_standard.yaml \
      > gate_run.log 2>&1
  echo "=== $d exited $? at $(date -u +%Y-%m-%dT%H:%M:%SZ) ===" >> ../gate_progress.log
done
echo "=== ALL ARMS DONE $(date -u +%Y-%m-%dT%H:%M:%SZ) ===" >> ../gate_progress.log
EOS
  chmod +x /mnt/data/uox_gate/run_arms.sh
  cd /mnt/data/uox_gate
  : > gate_progress.log
  setsid nohup ./run_arms.sh > driver.log 2>&1 < /dev/null &
  echo "  driver pid $!"
  sleep 8
  echo "  --- first progress lines ---"
  cat gate_progress.log 2>/dev/null | head -3
' 2>&1 | tail -6
echo
echo "Launched: arms run SEQUENTIALLY on the single L4, ~8 h each at the"
echo "measured 76.6 ns/day. Progress: /mnt/data/uox_gate/gate_progress.log"
