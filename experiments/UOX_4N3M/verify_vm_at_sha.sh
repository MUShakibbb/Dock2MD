#!/usr/bin/env bash
#
# Prove that md-runner's dock2md tree IS a specific commit -- not "main
# around the time something merged".
#
# `git archive` strips git metadata, so the VM has no HEAD to report and
# cannot be asked what commit it is. A SHA written into a text file would
# be a label, not evidence: it would still say the right thing if the
# upload silently failed or if someone later edited a file in place.
#
# So the check is by CONTENT. A deterministic manifest -- sha256 of every
# tracked file under src/, sorted by path -- is built from the commit
# locally and rebuilt from the VM's filesystem, and the two manifest
# digests must match exactly. That can only hold if the VM's tree is
# byte-identical to that commit.
#
# Build artifacts are excluded, and the exclusion list is deliberately
# narrow: `__pycache__`/`*.pyc` and `*.egg-info/`, both created by
# `pip install -e .` and neither present in any commit. Excluding them is
# not a convenience -- comparing them would make the check fail for a
# tree that is in fact correct, and a check that cries wolf gets ignored.
# Nothing else is excluded, so a stray source file still fails.
#
# The asymmetry matters and is checked separately: extra generated files
# are tolerable, but a tracked file MISSING from the VM never is.
#
# Usage: verify_vm_at_sha.sh <sha> [instance] [zone]
set -euo pipefail
SHA="$1"
VM="${2:-md-runner}"
ZONE="${3:-us-central1-b}"
REMOTE_SRC="/mnt/data/dock2md-repo/src"

command -v git >/dev/null || { echo "git required"; exit 1; }
FULL_SHA=$(git rev-parse "$SHA^{commit}")
echo "target commit: $FULL_SHA"
echo "subject:       $(git log -1 --format=%s "$FULL_SHA")"

# --- local manifest, straight from the commit object ------------------
LOCAL_MANIFEST=$(mktemp)
git ls-tree -r --name-only "$FULL_SHA" -- src \
  | sort \
  | while IFS= read -r f; do
      printf '%s  %s\n' "$(git show "$FULL_SHA:$f" | sha256sum | cut -d' ' -f1)" "$f"
    done > "$LOCAL_MANIFEST"
LOCAL_DIGEST=$(sha256sum < "$LOCAL_MANIFEST" | cut -d' ' -f1)
LOCAL_FILES=$(wc -l < "$LOCAL_MANIFEST")
echo "local:  $LOCAL_FILES files under src/, manifest digest ${LOCAL_DIGEST:0:16}..."

# --- remote manifest, from the filesystem the gate will import --------
REMOTE_OUT=$(gcloud compute ssh "$VM" --zone "$ZONE" --command "
  cd '$REMOTE_SRC/..' 2>/dev/null || { echo 'NO_TREE'; exit 0; }
  find src -type f ! -path '*/__pycache__/*' ! -name '*.pyc' \
       ! -path '*.egg-info/*' | LC_ALL=C sort | while IFS= read -r f; do
    printf '%s  %s\n' \"\$(sha256sum \"\$f\" | cut -d' ' -f1)\" \"\$f\"
  done | sha256sum | cut -d' ' -f1
  find src -type f ! -path '*/__pycache__/*' ! -name '*.pyc' \
       ! -path '*.egg-info/*' | wc -l
" 2>/dev/null | tr -d '\r' | grep -vE '^\s*$' | tail -2)

REMOTE_DIGEST=$(echo "$REMOTE_OUT" | head -1)
REMOTE_FILES=$(echo "$REMOTE_OUT" | tail -1)
echo "remote: $REMOTE_FILES files under src/, manifest digest ${REMOTE_DIGEST:0:16}..."

rm -f "$LOCAL_MANIFEST"

if [ "$LOCAL_DIGEST" = "$REMOTE_DIGEST" ]; then
  echo
  echo "VERIFIED: md-runner's src/ is byte-identical to $FULL_SHA"
  exit 0
fi
echo
echo "MISMATCH: the VM is NOT at $FULL_SHA."
echo "  local files=$LOCAL_FILES remote files=$REMOTE_FILES"
echo "  Re-sync before launching. Do not record the SHA in provenance."
exit 1
