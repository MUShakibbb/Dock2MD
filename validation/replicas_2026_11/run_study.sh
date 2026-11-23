#!/usr/bin/env bash
# Run the twelve 5 ns replicas of the replica study (DD-442) one after another, replica-major, small to large:
#   r1 of VAL-004, VAL-006, VAL-003, VAL-010; then r2; then r3.
# A stopped study still leaves balanced sets.
#
# Usage:
#   run_study.sh <inputs-root> <threads>                         the whole study, continuing where it stopped
#   run_study.sh <inputs-root> <threads> --only DIR REP          one run
#   run_study.sh <inputs-root> <threads> --retry DIR REP         the one DD-151-rule retry of a run that failed
#   run_study.sh <inputs-root> <threads> --continue DIR REP      resume the SAME workspace after an interruption
#   <inputs-root>  directory holding <system dir>/<inputs and generated configs> (make_configs.py wrote the configs)
#   <threads>      mdrun's -nt, recorded in the run; the VM's vCPU count (the design proposes 8)
#
# Per attempt it APPENDS to <system dir>/<config>.log and <config>.exit (the exit code and time, one line per attempt;
# nothing is truncated, so the record of a failure survives), then runs the protocol-identity check, appends its exit
# code to <config>.identity, saves its output to <workspace>.protocol_identity.txt and writes a checksum manifest
# <workspace>.sha256.
#
# It STOPS, and does not continue, when
#   - a run exits non-zero, or
#   - the protocol-identity check exits non-zero. The run is kept and reported under its verdict; a re-run of the
#     study does not skip past it (the failed identity is on record in <config>.identity), or
#   - a config's last recorded exit is non-zero and the run has not been retried or continued: re-running the same
#     command would resume the failed workspace in place, which is not the DD-151 retry rule (one retry, infrastructure
#     failures only, a NEW workspace with the same seed). The decision, and the classification of the failure, are the
#     owner's.
# An interrupted run (workspace present, no recorded exit at all, e.g. the whole script was killed) is continued with
# --resume. --continue is for a failure the owner has judged a pure interruption (the process was OOM-killed or
# SIGTERMed, or the connection dropped, with mdrun's checkpoint intact): it resumes the same workspace and appends to the
# same record. It is a continuation, not a retry; write the decision in DEVIATIONS.md. A failure that arises from the
# simulated system is never continued.
set -u
usage() { echo "usage: $0 <inputs-root> <threads> [--only DIR REP | --retry DIR REP | --continue DIR REP]" >&2; exit 2; }
[ $# -ge 2 ] || usage
ROOT="$(cd "$1" && pwd)"; THREADS="$2"; shift 2
MODE="all"; ONLY_DIR=""; ONLY_REP=""
if [ $# -gt 0 ]; then
  [ $# -eq 3 ] || usage
  case "$1" in --only) MODE="only";; --retry) MODE="retry";; --continue) MODE="continue";; *) usage;; esac
  ONLY_DIR="$2"; ONLY_REP="$3"
fi
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
export PYTHONNOUSERSITE=1

last_code() { # $1 = a record file with one attempt per line, the code first; prints the last code, or nothing
  [ -f "$1" ] && awk 'NF{c=$1} END{if (c!="") print c}' "$1"
}

run_one() { # $1 = dir, $2 = replica, $3 = "" or "_retry1", $4 = "" or "continue"
  local dir="$1" rep="$2" suffix="$3" cont="${4:-}"
  local cfg="rep5ns_v1_replica_0${rep}${suffix}.yaml"
  local ws="run_output_v1_rep5ns_replica_0${rep}${suffix}"
  cd "$ROOT/$dir" || { echo "STOP: no $ROOT/$dir" >&2; return 1; }
  [ -f "$cfg" ] || { echo "STOP: $dir/$cfg missing (run make_configs.py)" >&2; return 1; }
  local prev; prev="$(last_code "$cfg.exit")"
  local ident; ident="$(last_code "$cfg.identity")"
  if [ "$cont" = "continue" ]; then
    # DEVIATIONS.md row 9 (DD-445): `md run --resume` does not continue an interrupted production from its checkpoint,
    # it re-runs the stage from step 0 in place, so --continue would be a hidden same-seed re-run. Disabled.
    echo "STOP: --continue is disabled (DEVIATIONS.md row 9, DD-445). An interrupted run is classified infrastructure and gets the one retry in a new workspace: make_configs.py --retry SYSTEM:REPLICA, then $0 $ROOT $THREADS --retry $dir $rep" >&2; return 1
  else
    if [ "$prev" = "0" ] && [ -d "$ws" ]; then
      if [ -n "$ident" ] && [ "$ident" != "0" ]; then
        echo "STOP: $dir/$cfg completed but its protocol identity did not verify (exit $ident, see $ws.protocol_identity.txt). It is kept and reported under that verdict; the study does not go on unattended. Decide, record it in DEVIATIONS.md, then run the remaining runs one at a time with --only." >&2
        return 1
      fi
      echo "[$(date -Is)] SKIP  $dir replica $rep$suffix (already completed, exit 0)"; return 0
    fi
    if [ -n "$prev" ] && [ "$prev" != "0" ]; then
      echo "STOP: $dir/$cfg last exited $prev. Do not re-run it in place. Classify the failure (refused / crashed; infrastructure vs scientific, DESIGN.md section 5) and record it in DEVIATIONS.md. If it was an infrastructure failure (including an interruption: --continue is disabled, DD-445): make_configs.py --retry, then $0 $ROOT $THREADS --retry $dir $rep. A scientific failure is a result and is neither continued nor retried." >&2
      return 1
    fi
  fi
  if [ -d "$ws" ]; then
    # DEVIATIONS.md row 9 (DD-445): a workspace with no recorded exit is an interrupted run (the VM was stopped, or the
    # script was killed). It is never resumed in place: --resume would restart its production from step 0 under the
    # original's name and the scorer, which reads only the last exit line, would score it as the original.
    echo "STOP: $dir/$ws exists but $cfg.exit holds no exit code: an interrupted run. Do not re-run it in place. Check for an orphaned mdrun first (nvidia-smi; ps -C gmx; never pgrep -f). Keep the workspace unmodified, record the interruption in DEVIATIONS.md (classify from the log, not the exit code), then make_configs.py --retry SYSTEM:REPLICA and $0 $ROOT $THREADS --retry $dir $rep" >&2
    return 1
  fi
  local extra=()
  echo "[$(date -Is)] START $dir replica $rep$suffix (threads $THREADS ${extra[*]:-})"
  { echo "=== attempt $(date -Is) threads $THREADS ${extra[*]:-}"; } >> "$cfg.log"
  dock2md md run "$cfg" --device gpu --threads "$THREADS" ${extra[@]+"${extra[@]}"} >> "$cfg.log" 2>&1
  local code=$?
  echo "$code $(date -Is)" >> "$cfg.exit"
  echo "[$(date -Is)] END   $dir replica $rep$suffix exit $code"
  if [ "$code" -ne 0 ]; then
    echo "STOP: $dir replica $rep$suffix exited $code; see $ROOT/$dir/$cfg.log. Classify it, record it in DEVIATIONS.md, and decide: continue, the one retry, or a scientific result." >&2
    return "$code"
  fi
  python "$REPO/validation/protocol_identity.py" "$ws" > "$ws.protocol_identity.txt" 2>&1
  local pcode=$?
  echo "$pcode $(date -Is)" >> "$cfg.identity"
  echo "[$(date -Is)] protocol identity (exit $pcode): $(head -1 "$ws.protocol_identity.txt")"
  find "$ws" -type f -print0 | sort -z | xargs -0 sha256sum > "$ws.sha256"
  if [ "$pcode" -ne 0 ]; then
    echo "STOP: protocol identity did not verify for $dir replica $rep$suffix. The run is kept and reported under its verdict; the study stops for the owner (DESIGN.md section 5)." >&2
    return "$pcode"
  fi
  return 0
}

ORDER_DIRS=(VAL-004_1RA2 VAL-006_1HXW VAL-003_1IEP VAL-010_4EY7)
if [ "$MODE" = "retry" ]; then
  prev="$(last_code "$ROOT/$ONLY_DIR/rep5ns_v1_replica_0${ONLY_REP}.yaml.exit")"
  # a failed exit on record, or an interrupted run (workspace present, no exit line at all: DEVIATIONS.md row 9)
  if [ "$prev" = "0" ] || { [ -z "$prev" ] && [ ! -d "$ROOT/$ONLY_DIR/run_output_v1_rep5ns_replica_0${ONLY_REP}" ]; }; then
    echo "STOP: the original of $ONLY_DIR replica $ONLY_REP has neither a failed exit nor an interrupted workspace on record; there is nothing to retry" >&2; exit 1
  fi
  run_one "$ONLY_DIR" "$ONLY_REP" "_retry1"; exit $?
fi
if [ "$MODE" = "continue" ]; then
  run_one "$ONLY_DIR" "$ONLY_REP" "" "continue"; exit $?
fi
for rep in 1 2 3; do
  for dir in "${ORDER_DIRS[@]}"; do
    if [ "$MODE" = "only" ] && { [ "$dir" != "$ONLY_DIR" ] || [ "$rep" != "$ONLY_REP" ]; }; then continue; fi
    run_one "$dir" "$rep" "" || exit $?
  done
done
echo "[$(date -Is)] all requested runs finished"
