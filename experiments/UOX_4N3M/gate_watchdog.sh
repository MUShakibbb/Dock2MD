#!/usr/bin/env bash
# UOX gate watchdog -- runs ON md-runner, costs nothing to operate.
#
# Why this exists. The gate is a detached process on a remote VM. Nobody
# is notified when it finishes, and -- the part that actually costs
# money -- nobody is notified when it FAILS. A failed gate leaves an idle
# L4 billing by the hour until someone thinks to look. Polling from a
# chat session closes that gap only while the session is alive, and
# charges tokens for every look.
#
# So the monitoring lives here instead: it writes a compact STATUS.txt
# that a human can read with one command, and it stops the instance
# itself once there is nothing left to compute.
#
# It never deletes anything. Stopping an instance preserves the disk, so
# the trajectories, the ledger and this status file all survive; the
# machine can be started again and inspected.
set -u
W=/mnt/data/uox_gate
S="$W/STATUS.txt"
PY=/mnt/data/envs/dock2md_clean/bin/python
ARMS="arm1_reference_monoanion arm2_conventional_neutral"
INTERVAL=300

stage_of() {   # last recorded stage + status, straight from the ledger
  local L="$W/$1/run_output/md.ledger.csv"
  if [ -f "$L" ]; then
    tail -1 "$L" | cut -d, -f2,3 | tr ',' ' '
  else
    echo "not started"
  fi
}

progress_of() {  # the package's own read-only progress reader (DD-069)
  # Print the reader's output whole rather than grepping it. An earlier
  # version filtered on keywords and silently dropped the two lines that
  # actually matter -- "Progress: 4.1%" and "1026.0 / 25000.0 ps" --
  # leaving a status file that said only "ETA confidence: unknown".
  local out
  out=$("$PY" -m dock2md md progress "$W/$1/run_output" 2>/dev/null | sed 's/^/    /')
  if [ -n "$out" ]; then
    echo "$out"
  else
    echo "    (no production progress yet)"
  fi
}

write_status() {
  {
    echo "UOX 25 ns technical gate -- status"
    echo "updated:  $(date -u +%FT%TZ)"
    echo "verdict:  $1"
    echo
    for a in $ARMS; do
      echo "$a: $(stage_of "$a")"
      progress_of "$a"
    done
    echo
    echo "gmx processes: $(pgrep -xc gmx 2>/dev/null || echo 0)"
    echo "driver alive:  $(pgrep -f run_arms.sh >/dev/null && echo yes || echo no)"
    echo
    echo "--- gate_progress.log ---"
    cat "$W/gate_progress.log" 2>/dev/null
  } > "$S.tmp" && mv "$S.tmp" "$S"
}

while true; do
  if grep -q "ALL ARMS DONE" "$W/gate_progress.log" 2>/dev/null; then
    write_status "COMPLETE -- both arms finished; stopping the instance"
    sync
    sudo shutdown -h +2 "UOX gate complete"
    exit 0
  fi

  # Driver gone without the completion line means it died. Recording the
  # distinction matters: a crashed gate and a finished gate look
  # identical from outside, and only one of them is a result.
  if ! pgrep -f run_arms.sh >/dev/null 2>&1; then
    sleep 30   # re-check once; avoids calling a momentary gap a failure
    if ! pgrep -f run_arms.sh >/dev/null 2>&1 \
       && ! grep -q "ALL ARMS DONE" "$W/gate_progress.log" 2>/dev/null; then
      write_status "FAILED -- driver exited without completing; stopping the instance"
      sync
      sudo shutdown -h +2 "UOX gate failed"
      exit 1
    fi
  fi

  write_status "RUNNING"
  sleep "$INTERVAL"
done
