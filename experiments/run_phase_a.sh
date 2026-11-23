#!/usr/bin/env bash
# Completes Phase A: VAL-003 resumed, then the five remaining systems.
#
# Replaces the previous two-script arrangement (corpus + new_systems),
# whose pgrep gate coupled the two drivers: killing one released the
# other. One sequential script cannot have that failure mode.
#
# Thread counts are deliberately NOT uniform, and that is a measured
# decision rather than an inconsistency:
#
#   VAL-003  -nt 8   -- resumed from a checkpoint written by an -nt 8
#                       process; kept at its original setting so the
#                       trajectory is produced under one configuration
#                       end to end.
#   others   -nt 10  -- benchmarked on this machine (7 physical cores /
#                       14 logical, Core Ultra 7 165U) against the real
#                       VAL-003 production system:
#                         nt7   7.428 ns/day  49.3% cpu
#                         nt8   7.398 ns/day  56.5% cpu
#                         nt10  8.021 ns/day  71.4% cpu   <- peak
#                         nt12  7.179 ns/day  84.6% cpu   <- regresses
#                       nt10 is ~8% faster than nt8. Above it, threads
#                       contend for the 7 physical cores' FPU/AVX units
#                       and throughput falls while CPU% keeps climbing.
#
# Thread count is not a protocol key, so this does not affect protocol
# identity: all six runs remain Protocol v1 evidence.

set -u -o pipefail

EXP=/home/mushakibbb/Gromacs/claude/experiments
IDENTITY=/home/mushakibbb/Gromacs/claude/validation/protocol_identity.py
BENCH=/mnt/d/Research_works/Dock2MD/Claude/bench_threads/results.txt

source ~/miniconda3/etc/profile.d/conda.sh
conda activate dock2md

# Let the benchmark finish so its last configurations are not competing
# with production for the same cores.
while pgrep -f "bench_threads.sh" > /dev/null; do sleep 20; done
echo "=== benchmark complete, starting production $(date -Is) ==="
[ -f "$BENCH" ] && cat "$BENCH"

run_system() {
    local sys=$1 nt=$2
    cd "$EXP/$sys" || { echo "MISSING $sys"; return; }
    echo "=== $sys start nt=$nt $(date -Is) ==="

    dock2md md run md_v1.yaml --threads "$nt" > "md_run_v1.log" 2>&1
    local status=$?
    echo "=== $sys exit=$status $(date -Is) ==="

    if [ $status -ne 0 ]; then
        echo "!!! $sys FAILED -- last 20 log lines:"
        tail -20 "md_run_v1.log"
        return
    fi

    # A run is Phase A evidence only if it verifies against frozen v1.
    python "$IDENTITY" "$EXP/$sys/run_output_v1" 2>&1 | head -8
}

# VAL-003 first: resumed mid-production from its own checkpoint.
run_system VAL-003_1IEP 8

for sys in VAL-004_1RA2 VAL-005_1CIL VAL-010_4EY7 VAL-011_1OYT VAL-012_1FKB; do
    run_system "$sys" 10
done

echo "=== PHASE A DONE $(date -Is) ==="
