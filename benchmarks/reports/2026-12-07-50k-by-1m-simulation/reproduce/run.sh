#!/usr/bin/env bash
set -u

if [ "$#" != 2 ]; then
    printf 'Usage: %s JULIA PROJECT\n' "$0" >&2
    exit 2
fi
benchmark_julia=$1
benchmark_project=$2
mkdir -p logs runs
failures=0

fit() {
    local method=$1 scenario=$2 passes=$3 pi=$4 seed=$5 marker_limit=$6 cache=$7
    local label="$method-$scenario"
    if [[ "$method" == dense* ]]; then
        local available
        available=$(memory_pressure -Q | awk '/memory free percentage:/ {gsub(/%/,"",$NF); print $NF}')
        if [[ -z "$available" || "$available" -lt 36 ]]; then
            printf 'SKIP %s due to current memory pressure\n' "$label" | tee -a logs/plan.log
            failures=$((failures + 1))
            return
        fi
    fi
    printf 'START %s %s\n' "$label" "$(date +%T)" | tee -a logs/plan.log
    if python3 timestamp.py "logs/$label.log" /usr/bin/time -l nice -n 6 \
        "$benchmark_julia" --threads=8 --startup-file=no --project="$benchmark_project" \
        benchmark.jl "$method" panel warmup "runs/$label" "$passes" "$pi" "$seed" \
        "$marker_limit" "$cache"; then
        printf 'DONE %s %s\n' "$label" "$(date +%T)" | tee -a logs/plan.log
    else
        printf 'FAIL %s %s\n' "$label" "$(date +%T)" | tee -a logs/plan.log
        failures=$((failures + 1))
    fi
}

fit packed-metal sparse 4 0.99 73 0 -
fit packed-cpu sparse 4 0.99 73 0 -
fit packed-metal high 4 0.10 314 0 -
fit packed-cpu high 4 0.10 314 0 -
fit packed-metal-fast sparse 4 0.99 73 0 "$PWD/metal.gram"
fit packed-cpu-fast sparse 4 0.99 73 0 "$PWD/cpu.gram"
fit packed-metal-fast high 4 0.10 314 0 "$PWD/metal.gram"
fit packed-cpu-fast high 4 0.10 314 0 "$PWD/metal.gram"
fit dense sparse 12 0.99 73 50000 -
fit dense high 12 0.10 314 50000 -
fit dense-fast sparse 12 0.99 73 50000 -
fit dense-fast high 12 0.10 314 50000 -
exit "$failures"
