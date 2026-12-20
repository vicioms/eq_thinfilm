#!/bin/bash
# Uniform edge-wall Delta scan: a = 1, b at 90 deg (edge wall), w = 3, Ly = 2 Lx, full configurations saved.
# Brings every edge Delta to at least
#     L = 256: 512,  512: 512,  1024: 512,  2048: 192,  4096: 96 walls
# with 192 at L = 4096 for Delta = 0.03 and 0.04, and only the small sizes for Delta = 0.02 (2048: 32 kept)
# and 0.16 (no 2048, 4096). Seeds are 0 ... n-1; finished (L, a, seed) are skipped, so only the
# missing walls run, and walls already beyond the target (Delta = 0.04 has 524 at L = 256) are kept.
#
#   cd bubble_sim && bash submit_edge_uniform.sh --dry-run      # prints the sbatch commands only
#   bash submit_edge_uniform.sh                                 # submits one job per Delta
#
# Two jobs must never work on the same directory at the same time: they would run the same seeds and
# append to the same results_shard*.jsonl (a new sample list also moves the seeds between shards).
# For each Delta the script therefore looks for queued or running slurm_fss_flat.sh jobs with the
# same angle, aspect and Delta (squeue + scontrol) and submits the new job with afterany on them;
# it then also finishes their leftovers if a shard hits the time limit. Different Delta run in parallel.
#
# Walls to add (L = 256 / 512 / 1024 / 2048 / 4096, from the results on 2026-12-16; part of the
# 2048 and 4096 walls of 0.025, 0.035 and 0.045 are being run by the current jobs) and rough cost,
# from the measured median time per wall (0.5-4 min up to L = 1024, 0.1-0.44 GPU-h at 2048, 0.7-4 at 4096):
#   0.02   256 / 256 / 256 /   - /  -     ~30 GPU-h
#   0.025  448 / 256 / 256 / 137 / 36    ~230 GPU-h
#   0.03   288 / 256 / 256 /  20 / 96    ~480 GPU-h   (seeds 96-191 at 4096)
#   0.035  432 / 256 / 256 / 132 / 24    ~140 GPU-h
#   0.04     - / 256 / 256 /   - /  -     ~16 GPU-h
#   0.045  512 / 256 / 256 / 192 / 60    ~250 GPU-h
#   0.05   512 / 448 / 416 /  96 /  -     ~60 GPU-h
#   0.06   512 / 448 / 416 /  96 /  -     ~45 GPU-h
#   0.07   512 / 448 / 480 / 160 / 64    ~180 GPU-h
#   0.08   512 / 448 / 480 / 160 / 64    ~160 GPU-h
#   0.10   512 / 448 / 480 / 160 / 64    ~140 GPU-h
#   0.12   512 / 448 / 480 / 160 / 64     ~80 GPU-h
#   0.16   512 / 448 / 480 /   - /  -     ~17 GPU-h
#   total ~1800 GPU-h, of which ~300 at L <= 1024; the longest shard (Delta = 0.03) is ~36 h,
#   within a 2-day time limit.
# If a shard hits the limit, running this script again resumes it (finished walls are skipped).
#
# After the jobs, on the cluster, for each output directory:
#   python analyze_flat.py --extract runs/flat_D0.025_b90_A2 --workers 8
#   git add runs/flat_D0.025_b90_A2/walls.npz runs/flat_D0.025_b90_A2/results_shard*.jsonl
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs
DRY=0
[ "${1:-}" = "--dry-run" ] && DRY=1

# running_jobs DELTA: ids of queued or running slurm_fss_flat.sh 90 2 DELTA jobs, joined by ':'
running_jobs() {
    local delta=$1 id cmd
    { squeue -h -u "$USER" -o "%F" 2>/dev/null || true; } | sort -u | while read -r id; do
        cmd=$(scontrol show job "$id" 2>/dev/null | sed -n 's/^ *Command=//p' | head -1 || true)
        read -r -a a <<< "$cmd" || true
        # missing arguments take the defaults of slurm_fss_flat.sh (aspect 2, Delta 0.04)
        if [ "${#a[@]}" -ge 2 ] && [ "$(basename "${a[0]}")" = slurm_fss_flat.sh ] \
           && [ "${a[1]}" = 90 ] && [ "${a[2]:-2}" = 2 ] && [ "${a[3]:-0.04}" = "$delta" ]; then
            echo "$id"
        fi
    done | paste -sd: - || true
}

# submit DELTA SAMPLES: prints the command, submits it unless --dry-run (after any job on the same Delta)
submit() {
    local delta=$1 samples=$2 dep
    local opts=(--parsable)
    dep=$(running_jobs "$delta")
    [ -n "$dep" ] && opts+=(--dependency="afterany:$dep")
    echo "SAMPLES=\"$samples\" ANISO=1 sbatch ${opts[*]} slurm_fss_flat.sh 90 2 $delta"
    if [ "$DRY" = 0 ]; then
        echo "  -> job $(SAMPLES="$samples" ANISO=1 sbatch "${opts[@]}" slurm_fss_flat.sh 90 2 "$delta")"
    fi
}

SMALL="256:512 512:512 1024:512"

submit 0.02 "$SMALL 2048:32"
for D in 0.025 0.035 0.045 0.05 0.06 0.07 0.08 0.10 0.12; do
    submit "$D" "$SMALL 2048:192 4096:96"
done
submit 0.03 "$SMALL 2048:192 4096:192"
submit 0.04 "$SMALL 2048:192 4096:192"
submit 0.16 "$SMALL"
