#!/bin/bash
# Uniform edge-wall Delta scan: a = 1, b at 90 deg (edge wall), w = 3, Ly = 2 Lx, full configurations saved.
# Brings every edge Delta to at least (L = 256 / 512 / 1024 / 2048 / 4096)
#     512 / 512 / 512 / 512 / 384 walls   Delta = 0.03, 0.04
#     512 / 512 / 512 / 512 / 192         Delta = 0.025, 0.035, 0.045, 0.05
#     512 / 512 / 512 / 192 /  96         Delta = 0.06 - 0.12
#     512 / 512 / 512 /  32 /  -          Delta = 0.02
#     512 / 512 / 512 /   - /  -          Delta = 0.16
# At Delta <= 0.05 a few rare walls carry most of u_o^2, hence the larger samples at large L. Seeds are
# 0 ... n-1; finished (L, a, seed) are skipped, so only the missing walls run, and walls already beyond
# the target (Delta = 0.04 has 524 at L = 256) are kept.
#
#   cd bubble_sim && bash submit_edge_uniform.sh --dry-run      # prints the sbatch commands only
#   bash submit_edge_uniform.sh                                 # every Delta
#   bash submit_edge_uniform.sh 0.025 0.03 0.035                # only these Delta (also with --dry-run)
#
# Two jobs must never work on the same directory at the same time: they would run the same seeds and
# append to the same results_shard*.jsonl (a new sample list also moves the seeds between shards).
# For each Delta the script therefore looks for queued or running slurm_fss_flat.sh jobs with the
# same angle, aspect and Delta (squeue + scontrol) and submits the new job with afterany on them;
# it then also finishes their leftovers if a shard hits the time limit. Different Delta run in parallel.
#
# Walls to add (from the results on 2026-12-21; the small sizes, and 4096 up to 96 walls at 0.025, may already
# be in the queued jobs) and cost, from the measured times per wall (mean 0.3-0.5 GPU-h at 2048 and 3-6 at 4096
# for these Delta). "shard" is the expected busiest of the 16 shards:
#   0.025  352 / 176 / 176 / 421 / 104     ~850 GPU-h   shard ~73 h   2 jobs
#   0.03   256 / 256 / 256 / 320 / 192    ~1150 GPU-h   shard ~87 h   3 jobs
#   0.035    - /   - /   - / 320 /  96     ~590 GPU-h   shard ~47 h   2 jobs
#   0.04     - / 256 / 256 / 320 / 192     ~980 GPU-h   shard ~74 h   2 jobs
#   0.045    - /   - /   - / 320 /  96     ~380 GPU-h   shard ~31 h   1 job
#   0.05     - /   - /   - / 320 /  96     ~390 GPU-h   shard ~32 h   1 job
#   total ~4350 GPU-h; the other Delta are complete or need ~25 GPU-h at L <= 1024.
# The number of jobs assumes a 2-day time limit. They are the same job, chained with afterany: each one resumes
# the shards that hit the limit (the wall in progress is lost) and exits at once if nothing is left.
#
# After the jobs, on the cluster, for each output directory:
#   python analyze_flat.py --extract runs/flat_D0.025_b90_A2 --workers 8
#   git add runs/flat_D0.025_b90_A2/walls.npz runs/flat_D0.025_b90_A2/results_shard*.jsonl
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs
DRY=0
ONLY=" "
for arg in "$@"; do
    case "$arg" in
        --dry-run) DRY=1 ;;
        0.02|0.025|0.03|0.035|0.04|0.045|0.05|0.06|0.07|0.08|0.10|0.12|0.16) ONLY+="$arg " ;;
        *) echo "unknown argument: $arg (Delta as in the folder names, e.g. 0.10)" >&2; exit 1 ;;
    esac
done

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

# submit DELTA SAMPLES [NJOBS]: prints and (unless --dry-run) submits NJOBS chained jobs, the first one after any
# job on the same Delta
submit() {
    local delta=$1 samples=$2 njobs=${3:-1} dep job i opts
    [ "$ONLY" = " " ] || [[ "$ONLY" == *" $delta "* ]] || return 0
    dep=$(running_jobs "$delta")
    for ((i = 1; i <= njobs; i++)); do
        opts=(--parsable)
        [ -n "$dep" ] && opts+=(--dependency="afterany:$dep")
        echo "SAMPLES=\"$samples\" ANISO=1 sbatch ${opts[*]} slurm_fss_flat.sh 90 2 $delta"
        if [ "$DRY" = 0 ]; then
            job=$(SAMPLES="$samples" ANISO=1 sbatch "${opts[@]}" slurm_fss_flat.sh 90 2 "$delta")
            dep=${job%%;*}
            echo "  -> job $dep"
        else
            dep="<job $i of $delta>"
        fi
    done
}

SMALL="256:512 512:512 1024:512"

submit 0.02 "$SMALL 2048:32"
submit 0.025 "$SMALL 2048:512 4096:192" 2
submit 0.03 "$SMALL 2048:512 4096:384" 3
submit 0.035 "$SMALL 2048:512 4096:192" 2
submit 0.04 "$SMALL 2048:512 4096:384" 2
submit 0.045 "$SMALL 2048:512 4096:192"
submit 0.05 "$SMALL 2048:512 4096:192"
for D in 0.06 0.07 0.08 0.10 0.12; do
    submit "$D" "$SMALL 2048:192 4096:96"
done
submit 0.16 "$SMALL"
