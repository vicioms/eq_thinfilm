#!/bin/bash
# Uniform edge-wall Delta scan: a = 1, b at 90 deg (edge wall), w = 3, Ly = 2 Lx, full configurations saved.
# Brings every Delta from 0.03 to 0.12 to at least
#     L = 256: 256,  512: 256,  1024: 256,  2048: 192,  4096: 96 walls
# and Delta = 0.03, the smallest Delta run at L = 4096, to 192 walls at L = 4096
# (seeds 0 ... n-1; finished (L, a, seed) are skipped, so only the missing walls run, and walls
# already beyond the target are kept). Delta = 0.04 is complete (512 / 256 / 256 / 192 / 192) and is not rerun.
#
#   cd bubble_sim && bash submit_edge_uniform.sh --dry-run      # prints the sbatch commands only
#   bash submit_edge_uniform.sh                                 # submits everything except Delta = 0.03
#   D03_AFTER=<jobid> bash submit_edge_uniform.sh               # also Delta = 0.03, after job <jobid>
#
# The running Delta = 0.03 job already has the target 256 / 256 / 256 / 192 / 96 (shards 0-6 have
# finished 6 walls at 4096, 12 at 2048 and 16 at 256 each). The extra L = 4096 walls (seeds 96-191) are
# submitted only with D03_AFTER set to that job, so that two jobs never work on the same directory at
# the same time (they would run the same seeds and append to the same results_shard*.jsonl).
# Different Delta run in parallel.
#
# Walls to add (L = 256 / 512 / 1024 / 2048 / 4096) and rough cost, from the measured median time
# per wall (0.01-0.05 GPU-h up to L = 1024, 0.1-0.44 at 2048, 0.7-4 at 4096):
#   0.025  256 / - / - / 192 / 96     ~480 GPU-h
#   0.03     - / - / - /   - / 96     ~350 GPU-h   (seeds 96-191 at 4096, after the running job)
#   0.035  256 / - / - / 192 / 96     ~460 GPU-h
#   0.045  256 / - / - / 192 / 96     ~400 GPU-h
#   0.05   256 / 192 / 160 / 96 / -    ~40 GPU-h
#   0.06   256 / 192 / 160 / 96 / -    ~35 GPU-h
#   0.07   256 / 192 / 224 / 160 / 64 ~170 GPU-h
#   0.08   256 / 192 / 224 / 160 / 64 ~150 GPU-h
#   0.10   256 / 192 / 224 / 160 / 64 ~140 GPU-h
#   0.12   256 / 192 / 224 / 160 / 64  ~80 GPU-h
#   total ~2300 GPU-h, one job per Delta; the longest shard (Delta = 0.025, 0.035) is ~30 h,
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

# submit DELTA SAMPLES [DEPENDENCY]: prints the command, submits it unless --dry-run, sets JOB to its id
submit() {
    local delta=$1 samples=$2 dep=${3:-}
    local opts=(--parsable)
    [ -n "$dep" ] && opts+=(--dependency="afterany:$dep")
    echo "SAMPLES=\"$samples\" ANISO=1 sbatch ${opts[*]} slurm_fss_flat.sh 90 2 $delta"
    if [ "$DRY" = 1 ]; then
        JOB="<job $delta>"
    else
        JOB=$(SAMPLES="$samples" ANISO=1 sbatch "${opts[@]}" slurm_fss_flat.sh 90 2 "$delta")
        echo "  -> job $JOB"
    fi
}

SAMPLES_ALL="256:256 512:256 1024:256 2048:192 4096:96"

for D in 0.025 0.035 0.045 0.05 0.06 0.07 0.08 0.10 0.12; do
    submit "$D" "$SAMPLES_ALL"
done

if [ -n "${D03_AFTER:-}" ]; then
    submit 0.03 "256:256 512:256 1024:256 2048:192 4096:192" "$D03_AFTER"
else
    echo "# Delta = 0.03 not submitted: still running; rerun with D03_AFTER=<jobid> to add 4096:192 after that job"
fi
