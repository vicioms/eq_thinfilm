#!/bin/bash
# Finite-size-scaling scan on a SLURM cluster: one GPU per array task.
#
#   cd bubble_sim && mkdir -p logs
#   sbatch slurm_fss.sh        # R0 = L/6       -> runs/fss_D0.04      (extends the existing run)
#   sbatch slurm_fss.sh 32     # fixed R0 = 32  -> runs/fss_D0.04_R32
#   optional environment overrides (sbatch exports the submitting environment):
#     DELTA=0.08                 disorder strength (default 0.04) -> runs/fss_D0.08; the ramp step dh is
#                                scaled with the threshold, dh = 0.001 (Delta / 0.04)^(4/3)
#     ANISO="0 1"                values of a (default 0 0.25 0.5 0.75 1)
#     SAMPLES="512:256 1024:128" L:n pairs (default 128:512 256:512 512:256 1024:128 2048:64 4096:32)
#   e.g. the Delta = 0.08 series (isotropic control and a = 1, ~60 GPU-h at the Delta = 0.04 cost):
#   DELTA=0.08 ANISO="0 1" SAMPLES="512:256 1024:128 2048:64 4096:32" sbatch slurm_fss.sh
#   with its flat references: edge walls at Delta = 0.08 are in runs/flat_D0.08_b90_A2 (Lx <= 4096); screw walls:
#   ANISO=1 SAMPLES="512:64 1024:32 2048:32" sbatch slurm_fss_flat.sh 0 2 0.08   -> runs/flat_D0.08_b0_A2
#
# then, on the cluster, for each output directory:
#   python analyze_bubbles.py --extract runs/fss_D0.04 --workers 8
#   git add runs/fss_D0.04/contours.npz runs/fss_D0.04/results_shard*.jsonl
# and anywhere:
#   python analyze_bubbles.py runs/fss_D0.04
#
# Every array task runs a disjoint slice (--shard) of the same deterministic
# task list and writes $OUT/results_shard<ID>.jsonl. (L, a, seed) already in
# any results*.jsonl are skipped: the L/6 series only runs the new seeds and
# L = 4096, and timed-out jobs can simply be resubmitted.
#
# Delta = 0.04, L = 128 ... 4096. Cost on an A100 (median per sample, R0 = L/6):
# L = 128-1024: 20-75 s, 2048: ~4 min, 4096: ~20 min (estimated) -> ~150 GPU-h
# per series, ~10 h per shard. Configurations are stored as float16:
# ~33 MB per L = 4096 sample, ~10 GB per series in $OUT/configs.
#
# With a fixed R0 the bubble is the same size at every L: h_d then contains
# the same Laplace term at every L, and the box size only changes how much
# disorder the runaway bubble samples. R0 = 32 is pinned below h_d at Delta = 0.04.
#
# Check the GPU backend once before the first submission (on a GPU node):
#   python test_gpu_backend.py
#
# (logs/ must exist before sbatch: SLURM opens the output file before the
#  script runs.)

#SBATCH --job-name=bubble_fss
#SBATCH --partition=graphic
#SBATCH --array=0-15                 # NSHARDS = 16 (keep in sync below)
#SBATCH --gres=gpu:1
#SBATCH --constraint="[a100|h200]"
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/fss_%A_%a.out

set -euo pipefail
NSHARDS=16
DELTA=${DELTA:-0.04}
# ramp step: 0.001 at Delta = 0.04, scaled with the threshold, h_c ~ Delta^(4/3)
DH=$(python3 -c "print(f'{0.001 * ($DELTA / 0.04) ** (4 / 3):.2g}')")
read -r -a ANISO_LIST <<< "${ANISO:-0 0.25 0.5 0.75 1}"
read -r -a PAIRS <<< "${SAMPLES:-128:512 256:512 512:256 1024:128 2048:64 4096:32}"
LS=(); for pair in "${PAIRS[@]}"; do LS+=("${pair%%:*}"); done
R0=${1:-}                              # empty: R0 = L/6
if [ -n "$R0" ]; then
    OUT=runs/fss_D${DELTA}_R${R0}
    R0_ARG=(--r0 "$R0")
else
    OUT=runs/fss_D${DELTA}
    R0_ARG=()
fi
echo "output: $OUT  R0: ${R0:-L/6}  Delta: $DELTA  a: ${ANISO_LIST[*]}  L:n ${PAIRS[*]}  dh: $DH"

# --- environment (edit) ------------------------------------------------------
module load cuda/12.8
source /data/biophys/schimmenti/uv_dir/mhn/bin/activate
# needs: numpy scipy matplotlib numba numba-cuda  (pip install numba-cuda)
# ---------------------------------------------------------------------------

cd "$SLURM_SUBMIT_DIR"
mkdir -p logs
nvidia-smi --query-gpu=name,memory.total --format=csv

python fss_scan.py \
    --backend cuda --gpus 1 \
    --shard "$SLURM_ARRAY_TASK_ID" --nshards "$NSHARDS" \
    --outdir "$OUT" \
    --aniso "${ANISO_LIST[@]}" \
    --L "${LS[@]}" \
    --samples "${PAIRS[@]}" \
    --Delta "$DELTA" --w 3 --burgers-angle 0 ${R0_ARG[@]+"${R0_ARG[@]}"} \
    --h-start 0 --h-step 0.005 \
    --dh "$DH" --n-bisect 10
