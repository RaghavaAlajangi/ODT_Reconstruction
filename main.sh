#!/bin/bash
#SBATCH -J Matlab_GPU_Job             # Job Name
#SBATCH -o ./out.log                  # Standard output log
#SBATCH -e ./err.log                  # Error log
#SBATCH -D .                          # Working Directory
#SBATCH --partition=gpu               # GPU Partition
#SBATCH --gres=gpu:rtx:1              # Request 1 RTX GPU
#SBATCH --nodes=1                     # Run on a single node
#SBATCH --ntasks=1                    # Run a single task
#SBATCH --cpus-per-task=4             # Number of CPU cores
#SBATCH --time=24:00:00               # Max runtime (HH:MM:SS)
#SBATCH --mem=32G                     # Memory limit
#SBATCH --mail-type=all               # Email notifications for start/end/fail
#SBATCH --mail-user=raghava.alajangi@mpzpm.mpg.de

# ---------------------------------------------------------------------------
# Usage:
#   sbatch main.sh --data_dir /beegfs/home/ralajan/matlab/20260203_Cecile_MDCK \
#                  --stitch_batch batch02_confluent_1day_differentiation
#
# Arguments:
#   --data_dir     <path>   Experiment folder containing batch*/ subdirectories
#   --stitch_batch <name>   batch subfolder used by the tile-stitching stages
# ---------------------------------------------------------------------------

DATA_DIR=""
STITCH_BATCH=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --data_dir)     DATA_DIR="$2";     shift 2 ;;
        --stitch_batch) STITCH_BATCH="$2"; shift 2 ;;
        *) echo "Unknown argument: $1"; exit 1 ;;
    esac
done

if [[ -z "$DATA_DIR" ]]; then
    echo "ERROR: --data_dir is required"; exit 1
fi
if [[ -z "$STITCH_BATCH" ]]; then
    echo "ERROR: --stitch_batch is required"; exit 1
fi

module load matlab/R2023a
module load cuda/11.6.0

REPO_DIR="$(cd "$(dirname "$0")" && pwd)"
SRC_DIR="${REPO_DIR}/src"

run_stage() {
    local stage="$1"
    echo "[$(date '+%H:%M:%S')] Starting: ${stage}"
    matlab -batch "\
        spath='${DATA_DIR}'; \
        stitch_batch='${STITCH_BATCH}'; \
        matlab_root='${SRC_DIR}'; \
        run('${SRC_DIR}/${stage}')" \
        && echo "[$(date '+%H:%M:%S')] Done:     ${stage}" \
        || { echo "[$(date '+%H:%M:%S')] FAILED:   ${stage}"; exit 1; }
}

run_stage field_retrieval.m
run_stage tomogram_reconstruction.m
run_stage tile_stitch.m
run_stage tile_stitch_v3.m
run_stage visualize.m
