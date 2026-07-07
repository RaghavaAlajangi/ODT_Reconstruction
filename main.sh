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
# Usage (submit):
#   sbatch main.sh --data_dir /beegfs/home/ralajan/matlab/20260203_Cecile_MDCK
#
# Optional arguments:
#   --data_dir    <path>   Experiment folder containing batch*/ subdirectories
#                          Default: /beegfs/home/ralajan/matlab/20260203_Cecile_MDCK
#   --matlab_root <path>   MATLAB addpath root (contains all helper functions)
#                          Default: /beegfs/home/ralajan/matlab
#   --stitch_batch <name>  batch subfolder used by the tile-stitching sections
#                          Default: batch02_confluent_1day_differentiation
# ---------------------------------------------------------------------------

# --- defaults ---
DATA_DIR="/beegfs/home/ralajan/matlab/20260203_Cecile_MDCK"
MATLAB_ROOT="/beegfs/home/ralajan/matlab"
STITCH_BATCH="batch02_confluent_1day_differentiation"

# --- parse arguments ---
while [[ $# -gt 0 ]]; do
    case "$1" in
        --data_dir)    DATA_DIR="$2";    shift 2 ;;
        --matlab_root) MATLAB_ROOT="$2"; shift 2 ;;
        --stitch_batch) STITCH_BATCH="$2"; shift 2 ;;
        *) echo "Unknown argument: $1"; exit 1 ;;
    esac
done

module load matlab/R2023a
module load cuda/11.6.0

cd "$(dirname "$0")"

matlab -batch "\
    spath='${DATA_DIR}'; \
    matlab_root='${MATLAB_ROOT}'; \
    stitch_batch='${STITCH_BATCH}'; \
    run('field_retrieval_Tomogram_reconstruction.m')"

