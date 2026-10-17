#!/bin/bash
# SLURM array template for run_campaign.py -- UNTESTED on Wulver; check partition/account/modules before use.
# Usage: mkdir -p logs   # REQUIRED before sbatch: SLURM opens logs/ before the script runs
#        sbatch --array=0-19 scripts/wulver_array.sh TABLE.csv OUTDIR CHUNK
#   task t runs table rows [t*CHUNK, (t+1)*CHUNK); every row runs AVA and AVB (~6 s each on one core).
# Surplus array tasks (start past the table end) exit 0 without a file; a chunk whose output exists is refused (delete it to rerun).
#SBATCH --job-name=doo_campaign
#SBATCH --partition=general
#SBATCH --qos=standard
#SBATCH --account=CHANGE_ME
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=02:00:00
#SBATCH --output=logs/doo_%A_%a.out

set -euo pipefail
TABLE=${1:?table csv/json}
OUT=${2:?output dir}
CHUNK=${3:?rows per task}

module purge
module load Miniforge3            # or whatever provides conda on Wulver
eval "$(conda shell.bash hook)"
set +u   # conda activate scripts use unset variables
conda activate simple-worm-scripts
set -u
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

cd "${SLURM_SUBMIT_DIR:-.}"
mkdir -p logs "$OUT"
python run_campaign.py "$TABLE" --out "$OUT" --chunk "$CHUNK" --task "${SLURM_ARRAY_TASK_ID}"
