#!/bin/bash -l
# Differential evolution on one Wulver node -- UNTESTED on Wulver; check account/partition/modules before use.
# Usage (repo root):  mkdir -p logs        # REQUIRED before sbatch: SLURM opens logs/ before the script runs
#   sbatch --cpus-per-task=64 scripts/wulver_de.sh results/de_2026-11-04 [extra run_de.py args, e.g. --maxiter 100 --seed 1]
#   resume after a kill/timeout:  sbatch --cpus-per-task=64 scripts/wulver_de.sh results/de_2026-11-04 --resume
# Workers = $SLURM_CPUS_PER_TASK (run_de.py default).  --out must not exist unless --resume.  Mem 2 GB per core.
#SBATCH --job-name=doo_de
#SBATCH --partition=general
#SBATCH --qos=standard
#SBATCH --account=diekman
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem-per-cpu=2000M
#SBATCH --time=24:00:00
#SBATCH --output=logs/doo_de_%j.out

set -euo pipefail
OUT=${1:?output dir}
shift
module purge > /dev/null 2>&1
module load wulver
module load Miniforge3
set +u   # conda activate scripts use unset variables
eval "$(conda shell.bash hook)"   # activate without `conda init` (the base install is read-only on Wulver)
conda activate doo
set -u
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "${SLURM_SUBMIT_DIR:-.}"
python run_de.py --out "$OUT" --workers "${SLURM_CPUS_PER_TASK:-1}" "$@"
