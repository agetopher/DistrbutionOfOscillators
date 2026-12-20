#!/bin/bash -l
# Rhythm-gated simple-worm locomotion DE on one Wulver node (uses conda env `simple-worm-scripts`).
# Usage (from repo root on Wulver):  mkdir -p logs
#   sbatch --cpus-per-task=40 scripts/wulver_de_body.sh results/de_loco_x10_2026-12-20 \
#     --config configs/score_locomotion.json --box 10 --pop 40 --mutation 0.5,1.0 --maxiter 150 --tol 0
#   resume:  sbatch --cpus-per-task=40 scripts/wulver_de_body.sh results/de_loco_x10_2026-12-20 --resume --maxiter 150
#SBATCH --job-name=doo_loco
#SBATCH --partition=general
#SBATCH --qos=standard
#SBATCH --account=diekman
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --mem-per-cpu=2000M
#SBATCH --time=24:00:00
#SBATCH --output=logs/doo_loco_%j.out

set -euo pipefail
OUT=${1:?output dir}
shift

module purge > /dev/null 2>&1
module load wulver
module load Miniforge3
set +u
eval "$(conda shell.bash hook)"
conda activate simple-worm-scripts
set -u

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PKG_CONFIG_PATH="${CONDA_PREFIX}/lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"
# Node-local Dijitso JIT cache avoids NFS lock contention across 40 spawned FEniCS workers
export DIJITSO_CACHE_DIR="${TMPDIR:-/tmp}/dijitso_${SLURM_JOB_ID:-$$}"
mkdir -p "$DIJITSO_CACHE_DIR"

cd "${SLURM_SUBMIT_DIR:-.}"

echo "== pre-warming FEniCS / simple-worm JIT cache in $DIJITSO_CACHE_DIR ($(hostname), $(date))"
python - <<'EOF'
import numpy, scipy, threadpoolctl
assert tuple(int(x) for x in scipy.__version__.split(".")[:2]) >= (1, 9), f"need scipy>=1.9, got {scipy.__version__}"
from simple_worm.material_parameters import MaterialParametersFenics
from simple_worm.worm import Worm
w = Worm(95, 0.05)
w.initialise(MP=MaterialParametersFenics(K=10.0))
print("env OK: numpy", numpy.__version__, "scipy", scipy.__version__, "simple-worm pre-warmed")
EOF

python run_de_body.py --out "$OUT" --workers "${SLURM_CPUS_PER_TASK:-1}" "$@"
