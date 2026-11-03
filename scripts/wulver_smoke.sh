#!/bin/bash -l
# Wulver smoke test: environment, test suite incl. the 30 s AVB reference, a 2-row campaign, and parallel timing.
# Usage (from the repo root on Wulver):  mkdir -p logs && sbatch scripts/wulver_smoke.sh
# Pass: every step prints OK; the reference test passes (AVB span -0.2557); read the timings at the end.
#SBATCH --job-name=doo_smoke
#SBATCH --partition=general
#SBATCH --qos=standard
#SBATCH --account=diekman
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2000M
#SBATCH --time=00:30:00
#SBATCH --output=logs/doo_smoke_%j.out

set -euo pipefail
module purge > /dev/null 2>&1
module load wulver
module load Miniforge3
eval "$(conda shell.bash hook)"   # activate without `conda init` (the base install is read-only on Wulver)
set +u   # conda activate scripts use unset variables
conda activate doo
set -u
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "${SLURM_SUBMIT_DIR:-.}"
OUT=results/wulver_smoke_${SLURM_JOB_ID:-local}

echo "== 1. environment ($(hostname), $(date))"
python - <<'EOF'
import sys, platform, numpy, scipy, threadpoolctl
print(sys.version.split()[0], platform.platform(), "numpy", numpy.__version__, "scipy", scipy.__version__,
      "threadpoolctl", threadpoolctl.__version__)
assert sys.version_info[:2] == (3, 9), "expected Python 3.9"
assert tuple(int(x) for x in scipy.__version__.split(".")[:2]) >= (1, 9), "DE runner needs scipy >= 1.9 (vectorized)"
sys.path.insert(0, "src"); import model, simulate, metrics, score
print("core imports OK; git", score.git_commit(), "; blas", score.environment()["blas"])
EOF

echo "== 2. tests (DOO_SLOW=1 adds the 30 s reference runs)"
DOO_SLOW=1 python -m pytest -q

echo "== 3. two-row campaign (defaults, both commands) -> $OUT"
mkdir -p "$OUT"
printf 'id\nsmoke0\nsmoke1\n' > "$OUT/table.csv"
python run_campaign.py "$OUT/table.csv" --out "$OUT/campaign" --rows 0:2

echo "== 4. parallel timing: ${SLURM_CPUS_PER_TASK:-4} simultaneous 30 s AVB runs"
python - <<EOF
import multiprocessing, sys, time
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, "src")
import model, score

def one(seed):
    return score.score(model.Params(), "AVB", ic="rand", ic_seed=seed, embed_config=False)["wall_time_s"]

if __name__ == "__main__":
    n = int("${SLURM_CPUS_PER_TASK:-4}")
    t0 = time.perf_counter()
    with ProcessPoolExecutor(n, mp_context=multiprocessing.get_context("fork")) as ex:  # fork: script comes from stdin
        walls = list(ex.map(one, range(1, n + 1)))
    print(f"{n} runs in {time.perf_counter() - t0:.1f} s wall; per run {min(walls):.1f}-{max(walls):.1f} s (Mac: ~6 s)")
EOF
echo "== smoke test finished OK"
