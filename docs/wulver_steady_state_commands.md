# Wulver commands: default-weight resumes + 300-gen steady-state comparison (2026-12-05)

Two phases. **Keep Wulver's current code untouched during Phase 1** so the resumed default-weight runs finish under their original scorer, then sync the new steady-state code for Phase 2.

---

## Phase 1: Resume both default-weight runs to convergence (run now, current Wulver code)

Both runs use default weights `(1, 1, 0.5, 0.5, 5)`, $K = 3$ starts, 30 s window. `--resume` reads box, pop, seed, and config from each folder's `run.json`.

| Run | Box / Pop | Current gen | Best `J` | `std / mean` | Expected time (40 cores) |
|---|---|---|---|---|---|
| `results/de_2026-11-04` | ×4 / 20 | 300 | 1.0420 | 0.0675 | ~50 s/gen (~4–7 h for 300–500 gens) |
| `results/de_box10_2026-11-06` | ×10 / 40 | 200 | 1.7702 | 0.0202 | ~95 s/gen (~8–14 h for 300–500 gens) |

On Wulver (`/project/diekman/cba25/doo`):

```bash
cd /project/diekman/cba25/doo && mkdir -p logs
```

```bash
sbatch --cpus-per-task=40 --mem-per-cpu=1000M --time=24:00:00 \
  scripts/wulver_de.sh results/de_2026-11-04 --resume --maxiter 500 --tol 0.01
```

```bash
sbatch --cpus-per-task=40 --mem-per-cpu=1000M --time=24:00:00 \
  scripts/wulver_de.sh results/de_box10_2026-11-06 --resume --maxiter 500 --tol 0.01
```

*(Note: `de_box10_2026-11-06` is already at `std/mean = 0.0202`; if you want it to push further than scipy's 1% tolerance, pass `--tol 0.005` or `--tol 0 --maxiter 300` instead.)*

Sync Phase 1 results back to the Mac when done:

```bash
rsync -av cba25@wulver.njit.edu:/project/diekman/cba25/doo/results/de_2026-11-04/ results/de_2026-11-04/
rsync -av cba25@wulver.njit.edu:/project/diekman/cba25/doo/results/de_box10_2026-11-06/ results/de_box10_2026-11-06/
```

---

## Phase 2: 300-gen steady-state comparison (`×4` and `×10`, default weights + steady-state)

Run **after** Phase 1 finishes and `steady-state-metric` is merged into `testing`.

`configs/score_steady_state.json`: default weights `(1, 1, 0.5, 0.5, 5)`, $K = 3$, 30 s window (last 20 s analyzed), `stability_weight = 1.0`, `drift_limit = 0.5`, `enforce_drift_flag = true`.

### 1. On the Mac: copy updated core, runner, and config to Wulver

```bash
cd ~/Documents/NJIT/Research/DistributionOfOscillators/Code/DistrbutionOfOscillators
rsync -av src/metrics.py src/score.py src/body.py cba25@wulver.njit.edu:/project/diekman/cba25/doo/src/
rsync -av run_de.py analyze_solution.py cba25@wulver.njit.edu:/project/diekman/cba25/doo/
rsync -av configs/score_steady_state.json cba25@wulver.njit.edu:/project/diekman/cba25/doo/configs/
```

### 2. On Wulver: quick check, then submit both 300-gen runs

```bash
cd /project/diekman/cba25/doo && mkdir -p logs
grep -E '"stability_weight"|"enforce_drift_flag"|"drift_limit"' configs/score_steady_state.json
```

Submit `×4` (pop 20, 300 gens ≈ ~4.2 h on 40 cores):

```bash
sbatch --cpus-per-task=40 --mem-per-cpu=1000M --time=12:00:00 \
  scripts/wulver_de.sh results/de_steady_x4_2026-12-05 \
  --config configs/score_steady_state.json --box 4 --pop 20 --maxiter 300 --tol 0
```

Submit `×10` (pop 40, 300 gens ≈ ~8 h on 40 cores):

```bash
sbatch --cpus-per-task=40 --mem-per-cpu=1000M --time=16:00:00 \
  scripts/wulver_de.sh results/de_steady_x10_2026-12-05 \
  --config configs/score_steady_state.json --box 10 --pop 40 --maxiter 300 --tol 0
```

### 3. On the Mac: sync results back and validate top candidates at 90 s + body kymograms

```bash
rsync -av cba25@wulver.njit.edu:/project/diekman/cba25/doo/results/de_steady_x4_2026-12-05/ results/de_steady_x4_2026-12-05/
rsync -av cba25@wulver.njit.edu:/project/diekman/cba25/doo/results/de_steady_x10_2026-12-05/ results/de_steady_x10_2026-12-05/
```

Then run the 90 s duration check and `simple-worm` body kymograms locally:

```bash
PKG_CONFIG_PATH=~/miniconda3/envs/simple-worm-scripts/lib/pkgconfig \
  ~/miniconda3/envs/simple-worm-scripts/bin/python analyze_solution.py \
  --point results/de_steady_x4_2026-12-05/gen_0300.npz:0 --tests baseline,duration --out results/analysis_steady_x4

PKG_CONFIG_PATH=~/miniconda3/envs/simple-worm-scripts/lib/pkgconfig \
  ~/miniconda3/envs/simple-worm-scripts/bin/python scripts/body_kymograms.py \
  --point results/de_steady_x4_2026-12-05/gen_0300.npz:0 \
  --point results/de_steady_x10_2026-12-05/gen_0300.npz:0 \
  --out results/body_kymograms_steady
```
