# Wulver commands: 300-gen Ground-Up 3-Layer Loss (`×4` and `×10`, 2026-12-09)

Run **after** `ground-up-loss` is merged into `testing`.

`configs/score_ground_up.json`:
- **Layer 1 (Gates):** rhythm, alternation, harmonic, `unwrap_limit = 0.4`, `drift_limit = 0.5`, `enforce_drift_flag = true` (`penalty = 1000`).
- **Layer 2 (Single-command terms, $O(1)$):** scaled `P/A` (`[+0.60, +0.95]` AVB / `[-0.90, -0.45]` AVA, `w = 1.5`), D–V phase (`w = 1.0`), frequency `[0.25, 0.60]` Hz (`w = 0.5`), linearity (`w = 0.5`), `UI` hinge `> 0.08` active for `|P/A| >= 0.20` (`w = 3.0`), wrong-sign step (`w = 3.0`), 18-muscle `dc/H1 > 0.05` (`w = 2.0`, cap `2.0`), 18-muscle zero-mean `pk_asym > 0.08` (`w = 2.0`), mid-body amplitude `< 0.25` (`w = 2.0`), temporal drift (`w = 1.0`).
- **Layer 3 (Aggregation):** `mean` over $K = 3$ starts (`rest`, `rand 1`, `rand 2`), **`bottleneck`** (`max(J_AVB, J_AVA) + 0.5 * min(J_AVB, J_AVA)`) across commands.

---

## 1. On the Mac: sync updated code and config to Wulver

```bash
cd ~/Documents/NJIT/Research/DistributionOfOscillators/Code/DistrbutionOfOscillators
rsync -av src/metrics.py src/score.py cba25@wulver.njit.edu:/project/diekman/cba25/doo/src/
rsync -av run_de.py analyze_solution.py cba25@wulver.njit.edu:/project/diekman/cba25/doo/
rsync -av configs/score_ground_up.json cba25@wulver.njit.edu:/project/diekman/cba25/doo/configs/
```

---

## 2. On Wulver: quick config sanity check, then submit both 300-gen runs

```bash
cd /project/diekman/cba25/doo && mkdir -p logs
grep -E '"command_aggregate"|"dc_weight"|"asym_weight"|"wrong_step_weight"|"ui_gate"|"AVB"|"AVA"' configs/score_ground_up.json
```

Submit **`×4`** (`pop 20`, `300 gens`, ~4–5 h on 40 cores):

```bash
sbatch --cpus-per-task=40 --mem-per-cpu=1000M --time=12:00:00 \
  scripts/wulver_de.sh results/de_groundup_x4_2026-12-09 \
  --config configs/score_ground_up.json --box 4 --pop 20 --maxiter 300 --tol 0
```

Submit **`×10`** (`pop 40`, `300 gens`, ~8–10 h on 40 cores):

```bash
sbatch --cpus-per-task=40 --mem-per-cpu=1000M --time=16:00:00 \
  scripts/wulver_de.sh results/de_groundup_x10_2026-12-09 \
  --config configs/score_ground_up.json --box 10 --pop 40 --maxiter 300 --tol 0
```

---

## 3. On the Mac: sync results back and validate finalists at 90 s + body kymograms

```bash
rsync -av cba25@wulver.njit.edu:/project/diekman/cba25/doo/results/de_groundup_x4_2026-12-09/ results/de_groundup_x4_2026-12-09/
rsync -av cba25@wulver.njit.edu:/project/diekman/cba25/doo/results/de_groundup_x10_2026-12-09/ results/de_groundup_x10_2026-12-09/
```

Then validate both finalists locally (90 s `duration` + `simple-worm` body kymograms):

```bash
PKG_CONFIG_PATH=~/miniconda3/envs/simple-worm-scripts/lib/pkgconfig \
  ~/miniconda3/envs/simple-worm-scripts/bin/python analyze_solution.py \
  --point results/de_groundup_x4_2026-12-09/gen_0300.npz:0 --tests baseline,duration --body held,zero \
  --out results/phase3_groundup_2026-12-09/x4_gen300

PKG_CONFIG_PATH=~/miniconda3/envs/simple-worm-scripts/lib/pkgconfig \
  ~/miniconda3/envs/simple-worm-scripts/bin/python analyze_solution.py \
  --point results/de_groundup_x10_2026-12-09/gen_0300.npz:0 --tests baseline,duration --body held,zero \
  --out results/phase3_groundup_2026-12-09/x10_gen300

PKG_CONFIG_PATH=~/miniconda3/envs/simple-worm-scripts/lib/pkgconfig \
  ~/miniconda3/envs/simple-worm-scripts/bin/python scripts/body_kymograms.py \
  --point results/de_groundup_x4_2026-12-09/gen_0300.npz:0 \
  --point results/de_groundup_x10_2026-12-09/gen_0300.npz:0 \
  --out results/phase3_groundup_2026-12-09/kymograms_held
```

---

## Phase 3b: Cliff-Free Smooth UI (`configs/score_ground_up_smooth.json`, 2026-12-09)

Fixes the discontinuous `ui_pa_floor = 0.20` cliff that pinned Phase 3 runs at `|P/A| = 0.199` by replacing `ui_gate = "abs_pa_floor"` with `ui_gate = "smooth"` (`std(steps) / max(|sum(steps)|, 0.45)`, matching exact `UI` across both target bands with zero discontinuity below `0.45`).

### 1. On the Mac: sync updated `metrics.py`, `score.py`, and smooth config to Wulver

```bash
cd ~/Documents/NJIT/Research/DistributionOfOscillators/Code/DistrbutionOfOscillators
rsync -av src/metrics.py src/score.py cba25@wulver.njit.edu:/project/diekman/cba25/doo/src/
rsync -av configs/score_ground_up_smooth.json cba25@wulver.njit.edu:/project/diekman/cba25/doo/configs/
```

### 2. On Wulver: quick check, then submit both 300-gen Phase 3b runs

```bash
cd /project/diekman/cba25/doo && mkdir -p logs
grep -E '"ui_gate"|"ui_pa_floor"' configs/score_ground_up_smooth.json
```

Submit **`×4`** (`pop 20`, `300 gens`, ~4–5 h on 40 cores):

```bash
sbatch --cpus-per-task=40 --mem-per-cpu=1000M --time=12:00:00 \
  scripts/wulver_de.sh results/de_groundup_smooth_x4_2026-12-09 \
  --config configs/score_ground_up_smooth.json --box 4 --pop 20 --maxiter 300 --tol 0
```

Submit **`×10`** (`pop 40`, `300 gens`, ~8–10 h on 40 cores):

```bash
sbatch --cpus-per-task=40 --mem-per-cpu=1000M --time=16:00:00 \
  scripts/wulver_de.sh results/de_groundup_smooth_x10_2026-12-09 \
  --config configs/score_ground_up_smooth.json --box 10 --pop 40 --maxiter 300 --tol 0
```

### 3. On the Mac: sync Phase 3b results back when done

```bash
rsync -av cba25@wulver.njit.edu:/project/diekman/cba25/doo/results/de_groundup_smooth_x4_2026-12-09/ results/de_groundup_smooth_x4_2026-12-09/
rsync -av cba25@wulver.njit.edu:/project/diekman/cba25/doo/results/de_groundup_smooth_x10_2026-12-09/ results/de_groundup_smooth_x10_2026-12-09/
```

### 4. Overnight 1000-gen runs (submitted 2026-12-09 night) — sync commands for tomorrow morning

```bash
cd ~/Documents/NJIT/Research/DistributionOfOscillators/Code/DistrbutionOfOscillators
rsync -av cba25@wulver.njit.edu:/project/diekman/cba25/doo/results/de_groundup_smooth_x4_2026-12-09/ results/de_groundup_smooth_x4_2026-12-09/
rsync -av cba25@wulver.njit.edu:/project/diekman/cba25/doo/results/de_groundup_smooth_x10_2026-12-09/ results/de_groundup_smooth_x10_2026-12-09/
rsync -av cba25@wulver.njit.edu:/project/diekman/cba25/doo/results/de_groundup_smooth_x10_s1_2026-12-09/ results/de_groundup_smooth_x10_s1_2026-12-09/
```


---

## Phase 3c: Larger Population + Dithered Mutation (`×10` and `×15`, `pop 100`, 2026-12-15)

Addresses the premature local-minimum collapse seen on `×4` (`pop 20`, fixed `mutation = 0.5`) by running SciPy-standard exploration (`pop = 100 ≈ 14×D`, dithered `--mutation 0.5,1.0`, `300` gens = `30,100` candidates per run) on both `×10` and `×15` boxes (`configs/score_ground_up_smooth.json`).
*(Note: `×15` widens `tau_w` up to `6000 ms`, so always validate finalists with the 90 s `duration` check when they land.)*

### 1. On the Mac: sync updated `run_de.py` (supports `--mutation 0.5,1.0`) to Wulver

```bash
cd ~/Documents/NJIT/Research/DistributionOfOscillators/Code/DistrbutionOfOscillators
rsync -av run_de.py cba25@wulver.njit.edu:/project/diekman/cba25/doo/
```

### 2. On Wulver: verify `--mutation 0.5,1.0` parses, then submit both `pop 100` runs

```bash
cd /project/diekman/cba25/doo && mkdir -p logs
python run_de.py --help | grep -A1 -- --mutation
```

Submit **`×10` (`pop 100`, `300 gens`, ~12–14 h on 40 cores)**:

```bash
sbatch --cpus-per-task=40 --mem-per-cpu=1000M --time=24:00:00 \
  scripts/wulver_de.sh results/de_groundup_smooth_x10_pop100_2026-12-15 \
  --config configs/score_ground_up_smooth.json --box 10 --pop 100 --mutation 0.5,1.0 --maxiter 300 --tol 0
```

Submit **`×15` (`pop 100`, `300 gens`, ~12–14 h on 40 cores)**:

```bash
sbatch --cpus-per-task=40 --mem-per-cpu=1000M --time=24:00:00 \
  scripts/wulver_de.sh results/de_groundup_smooth_x15_pop100_2026-12-15 \
  --config configs/score_ground_up_smooth.json --box 15 --pop 100 --mutation 0.5,1.0 --maxiter 300 --tol 0
```

### 3. On the Mac: sync results back when done

```bash
cd ~/Documents/NJIT/Research/DistributionOfOscillators/Code/DistrbutionOfOscillators
rsync -av cba25@wulver.njit.edu:/project/diekman/cba25/doo/results/de_groundup_smooth_x10_pop100_2026-12-15/ results/de_groundup_smooth_x10_pop100_2026-12-15/
rsync -av cba25@wulver.njit.edu:/project/diekman/cba25/doo/results/de_groundup_smooth_x15_pop100_2026-12-15/ results/de_groundup_smooth_x15_pop100_2026-12-15/
```
