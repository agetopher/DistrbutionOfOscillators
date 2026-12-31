# Wulver Commands: Rhythm-Gated `simple-worm` Locomotion DE (`2026-12-20`)

Uses the existing Wulver conda environment **`simple-worm-scripts`** (which has FEniCS / `dolfin` + `simple_worm`) via `scripts/wulver_de_body.sh` (node-local `$DIJITSO_CACHE_DIR`, `PKG_CONFIG_PATH`, `OMP/OPENBLAS/MKL=1`, single pre-warmed `Worm(95, 0.05)` before spawning 40 workers).

Objective (`configs/score_locomotion.json`):
- **Stage 1 neural gate:** `status == "ok"`, `rhythm` ($\ge 15\text{ mV}$), $\ge 2$ cycles, D–V alternation, no harmonic flag, `drift_flag == False` ($\le 0.5$ cycles), and `f_max_hz = 1.0 Hz` (`check_unwrap = False`). Failed runs skip `simple-worm` completely ($J_c = 1000$).
- **Stage 2 `simple-worm` score ($K = 10$ agar, `ends = "held"`, $K = 3$ starts):**
  $$J_c = \min\!\Big(\max\big(0, 1 - \tfrac{v_{\text{cmd}}}{0.22}\big),\, 4.0\Big) + (1 - s_{\text{dir}}) + (\Delta\phi_{\text{drift}} + \Delta A_{\text{drift}}) + 2.0\,d(f, [0.25, 0.60])$$
  combined across AVB & AVA via **bottleneck** ($\max + 0.5\min$).

---

## 1. On the Mac: sync locomotion DE files to Wulver

```bash
cd ~/Documents/NJIT/Research/DistributionOfOscillators/Code/DistrbutionOfOscillators
rsync -av src/body.py src/locomotion.py cba25@wulver.njit.edu:/project/diekman/cba25/doo/src/
rsync -av run_de.py run_de_body.py cba25@wulver.njit.edu:/project/diekman/cba25/doo/
rsync -av configs/score_locomotion.json cba25@wulver.njit.edu:/project/diekman/cba25/doo/configs/
rsync -av scripts/wulver_de_body.sh cba25@wulver.njit.edu:/project/diekman/cba25/doo/scripts/
```

---

## 2. On Wulver: quick 1-minute env & `simple-worm` smoke check (login or 4-core test job)

Verify `simple-worm-scripts` has `scipy >= 1.9`, `threadpoolctl`, and working `dolfin` / `simple_worm`:

```bash
cd /project/diekman/cba25/doo && mkdir -p logs
chmod +x scripts/wulver_de_body.sh

sbatch --cpus-per-task=4 --mem-per-cpu=2000M --time=00:15:00 \
  --job-name=doo_loco_smoke --output=logs/doo_loco_smoke_%j.out \
  scripts/wulver_de_body.sh results/de_loco_smoke_2026-12-20 \
  --config configs/score_locomotion.json --box 10 --pop 5 --maxiter 1 --tol 0 --mutation 0.5,1.0 \
  --seed-point results/de_groundup_smooth_x10_pop100_2026-12-15/gen_0300.npz:0
```

Watch the log with `tail -f logs/doo_loco_smoke_<jobid>.out` — once it prints `env OK: ... simple-worm pre-warmed` and `done: 1 generations`, you're 100% cleared for the full run!

---

## 3. On Wulver: submit the full 40-core `×10` locomotion DE run (multi-seeded)

Seeds 4 diverse 90 s-steady points from Phases 3 / 3b / 3c alongside Default + 35 Latin-hypercube draws (`pop = 40`, `150` gens, dithered `mutation = 0.5,1.0`, ~8–15 h on 40 cores; request 24 h, easily `--resume`able):

```bash
cd /project/diekman/cba25/doo && mkdir -p logs

sbatch --cpus-per-task=40 --mem-per-cpu=2000M --time=24:00:00 \
  scripts/wulver_de_body.sh results/de_loco_x10_pop40_2026-12-20 \
  --config configs/score_locomotion.json --box 10 --pop 40 --mutation 0.5,1.0 --maxiter 150 --tol 0 \
  --seed-point results/de_groundup_smooth_x10_pop100_2026-12-15/gen_0300.npz:0 \
  --seed-point results/de_groundup_smooth_x15_pop100_2026-12-15/gen_0300.npz:0 \
  --seed-point results/de_groundup_smooth_x4_2026-12-09/gen_1000.npz:0 \
  --seed-point results/de_groundup_x10_2026-12-09/gen_0300.npz:0
```

*(Optional second fresh-start run in parallel without any fictive seeds, to compare cold-start vs. multi-seeded discovery:)*
```bash
sbatch --cpus-per-task=40 --mem-per-cpu=2000M --time=24:00:00 \
  scripts/wulver_de_body.sh results/de_loco_x10_pop40_cold_2026-12-20 \
  --config configs/score_locomotion.json --box 10 --pop 40 --mutation 0.5,1.0 --maxiter 150 --tol 0 --seed 1
```

---

## 4. On the Mac: sync results back when finished

```bash
cd ~/Documents/NJIT/Research/DistributionOfOscillators/Code/DistrbutionOfOscillators
rsync -av cba25@wulver.njit.edu:/project/diekman/cba25/doo/results/de_loco_x10_pop40_2026-12-20/ \
  results/de_loco_x10_pop40_2026-12-20/
rsync -av cba25@wulver.njit.edu:/project/diekman/cba25/doo/results/de_loco_x10_pop40_cold_2026-12-20/ \
  results/de_loco_x10_pop40_cold_2026-12-20/
```

---

## 5. Reweighted v2 Locomotion DE (`2026-12-21`, cold-start)

Config [`configs/score_locomotion_v2.json`](../configs/score_locomotion_v2.json) raises speed priority and blocks the dorsal-twitch cheat (`w_speed = 3.0`, `w_straight = 1.0`, `w_stability = 1.0`, `w_freq = 2.0`, `w_asym = 2.0` above `asym_tol = 0.08`):
$$J_c = 3.0\,\min\!\Big(\max\big(0, 1 - \tfrac{v_{\text{cmd}}}{0.22}\big),\, 4.0\Big) + (1 - s_{\text{dir}}) + (\Delta\phi_{\text{drift}} + \Delta A_{\text{drift}}) + 2.0\,d(f, [0.25, 0.60]) + 2.0\,\max(0, \text{pk\_asym} - 0.08)$$

### Sync updated code & v2 config to Wulver (from Mac):
```bash
cd ~/Documents/NJIT/Research/DistributionOfOscillators/Code/DistrbutionOfOscillators
rsync -av src/locomotion.py cba25@wulver.njit.edu:/project/diekman/cba25/doo/src/
rsync -av configs/score_locomotion_v2.json cba25@wulver.njit.edu:/project/diekman/cba25/doo/configs/
```

### Submit cold-start 40-core `×10` run (on Wulver):
```bash
cd /project/diekman/cba25/doo && mkdir -p logs

sbatch --cpus-per-task=40 --mem-per-cpu=2000M --time=24:00:00 \
  scripts/wulver_de_body.sh results/de_loco_v2_x10_pop40_cold_2026-12-21 \
  --config configs/score_locomotion_v2.json --box 10 --pop 40 --mutation 0.5,1.0 --maxiter 150 --tol 0 --seed 2
```

### Pull results back when done (from Mac):
```bash
cd ~/Documents/NJIT/Research/DistributionOfOscillators/Code/DistrbutionOfOscillators
rsync -av cba25@wulver.njit.edu:/project/diekman/cba25/doo/results/de_loco_v2_x10_pop40_cold_2026-12-21/ \
  results/de_loco_v2_x10_pop40_cold_2026-12-21/
```
