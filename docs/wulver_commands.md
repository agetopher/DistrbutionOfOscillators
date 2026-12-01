# Wulver commands: even-weight fictive DE runs (2026-11-30)

Two runs, same boxes as before, 500 generations each, all five cost weights = 1.

| Run | Box | Population | Generations | Expected time (40 cores) |
|---|---|---|---|---|
| `results/de_even_x4_2026-11-30` | ×4 | 20 | 500 | ~7 h (≈ 50 s per generation) |
| `results/de_even_x10_2026-11-30` | ×10 | 40 | 500 | ~13–14 h (≈ 95 s per generation) |

Times are estimates from the earlier runs (~14 s per simulation on Wulver). Both jobs ask for 24 h; if one stops early, resume it (section 4).
Seed 0 as before, so generation 0 is the same set of points as the earlier runs (scored with the new weights).

## 1. On the Mac: copy the config (and run_de.py) to Wulver

Run from the repo root:

```bash
cd ~/Documents/NJIT/Research/DistributionOfOscillators/Code/DistrbutionOfOscillators
```

```bash
rsync -av configs/score_even_weights.json cba25@wulver.njit.edu:/project/diekman/cba25/doo/configs/
```

```bash
rsync -av run_de.py cba25@wulver.njit.edu:/project/diekman/cba25/doo/run_de.py
```

(`run_de.py` is already there from the ×10 run; copying again is harmless and makes sure it has `--box`.)

## 2. On Wulver: check, then submit

```bash
cd /project/diekman/cba25/doo && mkdir -p logs
```

Check the files (expect a number ≥ 1, then `1.0, 1.0, 1.0, 1.0, 1.0`):

```bash
grep -c -- "--box" run_de.py
```

```bash
grep -A6 '"weights"' configs/score_even_weights.json
```

Submit the ×4 run:

```bash
sbatch --cpus-per-task=40 --mem-per-cpu=1000M --time=24:00:00 scripts/wulver_de.sh results/de_even_x4_2026-11-30 --config configs/score_even_weights.json --box 4 --pop 20 --maxiter 500 --tol 0
```

Submit the ×10 run:

```bash
sbatch --cpus-per-task=40 --mem-per-cpu=1000M --time=24:00:00 scripts/wulver_de.sh results/de_even_x10_2026-11-30 --config configs/score_even_weights.json --box 10 --pop 40 --maxiter 500 --tol 0
```

Each prints `Submitted batch job <jobid>`; note both ids.

## 3. On Wulver: check progress

```bash
squeue -u cba25
```

```bash
tail -n 3 logs/doo_de_<jobid>.out
```

Each line reads `gen N  best J ...  failed candidates ...  wall ... s`. Latest saved generation of a run:

```bash
ls results/de_even_x4_2026-11-30/gen_*.npz | tail -1
```

## 4. On Wulver: resume a run that stopped early

`--maxiter` counts the generations still to run. If the ×10 run stopped at generation 380, run 120 more:

```bash
sbatch --cpus-per-task=40 --mem-per-cpu=1000M --time=24:00:00 scripts/wulver_de.sh results/de_even_x10_2026-11-30 --resume --maxiter 120 --tol 0
```

A resume reads the box, population, seed and weights from the run's own `run.json`; do not pass `--box`, `--pop` or `--config` again. Pass `--tol 0` again.

## 5. On the Mac: copy the results back

Trailing slashes matter (they copy the folder's contents into a folder of the same name):

```bash
rsync -av cba25@wulver.njit.edu:/project/diekman/cba25/doo/results/de_even_x4_2026-11-30/ results/de_even_x4_2026-11-30/
```

```bash
rsync -av cba25@wulver.njit.edu:/project/diekman/cba25/doo/results/de_even_x10_2026-11-30/ results/de_even_x10_2026-11-30/
```

Check that the run used even weights:

```bash
python3 -c "import json; print(json.load(open('results/de_even_x4_2026-11-30/run.json'))['config']['weights'])"
```

## If something goes wrong

- `unrecognized arguments: --box` or `--config`: the Wulver `run_de.py` is old; repeat step 1.
- `already exists; refusing to overwrite`: the output folder exists; pick a new name or use `--resume`.
- `FileNotFoundError: configs/score_even_weights.json`: repeat the first rsync in step 1.
- Job rejected for its time limit: lower `--time` (e.g. `12:00:00`) and resume when it stops.
