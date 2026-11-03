# Distribution of Oscillators

Whole-network model (102 cells, 6 segments) of *C. elegans* forward locomotion: which synaptic and gap-junction
parameters give a dorsoventral antiphase rhythm with an anterior-to-posterior wave. This tree is the small, fast core
that runs the HPC campaign. Everything else (experiments, bifurcation tools, the old per-experiment modules) is in
`archive/`, not maintained, and runnable at git tag `pre-rewrite`.

## Layout

```
src/model.py       Params (frozen dataclass), connectivity, System: RHS [V, w, (kappa)] and sparse analytic Jacobian
src/simulate.py    canonical protocol: exact rest, BDF, rtol 1e-6, atol 1e-8, max step 2.5 ms, 30 s, one thread
src/metrics.py     ScoreConfig (+ hashes), phasor metrics: frequency, P/A, D-V phase, UI, flags, classification
src/score.py       score() one row, rerun(), objective(), ensembles
run_campaign.py    Wulver entry point: parameter table + row range -> result rows (CSV)
scripts/           wulver_array.sh (SLURM array template, untested), acceptance/ (checks against the archive)
tests/             fast tests; DOO_SLOW=1 adds the 30 s reference runs
data/              connectivity matrices and cell classes (row = post, col = pre)
xppaut/            XPPAUT/AUTO files (generators need archive/src on PYTHONPATH)
docs/              DEV_LOG.md, briefs/, model notes
```

Equations and units are in the `src/model.py` docstring (they match `docs/model/model_equations.tex` in the main checkout).

## Run

```bash
conda env create -f environment-doo.yml       # once: env 'doo' (Python 3.9; numpy, scipy, threadpoolctl, pytest); used on Wulver
conda activate doo                            # locally simple-worm-scripts works too (same versions)
python -m pytest -q                           # fast tests (~15 s); DOO_SLOW=1 adds 30 s reference runs
```

```python
import sys; sys.path.insert(0, "src")
from model import Params; from score import score
row = score(Params(g_B=0.1), "AVB")           # one flat dict: params, metrics, hashes, git commit
```

Campaign: write a table (CSV/JSON; columns are `Params` fields, optional `command`, `ic`, `ic_seed`, `id`) and

```bash
python run_campaign.py table.csv --out results/run1 --rows 0:50
sbatch --array=0-19 scripts/wulver_array.sh table.csv results/run1 50      # chunks of 50 rows
```

One run is about 6 s on one core (30 s of model time). The default analysis window is the last 20 s (`ScoreConfig`).
Outputs go to `results/` (git-ignored); write new dated folders and never overwrite.

## Conventions

Segment 0 is the head; muscles are passive (leak only); command drives AVA to AS, DA, VA and AVB to AS, DB, VB; D-V is
summed over the three muscles per side. Reference: whole-network control, canonical drives AVA 3.0 / AVB 2.5 pA, 30 s,
first half discarded: AVB span -0.2557 cycles. The AVA control is irregular, so compare it as an ensemble.
