# Brief: campaign scorer, review fixes and run scaffolding (2026-10-05)

**Branch:** `hpc`, from `7ede9bd` (worktree `../DistrbutionOfOscillators-hpc`). Commit locally, never push.
**Environment:** `~/miniconda3/envs/simple-worm-scripts/bin/python`; tests `<python> -m pytest -q` from the repo root.
**Report:** one entry in `docs/DEV_LOG.md` on `hpc`, and a short report back.

## Purpose

Scaffolding for large runs, not science decisions. Chris has not fixed thresholds or weights yet, so
**every choice below is a named setting with a default**, recorded with each result. The scorer must:

1. turn one simulation into **parameters + a small set of scalar numbers** (no time series stored);
2. let any stored row be **re-simulated exactly** later, for in-depth human analysis;
3. stay cheap in storage: report bytes per row and the projected size of 10^5 and 10^6 rows.

## 1. Settings object

Add `ScoreConfig` (a dataclass in `src/campaign/`) holding every scoring choice. Defaults:

| Setting | Default | Note |
|---|---|---|
| `duration_ms` / `analysis_ms` | 30000 / 20000 | analysis = last 20 s (was last 15 s) |
| `f_min_hz` | 0.05 | rhythm floor (was 0.2 via `graded_metrics.F_MIN_HZ`; do not change that module's default, pass it through) |
| `rhythm_pp_mv` | 5.0 | D−V swing needed to count as rhythm |
| `ui_gate` | `"in_band"` | UI computed only when P/A is inside the command's band; NaN (and no objective term) otherwise. Allow `"always"` and `"abs_pa_floor"` (with `ui_pa_floor`) as alternatives |
| `pa_bands` | AVB [1.24, 1.63], AVA [−1.43, −0.71] | |
| `harmonic_tolerance` | 0.15 | see §3 |
| `unwrap_limit` | 0.4 | existing |
| `weights` | existing default | |
| `ensemble_k`, `ensemble_aggregate` | 1, `"mean"` | see §4; `"worst"` also available |
| `fast` | False | solver path |

A config hash (stable, e.g. sha1 of the sorted dict) goes into every row.

## 2. One row per evaluation

`score(...)` returns a flat dict of scalars, ready to append as one row:

- every field of `CampaignParams` (flattened), `command`, `ic` id and `ic_seed`, `fast`, config hash,
  git commit, BLAS thread count, wall time, solver status / failure reason;
- metrics: `frequency_hz`, `side_frequency_hz`, `pa_cycles`, `linearity_r2`, `ui`, the five
  phase steps, `mean_abs_dv_phase_dev`, `dv_fundamental_pp_mv`, `cycle_cv`, `n_cycles`,
  `classification`, and flags (`unwrap_flag`, `harmonic_flag`, `below_two_cycles`).

No per-segment arrays beyond the five phase steps; no traces.

Add `rerun(row, save_traces=None)`: rebuilds params, IC and config from the row, re-simulates, and
returns the metrics (must match the row exactly on the same machine with BLAS pinned to one thread)
and optionally the traces for plotting. Initial conditions must be reproducible from (`ic`, `ic_seed`).

## 3. Frequency and rhythm from the D−V signal (Chris, 10/5)

D−V (mean dorsal − mean ventral muscle voltage per segment) is what will drive the body midline, so:

- `frequency_hz` = fundamental of the D−V signal (first segment with a usable rhythm, as now for dorsal).
- **Rhythm** = D−V fundamental swing ≥ `rhythm_pp_mv` at that frequency and `frequency_hz` ≥ `f_min_hz`.
  The neuron-order-dependent `reference_frequency` over neurons is no longer used for the label.
  Keep `latched` / `silent` as now for non-rhythm runs.
- `side_frequency_hz` = fundamental of the dorsal (then ventral) muscle trace, computed only as a check.
- `harmonic_flag` = `frequency_hz / side_frequency_hz` within `harmonic_tolerance` of 2 (alternation
  lost; D−V shows the second harmonic). Flagged runs are penalized in `objective` like latching and
  not scored as waves.
- `below_two_cycles` = fewer than two periods fit in the analysis window (frequency poorly defined).
- Wave metrics (P/A, R², D−V phase) are evaluated at `frequency_hz`.

## 4. Ensemble scaffolding (no choice of K yet)

- `score_ensemble(params, command, ics, config)` returns the per-IC rows plus one summary row with mean,
  worst (by objective term) and spread (s.d., range) of each scalar metric.
- `objective` uses `config.ensemble_k` and `config.ensemble_aggregate`. Default K = 1 keeps current
  behaviour.
- **Noise-floor script** `experiments/campaign/noise_floor.py`: at canonical params (all `w`) and the
  reversing placement, both commands, IC set = rest + 4 seeded random voltage starts + 2 tiny
  perturbations of rest (1e-6 mV), exact and fast paths. Writes one row per run to a dated
  `results/campaign/noise_floor_<date>/` CSV and prints the spread table. Run it locally once and report
  the table. This informs Chris's later choice of K and of the fast path; it does not set them.

## 5. Inter-segment weights

Generalize motif weights to a per-pair dict covering every inter-segment gap pair (and keep the
existing names `w_ASVA_1`, `w_ASVA_2`, `w_DBDB`, `w_VBDB` working). All default 1.0. Which ones become
search dimensions is not decided; nothing in the scorer should assume a fixed set.

## 6. Low-severity review items

- Proprioception with all gains 0 must not add κ states (defaults bit-identical to the no-proprioception path).
- Tests for objective-level failure modes: solver failure, latched, silent, unwrap flag, harmonic flag, UI gated out, NaN metrics → finite penalized `J`, never an exception.

## Acceptance checks

1. All tests pass (fast suite; report the count).
2. **Regression path:** with `analysis_ms=15000`, `f_min_hz=0.2` and the old frequency rule available
   behind a flag, defaults reproduce AVA −0.21241 and AVB −0.25574 (1 BLAS thread). Then report the
   new-default (20 s, D−V frequency) values for both commands.
3. Synthetic tests: antiphase plateau waves → no harmonic flag; in-phase waves with unequal plateaus →
   `harmonic_flag` True; P/A outside band → UI NaN with `ui_gate="in_band"`.
4. `rerun(row)` reproduces a stored row's metrics exactly.
5. Bytes per row and projected size for 10^5 / 10^6 rows (CSV and Parquet if `pyarrow` is present; do not install packages).
6. Noise-floor table (§4).

## Out of scope

Runners, job specs and SLURM (build steps 5–6); choosing weights, K, search dimensions or bands;
simple-worm. Do not edit the vault, `main` or `testing`.
