# Dev log

## 2026-10-05 — hpc: campaign build steps 1–4 (dev agent)

Brief: DoO HPC campaign steps 1–4 (`src/campaign/`: params, model, metrics, score). Base 65b3f39, branch `hpc`.

- Built `CampaignParams` + `apply`, vectorized proprioception wrapping `network.rhs_vw`, metrics
  (P/A, R², UI, D−V phase, cycle CV, unwrap flag, rhythm/latched/silent), `score`/`objective`.
- A1/A2 reproduced on the exact code path (default): control AVA −0.21241, AVB −0.25574;
  w_ASVA_1=0 AVB −0.03200; g_B=0.2 AVB +0.18893, AVA +0.57957.
- Finding: the 10/5 CSVs were made with one BLAS thread per joblib worker. With default threads the
  committed knockout script gives AVA control −0.2878 (2 threads: −0.2195). `score` now pins BLAS to
  one thread. AVA control span is roundoff-sensitive; AVB is not.
- A3 not met: 30 s proprioception run 25.0 s (loop) → 20.2 s (vectorized, exact path) → 8.4 s with
  `fast=True` (analytic Jacobian; not bit-identical; AVA control −0.2705). Floor is BDF step count
  (~32k steps at rtol 1e-6), not the rhs. Machine was loaded (load avg 5–7) during timing.
- Tests: 77 → 101 pass (+6 slow reference tests behind `DOO_SLOW=1`).

## 2026-10-05 — hpc: scorer review fixes and run scaffolding (dev agent)

Brief: `docs/briefs/2026-10-05_scorer_scaffolding.md`. Base 7ede9bd, branch `hpc` (local commits only).

- `src/campaign/config.py`: `ScoreConfig` (all scoring choices, defaults per brief; plus `freq_band`, `penalty`,
  `ui_pa_floor`, `frequency_rule` 'dv'|'legacy'), `hash()` = sha1[:12] of canonical JSON, `LEGACY_10_5`.
- `score(params, command, ic, ic_seed, config, embed_config)` returns one flat row (`ROW_COLUMNS`, 50 columns +
  optional `config_json`): flattened params (`p_*`, `gap_weights` as a `key=w;...` string), ic/ic_seed, fast,
  config hash, git commit, BLAS threads, wall time, status/error, nfev, metrics, five `phase_step_i`. No arrays.
  `rerun(row, save_traces=None|True|path, config=None)` rebuilds from the row (CSV strings ok) and re-simulates.
  ICs: 'rest', 'rand' (seed), 'perturb' (seed, +-1e-6 mV on V), legacy 'randK' still parsed.
- Metrics: D-V frequency rule (first segment with usable D-V rhythm, searched from `f_min_hz`), `side_frequency_hz`,
  `harmonic_flag` (|f/side - 2| <= tol), `below_two_cycles`, rhythm = D-V fundamental swing >= `rhythm_pp_mv`
  (label no longer uses the neuron reference frequency; legacy rule kept behind `frequency_rule='legacy'`),
  UI gate (`in_band` default, `always`, `abs_pa_floor`), closed gate = NaN UI and no objective term.
  `graded_metrics.reference_frequency` got an optional `f_min` (module default unchanged, 0.2).
- Objective: config-driven, `ensemble_k` ICs (rest, rand1..k-1) and `mean`/`worst` aggregate; harmonic flag
  penalized like latching; always finite. `score_ensemble` gives per-IC rows + summary (mean/worst/sd/range).
- Inter-segment weights: `gap_weights` (sparse per-pair, keys `a-b` or `s:a-b`, 7 pair types x 5 boundaries);
  the four named weights stay and multiply the matching entry.
- Review item: proprioception adds kappa states only if an *effective* gain (after gating) is > 0.
- Tests 101 -> 129 pass (+6 slow). Slow reference tests pass with the legacy config.
- Acceptance 2 (1 BLAS thread, legacy rule, 15 s, f_min 0.2): AVA -0.2124060963, AVB -0.2557360254 (exact to
  all digits shown in the brief). New defaults (20 s, D-V frequency, f_min 0.05): AVA -0.25657 (f 0.8549,
  side 0.8565), AVB -0.25329 (f 0.7153, side 0.7154); neither is in band so UI is gated out (NaN).
- Row size (56 noise-floor rows): CSV 453 B/row without config, 820 B with embedded `config_json` (364 B), gzip
  ~130 B/row. 1e5 rows: 45 MB (82 MB embedded, 13 MB gzip); 1e6: 453 MB (820 MB, 130 MB). pyarrow absent, so
  no Parquet figure (binary estimate ~300 B/row for numeric columns).
- Noise floor (`experiments/campaign/noise_floor.py`, results/campaign/noise_floor_2026-10-05/): reversing
  placement and AVB (both placements) are tight (P/A sd <= 0.001; AVA reversing P/A sd 0.0085); 'all' placement
  AVA is IC-sensitive (P/A -0.1835 +- 0.093, range 0.28; R2 range 0.88). Exact and fast paths agree to 4 digits
  except 'all' AVA (chaotic-like sensitivity, rest P/A -0.257 exact vs -0.283 fast). UI NaN everywhere (out of band).
- Interpretations: 'reversing placement' = AS+DA+DB+VD+VB (ran 'all' too); `ui_pa_floor` default 0.2 is a
  placeholder; harmonic_flag tolerance is absolute on the ratio; below_two_cycles is informational (not penalized).
- Open: sensible K and the fast path are Chris's call; commits not split as finely as ideal (first commit holds
  config + metrics + scorer + params).
