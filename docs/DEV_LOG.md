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

## 2026-10-05 — hpc: scorer round two (review fixes) and pilot sweep (dev agent)

Brief: `docs/briefs/2026-10-05_scorer_round2_and_pilot.md`. From 3b498db.

- A1 drift guard: `detrend` ('linear'), `min_cycles` (2.0) -> flag `too_few_cycles`, failure reason `too_few_cycles`, not rhythm.
  A pure exponential relaxation is now not rhythm; the old settings label it rhythm at <0.1 Hz (tested).
- A2 alternation: `alternation_threshold` 0.25, `alternation_fraction` 0.5 -> `alternation_flag`
  (`alternation_lost_fraction` stored); a segment with a flat side counts as lost (my reading). `harmonic_flag` kept.
  Frequency from the segment with the largest D-V fundamental swing (`frequency_segment`); `side_frequency_hz` taken
  from that segment's dorsal/ventral first; `cycle_metrics` uses that segment.
- B: flags/numbers coerced from bool, np.bool_, strings (`as_flag`, `as_float`); rows carry numpy/scipy versions,
  BLAS, platform, CPU (`ENV_COLUMNS`); `rerun` warns on git_commit change, `+dirty` counts untracked files under src;
  `ScoreConfig` validated, numeric fields coerced before hashing; `metric_hash` / `objective_hash` replace
  `config_hash` in rows (rerun checks metric_hash only; rows keep `ui_raw` so UI handling can be re-scored);
  UI capped at `ui_cap` 0.4; gap-weight keys canonical, duplicates rejected; IC identity canonical (rest seed 0,
  rand3 == ('rand', 3)); docstrings fixed. Column `below_two_cycles` renamed `too_few_cycles`.
- L4 note: since round one, proprioception adds kappa states only when an effective gain (after gating) is > 0, so
  a gated run with nonzero gains under the non-matching command now has no kappa states (previously zero-matrix
  kappa states). Physics unchanged; solver error control on those runs differs slightly; kappa_pp_mv is NaN there.
- C: `ui_gate` adds 'max_outside' (outside band term = ui_cap; test: no upward jump at the edge) and 'off'. Default 'in_band'.
  The objective now gates UI itself from `ui_raw` and P/A.
- D: `experiments/campaign/pilot_sweep.py` (chunked via --params, --plot merges). Ran 14 parameters x 9 values x rest+rand1+rand2:
  702 rows from 654 simulations, 5 invocations (814+878+849+998+262 s = ~64 min, 6 workers, machine loaded).
  Failures: ok 576, alternation_lost 58, unwrap_flag 24, undefined (pa/dv_phase/linearity) 20, no_rhythm:latched 18,
  no_rhythm:silent 6. No too_few_cycles. Figure results/campaign/pilot_sweep_2026-10-05/pilot_sweep.png.
- Checks: fast tests 171 pass, 7 skipped (6 slow reference + pandas test); slow references pass (DOO_SLOW=1);
  legacy AVA -0.2124060963, AVB -0.2557360254; the 56 noise-floor rows re-simulate under new defaults with 0 failures
  (frequency_segment 0 everywhere, alternation lost fraction 0, P/A shifts <= 7.5e-7 from detrending).

## 2026-10-05 — hpc: scorer round three (review fixes, pilot figure v2, gradient runs) (dev agent)

Brief: `docs/briefs/2026-10-05_scorer_round3.md`. From 17cee1f.

- A1 figure: `src/campaign/pilot_tools.py` (`annotate`, `group_stats`): mean +- s.d. over VALID ICs only (objective failure
  reason empty). All-failed values get no statistics, only a marker; failed/total annotated; markers per reason class;
  shared x per column; gradient axis labelled. `pilot_sweep.py --plot` writes `pilot_sweep_v2.png` (refuses to overwrite),
  redrawn from the round-two rows (no new simulations).
- A2 `git_commit()`: dirty if any tracked file differs from HEAD (staged or not, whole repo) or any untracked file under
  `src/` or `data/`. Tested with a monkeypatched `_git`.
- A3 hash split: the stored `ui`/`ui_gated_out` are gone; rows keep `ui_raw`; gating is computed in the objective only
  (`ui_term`); `ui_gate`, `ui_pa_floor`, `pa_bands` left `METRIC_FIELDS`. `rerun` accepts an objective-only config change.
  Old rows with a `ui` column still re-score. Note: round-two rows carry the old `metric_hash`, so `rerun` on them would
  refuse; re-scoring (`command_objective`) works.
- A4 validation: `penalty` must exceed `max_valid_objective()` = sum w_i * max term_i (|P/A| <= 5*unwrap_limit, |phi-.5| <= .5,
  f in [f_min, 3], 1-R2 <= 1, UI <= cap); defaults give 7.4 vs 1000. `fast` parsed from strings; non-integer `ensemble_k` rejected.
- A5 tests: curved drift (exp, tau 3 s), detrend bias, figure helper. Measured and now asserted:
  linear detrend of a 20 s window biases slow rhythms down: true 0.08/0.09/0.10/0.11/0.12/0.13 Hz -> 0.0736/0.0814/0.0926/
  0.1062/0.1193/0.1302 (no-detrend error < 0.001). Effective floor for min_cycles=2: estimated 0.1 Hz = TRUE ~0.105 Hz
  (0.105 -> 1.999 cycles, flagged; 0.11 not). Curved drift 25 mV (tau 3 s) on a weak 0.8 Hz rhythm (1.5-2 mV per side) is
  rejected as too_few_cycles (f_est 0.063), never accepted at a wrong frequency; 3 mV per side is recovered (0.8 Hz); 40 mV drift
  rejects even 3 mV. Detrend method and alternation threshold untouched (Chris's decisions).
- B `CampaignParams.drive_gradient_mode` 'raw' (default) | 'mean_preserving'; scales clipped at 0 in both modes, normalisation
  uses the clipped scales; rows carry `p_drive_gradient_mode` and `drive_clipped` (no clipping occurs for g in [-0.2, 0.2]).
  `pilot_sweep.py --base k=v` sweeps around a modified base. `score_with_traces` added.
- Gradient runs: `results/campaign/pilot_gradient_mean_preserving_2026-10-05/` (54 sims, 168 s; rows, config.json, figure
  pilot_gradient_mean_preserving.png, gradient_table.csv). Kymograms: `results/campaign/pilot_gradient_kymograms_2026-10-05/kymograms.png`.
- Checks: 191 pass, 7 skipped; slow references pass (DOO_SLOW=1); legacy AVA -0.2124060963, AVB -0.2557360254.
