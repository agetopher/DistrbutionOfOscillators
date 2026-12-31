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


## 2026-10-17 — Meeting follow-ups (branch `meeting-followups`, from testing 96af2c9)

**Part 1: D-V = sum per side.** Every per-side muscle mean became a sum (3 dorsal, 3 ventral per segment): `analysis.dorsoventral_activity`,
`wave_tools.muscle_traces`, `graded_metrics.graded_segment_summary`, `ablation_tools`, `alternation_tools:131`, `muscle_free_tools`, and the
`classes == 8/9` sites in experiments (compare_k_syn, as_*, class_ablation_passive, bistable_to_leaky_homotopy, ggap_sweep_segment_passive,
local_cubic_conductance_sweep, whole_network_cubic_muscle_kymograms, sweep_command_conductances, joint_conductance_orientation,
command_alternation, wave_direction, intersegment_coupling). Done as in-place `.mean -> .sum` (no new helper). Tests: 78 pass (2 updated for 3x, 1 new 3x test).
NOT changed on purpose: `mechanism_matrix/proprioception_network.py:70` (`drive = V[dm].mean() - V[vm].mean()`) is model dynamics (curvature
feedback gain); changing it would triple the feedback. Chris to decide. `plot_proprioception.py`/`plot_knockout.py` use `muscle_traces` for readout only.
Reference (control rows, 30 s protocol): AVA -0.2124061, AVB -0.2557360 reproduce to 12 digits with single-threaded BLAS (OMP/OPENBLAS/VECLIB/MKL_NUM_THREADS=1, as with joblib n_jobs=-1).
In one process with default threads the AVA row gave -0.2878 (f 0.857) on this machine both BEFORE and AFTER the change; AVB is insensitive. Thread dependence not reproduced by the reviewer (8-thread OpenBLAS);
the AVA row is irregular (7.9 % segment-frequency spread), which is the likely cause. `einh_sweep.py` does not set thread variables.

Amplitude thresholds (mV) compared against a summed signal (SEES 3x):
- `src/analysis.py:26,59` prominence=10 (callers on summed dorsal/ventral: muscle_free_tools.py:78-80; class_ablation_passive.py:75);
  `src/ablation_tools.py:36,66,133` prominence 10 (dorsal/D-V); `src/alternation_tools.py:132` prominence 10;
  `src/wave_tools.py:40` prominence 8; `experiments/smooth_models/whole_network_cubic_muscle_kymograms.py:67`, `local_cubic_conductance_sweep.py:56` prominence 8;
  `src/frequency_locking.py:7` reference_peak_times prominence=10 (callers: as_synthetic_inputs.py:81,239, as_voltage_scaling.py:68,156, class_ablation_passive.py:68, canonical_operating_points.py:49);
  `src/graded_metrics.py:68` MIN_PP_MV 0.5 floor (used at :93-117 fundamental_frequency, :156 dv_phase, :199-220 segment_phase_profile on sums; per-cell uses :167 and cell_pp unchanged);
  `src/bifurcation_tools.py:41` PROMINENCE 8 on the D-V readout (:334, :463; cell_metrics :68 via :125), not on neurons (:72,:92,:620);
  `experiments/smooth_models/bistable_to_leaky_homotopy.py:34` prominence 10, :110 and :153 dv_amplitude >= 10; `plot_cubic_muscle_traces.py:51`, `compare_original_cubic_voltage_traces.py:114` prominence 10 on D-V;
  `local_cubic_conductance_sweep.py:136-137` dorsal amplitude >= 10, ventral >= 8; `compare_k_syn.py:93` prominence 5 (on summed dorsal).
- Added in fix round (all SEE 3x, on summed dorsal/D-V): `whole_network/wave_direction.py:80,94,98` prominence 8; `intersegment_coupling.py:86` prominence 8;
  `command_drive/joint_conductance_orientation.py:49` (8) and `:90` (phase_difference, 5); `sweep_command_conductances.py:52` (8) and `:88` (5);
  `bifurcation_analysis/tau_w_sensitivity.py:33` `_frequency` prominence 8 (applied to the D-V trace at :70) and `:77` phase_difference prominence 5 (now on summed dorsal/ventral; class traces for 8,9 are sums, neuron classes stay class means);
  `activity_analysis/frequency_locking.py:42` and `cycle_activation_order.py:52` prominence 10 (reference D-V/dorsal). `command_drive/ava_master_command.py:42` prominence 8 is per-cell: unchanged.
- Scale-free (ratio of two summed signals): `graded_metrics.py` ACTIVE_FRACTION 0.25, class_ablation_passive 25 % one-sided rule.
- Unchanged (per-cell/neuron): ptp >= 5 (`ablation_tools.py:106`, `as_*`, `muscle_free_tools.py:80`, `bistable...:60`, `class_ablation_passive.py:76`), `graded_metrics.py:145` neuron min_pp 5,
  `frequency_locking.py:45` prominence 5, `pacemaker_placement_network.py` RHYTHM_PP_MV 5, command_drive amplitude > 10 (per-cell ptp), `command_alternation.py:159` swing < 1.
Chris decides whether to rescale (divide by 3) any of the 3x rows.

**Part 2: beta -> g_w.** `settings.g_w` (no alias: a module attribute alias is not a 1-2 line job), all src/tests/experiments/xppaut, README.md, xppaut/README.md; `--beta` -> `--g-w`;
filenames `beta{..}` -> `gw{..}`; JSON key `beta_nS_per_mV` -> `g_w_nS_per_mV`. `.ode` regenerated with the two generators; `xppaut/diff_single_segment.ode` has NO generator in the repo, so it was edited by substitution.
`CLAUDE.md` is not tracked in this branch, so it was NOT edited (still says beta). Dated docs unchanged. Remaining `beta` word hits: only historical `.dat/.auto` data. Variable names like `betas`, `beta_hopf` kept. 78 tests pass.

**Fix round.** `dorsoventral_activity` docstring now says it sums every class-8/9 cell passed (pass one segment; 102 cells gives 18x). Renamed leftovers: `analyze_g_w`, `plot_g_w_stability`,
`g_w_fixed_point_branch`, `g_w_oscillation_branch`, `g_w_hopf/onset`, `gw_stability`, `bifurcation_gw_stability.png`, JSON keys `g_w_is_swept`, `g_w_sweep`; callers updated. BLAS block removed from einh_sweep.py.

**Part 3a.** `experiments/circuit_buildup/einh_pulse.py`, out `results/einh_2026-10-17/einh_pulse/` (einh_pulse.csv, ladder.csv, grids at pulse phase 0.5 and 0.9 of the ISI).
Ladder (0.05 pA steps, 40 s dwell, carried state): oscillation onset 1.95 pA, latches above ~4.45 pA. Levels: 1.17 (0.6 x onset), 2.05, 3.51 (1.8 x onset).
Events = V peaks, prominence >= 10, above T. No pulse (any E, any g) triggers a spike from the subthreshold level (E=-50, 20x only reaches -50 mV; T=-45).
E=-85,-100,-150: pulse at 50 % ISI changes timing <= 0.05 cycle; at 90 % ISI all three amplitudes delay the next spike by 0.25-0.35 cycles and amplitude barely matters (1x = 0.05 nS already enough). E=-50: at 50 % ISI the "inhibitory" pulse ADVANCES the spike by 0.08-0.38 cycles (depolarizing); at 90 % ISI it delays only at I=3.51 for 5x/20x (+0.2), ~0 otherwise. 'Reset' not assessed (two phases only).

**Part 3b.** `experiments/whole_network/einh_sweep.py`, out `results/einh_2026-10-17/whole_network/` (whole_network_einh.csv, whole_network_einh_kymograms.png). No neurons latch at any E_inh; 5-6 silent neurons under AVB and AVA at -85 (as at -100 AVB).
Span (cycles) AVA / AVB: -50: +0.073 / -0.124; -85: +0.008 / -0.244; -100: -0.212 / -0.256 (= reference); -150: -0.200 / -0.296. Segment D-V frequencies locked (<2 % spread) in all rows except AVA at -100 (spread 7.9 %, 0.878 -> 0.812 Hz head to tail).
Open: 3a grid title slightly clipped; no automated tests for the two new scripts.

## 2026-10-17 — Core rewrite (branch `core-rewrite`, from hpc c30b47e; tag `pre-rewrite` at c30b47e, local)
Brief: `docs/briefs/2026-10-17_core_rewrite.md`. Built `src/model.py` (frozen `Params`, connectivity, `System`: RHS + sparse analytic Jacobian with a fixed
CSC pattern), `src/simulate.py` (canonical protocol), `src/metrics.py` (campaign metrics merged with the phasor code from graded_metrics/wave_tools, plus
`ScoreConfig` and hashes), `src/score.py` (score/rerun/objective/ensemble), `run_campaign.py`, `scripts/wulver_array.sh` (untested), `scripts/acceptance/*`.
Moved to `archive/` (git mv, history kept): `experiments/`, all other `src/` modules incl. `src/campaign/`, and all old tests; `archive/data` -> `../data` symlink so
`archive/src/network.py` loads; `pytest.ini` runs `tests/` only. `xppaut/` untouched (its generators now need `archive/src` on PYTHONPATH).
Acceptance (all machine-loaded, load avg 13-35, single-thread BLAS; outputs in the worktree's `results/core_rewrite_2026-10-17/`):
1. RHS vs archived `campaign.model` RHS, 20 random states x 5 parameter sets (default; rich all-features; rich+gating; clipped raw gradient + placement; no-w) x 2 commands x E_inh
   {-100, -85}: all within rtol 1e-10; sparse Jacobian equals the archived dense analytic Jacobian (1e-10) and central finite differences (rtol 1e-4). `tests/test_equivalence.py` (24 tests, includes metrics vs archived metrics on the same traces).
2. AVB control, 30 s, first half discarded: -0.25574 (reference -0.255736), |diff| 4e-6.
3. AVA ensemble (6 'perturb' starts, seeds 1-6, +-1e-6 mV; 30/60/90 s runs, second half analysed; same new metrics on both): span mean +- sd (min..max), f
   old 30 s -0.247 +- 0.040 (-0.332..-0.215) f 0.865; new -0.276 +- 0.048 (-0.344..-0.214) f 0.857
   old 60 s -0.076 +- 0.183 (-0.322..+0.282) f 0.878; new -0.254 +- 0.180 (-0.608..-0.099) f 0.869
   old 90 s -0.020 +- 0.236 (-0.209..+0.493) f 0.876; new -0.092 +- 0.073 (-0.171..+0.061) f 0.873. Distributions overlap; AVA is irregular (span depends on window and start). Nothing tuned.
   The single exact-rest AVA control row is NOT reproduced by one run (old -0.212, new -0.328 at 15 s analysis), same as the known thread/solver sensitivity; not pinned in tests.
4. Pilot rerun (`scripts/acceptance/pilot_rerun.py`, 10 pilot files, 20 AVB + 10 AVA rows, same ic and config as stored; `p_beta` read as g_w): AVB all 20 classifications agree, max |d span| 0.009, median 0,
   max |d f| 6e-5, dv_fundamental_pp new/old = 3.000 median (2.994..3.008, the mean -> sum D-V change). AVA: 10/10 classes agree, median |d span| 0.0007, max 0.12 (irregular rows).
5. Speed, one 30 s run, 1 thread, median of 3, old default (FD Jacobian) vs core: AVA 13.69 s -> 6.03 s (2.27x), AVB 16.74 s -> 6.55 s (2.56x). Remaining time is solver Python overhead (~94k RHS calls of ~26 us).
6. Lines of Python/shell outside `archive/`: before 20564 (experiments 12359, src 5728, tests 2253, xppaut 224); after ~1870 (src 1092, tests ~380, run_campaign 95, scripts ~190, xppaut 224).
7. Tests: fast 43 passed / 2 skipped; `DOO_SLOW=1` 45 passed. README rewritten.
Dropped: `settings` globals, `functions.py` (membrane equations folded into `model`), smooth/differentiable models, synaptic fatigue SF, the 'fast' flag and 'legacy' frequency rule/`LEGACY_10_5` (so `ScoreConfig` has no `fast`/`frequency_rule`
fields: **metric/objective hashes of the new code differ from every earlier row**), `score_with_traces` (use `rerun(save_traces=True)`), `pilot_tools` (archived), the `ui` fallback in `ui_term`, per-segment `dv_phase_per_segment` output.
Added: `E_inh` as a `Params` field (default -100; new column `p_E_inh`); `beta` is `g_w` throughout; blank table cells = default and placement `none` = no neuron keeps w (run_campaign).
Open: default `analysis_ms` stays 20 s (ScoreConfig), so the default AVB span is -0.2533 vs -0.2557 at the 15 s canonical window; `rhythm_pp_mv` still 5.0 (pending Chris).

## 2026-10-17 — Core rewrite, review fix round (same branch)
1. `wulver_array.sh`: `mkdir -p logs` documented as required before sbatch; `eval "$(conda shell.bash hook)"`; `set +u` around `conda activate`.
2. `run_campaign.py`: validates the whole table first (unknown columns, non-numeric/bad-bool cells, bad ic/ic_seed/command, duplicate gap keys; exit 2, nothing written); never overwrites
   (writes `rows_a_b.csv.partial`, renames on completion, refuses with exit 1 if either name exists); a run-time failure becomes a status row; negative indices exit 2; a surplus array task exits 0 with no file.
   Resubmitting a finished chunk is refused (delete the file to rerun) -- chosen over skip-rows for simplicity.
3. `simulate()` sets `sol.blas_threads` inside the threadpool limit; `score` records it (test: 1).
4. `rerun` refuses rows without/with a different `metric_hash` ("predates the core rewrite") unless `force=True`; `config_from_dict` and `params_from_dict` raise on unknown keys (`fast`, `frequency_rule`, `p_beta` -> "renamed to g_w");
   `command_objective` raises for a row without `ui_raw`. `rerun` passes only `p_*` columns to `params_from_dict`.
5. `model.parse_bool` (true/false/1/0/1.0/0.0/yes/no, any case; else ValueError).
6. `_pos_dwdv`/`_pos_vv` found by searching the sorted pattern keys; removed `Params.replace`, `ScoreConfig.replace` (tests use `dataclasses.replace`), `row_to_params`, `System.active` (now `model.NEURON`); docstring notes the V = H branch.
7. `pilot_rerun.py` now also reruns 4 old non-rhythm rows per command, strips the removed `fast`/`frequency_rule` config keys (asserting their defaults). Result (v2, 24 AVB + 14 AVA rows): AVB 24/24 classes agree (4/4 old non-rhythm), numbers unchanged
   from before; AVA 13/14 agree (3/4 old non-rhythm). The one change: rows_G_syne G_syne=0.11 AVA rest, old `latched` (D-V pp 4.77 mean) -> now `rhythm` (pp 14.30 = 3x): the fixed `rhythm_pp_mv`=5.0 threshold now sits on a summed signal, so it is 3x easier to pass. Not a model difference.
Tests: fast 47 passed / 2 skipped; `DOO_SLOW=1` 49 passed (AVB check -0.25574 within 1e-4). Default analysis window untouched (20 s).

## 2026-11-03 — DE runner (branch `de-runner`, from testing f8eddc0)
Built `run_de.py` (scipy `differential_evolution`, `vectorized=True`, process pool over single simulations, explicit `init`: default point + seeded LHS, 7 log-space parameters, G_gap into both gap fields, g_w floor 1.0), `scripts/wulver_de.sh` (untested on Wulver), `tests/test_de.py`. No change to `src/`.
Outputs: `evals.csv` (one row per simulation, flushed), `gen_XXXX.npz`, `run.json`; `--resume` reuses the saved population AND its energies (no re-simulation), continues numbering, appends; RNG not restored (seed = seed + last generation). The population/energies in gen files are tracked in the runner with scipy's deferred selection rule (`E_trial <= E`), not read from scipy.
Checks: runner J == `score.objective` exactly (default + one other point, 6 s/4 s config, K=3); dry run pop 6, 2 gens, 4 workers: 108 = 6x2x3x3 rows, 3 gen files; resume 1+1 gens: 36 rows per generation 0,1,2; full-length generation (pop 20, K=3, 8 cores): 113.0 s for 120 sims (0.94 s/sim wall, 7.4 s mean sim time); fast suite 49 passed / 2 skipped.
Open: at 6 s durations most candidates "fail" (too few cycles), so the dry-run J carries no meaning; lead defaults (rand1bin, F 0.5, CR 0.7, polish off, maxiter 100, tol 0.01) await Chris.
Review fix (same day): the runner's tracked population now mimics scipy's `_promote_lowest_energy` (best member swapped into slot 0 after the initial evaluation and after every selection); before, gen files/resume diverged from scipy's population from generation 1. New test: last gen file == `res.population` (atol 1e-9) and `res.population_energies` (exact). `member` in evals.csv is scipy's slot, not a lineage (docstring). Fast suite 50 passed / 2 skipped (60 s).

## 2026-11-30 — Analysis pipeline (branch `analysis-pipeline`, from testing 4d98870)
Built: `src/body.py` (18-position D-V -> natural spline -> 95-point rod curvature, ends held/zero, peak |alpha| 6.3, `Worm(95, 0.05)`, drag K via `MaterialParametersFenics`; simple-worm imported lazily, NaN + message without it);
`Params.ablate` (class names and/or cell indices, default empty; clamped dV/dt = dw/dt = 0 and removed from chemical and gap coupling, port of `archive/src/diff_segment.py`);
`analyze_solution.py` (tests baseline, ablation, pacemaker, drive, viscosity; stage 1 network runs and stage 2 body runs in a process pool; one CSV + PNG + traj npz per test, `run_<tests>.json`; never overwrites files, the folder may exist so tests can be run one at a time, each under 10 min with 6 workers).
Checks: default `System.rhs` / `jac` bit-identical to 4d98870 (2 commands x 3 option sets x 2 ICs; scratch check); `DOO_SLOW=1 tests/test_reference.py` 3 passed (AVB -0.2557 pinned); fast suite 59 passed / 2 skipped.
Body acceptance (x4 gen 100, rest, held, K 10): AVB +0.0761, AVA +0.0787 L/s (~50 s per body run, 400 steps).
Run: results/analysis_pipeline_2026-11-30/gen100_x4 (separate invocations, wall 97 + 378 + 204 + 204 + 193 s). Baseline J 1.3230 (DE 1.324).
Open: the body input is rescaled to peak 6.3 whatever its amplitude, so a silent network gives a body speed of no meaning (drive AVB x0.354 zero-ends: -6.25e-05 L/s); no pandas in the env, CSVs via `csv`.

## 2026-12-05 — Steady-state metric, long-duration check, and body kymograms (branch `steady-state-metric`, from testing 8c0f22a)
Brief: `docs/briefs/2026-12-05_steady_state_and_body_kymograms.md`.
Built:
- `src/metrics.py`, `src/score.py`, `configs/score_steady_state.json`: added `phase_drift_cycles` (sliding Hann-window relative phase ptp vs. seg 0), `amp_drift_frac` (first- vs. second-half fundamental p-p drift), and `drift_flag`; added backwards-compatible `ScoreConfig` stability fields (default `stability_weight=0.0`, `enforce_drift_flag=False` preserves 5-term scoring and old `run.json` loading; `metric_hash`/`objective_hash` updated accordingly); added `stability` term and optional `drift_flag` failure guard.
- `src/body.py`, `analyze_solution.py`, `scripts/body_kymograms.py`: captured realized rod curvature `kappa` (`frame.alpha`) and `alpha_in` in `body.body_test()`, added `body.plot_kymogram()`, saved float32 `kappa`/`alpha_in` in `<test>_traj.npz`, and added `scripts/body_kymograms.py` CLI (never overwrites).
- `analyze_solution.py`: added `duration` test (`--long-duration-ms`, default 90 s or 3x `--duration-ms` for dry runs) evaluating 3 `analysis_ms` windows + full post-transient window from one simulation per `(command, ic)`, guarded body test on the final window (rest IC), and `duration.png`.
Checks:
- Fast suite (`python -m pytest -q`): 74 passed, 2 skipped (added `tests/test_stability.py`, expanded `tests/test_body.py` and `tests/test_analyze.py`, updated `tests/test_equivalence.py` to compare `set(a) & set(b)` while asserting `set(b) - set(a)` is the 3 new stability keys since archived `a` includes the dropped `dv_phase_per_segment`).
- Slow reference suite (`DOO_SLOW=1 python -m pytest -q tests/test_reference.py`): 3 passed.
- Canonical AVB control: 30 s / 20 s analysis `pa=-0.253294`, `phase_drift_cycles=0.027848`, `amp_drift_frac=0.002722`, `drift_flag=False`; 30 s / 15 s canonical `pa=-0.255737`, `phase_drift_cycles=0.005393`, `amp_drift_frac=0.001092`, `drift_flag=False`.
- Real `simple-worm` 0.5 s smoke check confirmed `kappa` and `alpha_in` shape `(95, 10)`, finite, `message=""`.
Review fix (same day):
- `run_de.py`: `Runner.__init__` now preserves the existing `evals.csv` header on `--resume` so appending to pre-existing 71-column runs never shifts columns (regression test in `tests/test_de.py`).
- `src/metrics.py`: switched `phase_drift` and `amp_drift` to Hann-weighted 3-parameter linear least squares (`[1, cos, sin]`) to eliminate low-f DC/negative-frequency leakage (0.11 Hz steady wave `detrend="none"` drops from ~0.152 to 0.00012 cycles; `detrend="linear"` stays < 0.03), and split `amp_drift` at temporal midpoint `searchsorted(time, 0.5*(t0+t1))`. Canonical AVB under Hann-WLS: 30 s / 20 s `phase_drift_cycles=0.027781`, `amp_drift_frac=0.002863`; 30 s / 15 s `phase_drift_cycles=0.004991`, `amp_drift_frac=0.000899`.
- `src/score.py`: `enforce_drift_flag=True` with `stability_weight=0.0` now rejects non-finite `phase_drift_cycles` as `undefined:phase_drift` (and missing `phase_drift_cycles` with `ValueError`); clarified `rerun()` mismatch message and updated module docstring.
- `analyze_solution.py`: `duration_windows()` requires `long_duration_ms > config.duration_ms`; unified default to `3 * config.duration_ms` (`is not None` for overrides); `duration.csv` sets `label` to IC label while keeping `window_label` distinct; `duration.png` separates IC markers/offsets (`o` rest, `^` rand, `x` failed) with valid-IC mean for metrics and `ensemble_aggregate` for `J_c`.
- `src/body.py`, `scripts/body_kymograms.py`: validated `plot_kymogram` shapes/non-empty/`dt_s > 0`; upfront validation + `PKG_CONFIG_PATH` warning before `out.mkdir()`; skip `body_test` on silent/latched unless `--force-body`, and include failure reason in title on failed rhythmic runs.
- Tests: `DOO_SLOW=1 pytest -q` -> 81 passed (0 skipped, 0 failed).
Open: `metric_hash` changes for new rows because `stability_window_ms`, `stability_step_ms`, and `drift_limit` enter `METRIC_FIELDS`; older rows still re-score under default `ScoreConfig()` and `rerun(..., force=True)`.

## 2026-12-09 — Ground-up 3-layer loss function (branch `ground-up-loss`, from testing 0c9f7fd)
Brief: `docs/briefs/2026-12-09_ground_up_loss.md`.
Built:
- `src/metrics.py`: added 5 hybrid metrics (`dc_h1`, `pk_asym`, `h2_h1`, `h3_h1` on raw un-detrended 18 individual muscle pairs `muscle_pair_traces()` via joint 7-column Hann-WLS `_hann_wls_harmonics()` + `waveform_shape_metrics()`; `mid_amp_ratio` on 6 segment sums `dv`); added 11 backward-compatible objective fields to `ScoreConfig` / `OBJECTIVE_FIELDS` (`ui_tol`, `wrong_step_weight`, `dc_weight`, `dc_tol`, `dc_cap`, `asym_weight`, `asym_tol`, `mid_amp_weight`, `mid_amp_floor`, `command_aggregate`, `command_min_weight`), `COMMAND_AGGREGATES = ("sum", "bottleneck")`, `ScoreConfig.validate()` alias, and updated `max_valid_objective()` (`METRIC_FIELDS` unchanged).
- `src/score.py`, `run_de.py`, `analyze_solution.py`, `configs/score_ground_up.json`: added 5 columns to `FLOAT_METRICS`, extended `TERMS` to 10 terms, added `ui_tol` hinge in `ui_term`, added `wrong_step_term`, `dc_term`, `asym_term`, `mid_amp_term` with missing-column `ValueError` guards (all returning 0 when weight == 0), added shared `combine_commands(J_by_command, config)` wired into `score.objective`, `run_de.combine`, and `analyze_solution.py` `J_baseline`, and wrote production `configs/score_ground_up.json`. `src/body.py` untouched.
- `tests/test_ground_up_loss.py` (+ schema updates in `tests/test_equivalence.py` and `tests/test_stability.py`): verified fractional-cycle WLS accuracy, DC non-leakage into `pk_asym`, opposite-sign within-segment DC detection, `mid_amp_ratio`, hinges/caps, legacy row/config backward compatibility, `score_ground_up.json` validation, bottleneck aggregation, and bit-for-bit `run_de`/`analyze_solution`/`score.objective` parity.
Checks:
- Fast suite (`/Users/christopheragesen/miniconda3/envs/simple-worm-scripts/bin/python -m pytest -q`): 90 passed, 2 skipped (0 failed, 131.89 s).
Review fix (same day):
- `src/metrics.py`: guarded `_hann_wls_harmonics` for `time.size < 9` (7 nonzero Hann weights) and `rank < 7`; guarded `mid_amp_ratio` with `np.all(np.isfinite(seg_pp))` and `np.max`/`np.min`.
- `src/score.py`: explicit `else: raise ValueError(...)` on unknown `command_aggregate` in `combine_commands()`; guarded `rerun(..., force=False)` against rows missing new `METRIC_COLUMNS`.
- `tests/test_ground_up_loss.py`: strengthened end-to-end parity test on a non-penalty passing 6 s/4 s run (`J < penalty`, `AVA != AVB`, bottleneck != sum); added `n=8`, Nyquist aliasing (`rank < 7`), unknown `command_aggregate`, and `rerun` missing-column tests.
- Full fast suite after review fixes: 91 passed, 2 skipped.
Open: `metric_hash` is unchanged (no new `METRIC_FIELDS`), while `objective_hash` changes for all configs because the 11 new fields enter `OBJECTIVE_FIELDS`; Phase 2 `configs/score_steady_state.json` left untouched and remains backward-compatible via `config_from_dict`.

## 2026-12-19 — Rhythm-gated simple-worm locomotion DE (`locomotion-de`, from `testing` @ `0e4df32`)

Brief: `docs/briefs/2026-12-19_locomotion_de.md`. Built directly on feature branch `locomotion-de` (macOS iCloud Documents rejected `git worktree` mmap).

- `src/locomotion.py`: frozen `LocomotionConfig` (with float coercion, validation, `max_valid_objective`, JSON round-trip), Stage-1 neural gate (`stage1_failure`: rhythm/cycles/alternation/harmonic/drift, `check_unwrap=False` by default), `signed_straightness` (`disp_cmd / path` in `[-1, 1]` preventing straight wrong-way travel from being rewarded), `locomotion_terms` (`speed`, `straight`, `stability` computed independently of `ScoreConfig.stability_weight`), `evaluate_one` (skips `simple-worm` when Stage 1 fails; logs `body_speed_cmd`, unified `body_speed_fwd`, `body_signed_straightness`, `body_wall_time_s`), `combine_commands` (`bottleneck` | `sum`), and `objective`.
- `configs/score_locomotion.json`: combined `ScoreConfig` (smooth ground-up neural settings, `K=3`, `duration=30s`, `analysis=20s`) + `LocomotionConfig` (`v_ref=0.22`, `w_speed=w_straight=w_stability=1.0`, `speed_cap=4.0`, `body_ends='held'`, `body_K=10`, `check_unwrap=False`, `bottleneck`).
- `run_de_body.py`: dedicated vectorized SciPy DE runner sharing `run_de` encoding/bounds/dithering, using `mp.get_context("spawn")` (safe on Linux/Wulver after `dolfin` import), fail-fast `check_simple_worm()`, repeatable `--seed-point <gen.npz[:rank]>` with finite/bounds validation, full `--resume` (`atol=1e-12`), and `run.json["config"]` compatibility with `analyze_solution.load_point`.
- Adversarial review (`reviewer`): verified zero changes to core files (`src/model.py`, `simulate.py`, `metrics.py`, `score.py`, `body.py`, `run_de.py`); fixed `spawn` context (HIGH), float coercion + `score_cfg`-aware validation (MED), `--resume` `atol=1e-12` + `NaN` seed guard (MED), `stage1_failure` column checks, `body_wall_time_s`, and test coverage gaps.
- Checks (`simple-worm-scripts` Python with `PKG_CONFIG_PATH`): `tests/test_locomotion.py` `7 passed` (0 skipped; exact parity with `body.body_test` + real 2-gen `--seed-point` + `--resume` + `analyze_solution.load_point` smoke); combined `test_locomotion + test_de + test_body + test_ground_up_loss`: `33 passed`.

## 2026-12-30 — No-floor UI / DC / peak-asymmetry configs
Removed the zero-score hinges Chris objected to on 29 December by adding `configs/score_ground_up_smooth_nofloor.json` and `configs/score_locomotion_v2_nofloor.json` (`ui_tol`, `dc_tol`, `asym_tol` set to 0). Scoring code still supports the old hinges so historical configs re-score unchanged. Caps, `ui_pa_floor`, `mid_amp_floor`, bands, and `drift_limit` unchanged. Fast suite: `100 passed, 3 skipped`. HPC job not submitted (Wulver SSH auth failed). Commands: `docs/wulver_nofloor_commands.md`.

## 2026-12-30 — Remove scoring ceilings from no-floor configs
Chris asked to remove the UI, DC, stability, and locomotion speed caps. Those fields now accept `null` (no ceiling). The no-floor production configs set all four to null. Historical configs keep the old numeric caps. `max_outside` still requires a finite `ui_cap`. Fast suite: `100 passed, 3 skipped`. Branch: `cursor/remove-loss-caps-d8f4`.

## 2026-12-30 — Fictive uncapped no-floor HPC round chosen first
Chris chose the fictive search and said it goes first. Commands in `docs/wulver_nofloor_commands.md` now submit `results/de_groundup_smooth_nofloor_x10_pop100_2026-12-30` with `configs/score_ground_up_smooth_nofloor.json`. Config load check passed. Wulver SSH still fails noninteractive auth, so no job was submitted.

## 2026-12-30 — Chris submitted the fictive Wulver runs
Chris reported that he sent the runs and will bring them back before merging, so the new fictive result can be compared with Phase 3c. PR #7 stays open. This machine still cannot query the Wulver queue.
