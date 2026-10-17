# DEV_LOG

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
