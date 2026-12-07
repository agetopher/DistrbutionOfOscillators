# State (2026-12-07)

## Current object
Post-12/01 collaborator direction: Phase 1 (converging default-weight `×4` and `×10` runs) is done and `steady-state-metric` is merged into `testing`. Now in **Phase 2**: run 300-gen `×4` and `×10` DE experiments on Wulver using default weights + the new steady-state cost term (`configs/score_steady_state.json`, 30 s window in DE; 90 s `duration` + `simple-worm` body kymograms locally on finalists). Spatial heterogeneity remains on hold.

## In flight
- **Wulver Phase 2 (Chris submitting now, `docs/wulver_steady_state_commands.md`):** 300-gen `×4` (pop 20, `results/de_steady_x4_2026-12-07`, ~4.2 h) and `×10` (pop 40, `results/de_steady_x10_2026-12-07`, ~8 h) with `configs/score_steady_state.json`.
- `testing` = `f811448` (`steady-state-metric` merged cleanly from `4d499f2`, 12/01–12/07 docs/decks committed at `c8992a2`) + today's close commit. Local only, not pushed.
- Older worktrees still present (removable when convenient): `steady-state-metric` (merged), `analysis-pipeline` (merged), `core-rewrite`, `de-runner`, `meeting-followups`, `hpc` (prunable).

## Last results (each with tested scope)
- **Phase 1 converged (`results/phase1_converged_2026-12-07/`, Mac, 30 s + 90 s, 3 starts, K = 10 held/zero):**
  - `×4 gen 900` (`de_2026-11-04`, pop 20, `J 1.042 → 0.746`, flat from ~gen 780): crawls `+0.059 / +0.052 L/s` (AVB held/zero) and `+0.065 / +0.059 L/s` (AVA) at `10–30 s`; at `70–90 s` AVB reaches **`+0.083 / +0.075 L/s`** (straightness `0.70 / 0.74`, fastest/straightest forward crawl yet). Caveat: AVA hits `unwrap_flag` on all 3 starts at `40–90 s` (already flagged in `10–30 s` by `drift_flag`).
  - `×10 gen 731` (`de_box10_2026-11-06`, pop 40, converged `std/mean 0.0094`, `J 1.770 → 1.480`): trapped in slow-bursting basin (AVB 3 bursts/20 s, ~7.3 s period, FFT cheats via 3rd harmonic `0.41 Hz`, backs up `−0.018 / −0.025 L/s`, `phase_drift = NaN` → rejected by steady-state metric); AVA barely moves (`+0.006 L/s`), drifts `2.12` cycles over `10–90 s`, reverses at `70–90 s`.
- **Merged `steady-state-metric` (`f811448`):** Hann-WLS `phase_drift_cycles` + `amp_drift_frac` + `drift_flag` (`0.5` cycles), `configs/score_steady_state.json`, legacy `evals.csv` resume protection, 90 s `duration` test in `analyze_solution.py`, realized rod curvature $\kappa(u,t)$ (`frame.alpha`, `r = +0.999`) + `scripts/body_kymograms.py`. Tests: `81 passed` (`DOO_SLOW=1` on branch), `42 passed` post-merge on `testing`.
- **`simple-worm` body kymograms (`results/body_kymograms_2026-12-05/`, `results/phase1_converged_2026-12-07/kymograms_held/`):** realized rod curvature $\kappa(u,t)$ closely tracks prescribed $\alpha(u,t)$ at $K = 10$.

## Next (ordered)
1. Chris rsyncs both Phase 2 runs (`de_steady_x4_2026-12-07`, `de_steady_x10_2026-12-07`) when done; verify `run.json` steady-state settings and plot convergence.
2. Run `analyze_solution.py --tests baseline,duration --body held,zero` (30 s + 90 s) and `scripts/body_kymograms.py` on both Phase 2 bests.
3. Compare `×4` vs `×10` steady-state solutions (crawling speed, straightness, 90 s stability, start robustness) against Phase 1 (`×4 gen 900`, `×10 gen 731`), then decide whether to extend the winner or adjust the score/model.

## Decisions waiting for Chris
1. Whether to clean up merged/old worktrees and older untracked files (`CLAUDE.md`, Oct notes, `docs/model/`, two archive scripts).
2. After Phase 2: extend the better steady-state run, keep vs. adjust `stability_weight`/`drift_limit`, mean vs. worst over starts, 6-segment harmonic aliasing / span band, viscosity (absolute drag vs. K), rod time unit (assumed 1 s), muscle activation filter.

## Caveats to remember
- Fictive J is not crawling quality; always body-test and run the 90 s `duration` check.
- Rerunning pre-2026-12-05 rows with `score.rerun()` requires `force=True` due to new `METRIC_FIELDS`.
- Known blind spots of the 30 s stability metric: global synchronous chirp and symmetric amplitude swelling (caught by the 90 s check and `cycle_cv`).
- Chris prefers slow, plain-language walkthroughs with one clear figure at a time.
