# State (2026-12-07)

## Current object
Post-12/01 collaborator direction: Phase 1 (converging both default-weight DE runs) is complete. Next is **Phase 2**: merge `steady-state-metric` into `testing`, sync to Wulver, and run 300-gen `×4` and `×10` DE experiments with default weights + the new steady-state cost term (`configs/score_steady_state.json`, 30 s window in DE; 90 s `duration` + `simple-worm` kymogram checks on finalists). Spatial heterogeneity remains on hold.

## In flight
- No Wulver jobs running; Phase 1 resumes finished and synced (`results/de_2026-11-04` gen 900; `results/de_box10_2026-11-06` gen 731).
- `steady-state-metric` @ `4d499f2` (from `testing` `8c0f22a`, reviewed & tested: `DOO_SLOW=1 pytest` 81 passed; awaiting Chris's OK to merge into `testing` and sync to Wulver for Phase 2).
- `testing` = `8c0f22a` (not pushed). Uncommitted on `testing`: 12/01–12/07 `docs/HANDOFF.md`, `docs/STATE.md`, `docs/briefs/2026-12-05_steady_state_and_body_kymograms.md`, `docs/wulver_steady_state_commands.md`, `docs/analysis/2026-12-01_gen100_indepth/`, 11/10 & 12/01 decks.
- Older worktrees still present: `analysis-pipeline` (merged), `core-rewrite`, `de-runner`, `meeting-followups`, `hpc` (prunable), plus `steady-state-metric`.

## Last results (each with tested scope)
- **Phase 1 converged (`results/phase1_converged_2026-12-07/`, Mac, 30 s + 90 s, 3 starts, K = 10 held/zero):**
  - `×4 gen 900` (`de_2026-11-04`, pop 20, `J 1.042 → 0.746`, flat from ~gen 780): crawls `+0.059 / +0.052 L/s` (AVB held/zero) and `+0.065 / +0.059 L/s` (AVA) at `10–30 s`; at `70–90 s` AVB improves to **`+0.083 / +0.075 L/s`** (straightness `0.70 / 0.74`, our best forward crawl yet). Caveat: AVA drifts into `unwrap_flag` on all 3 starts at `40–90 s` (and all 3 already fail `drift_flag` at `10–30 s`); `AVB rand2` hits `unwrap_flag` at `10–30 s` on Mac.
  - `×10 gen 731` (`de_box10_2026-11-06`, pop 40, converged `std/mean 0.0094`, `J 1.770 → 1.480`): trapped in slow-bursting dead end (AVB 3 bursts/20 s, ~7.3 s period, FFT cheats via 3rd harmonic `0.41 Hz`, backs up `−0.018 / −0.025 L/s`, `phase_drift = NaN` → rejected by steady-state metric); AVA barely moves (`+0.006 L/s`), drifts (`2.12` cycles over `10–90 s`), reverses at `70–90 s`.
- Steady-state metric (`steady-state-metric` @ `4d499f2`, 81/81 tests): Hann-WLS `phase_drift_cycles` + `amp_drift_frac` + `drift_flag` (`0.5` cycles) separates locked waves (canonical AVB `0.028 / 0.003`) from drifting/bursting ones (`×4 gen 300`, `×4 gen 900 AVA`, `×10 gen 731`, `even ×10 gen 500`).
- `simple-worm` body kymograms (`results/body_kymograms_2026-12-05/`, `results/phase1_converged_2026-12-07/kymograms_held/`): realized rod curvature $\kappa(u,t)$ closely tracks prescribed $\alpha(u,t)$ at $K = 10$.

## Next (ordered)
1. Chris approves merging `steady-state-metric` (`4d499f2`) into `testing` (and committing 12/01–12/07 docs if desired).
2. Sync `testing` to Wulver and submit Phase 2: 300-gen `×4` and `×10` DE runs with `configs/score_steady_state.json` (`docs/wulver_steady_state_commands.md` §Phase 2).
3. Sync Phase 2 results back; evaluate top candidates with 90 s `duration` check and `simple-worm` body kymograms.

## Decisions waiting for Chris
1. Merge `steady-state-metric` (`4d499f2`) into `testing` now so we can sync and launch Phase 2?
2. Commit the uncommitted 12/01–12/07 docs/analysis/decks (and older untracked files) on `testing`?
3. Still open for later rounds: mean vs. worst over starts, 6-segment harmonic aliasing / span band, viscosity (absolute drag vs. K), rod time unit (assumed 1 s), muscle activation filter.

## Caveats to remember
- Fictive J is not crawling quality; always body-test and run the 90 s `duration` check.
- Wider `×10` box without steady-state scoring got trapped in a slow-bursting harmonic cheat (`J 1.48` vs `×4`'s `0.75`); watch whether steady-state scoring + `×10` avoids that basin in Phase 2.
- Rerunning pre-2026-12-05 rows with `score.rerun()` requires `force=True` due to new `METRIC_FIELDS`.
- Chris prefers slow, plain-language walkthroughs with one clear figure at a time.
