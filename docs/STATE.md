# State (2026-12-07)

## Current object
Post-12/01 collaborator direction: Phase 1 (default-weight convergence) and Phase 2 (300-gen steady-state `×4` and `×10` comparison) are both complete. Steady-state scoring solved 90 s temporal stability and start-independence cleanly (`×10` hit a clockwork-steady `P/A = +1.46` forward wave), leaving **two clear next hurdles**: (1) sharp waveform harmonics (`|H2|/|H1| = 0.66, |H3|/|H1| = 0.48`) aliasing backwards across 6 segments in `simple-worm`, and (2) short steady AVA spans (`−0.15` to `−0.19`). Spatial heterogeneity still on hold.

## In flight
- **Wulver Phase 2 (+300 gen resume, gen 300 → 600):** Chris extending `results/de_steady_x4_2026-12-07` (pop 20) and `results/de_steady_x10_2026-12-07` (pop 40) to gen 600.
- `testing` = `de465d7` (`steady-state-metric` merged at `f811448`) + Phase 2 handoff commit. Local only, not pushed.
- Older worktrees still present (removable): `steady-state-metric` (merged), `analysis-pipeline` (merged), `core-rewrite`, `de-runner`, `meeting-followups`, `hpc` (prunable).

## Last results (each with tested scope)
- **Phase 2 steady-state DE (`results/phase2_steady_2026-12-07/`, Mac, 30 s + 90 s, 3 starts × 2 commands, K = 10 held/zero):**
  - **`×10` steady gen 300** (`J = 0.731`, med `0.752`, `40/40` finite, broke out at gen ~155): **0/24 window failures over 90 s**. AVB hits every fictive worm target (`P/A +1.456`, `R² 0.999993`, `UI 0.0013`, `0.268 Hz`, `phase_drift 0.005` over 80 s), yet backs up (`−0.0365 / −0.0345 L/s`) because sharp pulses (`|H2|/|H1| = 0.66, |H3|/|H1| = 0.48`) alias backwards across 6 segments; **pure fundamental (`H1`) crawls straight forward (`+0.0270 L/s`, straightness `0.984`)**, 0.5 s low-pass stalls at `−0.0020`. AVA is clockwork-steady (`phase_drift 0.003` over 80 s) but short (`P/A −0.149`, speed `−0.006 L/s`).
  - **`×4` steady gen 300** (`J = 1.503`, med `1.539`, `20/20` finite): **0/24 window failures over 90 s**. AVB (`P/A +0.548`, `0.563 Hz`) puts `+0.395` cycles in the final step (tail wags antiphase → `−0.012 L/s`); AVA short (`P/A −0.188`, `−0.004 L/s`).
- **Phase 1 converged (`results/phase1_converged_2026-12-07/`):** `×4 gen 900` (`J = 0.746`) gave our fastest forward crawl (`+0.083 L/s` at `70–90 s`, straight `0.70`), but AVA breaks after 30 s (`unwrap_flag` on all 3 starts); `×10 gen 731` (`J = 1.480`) converged into a slow-bursting dead end that Phase 2's steady-state metric automatically rejected.

## Next (ordered)
1. Chris decides how to address the 6-segment harmonic aliasing (waveform/harmonic cost term in DE, biological muscle-activation low-pass filter in `body.py`, lower `P/A` band, or locomotion-in-the-loop DE).
2. Decide whether to also check/fix why steady AVA stayed short (`−0.15` in `×10` steady) or extend `×10` steady past gen 300.
3. Run the next targeted DE iteration on Wulver and validate finalists with 90 s `duration` + `simple-worm` kymograms.

## Decisions waiting for Chris
1. **Harmonic aliasing fix (main decision):** (a) add a waveform/harmonic-distortion cost term to DE, (b) add a biological muscle calcium low-pass filter to `body.py` (open since 11/03), (c) lower the 6-segment `P/A` band (`< ~1.25`), or (d) move to locomotion-based DE (`simple-worm` on Wulver)?
2. **AVA span:** extend `de_steady_x10_2026-12-07` (where `J_AVA = 0.634` is 87% of `J`) or test with the waveform fix first?
3. **Housekeeping:** clean up merged/old worktrees; commit today's `HANDOFF.md`/`STATE.md` update when closing.

## Caveats to remember
- Steady-state scoring solved temporal drift completely, but a mathematically perfect fictive wave (`R² 0.99999, UI 0.0013, P/A +1.46`) still backs up in raw 6-segment `simple-worm` if the muscle pulse is sharp (`|H2|/|H1| = 0.66`).
- Always check both 90 s `duration` stability and `simple-worm` body kymograms.
- Chris prefers slow, plain-language walkthroughs with one clear figure at a time.
