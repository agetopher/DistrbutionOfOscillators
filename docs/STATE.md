# State (2026-12-09)

## Current object
Built, adversarially reviewed, calibrated, and merged the **ground-up 3-layer loss function** (`ground-up-loss` @ `bdf5803` merged into `testing` @ `14bbbd2`) with `configs/score_ground_up.json`. Ready to sync to Wulver and launch **Phase 3**: fresh 300-generation homogeneous `×4` (pop 20) and `×10` (pop 40) DE runs (`docs/wulver_ground_up_commands.md`).

## In flight
- **Phase 3 Wulver launch (`2026-12-09`):** Chris syncing `testing` (`14bbbd2`) to Wulver and submitting `results/de_groundup_x4_2026-12-09` (pop 20, 300 gens) and `results/de_groundup_x10_2026-12-09` (pop 40, 300 gens) using `configs/score_ground_up.json`.
- `testing` = `14bbbd2` (merge `ground-up-loss`) + brief/guide/handoff commit (local only, not pushed).
- `src/body.py` intentionally unchanged (sign convention `+ = forward, − = backward` applied in summaries/plots to keep existing CSVs compatible).
- Older worktrees still present (removable): `ground-up-loss` (merged), `steady-state-metric` (merged), `analysis-pipeline` (merged), `core-rewrite`, `de-runner`, `meeting-followups`, `hpc` (prunable).

## Last results (each with tested scope)
- **Ground-up 3-layer loss build & verification (`ground-up-loss` @ `bdf5803`, merged `14bbbd2`, Mac):**
  - Hybrid metrics: 6-segment `P/A`, `UI`, wrong-sign step, `R²`, `mid_amp_ratio`, `phase_drift`, `amp_drift`; 18-muscle-pair joint 7-column Hann-WLS `dc_h1`, `h2_h1`, `h3_h1` (raw, un-detrended) + zero-mean `pk_asym`.
  - Layer 2 (`configs/score_ground_up.json`): scaled `P/A` (`[+0.60, +0.95]` / `[-0.90, -0.45]`, `w=1.5`), `UI > 0.08` active for `|P/A| >= 0.20` (`w=3.0`), wrong-sign step (`w=3.0`), `dc/H1 > 0.05` (`w=2.0`, cap `2.0`), `pk_asym > 0.08` (`w=2.0`), `mid_amp < 0.25` (`w=2.0`), `freq` (`0.5`), `dv_phase` (`1.0`), `linearity` (`0.5`), `stability` (`1.0`).
  - Layer 3: `mean` over $K=3$ starts; `bottleneck` (`max(J_AVB, J_AVA) + 0.5 * min`) shared across `score.objective`, `run_de.py`, and `analyze_solution.py`.
  - Adversarial review (`reviewer`): 0 CRITICAL/HIGH; 5 MEDIUM/LOW hardening fixes landed in `bdf5803`. Full `DOO_SLOW=1 pytest`: **`93 passed, 0 failed`**.
  - **5-point calibration (`configs/score_ground_up.json`, rest start, 30 s):** `P2 ×4 steady` `1.722` (caught on `UI=0.264→0.55` tail jump), `P1 ×4 gen 100` `2.478` (balanced crawler beats Default), `Default` `3.584`, `P2 ×10 steady` **`5.927`** (dethroned from `0.731` to worse than Default via `dc=2.09→4.00` cap, `asym=0.42→0.68`, `pa=0.76`), `P1 ×4 gen 900` `1500.0` (gated by `drift_flag`).

## Next (ordered)
1. Sync `testing` to Wulver and submit both 300-gen Phase 3 runs (`docs/wulver_ground_up_commands.md`).
2. Once finished, sync results back and validate finalists with 90 s `duration` + `AVB | AVA` realized body curvature kymograms + `+ fwd / − bwd` velocity & straightness.
3. **[For Vault — Winter Break]** Signal-processing & slender-body mechanics study plan (`docs/HANDOFF.md` `2026-12-08 11:00`).

## Decisions waiting for Chris
- None before Phase 3 finishes; optional housekeeping later to prune merged worktrees.

## Caveats to remember
- `src/body.py` still returns `SIGN[command] * disp / T` (`+` = commanded direction); always present `+ = forward (head-first)` and `− = backward (tail-first)` in summaries and plots.
- `score.rerun(..., force=False)` now rejects pre-2026-12-09 rows missing the 5 new metric columns (`force=True` re-simulates cleanly).
- Always check 90 s `duration`, `AVB | AVA` body kymograms, and straightness.
