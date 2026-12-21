# State (2026-12-21)

## Current object
**First 40-core `simple-worm` locomotion DE runs (v1) analyzed (`19,012` body runs, confirming the 7-param homogeneous ceiling + exposing a dorsal-twitch cheat); v2 reweighted locomotion objective (`w_speed=3.0, w_straight=1.0, w_asym=2.0`) built, tested, and submitted cold-start on Wulver.** Staying on the 7-parameter model to map its true un-exploited locomotion ceiling and loss-landscape geometry before adding Phase 4 mechanisms.

## In flight (Wulver, submitted 2026-12-21 ~07:27, conda env `simple-worm-scripts`)
- `results/de_loco_v2_x10_pop40_cold_2026-12-21`: cold-start `--box 10 --pop 40 --mutation 0.5,1.0 --maxiter 150 --tol 0 --seed 2` (`configs/score_locomotion_v2.json`, 40 cores, `2000M`/core, 24 h).
- `testing` = v2 locomotion commit (this update, local only, not pushed).

## Last results (each with tested scope)
- **Wulver v1 locomotion DE (`results/de_loco_x10_pop40_2026-12-20` seeded & `..._cold_2026-12-20` cold, `150` gens, `72,480` ODEs, `19,012` `simple-worm` runs, `ends="held"`, `K=10`, `+ fwd / − bwd`):**
  - Confirmed the 7-param homogeneous ceiling directly in `simple-worm`: `0 / 1,589` all-6-passing candidates reached `AVB > +0.25` & `AVA < −0.25` (cumulative `0 / 127,418` across fictive + locomotion); fastest simultaneous bidirectional speed topped out at `0.0317 L/s` (`min(v_AVB, −v_AVA)`), while single-direction AVA hit `−0.136 L/s` (`s = +0.62`, `0.47 Hz`) via a 6-segment intra-segment muscle ratchet (`fast_ava`, `g107 m2`).
  - Exposed three regimes (`results/movies_2026-12-20_loco/` real-time 20 s MP4s + kymograms + 90 s checks): (1) **dorsal-twitch cheat** `seeded g134 m3` (`J = 2.139`, `cold g130 m35` `J = 2.419`, `asym = 0.75`, inching straight `+0.037 / −0.013 L/s`), (2) **`smooth_bidir`** `g103 m30` (`J = 2.369`, `asym = 0.05–0.11`, rest `+0.059 / −0.048 L/s`, 90 s steady `AVB P/A → +0.269`), (3) **`fast_ava`** `g107 m2` (`J = 2.344`, `−0.136 L/s` AVA, stalled `+0.014 L/s` AVB).
  - Frequency gate (`f_max_hz = 1.0 Hz, w_freq = 2.0`) completely eliminated high-frequency thrashing (all survivors `0.29–0.50 Hz`, saving `74%` of body compute).
- **Locomotion v2 reweight (`configs/score_locomotion_v2.json`, `src/locomotion.py`):** added backward-compatible `w_asym` (`default 0.0`) + `asym_tol = 0.08`, set `w_speed = 3.0, w_straight = 1.0, w_asym = 2.0`. Re-scoring all `1,589` v1 passing candidates dropped both twitch cheats from `#1` → `#302/#307`, putting clean symmetric waves across the entire top 10 (`fast_ava #1`, `smooth_bidir #3`). Full `pytest -q`: **100 passed, 2 skipped** (including real `simple-worm` parity & DE+resume).

## Next (ordered)
1. Sync `results/de_loco_v2_x10_pop40_cold_2026-12-21` when Wulver finishes (`docs/wulver_locomotion_commands.md`), inspect convergence, top crawlers, 90 s stability, and movies.
2. Explore 7D loss-landscape structure across loss functions (fictive vs. v1 vs. v2 locomotion) via parallel finite-difference gradients / local Hessians / basin bridges on our existing solver, while Chris reads up on gradient-based methods for the 7-param model.
3. **[For Vault — Winter Break]** Signal-processing & slender-body mechanics study plan (`docs/HANDOFF.md` `2026-12-08 11:00`).

## Decisions waiting for Chris
- After the v2 cold-start run lands: decide whether to map the 7D loss landscape (bridges + finite-diff L-BFGS-B / Hessian curvature) across our discovered basins or move to Phase 4 biological mechanisms (`G_gap` motifs, proprioception, `drive_gradient`).

## Caveats to remember
- `src/body.py` returns `+ = commanded direction`; `src/locomotion.py` logs both `body_speed_cmd` and unified `body_speed_fwd` (`+ fwd / − bwd`).
- Always run 90 s `duration` on locomotion-DE finalists (check `unwrap_flag=True` winners directly via `locomotion.evaluate_one` / `body_kymograms.py --force-body` since `analyze_solution.py` enforces `unwrap_flag`).
- Automated `reviewer` subagent hit quota (429) on the v2 diff; lead audited diff and backward-compatibility directly (all 100 fast/locomotion tests pass).
