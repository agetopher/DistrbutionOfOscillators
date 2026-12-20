# State (2026-12-20)

## Current object
**`locomotion-de` merged into `testing` (`00ec2ed`), Wulver `simple-worm-scripts` smoke test PASSED, and our first 40-core `simple-worm`-in-the-loop locomotion DE jobs are running on Wulver!** Directly tests whether optimizing crawling velocity, signed straightness, stability, and physiological frequency (`f_max_hz = 1.0 Hz, w_freq = 2.0`) beats our fictive 3-layer proxy over the same 7 homogeneous parameters.

## In flight (Wulver, submitted 2026-12-20 ~08:10, conda env `simple-worm-scripts`)
- `results/de_loco_x10_pop40_2026-12-20`: `--box 10 --pop 40 --mutation 0.5,1.0 --maxiter 150 --tol 0` (`configs/score_locomotion.json`, 40 cores, `2000M`/core, 24 h), multi-seeded with 4 diverse 90 s-steady points (`P3c ×10 pop 100`, `P3c ×15 pop 100`, `P3b ×4 g1000`, `P3 ×10`) + Default + 35 LHS.
- `results/de_loco_x10_pop40_cold_2026-12-20`: cold-start `--box 10 --pop 40 --mutation 0.5,1.0 --maxiter 150 --tol 0 --seed 1` (zero fictive seeds, parallel control).
- `testing` = `00ec2ed` (merge `locomotion-de`) + this log commit (local only, not pushed).

## Last results (each with tested scope)
- **Wulver `simple-worm-scripts` smoke check (2026-12-20):** `scripts/wulver_de_body.sh` (node-local `$DIJITSO_CACHE_DIR`, pre-warmed `Worm(95, 0.05)`, `mp.get_context("spawn")`, `PKG_CONFIG_PATH`) passed 1-gen `pop 5` smoke run cleanly on Wulver.
- **Post-merge `testing` @ `00ec2ed`:** `tests/test_locomotion.py` `7 passed` (0 skipped, real `simple-worm` parity + `--seed-point` + `--resume` + `analyze_solution.load_point`); core files (`src/model.py`, `simulate.py`, `metrics.py`, `score.py`, `body.py`, `run_de.py`) untouched.
- **7-param homogeneous fictive milestone (CLOSED `0e4df32`):** `0 / 125,829` steady candidates across `×4`/`×10`/`×15` achieved `AVB > +0.30` & `AVA < −0.30`; best steady 90 s homogeneous fictive crawler `P3c ×10 pop 100` g300 (`+0.030/−0.039` held, `+0.062/−0.100` zero at `70–90 s`).
- **Living NotebookLM overview:** `docs/overview/2026-12-17_DoO_Project_Overview.pdf` (`v1.1`).

## Next (ordered)
1. Sync `de_loco_x10_pop40_2026-12-20` and `de_loco_x10_pop40_cold_2026-12-20` when Wulver jobs finish (`docs/wulver_locomotion_commands.md`), inspect convergence, body speeds/straightness/frequencies, 90 s `duration` stability, and render real-time movies of the best crawlers.
2. Compare direct locomotion DE vs. fictive DE in 7D; if 7 homogeneous parameters remain speed/span-limited even under direct `simple-worm` optimization, advance to **Phase 4** (unlock decoupled gap junctions/motifs, proprioception, or `drive_gradient`).
3. **[For Vault — Winter Break]** Signal-processing & slender-body mechanics study plan (`docs/HANDOFF.md` `2026-12-08 11:00`).

## Decisions waiting for Chris
- After the Wulver locomotion-DE runs land: evaluate whether to resume/tune locomotion DE (e.g. `w_speed` vs `w_straight`) or unlock the first Phase 4 biological mechanism (`G_gap` motifs vs. proprioception vs. `drive_gradient`).

## Caveats to remember
- `src/body.py` returns `+ = commanded direction`; `src/locomotion.py` logs both `body_speed_cmd` and unified `body_speed_fwd` (`+ fwd / − bwd`).
- Always run 90 s `duration` on locomotion-DE finalists (check `unwrap_flag=True` winners directly via `locomotion.evaluate_one` / `body_kymograms.py --force-body` since `analyze_solution.py` enforces `unwrap_flag`).
