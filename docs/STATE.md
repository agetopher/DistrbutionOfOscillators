# State (2026-12-15)

## Current object
**Testing DE exploration strength (`pop 100`, dithered mutation `0.5,1.0`) on `×10` and `×15` boxes on Wulver**, after proving Phase 3b `×4` (`pop 20`, fixed `mutation = 0.5`) got trapped in a local minimum (`J = 1.4038` vs. Phase 3 `×4` strictly inside the box at `J_smooth = 1.3497`). Real-time (1× speed, 10 fps) 90 s videos of `×10` gen 1000 rendered for Chris's collaborator update email during finals week.

## In flight (Wulver, submitted 2026-12-15 ~06:40)
- `results/de_groundup_smooth_x10_pop100_2026-12-15`: `--box 10 --pop 100 --mutation 0.5,1.0 --maxiter 300 --tol 0` (`configs/score_ground_up_smooth.json`, 40 cores, 24 h walltime, ~12–14 h est.).
- `results/de_groundup_smooth_x15_pop100_2026-12-15`: `--box 15 --pop 100 --mutation 0.5,1.0 --maxiter 300 --tol 0` (`configs/score_ground_up_smooth.json`, 40 cores, 24 h walltime, ~12–14 h est.).
- `testing` = `35a052b` + this commit (`run_de.py` dithering support, tests, Wulver commands, STATE/HANDOFF; local only, not pushed).

## Last results (each with tested scope)
- **Phase 3b 1,000-gen runs (`3` Wulver jobs, `83,266` steady candidates; `93,435` combined with Phase 2):**
  - `×10` seeds 0 & 1 (`pop 40`, fixed `F = 0.5`) converged to the same basin (`J = 1.1837 / 1.1839`, `< 0.5%` on all 7 params, `P/A = +0.177 / −0.141`), **not** provably global; `0 / 93,435` explored steady candidates achieved `AVB > +0.30` and `AVA < −0.30`.
  - **Local-minimum proof on `×4`:** Phase 3 `×4` (`G_syni 0.200, tau_w 1569`) is strictly inside `×4` and scores `J_smooth = 1.3497`, beating Phase 3b `×4` gen 1000 (`J = 1.4038`, `pop 20`).
  - **90 s `duration` check:** `×4` gen 1000 passed (`0/24` fails, steady all 90 s); `×10` gen 1000 AVA steady (`0/12` fails), **AVB collapsed at `t ≈ 35 s`** on all 3 ICs (`tau_w = 2333 ms` transient exploit past 30 s).
- **Real-time 90 s movies (`results/movies_2026-12-10_phase3b_1000gen/`, `10 fps`, `K = 10`):** `x10_g1000_90s_realtime_AVB_AVA_{zero,held}.mp4` (`710 KB` / `842 KB`) rendered for email sharing.
- **DE upgrade (`run_de.py`):** added backward-compatible `parse_mutation` supporting SciPy dithering (`--mutation 0.5,1.0`); `tests/test_de.py` 5 passed (including `--box 15` + dithering).

## Next (ordered)
1. Sync `x10_pop100` and `x15_pop100` when Wulver jobs finish (`docs/wulver_ground_up_commands.md` Phase 3c), check whether larger pop + dithering + `×15` escapes the `1.1837` basin or `|P/A| ≈ 0.25` ceiling, and **run 90 s `duration` immediately** (`×15` allows `tau_w` up to `6000 ms`).
2. After finals + collaborator feedback, unlock the first biological mechanism in `src/model.py` (decoupled gap junctions & motifs vs. proprioception vs. smooth `drive_gradient`) using the upgraded `pop 100` + dithered DE and a slow-`tau_w` transient guard.
3. **[For Vault — Winter Break]** Signal-processing & slender-body mechanics study plan (`docs/HANDOFF.md` `2026-12-08 11:00`).

## Decisions waiting for Chris
- After `x10_pop100` & `x15_pop100` land (and collaborator email replies): which biological mechanism to unlock next (`G_gap` motifs vs. proprioception vs. `drive_gradient`) and how to guard against `tau_w > 2 s` transients.

## Caveats to remember
- `src/body.py` returns `+ = commanded direction`; always convert AVA sign so `+ = forward (head-first)` and `− = backward (tail-first)` in summaries/plots/movies.
- Always run 90 s `duration` on finalists — especially on `×15` (`tau_w` up to `6000 ms`).
- DE cannot prove global optimality; report multi-seed agreement and candidate counts honestly as empirical exploration.
