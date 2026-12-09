# State (2026-12-09)

## Current object
**Phase 3 ground-up 3-layer DE completed** (`de_groundup_x4_2026-12-09` & `de_groundup_x10_2026-12-09`, 300 gens): eliminated all Phase 2 waveform/DC/aliasing defects, achieved **0/48 failures over 90 s**, and produced our **first steady-state bidirectional crawler** (`×10` `70–90 s`, `ends="zero"`: **`+0.100 L/s` fwd / `−0.088 L/s` bwd**). Caught a clean loophole (`ui_pa_floor = 0.20` cliff pinning both runs at `|P/A| = 0.199`), fixed it with cliff-free `ui_gate = "smooth"` (`ui_pa_floor = 0.45`), merged into `testing` (`cdc1c7f`), and prepped **Phase 3b** Wulver runs.

## In flight
- **Phase 3b Wulver launch (`2026-12-09`):** Chris syncing `testing` (`cdc1c7f`) and launching `de_groundup_smooth_x4_2026-12-09` (pop 20, 300 gens) and `de_groundup_smooth_x10_2026-12-09` (pop 40, 300 gens) with `configs/score_ground_up_smooth.json`.
- `testing` = `cdc1c7f` (merge `smooth-ui`) + Phase 3 handoff commit (local only, not pushed).
- Older worktrees still present (removable): `ground-up-loss` (merged), `steady-state-metric` (merged), `analysis-pipeline` (merged), `core-rewrite`, `de-runner`, `meeting-followups`, `hpc` (prunable).

## Last results (each with tested scope)
- **Phase 3 ground-up 3-layer DE (`results/phase3_groundup_2026-12-09/`, Mac, 30 s + 90 s, 3 starts × 2 commands, `K = 10` held/zero, velocities `+ = fwd / − = bwd`):**
  - **`×10` gen 300** (`J = 1.207`, med `1.262`, `40/40` fin, `0/24` 90 s failures, `phase_drift = 0.032/0.029` over 80 s and `0.0001` at `70–90 s`): super-clean symmetric waves (`dc 0.069/0.096`, `pk_asym 0.060/0.082`, `H2/H1 0.13/0.15`, `mid_amp 0.94/0.92`). At `70–90 s`: **AVB `+0.068` held (`0.38`) / `+0.100 L/s` zero (`0.62`)**; **AVA `+0.016` held / `−0.088 L/s` zero (`0.44`)** — first 90 s steady bidirectional crawl!
  - **`×4` gen 300** (`J = 1.245`, med `1.246`, `20/20` fin, `std/mean 0.0003`, `0/24` 90 s failures, same basin as `×10`): clean waves (`dc 0.068/0.088`, `pk_asym 0.050/0.066`, `H2/H1 0.12/0.15`). At `70–90 s`: **AVB `+0.072` held (`0.35`) / `+0.114 L/s` zero (`0.58`)**; AVA `+0.053` held / `+0.010` zero.
  - **Loophole caught & fixed (`smooth-ui` @ `c95408d`, merged `cdc1c7f`, `40 passed`, `reviewer` audited):** discontinuous `ui_gate = "abs_pa_floor"` (`0.20`) pinned both runs at `|P/A| = 0.199` (crossing to `0.204` jumped `J_c` `+0.338` from `0.850 → 1.131`). New `ui_gate = "smooth"` (`std(steps) / max(|sum(steps)|, 0.45)`) is cliff-free everywhere (`0.850 → 0.792` downhill) and matches exact `UI` across both target bands (`AVA [-0.90, -0.45]`, `AVB [0.60, 0.95]`).

## Next (ordered)
1. Sync `testing` (`cdc1c7f`) to Wulver and submit both 300-gen Phase 3b runs (`docs/wulver_ground_up_commands.md`).
2. Once finished, sync Phase 3b results back and validate with 90 s `duration` + `AVB | AVA` body kymograms (`+ fwd / − bwd`).
3. **[For Vault — Winter Break]** Signal-processing & slender-body mechanics study plan (`docs/HANDOFF.md` `2026-12-08 11:00`).

## Decisions waiting for Chris
- None before Phase 3b finishes.

## Caveats to remember
- `src/body.py` still returns `SIGN[command] * disp / T` (`+` = commanded direction); always present `+ = forward (head-first)` and `− = backward (tail-first)` in summaries and plots.
- In Phase 3, tiny boundary steps (`−0.035` head in AVB, `+0.028` tail in AVA) hurt `ends="held"` more than `ends="zero"`; watch both endings in Phase 3b once `P/A` grows into `[0.60, 0.95]` / `[-0.90, -0.45]`.
