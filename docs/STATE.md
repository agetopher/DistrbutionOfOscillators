# State (2026-12-15)

## Current object
**7-parameter homogeneous ceiling confirmed at 1,000 generations (`0 / 93,435` steady candidates) and `×10` gen-1000 movies complete.** Independent `×10` seeds converged to the exact same optimum (`< 0.5%` on all 7 params, `J = 1.1837 / 1.1839`), capped at `P/A = +0.177 / −0.141`. Our 90 s `duration` check caught a key safeguard: `×10` (`tau_w = 2333 ms`) exploited the `10–30 s` window with an AVB transient that collapses at `t ≈ 35 s`, whereas `×4` gen 1000 (`tau_w = 1600 ms`, `J = 1.4038`) is a genuinely steady 90 s bidirectional attractor (`0 / 24` failures). Paused briefly for Chris's final exams before unlocking the next biological mechanism.

## In flight
- No active Wulver jobs, subagents, or background tasks.
- `testing` = `5a8503c` + this state/handoff commit (local only, not pushed).

## Last results (each with tested scope)
- **Phase 3b 1,000-gen convergence (`results/phase3b_1000gen_2026-12-10/convergence.png`, 3 Wulver runs synced 2026-12-10):**
  - `×10` seed 0: `J = 1.18369` (med `1.18371`, `std/mean 0.00000`), `G_syne 0.1102, G_syni 0.2467, G_gap 0.0258, I_AVA 9.333, I_AVB 7.433, tau_w 2333.2, g_w 1.594`.
  - `×10` seed 1 (fresh): `J = 1.18392` (med `1.18395`, `std/mean 0.00001`), matches seed 0 to `< 0.5%` on all 7 parameters.
  - `×4` seed 0: `J = 1.40379` (med `1.40385`), pinned at `tau_w = 1600.0` ceiling (`G_syni 0.0819, G_gap 0.0238, g_w 1.028`).
- **Irrefutable 7-param homogeneous ceiling (`93,435` steady candidates across Phases 2 & 3b):** **`0 / 83,266`** in Phase 3b achieved both `AVB > +0.25` and `AVA < −0.25` steadily; **`0 / 93,435`** combined achieved `AVB > +0.30` and `AVA < −0.30` (widest steady pair ever seen: `(+0.250, −0.233)`).
- **90 s `duration` check (`3` ICs × `2` cmds, `results/phase3b_1000gen_2026-12-10/{x4,x10}_s0_gen1000/`):**
  - `×4` gen 1000: **PASS (`0/24` fails)**; AVB `+0.174 → +0.184`, AVA `−0.121 → −0.122`, `amp_drift ≤ 0.003`.
  - `×10` gen 1000: AVA steady (`−0.141 → −0.143`, `0/12` fails), **AVB FAILS `10–90 s` (`undefined:stability`, `amp_drift 1.98`)** on all 3 ICs — around `t ≈ 35 s` one segment loses D–V alternation, `dc` triples `0.071 → 0.239`, `P/A` flips `+0.177 → −0.044`.
- **`×10` gen-1000 `simple-worm` movies (`results/movies_2026-12-10_phase3b_1000gen/`, `K = 10`, `+ fwd / − bwd`):**
  - `10–30 s` real-time: AVB `+0.099 L/s` zero (`str_axis 0.77`, `str_net 0.81`, turn `+2.5°/s`, ~3× straighter than Phase 3) / `+0.082` held (`str 0.59`); AVA `−0.052` zero (`str_axis 0.31`, `str_net 0.67`, `−6.3°/s`, `R = 1.52 L`) / `+0.027` held.
  - `0–90 s` continuous: AVA loops steadily (`R = 1.52 L` zero / `0.95 L` held); AVB flattens heading after the `t ≈ 35 s` collapse (`−0.5°/s`), thrashing slowly straight (~`0.04 L/s` net vs `0.13` arc). Verified `Worm.initialise()` already starts dead-straight (`κ = 0`).

## Next (ordered)
1. Chris decides whether to hold the Dec 15 meeting or send a short email update (finals week).
2. Choose the first biological degree of freedom in `src/model.py` to unlock beyond the 7-param homogeneous baseline (keeping `score_ground_up_smooth.json` + guarding against the `tau_w > 2 s` transient exploit).
3. **[For Vault — Winter Break]** Signal-processing & slender-body mechanics study plan (`docs/HANDOFF.md` `2026-12-08 11:00`).

## Decisions waiting for Chris
- Which biological mechanism to unlock next: **(a)** decoupled `G_gap_intra`/`G_gap_inter` + 4 inter-segment gap motifs (`w_ASVA_1/2, w_DBDB, w_VBDB`), **(b)** proprioception (`g_B, g_A, tau_b`), or **(c)** smooth `drive_gradient`.
- Guard against slow-`tau_w` transients: cap `tau_w ≤ 1600 ms` (`×4` bound) or shift analysis window to `20–40 s` / `30–50 s`.
- Optional: add a 1 s curvature ramp-in (or true `t = 0` straight frame) to future movies to remove the step-1 mid-cycle snap.

## Caveats to remember
- `src/body.py` returns `+ = commanded direction`; always convert AVA sign so `+ = forward (head-first)` and `− = backward (tail-first)` in summaries/plots/movies.
- Always run 90 s `duration` alongside 30 s `baseline` — slow `tau_w > 2 s` can hide a collapse just past `t = 30 s`.
