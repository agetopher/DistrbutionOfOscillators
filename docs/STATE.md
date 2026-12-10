# State (2026-12-09)

## Current object
**Phase 3b (`smooth` UI, gen 300) and Phase 3 full-90 s movie diagnostics are complete.** Across **24,442 all-6-passing steady candidates** spanning Phases 2 and 3b, **zero** homogeneous 7-parameter circuits achieved both `AVB > +0.30` and `AVA < −0.30` steadily at once (individual full-span forward & backward points demand opposite `G_gap`, `G_syni`, and `g_w`). To test this ceiling definitively overnight, **3 Wulver 1000-gen jobs** are running (`×4` resume, `×10` resume, and fresh `×10` seed 1).

## In flight (Wulver overnight 2026-12-09 → 2026-12-10)
- `results/de_groundup_smooth_x4_2026-12-09`: `--resume --maxiter 700 --tol 0` (`gen 300 → 1000`, pop 20, ~6.7 h).
- `results/de_groundup_smooth_x10_2026-12-09`: `--resume --maxiter 700 --tol 0` (`gen 300 → 1000`, pop 40, ~11.3 h).
- `results/de_groundup_smooth_x10_s1_2026-12-09`: fresh `--box 10 --pop 40 --maxiter 1000 --tol 0 --seed 1` (`configs/score_ground_up_smooth.json`, ~16 h).
- `testing` = `cdc1c7f` (merge `smooth-ui`) + close handoff commit (local only, not pushed).

## Last results (each with tested scope)
- **Phase 3 full-90 s continuous `simple-worm` movies (`results/movies_2026-12-09/long_90s/`, `1,800` steps, `K = 10`):** worms crawl fast along their arc (`0.162–0.226 L/s`, up to 87% of real *C. elegans*) but lock onto steady circles (`R = 1.16–2.76 L`, constant turn rate `+3.4 to +5.3°/s` AVB vs. `−5.8 to −10.8°/s` AVA) due to residual dorsal DC bias (`0.07–0.10`, from dorsal-only `AS`) + short `P/A = ±0.20`.
- **Phase 3b (`smooth` UI, `gen 300`, `results/phase3b_smooth_2026-12-09/` & `results/movies_2026-12-09_phase3b/`, Mac, 30 s + 90 s, `K = 10`, `+ fwd / − bwd`):**
  - `×10` (`J = 1.331`, `std/mean 0.0046`, `0/24` 90 s fails): `P/A = +0.184 / −0.129`, `dc 0.067/0.100`, `asym 0.042/0.080`; `70–90 s` AVB `+0.052` held / `+0.066` zero (`arc 0.144–0.152`), AVA `+0.027` held / `−0.012` zero (`arc 0.164–0.183`).
  - `×4` (`J = 1.413`, `std/mean 0.0007`, `0/24` 90 s fails): `P/A = +0.176 / −0.120`, `70–90 s` AVB `−0.025 / −0.029`, AVA `−0.007 / +0.022`.
- **Cross-campaign 7-param homogeneous ceiling (`24,442` all-6-passing steady candidates across Phases 2 & 3b):** **`0 / 24,442`** achieved both `AVB > +0.30` & `AVA < −0.30` steadily (max simultaneous `(+0.367, −0.216)` in P2 `×4`, `(+0.257, −0.195)` in P3b `×10`). Parameter conflict in `P3b ×10`: steady AVB `+0.75` (`g52m25`, AVA locked `−0.03`) needs high `G_syni 0.349`, low `G_gap 0.022`, low `g_w 1.07`; steady AVA `−1.31` (`g55m26`, AVB `−0.15`) needs low `G_syni 0.144`, 2× `G_gap 0.043`, 2× `g_w 1.96`.

## Next (ordered)
1. Sync all 3 overnight 1000-gen runs tomorrow (`docs/wulver_ground_up_commands.md`) and check whether seed 1 or extended runs break past the `|P/A| ≈ 0.25` steady bidirectional ceiling.
2. If the 7-param homogeneous ceiling holds across all 1000-gen runs, choose the next biological degree of freedom (already in `src/model.py`): (a) decouple `G_gap_intra` / `G_gap_inter` + inter-segment gap motifs (`w_VBDB`, `w_ASVA_1/2`, `w_DBDB`), (b) turn ON proprioception (`g_B, g_A, tau_b`), or (c) add `drive_gradient`.
3. **[For Vault — Winter Break]** Signal-processing & slender-body mechanics study plan (`docs/HANDOFF.md` `2026-12-08 11:00`).

## Decisions waiting for Chris
- After overnight 1000-gen results land: pick which biological knob to unlock next (gap motifs vs. proprioception vs. drive gradient) and whether to tighten `dc_tol` (`0.05 → 0.00`) to straighten circles.

## Caveats to remember
- `src/body.py` returns `+ = commanded direction`; always present `+ = forward (head-first)` and `− = backward (tail-first)` in summaries/movies.
- Always check 90 s `duration`, `AVB | AVA` kymograms, and arc speed + turning radius `R`.
