# State (2026-12-28)

## Current object
**v2 locomotion cold-start finished on Wulver (2026-12-21 12:00) and was analyzed locally on 2026-12-25; logs catch up today.** Best `J = 4.424` (`g147 m29`) crawls both ways in the 30 s window (`+0.071 / −0.159 L/s`) but stays short-span (`P/A = +0.09 / −0.04`), sits above the `0.60 Hz` band, and AVB drifts by 70–90 s. The 7-param homogeneous `|P/A| > 0.25` ceiling still holds (`0 / 1,207` v2; `0 / 2,796` v1+v2). A first PCA landscape map of existing evals was drawn; no new landscape simulations.

## In flight
- None. `testing` @ `8e0d248` (local only, not pushed). Session logs updated 2026-12-28, uncommitted until Chris asks.

## Last results (each with tested scope)
- **Wulver v2 cold-start (`results/de_loco_v2_x10_pop40_cold_2026-12-21`, `×10`, `pop 40`, `150` gens, seed 2, `configs/score_locomotion_v2.json`, `36,240` ODEs, `13,479` body runs):** 40/40 finite from gen 44; best `J` `7.390 → 4.424`; median finite `J = 5.414`; `std/mean = 0.066`. All-6-passing candidates: `1,207`. Stage-1 skipped `62.8%` of body runs.
- **Ceiling (30 s / last 20 s, mean of 3 starts, `K=10` held):** `0 / 1,207` v2 passers reached `AVB P/A > +0.25` and `AVA P/A < −0.25` (same at `0.30`). Combined with v1: `0 / 2,796`. Fastest simultaneous bidirectional speed is the winner itself, `min(v_AVB, −v_AVA) = 0.071 L/s`. Only `427 / 1,207` passers had both commands inside `0.25–0.60 Hz`.
- **90 s Mac checks (2026-12-25; 3 starts × 2 commands; rest-start `70–90 s` body at `K=10` held):**
  - `g147 m29` (`G_syne 0.0959, G_syni 0.0106, G_gap 0.0099, I_AVA 21.07, I_AVB 11.35, tau_w 1967, g_w 2.47`): AVA steady and backward (`−0.168 L/s`, `pd = 0.0001`); AVB still forward (`+0.093 L/s`) but drifts (`pd = 0.22`, `amp_drift = 0.52`). `pk_asym = 0.17 / 0.22`.
  - `g103 m08` (`J = 4.869`, `tau_w 917`): cleaner (`asym ≈ 0.08 / 0.07`); AVB stays short (`P/A +0.21`, `+0.024 L/s`); AVA span grows to `P/A −0.59` and crawls `−0.091 L/s`.
  - `g141 m15` (`J = 4.926`): AVB `P/A` flips to `−0.90` by 70–90 s.
- **Landscape look (`results/landscape_2026-12-25/`, zero new simulations):** PCA of fictive P3c + loco v1/v2 passing clouds (`PC1+PC2 = 71.4%` of log-space variance). Fictive and locomotion searches occupy different regions; adding straightness reorders the fictive ranking.

## Next (ordered)
1. Chris inspects the v2 finalists, 90 s kymograms, movies (`results/movies_2026-12-25_loco_v2/`), and landscape plots.
2. Decide whether to continue 7D landscape mapping (basin bridges + finite-diff gradients/Hessians) or unlock the first Phase 4 mechanism.
3. **[For Vault]** Log the completed v2 run and 12/25 analysis; winter-break study plan remains in `docs/HANDOFF.md` `2026-12-08 11:00`.

## Decisions waiting for Chris
- After seeing the v2 finalists: map the 7D loss landscape across discovered basins, or move to Phase 4 (`G_gap` motifs, proprioception, `drive_gradient`).
- Whether the v2 winner's remaining defects (`pk_asym > 0.08`, `f > 0.60 Hz`, AVB 90 s drift, short `P/A`) are enough to stop squeezing the 7-param model.

## Caveats to remember
- `src/body.py` returns `+ = commanded direction`; `src/locomotion.py` logs `body_speed_fwd` (`+ fwd / − bwd`).
- Always run 90 s `duration` on locomotion-DE finalists; 30 s scores can hide later drift or `P/A` growth (`g103 m08` AVA).
- v2 `w_asym` dropped the old twitch cheats in re-scoring, but the live v2 winner still has `pk_asym ≈ 0.17–0.22`.
- 12/25 analysis outputs are gitignored under `results/`; they were never committed.
