# State (2026-12-30)

## Current object
**29 December 2026 group meeting did not happen.** After the 29 December loss walkthrough, Chris asked to remove the zero-score floors on the terms discussed and to run a new HPC round with that loss. The three dead zones from that discussion are now off in new production configs: UI `ui_tol 0.08 → 0`, DC `dc_tol 0.05 → 0`, peak asymmetry `asym_tol 0.08 → 0` (fictive and locomotion v2). Caps and the other allowances are unchanged. No cluster job is running.

## In flight
- None. `testing` holds the no-floor configs and tests. HPC submission is blocked: Wulver SSH reached the host, then `Permission denied (gssapi-keyex,gssapi-with-mic,keyboard-interactive)`.
- Ready commands: `docs/wulver_nofloor_commands.md`. Reserved outputs: `results/de_groundup_smooth_nofloor_x10_pop100_2026-12-30`, `results/de_loco_v2_nofloor_x10_pop40_cold_2026-12-30`.

## Last results (each with tested scope)
- **No-floor configs (Mac, fast `pytest -q`: `100 passed, 3 skipped`):** small UI, DC, and peak-asymmetry values that used to score `0` now score from zero. Historical `score_ground_up_smooth.json` and `score_locomotion_v2.json` still carry the old hinges.
- **v2 locomotion cold-start (2026-12-21 / analyzed 2026-12-25 and 2026-12-28; 30 s / last 20 s, `K=10` held):** best `J = 4.424` (`g147 m29`) crawls both ways (`+0.071 / −0.159 L/s`) but stays short-span; `0 / 1,207` v2 passers reached `|P/A| > 0.25` both ways. Combined with v1: `0 / 2,796`.
- **90 s Mac checks (2026-12-25):** `g147 m29` AVB still forward but drifts; `g103 m08` is the cleaner wave.

## Next (ordered)
1. Chris picks the next HPC search: fictive Phase 3c-style `×10` `pop 100`, or locomotion v2 cold-start `×10` `pop 40`.
2. Log in to Wulver, sync the no-floor config, and submit the matching command in `docs/wulver_nofloor_commands.md`. Do not start a long local DE instead.
3. After that run lands: 90 s checks on finalists, then landscape mapping vs Phase 4.

## Decisions waiting for Chris
- Fictive no-floor round vs locomotion v2 no-floor round. The 29 December walkthrough was mostly the fictive loss; the last HPC round was locomotion v2.
- Whether `ui_cap`, the P/A bands, and the frequency bands should stay. They were discussed or distinguished, and were not removed.
- Wulver access from this machine.

## Caveats to remember
- `src/body.py` returns `+ = commanded direction`; `src/locomotion.py` logs `body_speed_fwd` (`+ fwd / − bwd`).
- Always run 90 s `duration` on locomotion-DE finalists; 30 s scores can hide later drift.
- `docs/loss/loss_functions.tex` still describes the old hinges (`ui_tol 0.08`, `dc_tol 0.05`, `asym_tol 0.08`).
- Old rows re-score under the historical configs; the no-floor files are new names on purpose.
