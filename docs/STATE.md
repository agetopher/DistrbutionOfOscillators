# State (2026-12-30)

## Current object
**Next HPC search is the fictive round, and it goes first.** Chris chose that on 30 December. The search uses `configs/score_ground_up_smooth_nofloor.json`: UI, DC, and peak-asymmetry floors off, and UI/DC/stability caps off. Setup matches Phase 3c `×10` `pop 100`, dithered mutation, `300` generations. Locomotion waits until this fictive round is done. No cluster job is running.

## In flight
- Cap-removal and fictive-first logging are on `cursor/remove-loss-caps-d8f4`, targeting `testing`. HPC submission is blocked: Wulver SSH reached the host, then `Permission denied (gssapi-keyex,gssapi-with-mic,keyboard-interactive)`.
- Ready fictive commands: `docs/wulver_nofloor_commands.md`. Reserved output: `results/de_groundup_smooth_nofloor_x10_pop100_2026-12-30`.

## Last results (each with tested scope)
- **Uncapped no-floor configs (Mac, fast `pytest -q`: `100 passed, 3 skipped`):** `ui_cap`, `dc_cap`, `stability_cap`, and locomotion `speed_cap` are null in the no-floor files. Historical configs still cap those terms.
- **Fictive config check (Mac, no simulation):** `score_ground_up_smooth_nofloor.json` loads, floors are `0`, caps are null, `dc_h1 = 5` scores `5`, stability `2.2` scores `2.2`.
- **v2 locomotion cold-start (2026-12-21 / analyzed 2026-12-25 and 2026-12-28; 30 s / last 20 s, `K=10` held):** best `J = 4.424` (`g147 m29`) crawls both ways (`+0.071 / −0.159 L/s`) but stays short-span; `0 / 1,207` v2 passers reached `|P/A| > 0.25` both ways.

## Next (ordered)
1. Log in to Wulver, sync the uncapped fictive code and config from this branch, and submit the fictive command in `docs/wulver_nofloor_commands.md`. Do not start a long local DE instead.
2. After that run lands: 90 s checks on the finalist, then decide locomotion vs landscape mapping vs Phase 4.

## Decisions waiting for Chris
- Whether the P/A bands and the frequency bands should stay.
- Wulver access from this machine.

## Caveats to remember
- Always run 90 s `duration` on DE finalists; 30 s scores can hide later drift.
- `docs/loss/loss_functions.tex` still describes the old hinges and caps.
- With caps removed, `max_valid_objective()` is infinite, so the code no longer proves that every valid `J` stays below the penalty `1000`.
- Sync Wulver from a checkout that has the null-cap code. Old `testing` cannot load `"ui_cap": null`.
