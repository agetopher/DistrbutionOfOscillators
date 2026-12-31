# State (2026-12-30)

## Current object
**29 December 2026 group meeting did not happen.** After the 29 December loss walkthrough, Chris asked to remove the zero-score floors on the terms discussed and to run a new HPC round with that loss. On 30 December he asked to remove the scoring ceilings as well. The no-floor production configs now score UI, DC, peak asymmetry, stability, and locomotion speed from zero with no cap. Historical configs keep the old hinges and caps. No cluster job is running.

## In flight
- Cap-removal work is on `cursor/remove-loss-caps-d8f4`, targeting `testing`. HPC submission is blocked: Wulver SSH reached the host, then `Permission denied (gssapi-keyex,gssapi-with-mic,keyboard-interactive)`.
- Ready commands: `docs/wulver_nofloor_commands.md`. Reserved outputs: `results/de_groundup_smooth_nofloor_x10_pop100_2026-12-30`, `results/de_loco_v2_nofloor_x10_pop40_cold_2026-12-30`.

## Last results (each with tested scope)
- **Uncapped no-floor configs (Mac, fast `pytest -q`: `100 passed, 3 skipped`):** `ui_cap`, `dc_cap`, `stability_cap`, and locomotion `speed_cap` are null in the no-floor files. A UI of `0.53`, a DC of `5.0`, a stability sum of `2.2`, and a fast wrong-way speed now keep growing. Historical configs still cap those terms.
- **No-floor configs (Mac, fast `pytest -q`: `100 passed, 3 skipped`):** small UI, DC, and peak-asymmetry values that used to score `0` now score from zero.
- **v2 locomotion cold-start (2026-12-21 / analyzed 2026-12-25 and 2026-12-28; 30 s / last 20 s, `K=10` held):** best `J = 4.424` (`g147 m29`) crawls both ways (`+0.071 / −0.159 L/s`) but stays short-span; `0 / 1,207` v2 passers reached `|P/A| > 0.25` both ways. Combined with v1: `0 / 2,796`.
- **90 s Mac checks (2026-12-25):** `g147 m29` AVB still forward but drifts; `g103 m08` is the cleaner wave.

## Next (ordered)
1. Chris picks the next HPC search: fictive Phase 3c-style `×10` `pop 100`, or locomotion v2 cold-start `×10` `pop 40`.
2. Log in to Wulver, sync the uncapped no-floor config, and submit the matching command in `docs/wulver_nofloor_commands.md`. Do not start a long local DE instead.
3. After that run lands: 90 s checks on finalists, then landscape mapping vs Phase 4.

## Decisions waiting for Chris
- Fictive no-floor round vs locomotion v2 no-floor round. The 29 December walkthrough was mostly the fictive loss; the last HPC round was locomotion v2.
- Whether the P/A bands and the frequency bands should stay.
- Wulver access from this machine.

## Caveats to remember
- `src/body.py` returns `+ = commanded direction`; `src/locomotion.py` logs `body_speed_fwd` (`+ fwd / − bwd`).
- Always run 90 s `duration` on locomotion-DE finalists; 30 s scores can hide later drift.
- `docs/loss/loss_functions.tex` still describes the old hinges and caps.
- With caps removed, `max_valid_objective()` is infinite, so the code no longer proves that every valid `J` stays below the penalty `1000`. Observed valid Phase 3c scores stayed far below that.
- Old rows re-score under the historical configs; the no-floor files are new names on purpose.
