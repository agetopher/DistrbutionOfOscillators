# State (2026-12-31)

## Current object
**The uncapped no-floor fictive run is back and differs from Phase 3c.** The full-span ceiling still holds: `0 / 18,326` all-6-passing candidates reached AVB `P/A > +0.25` and AVA `P/A < −0.25`. The winner is a steady short wave with AVB running the wrong way (`P/A ≈ −0.036 / −0.053`). PR #7 stays unmerged until Chris decides.

## In flight
- None. Results are in `results/de_groundup_smooth_nofloor_x10_pop100_2026-12-30/`. Comparison note: `results/nofloor_fictive_2026-12-31/comparison.md`.
- Scoring-code PR: https://github.com/agetopher/DistrbutionOfOscillators/pull/7 on `cursor/remove-loss-caps-d8f4`.

## Last results (each with tested scope)
- **No-floor fictive DE (`×10`, pop 100, 300 gens, 30 s / last 20 s):** finished, `100/100` finite at gen 300. Winner `G_syne 0.093, G_syni 0.126, G_gap 0.0124, I_AVA 6.91, I_AVB 5.77, tau_w 3090, g_w 1.26`. 30 s mean `P/A −0.036 / −0.053`, `f 0.225 / 0.265 Hz`. Combined `J = 1.918`, not comparable to Phase 3c `J = 1.331`.
- **90 s fictive check of that winner:** all 6 starts stay rhythmic. Rest 70–90 s `P/A −0.056 / −0.059`. No body run.
- **Re-score of the two stored winners:** under the new loss, Phase 3c winner combined `J ≈ 2.00` and the new winner `J = 1.918`. Under the old Phase 3c loss, the new winner scores about `1.60` and the Phase 3c winner remains `1.331`.
- **Phase 3c baseline:** `P/A ≈ +0.170 / −0.185` at 90 s, `0` full-span bidirectional passers.

## Next (ordered)
1. Chris decides whether PR #7 merges, given that the new loss changed the fictive winner and did not break the ceiling.
2. If the new winner is kept for follow-up: body/90 s movies. Locomotion still waits.

## Decisions waiting for Chris
- Merge of PR #7.
- Whether the P/A bands and the frequency bands should stay. The new winner's AVB frequency is `0.225 Hz`, just below the `0.25 Hz` band.

## Caveats to remember
- Raw `J` is not comparable across the two losses.
- Ceiling counts use 30 s DE rows.
- `run.json` git hash is the same dirty hash as the Phase 3c Wulver record; the config and objective hash show the no-floor settings were used.
- `docs/loss/loss_functions.tex` still describes the old hinges and caps.
