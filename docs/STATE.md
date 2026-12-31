# State (2026-12-30)

## Current object
**Fictive uncapped no-floor HPC runs are submitted.** Chris sent them on 30 December. He will bring the results back before merging, so we can see whether the new loss changes the Phase 3c fictive result. Locomotion still waits. This machine still cannot log in to Wulver, so job ids and queue state are unknown here.

## In flight
- Chris submitted the fictive Wulver runs. Waiting for him to copy the results back.
- Scoring-code PR: https://github.com/agetopher/DistrbutionOfOscillators/pull/7 on `cursor/remove-loss-caps-d8f4`. Do not merge until the returned runs have been compared with Phase 3c.
- Expected output if the prepared path was used: `results/de_groundup_smooth_nofloor_x10_pop100_2026-12-30`.

## Last results (each with tested scope)
- **Uncapped no-floor configs (Mac, fast `pytest -q`: `100 passed, 3 skipped`):** floors and caps off in the no-floor files. Historical configs still carry the old hinges and caps.
- **Phase 3c fictive baseline to compare against (`×10` `pop 100`, old hinges and caps):** best `J = 1.331`, `P/A ≈ +0.170 / −0.185`, `0 / 125,829` steady candidates with full-span waves both ways.

## Next (ordered)
1. When Chris copies the new fictive results back, compare them with Phase 3c: best `J`, `P/A` both ways, parameter valley, UI/DC/asymmetry, and whether any candidate breaks the full-span ceiling.
2. Then 90 s checks on the new finalist.
3. Only after that comparison, decide the PR merge and whether locomotion is next.

## Decisions waiting for Chris
- Whether the P/A bands and the frequency bands should stay.
- Merge of PR #7 after the comparison.

## Caveats to remember
- Always run 90 s `duration` on DE finalists; 30 s scores can hide later drift.
- New `J` values are not comparable as raw numbers to Phase 3c `J`, because the floors and caps changed. Compare the waves, spans, and parameters.
- `docs/loss/loss_functions.tex` still describes the old hinges and caps.
