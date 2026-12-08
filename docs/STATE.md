# State (2026-12-08)

## Current object
The 2026-12-08 collaborator meeting was cancelled (attendance); Chris sent a concise update email to the group. **Pending any collaborator objections, we are moving ahead with the Wednesday (2026-12-09) Wulver plan:** build and unit-test the ground-up 3-layer loss function (plus standardized `+ = forward, − = backward` velocity sign convention) on a feature branch, then launch fresh homogeneous `×4` and `×10` DE runs once Wulver maintenance finishes.

## In flight
- **Collaborator email sent (2026-12-08):** waiting for any questions/concerns; default is go ahead with Wednesday's 3-layer loss runs.
- **Wulver maintenance (2026-12-08):** cluster down today; ready to launch Wednesday 2026-12-09.
- `testing` = updated locally with the 12/07–12/08 mechanics report, 13-slide deck (`docs/meetings/2026-12-08/`), organized `docs/meetings/<YYYY-MM-DD>/`, `docs/GLOSSARY.md`, and today's close commit (local only, not pushed).
- Older worktrees still present (removable): `steady-state-metric` (merged), `analysis-pipeline` (merged), `core-rewrite`, `de-runner`, `meeting-followups`, `hpc` (prunable).

## Last results (each with tested scope)
- **61 synthetic 6-segment wave experiments in `simple-worm` (`results/simple_worm_physics_2026-12-07/`, Mac, `K = 10`, peak `|α| = 6.3 L⁻¹`, `20 s`, `dt = 0.05 s`, rod time unit assumed 1 s; full report in `docs/analysis/2026-12-07_simple_worm_mechanics/README.md`):**
  - **Phase span `P/A`:** peaks at `|P/A| = 0.60–0.90` (`+0.218 L/s` fwd / `−0.214` bwd, str `0.99` at `0.75`), matching the `$0.583\,L$` scaled Anwar band (`[+0.72, +0.95]` / `[-0.83, -0.41]`). Unscaled full-worm band (`1.24–1.63`) incurs a **4× speed drop** (`+0.056 L/s`) even for a pure sine.
  - **D–V symmetry cliff (`P/A = 0.75`):** symmetric non-sines (`square_like H3 = 0.26`, `sawtooth sin 2θ = 0.20`) crawl straight (`+0.19–0.21 L/s`, str `0.89–0.99`); just **5–10% DC bias OR 5–10% zero-mean peak asymmetry (`cos 2θ`)** curls the rod into closed circles (`str < 0.12`).
  - **Step uniformity (`UI`) & amplitude:** mild taper (`UI = 0.08`) retains 88% speed; localized jumps (`UI = 0.19+`) cut speed 4–7× or reverse; weak ends keep 63–80% speed, while weak mid-body (seg 1–4) stalls (`−0.005 L/s`).
- **Phase 1 & Phase 2 comparison (`docs/meetings/2026-12-08/2026-12-08_loss_redesign.pptx`):** Phase 1 continuation lowered `J` without improving 10–30 s crawling or drift; Phase 2 solved 90 s stability (**0/48 failures**) and exposed the 4 loss flaws (`pa` overscaled & 73–97% of `J`, `ui` gated off, additive `J_AVB + J_AVA` sacrificing AVA, blind to DC/asymmetry).

## Next (ordered)
1. Confirm any collaborator email replies (if none object, proceed with the 3-layer loss).
2. Implement & unit-test the ground-up 3-layer loss function on a feature branch (confirm 6-segment vs. 18-muscle symmetry calculation and `+ fwd / − bwd` velocity convention in `src/body.py` with Chris first).
3. Sync to Wulver and launch Wednesday (2026-12-09) homogeneous `×4` and `×10` DE runs, then validate finalists with 90 s `duration` + `AVB | AVA` body kymograms.
4. **[For Vault — Winter Break]** Signal-processing & slender-body mechanics study plan (Brunton/Smith + 4 Python toy exercises; Purcell 1977, Lauga & Powers 2009 §2–3, Cohen & Ranner 2017 §2 — details in `docs/HANDOFF.md` `2026-12-08 11:00`).

## Decisions waiting for Chris (before implementing Wednesday's loss)
1. **18-muscle vs. 6-segment alignment:** compute new DC / peak-asymmetry / amplitude terms on all 18 muscle pairs (1-to-1 with `body.py`) or on 6 segment sums?
2. **Exact weights & thresholds** for Layer 2 (`P/A` band `[+0.60, +0.95]` / `[-0.90, -0.45]`, `UI > 0.08`, wrong-sign step, `DC/H1`, peak/`H2` asymmetry, mid-body amp floor) and whether to also update `src/body.py` velocity sign (`+ = forward, − = backward`).
3. **Optional control:** extend `Phase 2 ×10 steady` (`gen 300 → 600`) in parallel on Wednesday or focus purely on the redesigned loss?

## Caveats to remember
- **Velocity sign preference (Chris, 2026-12-08):** always present `+ = forward (head-first)` and `− = backward (tail-first)` matching `P/A` (currently `src/body.py` still returns `SIGN[command] * disp / T`, where `+` = commanded direction).
- `simple-worm` has $B = 0$ ($r = +0.999$ tracking), so neural DC or peak asymmetry steers directly into circles.
- Always check 90 s `duration` stability, `AVB | AVA` body kymograms, and straightness.
