# State (2026-11-30)

## Current object
Find circuit parameters that give a worm-like fictive rhythm and wave, then test what they do in the body (simple-worm) and how robust they are. Fictive DE on Wulver, body test and analysis pipeline locally. Locomotion-only DE deferred.

## In flight
- **Wulver, submitted 11/30 night by Chris (job ids not recorded):** even-weight fictive DE, weights (1,1,1,1,1), `configs/score_even_weights.json`, 500 generations each, seed 0.
  - ×4 box, pop 20: `results/de_even_x4_2026-11-30` (~7 h).
  - ×10 box, pop 40: `results/de_even_x10_2026-11-30` (~13–14 h; may need a resume, `docs/wulver_commands.md` §4).
  - Wulver keeps its current code until both finish; do not copy `testing` there meanwhile.
- `testing` = 8cff2d5 (`analysis-pipeline` fast-forwarded in, Chris OK) + today's close commit. Not pushed.
- Branch worktrees still present: `analysis-pipeline` (merged, removable), `hpc`, `core-rewrite`, `meeting-followups`, `de-runner`.

## Last results (each with tested scope)
- Earlier DE bests (default weights 1,1,0.5,0.5,5): ×4 gen 300 J 1.042 (final), ×4 gen 100 J 1.324, ×10 gen 200 J 1.770 (final, bursts ~every 9.5 s, does not crawl). A lower fictive J did not give a better crawler (×4 final 3× slower than gen 100).
- Even-weight rescore of all earlier candidates: overall rank kept (Spearman 0.98 / 0.985), leaders change, none crawls better.
- Viscosity (body only, K 10 agar → 1.5 water): speed falls steadily, 15–30× slower in water; ranking of presented points mostly holds.
- Analysis pipeline on ×4 gen 100 (rest start, ends held, rhythm guard on): forward crawl breaks under every class ablation and every AVB drive step other than ×1; −DB pacemaker crawls faster (0.115 vs 0.076 L/s). One point only. Output `results/analysis_pipeline_2026-11-30/gen100_x4_guarded/`.
- Deck `docs/meetings/2026-11-10_hpc_update.pptx` (17 slides) and detail page (artifact 1kcAaT1LmhUCyjnEjraJiW; lacks kymograms, equations, weights check).

## Next (ordered)
1. Chris rsyncs both even-weight runs (`docs/wulver_commands.md` §5); check `run.json` weights.
2. Convergence; body test the new bests (ends held B and zero C).
3. `analyze_solution.py --point <run>/gen_XXXX.npz:0` on each new best (all five tests).
4. Then discuss locomotion-only DE (needs FEniCS on Wulver: check `module avail apptainer`/`singularity`; Chris picks locomotion score terms; B and C as parallel runs).

## Decisions waiting for Chris
1. ×10 final frequency: score says 0.21 Hz, bursts every ~9.5 s (harmonic?).
2. Viscosity: vary only the drag ratio K, or also absolute drag?
3. Rod time unit (assumed 1 s; Ranner 2020).
4. Haspel Fig. 7 muscle order; fixed curvature vs fixed shape; muscle activation model.
5. Can a head-first wave back up (even-weight ×4 leader, gen 116 point)?
6. Locomotion score terms; ends held vs zero (collaborator wanted head at zero).
7. Older untracked files (root `CLAUDE.md`, Oct meeting notes, `docs/model/`, two archive scripts): commit or leave.

## Caveats to remember
- Fictive J is not crawling quality; always body-test.
- Body speed on non-rhythmic runs is an artefact; the guard skips them (`body_skipped`).
- AVA is IC-, window- and rounding-sensitive; treat single AVA numbers as one draw.
- Weights (1,1,0.5,0.5,5) had no recorded rationale; new runs use even weights.
- Chris prefers slow, plain-language walkthroughs with one figure.
