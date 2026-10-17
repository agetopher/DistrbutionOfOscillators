# Brief: scorer round three (review fixes, pilot figure, gradient runs) (2026-10-05)

**Branch:** `hpc`, from `17cee1f` (worktree `../DistrbutionOfOscillators-hpc`). Commit locally, never push. Same rules as rounds one and two.

## A. Fixes from the round-two review

1. **Pilot figure (H1).** `pilot_sweep.py --plot`: mean ± s.d. over **valid ICs only** (objective failure reason empty, not just `status == "ok"`). Groups where every IC failed: draw only a failure marker at the parameter value, with the reason. Annotate the failed-IC count per value (e.g. small "2/3" text). Distinct markers for latched, silent, alternation_lost, unwrap, harmonic, too_few_cycles, undefined. Share x-limits down each column. Label the drive-gradient axis "drive_gradient (+ = more drive to tail)". Redraw from the existing rows in `results/campaign/pilot_sweep_2026-10-05/` (no new simulations); write the new figure next to the old one as `pilot_sweep_v2.png` (do not overwrite).
2. **Dirty check (M1).** `git_commit()`: dirty if any tracked file in the repo differs from HEAD, or any untracked file exists under `src/` or `data/`. Test with a scratch clone or a monkeypatched git call.
3. **Hash split (M4).** Stop storing the gated `ui` and `ui_gated_out` as metrics (keep `ui_raw`; compute gating in the objective only). Remove `ui_gate`, `ui_pa_floor`, `pa_bands` from `METRIC_FIELDS`. `rerun` must accept a config that differs only in objective settings. Old rows with a `ui` column must still re-score. Test: change bands or `ui_gate` → `metric_hash` unchanged, `rerun` succeeds.
4. **Validation (L1, L5).** Require `penalty` > the maximum possible valid J (Σ wᵢ · max term i, with the UI cap); parse `fast` from strings properly; reject non-integer `ensemble_k`.
5. **Tests (L7).** Add: curved drift (exponential, τ = 3 s) on a weak rhythm; detrend bias on 0.09–0.13 Hz synthetic rhythms (assert the documented bias, so a change is noticed); figure helper excludes failed ICs.

Leave the detrend method and the alternation threshold as they are (decisions for Chris); record the measured detrend bias and effective floor (~0.106 Hz) in DEV_LOG.

## B. Drive gradient with fixed total drive (option, default unchanged)

Add `CampaignParams.drive_gradient_mode` ∈ {`"raw"` (current: scale $1 + g\,s$), `"mean_preserving"` (scale $(1 + g\,s)/\overline{(1 + g\,s)}$ over the six segments, so the mean drive equals the canonical drive)}. Default `"raw"`, so existing rows and tests are unchanged. Clip negative scales to 0 in both modes and record whether clipping occurred. Include the mode in params rows.

Run the drive-gradient pilot sweep again in `mean_preserving` mode (same 9 values, both commands, rest + 2 random ICs) into a new dated folder `results/campaign/pilot_gradient_mean_preserving_2026-10-05/`, with the v2 figure style restricted to that parameter. Report a table: gradient × command × mode → valid ICs, P/A mean (range), frequency, mean |φ − 0.5|.

## C. Kymograms

For drive_gradient ∈ {−0.05, 0, +0.1}, both commands, IC `rest`, both modes: rerun via `rerun(row)` (or `score` with `save_traces`) and plot the per-segment D−V kymogram (segments × last 4 s, red = dorsal contracted, segment 0 = head at top; same style as the 10/5 knockout figure, panel C), with span, R², frequency and failure reason in each panel title. One figure: `results/campaign/pilot_gradient_kymograms_2026-10-05/kymograms.png`.

## Acceptance

1. Fast tests pass (count); 6 slow reference tests pass (DOO_SLOW=1, 1 BLAS thread); legacy reference still AVA −0.2124060963, AVB −0.2557360254.
2. Each A item has a test that fails on 17cee1f and passes now (say which).
3. `pilot_sweep_v2.png`, the mean-preserving gradient table and figure, and `kymograms.png` exist; report their paths.
4. DEV_LOG entry.

## Out of scope

Choosing detrend method, alternation threshold, gradient mode, UI handling, K, bands or weights. No vault, `main` or `testing` edits.
