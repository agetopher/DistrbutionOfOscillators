# State (2026-12-19)

## Current object
**Rhythm-gated `simple-worm` locomotion DE built, reviewed, tested, and locally validated on branch `locomotion-de` (`2e83332`), ready to move to Wulver HPC tomorrow.** Following the formal closure of the 7-parameter homogeneous fictive milestone (`0 / 125,829`), two 5-generation local Mac pilots proved the gated body-in-the-loop pipeline end-to-end, caught a high-frequency (`1.7–2.7 Hz`) thrashing exploit on Gen 1, and verified that adding `f_max_hz = 1.0 Hz` + `w_freq = 2.0` eliminates it while saving `92%` of `simple-worm` compute.

## In flight
- Branch `locomotion-de` @ `2e83332` (unmerged, ready for Chris's merge OK; zero changes to core `src/model.py`, `simulate.py`, `metrics.py`, `score.py`, `body.py`, `run_de.py`).
- No active Wulver jobs, subagents, or background tasks.
- `testing` = `0e4df32` + this close commit (`docs/STATE.md`, `docs/HANDOFF.md`; local only, not pushed).

## Last results (each with tested scope)
- **Homogeneous 7-param fictive milestone CLOSED (`0e4df32`):** `0 / 125,829` steady candidates across `×4`/`×10`/`×15` achieved `AVB > +0.30` & `AVA < −0.30`; all 5 ground-up `×10`/`×15` runs converged into the same central valley (`G_syne 0.091–0.111, G_syni 0.162–0.247, G_gap 0.020–0.029, I_AVA 7.56–9.36, I_AVB 6.19–7.66, tau_w 1717–2333, g_w 1.33–1.67`).
- **Locomotion DE build (`locomotion-de` @ `2e83332`, `src/locomotion.py`, `configs/score_locomotion.json`, `run_de_body.py`, `tests/test_locomotion.py`):**
  - Stage 1 neural gate (rhythm, `≥ 2` cycles, alternation, harmonic, drift, `f_max_hz = 1.0 Hz`, `check_unwrap = False`) skips `simple-worm` on failures; Stage 2 minimizes `speed_term(v_ref=0.22) + (1 - signed_straightness) + stability + 2·freq_band` (`ends="held"`, `K=10`, `K=3` starts, bottleneck `max + 0.5·min`); uses `mp.get_context("spawn")` (Linux/Wulver safe).
  - Verified (`simple-worm-scripts` + `PKG_CONFIG_PATH`): `tests/test_locomotion.py` **`7 passed` (0 skipped)**, `33 passed` combined; adversarial `reviewer` audit complete and all engineering findings fixed.
- **Two 5-gen local Mac pilots (`×10`, `pop 15`, `6` cores, dithered `0.5,1.0`, seeded with `P3c ×10 pop 100` g300):**
  - *Pilot 1 (unconstrained freq, `results/de_loco_x10_pilot_2026-12-19/`, 40 min, `104/540` body runs):* Gen 1 dropped `J` `3.27 → 2.62` by buzzing at **`1.72 Hz`** (`P/A +0.044`, `+0.101 L/s` AVB, stalled AVA), confirming `reviewer`'s frequency-cheat warning.
  - *Pilot 2 (frequency-gated `f_max=1.0 Hz, w_freq=2.0`, `results/de_loco_x10_freqgate_2026-12-19/`, 27.5 min, `42/540` = `7.8%` body runs):* rejected `40` `freq_too_high` runs pre-body, cut wall time `32%`, kept all survivors in `0.27–0.94 Hz`; population grew from `1` → `9/15` passing at least one full command (`best J` held at seeded `3.2726`).

## Next (ordered)
1. **Tomorrow on Wulver:** Locate Chris's existing FEniCS / `simple-worm` environment (or container) on Wulver, verify `run_de_body.py` smoke test there, merge `locomotion-de` into `testing` (with Chris's OK), and launch the first 40-core `simple-worm` locomotion DE sweep (`pop = 40–60`, `150–200` gens, multi-seeded from our best steady fictive points).
2. **Phase 4 (after locomotion-DE baseline):** Compare direct locomotion DE vs. fictive DE in 7D, then unlock the first biological extension in `src/model.py` (decoupled gap junctions/motifs vs. proprioception vs. smooth `drive_gradient`).
3. **[For Vault — Winter Break]** Signal-processing & slender-body mechanics study plan (`docs/HANDOFF.md` `2026-12-08 11:00`).

## Decisions waiting for Chris
- Confirm merge of `locomotion-de` (`2e83332`) into `testing` and confirm Wulver `simple-worm` env path + pop/seeds for tomorrow's HPC locomotion run.

## Caveats to remember
- `src/body.py` returns `+ = commanded direction`; `src/locomotion.py` logs both `body_speed_cmd` and unified `body_speed_fwd` (`+ fwd / − bwd`).
- Always run 90 s `duration` on locomotion-DE winners too (`analyze_solution.py` still enforces `unwrap_flag`, so check `unwrap_flag=True` winners directly via `locomotion.evaluate_one` / `body_kymograms.py --force-body`).
