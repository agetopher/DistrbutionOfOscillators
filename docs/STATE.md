# State (2026-10-05)

## Current object
Whole-animal paper: one bistable circuit, pacemaker placement × proprioception × command, scored for rhythm, wave and direction. Now: make the campaign scorer trustworthy, then optimize first and map around the solutions found (order changed 10/5; supersedes "Q1/Q2 sweeps first" in the vault HPC note).

## In flight
- Branch `hpc` at `990aaf1` (worktree `../DistrbutionOfOscillators-hpc`), **not merged**, nothing pushed. Three scorer rounds: configurable `ScoreConfig` (metric/objective hashes), one row of scalars per run, exact `rerun`, drift guard, majority alternation flag, D−V frequency rule, `drive_gradient_mode`, pilot sweep. 191 tests pass; legacy reference exact (AVA −0.2124060963, AVB −0.2557360254). Round three reviewed: code fixes hold.
- `testing`: today's docs committed at close. Root `CLAUDE.md` still untracked (where it should live is open).
- DoO meeting **postponed one week** (from Tue 10/6). Chris sends collaborators a short written note on 10/6: three solid findings + decisions A–C. Base: `docs/meetings/2026-10-06_prep.md`.

## Last results (each with tested scope)
- Noise floor (canonical, 7 starts, exact + fast): AVB stable (±0.001); AVA stable in the AS+DA+DB+VD+VB placement (+0.37 ± 0.009) but fragile with $w$ everywhere (−0.18 ± 0.09). Fast ≈ exact except all-$w$ AVA.
- Pilot (all-$w$ canonical, one parameter at a time, 3 ICs): τ_w 200 → 1500 ms slows the rhythm 1.4 → 0.25–0.31 Hz, all runs valid (locking not yet checked). Most knobs barely move AVB's span.
- **Withdrawn:** drive-gradient "worm-length waves". Lead re-simulated: AVA g=+0.1 tail segments at ~1.0 Hz vs head 0.82 Hz, i.e. beating, not a wave. Genuine: AVB g=−0.05 head→tail ≈ +0.22 cycles over segments 0–3; mean-preserving positive tilt lengthens AVB's tail lead to ≈ −0.45.
- Worm frequencies (lit): agar crawling 0.30 Hz (Fang-Yen 2010); forward bimodal 0.47 / 0.17 Hz (Deng 2021); backward 0.20 Hz, range 0.08–0.44 (Haspel 2010).

## Next (ordered)
1. **Morning with Chris:** go through the collaborator update note in depth; turn open items into questions answerable by email (A scope, B wavelength, C HPC/Wulver; DA⊢⊣AS+1 removal; campaign code on `main`?).
2. Chris decides the per-segment locking criterion; `dev` round four on `hpc` adds it (+ re-annotate pilot rows), reviewer, then merge with Chris's OK.
3. Chris sets the score's fine print from the pilot (list below); then DE on Wulver.
4. Maps around each solution (= identifiability, Q6). Chris: phase reduction / PRC theory.

## Decisions waiting for Chris
1. **Locking:** each segment's own frequency within a tolerance of the body frequency, and enough of its swing at that frequency; windowed-P/A stationarity as a metric?
2. Detrend method (linear detrend → effective floor ≈ 0.106 Hz) vs none or a longer window.
3. Alternation threshold 0.25 (many runs sit at 0.20–0.27).
4. Drive-gradient mode: raw vs mean-preserving.
5. UI: count everywhere with out-of-band maximum, or drop from J (1 − R² overlaps).
6. Cycle-irregularity (cycle CV) term or threshold.
7. Ensemble K and mean vs worst.
8. Lower frequency band for AVA (backward ≈ 0.2 Hz).
9. Meeting decisions A–C (now by email / next week).

## Caveats to remember
- Valid ≠ coherent until the locking check exists; R² cannot see unlocked segments (fit to cumulative steps).
- AVA in the all-$w$ model is IC-, window- and rounding-sensitive; treat single AVA numbers as one draw.
- Round-two pilot rows carry the old metric hash: re-scoring works, `rerun` refuses.
- Chris prefers slow, plain-language walkthroughs with one figure; explain before asking for decisions.
- Wulver access unconfirmed.
