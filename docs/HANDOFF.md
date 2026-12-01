# Handoff log

Newest at the bottom. Format in `.claude/CLAUDE.md`.

## 2026-10-05 — Meeting prep: seven retellable findings and three decisions for 10/6
- What was done: wrote `docs/meetings/2026-10-06_prep.md` from the vault hub's 10/5 log entries, the literature map, the whole-animal paper note, the HPC campaign note, the two 10/5 figures and `docs/STATE.md`. Each finding has a sentence to say aloud, what it rests on, and its caveat.
- Result (tested scope): no new computation; it summarises the 10/5 results at canonical parameters (AVA single-run numbers are one draw).
- Why it matters: Chris must be able to explain each finding to collaborators on Tue 10/6 12:00.
- Say it to a collaborator: Rhythm needs pacemakers in the dorsal core; one AS–VA gap junction makes the tail lead; B-class proprioception fixes forward but hijacks backward; the wave is about 6× too short, so wavelength is now the main gap.
- Decisions needed (for the meeting, chosen by Chris): (A) paper scope, one whole-animal paper or the single-segment paper first; (B) wavelength as the main target ahead of direction; (C) HPC go-ahead, Wulver access, campaign code on `main`?
- Commits / branches / files: `docs/meetings/2026-10-06_prep.md`, this file (uncommitted on `testing`).

## 2026-10-05 — Scorer becomes configurable scaffolding; D−V is the output signal
- What was done: walked Chris through the `hpc` scorer and the reviewer's findings; Chris set defaults (not final choices) for each; brief `docs/briefs/2026-10-05_scorer_scaffolding.md` written; `dev` launched on `hpc` (from `7ede9bd`). Synthetic figure of the D−V harmonic problem: `media/2026-10-05_scorer_readout/dv_harmonic.png`.
- Result (tested scope): no new simulations by the lead. Literature check on the frequency floor: worm crawls at 0.30 Hz on agar (Fang-Yen 2010); forward crawling is bimodal, 0.47 and 0.17 Hz (Deng et al. 2021, eNeuro); backward with head glued down 0.20 Hz, range 0.08–0.44 (Haspel, O'Donovan & Hart 2010).
- Why it matters: the campaign needs a scorer whose choices can change without invalidating stored runs, and whose output is small enough to keep for millions of runs.
- Say it to a collaborator: Each simulation becomes one row of parameters and a few scalar scores, read from the dorsal-minus-ventral signal that will drive the body; interesting rows can be re-run exactly for detailed analysis.
- Decisions (Chris, 10/5; defaults, all configurable): UI only inside the P/A band; ensemble size chosen after a noise-floor measurement; analysis window = last 20 s of 30; rhythm floor 0.05 Hz; fast solver for search, exact for finalists (pending the noise floor); extra inter-segment gap weights left uncommitted (mechanism generic); rhythm and frequency from D−V, per-side frequency used only to flag alternation loss (D−V ≈ 2× side frequency). Principle: store parameters + scalars, no traces; rerun on demand.
- Decisions needed: ensemble K and mean vs worst (after noise floor); whether AVA's frequency band should differ from AVB's (backward crawling centres near 0.2 Hz, below the 0.25–0.6 band).
- Commits / branches / files: brief and figure (uncommitted on `testing`); dev work on `hpc`, pending review.

## 2026-10-05 — Optimize first, then map around solutions; scorer round one built but has three scoring holes
- What was done: `dev` built the scaffolding on `hpc` (9a146c4, 1fb3389, 3b498db): `ScoreConfig` with a hash in every row, one row of scalars per run (50 columns, ~450 B; 10^6 rows ≈ 450 MB CSV, 130 MB gzipped), `rerun(row)`, ensemble summary, generic per-pair inter-segment gap weights, D−V frequency rule with a harmonic flag, a noise-floor script. Lead reran the tests (129 pass, 6 slow reference tests pass) and the legacy reference (AVA −0.2124, AVB −0.2557, exact). `reviewer` ran; lead reproduced its top finding. Walked Chris through every part of the score and what each catches.
- Result (tested scope): noise floor, 7 starts each (rest, 4 random, 2 tiny perturbations), exact and fast solvers, canonical parameters: AVB P/A −0.253 ± 0.001 (all-$w$) and −0.232 ± 0.001 (AS+DA+DB+VD+VB); AVA +0.373 ± 0.009 in the reversing placement but −0.18 ± 0.09 (range 0.28, R² range 0.88) with $w$ everywhere. So AVA fragility belongs to the all-$w$ model, not to AVA. Fast and exact agree to about 4 digits except all-$w$ AVA. New defaults (20 s, D−V frequency): AVA −0.257, AVB −0.253.
- Reviewer, HIGH: (1) a slow drift with no oscillation is labelled rhythm at $f_{min}$ = 0.05 Hz in a 20 s window (one cycle is indistinguishable from drift); (2) the in-band UI gate makes J jump up when P/A enters the band, so a minimiser parks at the edge (outside the band 1 − R² still covers evenness, so the flaw is the jump). MED: rows reloaded from CSV score as failures (string and numpy booleans); the harmonic flag catches alternation loss only when the fundamentals cancel exactly in segment 0; rows don't record BLAS/numpy versions or platform; no config validation. LOW: hash depends on int vs float; one hash mixes metric and objective settings; gap-weight keys not canonical; κ-state change also affects gated nonzero-gain runs; stale docstrings. Holes in coverage: drift, in-phase sides, cycle-to-cycle irregularity (cycle CV recorded but not scored), start sensitivity (K = 1 default).
- Why it matters: the score is the optimizer's only notion of good; maps only describe their neighbourhood, and the current model is far from the worm.
- Say it to a collaborator: We'll find worm-like solutions first and map the parameter space around them, rather than mapping around a model that is still 6× too short; a small local pilot sweep comes first to test the pipeline and set the score's thresholds from real failures.
- Decisions (Chris, 10/5): **order changed**: (1) round-two fixes (plain bugs; drift guard as configurable detrend + minimum cycles + run length, default 30 s and 2 cycles; alternation loss flagged when *most* segments are closer to in-phase than antiphase, 2× test kept as backup, frequency from the segment with the largest D−V swing); (2) local pilot sweeps around the current model, one parameter at a time, both commands (~180 runs, ~10 min on 6 cores); (3) Chris sets the score's fine print from the pilot; (4) DE on the cluster; (5) maps around each solution found, which double as the identifiability analysis (Q6). Supersedes "Q1/Q2 sweeps first" in the HPC campaign note.
- Decisions needed: UI (count everywhere with the out-of-band maximum, or drop from the objective and keep as a recorded number, since 1 − R² overlaps); a cycle-irregularity term or threshold; ensemble K and mean vs worst; whether AVA's frequency band sits lower than AVB's. Round two not yet launched (waiting for Chris's go).
- Commits / branches / files: `hpc` at `3b498db` (not merged); noise floor in the `hpc` worktree at `results/campaign/noise_floor_2026-10-05/`; brief `docs/briefs/2026-10-05_scorer_scaffolding.md`; figure `media/2026-10-05_scorer_readout/dv_harmonic.png`.

## 2026-10-05 — Pilot: a drive gradient tilts the wave (AVA reaches worm-length backward); τ_w slows the rhythm to worm speed
- What was done: `dev` round two on `hpc` (abc484f, 51e7c5a, 17cee1f): drift guard (detrend + ≥ 2 cycles), majority alternation-loss flag, frequency from the largest-swing segment, CSV flag coercion, environment columns, config validation, split metric/objective hashes, UI options (default unchanged), pilot sweep script. Lead reran: 171 tests pass, 6 slow reference tests pass, legacy reference exact. Pilot: 14 parameters × 9 values × 3 ICs × both commands around the all-$w$ canonical model, 702 rows, ~64 min. `reviewer` ran on round two.
- Result (tested scope: one parameter at a time, all-$w$ canonical, 3 ICs, 20 s window; valid runs only): **drive gradient** (+ = more drive to the tail; total drive not held fixed, ×0.875 at −0.05, ×1.25 at +0.1): at −0.05, AVB +0.42 to +0.55 (head→tail, correct direction, no proprioception) and AVA +0.74 to +0.83 (wrong direction); at +0.1, AVA −0.91 to −1.18 (inside the worm backward band; 2 of 3 ICs valid), AVB −0.39 to −0.47. Gradients ≤ −0.1 fail under both commands. **τ_w** 200 → 1500 ms: frequency 1.4 → 0.31 Hz (AVA) / 0.25 Hz (AVB), all valid; AVB span shrinks −0.25 → −0.12. Other knobs barely move AVB's span; AVA carries most failures (58 alternation lost, 24 unwrap, 18 latched in G_syne, 6 silent in the drive sweeps). **Correction:** the first pilot figure averaged rejected runs; the AVA +1.1 at gradient −0.1 that the lead first reported was three unwrap-flagged runs.
- Why it matters: first worm-length wave in the model (AVA, backward); each command prefers the opposite gradient (hypothesis: AVB drive stronger anteriorly, AVA posteriorly); τ_w is the frequency knob for Q4.
- Say it to a collaborator: Tilting the command current along the body is the first knob that lengthens the wave to worm scale, and each command wants the opposite tilt; the recovery time sets the speed.
- Reviewer, round two: fixes hold. HIGH: figure plotted rejected runs (above). MED: dirty check narrowed to `src/`; linear detrending biases slow rhythms down (effective floor ≈ 0.106 Hz; no pilot run affected); drive-gradient confound with total drive; band/UI settings wrongly in the metric hash. LOW: penalty can be set below a valid J; coercion gaps; alternation threshold 0.25 sits on a populated edge (49 of 58 alternation-lost rows would have passed in round one).
- Decisions needed: detrend method (floor 0.106 Hz vs measuring without detrend); gradient mode (raw vs total drive held fixed; both being run); alternation threshold; plus the earlier UI / cycle-CV / K / AVA band.
- Commits / branches / files: `hpc` at `17cee1f`; round three launched (brief `docs/briefs/2026-10-05_scorer_round3.md`): figure fix, bug fixes, mean-preserving gradient option and sweep, kymograms. Pilot outputs in the `hpc` worktree at `results/campaign/pilot_sweep_2026-10-05/`.

## 2026-10-05 — Correction: the gradient "worm-length waves" were tail segments drifting out of lock, not travelling waves
- What was done: `dev` round three on `hpc` (7d194ba, b59bd91, 9641086, 990aaf1): pilot figure v2 (valid ICs only), repo-wide dirty check, UI gating moved out of stored metrics (metric/objective hash split now correct), penalty and coercion validation, `drive_gradient_mode` (`raw` default, `mean_preserving`), mean-preserving gradient sweep, kymograms. Lead reran: 191 tests pass, 6 slow reference tests pass, legacy reference exact. `reviewer` ran; lead re-simulated both headline runs.
- Result (tested scope: all-$w$ canonical, IC rest, last 20 s of 30 s): **the previous entry's gradient claims are withdrawn.** AVA raw $g=+0.1$ (P/A −0.94): per-segment D−V frequencies 0.819, 0.818, 1.005, 0.978, 0.963, 1.023 Hz — segments 2–5 run faster than the head and drift; adjacent cross-correlation lags sum to about −0.25 cycles, and windowed P/A swings from −0.97 to +0.37 (reviewer). AVB raw $g=-0.05$ (P/A +0.48): segments 0–3 lock at 0.683 Hz with a genuine head→tail wave of about +0.22 cycles; segments 4–5 are weak (fundamental 4.4 and 2.1 mV) and run at 0.586 Hz. Mean-preserving tilt: positive tilt lengthens AVB's existing tail lead to about −0.45 cycles over segments 1–5 (genuine; segment 0 unlocked); AVA under tilt is unlocked. Kept: τ_w slows the rhythm to 0.25–0.31 Hz (pilot; locking not yet checked there).
- Why it matters: the scorer counts a run as valid while segments oscillate at different frequencies, and R² cannot catch it (fit to cumulative steps). Any P/A from such a run is beating, not a wave. This is the scorer's biggest remaining hole.
- Say it to a collaborator: Tilting the drive mostly breaks the body into segments at different frequencies; the apparent long waves were drift between them, so we now need a per-segment frequency-locking check before trusting any wave length.
- Decisions needed (Chris): a per-segment locking criterion (each segment's own frequency within a tolerance of the body frequency, and enough of its swing at that frequency); whether to add windowed-P/A stationarity; plus detrend method, alternation threshold (AVA −0.05 runs sit at 0.20–0.23 against 0.25), gradient mode, UI, cycle CV, K, AVA band.
- Reviewer, round three, other: code fixes hold; kymograms re-simulated literal g=0.1 instead of reusing the sweep rows (g=0.10000000000000003), so AVA titles differ from the table (sensitivity); "undefined" failures lump silent and unlocked segments; figure counts unreadable; tests for A2/A3/A4 do fail on the old code (verified in a scratch clone).
- Commits / branches / files: `hpc` at `990aaf1`, not merged. Outputs in the `hpc` worktree: `results/campaign/pilot_sweep_2026-10-05/pilot_sweep_v2.png`, `results/campaign/pilot_gradient_mean_preserving_2026-10-05/`, `results/campaign/pilot_gradient_kymograms_2026-10-05/kymograms.png`.

## 2026-10-05 18:00 — End of day: scorer is sound plumbing but needs a locking check before any wave claim; meeting postponed a week
- What was done: meeting prep written (now the base for next week); three `dev` rounds on `hpc` (scaffolding → review fixes + pilot → fixes + gradient runs), each checked by the lead (tests, slow references, legacy numbers) and by `reviewer`; campaign order changed (optimize first, map around solutions); gradient result reported, then withdrawn after re-simulation.
- Result (tested scope): see the four entries above. Standing: τ_w slows the rhythm to worm speed in the all-$w$ model; AVA fragility belongs to the all-$w$ placement; scorer plumbing (rows, hashes, rerun, validation) verified. Withdrawn: drive-gradient long waves (unlocked segments).
- Why it matters: the optimizer will exploit any hole in the score; the locking hole is the one that produced today's false result.
- Say it to a collaborator: The scoring pipeline for the cluster runs is built and tested, and the first pilot already taught us to check that every body segment beats at the same frequency before believing a wave length.
- Decisions needed: per-segment locking criterion first; then the list in `docs/STATE.md`. Meeting postponed one week (Chris, via Vault); Chris's written note to collaborators on 10/6, to be discussed in depth in the morning and turned into email-resolvable questions.
- Commits / branches / files: `hpc` at `990aaf1` (not merged, not pushed). On `testing` this commit: `docs/STATE.md`, `docs/HANDOFF.md`, `docs/meetings/2026-10-06_prep.md`, `docs/briefs/` (four briefs). Not pushed.


## 2026-10-06 10:00 — Model provenance: the membrane is Yuval's, the pacemaker current $w$ is Chris's own addition
- What was done: walked Chris through the model equations as integrated (`src/segment.py`, `src/functions.py`, `src/settings.py`) and the literature each piece draws on; Chris supplied the provenance.
- Result (tested scope: provenance from Chris, not yet checked against the thesis text): membrane $f(V)$ and its constants ($L,T,H,m_1$–$m_4$, $C$, $g$) come unchanged from the thesis of Yuval (a collaborator's former student). The recovery current $w$ ($w_\infty=\beta(V-T)$ above threshold, $\tau_w\dot w = w_\infty - w$) is Chris's addition, made because there was too little inhibition and the network latched fully on; $\beta=1.03$ and $\tau_w=400$ ms were iterated by hand, not fitted. Synapses (graded sigmoid, conductance-based) and gap junctions (ohmic) are standard forms; $V_{\rm th}=-52$ mV was shifted from the source value. Connectivity: collaborators' matrices (2023 11-MN unit). Synaptic fatigue is computed but not used.
- Why it matters: every pacemaker-placement result is a claim about where a hand-built slow negative-feedback current must sit; the paper needs a biological reading of $w$ (e.g. a slow outward current; literature not yet searched) and robustness to its form. Chris is weighing a principled rebuild from the ground up and wants to ask the collaborators questions first.
- Say it to a collaborator: The membrane model is Yuval's; the slow recovery current that makes cells pacemake is our own addition, so we need to justify it biologically or show the results don't depend on its exact form.
- Decisions needed (Chris): rebuild from the ground up vs continue the current model; keep, justify or replace $w$; what to ask the collaborators before deciding. Open facts: thesis citation and file; the source $V_{\rm th}$ and why it moved.
- Commits / branches / files: this entry only (uncommitted on `testing`); drafts `docs/meetings/2026-10-06_collaborator_note_draft.md`, `docs/meetings/2026-10-06_locking_decision.md` (uncommitted).

## 2026-10-17 — Collaborator meeting set three follow-ups: summed D−V, $\beta \to g_w$, and an $E_{\rm inh}$ test
- What was done: the 10/7 questions email went out and the meeting took place (Chris). Takeaways turned into a `dev` brief (`docs/briefs/2026-10-17_meeting_followups.md`), job launched on branch `meeting-followups` from `testing` @ `96af2c9`.
- Result (tested scope): none yet; decisions only.
- Decisions made (Chris): (1) per segment, D−V = sum of the dorsal muscles − sum of the ventral muscles (was mean − mean); (2) rename the recovery slope $\beta$ to $g_w$; (3) test $E_{\rm inh} \in \{-50,-85,-100,-150\}$ mV, first on an isolated neuron held by a current step and hit by a 200 ms inhibitory conductance pulse, then in the whole network under the canonical protocol; (4) new branch from `testing`, `hpc` untouched.
- Why it matters: summing makes the D−V signal 3× larger, so phases and spans should not change but every mV threshold applied to it gets 3× easier to pass; $E_{\rm inh}=-50$ sits above rest and near $V_{\rm th}$, so there it acts as depolarizing shunt rather than hyperpolarizing inhibition.
- Say it to a collaborator: We're switching the dorsal–ventral readout to summed muscle activity, renaming $\beta$ to $g_w$, and testing how the inhibitory reversal potential shapes single cells and the whole network.
- Decisions needed: whether to rescale mV thresholds after the sum change (dev lists them); pulse amplitudes and current levels in the brief are lead defaults, open to change; what other meeting outcomes (checklist, rebuild vs continue, answers to the 13 questions) should be logged.
- Commits / branches / files: brief (uncommitted on `testing`); dev branch `meeting-followups` (in progress).

## 2026-10-17 — The AVA reference span (−0.212) is not a stable wave: it changes with the analysis window; AVB's is solid
- What was done: `dev` finished the meeting follow-ups on `meeting-followups` (c14832b brief, 48b0054 summed D−V, 5b9bb05 β→$g_w$, 90ae84e $E_{\rm inh}$ scripts + DEV_LOG). Lead: 78 tests pass; reran the whole-network $E_{\rm inh}$ sweep (identical to dev's table); reran AVA/AVB at −100 mV for 90 s with 15 s sub-windows. `reviewer` ran (findings F1–F6). Mechanical fix round sent back to `dev` (threshold list, one leftover mean site, rename leftovers, thread-variable block).
- Result (tested scope: whole network, passive muscles, canonical drives, exact rest, BDF reference tolerances):
  - Summing D−V leaves all phase metrics unchanged; references reproduce at 30 s (AVA −0.2124061, AVB −0.2557360).
  - **AVA at −100 (default):** span −0.212 at 30 s, −0.050 at 90 s; 15 s blocks of the 90 s run give +0.261, −0.035, −0.005; segments slip cycles (peak counts 13/13/12/13/14/12 over 15 s, reviewer). AVB: −0.257 in every block. So the AVA number is a snapshot of an irregular state, not a wave span.
  - $E_{\rm inh}$ sweep, 30 s (AVA / AVB span, cycles): −50: +0.073 / −0.124; −85: +0.008 / −0.244; −100: −0.212 / −0.256; −150: −0.200 / −0.296. AVB: a head→tail wave at every value, longer as $E_{\rm inh}$ gets more negative. AVA: −50 and −150 look stationary in 5 s blocks, but −85 has no wave (R² ≈ 0) and −150 has a double-peaked tail segment; the "locked" flag (2 % frequency spread) cannot certify locking.
  - Isolated neuron, 200 ms pulse: onset of oscillation 1.95 pA (up-ladder). For $E_{\rm inh} \le -85$ a pulse late in the cycle delays the next event by 0.25–0.35 cycle almost regardless of $E_{\rm inh}$ or amplitude (already at one synapse, 0.05 nS); mid-cycle it does almost nothing. At −50 the pulse depolarizes and advances the next event. No rebound spikes from rest at any value. Two pulse phases only, not a PRC.
- Why it matters: the CLAUDE.md AVA reference and every AVA control comparison built on it (knockout, placement rows) are window-dependent; AVB results stand. The frequency-spread lock test is not enough; lag stationarity across sub-windows is needed.
- Say it to a collaborator: The backward-command wave in the default model is not stable: its head-to-tail lag wanders over time, so only the forward-command wave is a solid reference; a more negative inhibitory reversal lengthens the forward wave.
- Decisions needed (Chris): what the AVA reference becomes (longer window, ensemble of windows and starts, or "no stable wave"); add a lag-stationarity locking test (sub-window lags) as the locking criterion; rescale mV thresholds after the sum change or not; leave the proprioception feedback as a mean (dev and reviewer agree it is model dynamics); merge `meeting-followups` into `testing` after the fix round.
- Commits / branches / files: `meeting-followups` @ 90ae84e (+ fix round pending), worktree `.claude/worktrees/agent-a5f561d097c544ae4`; outputs copied to main checkout `results/einh_2026-10-17/`. Root `CLAUDE.md` still says β (untracked; update on merge).

## 2026-10-17 — Chris parks the AVA-reference and locking questions until after the HPC runs
- What was done: `dev` fix round 5ba9bc7 (threshold list complete, last mean site summed, $g_w$ leftovers, BLAS block removed); lead checked: 78 tests pass, 30 s references unchanged.
- Result (tested scope): as in the previous entry.
- Decisions made (Chris): the open questions from today (what the AVA reference becomes, a lag-stationarity locking test, mV threshold rescaling, proprioception mean vs sum) wait until after the HPC runs.
- Say it to a collaborator: The backward-wave instability is noted and parked; we revisit it once the cluster runs are in.
- Decisions needed: merge of `meeting-followups` into `testing` (not yet asked separately).
- Commits / branches / files: `meeting-followups` @ 5ba9bc7, not merged, not pushed.

## 2026-10-17 — `meeting-followups` merged into `testing` and `hpc`; the campaign scorer now uses summed D−V and $g_w$
- What was done (Chris's OK in session): merged `meeting-followups` into `testing` (c5fe38d); merged `testing` into `hpc` (f60b7b5; DEV_LOG add/add conflict resolved by keeping both logs) and renamed the campaign's `beta` to $g_w$ (`CampaignParams.g_w`, row column `p_g_w`, pilot sweep key) in a separate commit. Root `CLAUDE.md` (untracked) and `docs/model/model_equations.tex` (untracked) updated to $g_w$; CLAUDE.md reference line now notes summed D−V and that the AVA number is a regression value, not a stable wave.
- Result (tested scope): `testing` 78 tests pass. `hpc` 192 fast pass; with `DOO_SLOW=1` 198 pass, 1 skipped (needs pandas), including the 30 s reference runs. The campaign scorer takes its muscle traces from `wave_tools.muscle_traces`, so it picks up the summed D−V with no code change.
- Why it matters: the HPC runs will use the meeting's D−V definition and naming. Two side effects: `rhythm_pp_mv = 5.0` (`src/campaign/config.py:75`, D−V swing needed to count as rhythm) is now 3× easier to pass; the 10/5 pilot rows were scored with the mean-based D−V, so their amplitude columns are not comparable with new runs (phases and spans are).
- Say it to a collaborator: The cluster code now uses summed dorsal-minus-ventral muscle activity and the new $g_w$ name, and all regression checks still pass.
- Decisions needed (Chris, before HPC runs): keep `rhythm_pp_mv` at 5 mV on the summed signal or raise it to 15.
- Commits / branches / files: `testing` @ c5fe38d (+ this docs commit); `hpc` @ the rename commit after f60b7b5. Nothing pushed. Agent worktree `.claude/worktrees/agent-a5f561d097c544ae4` can be removed.

## 2026-10-17 — Decision: rewrite the HPC path as a small fast core; archive the rest
- What was done: Chris asked for a concise, efficient, readable codebase for the HPC runs. Brief `docs/briefs/2026-10-17_core_rewrite.md`; `dev` launched on branch `core-rewrite` from `hpc` @ c30b47e (tag `pre-rewrite` marks the old code).
- Result (tested scope): none yet. Baseline: ~5.7k lines in `src/` (1.4k campaign), 12k in 66 experiment scripts; the model RHS exists in five places; a 30 s whole-network run takes 13–17 s (8 s on the opt-in analytic Jacobian).
- Decisions made (Chris): scope = HPC core (one model with analytic Jacobian, one protocol, metrics + scorer, Wulver entry point) + archive the old experiments; acceptance = AVB span exact (−0.2557 ± 1e-4), AVA judged as an ensemble over starts and windows; speed = NumPy + sparse analytic Jacobian, no new dependencies. Metric definitions and thresholds unchanged.
- Say it to a collaborator: We're collapsing the code to one model and one scoring pipeline for the cluster runs, checked against the old code, and archiving the exploratory scripts.
- Decisions needed: none new; `rhythm_pp_mv` (5 vs 15 mV) still open before HPC runs.
- Commits / branches / files: brief (this commit); `core-rewrite` in progress.

## 2026-10-17 — The core rewrite reproduces the model exactly, runs ~2.5× faster in ~1/10 of the code, and is ready to merge
- What was done: `dev` built `core-rewrite` (from `hpc` @ c30b47e, tag `pre-rewrite`; commits b164f7e…2510ee8, fix round 6a9b891): `src/model.py` (frozen `Params`, RHS + sparse analytic Jacobian), `src/simulate.py`, `src/metrics.py`, `src/score.py`, `run_campaign.py` + `scripts/wulver_array.sh`; old experiments, modules and tests moved to `archive/`. `reviewer` ran (physics sound; plumbing issues fixed in 6a9b891). Lead reran tests, AVB, timing, and a `run_campaign` smoke test (bad cell, renamed column, good run, resubmit).
- Result (tested scope: whole network, canonical protocol, this Mac, single thread):
  - RHS equals the archived campaign model to 1e-10 at random states across all features; Jacobian matches finite differences (reviewer also checked line by line).
  - AVB span −0.25574 (reference −0.2557). One 30 s run: 6–6.6 s vs 13.7–16.7 s (2.3–2.6×).
  - Pilot rows rerun: AVB 24/24 classes agree, spans within 0.009; AVA 13/14 (the one change is a latched row whose D−V swing, now 3×, clears `rhythm_pp_mv` = 5). Amplitudes ×3.000 (sum vs mean).
  - AVA single exact-rest run −0.328 (old −0.212); ensembles of 6 starts overlap but are wide (60 s mean −0.08 old vs −0.25 new), n too small to say more.
  - Non-archive code ~20.5k → ~1.9k lines; 47 fast tests pass (49 with `DOO_SLOW=1`).
  - `run_campaign` validates the whole table first, never overwrites, turns row failures into error rows, records BLAS threads = 1.
- Why it matters: the HPC campaign can run on one small audited code path at about half the cost per run.
- Say it to a collaborator: The cluster code is now one model and one scoring pipeline, checked equation by equation against the old code, and it runs about two and a half times faster.
- Decisions needed (Chris): merge `core-rewrite` (into `hpc`, then `testing`?); analysis window 20 s (scorer default) vs 15 s (reference); `rhythm_pp_mv` 5 vs 15 mV; SLURM template untested on Wulver (account/partition/module placeholders).
- Commits / branches / files: `core-rewrite` @ 6a9b891, not merged, not pushed; outputs `results/core_rewrite_2026-10-17/` (main checkout).

## 2026-10-17 — Core merged into `hpc` and `testing`; the rhythm threshold barely matters, and the one run it flips is an unlocked head
- What was done (Chris's OK): `hpc` fast-forwarded to `core-rewrite` (6a9b891); `hpc` merged into `testing` (9949087), 47 tests pass. Root `CLAUDE.md` (untracked) rewritten for the core layout; reference now AVB −0.2557 only, AVA as an ensemble. Chris's untracked 10/7 scripts (`spike_shape.py`, `freeze_recovery.py`) moved to `archive/experiments/activity_analysis/` (still untracked). Analysis window: **last 20 s** (Chris). Figure `results/rhythm_threshold_2026-10-17/rhythm_threshold.png` (script beside it).
- Result (tested scope: 702 pilot runs of 10/5, amplitudes ×3 for the summed D−V; two fresh runs on the core):
  - The D−V swing distribution has a wide gap: rhythmic runs at 20–100 mV, the rest below 2 mV; only 3 of 702 runs fall between 5 and 15 mV, so 5 vs 15 changes almost nothing.
  - The run that changed class (G_syne 0.11 nS, AVA): segments 1–5 oscillate at 0.34 Hz with a 17 mV fundamental swing each, but segment 0 runs at 1.06 Hz and has ~0 swing at the body frequency, which pulls the six-segment mean to 14.3 mV. Its span is undefined (NaN), so the objective penalizes it anyway.
- Why it matters: the threshold is not where the risk is; unlocked segments are (again). Same lesson as 10/5 and today's AVA finding.
- Say it to a collaborator: The rhythm cut-off hardly matters because rhythmic and non-rhythmic runs are far apart; the borderline case is a head segment beating at three times the body frequency.
- Decisions needed (Chris): `rhythm_pp_mv` 5 or 15 (either is defensible on this data); per-segment locking test (parked until after HPC, but this is the third case).
- Commits / branches / files: `testing` @ 9949087 (+ this entry), `hpc` @ 6a9b891. Nothing pushed.

## 2026-10-17 — Rhythm threshold set to 15 mV on the summed D−V
- What was done: Chris chose `rhythm_pp_mv` = 15 mV (the old 5 mV standard on the 3-muscle mean). `src/metrics.py` default and its test updated on `hpc` (00d99dd), merged into `testing` (58ce722).
- Result (tested scope): 47 fast tests pass; 49 with `DOO_SLOW=1` (canonical AVB still rhythm, span −0.2557). On the 10/5 pilot only 3 of 702 runs lie between 5 and 15 mV, so the choice reclassifies almost nothing; the metric hash changes, so rows scored before this commit need re-scoring, not `rerun`.
- Why it matters: the HPC runs use the same physical standard for "rhythm" as before the sum change.
- Say it to a collaborator: A run counts as rhythmic only if its dorsal–ventral swing is at least 15 mV summed over the three muscles per side.
- Decisions needed: none new.
- Commits / branches / files: `hpc` @ 00d99dd, `testing` @ 58ce722. Nothing pushed.

## 2026-10-17 — simple-worm runs locally, and Chris has run it on Wulver: the body model is ready to wire into the optimization loop
- What was done: checked the installed `simple_worm` (Ranner, gitlab tom-ranner/simple-worm @ 584e955) and the old pipeline `Code/simple-worm-scripts-main/forward_model.py`; ran a 3 s test locally.
- Result (tested scope: this Mac, N = 95, dt = 0.01 s, default material parameters, K = 10): FEniCS 2019 works once the env's `PKG_CONFIG_PATH` is set (the vault's "fails locally" was a path issue); controls must go through `ControlsNumpy(...).to_fenics(worm)`. A clean head→tail curvature wave (amplitude 10, 1.5 waves per body, 0.5 Hz) moved the body 0.54 body lengths toward the head in 3 s (direction right; speed uncalibrated). Cost 7.9 s wall per 3 s of body time (may include JIT), i.e. ~50 s per 20 s run, ~8× the neural simulation. Chris: simple-worm already ran on Wulver last time; he will set it up there.
- Why it matters: the body is the expensive stage, so the loop design (body on every evaluation vs a fictive screen first) decides campaign cost.
- Say it to a collaborator: The mechanical worm model runs in our environment and on the cluster; next we decide how neural output becomes body curvature and what the body is scored on.
- Decisions needed (Chris): one-stage vs two-stage loop; D−V → curvature mapping (interpolation 6 → 95 points, gain, muscle low-pass, sign); body score (speed along the commanded direction, wavelength, efficiency).
- Commits / branches / files: none.

## 2026-10-27 — First HPC rounds vary seven parameters only: G_syne, G_syni, one G_gap, I_AVA, I_AVB, tau_w, g_w
- What was done: walked Chris through the HPC status and `src/model.py` section by section; Chris set the scope of the first campaign rounds.
- Result (tested scope): no code run; decision only.
- Decisions made (Chris): free parameters are $G_{syne}$, $G_{syni}$, one gap conductance ($G_{gap,intra} = G_{gap,inter}$, tied), $I_{AVA}$, $I_{AVB}$, $\tau_w$, $g_w$. Held at defaults: proprioception off ($g_B = g_A = 0$), drive gradient 0, motif and per-pair gap weights 1, $E_{inh} = -100$ mV, gating off, placement = all neuron classes. By convention only: the code keeps the other features (tested) and nothing enforces the set; the DE runner (not yet built) must write one $G_{gap}$ into both fields.
- Why it matters: a 7-dimensional search is cheap enough to run first and keeps the result interpretable; fancier features come later.
- Say it to a collaborator: The first cluster runs search only the synaptic and gap conductances, the two command drives and the two recovery parameters; everything else stays at the published defaults.
- Decisions needed (Chris): search bounds for each of the seven parameters (memory notes $g_w \ge 1.0$ as a floor); everything listed in the 10/27 status review (DE runner, Wulver smoke job, body stage).
- Commits / branches / files: this entry on `testing`.

## 2026-10-27 — Under AVB the default model's wave runs tail→head, the wrong way; the campaign is meant to fix that
- What was done: walked Chris through `src/metrics.py`; checked the P/A sign on a synthetic wave (each segment 100 ms behind the one in front, 0.5 Hz): span +0.25, so **positive P/A = head leads**.
- Result (tested scope: sign convention only; no new simulation): the AVB reference −0.2557 means the tail leads, opposite to the forward target band (+1.24 to +1.63). Chris confirms this is the known state of the model, and the optimization is expected to reverse it. **Correction:** the 10/17 entries that call AVB "a head→tail wave" have the direction wrong; their numbers stand.
- Why it matters: the AVB P/A term starts about 1.5 cycles outside its band. Each step is capped by `unwrap_limit` = 0.4 cycle (a larger step fails the run), while the top of the AVB band needs a mean step of 0.33, so a solution near the top of the band with uneven steps can be rejected as failed.
- Say it to a collaborator: In the default model the forward command's wave runs backward (tail to head); finding conductances that turn it around is the first job of the search.
- Decisions needed (Chris): none new. Noted for later: `cycle_cv` uses the strongest segment, while the metrics docstring says segment 0 (doc fix or code fix).
- Commits / branches / files: this entry on `testing`.

## 2026-11-03 — First DE runs: scipy DE, log box default ÷4…×4 over the seven parameters, K = 3 (mean), population 20
- What was done: walked Chris through `score.py` and `run_campaign.py`; agreed that the missing piece is the optimizer and that it wraps `score.objective` with `scipy.optimize.differential_evolution` (scipy 1.13) without changing model, metrics or scorer.
- Result (tested scope): no code run; decisions only.
- Decisions made (Chris):
  - Search box: each of $G_{syne}, G_{syni}, G_{gap}, I_{AVA}, I_{AVB}, \tau_w, g_w$ from default ÷ 4 to default × 4, searched in log scale; $g_w$ floored at 1.0 (segment-level floor). Ranges: $G_{syne}$ 0.0175–0.28, $G_{syni}$ 0.0125–0.20, $G_{gap}$ 0.0075–0.12 nS; $I_{AVA}$ 0.75–12, $I_{AVB}$ 0.63–10 pA; $\tau_w$ 100–1600 ms; $g_w$ 1.0–4.1 nS. Reason for ×4: the 10/5 pilot needed $\tau_w \approx 1500$ ms to bring the rhythm into 0.25–0.6 Hz.
  - Ensemble: K = 3 starts per parameter set and command (rest + rand seeds 1, 2), aggregated by the mean.
  - Population: 20 per generation (as in past runs), passed as an explicit initial population that includes the default point.
- Lead proposals (defaults, not decided): polish off; every evaluation logged to disk as it happens; resume from the last saved population; split each generation into its 20 × 2 × 3 = 120 simulations across cores so K = 3 costs little wall time.
- Why it matters: this fixes what the first DE run searches and how noisy its score is.
- Say it to a collaborator: The first optimization searches the conductances, drives and recovery parameters within a factor of four of their defaults, scoring each candidate from three starting states.
- Decisions needed (Chris): number of generations / stopping rule; cores per Wulver job (depends on allocation).
- Commits / branches / files: this entry on `testing`.

## 2026-11-03 — A Wulver smoke test is ready and passes locally; `dev` is building the DE runner
- What was done: brief `docs/briefs/2026-11-03_de_runner.md` (Chris's DE settings; lead defaults rand1bin, F 0.5, CR 0.7 from the lab's `DiffEvo.py`, polish off, vectorized fan-out); `dev` launched on `de-runner` from `testing` @ f8eddc0. Lead wrote `scripts/wulver_smoke.sh` (account `diekman`, `module load wulver` + `Miniforge3` as in `Code/Celegans_HPC/submit.sh`): environment and scipy ≥ 1.9 check, `DOO_SLOW=1` tests, a 2-row campaign, 4 parallel 30 s runs.
- Result (tested scope: this Mac, `module`/`conda` stubbed, 4 cores): all steps OK in 85 s; 49 tests pass incl. the AVB reference; campaign rows AVB P/A −0.2533 (20 s window), AVA −0.3196, 6–7 s per run; 4 parallel runs 7.2 s each (vs ~6 s alone).
- Why it matters: one 30-minute job tells us whether Wulver's environment runs the core and how fast, before any DE time is spent.
- Say it to a collaborator: We have a short test job for the cluster and the optimizer is being built.
- Decisions needed: none new. Caveat: `environment.yml` is a macOS-arm64 export and cannot be rebuilt on Wulver; the smoke test assumes Chris's existing Wulver env `simple-worm-scripts`.
- Commits / branches / files: `testing` @ f8eddc0; `de-runner` in progress.

## 2026-11-03 — The DE runner is built and checked: scores equal `score.objective`, resume works, ~113 s per full generation on 8 cores
- What was done: `dev` built `run_de.py`, `scripts/wulver_de.sh`, `tests/test_de.py` on `de-runner` (6fd4c71; `src/` unchanged). Lead review found the saved population diverged from scipy's (scipy swaps the best member into slot 0 every generation; the runner did not), which broke gen files and resume but not the in-process DE; fixed in 350be7a with a test against `res.population`. Lead checked: the new test fails with the swap removed and passes with it; fast suite 50 passed, 2 skipped. No `reviewer` (no change to model, metrics or claims).
- Result (tested scope: this Mac, 8 cores; dry runs with 3–6 s configs; one full-length generation):
  - Runner J equals `score.objective(..., ensemble_k=3)` exactly at two points; mapping, dry run (108 rows), resume and never-overwrite checks pass.
  - One generation (20 candidates × 2 commands × 3 starts = 120 runs of 30 s): 113 s wall, 7.4 s per run. Generation time comes in waves of 120 / cores; 40, 60 or 120 cores waste nothing.
  - Generation 0 (default + 19 Latin-hypercube points in the ÷4…×4 box): the default passes all 6 runs (AVB −0.25 ×3; AVA −0.26, −0.17, −0.10). Of 120 runs 31 pass; 46 silent, 23 latched, 20 fail a flag (alternation 10, harmonic 5, unwrap 3, too few cycles 1, undefined 1); 17/20 candidates fail at least one command.
- Lead defaults in the runner: rand1bin, mutation 0.5, recombination 0.7 (lab `DiffEvo.py`), polish off, maxiter 100, tol 0.01 (scipy), seed 0; resume reseeds (not bit-identical to an uninterrupted run).
- Why it matters: the optimizer is ready for Wulver once the smoke test passes there.
- Say it to a collaborator: The optimizer runs locally, scores candidates exactly as the scoring code does, and survives being stopped and restarted; one generation takes about two minutes on eight cores.
- Decisions needed (Chris): merge `de-runner` into `testing`; stopping rule (tol 0.01 vs 0, generation count); cores per Wulver job; whether to narrow the drive ranges if early generations are mostly silent.
- Commits / branches / files: `de-runner` @ 350be7a (worktree `.claude/worktrees/agent-afb8549e9f0e8f2c1`), not merged, not pushed. Dry-run outputs there under `results/de_runner_2026-11-03/` were made before the fix (gen files not scipy-consistent); disposable.

## 2026-11-03 — A 3-generation local DE run works end to end at full length; a separate `doo` environment is ready for Wulver
- What was done: merged `de-runner` into `testing` (772d37c, Chris's OK); ran `run_de.py` locally (30 s runs, pop 20, K = 3, initial + 2 generations, 8 workers; `results/de_local_2026-11-03/`). Added `environment-doo.yml` (Python 3.9, numpy 1.26.4, scipy 1.13.1, threadpoolctl 3.6.0, pytest, matplotlib-base 3.8.0); the three Wulver scripts now activate `doo`; README and the (untracked) root CLAUDE.md updated.
- Result (tested scope: this Mac):
  - DE: 360 rows logged; 118–149 s per generation; best J stays at the default point (2.50) over 3 generations; candidates with finite J (no failed command) grow 3 → 7 → 8 of 20; about 30 of 120 runs pass each generation (failures mostly silent or latched). Three generations only test the machinery, not the optimization.
  - `doo` built from the file on macOS; `DOO_SLOW=1` suite 52 passed. Without matplotlib the 24 equivalence tests are silently skipped (the archived model imports it), hence matplotlib-base in the file. Not yet built on Linux.
- Why it matters: the optimizer and its environment are ready for the Wulver smoke test.
- Say it to a collaborator: The optimizer runs end to end on full-length simulations, and we have a small portable environment for the cluster.
- Decisions needed (Chris): stopping rule (tol 0.01 vs 0, generation count); cores per Wulver job (40/60/120 divide a generation evenly).
- Commits / branches / files: `testing` @ 772d37c (merge), 0333d27 (env), + this commit. Nothing pushed.

## 2026-11-03 — Body mapping set for first tests: smooth 6 → 95 interpolation, ±1 scaling, positive D−V = dorsal bending; muscle activation model to be researched
- What was done: checked `simple_worm/worm.py`: the input is a preferred curvature $\alpha(u,t)$ at the N = 95 body points (out-of-plane terms 0); the bending moment is $m = A(\kappa - \alpha)$ + damping, so the active torque is $A\alpha$. The old pipeline fed 95 × 400 files ($dt$ = 0.05 s), smooth along the body and scaled to ±1, directly as $\alpha$; the script that built them is not in `simple-worm-scripts-main/`.
- Decisions made (Chris): (1) smooth interpolation 6 → 95; (2) scale to ±1 for initial testing, as before; (3) positive D−V = dorsal bending (dorsal muscle more depolarized than ventral); (4) muscle activation: look into C. elegans muscle models (Chris's first pass: calcium as first-order decay plus influx driven by electrical activity) before choosing a time filter. First HPC runs are fictive only; simple-worm comes after (open loop, on the best solutions).
- Still to check: the rod's sign convention (which sign of $\alpha$ bends dorsally) before trusting any direction result.
- Say it to a collaborator: The body model will take the six dorsal-minus-ventral signals, interpolated smoothly along the body and scaled to ±1, as the curvature the muscles try to impose; how muscle activation filters the voltage is still to be modelled.
- Decisions needed (Chris): DE stopping rule (tol 0.01 vs 0); muscle activation model after the literature check.
- Commits / branches / files: this entry on `testing`.

## 2026-11-03 — The Wulver smoke test passes; the first fictive DE run is submitted
- What was done (Chris, on Wulver): created the `doo` environment (conda via `eval "$(conda shell.bash hook)"`; `conda init` fails there because the base install is read-only), ran `scripts/wulver_smoke.sh` (passed), submitted `scripts/wulver_de.sh` (suggested: 40 cores, 1000M per core, 4 h, `--maxiter 100 --tol 0`).
- Result (tested scope: Chris's report; lead has not seen the logs): environment, test suite incl. the AVB reference, campaign runner and parallel runs work in a Wulver job. Per-run timing not yet recorded.
- Why it matters: the first optimization over the seven parameters is running on the cluster.
- Say it to a collaborator: The cluster setup checks out and the first optimization run is going.
- Decisions needed: none new.
- Commits / branches / files: this entry on `testing`. Nothing pushed (Wulver copy via rsync).

## 2026-11-03 — Wulver runs the core at ~2.3× the Mac's time per run; AVB matches the Mac exactly, AVA does not
- Result (tested scope: Wulver smoke job 1482962, node n0006, `doo` env, openblas 0.3.34): one 30 s run 13.7–15.3 s alone, 16.4–17.0 s with 4 in parallel (Mac 6–7 s); AVB P/A −0.2533 (= Mac), AVA −0.3302 (Mac −0.3196; AVA's known rounding/BLAS sensitivity). At 40 cores a DE generation ≈ 50 s, 100 generations ≈ 1.5 h. Only 28 tests ran: the env predates matplotlib-base, so the 24 equivalence tests were skipped (fix: `conda install -n doo -c conda-forge matplotlib-base=3.8.0`). Commit stamp `c1665b1+dirty`; cause unknown (`git status` on Wulver).
- Why it matters: compare AVA across machines only as ensembles; rerun Wulver rows on Wulver. Chris will rerun DE results locally to check consistency.
- Commits / branches / files: this entry.

## 2026-11-03 18:00 — The Wulver DE best point reverses AVB's wave (head leads) but its span is ~1/4 of the worm's
- What was done: lead reran Chris's Wulver DE best point locally (Mac, simple-worm-scripts env), K = 3 starts (rest, rand 1–2), both commands; plotted D−V traces and kymograms (`results/best_check_2026-11-03/best_traces.png`, gitignored). Point: G_syne 0.0422, G_syni 0.1853, G_gap 0.0235, I_AVA 3.83, I_AVB 4.41, τ_w 1139, g_w 1.295.
- Result (tested scope: local Mac, 3 starts, last 20 s of 30 s): J = 1.323 (default 2.50); all 6 runs pass (rhythm, no flags). AVB: P/A +0.22 / +0.23 / +0.48 (head → tail, the right direction, short of the 1.24–1.63 band), f 0.53–0.55 Hz, cycle CV 0.15–0.22 (irregular). AVA: P/A −0.68 / −1.59 / −0.56 (start-dependent; one start overshoots the band), f 0.52–0.53 Hz. The UI term never counts (P/A is never inside its band). G_syni sits at 0.185, near the box edge 0.20.
- Why it matters: first evidence that the fictive optimization can flip AVB's direction without proprioception; the remaining gap is span, not sign.
- Say it to a collaborator: The optimizer found settings where the forward command drives a head-to-tail wave, but the wave covers about a quarter of the worm's body phase span.
- Machine check: Wulver reported J = 1.3242 for the same point; local J = 1.3230 (agree to 0.1%, not bit-identical; AVA is the rounding-sensitive command).
- Decisions needed: whether to widen the G_syni bound; whether AVB's cycle irregularity needs a term.
- Commits / branches / files: this entry only.

## 2026-11-03 18:30 — Meeting handout proposes optimizing on locomotion, and the equations note now matches the summed D−V
- What was done: (1) Meeting handout `docs/meetings/2026-11-03_optimization_objective.pdf` (9f6338a, refocused e99f50f), led by locomotion. Arm L optimizes body output (distance along the commanded direction, speed, body wavelength and frequency, efficiency; terms not chosen) and records fictive metrics; Arm F is the fictive DE now on Wulver, with locomotion measured afterwards on its best sets. Both share parameters, box, population, starts and seeds; a 2×2 optimized-on × measured-on table. Cost estimate: Arm L ≈ 13 core-min per evaluation vs 1.5 (≈ 4 h vs 0.5 h per 100 generations on 120 cores; the body time is an estimate, not timed on Wulver). Six discussion questions; fictive loss and scoring code kept as reference. (2) `docs/model/model_equations.tex` (untracked, PDF rebuilt): §2.2 renamed "Muscle Voltage Mechanics / Muscle Activation"; muscle time constant $\tau_m = C/(g\,m_1)$ (10 ms) stated; output now $D_s = \sum_{\mathrm{DM}(s)} V_i - \sum_{\mathrm{VM}(s)} V_i$ (the 1/3 removed), matching `src/metrics.py`.
- Result (tested scope): documents only; no simulations.
- Why it matters: the 2023 draft scored fictive output against worm targets; with simple-worm we can score crawling directly, and comparing the arms tests whether fictive targets predict locomotion.
- Say it to a collaborator: We propose optimizing the circuit for how well the simulated worm crawls, and comparing that with optimizing the fictive pattern.
- Decisions needed (Chris, after the meeting): locomotion loss terms and targets; ±1 scaling vs a fixed gain; muscle activation model; fair comparison (equal generations vs equal compute); wavelength target; rod sign check before Arm L.
- Commits / branches / files: 9f6338a, e99f50f (PDF on testing); `docs/model/` is still untracked.

## 2026-11-03 19:00 — simple-worm runs locally, and the DE best point crawls the right way under both commands, very slowly
- What was done: simple-worm imports once the env's `bin/` is on PATH (the earlier DOLFIN pkg-config error was PATH only). Fed the best point's D−V (rest start, last 20 s) into the rod: 6 segment centres → 95 points by natural cubic spline, scaled to ±1 by the global max, positive = dorsal, rod dt 0.05 with 1 rod time unit ASSUMED = 1 s, u = 0 = head = segment 0. Figure `results/best_check_2026-11-03/best_body.png` (gitignored). Sanity: a prescribed head→tail sine wave moves the rod toward u = 0, so a head→tail wave drives it head-first.
- Result (tested scope: one start, ±1 scaling, assumed time unit): AVB +0.054 L in 20 s (forward), AVA −0.074 L (backward); paths nearly straight. Speed ≈ 0.003 L/s; the body barely bends (|α| ≤ 1 per L). Rod time ≈ 10–13 s wall per 20 s run on the Mac.
- Why it matters: direction is right for both commands without proprioception; the size of the motion is set by the ±1 scaling and the time unit, which are not yet decided.
- Say it to a collaborator: Fed into the mechanical worm, the optimized circuit crawls forward under AVB and backward under AVA, but only a few percent of a body length.
- Decisions needed: amplitude mapping (±1 vs worm-like amplitude vs fixed gain); rod time unit; locomotion loss terms; wider DE box.
- Commits / branches / files: none (Chris: don't commit).

## 2026-11-03 19:45 — At worm-like amplitude the best point crawls at about 30% of worm speed, the right way under both commands
- What was done: Chris chose ×10 box, worm-like amplitude, loss A (directed speed) now and bands later. Added `--box` to `run_de.py` (default 4; recorded in run.json; resume reads it, old runs → 4); DE tests pass; dry run + resume at `--box 10` checked (uncommitted). Sourced crawling kinematics: Shen et al. 2011 (arXiv 1112.1118, Table 1, opened): U 0.26 mm/s, A 0.10 mm, λ 0.79 mm, c 0.38 mm/s, U/c 0.67, Cn/Ct 9.4 (simple-worm default K = 10 matches); Fang-Yen 2010 Table 1 (opened via PMC): crawling 0.30 Hz, λ 0.65 L. Peak curvature of a sine with A, λ: $\kappa L = A(2\pi/\lambda)^2 L \approx 6.3$ for L ≈ 1 mm (derived, assumes L = 1 mm). Reran the body with peak |α| = 6.3/L (`best_body_amp6.3.png`).
- Result (tested scope: one start, rod time unit ASSUMED = 1 s): AVB +1.51 L in 20 s (0.076 L/s, forward); AVA −1.96 L (0.098 L/s, backward) on a curving path. Worm ≈ 0.26 L/s. Body wave covers ~0.3 cycles (fictive P/A), so the wave is ~3 L long and its slip efficiency is low (≈ 0.05 vs worm 0.67, rough).
- Why it matters: the body model rewards a shorter wavelength directly; the fictive span gap shows up as slow crawling.
- Say it to a collaborator: With worm-like bending the optimized circuit crawls forward and backward at about a third of the worm's speed, slowed by too long a body wave.
- Decisions needed: rod time unit; pop size for the ×10 box; whether Arm L uses K = 10 (agar-like).
- Commits / branches / files: none (Chris: don't commit); `run_de.py` modified in the main checkout.

## 2026-11-06 — In the first Wulver DE, only the 3 best fictive points crawl forward; AVA's in-band spans crawl worst
- What was done: Chris's Wulver results copied into `results/` (nested copy flattened: `de_2026-11-04/`, `wulver_smoke_1482751/`, `wulver_smoke_1482962/`). DE: pop 20, 100 generations, tol 0, seed 0, commit c1665b1+dirty. Ran the 10 best members of the final population (rest start) through the fictive metrics and simple-worm at peak |α| = 6.3/L, rod time unit ASSUMED 1 s (`results/de_2026-11-04/top10_body_amp6.3.json`).
- Result (tested scope: one start, one run, 10 points): best J 1.3242 found at generation 41–50, no improvement over the last 50 generations while the population median fell 2.07 → 1.66 (not converged). Ranks 0–2 (J 1.32–1.53): AVB P/A +0.27 to +0.48, crawl forward 0.054–0.076 L/s; ranks 3–9 (J 1.58–1.66): AVB P/A −0.07 to −0.17, no net motion (|v| ≤ 0.02 L/s, straightness ≤ 0.15). AVA crawls backward in 9 of 10 (up to 0.098 L/s), but the 3 points with AVA P/A inside the worm band (−1.45 to −1.54) crawl slowest (0–0.024 L/s). Correlation of J with summed directed speed over these 10: r = −0.90. Worm ≈ 0.26 L/s.
- Why it matters: within this run the fictive score and crawling agree on ranking, but the fictive target for AVA's span does not buy faster backward crawling here; possible cause: 6 segments sample a 1.5-cycle wave at 4 points per wavelength, so the spline input may distort it (unchecked).
- Say it to a collaborator: Only the points where AVB's wave runs head to tail crawl forward, and hitting the worm's backward span did not make the model crawl backward faster.
- Decisions needed: whether the ×10 run should also run longer (no improvement in its last 50 generations); whether to check the 6-segment interpolation before trusting body results for large spans.
- Commits / branches / files: none (Chris: don't commit).

## 2026-11-06 — The 6-segment → body spline halves crawling speed at worm-like spans; holding the ends fixes it
- What was done: Chris started the ×10 fictive DE on Wulver (`--box 10`, run_de.py rsynced to /project/diekman/cba25/doo) and plans to resume the first run (`--resume --maxiter 100 --tol 0`). Lead tested the body mapping on known travelling waves (span P over segments 0..5, peak 6.3/L, 0.5 Hz): spline field vs truth and rod speed (`results/interp_check_2026-11-06/`, scripts + results.txt; gitignored). Scripts of all body checks saved next to their outputs (`results/*/scripts/`).
- Result (tested scope: synthetic sine waves, one frequency, rod time unit assumed 1 s): extrapolating the natural spline past the end segment centres (first and last 1/12 L) overshoots up to 1.82× at P = 1.5 and 2.30× at P = 2.0; rescaling to the global peak then shrinks the rest of the body: rod speed 0.070 vs true 0.128 at P = 1.5 (0.020 vs 0.084 at P = 2.0). Holding the ends at the end-segment values: 0.123 vs 0.128 at P = 1.5, 0.074 vs 0.084 at P = 2.0, within 4% up to P = 1.5. Separately, the true wave itself crawls half as fast at P = 1.5 (λ ≈ 0.56 L, near the worm's 0.65 L) as at P ≈ 1, at fixed peak curvature.
- Why it matters: the 11/06 top-10 finding "AVA's in-band spans crawl worst" is partly a mapping artifact; rerun with ends held is in progress.
- Say it to a collaborator: Our first mapping from six segments to the body exaggerated the head and tail bends for short waves, which slowed the simulated worm; holding the ends fixes it.
- Decisions needed (Chris): adopt "ends held" as the mapping (lead's recommendation) or phasor (amplitude/phase) interpolation; the rod time unit.
- Commits / branches / files: none (Chris: don't commit).

## 2026-11-06 — With the ends held, the top-10 ranking stands, and AVA's in-band spans still crawl slowest
- What was done: reran the 10 best points of the first Wulver DE through the body with the ends held (`results/de_2026-11-04/top10_body_amp6.3_clamped.json`; script `results/de_2026-11-04/scripts/top_body_clamp.py`). Same fictive runs (P/A identical), rest start, peak 6.3/L, rod time unit assumed 1 s.
- Result (tested scope: one start, 10 points): speeds mostly rise. Best point AVB 0.076 → 0.100 L/s, AVA 0.098 → 0.117 L/s. AVB: only ranks 0–2 (P/A +0.27 to +0.48) crawl forward (0.064–0.100 L/s); ranks 3–9 ≤ 0.026 L/s, straightness ≤ 0.21. AVA: the three points with P/A in the worm band (−1.45 to −1.54) are still slowest (0.022, 0.050, −0.001 L/s) against 0.078–0.117 for P/A ≈ −0.68; the earlier finding survives, weaker. Correlation of fictive J with summed directed speed: r = −0.78 (was −0.90); AVB alone −0.93, AVA alone −0.44.
- Why it matters: in this rod, at fixed peak curvature, the worm's own wavelength crawls slower than a longer wave (consistent with the synthetic check); a fictive target on span and a locomotion target on speed can pull in different directions, which is what the Arm L vs Arm F comparison should show.
- Say it to a collaborator: Correcting the body mapping speeds the simulated worm up but does not change which circuits crawl; matching the worm's backward wave length still does not make the model crawl backward faster.
- Decisions needed: mapping (ends held recommended); rod time unit; whether peak curvature should be fixed or vary with wavelength (the worm's A/λ is roughly constant, Shen 2011: λ/A ≈ 7.8).
- Commits / branches / files: none (Chris: don't commit).

## 2026-11-06 — Driving the body from all 18 muscle positions changes little for the best points, and makes wrong-way AVB waves crawl backward
- What was done: Chris asked whether the three muscles per side carry separate information. They do: distinct inputs per muscle (segment 0: DM1 ← AS1, DA, DB; DM2 ← AS2, DA, DB; DM3 ← AS2, DB + next segment's AS, DA; VM1 ← VB1, VA1; VM2 ← both VB, VA; VM3 ← VB2, VA2; inhibition DD to all DM, VD1/VD2 split), and at the best point they differ by up to 0.16 cycles (AVB) and 0.3 cycles (AVA) in phase and up to 3× in amplitude within a segment. Chris: index order should be anatomical; connections stay as they are (not symmetric by design). Body test with each muscle at its own position, u = (3s + j + 0.5)/18, D−V_j = DM_j − VM_j, ends held, peak 6.3/L (`top10_body_amp6.3_18pt.json`, script `scripts/top_body_18pt.py`). Anatomy check (Haspel & O'Donovan 2011, PMC3221003, text only; figures unread): a unit is 12 motoneurons + 12 muscle cells = 6 positions after merging near-symmetric L/R pairs (matches 3 DM + 3 VM); muscles placed by AP midpoint; the muscles in the units span 0.15–0.85 of body length (head/neck muscles are driven by head motoneurons). Within-unit muscle order not verifiable from the text (Fig. 7 needed); the wiring is consistent with index order = head first.
- Result (tested scope: one start, 10 points, whole-body placement 0–1, rod time unit assumed 1 s): top 3 points change ≤ 11% (best AVB 0.100 → 0.089, AVA 0.117 → 0.109 L/s). AVB points with P/A < 0 now crawl backward or not at all (rank 5 −0.051, rank 7 −0.026, rank 8 −0.017 L/s) instead of a slight forward drift. AVA in-band points still slowest (0.017, 0.033, 0.000). Correlation of J with summed speed r = −0.87 (AVB −0.84, AVA −0.68).
- Why it matters: using all 18 muscles removes most of the interpolation dependence with no smoothing choice, and the body's direction now follows the sign of the fictive wave.
- Say it to a collaborator: Feeding the body from every muscle instead of segment sums barely changes the best circuits but makes the direction of crawling follow the direction of the neural wave.
- Decisions needed (Chris): 18-position vs 6-segment input; body placement over 0–1 vs anatomical 0.15–0.85 with head/tail held or zero (lead leans 0.15–0.85, held); confirm in-unit muscle order from Haspel & O'Donovan Fig. 7.
- Commits / branches / files: none (Chris: don't commit).

## 2026-11-06 — Decision: body input = 18 muscle positions over 0.15–0.85 L, head and tail held (B); straight ends (C) recorded alongside
- What was done: decision with Chris. Body input uses every muscle at its own position over the anatomical span 0.15–0.85 L (Haspel & O'Donovan 2011), index order = head first, connections unchanged (asymmetric by design).
- Decisions made (Chris): default ending = B, head and tail held at the end muscles' values (in worm videos the head and tail do move; if ambiguous, B). C (head and tail straight) is evaluated alongside B for the fictive-run candidates; the choice for any locomotion-optimization runs is made from that comparison.
- Decisions needed: in-unit muscle order still to confirm from Haspel & O'Donovan Fig. 7.
- Commits / branches / files: none (Chris: don't commit).

## 2026-11-06 — Head and tail held (B) vs straight (C) give the same paths; C is 10–25% slower and no straighter
- What was done: 10 best points of the first Wulver DE, 18 muscle positions over 0.15–0.85 L, ends B (held) and C (straight), peak 6.3/L, rest start (`top10_body_amp6.3_18pt_anat_{held,zero}.json` + `_traj.npz`; figure `paths_anat_held_vs_zero.png`; scripts `top_body_18pt_anat.py`, `plot_paths.py`, all in `results/de_2026-11-04/`).
- Result (tested scope: one start, 10 points, rod time unit assumed 1 s): B top 3: AVB 0.059–0.081, AVA 0.061–0.079 L/s (vs whole-body placement 0.061–0.089 / 0.070–0.109). C is 10–25% slower on the top points with the same path shapes; straightness differs by ≤ 0.1 (no "keeps it in line" effect). AVB points with a tail-first fictive wave (ranks 4, 5, 7, 8, 9) crawl backward (−0.019 to −0.048 L/s) and turn about 90° over 20 s with the body curled; rank 5 AVA holds a growing static S-bend and barely moves. Correlation of J with summed speed: B −0.80, C −0.82.
- Why it matters: the ending choice barely matters for ranking; the persistent turning in some runs suggests a mean D−V offset (dorsal and ventral muscle amplitudes are unequal) acting as a steady bend; the body input is not detrended (unchecked).
- Say it to a collaborator: Whether the head and tail bend makes little difference; the circuits that crawl, crawl the right way, and the ones with a backwards wave reverse and curl.
- Decisions needed: whether the body input should have its mean D−V removed (a steering bias is biologically possible, so this is a modelling choice).
- Commits / branches / files: none (Chris: don't commit).

## 2026-11-09 — The ×4 DE keeps improving after 200 generations (best J 1.042); the ×10 run (pop 40) stalled at 1.818 after 100
- What was done: Chris resumed `de_2026-11-04` (×4 box, pop 20, `--resume --maxiter 100 --tol 0`, finished gen 200) and the ×10 run `de_box10_2026-11-06` (box 10, pop 40, first 100 generations done; resume submitted 11/09) and rsynced both. Lead summarised convergence and broke the best points down by command and start; figure `results/de_compare_2026-11-09/convergence.png` (script beside it; gitignored).
- Result (tested scope: fictive J only, K = 3 starts, 30 s, last 20 s):
  - ×4: best 1.3242 → 1.1695 (gen 116) → 1.0420 (gen 170); median 1.66 → 1.38, still falling; not converged. Best: G_syne 0.0412, G_syni 0.178, G_gap 0.0206, I_AVA 3.13, I_AVB 3.96, τ_w 1210, g_w 1.19, near the earlier best. G_syni sits within 5% (log) of the ×4 upper edge 0.20.
  - Best ×4 point by command: AVA P/A −0.50 to −0.66 (just short of the band [−1.43, −0.71]), f ≈ 0.41 Hz, $R^2$ 0.90–0.94, J_c 0.18–0.32; AVB P/A +0.51 to +0.69 (band [1.24, 1.63]), f ≈ 0.45 Hz, J_c 0.71–0.88. AVB's short wave is most of the remaining cost. The body test must be rerun on this point before claiming better locomotion.
  - ×10: best 1.8175 at gen 46, flat for 54 generations; median 2.18; population still spread (log s.d. 0.5–1.1 per parameter). Its best has AVB P/A ≈ +0.04 (near-synchronous) and AVA inconsistent across starts (−0.26, −1.37, −0.41).
- Why it matters: the bigger box has not found anything better yet; the ×4 optimum may be pinned by the G_syni bound.
- Say it to a collaborator: Running the original search twice as long cut the cost from 1.32 to 1.04, though the forward wave is still too short; the ten-times-wider search is still exploring.
- Decisions needed: whether to extend the ×4 box in G_syni only (or resume ×4 again); whether ×10 needs more generations or a different strategy; body test of the new best (B, C alongside) before any locomotion claim.
- Commits / branches / files: none (Chris: don't commit). `results/de_2026-11-04` (gen 0–200, `run_resume_1.json`), `results/de_box10_2026-11-06` (gen 0–100), `results/de_compare_2026-11-09/`.
- Decision (Chris, 11/09): let both runs go another 100 generations unchanged (×4 → gen 300, ×10 → gen 200); revisit the box and strategy only if the picture stays the same.

## 2026-11-09 — A better fictive score did not give a better crawler: the new ×4 best (J 1.042) crawls slower than the old one (J 1.324)
- What was done: body test (rest start, 18 muscle positions over 0.15–0.85 L, peak 6.3/L, B held with C zero alongside, 20 s) on the best member of the latest saved generation of each run: ×4 gen 200 and ×10 gen 100. Compared with the old ×4 best (gen 100, earlier run). Script `results/de_compare_2026-11-09/scripts/best_body.py` (the 11/06 anatomical script, best member only), figure `best_paths.png`, JSONs and trajectories beside it (gitignored).
- Result (one rest start each; rod time unit assumed 1 s; speeds in L/s in the commanded direction, B / C):

  | Point | J | AVB P/A | AVB v | AVB straight | AVA P/A | AVA v | AVA straight |
  |---|---|---|---|---|---|---|---|
  | ×4 gen 100 | 1.324 | +0.48 | 0.076 / 0.064 | 0.59 / 0.62 | −0.68 | 0.079 / 0.067 | 0.71 / 0.71 |
  | ×4 gen 200 | 1.042 | +0.51 | 0.025 / 0.021 | 0.33 / 0.34 | −0.66 | 0.045 / 0.037 | 0.71 / 0.73 |
  | ×10 gen 100 | 1.818 | +0.04 | 0.012 / 0.018 | 0.15 / 0.29 | −0.41 | 0.098 / 0.064 | 0.86 / 0.79 |

  - New ×4 best: same wave spans as the old best, but AVB is 3× slower with a curving path and AVA about half as fast.
  - ×10 best: AVB swings the body in place (near-synchronous wave); AVA is the fastest of the three (0.098 L/s) despite the worst J.
  - C is again slower than B, except ×10 AVB.
- Why it matters: at the top of the population the fictive objective no longer ranks locomotion; the −0.8 correlation over the top-10 was across a wide spread of points. Optimizing J further may not improve crawling. Unexplained: why equal P/A and frequency give a 3× speed difference (candidates, unchecked: wave shape along the body, amplitude profile, mean D−V offset).
- Say it to a collaborator: Pushing the fictive score down from 1.32 to 1.04 made the simulated worm crawl slower, so the fictive score alone is not enough to select for locomotion.
- Decisions needed: whether to add a locomotion term (loss A) or a body check to the selection; whether to diagnose the speed difference first (one start, so check other starts before trusting the 3×).
- Commits / branches / files: none (uncommitted). `results/de_compare_2026-11-09/`.

## 2026-11-09 — After another 100 generations the ×4 best is unchanged (1.042) and the ×10 best (1.770) is a different regime that does not crawl
- What was done: Chris ran the second resume of both runs (×4 → gen 300, `run_resume_2.json`; ×10 → gen 200, `run_resume_1.json`) and rsynced them. Lead redrew convergence (`results/de_compare_2026-11-09/round3/convergence.png`), broke the new ×10 best down by start, and body-tested it (same script and settings as the previous entry; outputs in `round3/`).
- Result (tested scope: fictive J with K = 3 starts; body with one rest start):
  - ×4: best still 1.0420 (last improvement gen 170, none in 130 generations); median 1.38 → 1.24, population contracting (log s.d. ≤ 0.12 except G_gap 0.36). Best still at the G_syni upper edge.
  - ×10: best 1.8175 → 1.7702 (gen 169); median 2.18 → 1.95. New best: G_syne 0.318, G_syni 0.327, G_gap 0.039, I_AVA 7.72, I_AVB 0.90, τ_w 1840, g_w 6.91, far from the ×4 optimum. All 3 starts agree. AVA: P/A −0.66, f 0.80 Hz (above the 0.6 band edge), D−V amplitude 116 mV p-p; AVB: P/A −0.09 (slightly wrong way), f 0.21 Hz, J_c 1.45.
  - Body of the new ×10 best: AVA 0.015 / 0.011 L/s (B / C), straightness 0.09 / 0.08; AVB −0.006 / −0.009 L/s. It barely moves.
- Why it matters: the ×4 search has settled; the ×10 search is still finding fictive improvements that are worse crawlers, confirming the previous entry: lower J does not select for locomotion.
- Say it to a collaborator: Another hundred generations didn't change the best fictive point, and the wider search's new best scores better but hardly moves the worm.
- Decisions needed: (as before) add a locomotion term or body screen to selection; whether to widen G_syni; whether the ×10 run is worth continuing.
- Commits / branches / files: none (uncommitted). `results/de_compare_2026-11-09/round3/`.

## 2026-11-10 — A 9-slide PowerPoint summarises the HPC searches and the body results
- What was done: built `docs/meetings/2026-11-10_hpc_update.pptx` from `docs/meetings/2026-11-10_deck/build_deck.js` (pptxgenjs; native line and bar charts from `convergence.json` and the 11/09 body JSONs; paths figure `best_paths_B.png` from `results/de_compare_2026-11-09/scripts/plot_best_paths_B.py`). Validated, and rendered through PowerPoint to check layout.
- Result (tested scope): documents only; numbers are those of the 11/09 entries.
- Say it to a collaborator: A short deck shows that lowering the fictive score stopped improving how the simulated worm crawls.
- Decisions needed: Chris to review wording; whether to also publish a shareable page.
- Commits / branches / files: none (uncommitted).

## 2026-11-10 — An internal detail page collects every number from the HPC searches and body tests
- What was done: published a private claude.ai page, "DoO HPC Search Notes" (https://claude.ai/artifact/1kcAaT1LmhUCyjnEjraJiW), owner-only. Source `docs/meetings/2026-11-10_page/` (index.html with the convergence and best-point data embedded, figures in img/). Contents: state, timeline, parameter ranges, cost definition and failure rules, interactive convergence chart, best points with weighted cost terms and every start, body pipeline, mapping checks, body results, decisions, caveats, files and Wulver commands. Breakdown computed from `evals.csv`.
- Result (tested scope): documents only. New detail found while building it: from the J 1.324 to the J 1.042 point, AVB's span term falls 0.93 → 0.66, but AVB's D−V antiphase term doubles (0.047 → 0.099) and AVB's frequency drops from ~0.54 to ~0.45 Hz (candidates for the speed loss, unchecked). Correction: in log space the ×10 box is ~35× the ×4 box's volume (not "10⁷" as said in chat on 11/09); deck speaker note fixed.
- Say it to a collaborator: n/a (internal).
- Decisions needed: none new.
- Commits / branches / files: none (uncommitted).

## 2026-11-10 — The deck now has one slide per cost term; the UI term is the raw unevenness, not a distance to the worm's value
- What was done: added slides 4–8 to `docs/meetings/2026-11-10_hpc_update.pptx` (generator `docs/meetings/2026-11-10_deck/build_deck.js`): span, D−V antiphase, frequency, straightness, unevenness. Each gives what it measures, how it is computed (from `src/metrics.py`, `src/score.py`), target, weight and a picture: number lines with the bands and best points, an antiphase illustration, and the lag and step-share charts of the J 1.042 point's AVB rest run (steps 0.034, 0.010, 0.201, 0.257, 0.005; R² 0.886; UI 0.21). Validated and rendered through PowerPoint.
- Result (tested scope): documents only. Correction: the UI term in J is min(UI, 0.4), gated to P/A inside its band; it is not a distance to 0.012 / 0.041. Those are the worm's values (Anwar 2023 draft), not targets in the code. Slide 3 and the detail page said otherwise; both fixed.
- Say it to a collaborator: n/a.
- Decisions needed: whether UI should be scored as a distance to the worm's value instead of minimised (Chris).
- Commits / branches / files: none (uncommitted).

## 2026-11-10 — Kymograms show why the bests crawl differently, and the mean D−V offset is too small to explain the turning
- What was done: Chris: keep the UI term as it is (minimised, capped, gated in band). Added a kymogram slide (slide 13) to the deck: D−V at the 18 muscle positions, rest start, first 8 s of the scored window, raw (not detrended), for the ×4 gen-100, ×4 gen-200 and ×10 gen-100 bests under AVB and AVA. Script `results/de_compare_2026-11-09/scripts/kymograms.py`, figure `kymograms.png` (copied to the deck folder).
- Result (tested scope: one rest start per point, visual reading plus mean D−V per position):
  - ×10 gen-100 AVB: vertical stripes, all positions bend together (P/A +0.04), matching the in-place swinging.
  - ×4 gen-200 AVB: the front half (to ~0.6 L) is nearly in step and the lag builds behind it, matching the step shares 7/2/40/51/1%; the J 1.324 point's stripes slant more evenly.
  - ×4 AVA panels: within-segment muscles differ strongly (blocky, interleaved rows).
  - Mean D−V per position: −1.9 to +3.2 mV, with the third muscle of each segment at +1.5 to +3 mV and the others near 0, against swings of 10–18 mV. The "steady-bend offset" explanation for turning (11/06) looks weak; not tested in the rod.
- Say it to a collaborator: Plotting the muscle signal along the body shows the slower crawler's wave piles up in the back half, and the forward ×10 point has no travelling wave at all.
- Decisions needed: none new.
- Commits / branches / files: none (uncommitted).
- Follow-up (same day): the paths and kymogram slides were replaced by one slide per command (slides 12 AVB, 13 AVA), each row a best point with its kymogram beside its body path (ends held). Script `results/de_compare_2026-11-09/scripts/kymo_paths.py`, figures `kymo_paths_AVB.png`, `kymo_paths_AVA.png`. Deck is 15 slides.
- Follow-up (same day): added slide 11, a table of the presented points' parameters (default, ×4 and ×10 ranges, ×4 gen 100, ×4 gen 200–300, ×10 gen 100, ×10 gen 200, with J); G_syni marked where within 5% (log) of the ×4 upper limit. Deck is 16 slides.
- Follow-up (same day): relabelled the final points by their most recent generation, "×4 gen 300 (final)" and "×10 gen 200 (final)", in the deck (table, speed chart, kymogram figures, wording) and on the detail page. Checked: the ×4 best at gen 300 is identical to the gen-200 best (J 1.0420, same vector; found at gen 170); `kymo_paths.py` now loads gen 300.
- Follow-up (same day): kymogram slides 13–14 now have a fourth row, the ×10 final (gen 200) point. Its AVB D−V is bursting: ~44 mV bursts about every 9–9.5 s (scored window bursts at ~0, 9, 18 s), nearly quiet between, yet the score reports f = 0.213 Hz for it (harmonic or fundamental-measure issue? unchecked). Worth checking before trusting the ×10 final's frequency term.

## 2026-11-30 — Kymograms now cover the full 20 s scored window, the same window that drives the body
- What was done: Chris: switch the kymograms from 8 s to 20 s. `results/de_compare_2026-11-09/scripts/kymo_paths.py` now draws the whole scored window (WIN 20 s); figures regenerated and copied to the deck folder; slide 13–14 text updated. Deck rebuilt, validated and rendered through PowerPoint (scratchpad build tools reinstalled after the break).
- Result (tested scope: same rest-start runs as before): the ×10 final AVB kymogram now shows all three bursts (~0, 9.5, 19 s), each sweeping the body almost at once; the other rows show 8–11 cycles. Nothing else changed.
- Say it to a collaborator: n/a.
- Decisions needed: none new (frequency reading of the ×10 final point still unchecked).
- Commits / branches / files: none (uncommitted).

## 2026-11-30 — Each cost-term slide now shows its equation and why the term was chosen; the weights have no recorded rationale
- What was done: slides 4–8 rebuilt with three parts on the left: what the term measures, its equation (from `src/metrics.py`, `src/score.py`; rendered by `docs/meetings/2026-11-10_deck/make_equations.py` into `eq/`), and "why this term" with sources; target and weight below. Rationale taken from the vault note "The DoO HPC campaign asks six targeted questions…" (10/5 design: design aims Δ_DV < 0.1, R² ≥ 0.9; UI gated in band to avoid the 1/(P/A) blow-up, matching the draft), the 10/5 scorer brief (UI cap 0.4 keeps valid runs below the penalty), the Anwar 2023 draft (P/A bands, UI worm values), and the frequency sources (Fang-Yen 2010, Deng 2021, Haspel 2010). Validated and rendered through PowerPoint.
- Result (tested scope): documents only. Finding: the weights (1, 1, 0.5, 0.5, 5) are the 10/5 design defaults with no derivation recorded; that note planned to report results under a second weighting, which has not been done.
- Say it to a collaborator: Each part of the score is now shown with its formula and the reason it is there.
- Decisions needed (Chris): a stated reason for the weights, or the planned second-weighting check.
- Commits / branches / files: none (uncommitted).

## 2026-11-30 — Even weights rank candidates almost the same overall, but change the leaders, and none of the new leaders crawls better
- What was done: Chris: no recorded reason for the weights (1, 1, 0.5, 0.5, 5); "no reason to bias one part at this point", re-score with even weights. `results/weights_check_2026-11-30/scripts/rescore.py` re-scored every simulated candidate of both searches from the metrics stored in `evals.csv` with `score.command_objective` under `ScoreConfig(weights=(1,1,1,1,1))` (no new simulations); check: under the default config every row reproduces the stored J_c. Outputs `rescore.json`, `x4_all_candidates.csv`, `x10_all_candidates.csv`. Body test (rest start, 18 positions, peak 6.3/L, B and C) of the top 3 even-weight ×4 points (`scripts/body_points.py`, `x4_eventop_*`). Deck: new slide 13 with the table; term slides 4–8 now say "search weight w (working default, not tuned)".
- Result (tested scope: re-ranking of visited points only; body = one rest start, B):
  - Rank correlation default vs even, candidates without a failed command: ×4 0.980 (4,489), ×10 0.985 (2,612).
  - ×4: even-weight best is the gen-116 point (J 1.170 → 1.030; G_syne 0.0461, G_syni 0.130, G_gap 0.0618, I_AVA 4.15, I_AVB 4.64, τ_w 1424, g_w 1.68). AVB P/A +0.60 yet the body backs up under AVB (−0.066 L/s, straightness 0.44); AVA P/A −1.37 (in band) crawls 0.016 L/s. Second (gen 280, J 1.145 → 1.044): AVB P/A +0.85 (longest forward span seen) but 0.003 L/s; AVA 0.054. Third (gen 293): AVB 0.033, AVA 0.064. The ×4 final drops to rank 4 (J_even 1.132); the best crawler (×4 gen 100) ranks 69 (J_even 1.443).
  - ×10: even-weight best is the ×10 gen-100 point (J_even 1.851); the ×10 final drops to rank 484 (J_even 2.055).
- Why it matters: which point we call "best" depends on the untuned weights, while the finding that lower fictive J does not select better crawlers holds under both weightings. Longer forward spans (+0.60, +0.85) did not crawl faster here; the gen-116 point's reverse crawl under a head-first wave is unexplained (one start).
- Say it to a collaborator: Re-weighting the score evenly changes which circuit comes out on top, but none of the new leaders crawls better, so the gap between the fictive score and locomotion is not a weighting artefact.
- Decisions needed (Chris): whether future searches use even weights (his remark suggests so; not confirmed); the locomotion term/screen; why a head-first wave can back the body up.
- Commits / branches / files: none (uncommitted). `results/weights_check_2026-11-30/`.

## 2026-11-30 — Plan for the night: even-weight 500-generation runs on Wulver, a viscosity sweep, and an analysis pipeline for HPC solutions
- What was done: decisions with Chris and setup.
  - Even-weight fictive runs: `configs/score_even_weights.json` (ScoreConfig, K = 3, weights (1,1,1,1,1); objective hash 6598cf45f0e4), commands in `docs/wulver_commands.md`: ×4 box pop 20 and ×10 box pop 40, 500 generations each, `--tol 0`, seed 0, 40 cores, 24 h (estimates ~7 h and ~13–14 h).
  - Ends: Chris recalls a collaborator asking for the head kept straight (C); no record found in the repo. Both B and C are kept in every body test.
  - Viscosity sweep (local, running): simple-worm drag ratio K = 1.5, 2, 3, 4, 5, 6.5, 8, 10 (water → agar; Chris: only that range, gradually) for ×4 gen 100, ×4 final, ×10 gen 100, ×10 final, both commands, B and C (`results/viscosity_2026-11-30/`).
  - Analysis pipeline: `dev` building on branch `analysis-pipeline` from 4d98870 per `docs/briefs/2026-11-30_analysis_pipeline.md` (body module, cell ablation behind a default-off parameter, `analyze_solution.py` with baseline, ablation, pacemaker, drive and viscosity tests).
  - Locomotion-only search: deferred (Chris). Blocker: FEniCS not in the Wulver `doo` env.
- Result (tested scope): config round-trips through `config_from_dict` (weights 1, K 3, metric hash unchanged). Nothing else run yet.
- Decisions needed: none new tonight.
- Commits / branches / files: none on `testing` (uncommitted: configs/, docs/wulver_commands.md, the brief).

## 2026-11-30 — In the body model, crawling speed falls steadily from agar to water, and the ranking of the presented points mostly holds
- What was done: viscosity sweep, `results/viscosity_2026-11-30/` (script `scripts/viscosity.py`, plot `speed_vs_K.png`, JSON + trajectories per point and command). simple-worm drag ratio K (normal / tangential drag) = 1.5, 2, 3, 4, 5, 6.5, 8, 10; ×4 gen 100, ×4 final, ×10 gen 100, ×10 final; both commands; ends held (B) and zero (C); same mapping as before (rest start, 18 positions, peak 6.3/L). K = 10 reproduces the earlier body numbers.
- Result (tested scope: one rest start, open loop, fixed neural pattern; K is the only drag setting varied, absolute drag and time unit fixed):
  - Speeds (B, L/s, K 1.5 → 10): ×4 gen 100 AVB 0.003 → 0.076, AVA 0.005 → 0.079; ×4 final AVB 0.001 → 0.025, AVA 0.002 → 0.045. At water-like K all points move < 0.006 L/s, 15–30× slower than at K = 10.
  - Ranking: ×4 gen 100 is fastest forward at every K; backward, ×10 gen 100 overtakes it only above K ≈ 6.
  - Wrong-way motion at low K: ×10 gen 100 under AVB goes backward for K 2–6.5 (to −0.009 B, −0.011 C); ×10 final under AVA goes the wrong way for K 1.5–5 with ends held (to −0.019), not with ends zero.
  - Ends zero (C) is slower than held (B) for the crawling points at every K.
- Why it matters: in this rod, thrust comes from the drag anisotropy, so an unchanged open-loop pattern barely moves in water. Real worms switch gait in water (higher frequency, longer wave), which an open-loop test cannot show.
- Say it to a collaborator: With the circuit's pattern held fixed, the simulated worm slows almost to a stop as the surroundings go from agar to water, and the best agar crawler stays the best forward crawler throughout.
- Decisions needed: whether "viscosity" should also vary the absolute drag (time scale), not only K; whether the water case needs its own frequency target (gait change).
- Commits / branches / files: none (uncommitted).

## 2026-11-30 — The analysis pipeline for HPC solutions is built and passes its checks; body speeds of non-rhythmic runs are artefacts until a guard is added
- What was done: `dev` built branch `analysis-pipeline` (1edff01 body module + `Params.ablate`; cf6f2d9 `analyze_solution.py`; 740c48c DEV_LOG), worktree `.claude/worktrees/agent-adabe55a6aed2f69e`. Tests: baseline, ablation (each neuron class removed: clamped and cut from chemical and gap coupling), pacemaker (each class loses w), drive (I_AVA / I_AVB × 0.25…4, 9 steps), viscosity (K 1.5…10), each with fictive metrics and body (B and C, rest start). Ran on the ×4 gen-100 point: `results/analysis_pipeline_2026-11-30/gen100_x4/` (~18 min, 6 workers). Lead review gate: read the model diff, reran the fast suite (59 passed, 2 skipped) and the slow reference (3 passed, AVB −0.2557 unchanged); `reviewer` running.
- Result (tested scope: one point, rest start for body): body module reproduces AVB +0.0761, AVA +0.0787 L/s; baseline J 1.3230 (DE 1.3242, the known Mac/Wulver difference). Ablation: the forward crawl survives only VB, DD or DB removal (AVB vH +0.025, +0.015, +0.008); DA removal gives −0.138. Drive: AVA valid only at ×1; AVB crawls forward only at ×1 (rhythm ×0.5–×2). Viscosity matches the standalone sweep.
- Open: the body input is rescaled to peak 6.3/L regardless of amplitude, so silent, latched or failed runs give meaningless speeds (correction after review: the silent AVB drive ×0.354 row is −6.25e-05 L/s, not −6.25; silent runs give small, plausible-looking speeds from a frozen rescaled bend). Body speeds of all 22 flagged rows (ablation, pacemaker, drive; listed by the reviewer) are not meaningful until a guard exists.
- Decisions needed (Chris): the guard rule (e.g. no body run unless the run is a valid rhythm, or scale by a fixed gain instead of peak); merge `analysis-pipeline` into `testing` after review.
- Commits / branches / files: branch `analysis-pipeline` (not merged, not pushed).
- Review (`reviewer`, same day): default model bit-identical (rhs, jac); ablation correct in rhs and Jacobian (finite-difference check); body port exact. Findings: F1 high, `p_ablate` enters the DE/campaign CSV columns, so resuming an old DE run on merged code would shift every metric column after `p_gap_weights` (Wulver runs are safe while Wulver keeps its current code); F2 ablated cells were clamped at their initial state, random under rand starts, which can mislabel runs as latched; F4 22 flagged rows have meaningless body speeds; small issues F5–F9. `dev` asked to fix F1, F2, F5, F6 and the DEV_LOG claim; body guard waits for Chris.
- Fix round (same day): `analysis-pipeline` now at 541ce36 (f3c7ae1 F1: `ablate` kept out of the DE/campaign CSV schema; ee471b2 F2: ablated cells start at rest under any IC; 97345eb F5/F6; 541ce36 DEV_LOG correction). Lead recheck: full suite with DOO_SLOW=1, 63 passed; the DE results header built from the branch's `ROW_COLUMNS` equals the existing `results/de_2026-11-04/evals.csv` header exactly. Dev: 32 rand-start ablation runs, none labelled latched. Still open: body guard (Chris), then rerun the ×4 gen-100 analysis and ask to merge.
- Wulver (same night): Chris submitted both even-weight runs (`results/de_even_x4_2026-11-30`, `results/de_even_x10_2026-11-30`, 500 generations each, per `docs/wulver_commands.md`). Job ids not recorded here. Wulver keeps its current code until both finish (the `analysis-pipeline` branch is not copied there).

## 2026-11-30 — With the rhythm guard, the ×4 gen-100 point's forward crawl breaks under every class ablation and every change of AVB drive
- What was done: Chris chose the guard: simple-worm runs only for a valid rhythm (no failure reason); skipped rows have NaN speeds and a `body_skipped` reason. `dev` 8cff2d5 on `analysis-pipeline`; reran all five tests on `results/de_2026-11-04/gen_0100.npz:0` into `results/analysis_pipeline_2026-11-30/gen100_x4_guarded/` (unguarded `gen100_x4` kept). Lead check: fast suite 62 passed, 2 skipped (dev: 64 with DOO_SLOW=1); in every CSV no body ran for a failed row; skips: ablation 3, pacemaker 7, drive 12, viscosity 0.
- Result (tested scope: one point, rest start for body, ends held; L/s in the commanded direction; intact AVB 0.076, AVA 0.079):
  - Ablation, AVB: no class can be removed without losing most of the forward crawl. Best: −VB 0.025 (P/A +0.26), −DD 0.015, −DB 0.008; −DA reverses it (−0.138, P/A −0.31, 0.85 Hz), −VA −0.043.
  - Ablation, AVA: −VB 0.024, −VA 0.008, −AS 0.002, −DA −0.005 (P/A −1.07, in band, yet still); −VD moves the wrong way (−0.070, P/A +0.49). −DB, −DD unwrap_flag (skipped).
  - Pacemaker (class loses w), AVB: −DB is faster than intact (0.115, P/A +0.13, 0.78 Hz), −DD equal (0.079), −AS reverses (−0.149, P/A −0.45); −VA identical to intact (VA never crosses threshold under AVB). AVA: only −DD (0.028) and −VB (identical) stay valid.
  - Drive: AVB rhythm from ×0.5 to ×2 but forward only at ×1; ×0.5–×0.707 and ×1.41–×2 all have tail-first waves and back up (−0.030 to −0.089). AVA valid only at ×1.
  - Speed sign follows P/A sign in all body rows except −DA under AVA (in band, barely moves) and −DB under AVB (tiny).
- Why it matters: the gen-100 solution sits on a narrow ridge: forward direction depends on the exact AVB drive and on every class. Removing DB's recovery variable gives a faster crawl at a shorter span and higher frequency, consistent with earlier hints that frequency, not span, sets speed in this rod.
- Say it to a collaborator: The best crawling solution so far is fragile: any change in forward drive or removal of any neuron class reverses or stalls forward crawling.
- Decisions needed (Chris): merge `analysis-pipeline` (8cff2d5) into `testing`.
- Commits / branches / files: branch `analysis-pipeline` at 8cff2d5 (not merged, not pushed).

## 2026-11-30 — `analysis-pipeline` merged into `testing` (fast-forward to 8cff2d5)
- What was done: with Chris's OK in session, fast-forwarded `testing` from 4d98870 to 8cff2d5 (`src/body.py`, `Params.ablate`, `analyze_solution.py` with the rhythm guard, tests, DEV_LOG). No merge commit; uncommitted working-tree changes (HANDOFF, `run_de.py`, configs, docs) untouched.
- Result (tested scope): fast suite on `testing` after the merge: 62 passed, 2 skipped (the slow reference runs were checked on the branch: 63–64 passed with DOO_SLOW=1).
- Why it matters: the pipeline is now on the integration branch, ready for the even-weight Wulver bests.
- Say it to a collaborator: The analysis pipeline (ablation, pacemaker, drive and viscosity tests with the body model) is now part of the main working code.
- Decisions needed: none. Not pushed; not copied to Wulver (even-weight runs in progress).
- Commits / branches / files: `testing` = 8cff2d5; `analysis-pipeline` worktree can be removed when convenient.

## 2026-11-30 23:59 — End of day: even-weight DE runs on Wulver; pipeline merged; next is analysing their bests
- What was done: today: kymograms extended to the 20 s window; equations and rationale on the cost-term slides; even-weight rescore; plan for the night; viscosity sweep; analysis pipeline built, reviewed, guarded, rerun on ×4 gen 100 and merged into `testing`; Chris submitted the two even-weight 500-generation runs on Wulver.
- Result (tested scope): see the 11/30 entries above; fast suite on `testing` 62 passed, 2 skipped.
- Why it matters: when the Wulver runs finish, their bests go straight through the body test and the pipeline.
- Say it to a collaborator: We restarted the parameter search with equal weights on every cost term and built a tool that stress-tests each solution (ablations, drive, pacemakers, viscosity) in the body model.
- Decisions needed: listed in `docs/STATE.md`.
- Commits / branches / files: close commit on `testing` (STATE, HANDOFF, `run_de.py --box`, `configs/`, `docs/wulver_commands.md`, brief, 11/10 deck, page and pptx). Older untracked files left as they were. Not pushed.
