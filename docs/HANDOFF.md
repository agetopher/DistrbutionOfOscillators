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
