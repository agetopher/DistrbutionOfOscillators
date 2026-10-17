# Brief: meeting follow-ups (2026-10-17)

Branch `meeting-followups` from `testing` at `96af2c9`, own worktree. Commit locally, do not push, do not touch `hpc`.
Python: `~/miniconda3/envs/simple-worm-scripts/bin/python`. Tests: `<python> -m pytest -q`.
Outputs: `results/einh_2026-10-17/` (new folder, never overwrite). Log one entry in `docs/DEV_LOG.md`.

Decided by Chris at the collaborator meeting. Do the three parts in order, one commit (or more) per part.

## Part 1: D−V signal = sum per side, not mean

Per segment, D−V = (sum of that segment's dorsal-muscle voltages) − (sum of its ventral-muscle voltages), replacing mean − mean.
Each segment has 3 dorsal (class 8) and 3 ventral (class 9) muscles.

- Change every place a D−V or per-side muscle signal is built by averaging: at least `src/analysis.py:23`
  (`dorsoventral_activity`), `src/wave_tools.py:28,32`, `src/ablation_tools.py:58`, `src/alternation_tools.py:131`,
  `src/muscle_free_tools.py:68`, `src/graded_metrics.py:249`, plus the ~19 `classes == 8` sites in `experiments/`
  and local helpers such as `segment_means` / `segment_muscle_means`. Grep; do not trust this list to be complete.
  Prefer routing through one shared helper over editing each site separately.
- Docstrings and tests updated (a test that sum − sum is 3× mean − mean for a toy input).
- **Do not rescale thresholds.** Instead list in DEV_LOG every amplitude threshold in mV (prominence, swing,
  UI, activation floors) that a D−V or per-side signal is compared against, with file:line, and say whether it now sees a 3× signal.
  Chris decides whether to rescale.
- Acceptance: phase metrics must not change. The reference D−V wave spans (AVA −0.212, AVB −0.256 cycles, protocol in
  `CLAUDE.md`, `experiments/mechanism_matrix/intersegment_knockout.py` control rows) reproduce to 3 decimals.

## Part 2: rename β → g_w

The recovery-target slope `beta` (pA/mV = nS, default 1.03) becomes `g_w` everywhere live: `src/settings.py`
(key and docstring), `src/functions.py`, tool modules, experiments, tests, `xppaut/` generators and the generated
`.ode` files (regenerate, do not hand-edit), and `CLAUDE.md`/`README.md`/`xppaut/README.md`. Command-line flags named
`--beta` become `--g-w`. Leave dated historical docs (`docs/progress_*`, `docs/recovery_variable/`, old handoffs) unchanged.
Output filenames that encode `beta` switch to `gw`. Keep `settings.beta` working for one release as a deprecated alias only if it costs
one or two lines; otherwise drop it. Acceptance: tests pass; `grep -rnw beta` over `src tests experiments xppaut` is empty or each hit justified.

## Part 3: inhibitory reversal potential $E_{\rm inh}$ ∈ {−50, −85, −100, −150} mV (default is −100)

### 3a. Isolated neuron, inhibitory pulse (new `experiments/circuit_buildup/einh_pulse.py`)
One motor neuron with $w$ (defaults: Yuval membrane, $g_w$=1.03, $\tau_w$=400 ms), no network.
- Hold it with a constant current step $I$; use three levels: subthreshold resting, just above the oscillation onset, and well into oscillation
  (find the onset first with a short ramp/ladder and report it).
- After it settles (≥ 5 s), apply one inhibitory conductance pulse $g(t)(V-E_{\rm inh})$, square, 200 ms long, with amplitude
  $g$ = G_syni (0.05 nS, one fully-on synapse) and 5× and 20× that. Report which amplitudes matter.
- For each $E_{\rm inh}$ × $I$ × $g$: voltage and $w$ traces; whether the pulse suppresses, delays, resets or triggers an event
  (rebound); phase shift of the next event relative to unperturbed. One figure grid (rows $E_{\rm inh}$, columns $I$), plus a CSV.
- Note in the figure that −50 mV is above rest (−70) and near V_th (−52): it is depolarizing below −50.

### 3b. Whole network at each $E_{\rm inh}$ (new script under `experiments/whole_network/`)
Canonical reference protocol from `CLAUDE.md` (passive muscles, AVA 3.0 / AVB 2.5 pA, exact rest, 30 s BDF, rtol 1e-6,
atol 1e-8, max step 2.5 ms, first half discarded), with the Part 1 summed D−V. Only `settings.E_syni` changes.
Per $E_{\rm inh}$ × command: body frequency, each segment's own D−V frequency (to show locking or not), D−V phase per segment,
D−V wave span (cycles), and whether neurons latch. One table (CSV) and one figure: D−V kymogram per run (4 × 2 panels).
The −100 row must equal the Part 1 reference.

Report back: commits, test count, the reference numbers, the threshold list, the two figures and tables, and anything surprising.
