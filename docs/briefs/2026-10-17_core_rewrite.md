# Brief: concise, fast HPC core (2026-10-17)

Branch `core-rewrite` from `hpc` at `c30b47e`, own worktree. Commit locally in small steps, never push, never touch the vault.
Python: `~/miniconda3/envs/simple-worm-scripts/bin/python` (3.9). No new dependencies.
Before anything else: tag `pre-rewrite` at `c30b47e` (local tag only) so the archived code stays runnable there.

Decided by Chris: scope = HPC core + archive; acceptance = AVB exact, AVA as an ensemble; speed = NumPy + analytic Jacobian.

## Goal
A small, readable core that runs the HPC campaign efficiently. Everything else is archived, not maintained.

## Core (suggested layout; justify deviations)
- `src/model.py`: one model only. A frozen parameter dataclass (replaces `settings` globals and `CampaignParams` model fields; no module-level mutable state),
  connectivity loading, the $[V, w]$ right-hand side and its **sparse analytic Jacobian** (default, not opt-in). It must cover every feature
  `src/campaign/model.py` + `params.py` support today (placements / which cells keep $w$, passive muscles, split intra/inter gap, per-motif
  inter-segment weights, command drives and gradient modes, gated proprioception, $g_w$, $\tau_w$, $E_{\rm inh}$ …). List anything you drop and why.
  Docstrings give each equation with units, matching `docs/model/model_equations.tex` in the main checkout.
- `src/simulate.py`: the canonical protocol (exact rest, BDF, rtol 1e-6, atol 1e-8, max step 2.5 ms, 30 s, first half discarded) as one function.
- `src/metrics.py` + `src/score.py`: the current campaign metrics, `ScoreConfig`, hashes, objective, `rerun`, drift guard, flags, merged and
  trimmed. **Definitions and thresholds unchanged** (D−V summed per side; `rhythm_pp_mv` stays 5.0, a pending Chris decision).
- `run_campaign.py` (repo root or `scripts/`): Wulver entry point. Takes a parameter table (CSV/JSON) and a row index or range (SLURM-array
  friendly), sets BLAS threads to 1, writes one result row per run with params, metrics, hashes, git commit. Include a SLURM array template
  (`scripts/wulver_array.sh`), untested on Wulver.
- Keep `src/functions.py` membrane equations only if the model still needs them; otherwise fold in.

## Archive
Move `experiments/` and the `src/` modules the core does not use to `archive/` (keep the folder structure). Add `archive/README.md`: not
maintained; runnable at tag `pre-rewrite`. Tests for archived code are removed from the default run (move them under `archive/`), and listed.
Keep `xppaut/` untouched. `data/` stays.

## Acceptance (do the equivalence checks while the old code still exists)
1. **RHS and Jacobian equivalence:** new RHS equals `src/campaign/model.py` RHS at ≥ 20 random states and several parameter sets
   (all features on) to 1e-10 relative; analytic Jacobian matches finite differences. Keep as tests.
2. **AVB:** canonical 30 s span −0.2557 within 1e-4 (new solver path).
3. **AVA ensemble:** old vs new code, same protocol, ≥ 5 starting points (small perturbations of exact rest) × 3 analysis windows (30, 60,
   90 s, second half kept). Report both distributions (span, frequency); they should overlap. Do not tune anything to match.
4. **Pilot:** rerun a handful of round-two pilot rows (`results/campaign/` in the hpc worktree); AVB-branch phases and spans agree; amplitude
   columns differ by the D−V sum change only.
5. **Speed:** wall-clock of one canonical 30 s run, single thread, old default vs new, both commands, median of 3. Target ≥ 2× faster.
6. **Size:** lines of code in the default (non-archive) tree before and after.
7. Tests pass (fast and `DOO_SLOW=1`); `README.md` rewritten for the new layout (short); update `docs/DEV_LOG.md`.

Report back: commits, test count, the seven checks with numbers, what was dropped, and any judgment calls.
