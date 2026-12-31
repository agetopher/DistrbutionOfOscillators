# Brief: analysis pipeline for HPC solutions (2026-11-30)

## Goal

One command that takes a solution from a DE run (or a parameter set) and runs a chosen battery of tests on the whole
network, in the spirit of the earlier single-segment studies (`archive/experiments/`), reporting both the fictive
metrics and the body (simple-worm) outcome. Chris wants to run the HPC, then point this tool at the solutions.

## Branch and setup

- Branch `analysis-pipeline` from `testing` HEAD (4d98870), in your own worktree. Commit locally, never push, never merge.
- Env: `~/miniconda3/envs/simple-worm-scripts/bin/python`. simple-worm needs `export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig`
  with `E=~/miniconda3/envs/simple-worm-scripts`, or `import simple_worm` fails on DOLFIN pkg-config.
- Do not import from `archive/` (read it, port what you need). Do not touch the vault, `main` or `docs/HANDOFF.md`.
- `results/` is gitignored: write outputs to new dated folders there, never overwrite.

## Read first

- `CLAUDE.md`, `README.md`, `src/model.py` (Params, System, `placement`), `src/simulate.py`, `src/metrics.py`, `src/score.py`.
- `run_de.py` in the MAIN checkout (`/Users/christopheragesen/Documents/NJIT/Research/DistributionOfOscillators/Code/DistrbutionOfOscillators/run_de.py`):
  uncommitted `--box` change; the parts you need (`NAMES`, `decode`) are the same as on `testing`.
- Body mapping (gitignored, main checkout): `results/de_compare_2026-11-09/scripts/best_body.py` (and `kymo_paths.py`). Port it, do not import it.
- Single-segment analyses to draw from: `archive/experiments/ablation/` (class, targeted, systematic ablation; mechanism in
  `ablation_tools.analyze_run`: ablated cells clamped at their rest state and removed from chemical and gap coupling),
  `archive/experiments/command_drive/`, `archive/experiments/bifurcation_analysis/`, `archive/experiments/activity_analysis/`.

## Build

1. **`src/body.py`**: the body test as a module. 18 muscle positions $u_j = 0.15 + 0.70\,(j + \tfrac12)/18$ (segment-major, head first),
   input $D_j - V_j$ (dorsal muscle j minus ventral muscle j) over the scored window (last 20 s of 30 s), natural cubic spline onto 95 rod points,
   ends `held` (clamp $u$ to the end positions) or `zero` (curvature 0 outside 0.15–0.85), scaled so peak $|\alpha| = 6.3$ per body length,
   rod `Worm(95, 0.05)`, `beta = gamma = 0`, drag ratio `K` as a parameter (default 10; set through
   `worm.initialise(MP=MaterialParametersFenics(K=K))`, simple-worm requires K ≥ 1). Returns directed speed (L/s; + = commanded direction:
   AVB head-first, AVA tail-first), straightness (|displacement| / path length) and the trajectory every 0.5 s. Import simple-worm lazily:
   the rest of the pipeline must work without it (body results then NaN with a clear message).
   Acceptance: on the ×4 gen-100 point below, rest start, ends held, K = 10, it reproduces AVB +0.0761 and AVA +0.0787 L/s to 3 decimals.
2. **Cell ablation in the model, behind a parameter** (e.g. `Params.ablate`, a tuple of class names or cell indices; default empty).
   Port the archive mechanism (clamp at rest, remove from chemical and gap coupling). Default must leave everything bit-identical:
   all existing tests pass, including the pinned AVB reference (−0.2557). Add fast tests: empty ablation = identical RHS and Jacobian;
   an ablated cell stays at its initial state and drives no one.
3. **`analyze_solution.py`** (repo root): input `--point results/<run>/gen_XXXX.npz[:rank]` (rank by energy, default 0) or
   `--params params.json`; `--tests` list; `--body held,zero` (default `held,zero`); `--out results/<dated>` (refuse to overwrite); `--workers`.
   Tests, first version:
   - `baseline`: `score.score` for both commands and the 3 starts (`score.default_ics(3)`), J under the run's own `run.json` config if given, else
     `ScoreConfig(ensemble_k=3)`; body at the rest start.
   - `ablation`: each neuron class AS, DA, DB, DD, VD, VB, VA removed in turn, both commands; fictive metrics (rest start) + body.
   - `pacemaker`: `placement` minus one class at a time (that class loses its recovery variable), both commands; fictive + body.
   - `drive`: I_AVA and I_AVB each scaled by 9 log-spaced factors from 0.25 to 4 (its own command only); fictive + body.
   - `viscosity`: body only, K = 1.5, 2, 3, 4, 5, 6.5, 8, 10 (water to agar), both commands, reusing one network run per command.
   Outputs: one CSV per test (one row per run: test, label, command, ic, parameters, fictive metrics, J_c, failure reason,
   body speed and straightness per ends), one summary figure per test, `run.json` (arguments, ScoreConfig, git commit, versions).
4. Tests: fast tests for `body` mapping geometry (positions, ends handling, scaling) without FEniCS; a dry run of `analyze_solution.py`
   with a short duration. `python -m pytest -q` passes.

## Points to use

- ×4 gen 100 (J 1.324): G_syne 0.042241216931389665, G_syni 0.18533801054770485, G_gap 0.023478925347494135, I_AVA 3.8343852650665995,
  I_AVB 4.406312629569117, tau_w 1139.3011892186785, g_w 1.2949336508878897 (also `results/de_2026-11-04/gen_0100.npz` rank 0, main checkout).
- ×4 final: `results/de_2026-11-04/gen_0300.npz` rank 0 (J 1.042).

## Acceptance (report each)

- Full fast suite passes; AVB reference unchanged.
- Body acceptance numbers above.
- `analyze_solution.py --point .../gen_0100.npz:0 --tests baseline,ablation,drive,pacemaker,viscosity` runs end to end on the ×4 gen-100 point;
  report wall time, the output folder (absolute path) and a short table of what each test found. Do not interpret beyond the numbers.
- `docs/DEV_LOG.md` entry; commits on `analysis-pipeline` with the session's Co-Authored-By line.

## Out of scope

Locomotion-driven DE; changes to `run_de.py`, the score or its weights; anything on Wulver.
