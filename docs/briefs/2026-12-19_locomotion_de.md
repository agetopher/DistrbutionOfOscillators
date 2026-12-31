# Brief: Simple-Worm-in-the-Loop Locomotion DE (`locomotion-de`)

**Date:** 2026-12-19  
**Base commit:** `testing` @ `0e4df32`  
**Branch:** `locomotion-de` (in isolated worktree)

## Goal
Build a clean, modular, rhythm-gated open-loop `simple-worm` locomotion optimization pipeline over the same 7 homogeneous parameters (`G_syne`, `G_syni`, `G_gap`, `I_AVA`, `I_AVB`, `tau_w`, `g_w`) so Chris can run local Mac pilots first and later move to Wulver once its FEniCS environment is identified.

**Hard compatibility constraint:** Do **not** alter `src/model.py`, `src/simulate.py`, `src/metrics.py`, `src/score.py`, `src/body.py`, or existing `run_de.py` defaults/behavior. All existing tests must remain 100% unchanged and passing.

## Deliverables

### 1. `src/locomotion.py`
- **`LocomotionConfig` frozen dataclass** (with `to_dict()`, `to_json()`, `hash()`, `problems()`, `max_valid_objective()`, and `locomotion_config_from_dict(d)` rejecting unknown keys):
  - `v_ref: float = 0.22` (L/s, 6-segment synthetic `simple-worm` speed ceiling at `K=10, amp=6.3`)
  - `w_speed: float = 1.0`
  - `w_straight: float = 1.0`
  - `w_stability: float = 1.0`
  - `body_ends: str = "held"` (`"held"` | `"zero"`)
  - `body_K: float = 10.0`
  - `body_amp: float = 6.3`
  - `check_unwrap: bool = False` (omit `unwrap_flag` by default so `simple-worm` evaluates short waves directly)
  - `enforce_drift_flag: bool = True`
  - `command_aggregate: str = "bottleneck"` (`"bottleneck"` | `"sum"`)
  - `command_min_weight: float = 0.5`
  - `ensemble_aggregate: str = "mean"` (`"mean"` | `"worst"`)
  - `penalty: float = 1000.0`
  - Validation in `problems()`: finite/non-negative weights, `v_ref > 0`, `body_ends in body.ENDS`, `body_K > 0`, `body_amp > 0`, `command_aggregate in ("bottleneck", "sum")`, `ensemble_aggregate in ("mean", "worst")`, `0 <= command_min_weight <= 1`, and `penalty > max_valid_objective()` (be explicit about an upper bound for `speed_term` or use a finite `speed_cap`, e.g., `speed_cap: float = 4.0`, so `max_valid_objective()` is strictly well-defined and finite even for fast wrong-way motion!).
- **`stage1_failure(rec, loco_cfg, score_cfg)`** -> `str` (`""` if passed):
  - Checks `status != "ok"`, `too_few_cycles`, `classification != "rhythm"`, `alternation_flag`, `harmonic_flag`.
  - Checks `unwrap_flag` **only** if `loco_cfg.check_unwrap` is True.
  - Checks `drift_flag` (and finite `phase_drift_cycles`, `amp_drift_frac`) if `loco_cfg.enforce_drift_flag` or `loco_cfg.w_stability > 0`.
- **`signed_straightness(speed_cmd, straightness)`**:
  - Returns `np.nan` if either input is non-finite.
  - Returns `0.0` if `speed_cmd == 0.0`, else `float(np.copysign(abs(straightness), speed_cmd))` (`disp_cmd / path` in `[-1, +1]`, avoiding rewarding straight wrong-way travel).
- **`locomotion_terms(speed_cmd, straightness, rec, loco_cfg, score_cfg)`**:
  - `speed`: `min(max(0.0, 1.0 - speed_cmd / loco_cfg.v_ref), loco_cfg.speed_cap)`
  - `straight`: `1.0 - signed_straightness(speed_cmd, straightness)` (in `[0, 2]`)
  - `stability`: `score.stability_term(rec, score_cfg)` if `loco_cfg.w_stability > 0` else `0.0`
- **`evaluate_one(params, command, ic="rest", ic_seed=0, score_cfg=None, loco_cfg=None, body_fn=None)`** -> `(rec, J_c, reason, terms)`:
  - `body_fn` defaults to `body.body_test` (injectable for fast unit tests without FEniCS).
  - Stage 1: runs `score._run(params, command, ic, ic_seed, score_cfg, embed_config=False, keep=True)`.
  - Adds body metadata keys to `rec` (`body_ran`, `body_speed_cmd`, `body_speed_fwd`, `body_straightness`, `body_signed_straightness`, `body_message`, `loco_speed_term`, `loco_straight_term`, `loco_stability_term`).
  - If `stage1_failure(...)` is non-empty: **never calls `body_fn`**, sets `body_ran = False`, returns `(rec, loco_cfg.penalty, reason, {k: np.nan ...})`.
  - Stage 2: calls `body_fn(sol.t, sol.y[:model.N], command, ends=loco_cfg.body_ends, K=loco_cfg.body_K, amp=loco_cfg.body_amp, window_ms=score_cfg.analysis_ms)`.
  - If `body_fn` returns non-finite `speed` or `straightness` (or raises): sets `body_ran = True`, `body_message`, returns `(rec, loco_cfg.penalty, "body_failed", ...)`.
  - Otherwise computes `speed_fwd = speed_cmd if command == "AVB" else -speed_cmd`, terms, and `J_c = w_speed * speed + w_straight * straight + w_stability * stability`.
- **`combine_commands(J_by_command, loco_cfg)`** and **`objective(params, score_cfg=None, loco_cfg=None, ics=None, body_fn=None)`** -> `(J, details)`:
  - Evaluates all `ics` (default `score.default_ics(score_cfg.ensemble_k)`, i.e. `rest`, `rand1`, `rand2`) for both `AVA` and `AVB`, aggregates per command via `score.aggregate(..., loco_cfg.ensemble_aggregate)`, and combines commands via `bottleneck` (`max + command_min_weight * min`) or `sum`. Never raises; always returns finite `J`.

### 2. `configs/score_locomotion.json`
JSON with two keys:
- `"score"`: valid `ScoreConfig` dict matching our smooth ground-up neural settings (`duration_ms: 30000`, `analysis_ms: 20000`, `ensemble_k: 3`, `enforce_drift_flag: true`, `drift_limit: 0.5`, `stability_weight: 1.0`, `command_aggregate: "bottleneck"`, `command_min_weight: 0.5`, `ui_gate: "smooth"`, `ui_pa_floor: 0.45`, etc.)
- `"locomotion"`: `LocomotionConfig` dict (`v_ref: 0.22`, `w_speed: 1.0`, `w_straight: 1.0`, `w_stability: 1.0`, `speed_cap: 4.0`, `body_ends: "held"`, `body_K: 10.0`, `body_amp: 6.3`, `check_unwrap: false`, `enforce_drift_flag: true`, `command_aggregate: "bottleneck"`, `command_min_weight: 0.5`, `ensemble_aggregate: "mean"`, `penalty: 1000.0`).

### 3. `run_de_body.py`
Clean dedicated DE runner reusing `run_de.NAMES`, `decode`, `default_x`, `log_bounds`, `parse_mutation`:
- CLI flags: `--out` (required), `--resume`, `--config` (default `configs/score_locomotion.json`), `--box` (default `10.0`), `--pop` (default `20`), `--maxiter` (default `20`), `--tol` (default `0.0`), `--seed` (default `0`), `--workers`, `--strategy` (default `rand1bin`), `--mutation` (default `0.5,1.0` via `run_de.parse_mutation`), `--recombination` (default `0.7`), and repeatable `--seed-point <gen.npz[:rank]>` (loads `population[argsort(energies)[rank]]` from an existing DE checkpoint, validates it lies inside the log bounds — or raises a clear error if outside — and places `row 0 = default_x()`, `rows 1..m = seed points`, remaining `pop - 1 - m` rows = seeded Latin hypercube!).
- **Fail-fast FEniCS check** at startup (before creating `--out` or spawning workers, unless running with a test hook): verifies `simple_worm` imports cleanly and prints a helpful `PKG_CONFIG_PATH` message if unavailable.
- **Checkpoints & `analyze_solution.py` compatibility:**
  - Writes standard `gen_XXXX.npz` (`population`, `energies`, `best_x`, `best_J`, `generation`) with SciPy deferred selection + slot-0 promotion matching `run_de.py` exactly.
  - Writes `run.json` with `"config": score_cfg.to_dict()` (so `analyze_solution.py --point <run>/gen_XXXX.npz:0` works natively!), `"locomotion": loco_cfg.to_dict()`, `"seed_points"`, bounds, hashes, versions, git commit.
  - Writes `evals.csv` with `["generation", "member", *NAMES, "J_c", "failed", "body_ran", "body_speed_cmd", "body_speed_fwd", "body_straightness", "body_signed_straightness", "body_message", "loco_speed_term", "loco_straight_term", "loco_stability_term", *score.ROW_COLUMNS]`, logging every simulation as it completes.
  - Prints concise per-gen summary including `best J`, `failed candidates`, `body runs`, and wall time.
  - Full `--resume` support (reusing saved population/energies, `run_resume_N.json`, appending `evals.csv`), never overwrites existing `--out` without `--resume`.

### 4. Tests (`tests/test_locomotion.py`)
1. `LocomotionConfig` validation (`problems()`, `max_valid_objective()`, unknown-key rejection, `configs/score_locomotion.json` loads cleanly).
2. `signed_straightness` and `locomotion_terms` math (forward right-way, backward right-way, zero speed, wrong-way speed, speed cap, NaN handling).
3. `stage1_failure` gating: proves `unwrap_flag=True` passes when `check_unwrap=False` (and fails when `True`); proves non-rhythm / alternation / harmonic / drift / too_few_cycles all fail and **never call `body_fn`** (assert call count == 0!).
4. Mocked-body `locomotion.objective` parity with `run_de_body.Runner.evaluate`, bottleneck combination, and `body_failed` penalty handling.
5. `--seed-point` population construction (row 0 default, row 1 seed point, out-of-bounds error, too-many-seeds error).
6. End-to-end real `simple-worm` integration test (skipped only if `simple_worm` unavailable; run with `PKG_CONFIG_PATH` locally!): verifies `evaluate_one` matches `body.body_test` exactly, plus a 1-gen `run_de_body.main` smoke run (short 3 s config, `pop 5`, `--seed-point`, `--resume`) whose output loads cleanly via `analyze_solution.load_point`.

## Acceptance Checks
1. Local Python: `PKG_CONFIG_PATH=~/miniconda3/envs/simple-worm-scripts/lib/pkgconfig ~/miniconda3/envs/simple-worm-scripts/bin/python -m pytest -q tests/test_locomotion.py tests/test_de.py tests/test_body.py tests/test_ground_up_loss.py` — all pass, zero skips on `test_locomotion.py`.
2. Zero modifications to `src/model.py`, `src/simulate.py`, `src/metrics.py`, `src/score.py`, `src/body.py`.
3. Update `docs/DEV_LOG.md` with one dated entry summarizing commits and verified test counts.
4. Commit locally on branch `locomotion-de` (never push, never edit the Vault).
