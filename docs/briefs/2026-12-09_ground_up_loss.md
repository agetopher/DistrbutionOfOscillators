# Brief: Ground-Up 3-Layer Loss Function (`ground-up-loss`, 2026-12-09)

**Base commit:** `testing` @ `0c9f7fd`
**Target branch:** `ground-up-loss` (worktree, commit locally, never push, never touch `src/body.py` or Vault).
**Environment:** `/Users/christopheragesen/miniconda3/envs/simple-worm-scripts/bin/python` (`-m pytest -q`).

---

## Goal

Implement Chris's approved physics-grounded **3-layer loss function** (from the 61 synthetic `simple-worm` wave experiments in `docs/analysis/2026-12-07_simple_worm_mechanics/README.md`) while keeping **`ScoreConfig()` default behavior 100% backward-compatible** so all existing tests, reference scores, and legacy `evals.csv` resumes continue to work unchanged.

---

## 1. New Metrics in `src/metrics.py`

Add five new scalar float metrics (stored in `run_metrics(...)` and `score.FLOAT_METRICS` / `score.ROW_COLUMNS`) using the **hybrid design** approved by Chris:
- **6-segment sums** (existing `dv` = summed 3 dorsal − summed 3 ventral per segment): `mid_amp_ratio` (and existing `P/A`, `phase_steps_cycles`, `UI`, `R²`, `phase_drift`, `amp_drift`).
- **18 individual muscle pairs** (`D_j − V_j` for `j = 0..17`, segment-major order matching `src/body.py` `dv_signal`): `dc_h1`, `pk_asym`, `h2_h1`, `h3_h1`.

### Exact definitions (all computed at `f = frequency_hz`, returning `NaN` when `f` is not finite or signal is flat):

1. **`muscle_pair_traces(voltage)`:**
   - Returns `(18, time)` raw `dv18_raw = voltage[model.CLASSES == 8] - voltage[model.CLASSES == 9]` (verify segment-major order matches `model.SEGMENT`, identical to `src/body.py`).
   - **CRITICAL:** Do **NOT** detrend `dv18_raw`! Linear detrending would erase DC offset!

2. **Multi-harmonic Hann-WLS helper `_hann_wls_harmonics(time, traces, frequency_hz)`:**
   - Fits each trace $y_j(t_n)$ jointly onto the 7-column basis:
     $$[1,\; \cos(\omega t),\; \sin(\omega t),\; \cos(2\omega t),\; \sin(2\omega t),\; \cos(3\omega t),\; \sin(3\omega t)], \qquad \omega = 2\pi f, \; t = \text{time}/1000$$
     with Hann weights $\sqrt{h_n}$ (exact same pattern as `_hann_wls_phasors`), using `np.linalg.lstsq`.
   - Returns per-trace `(dc, h1, h2, h3)` where `dc = coef[0]` (signed DC constant), `h1 = hypot(coef[1], coef[2])`, `h2 = hypot(coef[3], coef[4])`, `h3 = hypot(coef[5], coef[6])`.
   - Why joint 7-column WLS: eliminates fractional-cycle DC and harmonic leakage across all frequencies (e.g., pure `cos(ωt)` over 5.36 cycles yields exact `dc = 0`, `h2 = 0`, `h3 = 0`).
   - Guard: if `time.size < 8` or `not np.isfinite(frequency_hz)` or `frequency_hz <= 0`, return NaNs. Let `mean_h1 = mean(h1)` across the 18 pairs. If `2.0 * mean_h1 < MIN_PP_MV`: return `NaN` for `dc_h1`, `h2_h1`, `h3_h1`, `pk_asym`.
   - Otherwise:
     - **`dc_h1`** = `float(np.mean(np.abs(dc)) / mean_h1)` (non-negative; equals `0.25` for `cos(θ) + 0.25`).
     - **`h2_h1`** = `float(np.mean(h2) / mean_h1)` (stored diagnostic).
     - **`h3_h1`** = `float(np.mean(h3) / mean_h1)` (stored diagnostic).

3. **Zero-mean peak asymmetry `pk_asym` (on all 18 muscle pairs):**
   - Subtract each pair's exact WLS DC offset: `u = dv18_raw - dc[:, None]` (so pure DC offset does not double-count into `pk_asym`, and fractional-cycle mean leakage is avoided).
   - For each pair $j \in \{0, \dots, 17\}$:
     `pos_j = max(0.0, float(np.max(u[j])))`, `neg_j = max(0.0, float(-np.min(u[j])))`.
   - Amplitude-weighted ratio:
     $$\text{pk\_asym} = \frac{\sum_{j=0}^{17} |\text{pos}_j - \text{neg}_j|}{\sum_{j=0}^{17} (\text{pos}_j + \text{neg}_j)}$$
   - Guard: if denominator `< 18 * MIN_PP_MV` (or `<= 0`), return `NaN`.
   - Verify mathematical properties:
     - `0.0` for pure sine, symmetric square-like (`tanh(3.5 cos θ)`), and sawtooth (`cos θ + c sin 2θ`).
     - `≈ c` for `cos θ + c cos 2θ` (`0 < c ≤ 0.25`).
     - Strictly in `[0, 1]`.

4. **Mid-body amplitude ratio `mid_amp_ratio` (on the 6 segment sums `dv`):**
   - Using per-segment fundamental peak-to-peak `seg_pp = [fundamental_pp(time, dv[s], f) for s in range(6)]`:
   - `max_pp = max(seg_pp)`. If `max_pp < MIN_PP_MV`, return `NaN`.
   - **`mid_amp_ratio`** = `float(min(seg_pp[1:5]) / max_pp)` (minimum across segments `1, 2, 3, 4` divided by global max across `0..5`). Strictly in `[0, 1]`.

---

## 2. New `ScoreConfig` Objective Fields (100% Backward-Compatible Defaults!)

Add to `ScoreConfig` (and `OBJECTIVE_FIELDS` — **not** `METRIC_FIELDS`, since these are objective-only settings and old metric hashes only need updating if metric calculation changes; wait: adding the 5 new columns to `run_metrics` does not add new `METRIC_FIELDS` knobs, so keep `METRIC_FIELDS` clean unless a new metric parameter is added!):

All defaults MUST reproduce the exact old `ScoreConfig()` objective when unset:
- `ui_tol: float = 0.0` (hinge tolerance on `ui_raw`: `min(max(0.0, ui - ui_tol), ui_cap)`; at default `0.0`, identical to `min(ui, ui_cap)`!)
- `wrong_step_weight: float = 0.0`
- `dc_weight: float = 0.0`
- `dc_tol: float = 0.05`
- `dc_cap: float = 2.0`
- `asym_weight: float = 0.0`
- `asym_tol: float = 0.08`
- `mid_amp_weight: float = 0.0`
- `mid_amp_floor: float = 0.25`
- `command_aggregate: str = "sum"` (`COMMAND_AGGREGATES = ("sum", "bottleneck")`)
- `command_min_weight: float = 0.5` (weight on `min(J_AVB, J_AVA)` when `command_aggregate == "bottleneck"`)

### Validation (`ScoreConfig.validate()`):
- `ui_tol >= 0` (finite)
- `wrong_step_weight >= 0`, `dc_weight >= 0`, `asym_weight >= 0`, `mid_amp_weight >= 0` (all finite)
- `dc_tol >= 0`, `dc_cap > 0`, `0 <= asym_tol <= 1`, `0 <= mid_amp_floor <= 1` (all finite)
- `command_aggregate in COMMAND_AGGREGATES`
- `0 <= command_min_weight <= 1` (finite)
- Update `max_valid_objective()` to include all 4 new terms:
  - `wrong_step_weight * (5.0 * unwrap_limit)`
  - `dc_weight * dc_cap`
  - `asym_weight * max(0.0, 1.0 - asym_tol)`
  - `mid_amp_weight * mid_amp_floor`

---

## 3. Scoring Logic in `src/score.py`, `run_de.py`, and `analyze_solution.py`

1. **`TERMS`:**
   `("pa", "dv_phase", "freq", "linearity", "ui", "stability", "wrong_step", "dc", "asym", "mid_amp")`
2. **Term functions (all return `0.0` cleanly when their weight is `0.0`, so pre-existing rows without new columns still re-score under old configs; raise `ValueError` when weight `> 0` and required column is missing from `rec`, matching `stability_term`!):**
   - `ui_term(rec, command, config)`: same gating logic (`in_band`, `abs_pa_floor`, `always`, `max_outside`, `off`), returning `min(max(0.0, ui - config.ui_tol), config.ui_cap)` when active (`NaN` if `ui` is non-finite). Note for `max_outside`: outside the band still returns `float(config.ui_cap)`.
   - `wrong_step_term(rec, command, config)`: if `config.wrong_step_weight == 0.0`: return `0.0`. Require `phase_step_1..5` in `rec`. Let `sgn = +1.0 if command == "AVB" else -1.0`. Return `float(sum(max(0.0, -sgn * s) for s in steps))` (or `np.nan` if any step is non-finite).
   - `dc_term(rec, config)`: if `config.dc_weight == 0.0`: return `0.0`. Require `"dc_h1"` in `rec`. Return `float(min(max(0.0, dc - config.dc_tol), config.dc_cap))` if finite else `np.nan`.
   - `asym_term(rec, config)`: if `config.asym_weight == 0.0`: return `0.0`. Require `"pk_asym"` in `rec`. Return `float(max(0.0, asym - config.asym_tol))` if finite else `np.nan`.
   - `mid_amp_term(rec, config)`: if `config.mid_amp_weight == 0.0`: return `0.0`. Require `"mid_amp_ratio"` in `rec`. Return `float(max(0.0, config.mid_amp_floor - ratio))` if finite else `np.nan`.
3. **`command_objective(rec, command, config)`:**
   - Check missing-column guards for each new term whose weight `> 0` (before `try`, just like `ui_raw` and `stability`).
   - Add `config.wrong_step_weight * terms["wrong_step"] + config.dc_weight * terms["dc"] + config.asym_weight * terms["asym"] + config.mid_amp_weight * terms["mid_amp"]` into `Jc`.
4. **Shared `combine_commands(J_by_command, config)` helper in `src/score.py`:**
   - Takes `J_by_command` (mapping `c -> scalar J_c` for `c in model.COMMANDS`, substituting `config.penalty` for any non-finite value).
   - If `config.command_aggregate == "sum"`: return `float(sum(vals))`.
   - If `config.command_aggregate == "bottleneck"`: return `float(max(vals) + config.command_min_weight * min(vals))`.
   - Call `score.combine_commands(...)` in:
     - `src/score.py` `objective(...)`
     - `run_de.py` `combine(...)`
     - `analyze_solution.py` `info["J_baseline"]`
   - Guarantee exact bit-for-bit equality between `run_de.py` and `score.objective` under BOTH `"sum"` and `"bottleneck"`!
5. **Do NOT touch `src/body.py`** (per Chris's decision).

---

## 4. Production Config: `configs/score_ground_up.json`

Create `configs/score_ground_up.json` with Chris's approved 3-layer settings:
- `duration_ms`: `30000.0`, `analysis_ms`: `20000.0`, `detrend`: `"linear"`
- `ensemble_k`: `3`, `ensemble_aggregate`: `"mean"`
- `command_aggregate`: `"bottleneck"`, `command_min_weight`: `0.5`
- `pa_bands`: `{"AVB": [0.60, 0.95], "AVA": [-0.90, -0.45]}`
- `freq_band`: `[0.25, 0.6]`
- `weights`: `[1.5, 1.0, 0.5, 0.5, 3.0]`  (`pa`, `dv_phase`, `freq`, `linearity`, `ui`)
- `ui_gate`: `"abs_pa_floor"`, `ui_pa_floor`: `0.2`, `ui_tol`: `0.08`, `ui_cap`: `0.4`
- `wrong_step_weight`: `3.0`
- `dc_weight`: `2.0`, `dc_tol`: `0.05`, `dc_cap`: `2.0`
- `asym_weight`: `2.0`, `asym_tol`: `0.08`
- `mid_amp_weight`: `2.0`, `mid_amp_floor`: `0.25`
- `stability_weight`: `1.0`, `stability_cap`: `4.0`, `enforce_drift_flag`: `true`, `drift_limit`: `0.5`, `stability_window_ms`: `4000.0`, `stability_step_ms`: `500.0`
- `penalty`: `1000.0`, plus standard gate defaults (`f_min_hz: 0.05`, `rhythm_pp_mv: 15.0`, `min_cycles: 2.0`, `alternation_threshold: 0.25`, `alternation_fraction: 0.5`, `harmonic_tolerance: 0.15`, `unwrap_limit: 0.4`).

---

## 5. Tests (`tests/test_ground_up_loss.py` + existing suite)

Write thorough, fast unit tests in `tests/test_ground_up_loss.py` covering:
1. **Synthetic 18-muscle waveform accuracy (at fractional cycle counts too, e.g., `f = 0.268 Hz`, 20 s):**
   - Pure sine (`dc_h1 < 1e-10`, `h2_h1 < 1e-10`, `h3_h1 < 1e-10`, `pk_asym < 1e-3`).
   - Pure sine + DC offset (`0.25`): `dc_h1 ≈ 0.25`, `pk_asym < 1e-3` (DC does NOT leak into `pk_asym`!).
   - Symmetric `square_like` (`tanh(3.5 cos θ)`): `dc_h1 < 1e-6`, `h2_h1 < 1e-6`, `h3_h1 > 0.20`, `pk_asym < 1e-3`.
   - Sawtooth (`cos θ + 0.20 sin 2θ`): `dc_h1 < 1e-6`, `h2_h1 ≈ 0.20`, `pk_asym < 1e-2`.
   - Zero-mean peak-asymmetric (`cos θ + 0.20 cos 2θ`): `dc_h1 < 1e-6`, `h2_h1 ≈ 0.20`, `pk_asym ≈ 0.20`!
   - Opposite-sign muscle DC offsets inside the same segment: verify 18-muscle `dc_h1` catches them even though the 6-segment sum cancels to 0!
2. **`mid_amp_ratio`:**
   - Uniform segments → `1.0`; silent seg 0 (`[0, 1, 1, 1, 1, 1]`) → `1.0`; weak mid-body (`[1, 1, 0.1, 1, 1, 1]`) → `0.1`.
3. **Term hinges, caps, and `ui_tol`:**
   - `ui_tol = 0.08`: `ui_raw = 0.075` → `0.0`, `ui_raw = 0.20` → `0.12`, gated off below `|P/A| = 0.20`, active at `|P/A| = 0.55`!
   - `wrong_step_term`: AVB `[-0.10, +0.25, +0.25, +0.25, +0.10]` → `0.10`; AVA `[+0.10, -0.25, -0.25, -0.25, -0.10]` → `0.10`; all-correct signs → `0.0`.
   - `dc_term`, `asym_term`, `mid_amp_term`: exact hinge/cap behavior and `0.0` when weight is `0.0`.
4. **Backward compatibility & legacy row re-scoring:**
   - Default `ScoreConfig()` produces the exact same `J_c` and `J` on rows missing `dc_h1`, `pk_asym`, `mid_amp_ratio`.
   - `configs/score_ground_up.json` loads, validates (`validate() == []`), and raises clear `ValueError` if asked to score a legacy row missing the new columns.
5. **Bottleneck `command_aggregate` & `run_de.py` parity:**
   - Verify `combine_commands({"AVB": 0.1, "AVA": 0.8}, bottleneck)` == `0.8 + 0.5 * 0.1 = 0.85` (vs `sum = 0.90`).
   - Verify one failed command (`1000`, `0.2`) gives `1000.1` (`< 1000.4` for `(1000, 0.8)`, `< 1500` for both failing).
   - Verify `run_de.Runner` with `configs/score_ground_up.json` (short 3 s dry run) matches `score.objective` exactly and logs all new columns into `evals.csv`!
6. **Acceptance check:** Run full fast pytest suite (`python -m pytest -q`) and confirm all existing + new tests pass. Commit cleanly on `ground-up-loss` (do NOT merge or push) and report back with commit hash, diff summary, and test output.
