# Brief: Steady-State Metric, Long-Duration Check, and Realized Body Curvature (2026-12-05)

## Goal
Implement Chris's 2026-12-05 decisions following the 12/01 collaborator meeting:
1. Add temporal-stability / steady-state metrics (`phase_drift_cycles`, `amp_drift_frac`, `drift_flag`) to `src/metrics.py` and `src/score.py`, plus `configs/score_steady_state.json` (default weights + steady-state term).
2. Add realized mechanical rod curvature (`kappa`) capture to `src/body.py` (and a reusable kymogram plotting helper / script `scripts/body_kymograms.py`).
3. Add a longer-duration steady-state check (`duration` test) to `analyze_solution.py` for validating DE candidates beyond the 30 s optimization window.

## Branch & Scope
- Base commit: `testing` @ `8c0f22a`. Create and commit on a new branch `steady-state-metric` in your isolated worktree.
- Commit locally with clean imperative commit messages. Never push, never merge into `testing` or `main`, never edit the Vault.
- Python: `/Users/christopheragesen/miniconda3/envs/simple-worm-scripts/bin/python` (set `PKG_CONFIG_PATH=/Users/christopheragesen/miniconda3/envs/simple-worm-scripts/lib/pkgconfig` if importing `simple_worm`).

## Part 1: Steady-state metric (`src/metrics.py`, `src/score.py`, `configs/score_steady_state.json`)

### `ScoreConfig` fields (backwards-compatible with old `run.json` and default 5-term scoring)
- Add to `METRIC_FIELDS` (hashed by `metric_hash`):
  - `stability_window_ms: float = 4000.0` (finite, > 0)
  - `stability_step_ms: float = 500.0` (finite, > 0)
  - `drift_limit: float = 0.5` (finite, > 0; cycles)
- Add to `OBJECTIVE_FIELDS` (hashed by `objective_hash`):
  - `stability_weight: float = 0.0` (finite, >= 0; default `0.0` preserves exact 5-term behavior for `ScoreConfig()` and old `run.json` dicts)
  - `stability_cap: float = 4.0` (finite, > 0; caps the unweighted stability term `phase_drift_cycles + amp_drift_frac`)
  - `enforce_drift_flag: bool = False` (bool; when `True`, `drift_flag=True` fails the run with reason `"drift_flag"` -> `penalty`; default `False` preserves old scoring)
- Keep `weights` as the 5-tuple `(1.0, 1.0, 0.5, 0.5, 5.0)` so existing configs/tests and `configs/score_even_weights.json` stay valid.
- Update `ScoreConfig.__post_init__` (coerce `enforce_drift_flag` cleanly via `model.parse_bool`), `problems()`, and `max_valid_objective()` (add `self.stability_weight * self.stability_cap`).

### Metrics in `metrics.run_metrics(time, voltage, config)`
Computed on the detrended `dv` (6 x T) at the dominant frequency `f` when `np.isfinite(f)`:
1. **`phase_drift_cycles`** (peak-to-peak excursion of relative segment phase vs. segment 0 over sliding sub-windows):
   - Window duration: `win_ms = min(max(config.stability_window_ms, 2000.0 / f), 0.5 * window_ms)` (at least 2 cycles or `stability_window_ms`, capped at half the analysis window so short dry runs work).
   - Step: `step_ms = min(config.stability_step_ms, 0.25 * window_ms)`.
   - Generate sub-window start times across `[time[0], time[-1] - win_ms]` spaced by `step_ms`, always appending the final window ending at `time[-1]` if the last start leaves a remainder > 1e-6. Require >= 2 sub-windows (each with >= 4 samples), else `np.nan`.
   - In each sub-window, compute Hann-windowed `phasor(t_w, dv[s, sl], f)` for `s = 0..5`. If ANY segment in ANY sub-window has `2 * abs(z_s) < MIN_PP_MV`, return `np.nan` (drops silent/flat mid-window, e.g. slow bursting).
   - Relative phase vs. segment 0: `rel[k, s] = np.angle(z[s] * np.conj(z[0]))` (radians). Unwrap along time (`axis=0`) via `np.unwrap(rel, axis=0) / (2.0 * np.pi)` (cycles).
   - `phase_drift_cycles = float(np.max(np.ptp(rel_cycles, axis=0)))`. (Catches both monotonic phase slipping and back-and-forth phase wandering; 0 for a steady travelling wave.)
2. **`amp_drift_frac`** (first-half vs. second-half amplitude stationarity):
   - Split the analysis window into two equal halves: `mid = time.size // 2`, `h1 = slice(0, mid)`, `h2 = slice(mid, None)`. Require both halves to have >= 4 samples, else `np.nan`.
   - For each segment `s = 0..5`, compute `a1 = fundamental_pp(time[h1], dv[s, h1], f)` and `a2 = fundamental_pp(time[h2], dv[s, h2], f)`.
   - If ANY segment has `0.5 * (a1 + a2) < MIN_PP_MV`, return `np.nan`; otherwise `amp_drift_frac = float(np.max([abs(a2 - a1) / (0.5 * (a1 + a2)) for ...]))` (range `[0, 2]`).
3. **`drift_flag`**:
   - `bool(np.isfinite(phase_drift_cycles) and phase_drift_cycles > config.drift_limit)`.

### Scorer in `src/score.py`
- Add `"phase_drift_cycles"`, `"amp_drift_frac"` to `FLOAT_METRICS`, and `"drift_flag"` to `FLAG_METRICS`.
- Add `"stability"` to `TERMS` (`("pa", "dv_phase", "freq", "linearity", "ui", "stability")`).
- Add `stability_term(rec, config)`:
  - If `config.stability_weight == 0.0`, return `0.0` (so synthetic/old rows without stability columns still score cleanly under default `ScoreConfig()`).
  - Otherwise, if `"phase_drift_cycles"` not in `rec` or `"amp_drift_frac"` not in `rec`, raise `ValueError` (mirroring the `ui_raw` guard).
  - Return `min(pd + ad, config.stability_cap)` when both `pd` and `ad` are finite, else `np.nan`.
- In `failure_reason(rec, terms, config=None)`:
  - If `config is not None and config.enforce_drift_flag`: if `"drift_flag"` not in `rec`, raise `ValueError`; if `as_flag(rec.get("drift_flag"))`, return `"drift_flag"`.
- In `command_objective(rec, command, config=None)`:
  - Compute `Jc = sum(w * terms[k] for w, k in zip(config.weights, TERMS[:5])) + config.stability_weight * terms["stability"]`.

### Config file: `configs/score_steady_state.json`
- Valid `ScoreConfig` JSON matching `ScoreConfig(ensemble_k=3, stability_weight=1.0, drift_limit=0.5, enforce_drift_flag=True).to_dict()` (default weights `[1.0, 1.0, 0.5, 0.5, 5.0]`, 30 s duration, 20 s analysis, `ensemble_k = 3`).

## Part 2: Realized mechanical rod curvature in `src/body.py` + `scripts/body_kymograms.py`
- In `src/body.py`:
  - In `body_test()`, capture `frame = worm.update_solution(...).to_numpy()` on each step, saving both `frame.x.copy()` and `frame.alpha.copy()` (realized in-plane curvature along the 95 rod points).
  - Return `"kappa": np.array(ks, dtype=float).T` (shape `(N_ROD, steps)`) and `"alpha_in": alpha` (shape `(N_ROD, steps)`) in the returned dict (`None` on failure / unavailable). Keep `speed`, `straightness`, `traj`, `message` unchanged.
  - Add a clean `plot_kymogram(alpha_in, kappa, path, title="", dt_s=DT_S, speed=None, straightness=None)` function (side-by-side prescribed muscle curvature $\alpha(u, t)$ vs. realized `simple-worm` rod curvature $\kappa(u, t)$, head $u = 0$ at top, tail $u = 1$ at bottom, time in seconds on x-axis, symmetric `RdBu_r` colormap centered at 0, colorbar in $L^{-1}$, speed and straightness in title).
- In `analyze_solution.py`:
  - If `b["kappa"] is not None`, also save `trajs[f"kappa|{key}"] = b["kappa"].astype(np.float32)` and `trajs[f"alpha_in|{key}"] = b["alpha_in"].astype(np.float32)` in `<test>_traj.npz` (preserving existing `<key>` entries).
- Add `scripts/body_kymograms.py`: CLI taking one or more `--point <npz:rank>` (and optional `--ic rest|rand2`, `--ends held|zero`, `--K 10`, `--out <dir>`) that simulates each point under AVB and AVA, runs `body.body_test()`, saves a side-by-side PNG kymogram per `(point, command)` plus a summary CSV and NPZ of `alpha_in` and `kappa` (never overwrites existing files).

## Part 3: Longer-duration candidate check (`duration` test in `analyze_solution.py`)
- Add `"duration"` to `TESTS` in `analyze_solution.py` (plus optional `--long-duration-ms`, default `90000.0`).
- Runs ONE long simulation (default 90 s; scaled cleanly for dry runs when `--duration-ms` is explicitly passed or `--long-duration-ms` is set) per `(command, ic)` over `score.default_ics(config.ensemble_k)`.
- From each single trajectory, evaluates four windows without re-simulating (assuming default 90 s / 20 s analysis; in general, 3 non-overlapping or spaced `analysis_ms`-long windows at `[t_start, t_start+W]`, mid, and `[T-W, T]`, plus the full post-transient `[t_start, T]` where `t_start = config.duration_ms - config.analysis_ms`, i.e., `10–30 s`, `40–60 s`, `70–90 s`, `10–90 s` for default 90 s):
  - Record one CSV row per `(command, ic, window_label)` with all `METRIC_COLUMNS`, `J_c`, `failure`, `window_start_s`, `window_end_s`.
  - Run the guarded body test on the final window (`70–90 s`, rest start only) if `--body` is enabled.
  - Plot `duration.png` comparing `pa_cycles`, `frequency_hz`, `phase_drift_cycles`, `amp_drift_frac`, and `J_c` across the windows for both commands.

## Tests & Acceptance Checks
1. Update `tests/test_equivalence.py` line 87 (`for k, v in a.items():`) so all archived metrics remain verified to `1e-9` while allowing the new stability keys in `b`.
2. Add comprehensive tests in `tests/test_stability.py`:
   - Steady travelling wave -> `phase_drift_cycles < 0.01`, `amp_drift_frac < 0.01`, `drift_flag == False`.
   - Frequency-mismatched tail segment (slipping by ~1 cycle over 20 s) -> `phase_drift_cycles` ≈ 1.0 (±0.15), `drift_flag == True`.
   - Back-and-forth phase-modulated segment (net drift ~0, excursion ~0.7 cycles) -> `phase_drift_cycles` ≈ 0.7 (±0.15), `drift_flag == True`.
   - Exponentially decaying amplitude -> `amp_drift_frac > 0.5`, positive stability term.
   - Mid-window silent gap (bursting) -> `phase_drift_cycles` is `NaN`, fails as `undefined:stability` when `stability_weight > 0`.
   - Backwards compatibility: default `ScoreConfig()` scores rows without stability columns identically to before; old `run.json` dict (without stability keys) loads cleanly via `config_from_dict`; `configs/score_steady_state.json` loads, validates `penalty > max_valid_objective()`, and activates both `stability_weight=1.0` and `enforce_drift_flag=True`.
3. Update `tests/test_body.py` (check `kappa` / `alpha_in` keys and `plot_kymogram` on synthetic arrays) and `tests/test_analyze.py` (dry-run test of `--tests duration --body none`).
4. Run full fast suite (`python -m pytest -q`) AND slow reference suite (`DOO_SLOW=1 python -m pytest -q tests/test_reference.py`). Report exact counts and canonical AVB `phase_drift_cycles` and `amp_drift_frac`.
5. Log a concise dated entry in `docs/DEV_LOG.md`.
