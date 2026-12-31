"""Score one parameter set: ``score`` (one row), ``rerun`` (re-simulate a row), ``score_ensemble``, ``objective``.

score(params, command, ic="rest", ic_seed=0, config=None)
    Simulates ``config.duration_ms`` with the canonical protocol (``simulate.simulate``), analyses the last
    ``config.analysis_ms`` (``metrics.run_metrics``) and returns ONE flat dict of scalars: parameters (``p_*``), run
    identity (command, ic, ic_seed, hashes, git_commit, blas_threads, wall_time_s, status, error, nfev, environment) and
    metrics (``METRIC_COLUMNS``); ``ROW_COLUMNS`` is the column order.  Never raises: invalid parameters, solver failure
    and exceptions become ``status`` != 'ok' with ``error`` filled.

rerun(row, save_traces=None, config=None)
    Rebuilds params, ic, command and config from a row (also from CSV strings) and re-simulates.  The metric columns equal
    the stored ones exactly on the same machine and code.  Drift guard: the config's metric hash must equal the row's, and
    a warning is raised if the row's git commit differs from the current one.

objective(params, config=None, ics=None)
    J = ``combine_commands`` ('sum' or 'bottleneck') over commands of the aggregate over the ensemble ICs
    (``config.ensemble_k``, aggregate ``ensemble_aggregate``) of
        J_c = w1 d(P/A, B_c) + w2 mean|phi_DV - 0.5| + w3 d(f, freq_band) + w4 (1 - R^2) + w5 UI
              + w_stab stability + w_ws wrong_step + w_dc dc + w_asym asym + w_mid mid_amp,
    where ``stability = phase_drift_cycles + amp_drift_frac``, optionally capped by ``stability_cap`` (0 when ``stability_weight == 0``),
    the new ground-up terms (``wrong_step``, ``dc``, ``asym``, ``mid_amp``) each return 0 when their weight is 0, and
    d(x, [lo, hi]) = distance to the band (0 inside).  A command is *failed* if its status is not 'ok', it is not
    'rhythm', too_few_cycles / alternation / harmonic / unwrap flag is set, ``drift_flag`` is set (or ``phase_drift_cycles``
    is non-finite) when ``enforce_drift_flag=True``, or a term is not finite (a UI that the gate closed is no term); a failed
    command contributes ``config.penalty``.  J is always finite.  With K > 1 and the 'mean' aggregate a failed IC adds
    penalty / K, so read ``details[c]['failed']`` rather than comparing J with the penalty.
"""

import functools
import json
import platform
import subprocess
import time as _time
import traceback
import warnings
from dataclasses import fields
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_info

import model
from metrics import ScoreConfig, band_distance, config_from_dict, run_metrics
from model import COMMANDS, Params, params_from_dict
from simulate import simulate

TERMS = ("pa", "dv_phase", "freq", "linearity", "ui", "stability", "wrong_step", "dc", "asym", "mid_amp")
STEP_COLUMNS = ("phase_step_1", "phase_step_2", "phase_step_3", "phase_step_4", "phase_step_5")
FLOAT_METRICS = (
    "frequency_hz", "side_frequency_hz", "pa_cycles", "linearity_r2",
    "phase_step_1", "phase_step_2", "phase_step_3", "phase_step_4", "phase_step_5",
    "mean_abs_dv_phase_dev", "dv_fundamental_pp_mv", "cycle_cv", "n_cycles", "kappa_pp_mv",
    "ui_raw", "frequency_segment", "alternation_lost_fraction",
    "phase_drift_cycles", "amp_drift_frac",
    "dc_h1", "pk_asym", "h2_h1", "h3_h1", "mid_amp_ratio",
)
FLAG_METRICS = ("unwrap_flag", "harmonic_flag", "too_few_cycles", "alternation_flag", "drift_flag")
METRIC_COLUMNS = FLOAT_METRICS + ("classification",) + FLAG_METRICS
PARAM_COLUMNS = tuple(f"p_{f.name}" for f in fields(Params) if f.name != "ablate")  # ablate stays out: DE/campaign CSV schema is fixed
ENV_COLUMNS = ("numpy_version", "scipy_version", "blas", "platform", "cpu")
IDENTITY_COLUMNS = ("command", "ic", "ic_seed", "metric_hash", "objective_hash", "git_commit", "blas_threads",
                    "wall_time_s", "status", "error", "nfev", "drive_clipped") + ENV_COLUMNS
ROW_COLUMNS = IDENTITY_COLUMNS + PARAM_COLUMNS + METRIC_COLUMNS  # plus 'config_json' when embedded
ROOT = Path(__file__).resolve().parents[1]


def _git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip()


@functools.lru_cache(maxsize=1)
def git_commit():
    """Short HEAD sha plus '+dirty' if a tracked file differs from HEAD or an untracked, non-ignored file exists under src/ or data/."""
    try:
        sha = _git("rev-parse", "--short=10", "HEAD")
        dirty = _git("status", "--porcelain", "--untracked-files=no") or _git("ls-files", "--others", "--exclude-standard", "--", ":/src", ":/data")
        return sha + ("+dirty" if dirty else "")
    except Exception:  # noqa: BLE001
        return "unknown"


@functools.lru_cache(maxsize=1)
def environment():
    """numpy / scipy versions, BLAS, platform and CPU (stored in every row)."""
    import numpy
    import scipy

    blas = ";".join(f"{i.get('internal_api')} {i.get('version')}" for i in threadpool_info() if i.get("user_api") == "blas")
    cpu = platform.processor() or platform.machine()
    try:
        cpu = next(l.split(":", 1)[1].strip() for l in open("/proc/cpuinfo") if l.startswith("model name"))
    except Exception:  # noqa: BLE001
        try:
            cpu = subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True, check=True).stdout.strip() or cpu
        except Exception:  # noqa: BLE001
            pass
    return {"numpy_version": numpy.__version__, "scipy_version": scipy.__version__, "blas": blas or "unknown",
            "platform": platform.platform(), "cpu": cpu}


def _empty_row(params, command, ic, ic_seed, config, embed_config):
    rec = {c: np.nan for c in FLOAT_METRICS}
    rec.update({"classification": None, **{c: None for c in FLAG_METRICS}})
    rec.update(command=command, ic=ic, ic_seed=int(ic_seed), metric_hash=config.metric_hash(),
               objective_hash=config.objective_hash(), git_commit=git_commit(), blas_threads=0, wall_time_s=np.nan,
               status="ok", error="", nfev=-1, drive_clipped=False, **environment())
    rec.update({f"p_{k}": v for k, v in params.to_dict().items() if f"p_{k}" in PARAM_COLUMNS})
    if embed_config:
        rec["config_json"] = config.to_json()
    return rec


def _run(params, command, ic, ic_seed, config, embed_config=True, keep=False):
    """(row, solution or None).  Never raises."""
    t0 = _time.perf_counter()
    try:
        ic, ic_seed = model.parse_ic(ic, ic_seed)  # canonical identity: rest ignores the seed, rand3 == ('rand', 3)
    except (ValueError, TypeError):
        pass  # an unknown ic becomes an 'exception' row below
    rec, sol = _empty_row(params, command, ic, ic_seed, config, embed_config), None
    try:
        problems = params.problems()
        if command not in COMMANDS:
            problems.append(f"command must be one of {COMMANDS}")
        if problems:
            rec.update(status="invalid_params", error="; ".join(problems))
            return rec, None
        rec["drive_clipped"] = model.drive_scales(params)[1]
        sol = simulate(params, command, ic=ic, ic_seed=ic_seed, duration_ms=config.duration_ms)
        rec["blas_threads"], rec["nfev"] = sol.blas_threads, int(sol.nfev)
        if not sol.success or sol.t.size == 0 or sol.t[-1] < config.duration_ms - 1e-6:
            rec.update(status="solver_failure", error=str(sol.message))
            return rec, sol
        if not np.all(np.isfinite(sol.y)):
            rec.update(status="solver_failure", error="non-finite state")
            return rec, sol
        cut = int(np.searchsorted(sol.t, config.duration_ms - config.analysis_ms - 1e-6))
        m = run_metrics(sol.t[cut:] - sol.t[cut], sol.y[:model.N, cut:], config=config)
        if sol.y.shape[0] > 2 * model.N:
            m["kappa_pp_mv"] = float(np.mean(np.ptp(sol.y[2 * model.N:, cut:], axis=1)))
        steps = np.asarray(m.pop("phase_steps_cycles"))
        m.update({f"phase_step_{i + 1}": float(x) for i, x in enumerate(steps)})
        for k in METRIC_COLUMNS:
            if k in m:
                rec[k] = bool(m[k]) if k in FLAG_METRICS else (m[k] if k == "classification" else float(m[k]))
    except Exception as exc:  # noqa: BLE001 - the scorer must never raise
        rec.update(status="exception", error=f"{type(exc).__name__}: {exc}\n{traceback.format_exc(limit=3)}")
    rec["wall_time_s"] = _time.perf_counter() - t0
    return rec, (sol if keep else None)


def score(params, command, ic="rest", ic_seed=0, config=None, embed_config=True):
    """Simulate and measure one (params, command, ic, ic_seed) under ``config``.  Never raises.
    ``embed_config=False`` leaves the config JSON out of the row (only the two hashes)."""
    return _run(params, command, ic, ic_seed, ScoreConfig() if config is None else config, embed_config)[0]


# ----------------------------------------------------------------------------- rerun

def rerun(row, save_traces=None, config=None, force=False):
    """Re-simulate a stored row.  Returns (new_row, traces).

    ``config``: a ``ScoreConfig`` (required if the row has no ``config_json``); its ``metric_hash`` must equal the row's.
    A row without ``metric_hash`` or with a different one predates the core rewrite (or used other metric settings) and is
    refused unless ``force=True``.  ``save_traces``: None (no traces), True (return them) or a path (also saved as .npz).  ``traces`` is a dict with ``t`` (ms),
    ``y`` (state x time: V, w, [kappa]) and ``analysis_start`` (index of the first analysed sample), or None.
    """
    if config is None:
        if not row.get("config_json"):
            raise ValueError("row has no config_json; pass config=")
        config = config_from_dict(json.loads(row["config_json"]))
    if not force and (not row.get("metric_hash") or config.metric_hash() != row["metric_hash"]):
        raise ValueError(f"row metric_hash {row.get('metric_hash') or '(none)'} does not match this config ({config.metric_hash()}): "
                         "the row predates the core rewrite, uses an earlier metric schema, or used other metric settings; "
                         "rerun it with the code at the pre-rewrite tag, or pass force=True to re-simulate anyway")
    if not force:
        missing = [k for k in METRIC_COLUMNS if k not in row]
        if missing:
            raise ValueError(f"row is missing metric column(s) {missing}; it uses an earlier metric schema; "
                             "pass force=True to re-simulate anyway")
    if row.get("git_commit") and row["git_commit"] != git_commit():
        warnings.warn(f"row was produced at {row['git_commit']}, code is at {git_commit()}; results may differ")
    new, sol = _run(params_from_dict({k: v for k, v in row.items() if k.startswith('p_')}), row["command"], row["ic"], int(float(row["ic_seed"])), config,
                    embed_config="config_json" in row, keep=save_traces is not None)
    traces = None
    if sol is not None and save_traces is not None:
        cut = int(np.searchsorted(sol.t, config.duration_ms - config.analysis_ms - 1e-6))
        traces = {"t": sol.t, "y": sol.y, "analysis_start": cut}
        if save_traces is not True:
            np.savez_compressed(save_traces, **traces)
    return new, traces


def metrics_equal(a, b):
    """True if the metric columns of two rows agree exactly (NaN == NaN; CSV strings are parsed)."""
    for k in METRIC_COLUMNS:
        x, y = a.get(k), b.get(k)
        if k in FLAG_METRICS:
            x, y = (x == "True" if isinstance(x, str) else x), (y == "True" if isinstance(y, str) else y)
        elif k != "classification":
            x, y = (float(x) if x not in (None, "") else np.nan), (float(y) if y not in (None, "") else np.nan)
            if np.isnan(x) and np.isnan(y):
                continue
        if x != y:
            return False
    return True


# ----------------------------------------------------------------------------- objective

def as_float(v):
    """float from numbers, numpy scalars and numeric strings ('' / None / junk -> NaN)."""
    try:
        return float(v)
    except (TypeError, ValueError):
        return np.nan


def as_flag(v):
    """bool from bool, np.bool_, numbers and the strings 'True'/'False'/'1'/'0' (None / '' / junk -> False)."""
    if isinstance(v, str):
        return v.strip().lower() in ("true", "1", "1.0")
    try:
        return bool(v) if v is not None and not (isinstance(v, float) and np.isnan(v)) else False
    except (TypeError, ValueError):
        return False


def _apply_cap(value, cap):
    """Return ``value`` unchanged when ``cap`` is None; otherwise min(value, cap)."""
    value = float(value)
    return value if cap is None else float(min(value, cap))


def ui_term(rec, command, config):
    """The UI term of J (NaN = undefined, a failure).  Capped at ``ui_cap`` when that ceiling is set.
    Works from ``ui_raw`` and P/A (or ``phase_step_1..5`` for ``'smooth'``), so a stored row can be re-scored
    under any ``ui_gate``:
      'in_band'      P/A inside the command's band: min(max(0, UI - ui_tol), cap); outside: 0 (no term)
      'abs_pa_floor' |P/A| >= ui_pa_floor: min(max(0, UI - ui_tol), cap); otherwise 0
      'always'       min(max(0, UI - ui_tol), cap) everywhere
      'max_outside'  inside the band min(max(0, UI - ui_tol), cap), outside the band exactly cap
      'smooth'       cliff-free std(steps) / max(|sum(steps)|, ui_pa_floor), then hinge/cap (equals UI for |P/A| >= ui_pa_floor)
      'off'          0 (UI is recorded, not scored)
    Production no-floor configs set ``ui_tol = 0`` and ``ui_cap = null``, so the term scores from zero with no ceiling.
    """
    gate = config.ui_gate
    if gate == "off":
        return 0.0
    if gate == "smooth":
        missing = [c for c in STEP_COLUMNS if c not in rec]
        if missing:
            raise ValueError(f"row has no phase step columns ({', '.join(missing)}); it cannot be scored with ui_gate='smooth'")
        steps = np.array([as_float(rec.get(c)) for c in STEP_COLUMNS], dtype=float)
        if not np.all(np.isfinite(steps)):
            return np.nan
        ui_eff = float(np.std(steps)) / max(abs(float(steps.sum())), float(config.ui_pa_floor))
        return _apply_cap(max(0.0, ui_eff - config.ui_tol), config.ui_cap)
    ui = as_float(rec.get("ui_raw"))
    pa = as_float(rec.get("pa_cycles"))
    inside = bool(np.isfinite(pa) and band_distance(pa, config.pa_bands[command]) == 0.0)
    if gate == "max_outside":
        if not inside and np.isfinite(pa):
            return float(config.ui_cap)
    elif gate == "in_band" and not inside:
        return 0.0
    elif gate == "abs_pa_floor" and not (np.isfinite(pa) and abs(pa) >= config.ui_pa_floor):
        return 0.0
    return _apply_cap(max(0.0, ui - config.ui_tol), config.ui_cap) if np.isfinite(ui) else np.nan


def stability_term(rec, config):
    """Unweighted stability term: phase_drift_cycles + amp_drift_frac, optionally capped, or 0 when stability_weight == 0."""
    if config.stability_weight == 0.0:
        return 0.0
    if "phase_drift_cycles" not in rec or "amp_drift_frac" not in rec:
        raise ValueError("row has no stability columns (phase_drift_cycles, amp_drift_frac); it cannot be scored with stability_weight > 0")
    pd, ad = as_float(rec.get("phase_drift_cycles")), as_float(rec.get("amp_drift_frac"))
    return _apply_cap(pd + ad, config.stability_cap) if (np.isfinite(pd) and np.isfinite(ad)) else np.nan


def wrong_step_term(rec, command, config):
    """Unweighted wrong-sign phase-step term: sum_k max(0, -sgn * step_k) (sgn = +1 AVB, -1 AVA), or 0 when wrong_step_weight == 0."""
    if config.wrong_step_weight == 0.0:
        return 0.0
    if command not in COMMANDS:
        raise ValueError(f"command must be one of {COMMANDS}; got {command!r}")
    missing = [c for c in STEP_COLUMNS if c not in rec]
    if missing:
        raise ValueError(f"row has no phase step columns ({', '.join(missing)}); it cannot be scored with wrong_step_weight > 0")
    steps = [as_float(rec.get(c)) for c in STEP_COLUMNS]
    if not all(np.isfinite(s) for s in steps):
        return np.nan
    sgn = 1.0 if command == "AVB" else -1.0
    return float(sum(max(0.0, -sgn * s) for s in steps))


def dc_term(rec, config):
    """Unweighted DC-offset term: max(0, dc_h1 - dc_tol), optionally capped, or 0 when dc_weight == 0.
    Production no-floor configs set ``dc_tol = 0`` and ``dc_cap = null``, so any nonzero offset is scored with no ceiling."""
    if config.dc_weight == 0.0:
        return 0.0
    if "dc_h1" not in rec:
        raise ValueError("row has no dc_h1 column; it cannot be scored with dc_weight > 0")
    dc = as_float(rec.get("dc_h1"))
    return _apply_cap(max(0.0, dc - config.dc_tol), config.dc_cap) if np.isfinite(dc) else np.nan


def asym_term(rec, config):
    """Unweighted peak-asymmetry term: max(0, pk_asym - asym_tol), or 0 when asym_weight == 0.
    Production no-floor configs set ``asym_tol = 0``, so any nonzero peak asymmetry is scored."""
    if config.asym_weight == 0.0:
        return 0.0
    if "pk_asym" not in rec:
        raise ValueError("row has no pk_asym column; it cannot be scored with asym_weight > 0")
    asym = as_float(rec.get("pk_asym"))
    return float(max(0.0, asym - config.asym_tol)) if np.isfinite(asym) else np.nan


def mid_amp_term(rec, config):
    """Unweighted mid-body amplitude-floor term: max(0, mid_amp_floor - mid_amp_ratio), or 0 when mid_amp_weight == 0."""
    if config.mid_amp_weight == 0.0:
        return 0.0
    if "mid_amp_ratio" not in rec:
        raise ValueError("row has no mid_amp_ratio column; it cannot be scored with mid_amp_weight > 0")
    ratio = as_float(rec.get("mid_amp_ratio"))
    return float(max(0.0, config.mid_amp_floor - ratio)) if np.isfinite(ratio) else np.nan


def command_terms(rec, command, config=None):
    """The ten J_c terms (unweighted) from a score row (flags/numbers may be CSV strings); NaN = undefined."""
    config = ScoreConfig() if config is None else config
    pa, f = as_float(rec.get("pa_cycles")), as_float(rec.get("frequency_hz"))
    return {
        "pa": band_distance(pa, config.pa_bands[command]) if np.isfinite(pa) else np.nan,
        "dv_phase": as_float(rec.get("mean_abs_dv_phase_dev")),
        "freq": band_distance(f, config.freq_band) if np.isfinite(f) else np.nan,
        "linearity": 1.0 - as_float(rec.get("linearity_r2")),
        "ui": ui_term(rec, command, config),
        "stability": stability_term(rec, config),
        "wrong_step": wrong_step_term(rec, command, config),
        "dc": dc_term(rec, config),
        "asym": asym_term(rec, config),
        "mid_amp": mid_amp_term(rec, config),
    }


def failure_reason(rec, terms, config=None):
    if rec.get("status") != "ok":
        return rec.get("status")
    if as_flag(rec.get("too_few_cycles")):
        return "too_few_cycles"
    if rec.get("classification") != "rhythm":
        return f"no_rhythm:{rec.get('classification')}"
    for flag, reason in (("alternation_flag", "alternation_lost"), ("harmonic_flag", "harmonic_flag"), ("unwrap_flag", "unwrap_flag")):
        if as_flag(rec.get(flag)):
            return reason
    if config is not None and config.enforce_drift_flag:
        if "drift_flag" not in rec or "phase_drift_cycles" not in rec:
            raise ValueError("row has no drift columns (drift_flag, phase_drift_cycles); it cannot be scored with enforce_drift_flag=True")
        if as_flag(rec.get("drift_flag")):
            return "drift_flag"
    bad = [k for k, v in terms.items() if not np.isfinite(v)]
    if config is not None and config.enforce_drift_flag and config.stability_weight == 0.0:
        if not np.isfinite(as_float(rec.get("phase_drift_cycles"))):
            bad.append("phase_drift")
    return f"undefined:{'+'.join(bad)}" if bad else ""


def command_objective(rec, command, config=None):
    """(contribution, failed_reason, terms) of one row: J_c, or ``config.penalty`` if failed.  Always finite."""
    config = ScoreConfig() if config is None else config
    if "ui_raw" not in rec and config.ui_gate not in ("off", "smooth"):
        raise ValueError("row has no ui_raw column (it predates the core rewrite); it cannot be re-scored")
    if config.ui_gate == "smooth" and any(c not in rec for c in STEP_COLUMNS):
        missing = [c for c in STEP_COLUMNS if c not in rec]
        raise ValueError(f"row has no phase step columns ({', '.join(missing)}); it cannot be scored with ui_gate='smooth'")
    if config.stability_weight > 0.0 and ("phase_drift_cycles" not in rec or "amp_drift_frac" not in rec):
        raise ValueError("row has no stability columns (phase_drift_cycles, amp_drift_frac); it cannot be scored with stability_weight > 0")
    if config.enforce_drift_flag and ("drift_flag" not in rec or "phase_drift_cycles" not in rec):
        raise ValueError("row has no drift columns (drift_flag, phase_drift_cycles); it cannot be scored with enforce_drift_flag=True")
    if config.wrong_step_weight > 0.0 and any(c not in rec for c in STEP_COLUMNS):
        missing = [c for c in STEP_COLUMNS if c not in rec]
        raise ValueError(f"row has no phase step columns ({', '.join(missing)}); it cannot be scored with wrong_step_weight > 0")
    if config.dc_weight > 0.0 and "dc_h1" not in rec:
        raise ValueError("row has no dc_h1 column; it cannot be scored with dc_weight > 0")
    if config.asym_weight > 0.0 and "pk_asym" not in rec:
        raise ValueError("row has no pk_asym column; it cannot be scored with asym_weight > 0")
    if config.mid_amp_weight > 0.0 and "mid_amp_ratio" not in rec:
        raise ValueError("row has no mid_amp_ratio column; it cannot be scored with mid_amp_weight > 0")
    try:
        terms = command_terms(rec, command, config)
        reason = failure_reason(rec, terms, config)
        Jc = np.nan if reason else float(
            sum(w * terms[k] for w, k in zip(config.weights, TERMS[:5]))
            + config.stability_weight * terms["stability"]
            + config.wrong_step_weight * terms["wrong_step"]
            + config.dc_weight * terms["dc"]
            + config.asym_weight * terms["asym"]
            + config.mid_amp_weight * terms["mid_amp"]
        )
        if not reason and not np.isfinite(Jc):
            reason = "undefined:J"
    except Exception as exc:  # noqa: BLE001
        terms, reason, Jc = {k: np.nan for k in TERMS}, f"objective_exception:{type(exc).__name__}", np.nan
    return (config.penalty if reason else Jc), reason, terms


def default_ics(k):
    """The first ``k`` initial conditions: rest, then random voltage starts with seeds 1, 2, ..."""
    return [("rest", 0)] + [("rand", s) for s in range(1, int(k))]


def evaluate_ics(params, command, ics, config):
    out = []
    for ic in ics:
        name, seed = (ic, 0) if isinstance(ic, str) else (ic[0], int(ic[1]))
        rec = score(params, command, ic=name, ic_seed=seed, config=config, embed_config=False)
        contribution, reason, terms = command_objective(rec, command, config)
        out.append({"J": contribution, "failed": reason, "terms": terms, "record": rec})
    return out


def aggregate(values, how):
    return float(np.max(values)) if how == "worst" else float(np.mean(values))


def combine_commands(J_by_command, config):
    """Combine per-command scalar objectives {command: J_c} into candidate J.
    Non-finite values are replaced with ``config.penalty``.
      'sum':        sum_c J_c
      'bottleneck': max_c J_c + config.command_min_weight * min_c J_c
    """
    vals = []
    for c in COMMANDS:
        v = as_float(J_by_command[c])
        vals.append(v if np.isfinite(v) else float(config.penalty))
    if config.command_aggregate == "bottleneck":
        return float(max(vals) + config.command_min_weight * min(vals))
    elif config.command_aggregate == "sum":
        return float(sum(vals))
    else:
        raise ValueError(f"unknown command_aggregate {config.command_aggregate!r}")


def score_ensemble(params, command, ics, config=None):
    """(per-IC rows, summary row): the summary has the parameters, ``n_ic``, ``n_failed``, ``ic_worst`` and for J and every
    scalar metric ``<name>_mean/_worst/_sd/_range`` (NaN-ignoring; worst = value in the IC with the largest J)."""
    config = ScoreConfig() if config is None else config
    ev = evaluate_ics(params, command, ics, config)
    rows, J = [e["record"] for e in ev], np.array([e["J"] for e in ev])
    w = int(np.argmax(J))
    summary = {"command": command, "metric_hash": config.metric_hash(), "objective_hash": config.objective_hash(),
               "n_ic": len(rows), "n_failed": int(sum(bool(e["failed"]) for e in ev)),
               "ic_worst": f"{rows[w]['ic']}:{rows[w]['ic_seed']}"}
    summary.update({k: rows[0][k] for k in PARAM_COLUMNS})

    def stats(name, vals, worst):
        vals = np.asarray(vals, dtype=float)
        ok = vals[np.isfinite(vals)]
        summary.update({f"{name}_mean": float(ok.mean()) if ok.size else np.nan, f"{name}_worst": float(worst),
                        f"{name}_sd": float(ok.std()) if ok.size else np.nan, f"{name}_range": float(np.ptp(ok)) if ok.size else np.nan})

    stats("J", J, J[w])
    for k in FLOAT_METRICS:
        v = [r[k] for r in rows]
        stats(k, v, v[w])
    return rows, summary


def objective(params, config=None, ics=None):
    """(J, details) for one parameter set under both commands.  Never raises; J is finite."""
    config = ScoreConfig() if config is None else config
    ics = default_ics(config.ensemble_k) if ics is None else list(ics)
    J_by_command, details = {}, {}
    for c in COMMANDS:
        try:
            ev = evaluate_ics(params, c, ics, config)
            Jc = aggregate([e["J"] for e in ev], config.ensemble_aggregate)
            worst = ev[int(np.argmax([e["J"] for e in ev]))]
            failed = [e["failed"] for e in ev if e["failed"]]
            reason = (failed[0] if len(ev) == 1 else f"{len(failed)}_of_{len(ev)}:{failed[0]}") if failed else ""
            details[c] = {"J": Jc, "failed": reason, "terms": worst["terms"], "record": worst["record"], "per_ic": ev}
        except Exception as exc:  # noqa: BLE001
            Jc = config.penalty
            details[c] = {"J": Jc, "failed": f"objective_exception:{type(exc).__name__}", "terms": {}, "record": {}, "per_ic": []}
        J_by_command[c] = Jc
    return combine_commands(J_by_command, config), details
