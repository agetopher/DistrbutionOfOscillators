"""Score one parameter set: ``score`` (one row), ``rerun`` (re-simulate a row), ``score_ensemble``, ``objective``.

Every scoring choice lives in ``ScoreConfig`` (``config.py``); its hash is stored in each row.

score(params, command, ic="rest", ic_seed=0, config=None)
    Simulates ``config.duration_ms`` (BDF, rtol 1e-6, atol 1e-8, max step 2.5 ms, sampled every 10 ms,
    BLAS limited to one thread), analyses the last ``config.analysis_ms``, and returns ONE flat dict
    of scalars: parameters (``p_*``), run identity (command, ic, ic_seed, fast, metric_hash, objective_hash,
    git_commit, blas_threads, wall_time_s, status, error) and metrics (``METRIC_COLUMNS``).  No traces
    and no arrays: ``ROW_COLUMNS`` is the fixed column order.  Never raises: invalid parameters,
    solver failure and exceptions become ``status`` != 'ok' with ``error`` filled.

rerun(row, save_traces=None)
    Rebuilds params, ic, command and config from a row (also from CSV strings) and re-simulates.
    Returns (new row, traces).  The metric columns equal the stored ones exactly on the same machine
    with BLAS pinned to one thread (``score`` does that).

score_ensemble(params, command, ics, config)
    Per-IC rows plus one summary row (mean, worst, s.d., range of each scalar metric).

objective(params, config=None, ics=None)
    J = sum over commands of the aggregate over the ensemble ICs (``config.ensemble_k`` ICs, aggregate
    ``config.ensemble_aggregate``) of
        J_c = w1 d(P/A, B_c) + w2 |phi_DV - 0.5| + w3 d(f, freq_band) + w4 (1 - R^2) + w5 UI,
    d(x, [lo, hi]) = distance to the band (0 inside).  A command is *failed* if its status is not 'ok',
    it is not classified 'rhythm', too_few_cycles, alternation_flag, harmonic_flag or unwrap_flag is set, or
    any term is not finite (a UI that the gate closed is no term); a failed command contributes ``config.penalty`` and no J_c
    term.  J is always finite.  With K = 1, J >= penalty iff a command failed; with K > 1 and the 'mean'
    aggregate a failed IC adds penalty / K to that command, so read ``details[c]['failed']`` (and
    ``details[c]['per_ic']``) rather than comparing J with the penalty.  UI enters capped at ``ui_cap`` (see
    ``ui_term`` for the gate options); the other terms are not capped.
"""

import functools
import platform
import subprocess
import time as _time
import traceback
import warnings
from dataclasses import fields
from pathlib import Path

import numpy as np

from . import metrics as campaign_metrics
from . import model
from .config import ScoreConfig, config_from_json
from .metrics import band_distance
from .params import COMMANDS, CampaignParams, apply, drive_scales, from_dict

DEFAULT_WEIGHTS = ScoreConfig().weights
TERMS = ("pa", "dv_phase", "freq", "linearity", "ui")
PENALTY = ScoreConfig().penalty

FLOAT_METRICS = (
    "frequency_hz", "side_frequency_hz", "pa_cycles", "linearity_r2",
    "phase_step_1", "phase_step_2", "phase_step_3", "phase_step_4", "phase_step_5",
    "mean_abs_dv_phase_dev", "dv_fundamental_pp_mv", "cycle_cv", "n_cycles", "kappa_pp_mv",
    "ui_raw", "frequency_segment", "alternation_lost_fraction",
)
FLAG_METRICS = ("unwrap_flag", "harmonic_flag", "too_few_cycles", "alternation_flag")
METRIC_COLUMNS = FLOAT_METRICS + ("classification",) + FLAG_METRICS
PARAM_COLUMNS = tuple(f"p_{f.name}" for f in fields(CampaignParams))
ENV_COLUMNS = ("numpy_version", "scipy_version", "blas", "platform", "cpu")
IDENTITY_COLUMNS = ("command", "ic", "ic_seed", "fast", "metric_hash", "objective_hash", "git_commit", "blas_threads",
                    "wall_time_s", "status", "error", "nfev", "drive_clipped") + ENV_COLUMNS
ROW_COLUMNS = IDENTITY_COLUMNS + PARAM_COLUMNS + METRIC_COLUMNS  # plus 'config_json' when embedded


def _git(*args):
    return subprocess.run(["git", *args], cwd=Path(__file__).resolve().parent, capture_output=True, text=True,
                          check=True).stdout.strip()


def compute_git_commit():
    """Short HEAD sha plus '+dirty' if ANY tracked file differs from HEAD (staged or not) or any untracked,
    non-ignored file exists under src/ or data/ (repo-root relative)."""
    try:
        sha = _git("rev-parse", "--short=10", "HEAD")
        tracked = _git("status", "--porcelain", "--untracked-files=no")
        untracked = _git("ls-files", "--others", "--exclude-standard", "--", ":/src", ":/data")
        return sha + ("+dirty" if tracked or untracked else "")
    except Exception:  # noqa: BLE001
        return "unknown"


@functools.lru_cache(maxsize=1)
def git_commit():
    return compute_git_commit()


@functools.lru_cache(maxsize=1)
def environment():
    """numpy / scipy versions, BLAS vendor+version, platform and CPU (cached; stored in every row)."""
    import numpy
    import scipy

    blas = ""
    try:
        from threadpoolctl import threadpool_info

        blas = ";".join(f"{i.get('internal_api')} {i.get('version')}" for i in threadpool_info()
                        if i.get("user_api") == "blas")
    except Exception:  # noqa: BLE001
        pass
    if not blas:
        try:
            cfg = numpy.show_config(mode="dicts")
            blas = f"{cfg['Build Dependencies']['blas']['name']} {cfg['Build Dependencies']['blas'].get('version', '')}"
        except Exception:  # noqa: BLE001
            blas = "unknown"
    cpu = platform.processor() or platform.machine()
    try:
        cpu = subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True,
                             check=True).stdout.strip() or cpu
    except Exception:  # noqa: BLE001
        try:
            cpu = next(l.split(":", 1)[1].strip() for l in open("/proc/cpuinfo") if l.startswith("model name"))
        except Exception:  # noqa: BLE001
            pass
    return {"numpy_version": numpy.__version__, "scipy_version": scipy.__version__, "blas": blas,
            "platform": platform.platform(), "cpu": cpu}


def _blas_threads():
    from threadpoolctl import threadpool_info

    counts = [i["num_threads"] for i in threadpool_info() if i.get("user_api") == "blas"]
    return int(max(counts)) if counts else 0


def _empty_row(params, command, ic, ic_seed, config, embed_config):
    rec = {c: np.nan for c in FLOAT_METRICS}
    rec.update({"classification": None, **{c: None for c in FLAG_METRICS}})
    rec.update(command=command, ic=ic, ic_seed=int(ic_seed), fast=bool(config.fast), metric_hash=config.metric_hash(),
               objective_hash=config.objective_hash(), git_commit=git_commit(), blas_threads=0, wall_time_s=np.nan,
               status="ok", error="", nfev=-1, drive_clipped=False, **environment())
    rec.update({f"p_{k}": v for k, v in params.to_dict().items()})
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
        setup = apply(params, command)
        rec["drive_clipped"] = bool(drive_scales(params)[1])
        with model.blas_single_thread():
            rec["blas_threads"] = _blas_threads()
            with np.errstate(all="ignore"):
                sol = model.simulate(setup, ic=ic, ic_seed=ic_seed, duration_ms=config.duration_ms, fast=config.fast)
            rec["nfev"] = int(sol.nfev)
            if not sol.success or sol.t.size == 0 or sol.t[-1] < config.duration_ms - 1e-6:
                rec.update(status="solver_failure", error=str(sol.message))
                return rec, sol
            if not np.all(np.isfinite(sol.y)):
                rec.update(status="solver_failure", error="non-finite state")
                return rec, sol
            cut = int(np.searchsorted(sol.t, config.duration_ms - config.analysis_ms - 1e-6))
            t = sol.t[cut:] - sol.t[cut]
            n = len(setup.current)
            m = campaign_metrics.run_metrics(t, sol.y[:n, cut:], config=config, command=command)
            if setup.proprio_matrix is not None:
                m["kappa_pp_mv"] = float(np.mean(np.ptp(sol.y[2 * n:, cut:], axis=1)))
        steps = np.asarray(m.pop("phase_steps_cycles"))
        m.update({f"phase_step_{i + 1}": float(x) for i, x in enumerate(steps)})
        for k in METRIC_COLUMNS:
            if k in m:
                v = m[k]
                rec[k] = bool(v) if k in FLAG_METRICS else (v if k == "classification" else float(v))
    except Exception as exc:  # noqa: BLE001 - the scorer must never raise
        rec.update(status="exception", error=f"{type(exc).__name__}: {exc}\n{traceback.format_exc(limit=3)}")
    rec["wall_time_s"] = _time.perf_counter() - t0
    return rec, (sol if keep else None)


def score(params, command, ic="rest", ic_seed=0, config=None, embed_config=True):
    """Simulate and measure one (params, command, ic, ic_seed) under ``config``.  Never raises.

    ``embed_config=False`` leaves the config JSON out of the row (only the two hashes); keep the config
    elsewhere and pass it to ``rerun``.
    """
    config = ScoreConfig() if config is None else config
    return _run(params, command, ic, ic_seed, config, embed_config)[0]


def score_with_traces(params, command, ic="rest", ic_seed=0, config=None, embed_config=True):
    """(row, traces) in one simulation.  ``traces``: dict with t (ms), y (state x time: V, w, [kappa]) and
    analysis_start, or None if there was no solution."""
    config = ScoreConfig() if config is None else config
    row, sol = _run(params, command, ic, ic_seed, config, embed_config, keep=True)
    return row, _traces(sol, config)


def _traces(sol, config):
    if sol is None:
        return None
    cut = int(np.searchsorted(sol.t, config.duration_ms - config.analysis_ms - 1e-6))
    return {"t": sol.t, "y": sol.y, "analysis_start": cut}


# ----------------------------------------------------------------------------- rerun

def _coerce(value, default):
    if isinstance(value, str):
        if isinstance(default, bool):
            return value == "True"
        if isinstance(default, float):
            return float(value)
        if isinstance(default, int):
            return int(float(value))
    return value


def row_to_params(row):
    """``CampaignParams`` from a row (values may be CSV strings)."""
    base = CampaignParams()
    kw = {}
    for f in fields(CampaignParams):
        key = f"p_{f.name}"
        if key in row:
            kw[f.name] = _coerce(row[key], getattr(base, f.name))
    return from_dict(kw)


def rerun(row, save_traces=None, config=None):
    """Re-simulate a stored row.  Returns (new_row, traces).

    ``config``: a ``ScoreConfig`` (required if the row has no ``config_json``); its ``metric_hash`` must equal the
    row's (objective settings may differ).  ``save_traces``: None (no traces), True (return them) or a path (also saved
    as .npz).  ``traces`` is a dict with ``t`` (ms), ``y`` (state x time: V, w, [kappa]) and
    ``analysis_start`` (index of the first analysed sample), or None.
    """
    if config is None:
        if not row.get("config_json"):
            raise ValueError("row has no config_json; pass config=")
        config = config_from_json(row["config_json"])
    if row.get("metric_hash") and config.metric_hash() != row["metric_hash"]:
        raise ValueError(f"metric hash {config.metric_hash()} != row's {row['metric_hash']}")
    if row.get("git_commit") and row["git_commit"] != git_commit():
        warnings.warn(f"row was produced at {row['git_commit']}, code is at {git_commit()}; results may differ")
    params = row_to_params(row)
    ic, ic_seed = row["ic"], int(float(row["ic_seed"]))
    new, sol = _run(params, row["command"], ic, ic_seed, config, embed_config="config_json" in row,
                    keep=save_traces is not None)
    traces = _traces(sol, config) if save_traces is not None else None
    if traces is not None:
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


# ----------------------------------------------------------------------------- objective terms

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


def ui_term(rec, command, config):
    """The UI term of J (NaN = undefined, a failure).  Always <= ``ui_cap``.

    Works from ``ui_raw`` (the ungated UI; falls back to ``ui`` for old rows) and P/A, so a stored row can be
    re-scored under any ``ui_gate``:
      'in_band'      P/A inside the command's band: min(UI, cap); outside: 0 (no term)
      'abs_pa_floor' |P/A| >= ui_pa_floor: min(UI, cap); otherwise 0
      'always'       min(UI, cap) everywhere
      'max_outside'  inside the band min(UI, cap), outside the band exactly cap (never below the in-band
                     values, so no upward jump at the band edge)
      'off'          0 (UI is recorded, not scored)
    """
    gate = config.ui_gate
    if gate == "off":
        return 0.0
    ui = as_float(rec.get("ui_raw"))
    if not np.isfinite(ui):
        ui = as_float(rec.get("ui"))
    pa = as_float(rec.get("pa_cycles"))
    inside = bool(np.isfinite(pa) and band_distance(pa, config.pa_bands[command]) == 0.0)
    if gate == "max_outside":
        if not inside and np.isfinite(pa):
            return float(config.ui_cap)
    elif gate == "in_band" and not inside:
        return 0.0
    elif gate == "abs_pa_floor" and not (np.isfinite(pa) and abs(pa) >= config.ui_pa_floor):
        return 0.0
    return min(ui, config.ui_cap) if np.isfinite(ui) else np.nan


def command_terms(rec, command, config=None):
    """The five J_c terms (unweighted) from a score row (flags/numbers may be CSV strings); NaN = undefined."""
    config = ScoreConfig() if config is None else config
    pa, f = as_float(rec.get("pa_cycles")), as_float(rec.get("frequency_hz"))
    return {
        "pa": band_distance(pa, config.pa_bands[command]) if np.isfinite(pa) else np.nan,
        "dv_phase": as_float(rec.get("mean_abs_dv_phase_dev")),
        "freq": band_distance(f, config.freq_band) if np.isfinite(f) else np.nan,
        "linearity": 1.0 - as_float(rec.get("linearity_r2")),
        "ui": ui_term(rec, command, config),
    }


def failure_reason(rec, terms):
    if rec.get("status") != "ok":
        return rec.get("status")
    if as_flag(rec.get("too_few_cycles")):
        return "too_few_cycles"
    if rec.get("classification") != "rhythm":
        return f"no_rhythm:{rec.get('classification')}"
    if as_flag(rec.get("alternation_flag")):
        return "alternation_lost"
    if as_flag(rec.get("harmonic_flag")):
        return "harmonic_flag"
    if as_flag(rec.get("unwrap_flag")):
        return "unwrap_flag"
    bad = [k for k, v in terms.items() if not np.isfinite(v)]
    return f"undefined:{'+'.join(bad)}" if bad else ""


def command_objective(rec, command, config=None):
    """(contribution, failed_reason, terms) of one row: J_c, or ``config.penalty`` if failed.  Always finite."""
    config = ScoreConfig() if config is None else config
    try:
        terms = command_terms(rec, command, config)
        reason = failure_reason(rec, terms)
        Jc = np.nan if reason else float(sum(w * terms[k] for w, k in zip(config.weights, TERMS)))
        if not reason and not np.isfinite(Jc):
            reason = "undefined:J"
    except Exception as exc:  # noqa: BLE001
        terms, reason, Jc = {k: np.nan for k in TERMS}, f"objective_exception:{type(exc).__name__}", np.nan
    return (config.penalty if reason else Jc), reason, terms


def default_ics(k):
    """The first ``k`` initial conditions: rest, then random voltage starts with seeds 1, 2, ..."""
    return [("rest", 0)] + [("rand", s) for s in range(1, int(k))]


def _norm_ic(ic):
    return (ic, 0) if isinstance(ic, str) else (ic[0], int(ic[1]))


def evaluate_ics(params, command, ics, config):
    out = []
    for ic in ics:
        name, seed = _norm_ic(ic)
        rec = score(params, command, ic=name, ic_seed=seed, config=config, embed_config=False)
        contribution, reason, terms = command_objective(rec, command, config)
        out.append({"J": contribution, "failed": reason, "terms": terms, "record": rec})
    return out


def aggregate(values, how):
    return float(np.max(values)) if how == "worst" else float(np.mean(values))


def score_ensemble(params, command, ics, config=None):
    """(per-IC rows, summary row).

    The summary row has the parameters and ``n_ic``, ``n_failed``, ``ic_worst`` and, for J and every
    scalar metric, ``<name>_mean``, ``_worst``, ``_sd``, ``_range`` (NaN-ignoring; worst = value in the IC
    with the largest command objective, a failed IC counting as the penalty).
    """
    config = ScoreConfig() if config is None else config
    ev = evaluate_ics(params, command, ics, config)
    rows = [e["record"] for e in ev]
    J = np.array([e["J"] for e in ev])
    w = int(np.argmax(J))
    summary = {"command": command, "metric_hash": config.metric_hash(), "objective_hash": config.objective_hash(), "n_ic": len(rows),
               "n_failed": int(sum(bool(e["failed"]) for e in ev)),
               "ic_worst": f"{rows[w]['ic']}:{rows[w]['ic_seed']}"}
    summary.update({k: rows[0][k] for k in PARAM_COLUMNS})

    def stats(name, vals, worst):
        vals = np.asarray(vals, dtype=float)
        ok = vals[np.isfinite(vals)]
        summary[f"{name}_mean"] = float(ok.mean()) if ok.size else np.nan
        summary[f"{name}_worst"] = float(worst)
        summary[f"{name}_sd"] = float(ok.std()) if ok.size else np.nan
        summary[f"{name}_range"] = float(np.ptp(ok)) if ok.size else np.nan

    stats("J", J, J[w])
    for k in FLOAT_METRICS:
        v = [r[k] for r in rows]
        stats(k, v, v[w])
    return rows, summary


def objective(params, config=None, ics=None):
    """(J, details) for one parameter set under both commands.  Never raises; J is finite."""
    config = ScoreConfig() if config is None else config
    ics = default_ics(config.ensemble_k) if ics is None else list(ics)
    J, details = 0.0, {}
    for c in COMMANDS:
        try:
            ev = evaluate_ics(params, c, ics, config)
            Jc = aggregate([e["J"] for e in ev], config.ensemble_aggregate)
            worst = ev[int(np.argmax([e["J"] for e in ev]))]
            failed = [e["failed"] for e in ev if e["failed"]]
            reason = (failed[0] if len(ev) == 1 else f"{len(failed)}_of_{len(ev)}:{failed[0]}") if failed else ""
            details[c] = {"J": Jc, "failed": reason, "terms": worst["terms"], "record": worst["record"],
                          "per_ic": ev}
        except Exception as exc:  # noqa: BLE001
            Jc = config.penalty
            details[c] = {"J": Jc, "failed": f"objective_exception:{type(exc).__name__}", "terms": {},
                          "record": {}, "per_ic": []}
        if not np.isfinite(Jc):
            Jc = config.penalty
        J += Jc
    return float(J), details
