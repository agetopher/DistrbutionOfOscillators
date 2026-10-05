"""Score one parameter set: ``score`` (one command) and ``objective`` (both commands -> J).

score(params, command, ic="rest")
    Simulates 30 s (BDF, rtol 1e-6, atol 1e-8, max step 2.5 ms, sampled every 10 ms, BLAS limited
    to one thread), discards the first half (samples ``t.size // 2`` onward, as the 10/5 scripts),
    and returns a flat dict of parameters, status and metrics.  Never raises: invalid parameters,
    solver failure and exceptions become ``status`` != 'ok' with ``error`` filled.

objective(params)
    J = J_AVA + J_AVB + Pi, with
        J_c = w1 d(P/A, B_c) + w2 |phi_DV - 0.5| + w3 d(f, [0.25, 0.6]) + w4 (1 - R^2) + w5 UI,
    d(x, [lo, hi]) = distance to the band (0 inside), B_AVB = [1.24, 1.63], B_AVA = [-1.43, -0.71],
    default w = (1, 1, 0.5, 0.5, 5).  A command is *failed* if its status is not 'ok', it is not
    classified 'rhythm', its unwrap flag is set, or any J_c term is not finite; a failed command
    contributes PENALTY (1e3) and no J_c term.  So J >= 1e3 means at least one command failed.
"""

import traceback

import numpy as np

from . import metrics as campaign_metrics
from . import model
from .params import COMMANDS, CampaignParams, apply

BANDS = {"AVB": (1.24, 1.63), "AVA": (-1.43, -0.71)}
FREQ_BAND = (0.25, 0.6)
DEFAULT_WEIGHTS = (1.0, 1.0, 0.5, 0.5, 5.0)
PENALTY = 1000.0
TERMS = ("pa", "dv_phase", "freq", "linearity", "ui")


def band_distance(x, band):
    lo, hi = band
    return float(max(lo - x, 0.0, x - hi))


def score(params, command, ic="rest", duration_ms=model.DURATION_MS, fast=False):
    """Simulate and measure one (params, command, ic).  Never raises."""
    rec = {"command": command, "ic": ic, "duration_ms": duration_ms, "fast": fast, "status": "ok", "error": ""}
    try:
        rec.update({f"p_{k}": v for k, v in params.to_dict().items()})
        problems = params.problems()
        if command not in COMMANDS:
            problems.append(f"command must be one of {COMMANDS}")
        if problems:
            rec.update(status="invalid_params", error="; ".join(problems))
            return rec
        setup = apply(params, command)
        with model.blas_single_thread():
            with np.errstate(all="ignore"):
                sol = model.simulate(setup, ic=ic, duration_ms=duration_ms, fast=fast)
            rec.update(solver_success=bool(sol.success), solver_message=str(sol.message), nfev=int(sol.nfev))
            if not sol.success or sol.t.size == 0 or sol.t[-1] < duration_ms - 1e-6:
                rec.update(status="solver_failure", error=str(sol.message))
                return rec
            if not np.all(np.isfinite(sol.y)):
                rec.update(status="solver_failure", error="non-finite state")
                return rec
            cut = sol.t.size // 2
            t = sol.t[cut:] - sol.t[cut]
            v = sol.y[: len(setup.current), cut:]
            m = campaign_metrics.run_metrics(t, v)
            if setup.proprio_matrix is not None:
                kappa = sol.y[2 * len(setup.current):, cut:]
                m["kappa_pp_mv"] = float(np.mean(np.ptp(kappa, axis=1)))
        for k, val in m.items():
            rec[k] = val.tolist() if isinstance(val, np.ndarray) else val
    except Exception as exc:  # noqa: BLE001 - the scorer must never raise
        rec.update(status="exception", error=f"{type(exc).__name__}: {exc}\n{traceback.format_exc(limit=3)}")
    return rec


def command_terms(rec, command):
    """The five J_c terms (unweighted) from a score record; NaN where undefined."""
    g = lambda k: rec.get(k, np.nan)
    return {
        "pa": band_distance(g("pa_cycles"), BANDS[command]) if np.isfinite(g("pa_cycles")) else np.nan,
        "dv_phase": g("mean_abs_dv_phase_dev"),
        "freq": band_distance(g("frequency_hz"), FREQ_BAND) if np.isfinite(g("frequency_hz")) else np.nan,
        "linearity": 1.0 - g("linearity_r2"),
        "ui": g("ui"),
    }


def failure_reason(rec, terms):
    if rec.get("status") != "ok":
        return rec.get("status")
    if rec.get("classification") != "rhythm":
        return f"no_rhythm:{rec.get('classification')}"
    if rec.get("unwrap_flag"):
        return "unwrap_flag"
    bad = [k for k, v in terms.items() if not np.isfinite(v)]
    return f"undefined:{'+'.join(bad)}" if bad else ""


def objective(params, weights=DEFAULT_WEIGHTS, ic="rest", duration_ms=model.DURATION_MS, fast=False):
    """(J, details) for one parameter set under both commands.  Never raises."""
    J, details = 0.0, {}
    for c in COMMANDS:
        rec = score(params, c, ic=ic, duration_ms=duration_ms, fast=fast)
        terms = command_terms(rec, c)
        reason = failure_reason(rec, terms)
        Jc = np.nan if reason else float(sum(w * terms[k] for w, k in zip(weights, TERMS)))
        J += PENALTY if reason else Jc
        details[c] = {"J": Jc, "failed": reason, "terms": terms, "record": rec}
    return float(J), details
