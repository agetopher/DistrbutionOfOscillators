"""Helpers for summarising sweep rows: group by parameter value, keep only ICs the objective accepts.

A row is *valid* if ``score.command_objective`` gives an empty failure reason (status ok, rhythm, no
too_few_cycles / alternation / harmonic / unwrap flag, all terms defined).  Means and spreads use valid ICs only;
a group where no IC is valid has no statistics, only its failure reasons.
"""

from collections import Counter

import numpy as np

from .score import as_float, command_objective

PLOT_METRICS = ("pa_cycles", "frequency_hz", "mean_abs_dv_phase_dev", "one_minus_r2", "cycle_cv")


def reason_class(reason):
    """Short class of a failure reason, for marker choice."""
    if not reason:
        return "ok"
    for key, cls in (("no_rhythm:latched", "latched"), ("no_rhythm:silent", "silent"), ("alternation", "alternation_lost"),
                     ("unwrap", "unwrap"), ("harmonic", "harmonic"), ("too_few", "too_few_cycles"), ("undefined", "undefined")):
        if reason.startswith(key):
            return cls
    return "other"


def metric_value(row, name):
    return 1.0 - as_float(row.get("linearity_r2")) if name == "one_minus_r2" else as_float(row.get(name))


def annotate(rows, config):
    """Add 'failure' (reason string, '' = valid) to each row (in place) and return the rows."""
    for r in rows:
        r["failure"] = command_objective(r, r["command"], config)[1] or ""
    return rows


def group_stats(rows, param, command, metrics=PLOT_METRICS):
    """Per parameter value: n, n_failed, reasons (Counter of classes), and mean/sd/min/max of each metric over the
    valid ICs only.  ``rows`` must be annotated.  Returns a list sorted by value."""
    out = []
    sel = [r for r in rows if r["sweep_param"] == param and r["command"] == command]
    for v in sorted({float(r["sweep_value"]) for r in sel}):
        g = [r for r in sel if float(r["sweep_value"]) == v]
        valid = [r for r in g if not r["failure"]]
        item = {"value": v, "n": len(g), "n_valid": len(valid), "n_failed": len(g) - len(valid),
                "reasons": Counter(reason_class(r["failure"]) for r in g if r["failure"]), "stats": {}}
        for m in metrics:
            y = np.array([metric_value(r, m) for r in valid])
            y = y[np.isfinite(y)]
            item["stats"][m] = (None if not y.size else {"mean": float(y.mean()), "sd": float(y.std()),
                                                         "min": float(y.min()), "max": float(y.max())})
        out.append(item)
    return out
