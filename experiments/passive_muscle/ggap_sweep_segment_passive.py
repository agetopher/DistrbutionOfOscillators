"""Single-segment G_gap sweep 0-0.03 nS with passive muscles (vs latching-without-w and latching).

Exact-rest start, AVA 3.0 / AVB 2.5 pA, 30 s, BDF, max step 5 ms, rtol 1e-3, atol 1e-6, first 50%
discarded.  For every point three muscle models are run ('passive', 'no_w' = the earlier
ggap_sweep_no_muscle_recovery model, 'latching' = original) and both the OLD metrics
(muscle_free_tools.segment_summary) and NEW graded metrics (src/graded_metrics.py) are stored.

    python experiments/passive_muscle/ggap_sweep_segment_passive.py
"""

import argparse
import csv
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from joblib import Parallel, delayed

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))

import graded_metrics as gm
import segment
import settings
from muscle_free_tools import segment_summary as legacy_summary
from passive_muscle_tools import SOLVER, simulate_segment

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT = ROOT / "results" / "passive_muscle" / "segment_ggap_sweep"
DRIVES = {"AVA": 3.0, "AVB": 2.5}
GGAPS = [0.0, 0.005, 0.01, 0.0125, 0.015, 0.0175, 0.02, 0.025, 0.03]
MODES = ("passive", "no_w", "latching")
COLORS = {"AVA": "#3569a8", "AVB": "#d06b32"}


def run_point(branch, g, mode):
    settings.reset_defaults()
    segment.configure()
    settings.G_gap = float(g)
    t, v = simulate_segment(branch, DRIVES[branch], mode, **SOLVER)
    old = legacy_summary(t, v)
    new = gm.graded_segment_summary(t, v, segment.CLASSES)
    row = {"branch": branch, "g_gap": g, "mode": mode,
           **{f"old_{k}": val for k, val in old.items()},
           **{k: val for k, val in new.items() if not isinstance(val, dict)}}
    return row, (t[t <= 5000], v[:, t <= 5000])


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--g-gaps", type=float, nargs="+", default=GGAPS)
    p.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    p.add_argument("--n-jobs", type=int, default=-1)
    a = p.parse_args(argv)
    a.output.mkdir(parents=True, exist_ok=True)
    jobs = [(b, g, m) for b in DRIVES for g in a.g_gaps for m in MODES]
    out = Parallel(n_jobs=a.n_jobs)(delayed(run_point)(*j) for j in jobs)
    rows = [o[0] for o in out]
    with (a.output / "ggap_sweep_summary.csv").open("w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    fig, axes = plt.subplots(2, 3, figsize=(15, 8))
    spec = [("frequency_hz", "frequency (Hz)"), ("dv_phase_cycles", "D-V phase (0.5 = antiphase)"),
            ("dorsal_fundamental_pp_mv", "dorsal fundamental p-p (mV)"),
            ("ventral_fundamental_pp_mv", "ventral fundamental p-p (mV)"),
            ("old_dv_phase", "OLD peak-timing D-V phase"), ("dv_fundamental_pp_mv", "D-V fundamental p-p (mV)")]
    for ax, (k, lab) in zip(axes.flat, spec):
        for b in DRIVES:
            for m, ls in (("passive", "-"), ("no_w", "--")):
                rs = [r for r in rows if r["branch"] == b and r["mode"] == m]
                ax.plot([r["g_gap"] for r in rs], [r[k] for r in rs], "o" + ls, color=COLORS[b], label=f"{b} {m}", ms=4)
        ax.set_xlabel("G_gap (nS)"); ax.set_ylabel(lab); ax.grid(alpha=.2)
    axes[0, 0].legend(fontsize=7)
    fig.suptitle("Single segment G_gap sweep: passive (solid) vs latching-without-w (dashed) muscles")
    fig.tight_layout(rect=(0, 0, 1, .95))
    fig.savefig(a.output / "ggap_sweep_metrics.png", dpi=150)
    plt.close(fig)
    lookup = {(r["branch"], r["g_gap"], r["mode"]): tv for r, tv in out}
    fig, axes = plt.subplots(2, len(a.g_gaps), figsize=(2.4 * len(a.g_gaps), 5), sharey=True, squeeze=False)
    for i, b in enumerate(DRIVES):
        for j, g in enumerate(a.g_gaps):
            t, v = lookup[b, g, "passive"]
            ax = axes[i, j]
            ax.plot(t / 1000, v[segment.CLASSES == 8].mean(0), color="#1f77b4", lw=.9)
            ax.plot(t / 1000, v[segment.CLASSES == 9].mean(0), color="#d62728", lw=.9)
            ax.set_title(f"{b} G_gap={g:g}", fontsize=8)
    axes[0, 0].set_ylabel("passive muscle V (mV)\nblue dorsal / red ventral")
    fig.tight_layout()
    fig.savefig(a.output / "ggap_sweep_traces.png", dpi=130)
    plt.close(fig)
    for r in rows:
        if r["mode"] == "latching":
            continue
        print(f"{r['branch']} g={r['g_gap']:<7g} {r['mode']:8s} f={r['frequency_hz']:.3f} (neur {r['neuron_frequency_hz']:.3f}) "
              f"ph={r['dv_phase_cycles']:.3f} DVfund={r['dv_fundamental_pp_mv']:.1f} Dfund={r['dorsal_fundamental_pp_mv']:.1f} Vfund={r['ventral_fundamental_pp_mv']:.1f} "
              f"| old f={r['old_frequency_hz']:.3f} ph={r['old_dv_phase']:.3f} osc={r['old_oscillating_neurons']}")


if __name__ == "__main__":
    main()
