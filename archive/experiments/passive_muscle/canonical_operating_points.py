"""Canonical AVA 3.0 pA / AVB 2.5 pA operating points with passive (leak-only) muscles.

Compares three muscle models from the exact-rest start (30 s, BDF, max step 5 ms,
rtol 1e-3, atol 1e-6, first 50% discarded): original latching muscles, latching
muscles without recovery ("no_w"), and passive muscles
(C dV/dt = g m1 (L - V) - I_syn - I_gap; g_leak = g*m1 = 0.7 nS, the matched leak of
``bistable_to_leaky_homotopy.py``).  Reports neuron-trace agreement, muscle waveforms,
the OLD muscle metrics next to the NEW graded metrics (definitions: src/graded_metrics.py; D-V signal primary),
old threshold-based vs new fundamental-phase activation order, and one matched-trace
figure.

    python experiments/passive_muscle/canonical_operating_points.py
"""

import argparse
import csv
import json
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))

import activation
import analysis
import frequency_locking
import graded_metrics as gm
import segment
import settings
from muscle_free_tools import segment_summary as legacy_summary
from passive_muscle_tools import SOLVER, simulate_segment

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT = ROOT / "results" / "passive_muscle" / "canonical"
DRIVES = {"AVA": 3.0, "AVB": 2.5}
MODES = ("latching", "no_w", "passive")


def legacy_order(time, voltage):
    """Old activation order: -45 mV upward crossings anchored to dorsal-minus-ventral peaks."""
    dv = analysis.dorsoventral_activity(voltage, segment.CLASSES)
    try:
        peaks, _ = frequency_locking.reference_peak_times(time, dv, prominence=10.0)
    except ValueError:
        return {"reference": "no D-V peaks (prominence 10)", "cells": {}, "n_crossing": 0}
    cells = activation.ordered_neuron_indices(segment.CLASSES, include_muscles=True)
    events = activation.threshold_crossings(time, voltage, settings.T, cells)
    stats = activation.cycle_anchored_statistics(events, peaks, cells)
    return {"reference": "D-V peaks", "cells": {s["cell_index"]: s for s in stats},
            "n_crossing": len({e["cell_index"] for e in events})}


def analyze(branch, mode, time, voltage, control=None):
    classes = segment.CLASSES
    old = legacy_summary(time, voltage)
    new = gm.graded_segment_summary(time, voltage, classes, control)
    muscles = segment.muscle_indices()
    dv = analysis.dorsoventral_activity(voltage, classes)
    cells = activation.ordered_neuron_indices(classes, include_muscles=True)
    lags = gm.cell_phase_lags(time, voltage, new["frequency_hz"], dv, cells=cells)
    order = legacy_order(time, voltage)
    rows = []
    for c in cells:
        label = activation.neuron_labels(classes, [c])[0]
        stats = order["cells"].get(int(c), {})
        v = voltage[c]
        rows.append({
            "branch": branch, "mode": mode, "cell": label,
            "v_min_mv": float(v.min()), "v_max_mv": float(v.max()), "v_mean_mv": float(v.mean()),
            "peak_to_peak_mv": float(np.ptp(v)),
            "fundamental_pp_mv": gm.swing_metrics(time, v, new["frequency_hz"])["fundamental_pp_mv"],
            "fundamental_fraction": gm.swing_metrics(time, v, new["frequency_hz"])["fundamental_fraction"],
            "frac_time_above_-45mV": float(np.mean(v > settings.T)),
            "new_phase_lag_cycles_behind_dv": lags[c],
            "old_mean_first_phase_cycle_anchored": stats.get("mean_first_phase", np.nan),
            "old_activation_probability": stats.get("activation_probability", np.nan),
        })
    return {"old": old, "new": new, "order": order, "rows": rows, "muscles": muscles}


def draw(axis, time, voltage, cells, window_ms, label_map, spacing=32.0, lo=-75.0):
    keep = time <= window_ms
    for k, c in enumerate(cells):
        base = (len(cells) - 1 - k) * spacing
        axis.plot(time[keep] / 1000, base + voltage[c, keep] - lo, color=activation.CLASS_COLORS[int(segment.CLASSES[c])], lw=0.9)
        axis.axhline(base + settings.L - lo, color="0.8", lw=0.5, zorder=0)
        axis.axhline(base + settings.T - lo, color="0.6", lw=0.5, ls=":", zorder=0)
    axis.set_yticks([(len(cells) - 1 - k) * spacing for k in range(len(cells))],
                    [label_map[c] for c in cells], fontsize=7)
    axis.set_xlim(0, window_ms / 1000)
    axis.set_xlabel("time (s)")


def make_figure(runs, output, window_ms):
    cells_all = activation.ordered_neuron_indices(segment.CLASSES, include_muscles=True)
    label_map = dict(zip(cells_all, activation.neuron_labels(segment.CLASSES, cells_all)))
    neurons = [c for c in cells_all if segment.CLASSES[c] <= 7]
    muscles = list(segment.muscle_indices())
    fig, axes = plt.subplots(2, 3, figsize=(17, 9.5), gridspec_kw={"width_ratios": [1.4, 1, 1]})
    for row, branch in enumerate(DRIVES):
        t, v_lat = runs[branch, "latching"]["trace"]
        _, v_pas = runs[branch, "passive"]["trace"]
        draw(axes[row, 0], t, v_pas, neurons, window_ms, label_map, spacing=70.0)
        axes[row, 0].set_title(f"{branch} {DRIVES[branch]:g} pA: neurons (identical under both muscle models)", fontsize=9)
        for col, (name, v) in enumerate((("latching muscles", v_lat), ("passive muscles", v_pas)), start=1):
            draw(axes[row, col], t, v, muscles, window_ms, label_map, spacing=50.0)
            axes[row, col].set_title(f"{branch}: {name} (dotted = -45 mV)", fontsize=9)
    fig.suptitle("Canonical operating points: latching vs passive muscles (same scale; grey line = rest, dotted = -45 mV)")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(output / "matched_traces.png", dpi=150)
    plt.close(fig)


def fmt(x, spec=".3f"):
    return "nan" if x is None or not np.isfinite(x) else format(x, spec)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    p.add_argument("--window-ms", type=float, default=5000.0)
    args = p.parse_args(argv)
    settings.reset_defaults()
    segment.configure()
    args.output.mkdir(parents=True, exist_ok=True)

    runs, all_rows, summary = {}, [], {}
    for branch, drive in DRIVES.items():
        for mode in MODES:
            print(f"{branch} {mode}", flush=True)
            t, v = simulate_segment(branch, drive, mode, **SOLVER)
            runs[branch, mode] = {"trace": (t, v)}
        control = gm.graded_segment_summary(*runs[branch, "latching"]["trace"], segment.CLASSES)
        for mode in MODES:
            t, v = runs[branch, mode]["trace"]
            res = analyze(branch, mode, t, v, control)
            runs[branch, mode]["res"] = res
            all_rows += res["rows"]
        neurons = segment.CLASSES <= 7
        diff = {m: float(np.abs(runs[branch, m]["trace"][1][neurons] - runs[branch, "latching"]["trace"][1][neurons]).max())
                for m in ("no_w", "passive")}
        summary[branch] = {"drive_pA": drive, "neuron_max_abs_diff_vs_latching_mv": diff}
        for mode in MODES:
            res = runs[branch, mode]["res"]
            new = {k: v for k, v in res["new"].items() if not isinstance(v, dict)}
            summary[branch][mode] = {
                "old": res["old"], "new": new,
                "old_muscles_crossing_-45mV": int(sum(1 for c in segment.muscle_indices()
                                                     if np.any(runs[branch, mode]["trace"][1][c] > settings.T))),
                "old_reference": res["order"]["reference"],
                "dv_activation_ratio": res["new"].get("dv_activation_ratio"),
                "active_muscles_new": res["new"].get("active_muscles"),
                "muscle_recruitment_index": res["new"].get("muscle_recruitment_index"),
            }
    with (args.output / "cell_metrics.csv").open("w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(all_rows[0]))
        w.writeheader()
        w.writerows(all_rows)
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2, default=float) + "\n")
    make_figure(runs, args.output, args.window_ms)

    for branch in DRIVES:
        print(f"\n== {branch} {DRIVES[branch]} pA; neuron max|diff| vs latching (mV): {summary[branch]['neuron_max_abs_diff_vs_latching_mv']}")
        for mode in MODES:
            s = summary[branch][mode]
            o, n = s["old"], s["new"]
            print(f"{mode:9s} OLD f={fmt(o['frequency_hz'])} phase={fmt(o['dv_phase'])} "
                  f"Dswing={fmt(o['dorsal_swing_mv'],'.1f')} Vswing={fmt(o['ventral_swing_mv'],'.1f')} | "
                  f"NEW f={fmt(n['frequency_hz'])} (neuron {fmt(n['neuron_frequency_hz'])}) phase={fmt(n['dv_phase_cycles'])} "
                  f"D-V fund={fmt(n['dv_fundamental_pp_mv'],'.1f')} (ratio {fmt(n.get('dv_activation_ratio'),'.2f')}) "
                  f"Dpp={fmt(n['dorsal_swing_mv'],'.1f')} (fund {fmt(n['dorsal_fundamental_pp_mv'],'.1f')}, frac {fmt(n['dorsal_fundamental_fraction'],'.2f')}) "
                  f"Vpp={fmt(n['ventral_swing_mv'],'.1f')} (fund {fmt(n['ventral_fundamental_pp_mv'],'.1f')}, frac {fmt(n['ventral_fundamental_fraction'],'.2f')}) "
                  f"muscles>-45mV={s['old_muscles_crossing_-45mV']}/6")
    print(f"\nSaved to {args.output}")


if __name__ == "__main__":
    main()
