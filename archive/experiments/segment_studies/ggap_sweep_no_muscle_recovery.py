"""Sweep G_gap on the single 17-cell segment with recovery removed from the muscles.

Each G_gap value is run from the exact rest state under steady AVA and steady AVB
drive. Outputs: all-cell stacked voltage traces across the sweep, summary metrics
versus G_gap, and a CSV of every run.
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

import segment
import settings
from muscle_free_tools import (
    configure_run,
    draw_segment_stack,
    segment_summary,
    simulate_segment,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT = ROOT / "results" / "segment_ggap_sweep_no_muscle_recovery"
DRIVES = {"AVA": 3.0, "AVB": 2.5}  # pA, canonical operating points
BRANCH_COLORS = {"AVA": "#3569a8", "AVB": "#d06b32"}


def run_point(branch, g_gap, args):
    configure_run("segment", g_gap, args.tau_w)
    drive = DRIVES[branch] + args.drive_offset
    muscles = segment.muscle_indices()
    time, voltage = simulate_segment(
        branch, drive, muscles,
        duration_ms=args.duration_ms, sample_ms=args.sample_ms,
        max_step_ms=args.max_step_ms, rtol=args.rtol, atol=args.atol,
        transient_fraction=args.transient_fraction,
    )
    return {
        "g_gap": g_gap,
        "branch": branch,
        "drive_pA": drive,
        "time": time,
        "voltage": voltage,
        **segment_summary(time, voltage),
    }


def save_csv(results, output):
    keys = ["branch", "g_gap", "drive_pA", "frequency_hz", "dorsal_swing_mv",
            "ventral_swing_mv", "dv_phase", "oscillating_neurons"]
    with (output / "ggap_sweep_summary.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys)
        writer.writeheader()
        writer.writerows({k: r[k] for k in keys} for r in results)


def save_traces(results, g_gaps, output, window_ms):
    lookup = {(r["branch"], r["g_gap"]): r for r in results}
    figure, axes = plt.subplots(2, len(g_gaps), figsize=(3.6 * len(g_gaps), 13), squeeze=False)
    for row, branch in enumerate(DRIVES):
        for col, g_gap in enumerate(g_gaps):
            result = lookup[(branch, g_gap)]
            axis = axes[row, col]
            draw_segment_stack(axis, result["time"], result["voltage"], segment.muscle_indices(),
                               window_ms, show_labels=col == 0)
            freq = result["frequency_hz"]
            axis.set_title(
                f"{branch} {result['drive_pA']:g} pA · G_gap={g_gap:g}\n"
                f"f={'n/a' if not np.isfinite(freq) else f'{freq:.2f} Hz'} | "
                f"osc. neurons={result['oscillating_neurons']}",
                fontsize=8,
            )
            if row == 1:
                axis.set_xlabel("time (s)")
    figure.suptitle("Single segment, muscles without recovery: G_gap sweep "
                    f"(dotted = {settings.T:g} mV threshold)")
    figure.tight_layout(rect=(0, 0, 1, 0.96))
    figure.savefig(output / "ggap_sweep_traces.png", dpi=130)
    plt.close(figure)


def save_metrics(results, g_gaps, output):
    figure, axes = plt.subplots(2, 2, figsize=(11, 8))
    for branch in DRIVES:
        rows = [next(r for r in results if r["branch"] == branch and r["g_gap"] == g) for g in g_gaps]
        color = BRANCH_COLORS[branch]
        axes[0, 0].plot(g_gaps, [r["frequency_hz"] for r in rows], "o-", color=color, label=branch)
        axes[0, 1].plot(g_gaps, [r["dorsal_swing_mv"] for r in rows], "o-", color=color, label=f"{branch} dorsal")
        axes[0, 1].plot(g_gaps, [r["ventral_swing_mv"] for r in rows], "s--", color=color, label=f"{branch} ventral")
        axes[1, 0].plot(g_gaps, [r["dv_phase"] for r in rows], "o-", color=color, label=branch)
        axes[1, 1].plot(g_gaps, [r["oscillating_neurons"] for r in rows], "o-", color=color, label=branch)
    labels = (("frequency (Hz)", axes[0, 0]), ("muscle swing (mV)", axes[0, 1]),
              ("D–V phase (0.5 = antiphase)", axes[1, 0]), (f"oscillating neurons (of {int(np.sum(segment.CLASSES <= 7))})", axes[1, 1]))
    for label, axis in labels:
        axis.set_ylabel(label)
        axis.set_xlabel("G_gap (nS)")
        axis.grid(alpha=0.2)
    axes[1, 1].set_ylim(0, int(np.sum(segment.CLASSES <= 7)) + 0.5)
    axes[0, 0].legend()
    axes[0, 1].legend(fontsize=8)
    figure.suptitle("Single segment, muscles without recovery: metrics vs G_gap")
    figure.tight_layout(rect=(0, 0, 1, 0.95))
    figure.savefig(output / "ggap_sweep_metrics.png", dpi=170)
    plt.close(figure)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--g-gaps", type=float, nargs="+",
                        default=[round(x, 6) for x in np.arange(0.0, 0.0300001, 0.005)])
    parser.add_argument("--tau-w", type=float, help="override tau_w (ms); default is the baseline")
    parser.add_argument("--drive-offset", type=float, default=0.0,
                        help="pA added to both canonical AVA/AVB drives")
    parser.add_argument("--duration-ms", type=float, default=30000.0)
    parser.add_argument("--sample-ms", type=float, default=5.0)
    parser.add_argument("--max-step-ms", type=float, default=5.0)
    parser.add_argument("--transient-fraction", type=float, default=0.5)
    parser.add_argument("--rtol", type=float, default=1e-3)
    parser.add_argument("--atol", type=float, default=1e-6)
    parser.add_argument("--window-ms", type=float, default=5000.0)
    parser.add_argument("--n-jobs", type=int, default=-1)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    args.output.mkdir(parents=True, exist_ok=True)
    jobs = [(branch, g) for branch in DRIVES for g in args.g_gaps]
    print(f"{len(jobs)} runs; drives={ {b: d + args.drive_offset for b, d in DRIVES.items()} }, "
          f"tau_w={args.tau_w if args.tau_w is not None else 'baseline'}", flush=True)
    results = Parallel(n_jobs=args.n_jobs)(delayed(run_point)(b, g, args) for b, g in jobs)
    save_csv(results, args.output)
    save_traces(results, args.g_gaps, args.output, args.window_ms)
    save_metrics(results, args.g_gaps, args.output)
    for r in results:
        freq = r["frequency_hz"]
        print(f"{r['branch']} G_gap={r['g_gap']:<6g} f={freq:.3f} Hz  D={r['dorsal_swing_mv']:.1f} "
              f"V={r['ventral_swing_mv']:.1f} mV  phase={r['dv_phase']:.3f}  "
              f"osc.neurons={r['oscillating_neurons']}")
    print(f"Saved results to {args.output}")


if __name__ == "__main__":
    main()
