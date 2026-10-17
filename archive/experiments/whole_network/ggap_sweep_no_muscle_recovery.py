"""Sweep G_gap on the full 102-cell network with recovery removed from all muscles.

Each G_gap value is run from the exact rest state under steady AVA and steady AVB
drive. Outputs: dorsal/ventral muscle kymograms across the sweep, summary metrics
versus G_gap, per-segment dorsal phase profiles, and a CSV of every run.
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

import network
import settings
from muscle_free_tools import configure_run, simulate_network
from wave_tools import N_SEGMENTS, summarize


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT = ROOT / "results" / "whole_network_ggap_sweep_no_muscle_recovery"
DRIVES = {"AVA": 3.0, "AVB": 2.5}  # pA, canonical operating points
BRANCH_COLORS = {"AVA": "#3569a8", "AVB": "#d06b32"}


def run_point(branch, g_gap, args):
    configure_run("network", g_gap, args.tau_w)
    drive = DRIVES[branch] + args.drive_offset
    muscles = network.muscle_indices()
    time, voltage = simulate_network(
        branch, drive, muscles,
        duration_ms=args.duration_ms, sample_ms=args.sample_ms,
        max_step_ms=args.max_step_ms, rtol=args.rtol, atol=args.atol,
    )
    run = summarize(branch, "no muscle w", time, voltage, np.array([], dtype=int), args, drive)
    window = run["time"] >= run["time"][-1] - 1000.0 * args.window_s
    return {
        "g_gap": g_gap,
        "branch": branch,
        "summary": run["summary"],
        "lags": run["lags"],
        "time": run["time"][window] / 1000.0,
        "dorsal_kymogram": voltage[run["dorsal_indices"]][:, -window.sum():],
        "ventral_kymogram": voltage[run["ventral_indices"]][:, -window.sum():],
    }


def save_csv(results, output):
    rows = [
        {"g_gap": r["g_gap"], **{k: v for k, v in r["summary"].items() if k != "ablated_global_indices"},
         "lags_ms": " ".join(f"{x:.0f}" for x in r["lags"])}
        for r in results
    ]
    with (output / "ggap_sweep_summary.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def save_kymograms(results, g_gaps, output):
    lookup = {(r["branch"], r["g_gap"]): r for r in results}
    figure, axes = plt.subplots(4, len(g_gaps), figsize=(3.0 * len(g_gaps), 11), sharey=True)
    rows = (("AVA", "dorsal_kymogram"), ("AVA", "ventral_kymogram"),
            ("AVB", "dorsal_kymogram"), ("AVB", "ventral_kymogram"))
    for row, (branch, key) in enumerate(rows):
        for col, g_gap in enumerate(g_gaps):
            result = lookup[(branch, g_gap)]
            axis = axes[row, col]
            times = result["time"]
            image = axis.imshow(
                result[key], aspect="auto", origin="upper",
                extent=[times[0], times[-1], N_SEGMENTS, 0],
                cmap="viridis", vmin=settings.L, vmax=settings.H,
            )
            summary = result["summary"]
            title = f"G_gap={g_gap:g}\n" if row == 0 else ""
            axis.set_title(
                f"{title}{branch} {key.split('_')[0]}\n"
                f"f={summary['frequency_hz']:.2f} Hz, span={summary['body_phase_span_cycles']:+.2f}",
                fontsize=8,
            )
            if col == 0:
                axis.set_ylabel("segment (ant → post)")
            if row == 3:
                axis.set_xlabel("time (s)")
    figure.suptitle("Whole network, muscles without recovery: G_gap sweep (muscle kymograms)")
    figure.subplots_adjust(top=0.9, right=0.93, hspace=0.45, wspace=0.12)
    color_axis = figure.add_axes([0.95, 0.15, 0.01, 0.7])
    figure.colorbar(image, cax=color_axis, label="membrane voltage (mV)")
    figure.savefig(output / "ggap_sweep_kymograms.png", dpi=150)
    plt.close(figure)


def save_metrics(results, g_gaps, output):
    metrics = (
        ("frequency_hz", "frequency (Hz)"),
        ("body_phase_span_cycles", "body phase span (cycles; <0 = posterior→anterior)"),
        ("phase_linearity_r2", "phase-lag linearity R²"),
        ("mean_dv_amplitude_mv", "mean D–V muscle swing (mV)"),
    )
    figure, axes = plt.subplots(2, 2, figsize=(11, 8))
    for axis, (key, label) in zip(axes.flat, metrics):
        for branch in DRIVES:
            values = [next(r for r in results if r["branch"] == branch and r["g_gap"] == g)["summary"][key]
                      for g in g_gaps]
            axis.plot(g_gaps, values, "o-", color=BRANCH_COLORS[branch], label=branch)
        if key == "body_phase_span_cycles":
            axis.axhline(0.0, color="0.7", lw=0.8)
        axis.set_xlabel("G_gap (nS)")
        axis.set_ylabel(label, fontsize=9)
        axis.grid(alpha=0.2)
    axes[0, 0].legend()
    figure.suptitle("Whole network, muscles without recovery: metrics vs G_gap")
    figure.tight_layout(rect=(0, 0, 1, 0.95))
    figure.savefig(output / "ggap_sweep_metrics.png", dpi=170)
    plt.close(figure)


def save_phase_profiles(results, g_gaps, output):
    figure, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
    colors = plt.cm.viridis(np.linspace(0, 1, len(g_gaps)))
    for axis, branch in zip(axes, DRIVES):
        for color, g_gap in zip(colors, g_gaps):
            result = next(r for r in results if r["branch"] == branch and r["g_gap"] == g_gap)
            axis.plot(np.arange(N_SEGMENTS), result["lags"], "o-", color=color, label=f"{g_gap:g}")
        axis.axhline(0.0, color="0.7", lw=0.8)
        axis.set_title(branch)
        axis.set_xlabel("segment (0 anterior → 5 posterior)")
        axis.grid(alpha=0.2)
    axes[0].set_ylabel("dorsal-muscle lag from segment 0 (ms)")
    axes[1].legend(title="G_gap (nS)", fontsize=8)
    figure.suptitle("Whole-network dorsal phase profiles across the G_gap sweep")
    figure.tight_layout(rect=(0, 0, 1, 0.93))
    figure.savefig(output / "ggap_sweep_phase_profiles.png", dpi=170)
    plt.close(figure)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--g-gaps", type=float, nargs="+",
                        default=[round(x, 6) for x in np.arange(0.0, 0.0300001, 0.005)])
    parser.add_argument("--tau-w", type=float, help="override tau_w (ms); default is the baseline")
    parser.add_argument("--drive-offset", type=float, default=0.0,
                        help="pA added to both canonical AVA/AVB drives")
    parser.add_argument("--duration-ms", type=float, default=30000.0)
    parser.add_argument("--sample-ms", type=float, default=10.0)
    parser.add_argument("--max-step-ms", type=float, default=2.5)
    parser.add_argument("--transient-fraction", type=float, default=0.5)
    parser.add_argument("--rtol", type=float, default=1e-6)
    parser.add_argument("--atol", type=float, default=1e-8)
    parser.add_argument("--window-s", type=float, default=5.0)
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
    save_kymograms(results, args.g_gaps, args.output)
    save_metrics(results, args.g_gaps, args.output)
    save_phase_profiles(results, args.g_gaps, args.output)
    for r in results:
        s = r["summary"]
        print(f"{r['branch']} G_gap={r['g_gap']:<6g} f={s['frequency_hz']:.3f} Hz  "
              f"span={s['body_phase_span_cycles']:+.3f} cyc  R2={s['phase_linearity_r2']:.3f}  "
              f"DV={s['mean_dv_amplitude_mv']:.1f} mV")
    print(f"Saved results to {args.output}")


if __name__ == "__main__":
    main()
