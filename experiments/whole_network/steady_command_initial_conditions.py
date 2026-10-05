"""Steady AVA or AVB drive on the full network from different initial states.

No alternation: each command is held for the whole run, with muscle recovery removed. The
three starts match ``alternation_initial_conditions.py`` (all zeros, forward-staggered,
backward-staggered). The dorsal phase gradient is read in consecutive windows so a decaying
start-up bias is visible.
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
import segment
import settings
from alternation_tools import (
    segment_limit_cycle,
    simulate_protocol,
    staggered_start,
    uniform_rest_state,
    wave_gradient,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT = ROOT / "results" / "steady_command_initial_conditions"
BRANCHES = ("AVA", "AVB")
STARTS = ("all zeros", "forward bias", "backward bias")
START_COLORS = {"all zeros": "0.35", "forward bias": "#2a9d8f", "backward bias": "#e76f51"}


def run_case(branch, start, args):
    settings.reset_defaults()
    network.configure()
    settings.G_gap = args.g_gap
    if args.tau_w is not None:
        settings.tau_w = args.tau_w
    muscles = network.muscle_indices()
    drive = args.ava if branch == "AVA" else args.avb
    if start == "all zeros":
        x0 = uniform_rest_state()
    else:
        cycle = segment_limit_cycle(branch, drive, segment.muscle_indices())
        x0 = staggered_start(start.split()[0], cycle, args.lag_fraction, recovery_free=muscles)
    duration = args.duration_s * 1000.0
    t, V, _, _ = simulate_protocol([(branch, duration)], D=(args.ava, args.avb), dt=args.dt,
                                   x0=x0, recovery_free=muscles)
    windows = []
    edges = np.arange(0.0, duration + 0.5 * args.window_s * 1000.0, args.window_s * 1000.0)
    for s, e in zip(edges[:-1], edges[1:]):
        _, slope = wave_gradient(t, V, s, e, args.dt, skip_ms=0.0)
        windows.append({"start_s": s / 1000.0, "end_s": e / 1000.0, "slope_ms_per_row": slope})
    return {"branch": branch, "start": start, "t": t, "dorsal": V[network.classes == 8],
            "windows": windows}


def direction(slope):
    if not np.isfinite(slope):
        return "no clean oscillation"
    if abs(slope) < 1.0:
        return "~synchronous"
    return "A→P" if slope > 0 else "P→A"


def save_csv(results, output):
    with (output / "window_gradients.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["command", "start", "window_start_s", "window_end_s",
                         "slope_ms_per_row", "direction"])
        for r in results:
            for w in r["windows"]:
                writer.writerow([r["branch"], r["start"], w["start_s"], w["end_s"],
                                 f"{w['slope_ms_per_row']:.2f}", direction(w["slope_ms_per_row"])])


def save_figure(results, args, output):
    lookup = {(r["branch"], r["start"]): r for r in results}
    figure = plt.figure(figsize=(16, 12))
    grid = figure.add_gridspec(4, 3, width_ratios=[1, 1, 0.03], height_ratios=[1, 1, 1, 0.9],
                               hspace=0.4, wspace=0.12)
    image = None
    for col, branch in enumerate(BRANCHES):
        for row, start in enumerate(STARTS):
            result = lookup[(branch, start)]
            axis = figure.add_subplot(grid[row, col])
            image = axis.imshow(result["dorsal"], aspect="auto", origin="upper",
                                extent=[0, args.duration_s, result["dorsal"].shape[0], 0],
                                cmap="viridis", vmin=settings.L, vmax=settings.H)
            late = result["windows"][-1]["slope_ms_per_row"]
            axis.set_title(f"{branch} · start: {start}   (final window {late:+.1f} ms/row, "
                           f"{direction(late)})", fontsize=9, loc="left")
            if col == 0:
                axis.set_ylabel("dorsal muscle\n(ant → post)")
            else:
                axis.set_yticklabels([])
            if row == 2:
                axis.set_xlabel("time (s)")
            else:
                axis.set_xticklabels([])
    figure.colorbar(image, cax=figure.add_subplot(grid[0:3, 2]), label="membrane voltage (mV)")
    for col, branch in enumerate(BRANCHES):
        axis = figure.add_subplot(grid[3, col])
        for start in STARTS:
            windows = lookup[(branch, start)]["windows"]
            axis.plot([0.5 * (w["start_s"] + w["end_s"]) for w in windows],
                      [w["slope_ms_per_row"] for w in windows], "o-",
                      color=START_COLORS[start], label=start)
        axis.axhline(0, color="0.5", lw=0.8)
        axis.set_xlabel("window centre (s)")
        axis.set_ylabel("dorsal phase gradient\n(ms/row; >0 = A→P)" if col == 0 else "")
        axis.set_title(f"{branch}: gradient per {args.window_s:g} s window", fontsize=9)
        axis.grid(alpha=0.2)
        if col == 0:
            axis.legend(fontsize=8)
    figure.suptitle(f"Steady AVA / AVB from different initial states (muscles without w, "
                    f"G_gap={args.g_gap:g}, IAVA={args.ava:g}, IAVB={args.avb:g} pA)", y=0.93)
    figure.savefig(output / "steady_command_initial_conditions.png", dpi=140, bbox_inches="tight")
    plt.close(figure)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--g-gap", type=float, default=0.015)
    parser.add_argument("--tau-w", type=float, help="override tau_w (ms); default is the baseline")
    parser.add_argument("--ava", type=float, default=3.0, help="AVA drive (pA)")
    parser.add_argument("--avb", type=float, default=2.5, help="AVB drive (pA)")
    parser.add_argument("--duration-s", type=float, default=30.0)
    parser.add_argument("--window-s", type=float, default=5.0)
    parser.add_argument("--lag-fraction", type=float, default=1.0 / 12.0)
    parser.add_argument("--dt", type=float, default=20.0)
    parser.add_argument("--n-jobs", type=int, default=-1)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    args.output.mkdir(parents=True, exist_ok=True)
    cases = [(b, s) for b in BRANCHES for s in STARTS]
    results = Parallel(n_jobs=args.n_jobs)(delayed(run_case)(b, s, args) for b, s in cases)
    save_csv(results, args.output)
    save_figure(results, args, args.output)
    print(f"Dorsal phase gradient per {args.window_s:g} s window (ms/row; >0 = A→P), "
          f"G_gap={args.g_gap:g}, muscles without w:")
    for r in results:
        cells = " ".join(f"{w['slope_ms_per_row']:+6.1f}" for w in r["windows"])
        print(f"  {r['branch']} {r['start']:14s} {cells}")
    print(f"Saved results to {args.output}")


if __name__ == "__main__":
    main()
