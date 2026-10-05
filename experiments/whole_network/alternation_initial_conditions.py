"""Does the alternation wave depend on the initial state?

Runs the AVB/AVA/AVB/AVA alternation protocol on the full 102-cell network, with muscle
recovery removed, from three starting states:

* ``all zeros``      - every cell at rest (V=-70 mV, w=0): no wave bias;
* ``forward bias``   - each segment placed along the single-segment limit cycle so posterior
                       segments start earlier in the cycle (an anterior-to-posterior wave);
* ``backward bias``  - the reverse stagger (posterior-to-anterior).

Outputs a dorsal-muscle kymogram per start plus the per-block dorsal phase gradient.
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
    DEFAULT_PROTOCOL,
    segment_limit_cycle,
    simulate_protocol,
    staggered_start,
    uniform_rest_state,
    wave_gradient,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT = ROOT / "results" / "alternation_initial_conditions"
STARTS = ("all zeros", "forward bias", "backward bias")
START_COLORS = {"all zeros": "0.35", "forward bias": "#2a9d8f", "backward bias": "#e76f51"}


def run_start(start, args):
    settings.reset_defaults()
    network.configure()
    settings.G_gap = args.g_gap
    if args.tau_w is not None:
        settings.tau_w = args.tau_w
    muscles = network.muscle_indices()
    drive = (args.ava, args.avb)
    if start == "all zeros":
        x0 = uniform_rest_state()
    else:
        first_branch, _ = DEFAULT_PROTOCOL[0]
        amplitude = args.avb if first_branch == "AVB" else args.ava
        segment_muscles = segment.muscle_indices()
        cycle = segment_limit_cycle(first_branch, amplitude, segment_muscles)
        x0 = staggered_start(start.split()[0], cycle, args.lag_fraction, recovery_free=muscles)
    t, V, IA, IB = simulate_protocol(DEFAULT_PROTOCOL, D=drive, dt=args.dt, x0=x0,
                                     recovery_free=muscles)
    bounds = np.cumsum([d for _, d in DEFAULT_PROTOCOL])
    starts = np.concatenate([[0.0], bounds[:-1]])
    blocks = []
    for (phase, _), s, e in zip(DEFAULT_PROTOCOL, starts, bounds):
        lags, slope = wave_gradient(t, V, s, e, args.dt)
        blocks.append({"phase": phase, "start_s": s / 1000.0, "end_s": e / 1000.0,
                       "slope_ms_per_row": slope, "lags": lags})
    dorsal = V[network.classes == 8]
    return {"start": start, "t": t, "dorsal": dorsal, "blocks": blocks, "bounds": bounds}


def direction(slope):
    if not np.isfinite(slope):
        return "no clean oscillation"
    if abs(slope) < 1.0:
        return "~synchronous"
    return "A→P" if slope > 0 else "P→A"


def save_csv(results, output):
    with (output / "block_gradients.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["start", "block", "command", "start_s", "end_s",
                         "slope_ms_per_row", "direction", "lags_ms"])
        for r in results:
            for i, b in enumerate(r["blocks"], 1):
                writer.writerow([r["start"], i, b["phase"], b["start_s"], b["end_s"],
                                 f"{b['slope_ms_per_row']:.2f}", direction(b["slope_ms_per_row"]),
                                 " ".join(f"{x:.0f}" for x in b["lags"])])


def save_figure(results, args, output):
    figure = plt.figure(figsize=(14, 12))
    grid = figure.add_gridspec(4, 2, width_ratios=[1, 0.025], height_ratios=[1, 1, 1, 0.9],
                               hspace=0.35, wspace=0.03)
    total_s = results[0]["bounds"][-1] / 1000.0
    image = None
    for row, result in enumerate(results):
        axis = figure.add_subplot(grid[row, 0])
        image = axis.imshow(result["dorsal"], aspect="auto", origin="upper",
                            extent=[0, total_s, result["dorsal"].shape[0], 0],
                            cmap="viridis", vmin=settings.L, vmax=settings.H)
        for boundary in result["bounds"][:-1] / 1000.0:
            axis.axvline(boundary, color="w", ls=":", lw=0.9)
        for block in result["blocks"]:
            axis.text(0.5 * (block["start_s"] + block["end_s"]), -0.6,
                      f"{block['phase']}: {block['slope_ms_per_row']:+.1f} ms/row ({direction(block['slope_ms_per_row'])})",
                      ha="center", va="bottom", fontsize=8)
        axis.set_ylabel("dorsal muscle\n(ant → post)")
        axis.set_title(f"start: {result['start']}", loc="left", fontsize=10, pad=16)
        if row == 2:
            axis.set_xlabel("time (s)")
        else:
            axis.set_xticklabels([])
    color_axis = figure.add_subplot(grid[0:3, 1])
    figure.colorbar(image, cax=color_axis, label="membrane voltage (mV)")

    axis = figure.add_subplot(grid[3, 0])
    width = 0.26
    for i, result in enumerate(results):
        slopes = [b["slope_ms_per_row"] for b in result["blocks"]]
        axis.bar(np.arange(len(slopes)) + (i - 1) * width, slopes, width,
                 color=START_COLORS[result["start"]], label=result["start"])
    axis.axhline(0, color="0.5", lw=0.8)
    labels = [f"{b['phase']}\n{b['start_s']:.0f}–{b['end_s']:.0f} s" for b in results[0]["blocks"]]
    axis.set_xticks(np.arange(len(labels)), labels)
    axis.set_ylabel("dorsal phase gradient\n(ms/row; >0 = A→P)")
    axis.legend(fontsize=8, ncol=3)
    axis.grid(axis="y", alpha=0.2)
    figure.suptitle(
        f"Alternation wave from different initial states (muscles without w, G_gap={args.g_gap:g}, "
        f"IAVA={args.ava:g}, IAVB={args.avb:g} pA)", y=0.94)
    figure.savefig(output / "alternation_initial_conditions.png", dpi=150, bbox_inches="tight")
    plt.close(figure)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--g-gap", type=float, default=0.015)
    parser.add_argument("--tau-w", type=float, help="override tau_w (ms); default is the baseline")
    parser.add_argument("--ava", type=float, default=3.0, help="AVA drive (pA)")
    parser.add_argument("--avb", type=float, default=2.5, help="AVB drive (pA)")
    parser.add_argument("--lag-fraction", type=float, default=1.0 / 12.0,
                        help="per-segment offset along the cycle, as a fraction of the period")
    parser.add_argument("--dt", type=float, default=20.0)
    parser.add_argument("--n-jobs", type=int, default=-1)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    args.output.mkdir(parents=True, exist_ok=True)
    results = Parallel(n_jobs=args.n_jobs)(delayed(run_start)(s, args) for s in STARTS)
    save_csv(results, args.output)
    save_figure(results, args, args.output)
    print(f"Dorsal phase gradient per block (ms/row; >0 = A→P), G_gap={args.g_gap:g}, muscles without w:")
    for r in results:
        cells = "  ".join(f"{b['phase']} {b['slope_ms_per_row']:+6.1f} ({direction(b['slope_ms_per_row'])})"
                          for b in r["blocks"])
        print(f"  {r['start']:14s} {cells}")
    print(f"Saved results to {args.output}")


if __name__ == "__main__":
    main()
