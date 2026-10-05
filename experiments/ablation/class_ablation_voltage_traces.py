"""Render all-cell voltage traces for the whole-class single-segment ablations.

Reads the trajectories saved by ``class_ablation.py`` and draws them in the
same stacked style as ``ablation_voltage_traces.py`` (one trace per cell,
dotted line = threshold, ablated cells dashed grey).
"""

import argparse
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))

import settings
from ablation_plot_tools import draw_voltage_stack, load_run, load_summaries, slug


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_INPUT = ROOT / "results" / "class_ablation"
ABLATION_ORDER = ("control", "AS", "DA", "DB", "DD", "VD", "VB", "VA")


def save_individual(run, output):
    figure, axis = plt.subplots(figsize=(11, 8.5))
    draw_voltage_stack(axis, run)
    axis.set_xlabel("Post-transient time (s)")
    axis.set_ylabel("Cell (stacked voltage traces)")
    figure.suptitle(
        f"{run['branch']} command · {run['ablation']} class ablation"
        f" ({run['summary']['regime'].replace('_', ' ')})",
        fontsize=12,
    )
    figure.tight_layout(rect=(0, 0, 1, 0.96))
    destination = output / "individual" / run["branch"].lower()
    destination.mkdir(parents=True, exist_ok=True)
    figure.savefig(destination / f"{slug(run['ablation'])}_voltage_traces.png", dpi=180)
    plt.close(figure)


def save_branch_grid(runs, output, window_ms):
    branch = runs[0]["branch"]
    figure, axes = plt.subplots(2, 4, figsize=(20, 14), squeeze=False)
    for panel, (axis, run) in enumerate(zip(axes.flat, runs)):
        draw_voltage_stack(axis, run, window_ms=window_ms, show_labels=panel % 4 == 0)
        axis.set_title(
            f"{run['ablation']} — {run['summary']['regime'].replace('_', ' ')}\n"
            f"f={float(run['summary']['reference_frequency_hz']):.3f} Hz | "
            f"lock={run['summary']['locked_active_cells']}/"
            f"{run['summary']['active_nonablated_cells']}",
            fontsize=8,
        )
        if panel >= 4:
            axis.set_xlabel("Time (s)")
        if panel % 4 == 0:
            axis.set_ylabel("Cell")
    figure.suptitle(
        f"{branch} command: all-cell voltage traces after whole-class ablation\n"
        f"first {window_ms / 1000.0:g} s of each post-transient trajectory; "
        f"dotted lines = {settings.T:g} mV threshold",
        fontsize=14,
    )
    figure.tight_layout(rect=(0, 0, 1, 0.95))
    figure.savefig(output / f"{branch.lower()}_class_ablation_voltage_grid.png", dpi=180)
    plt.close(figure)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--grid-window-ms", type=float, default=6000.0)
    return parser.parse_args()


def main():
    args = parse_args()
    settings.reset_defaults()
    output = args.output or args.input / "voltage_traces"
    output.mkdir(parents=True, exist_ok=True)
    summaries = load_summaries(args.input)
    for branch in ("AVA", "AVB"):
        runs = [load_run(args.input, branch, a, summaries) for a in ABLATION_ORDER]
        for run in runs:
            save_individual(run, output)
        save_branch_grid(runs, output, args.grid_window_ms)
    print(f"Saved 16 individual traces and 2 comparison grids to {output}")


if __name__ == "__main__":
    main()
