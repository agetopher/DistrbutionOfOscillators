"""Render all-cell voltage traces for the systematic single-neuron ablations."""

import argparse
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))

import activation
import settings
from ablation_plot_tools import (
    slug,
    load_summaries,
    load_run,
    draw_voltage_stack,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_INPUT = ROOT / "results" / "systematic_ablation"
CLASS_COLORS = activation.CLASS_COLORS
ABLATION_ORDER = (
    "control",
    "0-AS",
    "1-AS",
    "2-DA",
    "3-DB",
    "4-DD",
    "5-VD",
    "6-VD",
    "7-VB",
    "8-VB",
    "9-VA",
    "10-VA",
)


def save_individual(run, output):
    figure, axis = plt.subplots(figsize=(11, 8.5))
    draw_voltage_stack(axis, run)
    axis.set_xlabel("Post-transient time (s)")
    axis.set_ylabel("Cell (stacked voltage traces)")
    figure.suptitle(
        f"{run['branch']} command · {run['ablation']} ablation",
        fontsize=12,
    )
    figure.tight_layout(rect=(0, 0, 1, 0.96))
    destination = output / "individual" / run["branch"].lower()
    destination.mkdir(parents=True, exist_ok=True)
    figure.savefig(destination / f"{slug(run['ablation'])}_voltage_traces.png", dpi=180)
    plt.close(figure)


def save_branch_grid(runs, output, window_ms):
    branch = runs[0]["branch"]
    figure, axes = plt.subplots(3, 4, figsize=(20, 20), squeeze=False)
    for panel, (axis, run) in enumerate(zip(axes.flat, runs)):
        draw_voltage_stack(
            axis,
            run,
            window_ms=window_ms,
            show_labels=panel % 4 == 0,
        )
        if panel >= 8:
            axis.set_xlabel("Time (s)")
        if panel % 4 == 0:
            axis.set_ylabel("Cell")
    figure.suptitle(
        f"{branch} command: all-cell voltage traces after systematic ablation\n"
        f"first {window_ms / 1000.0:g} s of each post-transient trajectory; "
        f"dotted lines = {settings.T:g} mV threshold",
        fontsize=14,
    )
    figure.tight_layout(rect=(0, 0, 1, 0.95))
    figure.savefig(output / f"{branch.lower()}_ablation_voltage_grid.png", dpi=180)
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
        runs = [
            load_run(args.input, branch, ablation, summaries)
            for ablation in ABLATION_ORDER
        ]
        for run in runs:
            save_individual(run, output)
        save_branch_grid(runs, output, args.grid_window_ms)
    print(f"Saved 24 individual traces and 2 comparison grids to {output}")


if __name__ == "__main__":
    main()
