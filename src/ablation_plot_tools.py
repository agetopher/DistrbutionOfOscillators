"""Shared loading and plotting helpers for saved ablation trajectories."""

import csv

import numpy as np

import activation
import settings

CLASS_COLORS = activation.CLASS_COLORS


def slug(label):
    return label.lower().replace("-", "")


def load_summaries(input_root):
    with (input_root / "run_summary.csv").open() as handle:
        return {
            (row["branch"], row["ablation"]): row
            for row in csv.DictReader(handle)
        }


def load_run(input_root, branch, ablation, summaries):
    source = input_root / f"{branch.lower()}_{slug(ablation)}_trajectory.npz"
    with np.load(source) as trajectory:
        time = trajectory["time_ms"]
        voltage = trajectory["voltage_mv"]
        classes = trajectory["cell_classes"].astype(int)
        ablated = set(trajectory["ablated_indices"].astype(int))
    indices = activation.ordered_neuron_indices(classes, include_muscles=True)
    return {
        "branch": branch,
        "ablation": ablation,
        "summary": summaries[(branch, ablation)],
        "time": time,
        "voltage": voltage,
        "classes": classes,
        "ablated": ablated,
        "indices": indices,
        "labels": activation.neuron_labels(classes, indices),
    }


def draw_voltage_stack(axis, run, window_ms=None, show_labels=True):
    time = run["time"]
    voltage = run["voltage"]
    if window_ms is not None:
        keep = time <= time[0] + window_ms
        time = time[keep]
        voltage = voltage[:, keep]

    time_seconds = (time - time[0]) / 1000.0
    row_spacing = 70.0
    reference_voltage = settings.L
    bases = (len(run["indices"]) - 1 - np.arange(len(run["indices"]))) * row_spacing
    for cell, base in zip(run["indices"], bases):
        is_ablated = cell in run["ablated"]
        axis.plot(
            time_seconds,
            base + voltage[cell] - reference_voltage,
            color="#777777" if is_ablated else CLASS_COLORS[int(run["classes"][cell])],
            lw=1.4 if is_ablated else 0.8,
            ls="--" if is_ablated else "-",
            alpha=0.9,
        )
        axis.axhline(
            base + settings.T - reference_voltage,
            color="0.78",
            ls=":",
            lw=0.4,
            zorder=0,
        )

    if show_labels:
        labels = [
            f"{label} (ablated)" if cell in run["ablated"] else label
            for cell, label in zip(run["indices"], run["labels"])
        ]
        axis.set_yticks(bases, labels, fontsize=7)
    else:
        axis.set_yticks([])
    axis.set_ylim(-25.0, bases[0] + 65.0)
    axis.set_xlim(time_seconds[0], time_seconds[-1])
    axis.grid(axis="x", alpha=0.18)

    summary = run["summary"]
    axis.set_title(
        f"{run['ablation']}\n"
        f"f={float(summary['reference_frequency_hz']):.3f} Hz | "
        f"phase={float(summary['dv_phase_cycles']):.3f} | "
        f"lock={summary['locked_active_cells']}/{summary['active_nonablated_cells']}",
        fontsize=8,
    )
