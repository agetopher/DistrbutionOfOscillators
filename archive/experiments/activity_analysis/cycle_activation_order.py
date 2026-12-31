"""Reduce canonical segment trajectories to cycle-anchored activation order."""

import argparse
import csv
import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

import activation  # noqa: E402
import analysis  # noqa: E402
import frequency_locking  # noqa: E402
import settings  # noqa: E402


OPERATING_POINTS = {"AVA": 3.0, "AVB": 2.5}
CLASS_COLORS = activation.CLASS_COLORS


def trajectory_path(input_root, branch, drive):
    return input_root / branch.lower() / f"drive_{drive:.5f}_pA" / "trajectory.npz"


def analyze_run(input_root, branch, drive):
    source = trajectory_path(input_root, branch, drive)
    with np.load(source) as trajectory:
        time = trajectory["time_ms"]
        voltage = trajectory["voltage_mv"]
        classes = trajectory["cell_classes"].astype(int)

    indices = activation.ordered_neuron_indices(classes, include_muscles=True)
    labels = activation.neuron_labels(classes, indices)
    events = activation.threshold_crossings(
        time,
        voltage,
        threshold=settings.T,
        cell_indices=indices,
    )
    reference = analysis.dorsoventral_activity(voltage, classes)
    reference_peaks, period_ms = frequency_locking.reference_peak_times(
        time,
        reference,
        prominence=10.0,
    )
    rows = activation.cycle_anchored_statistics(events, reference_peaks, indices)
    for row in rows:
        cell = row["cell_index"]
        row.update({
            "branch": branch,
            "drive_pA": drive,
            "cell_class": int(classes[cell]),
            "cell_label": activation.neuron_labels(classes, [cell])[0],
        })
    return {
        "branch": branch,
        "drive_pA": drive,
        "source": str(source.relative_to(ROOT)),
        "reference_frequency_hz": 1000.0 / period_ms,
        "reference_period_ms": period_ms,
        "reference_peaks": reference_peaks,
        "indices": indices,
        "labels": labels,
        "classes": classes,
        "rows": rows,
    }


def write_outputs(runs, output):
    rows = [row for run in runs for row in run["rows"]]
    fields = [
        "branch", "drive_pA", "cell_index", "cell_class", "cell_label",
        "cycles_analyzed", "cycles_active", "activation_probability",
        "events_per_cycle", "mean_first_phase", "median_first_phase",
        "first_phase_concentration", "mean_activation_rank",
    ]
    with (output / "cycle_anchored_activation_order.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

    payload = {
        "method": {
            "event": f"upward voltage crossing of {settings.T:g} mV",
            "cycle_reference": "peaks of mean dorsal minus mean ventral muscle voltage",
            "cycle_boundary": "midpoint between consecutive reference peaks",
            "activation_phase": "first threshold crossing in each reference cycle",
            "multiplicity": "all threshold crossings retained in events_per_cycle",
        },
        "runs": [],
    }
    for run in runs:
        active = [row for row in run["rows"] if row["activation_probability"] > 0.0]
        ordered = sorted(active, key=lambda row: row["mean_first_phase"])
        payload["runs"].append({
            "branch": run["branch"],
            "drive_pA": run["drive_pA"],
            "source": run["source"],
            "reference_frequency_hz": run["reference_frequency_hz"],
            "cycles_analyzed": run["rows"][0]["cycles_analyzed"],
            "activation_sequence": [row["cell_label"] for row in ordered],
            "silent_or_subthreshold": [
                row["cell_label"] for row in run["rows"]
                if row["activation_probability"] == 0.0
            ],
        })
    (output / "summary.json").write_text(json.dumps(payload, indent=2) + "\n")
    return payload


def save_figure(runs, output):
    figure, axes = plt.subplots(1, len(runs), figsize=(13.5, 7.5), sharey=True)
    for axis, run in zip(axes, runs):
        rows = run["rows"]
        y = np.arange(len(rows))
        phases = np.asarray([row["mean_first_phase"] for row in rows])
        probability = np.asarray([row["activation_probability"] for row in rows])
        concentration = np.asarray([row["first_phase_concentration"] for row in rows])
        for index, row in enumerate(rows):
            if not np.isfinite(phases[index]):
                axis.scatter(1.03, index, marker="x", s=45, color="0.45", clip_on=False)
                continue
            axis.scatter(
                phases[index],
                index,
                s=35.0 + 65.0 * probability[index],
                color=CLASS_COLORS[row["cell_class"]],
                edgecolor="black",
                linewidth=0.35,
                alpha=0.45 + 0.55 * concentration[index],
            )
        axis.set_xlim(-0.03, 1.08)
        axis.set_xticks(np.linspace(0.0, 1.0, 6))
        axis.set_xlabel("mean first-activation phase within DV cycle")
        axis.set_title(
            f"{run['branch']} {run['drive_pA']:g} pA\n"
            f"{run['reference_frequency_hz']:.3f} Hz · "
            f"{rows[0]['cycles_analyzed']} complete cycles"
        )
        axis.grid(axis="x", alpha=0.2)
    axes[0].set_yticks(y, runs[0]["labels"])
    axes[0].set_ylabel("cell (fixed biological order)")
    figure.suptitle(
        "Canonical single-segment cycle-anchored activation order\n"
        "size = activation probability; opacity = phase concentration; × = no threshold crossing",
        fontsize=13,
    )
    figure.tight_layout(rect=(0.0, 0.0, 1.0, 0.93))
    png = output / "cycle_anchored_activation_order.png"
    svg = output / "cycle_anchored_activation_order.svg"
    figure.savefig(png, dpi=200, bbox_inches="tight")
    figure.savefig(svg, bbox_inches="tight")
    plt.close(figure)
    return png, svg


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input",
        type=Path,
        default=ROOT / "results" / "activation_rasters",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=ROOT / "results" / "cycle_activation_order",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    runs = [
        analyze_run(args.input, branch, drive)
        for branch, drive in OPERATING_POINTS.items()
    ]
    payload = write_outputs(runs, args.output)
    outputs = save_figure(runs, args.output)
    for run in payload["runs"]:
        print(
            f"{run['branch']}: {run['cycles_analyzed']} cycles, "
            f"sequence={' -> '.join(run['activation_sequence'])}",
            flush=True,
        )
    for path in outputs:
        print(path.resolve(), flush=True)


if __name__ == "__main__":
    main()
