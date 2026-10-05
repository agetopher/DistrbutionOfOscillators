"""Generate matched AVA/AVB neuronal activation rasters at explicit drives.

This first raster layer deliberately performs no automatic key-point
detection. It samples fixed offsets from the established drive-SNIC locations
plus a shared absolute drive, and saves both the exact crossing events and the
post-transient trajectories used to render each panel.
"""

import argparse
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))

import activation
import segment
import settings
from activity_plot_tools import (
    SNIC_DRIVES,
    write_run,
    draw_raster,
    draw_voltage_stack,
    save_individual_raster,
    save_individual_voltage_plot,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT = ROOT / "results" / "activation_rasters"
CLASS_COLORS = activation.CLASS_COLORS


def save_comparison(runs, output):
    branch_runs = {
        branch: [run for run in runs if run["branch"] == branch]
        for branch in ("AVA", "AVB")
    }
    n_columns = len(branch_runs["AVA"])
    if len(branch_runs["AVB"]) != n_columns:
        raise ValueError("AVA and AVB comparisons require equal point counts")
    figure, axes = plt.subplots(2, n_columns, figsize=(5 * n_columns, 8), squeeze=False)
    for row, branch in enumerate(("AVA", "AVB")):
        for column, run in enumerate(branch_runs[branch]):
            draw_raster(axes[row, column], run)
            if row == 1:
                axes[row, column].set_xlabel("Post-transient time (s)")
            if column == 0:
                axes[row, column].set_ylabel("Cell")
    figure.suptitle(
        "Single-segment activation order: matched SNIC offsets and branch operating points\n"
        f"threshold={settings.T:g} mV, beta={settings.beta:g}, tau_w={settings.tau_w:g} ms",
        fontsize=12,
    )
    figure.tight_layout(rect=(0, 0, 1, 0.94))
    figure.savefig(output / "ava_avb_activation_rasters.png", dpi=180)
    plt.close(figure)


def save_voltage_comparison(runs, output):
    branch_runs = {
        branch: [run for run in runs if run["branch"] == branch]
        for branch in ("AVA", "AVB")
    }
    n_columns = len(branch_runs["AVA"])
    if len(branch_runs["AVB"]) != n_columns:
        raise ValueError("AVA and AVB comparisons require equal point counts")
    figure, axes = plt.subplots(
        2,
        n_columns,
        figsize=(5.5 * n_columns, 13),
        squeeze=False,
    )
    for row, branch in enumerate(("AVA", "AVB")):
        for column, run in enumerate(branch_runs[branch]):
            draw_voltage_stack(axes[row, column], run)
            if row == 1:
                axes[row, column].set_xlabel("Post-transient time (s)")
            if column == 0:
                axes[row, column].set_ylabel("Cell (stacked voltage traces)")
    figure.suptitle(
        "Single-segment voltage trajectories: matched SNIC offsets and branch operating points\n"
        f"threshold={settings.T:g} mV (dotted), beta={settings.beta:g}, "
        f"tau_w={settings.tau_w:g} ms",
        fontsize=12,
    )
    figure.tight_layout(rect=(0, 0, 1, 0.95))
    figure.savefig(output / "ava_avb_voltage_traces.png", dpi=180)
    plt.close(figure)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offsets", type=float, nargs="+", default=(0.02, 0.10))
    parser.add_argument("--ava-drive", type=float, default=3.0)
    parser.add_argument("--avb-drive", type=float, default=2.5)
    parser.add_argument("--duration-ms", type=float, default=30000.0)
    parser.add_argument("--sample-ms", type=float, default=5.0)
    parser.add_argument("--tau-w", type=float, default=400.0)
    parser.add_argument("--transient-fraction", type=float, default=0.5)
    parser.add_argument("--output", type=Path)
    return parser.parse_args()


def main():
    args = parse_args()
    if not 0.0 <= args.transient_fraction < 1.0:
        raise ValueError("transient-fraction must lie in [0, 1)")

    settings.reset_defaults()
    settings.tau_w = float(args.tau_w)
    segment.configure()
    output = args.output
    if output is None:
        output = (
            DEFAULT_OUTPUT
            if settings.tau_w == 400.0
            else ROOT / "results" / f"activation_rasters_tau_w_{settings.tau_w:g}"
        )
    output.mkdir(parents=True, exist_ok=True)

    runs = []
    for branch in ("AVA", "AVB"):
        for offset in args.offsets:
            runs.append(
                write_run(
                    output,
                    branch,
                    SNIC_DRIVES[branch] + offset,
                    f"SNIC + {offset:g}",
                    args.duration_ms,
                    args.sample_ms,
                    args.transient_fraction,
                )
            )
        operating_drive = args.ava_drive if branch == "AVA" else args.avb_drive
        runs.append(
            write_run(
                output,
                branch,
                operating_drive,
                f"operating I = {operating_drive:g}",
                args.duration_ms,
                args.sample_ms,
                args.transient_fraction,
            )
        )

    for run in runs:
        save_individual_raster(run)
        save_individual_voltage_plot(run)
        print(f"Saved {run['branch']} {run['drive']:.5f} pA -> {run['destination']}")
    save_comparison(runs, output)
    print(f"Saved comparison -> {output / 'ava_avb_activation_rasters.png'}")
    save_voltage_comparison(runs, output)
    print(f"Saved voltage comparison -> {output / 'ava_avb_voltage_traces.png'}")


if __name__ == "__main__":
    main()
