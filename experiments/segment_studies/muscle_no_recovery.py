"""Remove the recovery variable from the muscle cells only (classes 8-9).

Muscles receive both excitation and inhibition, so they may be able to follow
or generate rhythm without recovery. Their ``w`` is held at zero while every
neuron keeps its recovery dynamics. Runs AVA and AVB at the canonical operating
points next to the unmodified control and plots all-cell voltage traces.
"""

import argparse
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))

import segment
import settings
from muscle_free_tools import draw_segment_stack, segment_summary, simulate_segment


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT = ROOT / "results" / "muscle_no_recovery"
OPERATING_POINTS = {"AVA": 3.0, "AVB": 2.5}


def simulate(branch, drive, recovery_free, args):
    return simulate_segment(
        branch, drive, recovery_free,
        duration_ms=args.duration_ms, sample_ms=args.sample_ms,
        max_step_ms=args.max_step_ms, rtol=args.rtol, atol=args.atol,
        transient_fraction=args.transient_fraction,
    )


def summarize(time, voltage):
    return segment_summary(time, voltage)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--duration-ms", type=float, default=30000.0)
    parser.add_argument("--sample-ms", type=float, default=5.0)
    parser.add_argument("--max-step-ms", type=float, default=5.0)
    parser.add_argument("--transient-fraction", type=float, default=0.5)
    parser.add_argument("--rtol", type=float, default=1e-3)
    parser.add_argument("--atol", type=float, default=1e-6)
    parser.add_argument("--window-ms", type=float, default=6000.0)
    parser.add_argument("--g-gap", type=float, help="override G_gap (nS)")
    parser.add_argument("--tau-w", type=float, help="override tau_w (ms)")
    parser.add_argument(
        "--drive-offset", type=float, default=0.0,
        help="pA added to both canonical AVA/AVB drives",
    )
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    settings.reset_defaults()
    segment.configure()
    if args.g_gap is not None:
        settings.G_gap = args.g_gap
    if args.tau_w is not None:
        settings.tau_w = args.tau_w
    drives = {b: d + args.drive_offset for b, d in OPERATING_POINTS.items()}
    print(f"G_gap={settings.G_gap} nS, tau_w={settings.tau_w} ms, drives={drives}")
    args.output.mkdir(parents=True, exist_ok=True)
    muscles = segment.muscle_indices()
    conditions = {"control (muscle w on)": (), "muscle w removed": muscles}

    figure, axes = plt.subplots(2, 2, figsize=(14, 13), squeeze=False)
    for row, (branch, drive) in enumerate(drives.items()):
        for col, (label, free) in enumerate(conditions.items()):
            time, voltage = simulate(branch, drive, free, args)
            stats = summarize(time, voltage)
            print(f"{branch} {drive} pA | {label}: " + ", ".join(f"{k}={v:.3f}" for k, v in stats.items()))
            axis = axes[row, col]
            draw_segment_stack(axis, time, voltage, free, args.window_ms, show_labels=col == 0)
            axis.set_title(
                f"{branch} {drive:g} pA — {label}\n"
                f"f={stats['frequency_hz']:.3f} Hz | D swing={stats['dorsal_swing_mv']:.1f} mV | "
                f"V swing={stats['ventral_swing_mv']:.1f} mV | DV phase={stats['dv_phase']:.3f}",
                fontsize=9,
            )
            if row == 1:
                axis.set_xlabel("Post-transient time (s)")
    figure.suptitle(
        "Muscle cells without a recovery variable (neurons unchanged)\n"
        f"dotted lines = {settings.T:g} mV threshold",
        fontsize=12,
    )
    figure.tight_layout(rect=(0, 0, 1, 0.95))
    destination = args.output / "muscle_no_recovery_traces.png"
    figure.savefig(destination, dpi=170)
    plt.close(figure)
    print(f"Saved {destination}")


if __name__ == "__main__":
    main()
