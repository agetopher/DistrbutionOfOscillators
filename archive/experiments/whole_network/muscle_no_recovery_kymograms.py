"""Whole-network muscle kymograms with and without muscle recovery variables.

Removes ``w`` from every muscle cell (classes 8-9) across all six segments,
leaving neuron dynamics unchanged, and compares dorsal/ventral muscle
kymograms and the dorsal phase profile with the control. Both conditions start
from the exact rest state, as in the whole-network ablation experiment.
"""

import argparse
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))

import network
import settings
from muscle_free_tools import simulate_network
from wave_tools import N_SEGMENTS, summarize


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT = ROOT / "results" / "whole_network_muscle_no_recovery"
CONDITIONS = ("control", "no muscle w")
DRIVES = {"AVA": 3.0, "AVB": 2.5}  # pA, canonical operating points


def simulate(branch, recovery_free, args):
    return simulate_network(
        branch, DRIVES[branch], recovery_free,
        duration_ms=args.duration_ms, sample_ms=args.sample_ms,
        max_step_ms=args.max_step_ms, rtol=args.rtol, atol=args.atol,
    )


def display_mask(run, seconds):
    return run["time"] >= run["time"][-1] - 1000.0 * seconds


def save_kymograms(runs, output, seconds):
    figure, axes = plt.subplots(2, 4, figsize=(20, 8), sharey=True)
    panels = (
        ("control", "dorsal_indices", "dorsal"),
        ("no muscle w", "dorsal_indices", "dorsal"),
        ("control", "ventral_indices", "ventral"),
        ("no muscle w", "ventral_indices", "ventral"),
    )
    for row, branch in enumerate(("AVA", "AVB")):
        for col, (condition, key, side) in enumerate(panels):
            run = runs[(branch, condition)]
            mask = display_mask(run, seconds)
            times = run["time"][mask] / 1000.0
            axis = axes[row, col]
            image = axis.imshow(
                run["voltage"][run[key]][:, mask],
                aspect="auto",
                origin="upper",
                extent=[times[0], times[-1], N_SEGMENTS, 0],
                cmap="viridis",
                vmin=settings.L,
                vmax=settings.H,
            )
            summary = run["summary"]
            axis.set_title(
                f"{branch} · {side} · {condition}\n"
                f"f={summary['frequency_hz']:.3f} Hz, "
                f"span={summary['body_phase_span_cycles']:+.3f} cyc",
                fontsize=9,
            )
            if col == 0:
                axis.set_ylabel("anterior → posterior segment")
            if row == 1:
                axis.set_xlabel("time (s)")
    figure.suptitle("Whole-network muscle kymograms: recovery variable removed from all muscles")
    figure.subplots_adjust(top=0.88, right=0.9, hspace=0.35, wspace=0.12)
    color_axis = figure.add_axes([0.92, 0.15, 0.012, 0.7])
    figure.colorbar(image, cax=color_axis, label="membrane voltage (mV)")
    figure.savefig(output / "muscle_no_recovery_kymograms.png", dpi=170)
    plt.close(figure)


def save_phase_profiles(runs, output):
    figure, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
    styles = {"control": ("black", "o-"), "no muscle w": ("#d62728", "s--")}
    for axis, branch in zip(axes, ("AVA", "AVB")):
        for condition in CONDITIONS:
            color, style = styles[condition]
            axis.plot(
                np.arange(N_SEGMENTS),
                runs[(branch, condition)]["lags"],
                style,
                color=color,
                label=condition,
            )
        axis.axhline(0.0, color="0.7", lw=0.8)
        axis.set_title(branch)
        axis.set_xlabel("segment (0 anterior → 5 posterior)")
        axis.grid(alpha=0.2)
    axes[0].set_ylabel("dorsal-muscle lag from segment 0 (ms)")
    axes[0].legend()
    figure.suptitle("Whole-network dorsal-muscle phase profiles")
    figure.tight_layout(rect=(0, 0, 1, 0.93))
    figure.savefig(output / "muscle_no_recovery_phase_profiles.png", dpi=170)
    plt.close(figure)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--duration-ms", type=float, default=30000.0)
    parser.add_argument("--sample-ms", type=float, default=10.0)
    parser.add_argument("--max-step-ms", type=float, default=2.5)
    parser.add_argument("--transient-fraction", type=float, default=0.5)
    parser.add_argument("--rtol", type=float, default=1e-6)
    parser.add_argument("--atol", type=float, default=1e-8)
    parser.add_argument("--window-s", type=float, default=5.0)
    parser.add_argument(
        "--drive-offset", type=float, default=0.0,
        help="pA added to both canonical AVA/AVB drives",
    )
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    settings.reset_defaults()
    network.configure()
    ### Change from Defaults
    settings.G_syne = 0.07
    settings.G_syni = 0.05
    settings.G_gap = 0.02
    settings.tau_w = 200.0
    ###
    for branch in DRIVES:
        DRIVES[branch] += args.drive_offset
    print(f"G_gap={settings.G_gap} nS, tau_w={settings.tau_w} ms, drives={DRIVES}")
    args.output.mkdir(parents=True, exist_ok=True)
    muscles = network.muscle_indices()
    runs = {}
    for branch in ("AVA", "AVB"):
        for condition, free in zip(CONDITIONS, (None, muscles)):
            print(f"Running {branch} · {condition}...", flush=True)
            time, voltage = simulate(branch, free, args)
            runs[(branch, condition)] = summarize(
                branch, condition, time, voltage, np.array([], dtype=int), args,
                DRIVES[branch],
            )
    save_kymograms(runs, args.output, args.window_s)
    save_phase_profiles(runs, args.output)
    for (branch, condition), run in runs.items():
        row = run["summary"]
        print(
            f"{branch} {condition:12s}: f={row['frequency_hz']:.4f} Hz, "
            f"span={row['body_phase_span_cycles']:+.4f} cyc, "
            f"lags={np.round(run['lags']).astype(int).tolist()} ms, "
            f"D={row['mean_dorsal_amplitude_mv']:.1f} V={row['mean_ventral_amplitude_mv']:.1f} "
            f"DV={row['mean_dv_amplitude_mv']:.1f} mV, R2={row['phase_linearity_r2']:.3f}"
        )
    print(f"Saved results to {args.output}")


if __name__ == "__main__":
    main()
