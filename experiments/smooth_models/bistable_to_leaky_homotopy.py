"""Continue the segment rhythm from a bistable membrane current toward leak."""

import argparse
import csv
import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.signal import find_peaks


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

import analysis  # noqa: E402
import diff_segment  # noqa: E402
import settings  # noqa: E402


DRIVES = {"AVA": 3.0, "AVB": 2.5}


def metrics(time, voltage):
    classes = diff_segment.CLASSES
    dorsal = voltage[classes == 8].mean(axis=0)
    ventral = voltage[classes == 9].mean(axis=0)
    dv = analysis.dorsoventral_activity(voltage, classes)
    peaks, _ = find_peaks(dv, prominence=10.0)
    if peaks.size >= 3:
        intervals = np.diff(time[peaks])
        period_ms = float(np.median(intervals))
        frequency_hz = 1000.0 / period_ms
        isi_cv = float(np.std(intervals) / np.mean(intervals))
    else:
        period_ms = np.nan
        frequency_hz = np.nan
        isi_cv = np.nan
    return {
        "frequency_hz": frequency_hz,
        "period_ms": period_ms,
        "isi_cv": isi_cv,
        "dv_amplitude_mv": float(np.ptp(dv)),
        "dorsal_amplitude_mv": float(np.ptp(dorsal)),
        "ventral_amplitude_mv": float(np.ptp(ventral)),
        "dv_phase_cycles": float(
            analysis.phase_difference(
                time,
                dorsal,
                ventral,
                transient_frac=0.0,
                prominence=5.0,
            )
        ),
        "recruited_cells": int(np.sum(np.ptp(voltage, axis=1) >= 5.0)),
    }


def simulate(branch, leak_fraction, initial_state, args):
    current = diff_segment.drive_along(branch, DRIVES[branch])
    time = np.arange(0.0, args.duration_ms + 0.5 * args.sample_ms, args.sample_ms)
    solution = solve_ivp(
        lambda _, state: diff_segment.rhs_bistable_to_leak(
            state,
            current,
            leak_fraction,
        ),
        (0.0, args.duration_ms),
        initial_state,
        method="BDF",
        t_eval=time,
        max_step=args.max_step_ms,
        rtol=args.rtol,
        atol=args.atol,
    )
    if not solution.success:
        raise RuntimeError(solution.message)
    keep = solution.t >= args.transient_fraction * args.duration_ms
    row = {
        "branch": branch,
        "drive_pA": DRIVES[branch],
        "leak_fraction": float(leak_fraction),
        **metrics(solution.t[keep], solution.y[:diff_segment.N_CELLS, keep]),
    }
    return solution.y[:, -1], row


def continuation(branch, fractions, direction, args):
    state = diff_segment.rest_state()
    rows = []
    for index, fraction in enumerate(fractions, start=1):
        print(
            f"{branch} {direction} {index}/{len(fractions)}: leak_fraction={fraction:.3f}",
            flush=True,
        )
        state, row = simulate(branch, fraction, state, args)
        row["sweep_direction"] = direction
        rows.append(row)
    return rows


def is_rhythmic(row):
    return (
        np.isfinite(row["frequency_hz"])
        and row["dv_amplitude_mv"] >= 10.0
        and row["recruited_cells"] >= 8
    )


def transition_summary(rows, branch, direction):
    selected = [
        row for row in rows
        if row["branch"] == branch and row["sweep_direction"] == direction
    ]
    rhythmic = [row["leak_fraction"] for row in selected if is_rhythmic(row)]
    return {
        "branch": branch,
        "sweep_direction": direction,
        "rhythmic_points": len(rhythmic),
        "rhythmic_fraction_min": min(rhythmic) if rhythmic else None,
        "rhythmic_fraction_max": max(rhythmic) if rhythmic else None,
    }


def save_outputs(rows, output, args):
    with (output / "bistable_to_leaky_homotopy.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    payload = {
        "model": {
            "membrane_current": "(1-lambda)*smooth_Yuval(V) + lambda*m1*(L-V)",
            "lambda_0": "smooth bistable Yuval current",
            "lambda_1": "pure leak matched to the resting-branch slope",
            "recovery": "smooth nonnegative thresholded recovery retained",
            "network_nonlinearities": "sigmoidal synapses and recovery retained",
            "drives_pA": DRIVES,
        },
        "numerics": {
            "duration_ms_per_point": args.duration_ms,
            "transient_fraction": args.transient_fraction,
            "sample_ms": args.sample_ms,
            "max_step_ms": args.max_step_ms,
            "rtol": args.rtol,
            "atol": args.atol,
        },
        "rhythm_criterion": {
            "dv_amplitude_mv_min": 10.0,
            "recruited_cells_min": 8,
            "minimum_detected_dv_peaks": 3,
        },
        "transitions": [
            transition_summary(rows, branch, direction)
            for branch in ("AVA", "AVB")
            for direction in ("increasing_leak", "decreasing_leak")
        ],
    }
    (output / "summary.json").write_text(json.dumps(payload, indent=2) + "\n")
    return payload


def save_figure(rows, output):
    metrics_to_plot = [
        ("frequency_hz", "frequency (Hz)"),
        ("dv_amplitude_mv", "DV amplitude (mV)"),
        ("dv_phase_cycles", "DV phase (cycles)"),
        ("recruited_cells", "recruited cells / 17"),
    ]
    styles = {
        "increasing_leak": {"label": "increasing leak", "marker": "o", "ls": "-"},
        "decreasing_leak": {"label": "decreasing leak", "marker": "s", "ls": "--"},
    }
    colors = {"AVA": "#4c78a8", "AVB": "#e45756"}
    figure, axes = plt.subplots(2, 4, figsize=(16, 8), sharex=True)
    for row_index, branch in enumerate(("AVA", "AVB")):
        for column, (metric, label) in enumerate(metrics_to_plot):
            axis = axes[row_index, column]
            for direction, style in styles.items():
                selected = sorted(
                    (
                        row for row in rows
                        if row["branch"] == branch
                        and row["sweep_direction"] == direction
                    ),
                    key=lambda row: row["leak_fraction"],
                )
                axis.plot(
                    [row["leak_fraction"] for row in selected],
                    [row[metric] for row in selected],
                    color=colors[branch],
                    marker=style["marker"],
                    ms=3.5,
                    lw=1.2,
                    ls=style["ls"],
                    label=style["label"],
                )
            axis.set_ylabel(label)
            axis.grid(alpha=0.2)
            if row_index == 0:
                axis.set_title(label)
            if row_index == 1:
                axis.set_xlabel("leak fraction λ")
            if column == 0:
                axis.text(
                    0.02,
                    0.94,
                    f"{branch} {DRIVES[branch]:g} pA",
                    transform=axis.transAxes,
                    ha="left",
                    va="top",
                    weight="bold",
                )
    axes[0, 0].legend(frameon=False, fontsize=8)
    axes[0, 2].axhline(0.5, color="0.5", ls=":", lw=1.0)
    axes[1, 2].axhline(0.5, color="0.5", ls=":", lw=1.0)
    figure.suptitle(
        "Single-segment homotopy from smooth bistability to a leaky membrane current\n"
        "λ=0: smooth Yuval current · λ=1: matched pure leak",
        fontsize=14,
    )
    figure.tight_layout(rect=(0.0, 0.0, 1.0, 0.93))
    png = output / "bistable_to_leaky_homotopy.png"
    svg = output / "bistable_to_leaky_homotopy.svg"
    figure.savefig(png, dpi=200, bbox_inches="tight")
    figure.savefig(svg, bbox_inches="tight")
    plt.close(figure)
    return png, svg


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--points", type=int, default=21)
    parser.add_argument("--duration-ms", type=float, default=30000.0)
    parser.add_argument("--transient-fraction", type=float, default=0.5)
    parser.add_argument("--sample-ms", type=float, default=5.0)
    parser.add_argument("--max-step-ms", type=float, default=2.5)
    parser.add_argument("--rtol", type=float, default=1e-6)
    parser.add_argument("--atol", type=float, default=1e-8)
    parser.add_argument(
        "--output",
        type=Path,
        default=ROOT / "results" / "bistable_to_leaky_homotopy",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    if args.points < 2:
        raise ValueError("points must be at least two")
    settings.reset_defaults()
    diff_segment.configure()
    args.output.mkdir(parents=True, exist_ok=True)
    increasing = np.linspace(0.0, 1.0, args.points)
    rows = []
    for branch in ("AVA", "AVB"):
        rows.extend(continuation(branch, increasing, "increasing_leak", args))
        rows.extend(continuation(branch, increasing[::-1], "decreasing_leak", args))
    payload = save_outputs(rows, args.output, args)
    outputs = save_figure(rows, args.output)
    print(json.dumps(payload["transitions"], indent=2), flush=True)
    for path in outputs:
        print(path.resolve(), flush=True)


if __name__ == "__main__":
    main()
