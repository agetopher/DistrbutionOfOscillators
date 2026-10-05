"""Whole-animal cubic/GELU muscle traces and activation kymograms."""

import argparse
import csv
import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from scipy.integrate import solve_ivp
from scipy.signal import find_peaks


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

import diff_network  # noqa: E402
import network  # noqa: E402
import settings  # noqa: E402


SEGMENT_SIZE = 17
N_SEGMENTS = 6
DEFAULT_OUTPUT = ROOT / "results" / "whole_network_cubic"


def simulate(branch, drive_pa, args):
    current = diff_network.drive_along(branch, drive_pa)
    time = np.arange(0.0, args.duration_ms + 0.5 * args.sample_ms, args.sample_ms)
    solution = solve_ivp(
        lambda _, state: diff_network.rhs(state, current),
        (0.0, args.duration_ms),
        diff_network.exact_rest_state(),
        method="BDF",
        t_eval=time,
        max_step=args.max_step_ms,
        rtol=args.rtol,
        atol=args.atol,
    )
    if not solution.success:
        raise RuntimeError(f"{branch} simulation failed: {solution.message}")
    return solution.t, solution.y[: network.N_CELLS]


def segment_muscle_means(voltage):
    segment_ids = np.arange(network.N_CELLS) // SEGMENT_SIZE
    dorsal_indices = np.where(network.classes == 8)[0]
    ventral_indices = np.where(network.classes == 9)[0]
    dorsal = np.array([
        voltage[dorsal_indices[segment_ids[dorsal_indices] == segment]].mean(axis=0)
        for segment in range(N_SEGMENTS)
    ])
    ventral = np.array([
        voltage[ventral_indices[segment_ids[ventral_indices] == segment]].mean(axis=0)
        for segment in range(N_SEGMENTS)
    ])
    return dorsal, ventral


def phase_profile(time, traces, sample_ms):
    centered = traces - traces.mean(axis=1, keepdims=True)
    peaks, _ = find_peaks(centered[0], prominence=8.0)
    if peaks.size < 3:
        return np.full(N_SEGMENTS, np.nan), np.nan
    period_ms = float(np.median(np.diff(time[peaks])))
    max_lag_samples = max(1, int(round(0.5 * period_ms / sample_ms)))
    reference = centered[0]
    center = reference.size - 1
    lags = []
    for trace in centered:
        correlation = np.correlate(trace, reference, mode="full")
        window = correlation[
            center - max_lag_samples : center + max_lag_samples + 1
        ]
        lags.append((int(np.argmax(window)) - max_lag_samples) * sample_ms)
    return np.asarray(lags, dtype=float), period_ms


def analyze(branch, drive_pa, time, voltage, args):
    keep = time >= args.transient_fraction * args.duration_ms
    steady_time = time[keep]
    steady_voltage = voltage[:, keep]
    dorsal, ventral = segment_muscle_means(steady_voltage)
    dv = dorsal - ventral
    lags, period_ms = phase_profile(steady_time, dorsal, args.sample_ms)
    span = float(lags[-1] / period_ms) if np.isfinite(period_ms) else np.nan
    direction = (
        "anterior-to-posterior" if span > 0.0
        else "posterior-to-anterior" if span < 0.0
        else "synchronous"
    )
    return {
        "branch": branch,
        "time": steady_time,
        "voltage": steady_voltage,
        "dorsal": dorsal,
        "ventral": ventral,
        "dv": dv,
        "lags": lags,
        "summary": {
            "branch": branch,
            "drive_pA": drive_pa,
            "frequency_hz": float(1000.0 / period_ms) if np.isfinite(period_ms) else np.nan,
            "period_ms": period_ms,
            "segment_0_to_5_lag_ms": float(lags[-1]),
            "body_phase_span_cycles": span,
            "wave_direction": direction,
            "mean_dv_amplitude_mv": float(np.mean(np.ptp(dv, axis=1))),
            "mean_dorsal_amplitude_mv": float(np.mean(np.ptp(dorsal, axis=1))),
            "mean_ventral_amplitude_mv": float(np.mean(np.ptp(ventral, axis=1))),
        },
    }


def display_mask(run, seconds=5.0):
    return run["time"] >= run["time"][-1] - 1000.0 * seconds


def save_traces(runs, output):
    figure, axes = plt.subplots(2, 1, figsize=(13.5, 9.0), sharex=True, sharey=True)
    blues = plt.cm.Blues(np.linspace(0.42, 0.92, N_SEGMENTS))
    reds = plt.cm.Reds(np.linspace(0.42, 0.92, N_SEGMENTS))
    for axis, run in zip(axes, runs):
        mask = display_mask(run)
        time_s = (run["time"][mask] - run["time"][mask][0]) / 1000.0
        for segment in range(N_SEGMENTS):
            axis.plot(time_s, run["dorsal"][segment, mask], color=blues[segment], lw=1.25)
            axis.plot(time_s, run["ventral"][segment, mask], color=reds[segment], lw=1.25, ls="--")
        row = run["summary"]
        axis.set_title(
            f"Cubic + GELU · whole animal · {row['branch']} {row['drive_pA']:g} pA — "
            f"{row['frequency_hz']:.3f} Hz · span {row['body_phase_span_cycles']:+.3f} cycles"
        )
        axis.set_ylabel("segment-mean muscle V (mV)")
        axis.set_ylim(-76.0, -22.0)
        axis.grid(alpha=0.15)
    axes[-1].set_xlabel("time in final 5 s window (s)")
    figure.legend(
        handles=[
            Line2D([0], [0], color=blues[-1], lw=2, label="dorsal segment means"),
            Line2D([0], [0], color=reds[-1], lw=2, ls="--", label="ventral segment means"),
        ],
        loc="lower center",
        ncol=2,
        frameon=False,
        bbox_to_anchor=(0.5, 0.01),
    )
    figure.suptitle("Whole-animal cubic/GELU muscle voltage traces", fontsize=14)
    figure.tight_layout(rect=(0.0, 0.06, 1.0, 0.96))
    png = output / "whole_animal_cubic_muscle_traces.png"
    svg = output / "whole_animal_cubic_muscle_traces.svg"
    figure.savefig(png, dpi=200, bbox_inches="tight")
    figure.savefig(svg, bbox_inches="tight")
    plt.close(figure)
    return png, svg


def save_kymograms(runs, output):
    dv_limit = max(float(np.max(np.abs(run["dv"][:, display_mask(run)]))) for run in runs)
    figure, axes = plt.subplots(2, 3, figsize=(16.5, 8.5), sharex=True, sharey=True)
    for row_index, run in enumerate(runs):
        mask = display_mask(run)
        time_s = (run["time"][mask] - run["time"][mask][0]) / 1000.0
        extent = [time_s[0], time_s[-1], N_SEGMENTS, 0]
        dorsal_image = axes[row_index, 0].imshow(
            run["dorsal"][:, mask], aspect="auto", origin="upper", extent=extent,
            cmap="viridis", vmin=settings.L, vmax=settings.H,
        )
        axes[row_index, 1].imshow(
            run["ventral"][:, mask], aspect="auto", origin="upper", extent=extent,
            cmap="viridis", vmin=settings.L, vmax=settings.H,
        )
        dv_image = axes[row_index, 2].imshow(
            run["dv"][:, mask], aspect="auto", origin="upper", extent=extent,
            cmap="coolwarm", vmin=-dv_limit, vmax=dv_limit,
        )
        row = run["summary"]
        for column, label in enumerate(("dorsal activation", "ventral activation", "dorsal − ventral")):
            axes[row_index, column].set_title(
                f"{row['branch']} {row['drive_pA']:g} pA · {label}"
            )
        axes[row_index, 0].set_ylabel("anterior → posterior segment")
        if row_index == 1:
            for axis in axes[row_index]:
                axis.set_xlabel("time in final 5 s (s)")
    figure.suptitle("Whole-animal cubic/GELU muscle activation kymograms", fontsize=14)
    figure.subplots_adjust(top=0.9, bottom=0.09, right=0.9, hspace=0.3, wspace=0.18)
    voltage_axis = figure.add_axes([0.915, 0.55, 0.012, 0.31])
    figure.colorbar(dorsal_image, cax=voltage_axis, label="muscle voltage (mV)")
    dv_axis = figure.add_axes([0.915, 0.13, 0.012, 0.31])
    figure.colorbar(dv_image, cax=dv_axis, label="dorsal − ventral (mV)")
    png = output / "whole_animal_cubic_activation_kymograms.png"
    svg = output / "whole_animal_cubic_activation_kymograms.svg"
    figure.savefig(png, dpi=200, bbox_inches="tight")
    figure.savefig(svg, bbox_inches="tight")
    plt.close(figure)
    return png, svg


def save_data(runs, output, args):
    rows = [run["summary"] for run in runs]
    with (output / "run_summary.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    payload = {
        "model": "cubic membrane plus beta-scaled GELU recovery",
        "parameters": {
            "drive_pA": {run["branch"]: run["summary"]["drive_pA"] for run in runs},
            "initial_voltage_mv": settings.L,
            "initial_recovery": 0.0,
            "duration_ms": args.duration_ms,
            "transient_fraction": args.transient_fraction,
            "sample_ms": args.sample_ms,
            "max_step_ms": args.max_step_ms,
            "rtol": args.rtol,
            "atol": args.atol,
            "G_syne": settings.G_syne,
            "G_syni": settings.G_syni,
            "G_gap": settings.G_gap,
            "beta": settings.beta,
            "tau_w_ms": settings.tau_w,
            "k_syn": settings.k_syn,
        },
        "runs": rows,
    }
    (output / "summary.json").write_text(json.dumps(payload, indent=2) + "\n")
    for run in runs:
        np.savez_compressed(
            output / f"{run['branch'].lower()}_{run['summary']['drive_pA']:g}pA_steady.npz",
            time_ms=run["time"],
            voltage_mv=run["voltage"],
            dorsal_segment_mean_mv=run["dorsal"],
            ventral_segment_mean_mv=run["ventral"],
            dorsal_minus_ventral_mv=run["dv"],
            dorsal_lags_ms=run["lags"],
        )


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--duration-ms", type=float, default=30000.0)
    parser.add_argument("--sample-ms", type=float, default=10.0)
    parser.add_argument("--max-step-ms", type=float, default=2.5)
    parser.add_argument("--rtol", type=float, default=1e-6)
    parser.add_argument("--atol", type=float, default=1e-8)
    parser.add_argument("--transient-fraction", type=float, default=0.5)
    parser.add_argument("--ava-drive", type=float, default=5.0)
    parser.add_argument("--avb-drive", type=float, default=5.0)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    return parser.parse_args()


def main():
    args = parse_args()
    settings.reset_defaults()
    diff_network.configure()
    args.output.mkdir(parents=True, exist_ok=True)
    runs = []
    drives = {"AVA": args.ava_drive, "AVB": args.avb_drive}
    for branch in ("AVA", "AVB"):
        drive_pa = drives[branch]
        print(f"Running whole-animal cubic/GELU {branch} at {drive_pa:g} pA...", flush=True)
        time, voltage = simulate(branch, drive_pa, args)
        runs.append(analyze(branch, drive_pa, time, voltage, args))
    save_data(runs, args.output, args)
    outputs = (*save_traces(runs, args.output), *save_kymograms(runs, args.output))
    for output in outputs:
        try:
            display_path = output.resolve().relative_to(ROOT)
        except ValueError:
            display_path = output.resolve()
        print(display_path, flush=True)
    for run in runs:
        print(json.dumps(run["summary"], sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
