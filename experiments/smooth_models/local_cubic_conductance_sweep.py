"""Local whole-animal conductance sweep for the cubic/GELU model.

The default design is a 3 x 3 x 3 factorial centered on the canonical
conductances, with 0.001 nS spacing.  AVA and AVB are simulated separately
from exact rest at their current cubic-model drives (6 and 4 pA).
"""

import argparse
import csv
import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
from joblib import Parallel, delayed
from scipy.integrate import solve_ivp
from scipy.signal import find_peaks


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

import diff_network  # noqa: E402
import network  # noqa: E402
import settings  # noqa: E402


BASELINE = {"G_syne": 0.07, "G_syni": 0.05, "G_gap": 0.03}
DRIVES = {"AVA": 6.0, "AVB": 4.0}
SEGMENT_SIZE = 17
N_SEGMENTS = 6


def segment_means(voltage):
    segments = np.arange(network.N_CELLS) // SEGMENT_SIZE
    dorsal_indices = np.where(network.classes == 8)[0]
    ventral_indices = np.where(network.classes == 9)[0]
    dorsal = np.array([
        voltage[dorsal_indices[segments[dorsal_indices] == segment]].mean(axis=0)
        for segment in range(N_SEGMENTS)
    ])
    ventral = np.array([
        voltage[ventral_indices[segments[ventral_indices] == segment]].mean(axis=0)
        for segment in range(N_SEGMENTS)
    ])
    return dorsal, ventral


def phase_metrics(time, traces, sample_ms):
    centered = traces - traces.mean(axis=1, keepdims=True)
    peaks, _ = find_peaks(centered[0], prominence=8.0)
    if peaks.size < 3:
        return {
            "frequency_hz": np.nan,
            "period_ms": np.nan,
            "phase_span_cycles": np.nan,
            "phase_slope_cycles_per_segment": np.nan,
            "phase_profile_r2": np.nan,
            "isi_cv": np.nan,
        }
    intervals = np.diff(time[peaks])
    period_ms = float(np.median(intervals))
    max_lag = max(1, int(round(0.5 * period_ms / sample_ms)))
    center = centered.shape[1] - 1
    lags = []
    for trace in centered:
        correlation = np.correlate(trace, centered[0], mode="full")
        window = correlation[center - max_lag:center + max_lag + 1]
        lags.append((int(np.argmax(window)) - max_lag) * sample_ms)
    lags = np.asarray(lags, dtype=float)
    positions = np.arange(N_SEGMENTS, dtype=float)
    slope_ms, intercept_ms = np.polyfit(positions, lags, 1)
    predicted = slope_ms * positions + intercept_ms
    residual = float(np.sum((lags - predicted) ** 2))
    total = float(np.sum((lags - lags.mean()) ** 2))
    r2 = 1.0 - residual / total if total > 0.0 else 1.0
    return {
        "frequency_hz": 1000.0 / period_ms,
        "period_ms": period_ms,
        "phase_span_cycles": float(lags[-1] / period_ms),
        "phase_slope_cycles_per_segment": float(slope_ms / period_ms),
        "phase_profile_r2": float(r2),
        "isi_cv": float(np.std(intervals) / np.mean(intervals)),
    }


def simulate(command, conductances, args):
    settings.reset_defaults()
    diff_network.configure()
    for name, value in conductances.items():
        setattr(settings, name, float(value))
    current = diff_network.drive_along(command, DRIVES[command])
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
        raise RuntimeError(solution.message)
    keep = solution.t >= args.transient_fraction * args.duration_ms
    steady_time = solution.t[keep]
    dorsal, ventral = segment_means(solution.y[:network.N_CELLS, keep])
    metrics = phase_metrics(steady_time, dorsal, args.sample_ms)
    dv = dorsal - ventral
    metrics.update({
        "dorsal_amplitude_mv": float(np.mean(np.ptp(dorsal, axis=1))),
        "ventral_amplitude_mv": float(np.mean(np.ptp(ventral, axis=1))),
        "dv_amplitude_mv": float(np.mean(np.ptp(dv, axis=1))),
    })
    return metrics


def run_point(values, args):
    result = dict(values)
    for command in ("AVA", "AVB"):
        result[command] = simulate(command, values, args)
    return result


def quality_ok(metric):
    return (
        np.isfinite(metric["phase_span_cycles"])
        and metric["phase_profile_r2"] >= 0.7
        and metric["isi_cv"] <= 0.2
        and metric["dorsal_amplitude_mv"] >= 10.0
        and metric["ventral_amplitude_mv"] >= 8.0
    )


def orientation_ok(result):
    return (
        quality_ok(result["AVA"])
        and quality_ok(result["AVB"])
        and result["AVA"]["phase_span_cycles"] < 0.0
        and result["AVB"]["phase_span_cycles"] > 0.0
    )


def flatten(results):
    rows = []
    for result in results:
        for command in ("AVA", "AVB"):
            row = {
                "G_syne": result["G_syne"],
                "G_syni": result["G_syni"],
                "G_gap": result["G_gap"],
                "command": command,
                "drive_pA": DRIVES[command],
                **result[command],
                "quality_ok": quality_ok(result[command]),
                "joint_orientation_ok": orientation_ok(result),
            }
            rows.append(row)
    return rows


def save_csv(results, output):
    rows = flatten(results)
    with (output / "local_cubic_conductance_sweep.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def plot_results(results, values, output):
    limit = max(
        0.15,
        max(
            abs(result[command]["phase_span_cycles"])
            for result in results
            for command in ("AVA", "AVB")
            if np.isfinite(result[command]["phase_span_cycles"])
        ),
    )
    norm = TwoSlopeNorm(vmin=-limit, vcenter=0.0, vmax=limit)
    fig, axes = plt.subplots(2, len(values["G_gap"]), figsize=(13.5, 7.5),
                             sharex=True, sharey=True)
    image = None
    for column, gap in enumerate(values["G_gap"]):
        for row, command in enumerate(("AVA", "AVB")):
            matrix = np.full((len(values["G_syni"]), len(values["G_syne"])), np.nan)
            quality = np.zeros_like(matrix, dtype=bool)
            for result in results:
                if not np.isclose(result["G_gap"], gap):
                    continue
                i = int(np.argmin(np.abs(values["G_syni"] - result["G_syni"])))
                j = int(np.argmin(np.abs(values["G_syne"] - result["G_syne"])))
                matrix[i, j] = result[command]["phase_span_cycles"]
                quality[i, j] = quality_ok(result[command])
            image = axes[row, column].imshow(
                matrix,
                origin="lower",
                cmap="coolwarm",
                norm=norm,
                extent=[
                    values["G_syne"][0] - 0.0005,
                    values["G_syne"][-1] + 0.0005,
                    values["G_syni"][0] - 0.0005,
                    values["G_syni"][-1] + 0.0005,
                ],
                aspect="auto",
            )
            for i, inhibitory in enumerate(values["G_syni"]):
                for j, excitatory in enumerate(values["G_syne"]):
                    value = matrix[i, j]
                    axes[row, column].text(
                        excitatory,
                        inhibitory,
                        f"{value:+.3f}" if np.isfinite(value) else "—",
                        ha="center",
                        va="center",
                        fontsize=8,
                        color="black",
                    )
                    if not quality[i, j]:
                        axes[row, column].plot(excitatory, inhibitory, "x", color="yellow", ms=10, mew=2)
            target = "target < 0" if command == "AVA" else "target > 0"
            axes[row, column].set_title(f"{command}, Ggap={gap:.3f} nS ({target})")
            if column == 0:
                axes[row, column].set_ylabel("Gsyni (nS)")
            if row == 1:
                axes[row, column].set_xlabel("Gsyne (nS)")
            axes[row, column].set_xticks(values["G_syne"])
            axes[row, column].set_yticks(values["G_syni"])
    colorbar = fig.colorbar(image, ax=axes, fraction=0.025, pad=0.02)
    colorbar.set_label("segment 0→5 phase span (cycles)")
    count = sum(orientation_ok(result) for result in results)
    fig.suptitle(
        "Local cubic/GELU whole-animal conductance sweep\n"
        f"AVA 6 pA, AVB 4 pA · correct-direction quality candidates: {count}/{len(results)} · "
        "yellow × = low-quality rhythm",
        y=0.99,
    )
    fig.subplots_adjust(left=0.07, right=0.91, bottom=0.09, top=0.85,
                        hspace=0.25, wspace=0.16)
    png = output / "local_cubic_conductance_phase_spans.png"
    svg = output / "local_cubic_conductance_phase_spans.svg"
    fig.savefig(png, dpi=200, bbox_inches="tight")
    fig.savefig(svg, bbox_inches="tight")
    plt.close(fig)
    return png, svg


def sensitivity_coefficients(results, command):
    design = []
    response = []
    for result in results:
        metric = result[command]
        if not np.isfinite(metric["phase_span_cycles"]):
            continue
        offsets = [(result[name] - BASELINE[name]) / 0.001 for name in BASELINE]
        design.append([1.0, *offsets])
        response.append(metric["phase_span_cycles"])
    coefficients, *_ = np.linalg.lstsq(np.asarray(design), np.asarray(response), rcond=None)
    return {
        "intercept_cycles": float(coefficients[0]),
        **{
            f"delta_span_per_plus_0.001_{name}_cycles": float(coefficient)
            for name, coefficient in zip(BASELINE, coefficients[1:])
        },
    }


def save_summary(results, values, output, args):
    ranked = sorted(
        results,
        key=lambda result: (
            -(result["AVB"]["phase_span_cycles"] - result["AVA"]["phase_span_cycles"])
            if np.isfinite(result["AVA"]["phase_span_cycles"])
            and np.isfinite(result["AVB"]["phase_span_cycles"])
            else np.inf
        ),
    )
    payload = {
        "model": "whole-animal cubic membrane plus beta-scaled GELU recovery",
        "design": {
            "baseline_nS": BASELINE,
            "step_nS": args.step,
            "levels": args.levels,
            "values_nS": {name: series.tolist() for name, series in values.items()},
            "drives_pA": DRIVES,
            "duration_ms": args.duration_ms,
            "transient_fraction": args.transient_fraction,
            "sample_ms": args.sample_ms,
            "max_step_ms": args.max_step_ms,
            "rtol": args.rtol,
            "atol": args.atol,
        },
        "joint_orientation_candidates": sum(orientation_ok(result) for result in results),
        "local_linear_sensitivity": {
            command: sensitivity_coefficients(results, command)
            for command in ("AVA", "AVB")
        },
        "best_orientation_scores": [
            {
                "G_syne": result["G_syne"],
                "G_syni": result["G_syni"],
                "G_gap": result["G_gap"],
                "orientation_score": (
                    result["AVB"]["phase_span_cycles"]
                    - result["AVA"]["phase_span_cycles"]
                ),
                "AVA": result["AVA"],
                "AVB": result["AVB"],
            }
            for result in ranked[:5]
        ],
    }
    (output / "summary.json").write_text(json.dumps(payload, indent=2) + "\n")
    return payload


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--step", type=float, default=0.001)
    parser.add_argument("--levels", type=int, default=1,
                        help="number of steps on either side of baseline")
    parser.add_argument("--duration-ms", type=float, default=15000.0)
    parser.add_argument("--transient-fraction", type=float, default=0.5)
    parser.add_argument("--sample-ms", type=float, default=10.0)
    parser.add_argument("--max-step-ms", type=float, default=2.5)
    parser.add_argument("--rtol", type=float, default=1e-6)
    parser.add_argument("--atol", type=float, default=1e-8)
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument(
        "--output",
        type=Path,
        default=ROOT / "results" / "local_cubic_conductance_sweep",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    offsets = np.arange(-args.levels, args.levels + 1, dtype=float) * args.step
    values = {
        name: np.asarray([baseline + offset for offset in offsets])
        for name, baseline in BASELINE.items()
    }
    combinations = [
        {"G_syne": float(excitatory), "G_syni": float(inhibitory), "G_gap": float(gap)}
        for gap in values["G_gap"]
        for inhibitory in values["G_syni"]
        for excitatory in values["G_syne"]
    ]
    args.output.mkdir(parents=True, exist_ok=True)
    print(f"Running {len(combinations)} conductance triples ({2 * len(combinations)} simulations)...", flush=True)
    results = Parallel(n_jobs=args.jobs, verbose=10)(
        delayed(run_point)(combination, args) for combination in combinations
    )
    save_csv(results, args.output)
    outputs = plot_results(results, values, args.output)
    summary = save_summary(results, values, args.output, args)
    for path in outputs:
        print(path.resolve(), flush=True)
    print(json.dumps({
        "joint_orientation_candidates": summary["joint_orientation_candidates"],
        "local_linear_sensitivity": summary["local_linear_sensitivity"],
        "best_orientation_scores": summary["best_orientation_scores"],
    }, indent=2), flush=True)


if __name__ == "__main__":
    main()
