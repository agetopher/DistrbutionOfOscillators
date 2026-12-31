"""Plot only the six muscle voltages for the cubic/GELU segment model."""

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

import analysis  # noqa: E402
import diff_segment  # noqa: E402
import settings  # noqa: E402


T_FINAL = 20000.0
DISPLAY_START = 15000.0
SAMPLE_STEP = 2.0
DORSAL = np.array([11, 12, 13])
VENTRAL = np.array([14, 15, 16])


def simulate(branch, amplitude=5.0):
    current = diff_segment.drive_along(branch, amplitude)
    sample_times = np.arange(0.0, T_FINAL + SAMPLE_STEP, SAMPLE_STEP)
    solution = solve_ivp(
        lambda time, state: diff_segment.rhs(state, current),
        (0.0, T_FINAL),
        diff_segment.rest_state(),
        method="BDF",
        t_eval=sample_times,
        rtol=1e-6,
        atol=1e-8,
        max_step=5.0,
    )
    if not solution.success:
        raise RuntimeError(f"{branch} simulation failed: {solution.message}")
    return solution.t, solution.y[: diff_segment.N_CELLS]


def summarize(time, voltage):
    dv = analysis.dorsoventral_activity(voltage, diff_segment.CLASSES)
    peaks, _ = find_peaks(dv, prominence=10.0)
    frequency = np.nan
    if peaks.size >= 2:
        frequency = 1000.0 / np.mean(np.diff(time[peaks]))
    return frequency, float(np.ptp(dv))


def plot():
    settings.reset_defaults()
    diff_segment.configure()
    simulations = {branch: simulate(branch) for branch in ("AVA", "AVB")}

    figure, axes = plt.subplots(2, 1, figsize=(12.5, 8.7), sharex=True, sharey=True)
    output_columns = []
    output_names = []

    for axis, branch in zip(axes, ("AVA", "AVB")):
        time, voltage = simulations[branch]
        mask = time >= DISPLAY_START
        display_time_ms = time[mask] - DISPLAY_START
        display_time_s = display_time_ms / 1000.0
        displayed_voltage = voltage[:, mask]

        if not output_columns:
            output_columns.append(display_time_ms)
            output_names.append("display_time_ms")

        for local_index, cell_index in enumerate(DORSAL, start=1):
            axis.plot(
                display_time_s,
                displayed_voltage[cell_index],
                color="#4c78a8",
                linewidth=1.7,
                alpha=0.68 + 0.1 * local_index,
            )
            output_columns.append(displayed_voltage[cell_index])
            output_names.append(f"cubic_{branch.lower()}_5pA_dorsal_muscle_{local_index}_mV")

        for local_index, cell_index in enumerate(VENTRAL, start=1):
            axis.plot(
                display_time_s,
                displayed_voltage[cell_index],
                color="#e76f91",
                linewidth=1.7,
                linestyle="--",
                alpha=0.68 + 0.1 * local_index,
            )
            output_columns.append(displayed_voltage[cell_index])
            output_names.append(f"cubic_{branch.lower()}_5pA_ventral_muscle_{local_index}_mV")

        frequency, dv_range = summarize(time[mask], displayed_voltage)
        axis.set_title(
            f"Cubic + GELU · {branch} 5 pA — "
            f"DV frequency {frequency:.3f} Hz · DV range {dv_range:.1f} mV",
            fontsize=11.5,
        )
        axis.axhline(settings.T, color="#9aa0a6", linewidth=0.75, linestyle=":")
        axis.set_ylabel("Muscle voltage (mV)")
        axis.set_ylim(-76.0, -24.0)
        axis.grid(alpha=0.16)

    axes[-1].set_xlabel("Time after 15 s transient (s)")
    figure.legend(
        handles=[
            Line2D([0], [0], color="#4c78a8", linewidth=2.0, label="dorsal muscles 11–13"),
            Line2D([0], [0], color="#e76f91", linewidth=2.0, linestyle="--", label="ventral muscles 14–16"),
        ],
        loc="lower center",
        ncol=2,
        frameon=False,
        bbox_to_anchor=(0.5, 0.01),
    )
    figure.suptitle("Cubic/GELU single-segment muscle voltage traces", fontsize=14, y=0.985)
    figure.tight_layout(rect=(0.0, 0.065, 1.0, 0.95))

    media_dir = ROOT / "media"
    results_dir = ROOT / "results"
    media_dir.mkdir(exist_ok=True)
    results_dir.mkdir(exist_ok=True)
    png_path = media_dir / "cubic_muscle_voltage_traces.png"
    svg_path = media_dir / "cubic_muscle_voltage_traces.svg"
    csv_path = results_dir / "cubic_muscle_voltage_traces.csv"
    figure.savefig(png_path, dpi=200, bbox_inches="tight")
    figure.savefig(svg_path, bbox_inches="tight")
    plt.close(figure)
    np.savetxt(
        csv_path,
        np.column_stack(output_columns),
        delimiter=",",
        header=",".join(output_names),
        comments="",
    )
    return png_path, svg_path, csv_path


if __name__ == "__main__":
    for output in plot():
        print(output.relative_to(ROOT))
