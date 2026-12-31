"""Compare canonical piecewise traces with the cubic/GELU model at 5 pA."""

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
import segment  # noqa: E402
import settings  # noqa: E402


MEDIA_DIR = ROOT / "media"
RESULTS_DIR = ROOT / "results"
T_FINAL = 20000.0
DISPLAY_START = 15000.0
SAMPLE_STEP = 2.0

CLASS_COLORS = {
    1: "#0072b2",
    2: "#e69f00",
    3: "#009e73",
    4: "#d55e00",
    5: "#cc79a7",
    6: "#8c564b",
    7: "#17becf",
    8: "#5f6368",
    9: "#e76f91",
}
CLASS_NAMES = {
    1: "AS",
    2: "DA",
    3: "DB",
    4: "DD",
    5: "VD",
    6: "VB",
    7: "VA",
    8: "dorsal muscle",
    9: "ventral muscle",
}

CONDITIONS = (
    {
        "key": "piecewise_ava_3",
        "model": "Piecewise Yuval",
        "branch": "AVA",
        "amplitude": 3.0,
        "rhs": segment.rhs_vw,
        "rest": segment.reduced_rest_state,
        "drive": segment.drive_along,
    },
    {
        "key": "cubic_ava_5",
        "model": "Cubic + GELU",
        "branch": "AVA",
        "amplitude": 5.0,
        "rhs": diff_segment.rhs,
        "rest": diff_segment.rest_state,
        "drive": diff_segment.drive_along,
    },
    {
        "key": "piecewise_avb_2p5",
        "model": "Piecewise Yuval",
        "branch": "AVB",
        "amplitude": 2.5,
        "rhs": segment.rhs_vw,
        "rest": segment.reduced_rest_state,
        "drive": segment.drive_along,
    },
    {
        "key": "cubic_avb_5",
        "model": "Cubic + GELU",
        "branch": "AVB",
        "amplitude": 5.0,
        "rhs": diff_segment.rhs,
        "rest": diff_segment.rest_state,
        "drive": diff_segment.drive_along,
    },
)


def simulate(condition):
    drive = condition["drive"](condition["branch"], condition["amplitude"])
    sample_times = np.arange(0.0, T_FINAL + SAMPLE_STEP, SAMPLE_STEP)
    solution = solve_ivp(
        lambda time, state: condition["rhs"](state, drive),
        (0.0, T_FINAL),
        condition["rest"](),
        method="BDF",
        t_eval=sample_times,
        rtol=1e-6,
        atol=1e-8,
        max_step=5.0,
    )
    if not solution.success:
        raise RuntimeError(f"{condition['key']} failed: {solution.message}")
    return solution.t, solution.y[: segment.N_CELLS]


def trace_summary(time, voltage):
    dv = analysis.dorsoventral_activity(voltage, segment.CLASSES)
    peaks, _ = find_peaks(dv, prominence=10.0)
    frequency = np.nan
    if peaks.size >= 2:
        frequency = 1000.0 / np.mean(np.diff(time[peaks]))
    return frequency, float(np.ptp(dv))


def save_display_data(simulations):
    mask = simulations[0][1] >= DISPLAY_START
    display_time = simulations[0][1][mask] - DISPLAY_START
    columns = [display_time]
    names = ["display_time_ms"]
    for condition, time, voltage in simulations:
        if not np.array_equal(time, simulations[0][1]):
            raise ValueError("condition time grids do not match")
        for index in range(segment.N_CELLS):
            columns.append(voltage[index, mask])
            names.append(f"{condition['key']}_v{index}_mV")
    RESULTS_DIR.mkdir(exist_ok=True)
    output = RESULTS_DIR / "original_vs_cubic_voltage_traces.csv"
    np.savetxt(
        output,
        np.column_stack(columns),
        delimiter=",",
        header=",".join(names),
        comments="",
    )
    return output


def plot_comparison():
    settings.reset_defaults()
    segment.configure()
    diff_segment.configure()
    simulations = []
    for condition in CONDITIONS:
        time, voltage = simulate(condition)
        simulations.append((condition, time, voltage))

    csv_path = save_display_data(simulations)
    figure, axes = plt.subplots(2, 2, figsize=(15.2, 9.2), sharex=True, sharey=True)
    for axis, (condition, time, voltage) in zip(axes.flat, simulations):
        mask = time >= DISPLAY_START
        display_time = (time[mask] - DISPLAY_START) / 1000.0
        displayed_voltage = voltage[:, mask]
        for index in range(segment.N_CELLS):
            cell_class = int(segment.CLASSES[index])
            is_muscle = cell_class in (8, 9)
            axis.plot(
                display_time,
                displayed_voltage[index],
                color=CLASS_COLORS[cell_class],
                linewidth=1.15 if is_muscle else 0.8,
                linestyle="--" if is_muscle else "-",
                alpha=0.92 if is_muscle else 0.72,
            )
        frequency, dv_range = trace_summary(time[mask], displayed_voltage)
        frequency_text = f"{frequency:.3f} Hz" if np.isfinite(frequency) else "no cycle"
        axis.set_title(
            f"{condition['model']} · {condition['branch']} {condition['amplitude']:g} pA\n"
            f"DV frequency {frequency_text} · DV range {dv_range:.1f} mV",
            fontsize=11,
        )
        axis.axhline(settings.T, color="#9aa0a6", linewidth=0.75, linestyle=":")
        axis.set_ylim(-76.0, -12.0)
        axis.grid(alpha=0.14)

    axes[0, 0].set_ylabel("Voltage (mV)")
    axes[1, 0].set_ylabel("Voltage (mV)")
    axes[1, 0].set_xlabel("Time after 15 s transient (s)")
    axes[1, 1].set_xlabel("Time after 15 s transient (s)")

    handles = [
        Line2D(
            [0],
            [0],
            color=CLASS_COLORS[cell_class],
            linewidth=1.8,
            linestyle="--" if cell_class in (8, 9) else "-",
            label=CLASS_NAMES[cell_class],
        )
        for cell_class in range(1, 10)
    ]
    figure.legend(
        handles=handles,
        loc="lower center",
        ncol=9,
        frameon=False,
        bbox_to_anchor=(0.5, 0.005),
        fontsize=9,
    )
    figure.suptitle(
        "Single-segment voltage traces: canonical piecewise drives vs adjusted cubic/GELU drives",
        fontsize=14,
        y=0.985,
    )
    figure.tight_layout(rect=(0.0, 0.055, 1.0, 0.95))

    MEDIA_DIR.mkdir(exist_ok=True)
    png_path = MEDIA_DIR / "original_vs_cubic_voltage_traces.png"
    svg_path = MEDIA_DIR / "original_vs_cubic_voltage_traces.svg"
    figure.savefig(png_path, dpi=200, bbox_inches="tight")
    figure.savefig(svg_path, bbox_inches="tight")
    plt.close(figure)
    return png_path, svg_path, csv_path


if __name__ == "__main__":
    for output in plot_comparison():
        print(output.relative_to(ROOT))
