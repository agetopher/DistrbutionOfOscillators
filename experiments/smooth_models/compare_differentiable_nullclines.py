"""Compare the piecewise, cubic/GELU, and smooth-blend neuron nullclines."""

from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

import functions  # noqa: E402
import settings  # noqa: E402


MEDIA_DIR = ROOT / "media"
RESULTS_DIR = ROOT / "results"
VOLTAGE = np.linspace(-80.0, -20.0, 2401)
DRIVES = (3.0, 5.0)


def piecewise_membrane(voltage):
    """Shape-preserving form of the established Yuval membrane law."""
    return np.select(
        [
            voltage > settings.H,
            voltage >= settings.T,
            voltage >= settings.L,
        ],
        [
            settings.m4 * (-voltage + settings.H),
            settings.m3 * (voltage - settings.H) * (voltage - settings.T),
            settings.m2 * (voltage - settings.L) * (voltage - settings.T),
        ],
        default=settings.m1 * (-voltage + settings.L),
    )


def piecewise_recovery(voltage):
    return settings.beta * np.maximum(voltage - settings.T, 0.0)


MODELS = {
    "Piecewise Yuval": {
        "membrane": piecewise_membrane,
        "recovery": piecewise_recovery,
        "color": "#202124",
    },
    "Cubic + GELU": {
        "membrane": functions.f_diff,
        "recovery": functions.diff_winf,
        "color": "#d55e00",
    },
    "Smooth branch blend": {
        "membrane": functions.f_smooth,
        "recovery": functions.smooth_winf,
        "color": "#0072b2",
    },
}


def intersections(v_nullcline, w_nullcline):
    """Linearly interpolate all sampled nullcline intersections."""
    difference = v_nullcline - w_nullcline
    roots = []
    for index in np.flatnonzero(difference[:-1] * difference[1:] < 0.0):
        v0, v1 = VOLTAGE[index : index + 2]
        d0, d1 = difference[index : index + 2]
        root = v0 - d0 * (v1 - v0) / (d1 - d0)
        roots.append(root)
    exact = VOLTAGE[np.isclose(difference, 0.0, atol=1e-12)]
    roots.extend(exact.tolist())
    return sorted(set(round(root, 8) for root in roots))


def build_table():
    columns = {"voltage_mV": VOLTAGE}
    for name, model in MODELS.items():
        slug = name.lower().replace(" ", "_").replace("+", "and")
        membrane = model["membrane"](VOLTAGE)
        recovery = model["recovery"](VOLTAGE)
        columns[f"{slug}_membrane_pA"] = membrane
        columns[f"{slug}_recovery_pA"] = recovery
        for drive in DRIVES:
            columns[f"{slug}_vnull_I{drive:g}_pA"] = settings.g * membrane + drive
    return columns


def save_table(columns):
    RESULTS_DIR.mkdir(exist_ok=True)
    names = list(columns)
    values = np.column_stack([columns[name] for name in names])
    output = RESULTS_DIR / "differentiable_model_nullclines_comparison.csv"
    np.savetxt(output, values, delimiter=",", header=",".join(names), comments="")
    return output


def plot_comparison():
    settings.reset_defaults()
    columns = build_table()
    table_path = save_table(columns)

    figure, axes = plt.subplots(1, 2, figsize=(14.2, 6.2), sharex=True, sharey=True)
    for axis, drive in zip(axes, DRIVES):
        summaries = []
        for name, model in MODELS.items():
            membrane = model["membrane"](VOLTAGE)
            recovery = model["recovery"](VOLTAGE)
            v_nullcline = settings.g * membrane + drive
            color = model["color"]
            axis.plot(VOLTAGE, v_nullcline, color=color, linewidth=2.1)
            axis.plot(VOLTAGE, recovery, color=color, linewidth=1.8, linestyle="--")
            roots = intersections(v_nullcline, recovery)
            if roots:
                root_values = np.asarray(roots)
                axis.scatter(
                    root_values,
                    np.interp(root_values, VOLTAGE, recovery),
                    color=color,
                    edgecolor="white",
                    linewidth=0.7,
                    s=45,
                    zorder=5,
                )
            summaries.append(f"{name}: {', '.join(f'{root:.1f}' for root in roots)} mV")

        for threshold in (settings.L, settings.T, settings.H):
            axis.axvline(threshold, color="#9aa0a6", linewidth=0.8, linestyle=":")
        axis.axhline(0.0, color="#9aa0a6", linewidth=0.8)
        axis.set_title(f"Applied drive I = {drive:g} pA")
        axis.set_xlabel("Voltage V (mV)")
        axis.grid(alpha=0.16)
        axis.text(
            0.02,
            0.98,
            "Fixed-point voltages\n" + "\n".join(summaries),
            transform=axis.transAxes,
            va="top",
            ha="left",
            fontsize=8.2,
            bbox={"boxstyle": "round,pad=0.35", "facecolor": "white", "alpha": 0.84, "edgecolor": "#dadce0"},
        )

    axes[0].set_ylabel("Recovery/current balance w (pA)")
    axes[0].set_xlim(VOLTAGE[0], VOLTAGE[-1])
    axes[0].set_ylim(-15.0, 32.0)

    model_handles = [
        Line2D([0], [0], color=model["color"], linewidth=2.2, label=name)
        for name, model in MODELS.items()
    ]
    type_handles = [
        Line2D([0], [0], color="#5f6368", linewidth=2.0, label="V-nullcline"),
        Line2D([0], [0], color="#5f6368", linewidth=2.0, linestyle="--", label="w-nullcline"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor="#5f6368", markeredgecolor="white", markersize=7, label="intersection"),
    ]
    figure.legend(
        handles=model_handles + type_handles,
        loc="lower center",
        ncol=6,
        frameon=False,
        bbox_to_anchor=(0.5, -0.01),
    )
    figure.suptitle(
        "Single-neuron nullclines: original, cubic/GELU rewrite, and smooth branch blend",
        fontsize=14,
        y=0.98,
    )
    figure.text(
        0.5,
        0.925,
        f"beta={settings.beta:g}, tau_w={settings.tau_w:g} ms; smooth width={functions.SMOOTH_WIDTH:g} mV",
        ha="center",
        fontsize=9.5,
        color="#5f6368",
    )
    figure.tight_layout(rect=(0.0, 0.07, 1.0, 0.91))

    MEDIA_DIR.mkdir(exist_ok=True)
    png_path = MEDIA_DIR / "differentiable_model_nullclines_comparison.png"
    svg_path = MEDIA_DIR / "differentiable_model_nullclines_comparison.svg"
    figure.savefig(png_path, dpi=200, bbox_inches="tight")
    figure.savefig(svg_path, bbox_inches="tight")
    plt.close(figure)
    return png_path, svg_path, table_path


if __name__ == "__main__":
    for path in plot_comparison():
        print(path.relative_to(ROOT))
