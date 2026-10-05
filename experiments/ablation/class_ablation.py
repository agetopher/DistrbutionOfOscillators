"""Ablate every cell of one neuron class at once under canonical AVA and AVB drive.

Reuses the single-cell ablation mechanism and metrics from
``targeted_ablation.analyze_run``: ablated cells are clamped at their rest
initial state and removed from chemical-synapse and gap-junction coupling.
Initial conditions, duration, transient cutoff, and solver match the canonical
single-cell runs (``systematic_ablation.py``).

Adds cycle-regularity diagnostics (ISI CV of dorsal/ventral/DV signals and the
one-cycle lag correlation of the DV signal) and a coarse regime label so that
silent or tonic outcomes are recorded as results.
"""

import argparse
import csv
import json
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))

import activation
import analysis
import segment
import settings
from ablation_tools import analyze_run


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT = ROOT / "results" / "class_ablation"
OPERATING_POINTS = {"AVA": 3.0, "AVB": 2.5}
NEURON_CLASSES = ("AS", "DA", "DB", "DD", "VD", "VB", "VA")
MIN_OSCILLATION_MV = 5.0


def class_targets(classes=None):
    """Return ``(class_name, indices)`` for every neuron class in the segment."""
    if classes is None:
        classes = segment.CLASSES
    targets = []
    for code, name in activation.CLASS_NAMES.items():
        if name not in NEURON_CLASSES:
            continue
        indices = tuple(int(i) for i in np.flatnonzero(classes == code))
        if indices:
            targets.append((name, indices))
    return targets


def one_cycle_correlation(time, trace, frequency_hz):
    if not np.isfinite(frequency_hz) or frequency_hz <= 0:
        return np.nan
    dt = float(np.median(np.diff(time)))
    lag = int(round(1000.0 / frequency_hz / dt))
    if lag <= 0 or lag >= trace.size - 2:
        return np.nan
    left, right = trace[:-lag], trace[lag:]
    if np.std(left) == 0 or np.std(right) == 0:
        return np.nan
    return float(np.corrcoef(left, right)[0, 1])


def regime_label(summary, voltage, ablated):
    """Classify a post-transient run.

    ``rhythmic_one_sided`` means the dorsal reference oscillates but one muscle
    side swings less than 5 mV, so no dorsoventral alternation exists.
    """
    active = np.ones(segment.N_CELLS, dtype=bool)
    active[list(ablated)] = False
    neuron_mask = active & (segment.CLASSES <= 7)
    swing = np.ptp(voltage[active], axis=1)
    if np.isfinite(summary["reference_frequency_hz"]):
        if min(
            summary["dorsal_mean_amplitude_mv"], summary["ventral_mean_amplitude_mv"]
        ) < MIN_OSCILLATION_MV:
            return "rhythmic_one_sided"
        if summary["locked_active_cells"] == summary["active_nonablated_cells"]:
            return "rhythmic_locked"
        return "rhythmic_partial_locking"
    if np.any(swing >= MIN_OSCILLATION_MV):
        return "oscillating_no_dorsal_reference"
    # No oscillation: tonic if any surviving neuron sits above threshold.
    if np.any(voltage[neuron_mask, -1] > settings.T):
        return "tonic"
    return "silent"


def enrich(run, ablated):
    row = run["summary"]
    time, voltage = run["time"], run["voltage"]
    for name, trace in (
        ("dorsal", run["dorsal"]),
        ("ventral", run["ventral"]),
        ("dv", run["dv_activity"]),
    ):
        metric = analysis.oscillation_metric(time, trace, transient_frac=0.0)
        row[f"{name}_isi_cv"] = float(metric["cv_isi"])
    row["dv_one_cycle_correlation"] = one_cycle_correlation(
        time, run["dv_activity"], row["reference_frequency_hz"]
    )
    total = segment.N_CELLS - len(ablated)
    row["nonablated_cells"] = total
    row["recruited_fraction"] = row["active_nonablated_cells"] / total
    row["locked_fraction_of_active"] = (
        row["locked_active_cells"] / row["active_nonablated_cells"]
        if row["active_nonablated_cells"]
        else 0.0
    )
    row["regime"] = regime_label(row, voltage, ablated)
    row["ablated_labels"] = activation.neuron_labels(segment.CLASSES, list(ablated))


def add_control_changes(runs):
    controls = {
        run["summary"]["branch"]: run["summary"]
        for run in runs
        if run["summary"]["ablation"] == "control"
    }
    for run in runs:
        row = run["summary"]
        control = controls[row["branch"]]
        row["frequency_change_percent"] = 100.0 * (
            row["reference_frequency_hz"] / control["reference_frequency_hz"] - 1.0
        )
        for key in ("dv_amplitude_mv", "dorsal_mean_amplitude_mv", "ventral_mean_amplitude_mv"):
            row[key.replace("_mv", "_change_percent")] = 100.0 * (
                row[key] / control[key] - 1.0
            )
        row["dv_phase_change_cycles"] = row["dv_phase_cycles"] - control["dv_phase_cycles"]


def write_results(runs, output, args):
    summaries = [run["summary"] for run in runs]
    with (output / "run_summary.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summaries[0]))
        writer.writeheader()
        writer.writerows(summaries)
    cell_rows = [row for run in runs for row in run["cells"]]
    with (output / "cell_summary.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(cell_rows[0]))
        writer.writeheader()
        writer.writerows(cell_rows)
    payload = {
        "parameters": {
            "duration_ms": args.duration_ms,
            "sample_interval_ms": args.sample_ms,
            "maximum_solver_step_ms": args.max_step_ms,
            "transient_fraction": args.transient_fraction,
            "solver_relative_tolerance": args.rtol,
            "solver_absolute_tolerance": args.atol,
            "solver": "scipy solve_ivp BDF",
            "initial_state": "all cells V=L, w=0",
            "G_syne": settings.G_syne,
            "G_syni": settings.G_syni,
            "G_gap": settings.G_gap,
            "beta": settings.beta,
            "tau_w_ms": settings.tau_w,
            "k_syn": settings.k_syn,
        },
        "ablation_definition": (
            "Every cell of the named class is simultaneously clamped at its rest "
            "initial state and removed from chemical-synapse and gap-junction "
            "coupling (segment.rhs_vw ablated_indices, as in single-cell ablation)."
        ),
        "classes": {name: list(idx) for name, idx in class_targets()},
        "runs": summaries,
    }
    (output / "summary.json").write_text(
        json.dumps(payload, indent=2, default=float) + "\n"
    )
    for run in runs:
        summary = run["summary"]
        np.savez_compressed(
            output / f"{summary['branch'].lower()}_{summary['ablation'].lower()}_trajectory.npz",
            time_ms=run["time"],
            voltage_mv=run["voltage"],
            cell_classes=segment.CLASSES,
            ablated_indices=np.asarray(summary["ablated_indices"], dtype=int),
        )


HEATMAP_METRICS = (
    # key, column label, formatter, color value (signed, scaled to [-1, 1])
    ("frequency_change_percent", "Freq\nΔ%", "{:+.0f}", lambda r, c: r / 50.0),
    ("dv_phase_cycles", "DV phase\n(cyc)", "{:.2f}", lambda r, c: (r - c) / 0.5),
    ("dorsal_mean_amplitude_change_percent", "Dorsal\namp Δ%", "{:+.0f}", lambda r, c: r / 100.0),
    ("ventral_mean_amplitude_change_percent", "Ventral\namp Δ%", "{:+.0f}", lambda r, c: r / 100.0),
    ("recruited_fraction", "Recruited\n(frac)", "{:.2f}", lambda r, c: r - c),
    ("locked_fraction_of_active", "1:1 locked\n(frac active)", "{:.2f}", lambda r, c: r - c),
    ("dv_isi_cv", "DV ISI\nCV", "{:.3f}", lambda r, c: -(r - c) / 0.2),
)


def save_figure(runs, output):
    figure, axes = plt.subplots(1, 2, figsize=(14, 4.6))
    for axis, branch in zip(axes, OPERATING_POINTS):
        rows = [run["summary"] for run in runs if run["summary"]["branch"] == branch]
        control = next(r for r in rows if r["ablation"] == "control")
        values = np.full((len(rows), len(HEATMAP_METRICS)), np.nan)
        for i, row in enumerate(rows):
            for j, (key, _, fmt, scale) in enumerate(HEATMAP_METRICS):
                value = row[key]
                colour = scale(value, control[key]) if np.isfinite(value) else np.nan
                values[i, j] = np.clip(colour, -1, 1) if np.isfinite(colour) else np.nan
                text = fmt.format(value) if np.isfinite(value) else "n/a"
                dark = np.isfinite(values[i, j]) and abs(values[i, j]) > 0.6
                axis.text(
                    j, i, text, ha="center", va="center", fontsize=8,
                    color="white" if dark else "0.1",
                )
        cmap = plt.get_cmap("PuOr").copy()
        cmap.set_bad("0.8")
        axis.imshow(np.ma.masked_invalid(values), cmap=cmap, vmin=-1, vmax=1, aspect="auto")
        axis.set_xticks(range(len(HEATMAP_METRICS)), [m[1] for m in HEATMAP_METRICS], fontsize=7)
        axis.set_yticks(
            range(len(rows)),
            [f"{r['ablation']} ({r['regime'].replace('_', ' ')})" for r in rows],
            fontsize=8,
        )
        axis.set_title(f"{branch} {OPERATING_POINTS[branch]} pA", fontsize=10)
        axis.tick_params(length=0)
    figure.suptitle(
        "Class-level ablations (all cells of a class removed from chemical and "
        "electrical coupling)\nText = value; colour = deviation from control "
        "(orange = loss / slower / less regular, purple = gain; gray = undefined)",
        fontsize=9,
    )
    figure.tight_layout(rect=(0, 0, 1, 0.93))
    figure.savefig(output / "class_ablation_heatmap.png", dpi=180)
    plt.close(figure)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--duration-ms", type=float, default=30000.0)
    parser.add_argument("--sample-ms", type=float, default=5.0)
    parser.add_argument("--max-step-ms", type=float, default=5.0)
    parser.add_argument("--transient-fraction", type=float, default=0.5)
    parser.add_argument("--rtol", type=float, default=1e-3)
    parser.add_argument("--atol", type=float, default=1e-6)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    settings.reset_defaults()
    segment.configure()
    args.output.mkdir(parents=True, exist_ok=True)

    runs = []
    targets = [("control", ())] + class_targets()
    for branch, drive in OPERATING_POINTS.items():
        for label, ablated in targets:
            print(f"Running {branch} · {label} {ablated}...", flush=True)
            run = analyze_run(branch, drive, label, ablated, args)
            enrich(run, ablated)
            runs.append(run)
    add_control_changes(runs)
    write_results(runs, args.output, args)
    save_figure(runs, args.output)

    for run in runs:
        r = run["summary"]
        print(
            f"{r['branch']} {r['ablation']:7s} {r['regime']:32s} "
            f"f={r['reference_frequency_hz']:.3f}Hz ({r['frequency_change_percent']:+.1f}%) "
            f"phase={r['dv_phase_cycles']:.3f} "
            f"D={r['dorsal_mean_amplitude_mv']:.1f} V={r['ventral_mean_amplitude_mv']:.1f} "
            f"DV={r['dv_amplitude_mv']:.1f} "
            f"rec={r['active_nonablated_cells']}/{r['nonablated_cells']} "
            f"lock={r['locked_active_cells']} cv={r['dv_isi_cv']:.3f} "
            f"silent={r['silent_nonablated_cells']}"
        )
    print(f"Saved results to {args.output}")
    return runs


if __name__ == "__main__":
    main()
