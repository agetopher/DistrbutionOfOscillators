"""Shared simulation and metrics for single-segment ablation experiments."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.signal import find_peaks

import activation
import analysis
import frequency_locking
import segment


def simulate(branch, drive, ablated, duration_ms, sample_ms, max_step_ms, rtol, atol):
    current = segment.drive_along(branch, drive)
    initial = segment.reduced_rest_state()
    time = np.arange(0.0, duration_ms + 0.5 * sample_ms, sample_ms)
    solution = solve_ivp(
        lambda _, state: segment.rhs_vw(
            state,
            current,
            ablated_indices=ablated,
        ),
        (0.0, duration_ms),
        initial,
        method="BDF",
        t_eval=time,
        max_step=max_step_ms,
        rtol=rtol,
        atol=atol,
    )
    if not solution.success:
        raise RuntimeError(solution.message)
    return solution.t, solution.y[: segment.N_CELLS]


def peak_frequency(time, trace, prominence=10.0):
    peaks, _ = find_peaks(trace, prominence=prominence)
    if peaks.size < 2:
        return np.nan
    return float(1000.0 / np.mean(np.diff(time[peaks])))


def analyze_run(branch, drive, ablation_label, ablated, args):
    time, voltage = simulate(
        branch,
        drive,
        ablated,
        args.duration_ms,
        args.sample_ms,
        args.max_step_ms,
        args.rtol,
        args.atol,
    )
    cutoff = int(args.transient_fraction * time.size)
    time = time[cutoff:] - time[cutoff]
    voltage = voltage[:, cutoff:]

    dorsal = voltage[segment.CLASSES == 8].mean(axis=0)
    ventral = voltage[segment.CLASSES == 9].mean(axis=0)
    reference = dorsal
    dv_activity = dorsal - ventral
    try:
        reference_peaks, reference_period = frequency_locking.reference_peak_times(
            time,
            reference,
            prominence=10.0,
        )
    except ValueError:
        reference_peaks = None
        reference_period = np.nan
    ablated_set = set(ablated)
    cell_rows = []
    for cell in activation.ordered_neuron_indices(
        segment.CLASSES,
        include_muscles=True,
    ):
        label = activation.neuron_labels(segment.CLASSES, [cell])[0]
        if cell in ablated_set:
            metrics = {
                "active": False,
                "locked_1_to_1": False,
                "amplitude_mv": 0.0,
                "frequency_hz": np.nan,
                "peaks_per_cycle": 0.0,
            }
            status = "ablated"
        elif reference_peaks is not None:
            full_metrics = frequency_locking.cell_locking_metrics(
                time,
                voltage[cell],
                reference_peaks,
            )
            metrics = {
                key: full_metrics[key]
                for key in (
                    "active",
                    "locked_1_to_1",
                    "amplitude_mv",
                    "frequency_hz",
                    "peaks_per_cycle",
                )
            }
            status = "active" if metrics["active"] else "silent"
        else:
            amplitude = float(np.ptp(voltage[cell]))
            active = amplitude >= 5.0
            metrics = {
                "active": active,
                "locked_1_to_1": False,
                "amplitude_mv": amplitude,
                "frequency_hz": peak_frequency(time, voltage[cell]),
                "peaks_per_cycle": np.nan,
            }
            status = "active_unlocked" if active else "silent"
        cell_rows.append(
            {
                "branch": branch,
                "drive_pA": drive,
                "ablation": ablation_label,
                "cell_index": int(cell),
                "cell_label": label,
                "status": status,
                **metrics,
            }
        )

    active_rows = [row for row in cell_rows if row["status"] == "active"]
    dv_phase = analysis.phase_difference(
        time,
        dorsal,
        ventral,
        transient_frac=0.0,
        prominence=10.0,
    )
    summary = {
        "branch": branch,
        "drive_pA": drive,
        "ablation": ablation_label,
        "ablated_indices": list(ablated),
        "reference_frequency_hz": 1000.0 / reference_period,
        "frequency_reference": "mean dorsal muscle voltage",
        "dv_amplitude_mv": float(np.ptp(dv_activity)),
        "dorsal_mean_amplitude_mv": float(np.ptp(dorsal)),
        "ventral_mean_amplitude_mv": float(np.ptp(ventral)),
        "dv_phase_cycles": float(dv_phase),
        "active_nonablated_cells": sum(
            row["status"] in ("active", "active_unlocked") for row in cell_rows
        ),
        "locked_active_cells": sum(
            row["locked_1_to_1"]
            for row in cell_rows
            if row["status"] in ("active", "active_unlocked")
        ),
        "silent_nonablated_cells": [
            row["cell_label"] for row in cell_rows if row["status"] == "silent"
        ],
    }
    return {
        "summary": summary,
        "cells": cell_rows,
        "time": time,
        "dorsal": dorsal,
        "ventral": ventral,
        "reference": reference,
        "dv_activity": dv_activity,
        "voltage": voltage,
    }
