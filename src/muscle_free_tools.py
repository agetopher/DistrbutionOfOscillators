"""Simulation and readout helpers for models whose muscle cells have no recovery variable.

Both simulators start from the exact rest state and integrate the reduced ``[V, w]``
system with the recovery variable held at zero for the cells in ``recovery_free``.
"""

import numpy as np
from scipy.integrate import solve_ivp

import activation
import analysis
import network
import segment
import settings
from wave_tools import exact_rest_state


def _integrate(rhs, initial, duration_ms, sample_ms, max_step_ms, rtol, atol):
    time = np.arange(0.0, duration_ms + 0.5 * sample_ms, sample_ms)
    solution = solve_ivp(
        lambda _, state: rhs(state),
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
    return solution.t, solution.y


def simulate_segment(
    branch, drive, recovery_free, *, duration_ms, sample_ms, max_step_ms, rtol, atol,
    transient_fraction,
):
    """Return post-transient ``(time, voltage)`` for the 17-cell segment."""
    current = segment.drive_along(branch, drive)
    time, state = _integrate(
        lambda x: segment.rhs_vw(x, current, recovery_free_indices=recovery_free),
        segment.reduced_rest_state(),
        duration_ms, sample_ms, max_step_ms, rtol, atol,
    )
    cutoff = int(transient_fraction * time.size)
    return time[cutoff:] - time[cutoff], state[: segment.N_CELLS, cutoff:]


def simulate_network(
    branch, drive, recovery_free, *, duration_ms, sample_ms, max_step_ms, rtol, atol,
):
    """Return the full ``(time, voltage)`` record for the 102-cell network."""
    current = network.drive_vector(
        IAVA=drive if branch == "AVA" else 0.0,
        IAVB=drive if branch == "AVB" else 0.0,
    )
    time, state = _integrate(
        lambda x: network.rhs_vw(x, current, recovery_free_indices=recovery_free),
        exact_rest_state(),
        duration_ms, sample_ms, max_step_ms, rtol, atol,
    )
    return time, state[: network.N_CELLS]


def segment_summary(time, voltage):
    """Frequency, muscle swings, D-V phase, and oscillating-neuron count for a segment run."""
    dorsal = voltage[segment.CLASSES == 8].mean(axis=0)
    ventral = voltage[segment.CLASSES == 9].mean(axis=0)
    metric = analysis.oscillation_metric(time, dorsal, transient_frac=0.0)
    mean_isi = float(metric["mean_isi"]) if "mean_isi" in metric else np.nan
    neurons = voltage[segment.CLASSES <= 7]
    return {
        "frequency_hz": 1000.0 / mean_isi if np.isfinite(mean_isi) and mean_isi > 0 else np.nan,
        "dorsal_swing_mv": float(np.ptp(dorsal)),
        "ventral_swing_mv": float(np.ptp(ventral)),
        "dv_phase": float(
            analysis.phase_difference(time, dorsal, ventral, transient_frac=0.0, prominence=10.0)
        ),
        "oscillating_neurons": int(np.sum(np.ptp(neurons, axis=1) >= 5.0)),
    }


def configure_run(model, g_gap, tau_w=None):
    """Reset shared settings for ``model`` ('segment' or 'network') and apply the sweep
    overrides. Safe inside worker processes; only one model may be configured per process
    because both set ``settings.numCells``."""
    settings.reset_defaults()
    {"segment": segment, "network": network}[model].configure()
    settings.G_gap = float(g_gap)
    if tau_w is not None:
        settings.tau_w = float(tau_w)


def draw_segment_stack(axis, time, voltage, recovery_free, window_ms, show_labels):
    keep = time <= window_ms
    seconds = time[keep] / 1000.0
    indices = activation.ordered_neuron_indices(segment.CLASSES, include_muscles=True)
    labels = activation.neuron_labels(segment.CLASSES, indices)
    spacing = 70.0
    bases = (len(indices) - 1 - np.arange(len(indices))) * spacing
    for cell, base in zip(indices, bases):
        free = cell in recovery_free
        axis.plot(
            seconds,
            base + voltage[cell, keep] - settings.L,
            color=activation.CLASS_COLORS[int(segment.CLASSES[cell])],
            lw=1.1 if free else 0.8,
        )
        axis.axhline(base + settings.T - settings.L, color="0.5", ls=":", lw=0.6, zorder=0)
    if show_labels:
        axis.set_yticks(
            bases,
            [f"{l} (no w)" if c in recovery_free else l for c, l in zip(indices, labels)],
            fontsize=7,
        )
    else:
        axis.set_yticks([])
    axis.set_ylim(-25.0, bases[0] + 65.0)
    axis.set_xlim(seconds[0], seconds[-1])
    axis.grid(axis="x", alpha=0.18)
