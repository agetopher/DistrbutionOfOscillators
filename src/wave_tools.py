"""Shared whole-network muscle-wave measurements (phase profiles and summaries)."""

import numpy as np
from scipy.signal import find_peaks

import network
import settings


SEGMENT_SIZE = 17


N_SEGMENTS = 6


def exact_rest_state():
    """Return [V,w] with every cell exactly at the scalar rest state."""
    return np.concatenate(
        [np.full(network.N_CELLS, settings.L), np.zeros(network.N_CELLS)]
    )


def muscle_traces(voltage):
    segment = np.arange(network.N_CELLS) // SEGMENT_SIZE
    dorsal_indices = np.where(network.classes == 8)[0]
    ventral_indices = np.where(network.classes == 9)[0]
    dorsal = np.array(
        [voltage[dorsal_indices[segment[dorsal_indices] == k]].mean(axis=0)
         for k in range(N_SEGMENTS)]
    )
    ventral = np.array(
        [voltage[ventral_indices[segment[ventral_indices] == k]].mean(axis=0)
         for k in range(N_SEGMENTS)]
    )
    return dorsal_indices, ventral_indices, dorsal, ventral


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


def summarize(branch, ablation, time, voltage, ablated, args, drive_pA):
    keep = time >= args.transient_fraction * args.duration_ms
    steady_time = time[keep]
    steady_voltage = voltage[:, keep]
    dorsal_indices, ventral_indices, dorsal, ventral = muscle_traces(steady_voltage)
    lags, period_ms = phase_profile(steady_time, dorsal, args.sample_ms)
    valid = np.isfinite(lags)
    if valid.sum() >= 2:
        fit = np.polyfit(np.arange(N_SEGMENTS)[valid], lags[valid], 1)
        fitted = np.polyval(fit, np.arange(N_SEGMENTS)[valid])
        residual = np.sum((lags[valid] - fitted) ** 2)
        total = np.sum((lags[valid] - np.mean(lags[valid])) ** 2)
        phase_linearity_r2 = 1.0 - residual / total if total > 0 else 1.0
        lag_per_segment_ms = float(fit[0])
    else:
        phase_linearity_r2 = np.nan
        lag_per_segment_ms = np.nan
    dv = dorsal - ventral
    summary = {
        "branch": branch,
        "drive_pA": drive_pA,
        "ablation": ablation,
        "ablated_global_indices": ablated.tolist(),
        "frequency_hz": float(1000.0 / period_ms) if np.isfinite(period_ms) else np.nan,
        "period_ms": period_ms,
        "segment_0_to_5_lag_ms": float(lags[-1]),
        "body_phase_span_cycles": float(lags[-1] / period_ms),
        "lag_per_segment_ms": lag_per_segment_ms,
        "phase_linearity_r2": float(phase_linearity_r2),
        "mean_dv_amplitude_mv": float(np.mean(np.ptp(dv, axis=1))),
        "mean_dorsal_amplitude_mv": float(np.mean(np.ptp(dorsal, axis=1))),
        "mean_ventral_amplitude_mv": float(np.mean(np.ptp(ventral, axis=1))),
        "wave_direction": (
            "anterior-to-posterior" if lags[-1] > 0
            else "posterior-to-anterior" if lags[-1] < 0
            else "synchronous"
        ),
    }
    return {
        "summary": summary,
        "time": steady_time,
        "voltage": steady_voltage,
        "dorsal_indices": dorsal_indices,
        "ventral_indices": ventral_indices,
        "dorsal": dorsal,
        "ventral": ventral,
        "dv": dv,
        "lags": lags,
    }
