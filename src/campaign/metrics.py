"""Campaign metrics from one post-transient simulation (time in ms, voltages in mV, phases in cycles).

Built on ``graded_metrics`` (fundamental phasors), with the same choices as the 10/5 mechanism-matrix
scripts so the numbers are comparable:

frequency_hz
    ``segment_phase_profile(t, dorsal)``: fundamental of the first usable dorsal muscle trace.
pa_cycles (P/A)
    Signed body phase span of the per-segment D-V signal (dorsal - ventral mean muscle V) at that
    frequency: lag of segment 5 behind segment 0 in cycles, steps wrapped to (-0.5, 0.5] and summed.
    + = head -> tail (segment 0 = head).  Equals the 10/5 ``span_cycles``.
linearity_r2
    R^2 of a straight-line fit of lag vs segment (``segment_phase_profile``).
phase_steps_cycles, unwrap_flag
    The five adjacent-segment steps; the flag is set if any |step| > 0.4 cycles (phase ambiguous).
ui (undulatory index)
    Normalized steps n_k = step_k / sum_k step_k (= step_k / P/A, so sum n_k = 1); UI = population
    s.d. (ddof = 0) of the n_k.  0 for a perfectly regular wave.  NaN if |P/A| < 1e-6.
dv_phase_per_segment, mean_abs_dv_phase_dev
    Folded D-V phase (0 in phase, 0.5 antiphase) of each segment's dorsal vs ventral fundamental;
    the mean over segments of |phi - 0.5|.
dv_fundamental_pp_mv, dv_peak_to_peak_mv
    Mean over segments of the D-V signal's fundamental peak-to-peak (2|X|) and of its max - min.
cycle_cv, n_cycles
    Peaks of segment 0's D-V signal (scipy find_peaks, prominence >= 0.5 x its peak-to-peak and
    >= 0.5 mV); CV = s.d./mean of the inter-peak intervals; n_cycles = number of peaks.
    CV NaN with fewer than 3 peaks.
classification
    'rhythm' if max neuron fundamental p-p >= 5 mV and dv_fundamental_pp_mv >= 5 mV (design note);
    otherwise 'latched' if any neuron's mean V is above the threshold T (tonic plateau), else 'silent'.
"""

import numpy as np
from scipy.signal import find_peaks

import graded_metrics as gm
import network
import settings
from wave_tools import muscle_traces

RHYTHM_PP_MV = 5.0
UNWRAP_LIMIT = 0.4
CYCLE_PROMINENCE_FRACTION = 0.5


def wave_metrics(time, dorsal, ventral, frequency_hz=None):
    """Metrics from per-segment dorsal and ventral muscle traces (segments x time, segment 0 = head)."""
    dorsal, ventral = np.atleast_2d(dorsal), np.atleast_2d(ventral)
    n = dorsal.shape[0]
    f = gm.segment_phase_profile(time, dorsal)["frequency_hz"] if frequency_hz is None else frequency_hz
    dv = dorsal - ventral
    nan_n = np.full(n, np.nan)
    out = {
        "frequency_hz": float(f), "pa_cycles": np.nan, "linearity_r2": np.nan, "ui": np.nan,
        "phase_steps_cycles": np.full(n - 1, np.nan), "unwrap_flag": False,
        "dv_phase_per_segment": nan_n, "mean_abs_dv_phase_dev": np.nan,
        "dv_fundamental_pp_mv": 0.0, "dv_peak_to_peak_mv": float(np.mean(np.ptp(dv, axis=1))),
    }
    out.update(cycle_metrics(time, dv[0]))
    if not np.isfinite(f):
        return out
    prof = gm.segment_phase_profile(time, dv, f)
    steps = np.diff(prof["lags_cycles"])
    phases = np.array([gm.dv_phase(time, dorsal[s], ventral[s], f)[0] for s in range(n)])
    out.update({
        "pa_cycles": prof["span_cycles"], "linearity_r2": prof["linearity_r2"],
        "phase_steps_cycles": steps, "ui": undulatory_index(steps),
        "unwrap_flag": bool(np.any(np.abs(steps) > UNWRAP_LIMIT)),
        "dv_phase_per_segment": phases,
        "mean_abs_dv_phase_dev": float(np.mean(np.abs(phases - 0.5))) if np.all(np.isfinite(phases)) else np.nan,
        "dv_fundamental_pp_mv": float(np.mean([gm.swing_metrics(time, x, f)["fundamental_pp_mv"] for x in dv])),
    })
    return out


def undulatory_index(steps):
    """Population s.d. of adjacent phase steps normalized by their sum (the total propagation)."""
    steps = np.asarray(steps, dtype=float)
    total = steps.sum()
    if not np.all(np.isfinite(steps)) or abs(total) < 1e-6:
        return np.nan
    return float(np.std(steps / total))


def cycle_metrics(time, trace):
    trace = np.asarray(trace, dtype=float)
    pp = float(np.ptp(trace))
    prom = max(CYCLE_PROMINENCE_FRACTION * pp, gm.MIN_PP_MV)
    peaks, _ = find_peaks(trace - trace.mean(), prominence=prom)
    intervals = np.diff(np.asarray(time)[peaks])
    cv = float(np.std(intervals) / np.mean(intervals)) if peaks.size >= 3 else np.nan
    return {"cycle_cv": cv, "n_cycles": int(peaks.size)}


def classify(time, neuron_voltage, dv_fundamental_pp_mv, threshold_mv=None):
    """('rhythm' | 'latched' | 'silent', details) from neuron traces and the D-V output."""
    neuron_voltage = np.atleast_2d(neuron_voltage)
    threshold_mv = settings.DEFAULTS["T"] if threshold_mv is None else threshold_mv
    nf = gm.reference_frequency(time, list(neuron_voltage))
    fund = [gm.swing_metrics(time, tr, nf)["fundamental_pp_mv"] for tr in neuron_voltage] if np.isfinite(nf) else [0.0]
    max_fund = float(np.max(fund))
    above = float(np.mean(neuron_voltage.mean(axis=1) > threshold_mv))
    if np.isfinite(nf) and max_fund >= RHYTHM_PP_MV and dv_fundamental_pp_mv >= RHYTHM_PP_MV:
        label = "rhythm"
    elif above > 0:
        label = "latched"
    else:
        label = "silent"
    return label, {"neuron_frequency_hz": float(nf), "max_neuron_fundamental_pp_mv": max_fund,
                   "fraction_neurons_mean_above_T": above}


def run_metrics(time, voltage):
    """All metrics from post-transient whole-network voltages (cells x time); time starts at 0."""
    _, _, dorsal, ventral = muscle_traces(voltage)
    out = wave_metrics(time, dorsal, ventral)
    label, details = classify(time, voltage[network.classes <= 7], out["dv_fundamental_pp_mv"])
    out.update(details)
    out["classification"] = label
    return out
