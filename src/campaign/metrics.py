"""Campaign metrics from one post-transient simulation (time in ms, voltages in mV, phases in cycles).

Built on ``graded_metrics`` (fundamental phasors), with the same choices as the 10/5 mechanism-matrix
scripts so the numbers are comparable:

frequency_hz, frequency_segment
    Default rule ('dv'): fundamental of the D-V signal of the segment with the largest D-V fundamental swing
    (each segment's own peak in [f_min_hz, 3 Hz]); that segment is ``frequency_segment``.  Traces are
    detrended first (``detrend``).  Legacy rule (``ScoreConfig.frequency_rule == 'legacy'``, the 10/5 scripts):
    fundamental of the first usable dorsal muscle trace.
side_frequency_hz
    Fundamental of the first usable dorsal (then ventral) muscle trace; a check only.
harmonic_flag
    |frequency_hz / side_frequency_hz - 2| <= harmonic_tolerance: alternation lost, D-V shows the
    second harmonic (backup check).  too_few_cycles: frequency_hz * analysis_s < min_cycles (slow drift or a
    frequency too low to measure; not a rhythm).
alternation_flag, alternation_lost_fraction
    Fraction of segments with |folded D-V phase - 0.5| > alternation_threshold (a segment whose dorsal or
    ventral fundamental is flat counts as lost); flag if the fraction > alternation_fraction.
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
    Default: 'rhythm' if frequency_hz is finite, >= f_min_hz, not too_few_cycles and dv_fundamental_pp_mv >= rhythm_pp_mv;
    otherwise 'latched' if any neuron's mean V is above the threshold T (tonic plateau), else 'silent'.
    Legacy rule: 'rhythm' needs also a neuron fundamental p-p >= 5 mV at the neuron reference frequency.
ui, ui_raw, ui_gated_out
    ``ui_raw`` is always the computed UI.  ``ui`` is NaN (``ui_gated_out`` True) when the command's gate fails:
    ui_gate 'in_band' = P/A inside the command's band, 'abs_pa_floor' = |P/A| >= ui_pa_floor; 'always',
    'max_outside' and 'off' never gate the stored value (their effect is in the objective, see score.py).
"""

import numpy as np
from scipy import signal
from scipy.signal import find_peaks

import graded_metrics as gm
import network
import settings
from wave_tools import muscle_traces

from .config import ScoreConfig

RHYTHM_PP_MV = 5.0
UNWRAP_LIMIT = 0.4
CYCLE_PROMINENCE_FRACTION = 0.5


def band_distance(x, band):
    lo, hi = band
    return float(max(lo - x, 0.0, x - hi))


def ui_gate_open(pa, command, config):
    """True if UI should be computed for this P/A under ``config.ui_gate`` (see module doc)."""
    if config.ui_gate in ("always", "max_outside", "off"):
        return True
    if not np.isfinite(pa):
        return False
    if config.ui_gate == "abs_pa_floor":
        return abs(pa) >= config.ui_pa_floor
    if command is None:
        raise ValueError("ui_gate='in_band' needs the command")
    return band_distance(pa, config.pa_bands[command]) == 0.0


def detrended(x, config):
    """Traces (..., time) with the linear trend removed per trace if ``config.detrend == 'linear'``."""
    x = np.asarray(x, dtype=float)
    return signal.detrend(x, axis=-1, type="linear") if config.detrend == "linear" else x


def wave_metrics(time, dorsal, ventral, config=None, command=None, frequency_hz=None):
    """Metrics from per-segment dorsal and ventral muscle traces (segments x time, segment 0 = head).

    ``command`` is only needed for ``ui_gate='in_band'``; with ``command=None`` and that gate, UI is
    left ungated.
    """
    config = ScoreConfig() if config is None else config
    dorsal, ventral = detrended(np.atleast_2d(dorsal), config), detrended(np.atleast_2d(ventral), config)
    n = dorsal.shape[0]
    dv = dorsal - ventral
    seg = 0
    if frequency_hz is not None:
        f = frequency_hz
    elif config.frequency_rule == "legacy":
        f = gm.reference_frequency(time, list(dorsal), f_min=config.f_min_hz)
    else:
        f, seg = dominant_dv_frequency(time, dv, config.f_min_hz)
    order = [dorsal[seg], ventral[seg]] + [x for s in range(n) if s != seg for x in (dorsal[s], ventral[s])]
    side = gm.reference_frequency(time, order, f_min=config.f_min_hz)
    window_s = (float(time[-1]) - float(time[0])) / 1000.0
    nan_n = np.full(n, np.nan)
    out = {
        "frequency_hz": float(f), "frequency_segment": float(seg) if np.isfinite(f) else np.nan,
        "side_frequency_hz": float(side), "pa_cycles": np.nan,
        "linearity_r2": np.nan, "ui": np.nan, "ui_raw": np.nan, "ui_gated_out": False,
        "phase_steps_cycles": np.full(n - 1, np.nan), "unwrap_flag": False,
        "dv_phase_per_segment": nan_n, "mean_abs_dv_phase_dev": np.nan,
        "alternation_lost_fraction": np.nan, "alternation_flag": False,
        "dv_fundamental_pp_mv": 0.0, "dv_peak_to_peak_mv": float(np.mean(np.ptp(dv, axis=1))),
        "harmonic_flag": bool(np.isfinite(f) and np.isfinite(side)
                              and abs(f / side - 2.0) <= config.harmonic_tolerance),
        "too_few_cycles": bool(np.isfinite(f) and f * window_s < config.min_cycles),
    }
    out.update(cycle_metrics(time, dv[seg]))
    if not np.isfinite(f):
        return out
    prof = gm.segment_phase_profile(time, dv, f)
    steps = np.diff(prof["lags_cycles"])
    phases = np.array([gm.dv_phase(time, dorsal[s], ventral[s], f)[0] for s in range(n)])
    lost = ~(np.abs(phases - 0.5) <= config.alternation_threshold)  # NaN phase (a flat side) counts as lost
    ui = undulatory_index(steps)
    gated_out = not ui_gate_open(prof["span_cycles"], command, config) if (
        command is not None or config.ui_gate != "in_band") else False
    out.update({
        "pa_cycles": prof["span_cycles"], "linearity_r2": prof["linearity_r2"],
        "phase_steps_cycles": steps, "ui": np.nan if gated_out else ui, "ui_raw": ui, "ui_gated_out": bool(gated_out),
        "unwrap_flag": bool(np.any(np.abs(steps) > config.unwrap_limit)),
        "dv_phase_per_segment": phases,
        "mean_abs_dv_phase_dev": float(np.mean(np.abs(phases - 0.5))) if np.all(np.isfinite(phases)) else np.nan,
        "alternation_lost_fraction": float(np.mean(lost)),
        "alternation_flag": bool(np.mean(lost) > config.alternation_fraction),
        "dv_fundamental_pp_mv": float(np.mean([gm.swing_metrics(time, x, f)["fundamental_pp_mv"] for x in dv])),
    })
    return out


def dominant_dv_frequency(time, dv, f_min):
    """(frequency, segment) of the segment with the largest D-V fundamental swing; (NaN, 0) if none is usable."""
    best, best_f, best_s = 0.0, np.nan, 0
    for s, trace in enumerate(dv):
        f = gm.fundamental_frequency(time, trace, f_min=f_min)
        if np.isfinite(f):
            amp = gm.swing_metrics(time, trace, f)["fundamental_pp_mv"]
            if amp > best:
                best, best_f, best_s = amp, f, s
    return best_f, best_s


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


def classify(time, neuron_voltage, dv_fundamental_pp_mv, threshold_mv=None, rhythm_pp_mv=RHYTHM_PP_MV,
             f_min_hz=gm.F_MIN_HZ):
    """Legacy 10/5 label ('rhythm' | 'latched' | 'silent', details) from neuron traces and the D-V output."""
    neuron_voltage = np.atleast_2d(neuron_voltage)
    threshold_mv = settings.DEFAULTS["T"] if threshold_mv is None else threshold_mv
    nf = gm.reference_frequency(time, list(neuron_voltage), f_min=f_min_hz)
    fund = [gm.swing_metrics(time, tr, nf)["fundamental_pp_mv"] for tr in neuron_voltage] if np.isfinite(nf) else [0.0]
    max_fund = float(np.max(fund))
    above = float(np.mean(neuron_voltage.mean(axis=1) > threshold_mv))
    if np.isfinite(nf) and max_fund >= rhythm_pp_mv and dv_fundamental_pp_mv >= rhythm_pp_mv:
        label = "rhythm"
    elif above > 0:
        label = "latched"
    else:
        label = "silent"
    return label, {"neuron_frequency_hz": float(nf), "max_neuron_fundamental_pp_mv": max_fund,
                   "fraction_neurons_mean_above_T": above}


def classify_dv(neuron_voltage, frequency_hz, dv_fundamental_pp_mv, config, threshold_mv=None, too_few_cycles=False):
    """Default label: rhythm = D-V swing >= rhythm_pp_mv at frequency_hz >= f_min_hz, with enough cycles."""
    threshold_mv = settings.DEFAULTS["T"] if threshold_mv is None else threshold_mv
    if (np.isfinite(frequency_hz) and frequency_hz >= config.f_min_hz and not too_few_cycles
            and dv_fundamental_pp_mv >= config.rhythm_pp_mv):
        return "rhythm"
    above = float(np.mean(np.atleast_2d(neuron_voltage).mean(axis=1) > threshold_mv))
    return "latched" if above > 0 else "silent"


def run_metrics(time, voltage, config=None, command=None):
    """All metrics from post-transient whole-network voltages (cells x time); time starts at 0."""
    config = ScoreConfig() if config is None else config
    _, _, dorsal, ventral = muscle_traces(voltage)
    out = wave_metrics(time, dorsal, ventral, config=config, command=command)
    neurons = voltage[network.classes <= 7]
    if config.frequency_rule == "legacy":
        label, details = classify(time, neurons, out["dv_fundamental_pp_mv"], rhythm_pp_mv=config.rhythm_pp_mv,
                                  f_min_hz=config.f_min_hz)
        out.update(details)
    else:
        label = classify_dv(neurons, out["frequency_hz"], out["dv_fundamental_pp_mv"], config,
                            too_few_cycles=out["too_few_cycles"])
    out["classification"] = label
    return out
