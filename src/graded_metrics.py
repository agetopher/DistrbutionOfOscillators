"""Metrics for graded (non-switch-like) muscle voltages.

The original muscle readouts assume large switch-like swings: frequency from
dorsal-muscle peak-to-peak intervals (prominence 10 mV), D-V phase from peak
timing, a -45 mV activation threshold, and "recruited" = swing >= 5 mV.  Passive
(leak-only) muscles are low-pass filtered copies of their synaptic input, swing
only ~10-20 mV and never reach -45 mV, so those readouts are unreliable.  This
module provides the replacements.  All are built on the *fundamental phasor* of a
trace, so one function serves frequency, phase, amplitude and cycle position.

Primary readout: the D-V signal
-------------------------------
Muscle activation is read from the dorsal-minus-ventral signal
``dv = mean(dorsal muscle V) - mean(ventral muscle V)`` (``analysis.dorsoventral_activity``),
the bending drive.  Its fundamental swing grows with both side amplitudes *and* with
alternation (antiphase sides add, in-phase sides cancel), so one number scores
locomotor output.  The activation ratio, cycle-position lags and the whole-network
wave are taken from it.  Frequency is NOT: it comes from the per-side traces
(dorsal, then ventral), and the D-V signal is evaluated at that frequency.  When
alternation is lost the sides nearly cancel in D-V and its spectral peak jumps to
a harmonic (class-ablation AVB VD read 1.56 Hz for a 0.78 Hz rhythm).  Per-side dorsal/ventral values are kept
as secondary columns to say *why* the D-V signal changed (one side collapsed vs
lost alternation).

Note (campaign): ``src/campaign`` does NOT use the per-side frequency rule above.  Its default frequency is the
fundamental of the D-V signal of the segment with the largest D-V swing, after linear detrending (the per-side
fundamental is kept as ``side_frequency_hz`` and used only to flag a harmonic); the 10/5 dorsal rule is
available as ``ScoreConfig(frequency_rule="legacy")``.

Definitions (t in ms, voltages in mV, frequencies in Hz, phases in cycles)
--------------------------------------------------------------------------
fundamental phasor
    For a trace x(t) and frequency f, ``X = 2 sum_k w_k (x_k - mean) exp(-i 2 pi f t_k) / sum_k w_k``
    with a Hann window w.  Then x ~ |X| cos(2 pi f t + arg X).
frequency (``fundamental_frequency``)
    Frequency in [f_min, f_max] that maximizes |X| (zero-padded FFT peak refined by
    a bounded scalar search).  NaN when the trace is flat (|2X| < min_pp_mv).
swing
    ``peak_to_peak`` = max - min (comparable with the old swing) and
    ``fundamental_pp`` = 2|X| = 2 * fundamental amplitude, the peak-to-peak of the
    sinusoid at the fundamental.  ``fundamental_fraction`` = (|X|^2/2)/var(x) is
    the fraction of the variance carried by the fundamental (1 = pure sinusoid,
    small = spiky or multi-peaked waveform).
D-V phase (``dv_phase``)
    Phase difference of the dorsal and ventral fundamentals at a common frequency,
    folded to [0, 0.5] (0 = in phase, 0.5 = antiphase; same convention as
    ``analysis.phase_difference``).  Also returns the signed value in (-0.5, 0.5].
    NaN if either fundamental is below min_pp_mv.
cycle position (``cell_phase_lags``)
    Lag of a cell's fundamental behind a reference's (the D-V signal), in cycles
    [0, 1): the graded replacement for threshold-crossing activation order.
graded activation (``activation_ratio``)
    ``fundamental_pp(cell) / fundamental_pp(control cell)``.  A cell counts as
    active when the ratio >= ``ACTIVE_FRACTION`` (0.25) and its absolute
    ``fundamental_pp`` >= ``MIN_PP_MV``.  ``recruitment_index`` is the mean of
    min(ratio, 1) over cells: a continuous version of "fraction recruited".
wave lags (``segment_phase_profile``)
    Phase of each segment's fundamental relative to segment 0, unwrapped along
    the body (adjacent differences wrapped to (-0.5, 0.5]), returned in cycles
    and ms; positive = later than segment 0 = anterior-to-posterior travel.
    Linearity R^2 and slope come from a straight-line fit across segments.

Alternatives that were not chosen: frequency from neuron peak intervals (also
provided as ``neuron_frequency``; identical by construction because neurons do
not receive muscle input), and phase from the cross-correlation lag (equivalent
for near-sinusoidal traces, ambiguous for multi-peaked ones).
"""

import numpy as np
from scipy.optimize import minimize_scalar

ACTIVE_FRACTION = 0.25  # of control fundamental_pp for a cell to count as active
MIN_PP_MV = 0.5  # absolute floor on fundamental_pp; below this a trace is "flat"
F_MIN_HZ = 0.2
F_MAX_HZ = 3.0


def _uniform_dt(time):
    time = np.asarray(time, dtype=float)
    if time.ndim != 1 or time.size < 8:
        raise ValueError("time must be a one-dimensional array with >= 8 samples")
    dt = np.diff(time)
    if np.any(dt <= 0):
        raise ValueError("time must be strictly increasing")
    return time


def phasor(time, trace, frequency_hz):
    """Complex fundamental amplitude X such that x ~ |X| cos(2 pi f t + arg X) (t in ms)."""
    time = _uniform_dt(time)
    trace = np.asarray(trace, dtype=float)
    window = np.hanning(trace.size)
    centered = trace - np.average(trace, weights=window)
    kernel = np.exp(-2j * np.pi * frequency_hz * time / 1000.0)
    return 2.0 * np.sum(window * centered * kernel) / np.sum(window)


def fundamental_frequency(time, trace, f_min=F_MIN_HZ, f_max=F_MAX_HZ, min_pp_mv=MIN_PP_MV):
    """Dominant frequency (Hz) in [f_min, f_max]; NaN for a flat trace."""
    time = _uniform_dt(time)
    trace = np.asarray(trace, dtype=float)
    dt_ms = float(np.median(np.diff(time)))
    n = trace.size
    window = np.hanning(n)
    centered = (trace - np.average(trace, weights=window)) * window
    n_fft = int(2 ** np.ceil(np.log2(8 * n)))
    spectrum = np.abs(np.fft.rfft(centered, n_fft))
    freqs = np.fft.rfftfreq(n_fft, d=dt_ms / 1000.0)
    band = (freqs >= f_min) & (freqs <= f_max)
    if not band.any():
        return np.nan
    f0 = freqs[band][np.argmax(spectrum[band])]
    step = 1.0 / (n * dt_ms / 1000.0)  # raw bin width
    lo, hi = max(f_min, f0 - step), min(f_max, f0 + step)
    result = minimize_scalar(
        lambda f: -abs(phasor(time, trace, f)),
        bounds=(lo, hi),
        method="bounded",
        options={"xatol": 1e-5},
    )
    f = float(result.x)
    return f if 2.0 * abs(phasor(time, trace, f)) >= min_pp_mv else np.nan


def swing_metrics(time, trace, frequency_hz):
    """Peak-to-peak, fundamental peak-to-peak, fundamental variance fraction."""
    trace = np.asarray(trace, dtype=float)
    pp = float(np.ptp(trace))
    if not np.isfinite(frequency_hz):
        return {"peak_to_peak_mv": pp, "fundamental_pp_mv": 0.0, "fundamental_fraction": np.nan}
    amp = abs(phasor(time, trace, frequency_hz))
    window = np.hanning(trace.size)
    var = np.average((trace - np.average(trace, weights=window)) ** 2, weights=window)
    return {
        "peak_to_peak_mv": pp,
        "fundamental_pp_mv": float(2.0 * amp),
        "fundamental_fraction": float(0.5 * amp**2 / var) if var > 0 else np.nan,
    }


def reference_frequency(time, signals, min_pp_mv=MIN_PP_MV, f_min=F_MIN_HZ):
    """Frequency from the first signal (e.g. dorsal, then ventral) with a usable rhythm."""
    for signal in signals:
        f = fundamental_frequency(time, signal, f_min=f_min, min_pp_mv=min_pp_mv)
        if np.isfinite(f):
            return f
    return np.nan


def neuron_frequency(time, neuron_voltage, min_pp_mv=5.0):
    """Median fundamental frequency over neurons that swing >= ``min_pp_mv``."""
    freqs = [
        fundamental_frequency(time, trace, min_pp_mv=min_pp_mv)
        for trace in np.atleast_2d(neuron_voltage)
        if np.ptp(trace) >= min_pp_mv
    ]
    freqs = [f for f in freqs if np.isfinite(f)]
    return float(np.median(freqs)) if freqs else np.nan


def dv_phase(time, dorsal, ventral, frequency_hz, min_pp_mv=MIN_PP_MV):
    """(folded, signed) D-V phase at ``frequency_hz``; (NaN, NaN) if either side is flat."""
    if not np.isfinite(frequency_hz):
        return np.nan, np.nan
    d, v = phasor(time, dorsal, frequency_hz), phasor(time, ventral, frequency_hz)
    if 2.0 * abs(d) < min_pp_mv or 2.0 * abs(v) < min_pp_mv:
        return np.nan, np.nan
    signed = float(np.angle(d * np.conj(v)) / (2.0 * np.pi))  # (-0.5, 0.5]
    return abs(signed), signed


def cell_phase_lags(time, voltage, frequency_hz, reference_trace, cells=None, min_pp_mv=MIN_PP_MV):
    """Lag (cycles, [0,1)) of each cell's fundamental behind ``reference_trace``'s; NaN if flat."""
    voltage = np.atleast_2d(voltage)
    cells = range(voltage.shape[0]) if cells is None else cells
    ref = phasor(time, reference_trace, frequency_hz)
    lags = {}
    for cell in cells:
        x = phasor(time, voltage[cell], frequency_hz)
        lags[cell] = (
            float((np.angle(ref * np.conj(x)) / (2.0 * np.pi)) % 1.0)
            if 2.0 * abs(x) >= min_pp_mv
            else np.nan
        )
    return lags


def activation_ratio(fundamental_pp, control_fundamental_pp):
    """Graded activation: cell fundamental swing as a fraction of the control swing."""
    return float(fundamental_pp / control_fundamental_pp) if control_fundamental_pp > 0 else np.nan


def is_active(fundamental_pp, control_fundamental_pp, fraction=ACTIVE_FRACTION, min_pp_mv=MIN_PP_MV):
    ratio = activation_ratio(fundamental_pp, control_fundamental_pp)
    return bool(np.isfinite(ratio) and ratio >= fraction and fundamental_pp >= min_pp_mv)


def recruitment_index(ratios):
    """Mean of min(ratio, 1): continuous fraction of the control output that is recruited."""
    ratios = np.asarray(ratios, dtype=float)
    return float(np.mean(np.minimum(ratios[np.isfinite(ratios)], 1.0))) if np.isfinite(ratios).any() else np.nan


def segment_phase_profile(time, traces, frequency_hz=None, min_pp_mv=MIN_PP_MV):
    """Phase profile of ``traces`` (segments x time) relative to segment 0.

    Returns a dict with frequency_hz, period_ms, lags_cycles, lags_ms,
    span_cycles (last minus first), slope_ms_per_segment, linearity_r2 and
    direction ('anterior-to-posterior', 'posterior-to-anterior', 'synchronous',
    or 'undefined').
    """
    traces = np.atleast_2d(traces)
    n = traces.shape[0]
    if frequency_hz is None:
        frequency_hz = reference_frequency(time, list(traces))
    nan = np.full(n, np.nan)
    empty = {
        "frequency_hz": np.nan, "period_ms": np.nan, "lags_cycles": nan, "lags_ms": nan,
        "span_cycles": np.nan, "slope_ms_per_segment": np.nan, "linearity_r2": np.nan,
        "direction": "undefined",
    }
    if not np.isfinite(frequency_hz):
        return empty
    ph = np.array([phasor(time, tr, frequency_hz) for tr in traces])
    if np.any(2.0 * np.abs(ph) < min_pp_mv):
        return {**empty, "frequency_hz": frequency_hz, "period_ms": 1000.0 / frequency_hz}
    steps = np.angle(ph[:-1] * np.conj(ph[1:])) / (2.0 * np.pi)  # (-.5,.5]; >0 = next is later
    lags_cycles = np.concatenate([[0.0], np.cumsum(steps)])
    period = 1000.0 / frequency_hz
    lags_ms = lags_cycles * period
    x = np.arange(n)
    slope, intercept = np.polyfit(x, lags_ms, 1)
    total = np.sum((lags_ms - lags_ms.mean()) ** 2)
    r2 = 1.0 - np.sum((lags_ms - (slope * x + intercept)) ** 2) / total if total > 0 else 1.0
    span = float(lags_cycles[-1])
    direction = (
        "anterior-to-posterior" if span > 0 else "posterior-to-anterior" if span < 0 else "synchronous"
    )
    return {
        "frequency_hz": float(frequency_hz), "period_ms": float(period),
        "lags_cycles": lags_cycles, "lags_ms": lags_ms, "span_cycles": span,
        "slope_ms_per_segment": float(slope), "linearity_r2": float(r2), "direction": direction,
    }


def graded_segment_summary(time, voltage, classes, control=None):
    """One-call summary of a 17-cell (or any) segment run using the graded metrics.

    ``voltage`` is (cells, time), post-transient; ``classes`` gives class codes
    (8 dorsal, 9 ventral, <=7 neurons).  ``control`` is an optional summary from an
    earlier call, used for activation ratios and recruitment.
    """
    classes = np.asarray(classes)
    dorsal = voltage[classes == 8].mean(axis=0)
    ventral = voltage[classes == 9].mean(axis=0)
    dv = dorsal - ventral
    f = reference_frequency(time, [dorsal, ventral])  # not dv: see module docstring
    f_neuron = neuron_frequency(time, voltage[classes <= 7])
    s, d, v = swing_metrics(time, dv, f), swing_metrics(time, dorsal, f), swing_metrics(time, ventral, f)
    phase, signed = dv_phase(time, dorsal, ventral, f)
    muscles = np.flatnonzero(classes >= 8)
    cell_pp = {int(c): swing_metrics(time, voltage[c], f)["fundamental_pp_mv"] for c in muscles}
    summary = {
        "frequency_hz": f,
        "neuron_frequency_hz": f_neuron,
        "dv_phase_cycles": phase,
        "dv_phase_signed_cycles": signed,
        "dv_swing_mv": s["peak_to_peak_mv"],
        "dv_fundamental_pp_mv": s["fundamental_pp_mv"],
        "dv_fundamental_fraction": s["fundamental_fraction"],
        "dorsal_swing_mv": d["peak_to_peak_mv"],
        "ventral_swing_mv": v["peak_to_peak_mv"],
        "dorsal_fundamental_pp_mv": d["fundamental_pp_mv"],
        "ventral_fundamental_pp_mv": v["fundamental_pp_mv"],
        "dorsal_fundamental_fraction": d["fundamental_fraction"],
        "ventral_fundamental_fraction": v["fundamental_fraction"],
        "muscle_fundamental_pp": cell_pp,
    }
    if control is not None:
        ratios = {c: activation_ratio(pp, control["muscle_fundamental_pp"][c]) for c, pp in cell_pp.items()}
        summary["dv_activation_ratio"] = activation_ratio(s["fundamental_pp_mv"], control["dv_fundamental_pp_mv"])
        summary["muscle_activation_ratio"] = ratios
        summary["active_muscles"] = int(
            sum(is_active(pp, control["muscle_fundamental_pp"][c]) for c, pp in cell_pp.items())
        )
        summary["muscle_recruitment_index"] = recruitment_index(list(ratios.values()))
    return summary
