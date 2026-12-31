"""Campaign metrics from one post-transient simulation, and ``ScoreConfig`` (every scoring choice, hashed into each row).

Units: time in ms, voltages in mV, frequencies in Hz, phases in cycles.  Segment 0 = head.  D-V signal of a segment =
(sum of its dorsal muscle voltages) - (sum of its ventral muscle voltages).

Fundamental phasor of a trace x(t) at frequency f:  X = 2 sum_k w_k (x_k - mean_w x) exp(-i 2 pi f t_k) / sum_k w_k  (Hann w),
so x ~ |X| cos(2 pi f t + arg X); the fundamental peak-to-peak is 2|X|.  The frequency of a trace maximises |X| over
[f_min_hz, 3 Hz] (zero-padded FFT peak refined by a bounded search); NaN if 2|X| < 0.5 mV (flat).

frequency_hz, frequency_segment
    Fundamental of the D-V signal of the segment with the largest D-V fundamental swing (each segment tried at its own peak);
    that segment is ``frequency_segment``.  Traces are linearly detrended first (``ScoreConfig.detrend``).
side_frequency_hz
    Fundamental of the first usable dorsal (then ventral) muscle trace, tried for ``frequency_segment`` first; a check only.
harmonic_flag
    |frequency_hz / side_frequency_hz - 2| <= harmonic_tolerance (alternation lost, D-V shows the second harmonic).
too_few_cycles
    frequency_hz * analysis_s < min_cycles (slow drift or too slow to measure; not a rhythm).
alternation_flag, alternation_lost_fraction
    Fraction of segments with |folded D-V phase - 0.5| > alternation_threshold (a flat side counts as lost); flag if the
    fraction > alternation_fraction.  Folded D-V phase = |angle(X_dorsal conj(X_ventral)) / 2 pi|, 0 in phase, 0.5 antiphase.
pa_cycles (P/A)
    Lag of segment 5 behind segment 0 in cycles from the D-V phasors at frequency_hz: adjacent steps
    angle(X_k conj(X_k+1)) / 2 pi wrapped to (-0.5, 0.5] and summed.  + = head -> tail.
linearity_r2
    R^2 of a straight-line fit of lag (ms) vs segment.
phase_steps_cycles, unwrap_flag
    The five adjacent-segment steps; flag if any |step| > unwrap_limit (0.4) (phase ambiguous).
ui (undulatory index)
    Population s.d. (ddof 0) of n_k = step_k / sum_k step_k.  NaN if |P/A| < 1e-6.  Gating by band/floor is an objective
    setting (``score.ui_term``), not part of the stored metrics.
mean_abs_dv_phase_dev
    Mean over segments of |folded D-V phase - 0.5|.
dv_fundamental_pp_mv, dv_peak_to_peak_mv
    Mean over segments of the D-V fundamental peak-to-peak (2|X|) and of its max - min.
cycle_cv, n_cycles
    Peaks of segment 0's D-V signal (find_peaks, prominence >= max(0.5 x its peak-to-peak, 0.5 mV)); CV = s.d./mean of the
    inter-peak intervals (NaN with < 3 peaks); n_cycles = number of peaks.
phase_drift_cycles, amp_drift_frac, drift_flag
    Temporal stability across the analysis window at frequency_hz, estimated via Hann-weighted 3-parameter linear least
    squares onto [1, cos(2 pi f t), sin(2 pi f t)] (eliminating DC and negative-frequency leakage on short/low-f windows).
    ``phase_drift_cycles`` = max across segments of the peak-to-peak excursion (cycles) of unwrapped relative phase vs.
    segment 0 across sliding sub-windows (NaN if < 2 valid sub-windows or any segment drops below MIN_PP_MV).
    ``amp_drift_frac`` = max across segments of |A2 - A1| / (0.5 (A1 + A2)) between the first and second halves of the
    window split at midpoint time (NaN if mean < MIN_PP_MV).  ``drift_flag`` = phase_drift_cycles > drift_limit.
dc_h1, pk_asym, h2_h1, h3_h1
    Waveform-shape metrics on the 18 raw (un-detrended) individual muscle pairs D_j - V_j (segment-major order matching
    ``body.dv_signal``), from a joint 7-column Hann-weighted linear least squares fit onto [1, cos/sin(w t), cos/sin(2 w t),
    cos/sin(3 w t)] at frequency_hz.  ``dc_h1`` = mean(|dc|) / mean(h1), ``h2_h1`` = mean(h2) / mean(h1), ``h3_h1`` =
    mean(h3) / mean(h1).  ``pk_asym`` is the amplitude-weighted peak asymmetry on u_j = dv18_raw_j - dc_j:
    sum_j |pos_j - neg_j| / sum_j (pos_j + neg_j).  NaN if f is non-finite/non-positive or 2 * mean(h1) < MIN_PP_MV.
mid_amp_ratio
    min(seg_pp[1:5]) / max(seg_pp) across the 6 segment-summed D-V fundamental peak-to-peak amplitudes at frequency_hz
    (NaN if max_pp < MIN_PP_MV).
classification
    'rhythm' if frequency_hz is finite, >= f_min_hz, not too_few_cycles and dv_fundamental_pp_mv >= rhythm_pp_mv (15 mV on the summed
    signal, Chris 2026-10-17); else 'latched' if any neuron's mean V exceeds T (tonic plateau), else 'silent'.
"""

import hashlib
import json
import math
from dataclasses import asdict, dataclass, field, fields

import numpy as np
from scipy import signal
from scipy.optimize import minimize_scalar
from scipy.signal import find_peaks

import model

MIN_PP_MV = 0.5  # a trace with fundamental peak-to-peak below this is flat
F_MAX_HZ = 3.0
CYCLE_PROMINENCE_FRACTION = 0.5
METRIC_FIELDS = ("duration_ms", "analysis_ms", "f_min_hz", "rhythm_pp_mv", "harmonic_tolerance", "unwrap_limit",
                 "detrend", "min_cycles", "alternation_threshold", "alternation_fraction",
                 "stability_window_ms", "stability_step_ms", "drift_limit")
OBJECTIVE_FIELDS = ("weights", "penalty", "pa_bands", "freq_band", "ui_gate", "ui_pa_floor", "ui_tol", "ui_cap",
                    "ensemble_k", "ensemble_aggregate", "command_aggregate", "command_min_weight",
                    "stability_weight", "stability_cap", "enforce_drift_flag",
                    "wrong_step_weight", "dc_weight", "dc_tol", "dc_cap",
                    "asym_weight", "asym_tol", "mid_amp_weight", "mid_amp_floor")
UI_GATES = ("in_band", "always", "abs_pa_floor", "max_outside", "smooth", "off")
AGGREGATES = ("mean", "worst")
COMMAND_AGGREGATES = ("sum", "bottleneck")
DETRENDS = ("linear", "none")


# ----------------------------------------------------------------------------- config

@dataclass(frozen=True)
class ScoreConfig:
    """Metric settings (``METRIC_FIELDS``, hashed by ``metric_hash``; ``rerun`` checks only this) and objective settings
    (``OBJECTIVE_FIELDS``, ``objective_hash``; a stored row can be re-scored under new ones).  ``hash`` covers everything.
    Numeric fields are coerced to float (``ensemble_k`` to int) and validated at construction."""

    duration_ms: float = 30000.0
    analysis_ms: float = 20000.0  # the last analysis_ms of the run are analysed
    f_min_hz: float = 0.05
    rhythm_pp_mv: float = 15.0  # mV, summed D-V; = the old 5 mV on the 3-muscle mean
    detrend: str = "linear"
    min_cycles: float = 2.0
    alternation_threshold: float = 0.25
    alternation_fraction: float = 0.5
    harmonic_tolerance: float = 0.15
    unwrap_limit: float = 0.4
    stability_window_ms: float = 4000.0
    stability_step_ms: float = 500.0
    drift_limit: float = 0.5
    ui_gate: str = "in_band"  # 'in_band' | 'always' | 'abs_pa_floor' | 'max_outside' | 'smooth' | 'off' (see score.ui_term)
    ui_pa_floor: float = 0.2
    ui_tol: float = 0.0
    ui_cap: float = 0.4  # None = no ceiling; historical configs keep 0.4
    pa_bands: dict = field(default_factory=lambda: {"AVB": (1.24, 1.63), "AVA": (-1.43, -0.71)})
    freq_band: tuple = (0.25, 0.6)
    weights: tuple = (1.0, 1.0, 0.5, 0.5, 5.0)  # (pa, dv_phase, freq, linearity, ui)
    stability_weight: float = 0.0
    stability_cap: float = 4.0  # None = no ceiling; historical configs keep 4.0
    enforce_drift_flag: bool = False
    wrong_step_weight: float = 0.0
    dc_weight: float = 0.0
    dc_tol: float = 0.05
    dc_cap: float = 2.0  # None = no ceiling; historical configs keep 2.0
    asym_weight: float = 0.0
    asym_tol: float = 0.08
    mid_amp_weight: float = 0.0
    mid_amp_floor: float = 0.25
    penalty: float = 1000.0  # contribution of a failed command to J
    ensemble_k: int = 1
    ensemble_aggregate: str = "mean"
    command_aggregate: str = "sum"
    command_min_weight: float = 0.5

    def __post_init__(self):
        sf = lambda name, v: object.__setattr__(self, name, v)  # noqa: E731
        for f in fields(self):
            if f.type is float:
                val = getattr(self, f.name)
                if val is None and f.name in ("ui_cap", "stability_cap", "dc_cap"):
                    continue
                sf(f.name, float(val))
        k = float(self.ensemble_k)
        if not math.isfinite(k) or k != int(k):
            raise ValueError(f"invalid ScoreConfig: ensemble_k={self.ensemble_k!r} is not an integer")
        sf("ensemble_k", int(k))
        sf("enforce_drift_flag", model.parse_bool(self.enforce_drift_flag))
        sf("pa_bands", {str(c): tuple(float(x) for x in v) for c, v in dict(self.pa_bands).items()})
        sf("freq_band", tuple(float(x) for x in self.freq_band))
        sf("weights", tuple(float(x) for x in self.weights))
        bad = self.problems()
        if bad:
            raise ValueError("invalid ScoreConfig: " + "; ".join(bad))

    def problems(self):
        out, fin = [], math.isfinite
        for name, ok in (("ui_gate", self.ui_gate in UI_GATES), ("ensemble_aggregate", self.ensemble_aggregate in AGGREGATES),
                         ("command_aggregate", self.command_aggregate in COMMAND_AGGREGATES), ("detrend", self.detrend in DETRENDS)):
            if not ok:
                out.append(f"{name}={getattr(self, name)!r} not allowed")
        if self.ensemble_k < 1:
            out.append("ensemble_k must be >= 1")
        if not (fin(self.duration_ms) and self.duration_ms > 0):
            out.append("duration_ms must be finite and > 0")
        if not (fin(self.analysis_ms) and 0 < self.analysis_ms <= self.duration_ms):
            out.append("analysis_ms must be in (0, duration_ms]")
        if not (fin(self.f_min_hz) and 0 < self.f_min_hz < F_MAX_HZ):
            out.append("f_min_hz must be in (0, 3) Hz")
        for name in ("rhythm_pp_mv", "harmonic_tolerance", "min_cycles", "ui_pa_floor", "ui_tol",
                     "stability_weight", "wrong_step_weight", "dc_weight", "dc_tol", "asym_weight", "mid_amp_weight"):
            if not (fin(getattr(self, name)) and getattr(self, name) >= 0):
                out.append(f"{name} must be finite and >= 0")
        for name in ("stability_window_ms", "stability_step_ms", "drift_limit"):
            if not (fin(getattr(self, name)) and getattr(self, name) > 0):
                out.append(f"{name} must be finite and > 0")
        for name in ("ui_cap", "stability_cap", "dc_cap"):
            val = getattr(self, name)
            if val is None:
                continue
            if not (fin(val) and val > 0):
                out.append(f"{name} must be finite and > 0, or null for no ceiling")
        if self.ui_gate == "max_outside" and self.ui_cap is None:
            out.append("ui_gate='max_outside' requires a finite ui_cap")
        if self.ui_gate == "smooth" and not (fin(self.ui_pa_floor) and self.ui_pa_floor > 0):
            out.append("ui_pa_floor must be finite and > 0 when ui_gate='smooth'")
        if not (fin(self.unwrap_limit) and 0 < self.unwrap_limit <= 0.5):
            out.append("unwrap_limit must be in (0, 0.5] cycles")
        if not (fin(self.alternation_threshold) and 0 <= self.alternation_threshold <= 0.5):
            out.append("alternation_threshold must be in [0, 0.5] cycles")
        for name in ("alternation_fraction", "asym_tol", "mid_amp_floor", "command_min_weight"):
            if not (fin(getattr(self, name)) and 0 <= getattr(self, name) <= 1):
                out.append(f"{name} must be in [0, 1]")
        if len(self.weights) != 5 or not all(fin(w) and w >= 0 for w in self.weights):
            out.append("weights must be 5 finite values >= 0")
        if not (fin(self.penalty) and self.penalty > 0):
            out.append("penalty must be finite and > 0")
        for c in model.COMMANDS:
            b = self.pa_bands.get(c)
            if b is None or len(b) != 2 or not all(fin(x) for x in b) or b[0] > b[1]:
                out.append(f"pa_bands[{c}] must be (lo, hi) finite with lo <= hi")
        if len(self.freq_band) != 2 or not all(fin(x) for x in self.freq_band) or self.freq_band[0] > self.freq_band[1]:
            out.append("freq_band must be (lo, hi) finite with lo <= hi")
        upper = self.max_valid_objective()
        if not out and math.isfinite(upper) and self.penalty <= upper:
            out.append(f"penalty={self.penalty} must exceed the maximum valid J_c {upper:.3f}")
        return out

    def validate(self):
        """Return a list of validation error strings (empty when valid); alias for ``problems()``."""
        return self.problems()

    def max_valid_objective(self):
        """Upper bound of J_c for a run that is not failed: sum_i w_i * (largest value term i can take).
        A null cap leaves that term unbounded, so the returned bound is infinite."""
        span = 5.0 * self.unwrap_limit  # |P/A| <= five steps within the limit
        pa = max(max(lo + span, span - hi, 0.0) for lo, hi in self.pa_bands.values())
        freq = max(self.freq_band[0] - self.f_min_hz, F_MAX_HZ - self.freq_band[1], 0.0)
        w = self.weights
        ui_bound = math.inf if self.ui_cap is None else self.ui_cap
        stab_bound = math.inf if self.stability_cap is None else self.stability_cap
        dc_bound = math.inf if self.dc_cap is None else self.dc_cap
        return (w[0] * pa + w[1] * 0.5 + w[2] * freq + w[3] * 1.0 + w[4] * ui_bound
                + self.stability_weight * stab_bound
                + self.wrong_step_weight * span
                + self.dc_weight * dc_bound
                + self.asym_weight * max(0.0, 1.0 - self.asym_tol)
                + self.mid_amp_weight * self.mid_amp_floor)

    def to_dict(self):
        d = asdict(self)
        d["pa_bands"] = {k: list(v) for k, v in sorted(self.pa_bands.items())}
        d["freq_band"], d["weights"] = list(self.freq_band), list(self.weights)
        return d

    def to_json(self):
        return json.dumps(self.to_dict(), sort_keys=True, separators=(",", ":"))

    @staticmethod
    def _hash(d):  # sha1 of canonical JSON, first 12 hex
        return hashlib.sha1(json.dumps(d, sort_keys=True, separators=(",", ":")).encode()).hexdigest()[:12]

    def hash(self):
        return self._hash(self.to_dict())

    def metric_hash(self):
        d = self.to_dict()
        return self._hash({k: d[k] for k in METRIC_FIELDS})

    def objective_hash(self):
        d = self.to_dict()
        return self._hash({k: d[k] for k in OBJECTIVE_FIELDS})


def config_from_dict(d):
    """ScoreConfig from a dict; an unknown key (e.g. the pre-rewrite ``fast`` or ``frequency_rule``) raises ValueError."""
    bad = sorted(set(d) - {f.name for f in fields(ScoreConfig)})
    if bad:
        raise ValueError(f"unknown ScoreConfig key(s) {bad}: removed in the core rewrite; rerun such rows with the "
                         "code at the pre-rewrite tag")
    return ScoreConfig(**d)


# ----------------------------------------------------------------------------- phasors

def phasor(time, trace, frequency_hz):
    """Complex fundamental amplitude X (see module docstring); ``time`` in ms."""
    trace = np.asarray(trace, dtype=float)
    window = np.hanning(trace.size)
    centered = trace - np.average(trace, weights=window)
    return 2.0 * np.sum(window * centered * np.exp(-2j * np.pi * frequency_hz * np.asarray(time) / 1000.0)) / np.sum(window)


def fundamental_pp(time, trace, frequency_hz):
    return 2.0 * abs(phasor(time, trace, frequency_hz)) if np.isfinite(frequency_hz) else 0.0


def fundamental_frequency(time, trace, f_min):
    """Dominant frequency (Hz) in [f_min, 3]; NaN for a flat trace."""
    time, trace = np.asarray(time, dtype=float), np.asarray(trace, dtype=float)
    if time.ndim != 1 or time.size < 8 or np.any(np.diff(time) <= 0):
        raise ValueError("time must be strictly increasing with >= 8 samples")
    dt_ms, n = float(np.median(np.diff(time))), trace.size
    window = np.hanning(n)
    centered = (trace - np.average(trace, weights=window)) * window
    n_fft = int(2 ** np.ceil(np.log2(8 * n)))
    spectrum = np.abs(np.fft.rfft(centered, n_fft))
    freqs = np.fft.rfftfreq(n_fft, d=dt_ms / 1000.0)
    band = (freqs >= f_min) & (freqs <= F_MAX_HZ)
    if not band.any():
        return np.nan
    f0, step = freqs[band][np.argmax(spectrum[band])], 1.0 / (n * dt_ms / 1000.0)
    res = minimize_scalar(lambda f: -abs(phasor(time, trace, f)), bounds=(max(f_min, f0 - step), min(F_MAX_HZ, f0 + step)),
                          method="bounded", options={"xatol": 1e-5})
    f = float(res.x)
    return f if fundamental_pp(time, trace, f) >= MIN_PP_MV else np.nan


def first_frequency(time, signals, f_min):
    """Frequency of the first signal with a usable rhythm (NaN if none)."""
    for s in signals:
        f = fundamental_frequency(time, s, f_min)
        if np.isfinite(f):
            return f
    return np.nan


def folded_dv_phase(time, dorsal, ventral, frequency_hz):
    """|D-V phase| in cycles folded to [0, 0.5] (0 in phase, 0.5 antiphase); NaN if either side is flat."""
    d, v = phasor(time, dorsal, frequency_hz), phasor(time, ventral, frequency_hz)
    if 2.0 * abs(d) < MIN_PP_MV or 2.0 * abs(v) < MIN_PP_MV:
        return np.nan
    return float(abs(np.angle(d * np.conj(v)) / (2.0 * np.pi)))


def segment_phase_profile(time, traces, frequency_hz):
    """Lags (cycles) of each segment's phasor behind segment 0 (steps wrapped to (-.5, .5], summed), span, linearity R^2.
    Returns (lags_cycles, span_cycles, r2); NaNs if a trace is flat."""
    n = len(traces)
    ph = np.array([phasor(time, tr, frequency_hz) for tr in traces])
    if np.any(2.0 * np.abs(ph) < MIN_PP_MV):
        return np.full(n, np.nan), np.nan, np.nan
    lags = np.concatenate([[0.0], np.cumsum(np.angle(ph[:-1] * np.conj(ph[1:])) / (2.0 * np.pi))])
    lags_ms, x = lags * 1000.0 / frequency_hz, np.arange(n)
    slope, icpt = np.polyfit(x, lags_ms, 1)
    total = np.sum((lags_ms - lags_ms.mean()) ** 2)
    r2 = 1.0 - np.sum((lags_ms - (slope * x + icpt)) ** 2) / total if total > 0 else 1.0
    return lags, float(lags[-1]), float(r2)


# ----------------------------------------------------------------------------- metrics

_SEG_SUM = {c: np.array([(model.CLASSES == c) & (model.SEGMENT == s) for s in range(model.N_SEG)], dtype=float)
            for c in (8, 9)}
_DORSAL_MUSCLES = model.CLASSES == 8
_VENTRAL_MUSCLES = model.CLASSES == 9
assert (int(_DORSAL_MUSCLES.sum()) == 18 and int(_VENTRAL_MUSCLES.sum()) == 18
        and np.all(np.diff(model.SEGMENT[_DORSAL_MUSCLES]) >= 0)
        and np.array_equal(model.SEGMENT[_DORSAL_MUSCLES], model.SEGMENT[_VENTRAL_MUSCLES]))


def muscle_traces(voltage):
    """(dorsal, ventral): per-segment summed muscle voltages (segments x time) from whole-network voltages (cells x time)."""
    return _SEG_SUM[8] @ voltage, _SEG_SUM[9] @ voltage


def muscle_pair_traces(voltage):
    """(18, time) raw per-muscle-pair D - V voltages (segment-major order, matching ``body.dv_signal``); NOT detrended."""
    voltage = np.asarray(voltage, dtype=float)
    return voltage[_DORSAL_MUSCLES] - voltage[_VENTRAL_MUSCLES]


def band_distance(x, band):
    lo, hi = band
    return float(max(lo - x, 0.0, x - hi))


def undulatory_index(steps):
    """Population s.d. of adjacent phase steps normalised by their sum."""
    steps = np.asarray(steps, dtype=float)
    total = steps.sum()
    if not np.all(np.isfinite(steps)) or abs(total) < 1e-6:
        return np.nan
    return float(np.std(steps / total))


def cycle_metrics(time, trace):
    trace = np.asarray(trace, dtype=float)
    prom = max(CYCLE_PROMINENCE_FRACTION * float(np.ptp(trace)), MIN_PP_MV)
    peaks, _ = find_peaks(trace - trace.mean(), prominence=prom)
    iv = np.diff(np.asarray(time)[peaks])
    return {"cycle_cv": float(np.std(iv) / np.mean(iv)) if peaks.size >= 3 else np.nan, "n_cycles": int(peaks.size)}


def dominant_dv_frequency(time, dv, f_min):
    """(frequency, segment) of the segment with the largest D-V fundamental swing; (NaN, 0) if none is usable."""
    best, best_f, best_s = 0.0, np.nan, 0
    for s, trace in enumerate(dv):
        f = fundamental_frequency(time, trace, f_min)
        if np.isfinite(f) and fundamental_pp(time, trace, f) > best:
            best, best_f, best_s = fundamental_pp(time, trace, f), f, s
    return best_f, best_s


def _hann_wls_phasors(time, traces, frequency_hz):
    """Complex fundamental amplitudes Z = a - i b (shape (n_seg,)) from Hann-weighted linear least squares onto
    [1, cos(2 pi f t), sin(2 pi f t)].  Eliminates DC and negative-frequency leakage; fundamental p-p = 2|Z|."""
    t_s = np.asarray(time, dtype=float) / 1000.0
    Y = np.asarray(traces, dtype=float)
    w = 2.0 * np.pi * frequency_hz * t_s
    sw = np.sqrt(np.hanning(t_s.size))
    A = np.column_stack([sw, sw * np.cos(w), sw * np.sin(w)])
    coef, _, _, _ = np.linalg.lstsq(A, (sw[None, :] * Y).T, rcond=None)
    return coef[1] - 1j * coef[2]


def _hann_wls_harmonics(time, traces, frequency_hz):
    """Joint 7-column Hann-weighted linear least squares onto [1, cos/sin(w t), cos/sin(2 w t), cos/sin(3 w t)].
    Returns per-trace (dc, h1, h2, h3) arrays of shape (n_traces,), or NaNs if time.size < 9, rank < 7, or f is invalid."""
    t_s = np.asarray(time, dtype=float) / 1000.0
    Y = np.asarray(traces, dtype=float)
    n_tr = Y.shape[0]
    if (t_s.size < 9 or not np.isfinite(frequency_hz) or frequency_hz <= 0
            or not np.all(np.isfinite(t_s)) or not np.all(np.isfinite(Y))):
        nan = np.full(n_tr, np.nan)
        return nan, nan.copy(), nan.copy(), nan.copy()
    w = 2.0 * np.pi * frequency_hz * t_s
    sw = np.sqrt(np.hanning(t_s.size))
    A = np.column_stack([
        sw,
        sw * np.cos(w), sw * np.sin(w),
        sw * np.cos(2.0 * w), sw * np.sin(2.0 * w),
        sw * np.cos(3.0 * w), sw * np.sin(3.0 * w),
    ])
    coef, _, rank, _ = np.linalg.lstsq(A, (sw[None, :] * Y).T, rcond=None)
    if rank < 7:
        nan = np.full(n_tr, np.nan)
        return nan, nan.copy(), nan.copy(), nan.copy()
    dc = coef[0]
    h1 = np.hypot(coef[1], coef[2])
    h2 = np.hypot(coef[3], coef[4])
    h3 = np.hypot(coef[5], coef[6])
    return dc, h1, h2, h3


def waveform_shape_metrics(time, dv18_raw, frequency_hz):
    """Compute (dc_h1, pk_asym, h2_h1, h3_h1) on raw (un-detrended) 18 muscle pairs at ``frequency_hz``."""
    out = {"dc_h1": np.nan, "pk_asym": np.nan, "h2_h1": np.nan, "h3_h1": np.nan}
    dv18_raw = np.asarray(dv18_raw, dtype=float)
    dc, h1, h2, h3 = _hann_wls_harmonics(time, dv18_raw, frequency_hz)
    if not (np.all(np.isfinite(dc)) and np.all(np.isfinite(h1)) and np.all(np.isfinite(h2)) and np.all(np.isfinite(h3))):
        return out
    mean_h1 = float(np.mean(h1))
    if not np.isfinite(mean_h1) or 2.0 * mean_h1 < MIN_PP_MV:
        return out
    out["dc_h1"] = float(np.mean(np.abs(dc)) / mean_h1)
    out["h2_h1"] = float(np.mean(h2) / mean_h1)
    out["h3_h1"] = float(np.mean(h3) / mean_h1)
    u = dv18_raw - dc[:, None]
    pos = np.maximum(0.0, np.max(u, axis=1))
    neg = np.maximum(0.0, -np.min(u, axis=1))
    denom = float(np.sum(pos + neg))
    if np.isfinite(denom) and denom >= dv18_raw.shape[0] * MIN_PP_MV and denom > 0.0:
        out["pk_asym"] = float(np.sum(np.abs(pos - neg)) / denom)
    return out


def phase_drift(time, dv, frequency_hz, config):
    """Peak-to-peak excursion (cycles) of relative segment phase vs. segment 0 across sliding sub-windows.
    Returns NaN if fewer than 2 valid sub-windows or any segment drops below MIN_PP_MV in any sub-window."""
    time = np.asarray(time, dtype=float)
    window_ms = float(time[-1]) - float(time[0])
    if not np.isfinite(frequency_hz) or frequency_hz <= 0 or window_ms <= 0:
        return np.nan
    win_ms = min(max(config.stability_window_ms, 2000.0 / frequency_hz), 0.5 * window_ms)
    step_ms = min(config.stability_step_ms, 0.25 * window_ms)
    if win_ms <= 0 or step_ms <= 0:
        return np.nan
    t0, last_start = float(time[0]), float(time[-1]) - win_ms
    if last_start <= t0 + 1e-6:
        return np.nan
    n_steps = int(math.floor((last_start - t0) / step_ms))
    starts = [t0 + k * step_ms for k in range(n_steps + 1)]
    if last_start - starts[-1] > 1e-6:
        starts.append(last_start)
    if len(starts) < 2:
        return np.nan
    n_seg = dv.shape[0]
    rel = np.empty((len(starts), n_seg), dtype=float)
    for k, s0 in enumerate(starts):
        i0 = int(np.searchsorted(time, s0 - 1e-9, side="left"))
        i1 = int(np.searchsorted(time, s0 + win_ms + 1e-9, side="right"))
        if i1 - i0 < 4:
            return np.nan
        z = _hann_wls_phasors(time[i0:i1], dv[:, i0:i1], frequency_hz)
        if np.any(2.0 * np.abs(z) < MIN_PP_MV):
            return np.nan
        rel[k] = np.angle(z * np.conj(z[0]))
    rel_cycles = np.unwrap(rel, axis=0) / (2.0 * np.pi)
    return float(np.max(np.ptp(rel_cycles, axis=0)))


def amp_drift(time, dv, frequency_hz):
    """Max across segments of |A2 - A1| / (0.5 * (A1 + A2)) between first and second halves split at midpoint time.
    Returns NaN if either half has < 4 samples or any segment's mean fundamental p-p < MIN_PP_MV."""
    time = np.asarray(time, dtype=float)
    if not np.isfinite(frequency_hz) or frequency_hz <= 0 or time.size < 8:
        return np.nan
    mid = int(np.searchsorted(time, 0.5 * (float(time[0]) + float(time[-1]))))
    if mid < 4 or (time.size - mid) < 4:
        return np.nan
    a1 = 2.0 * np.abs(_hann_wls_phasors(time[:mid], dv[:, :mid], frequency_hz))
    a2 = 2.0 * np.abs(_hann_wls_phasors(time[mid:], dv[:, mid:], frequency_hz))
    mean_a = 0.5 * (a1 + a2)
    if np.any(mean_a < MIN_PP_MV):
        return np.nan
    return float(np.max(np.abs(a2 - a1) / mean_a))


def run_metrics(time, voltage, config=None):
    """All metrics from post-transient whole-network voltages (cells x time); ``time`` in ms starting at 0."""
    config = ScoreConfig() if config is None else config
    dorsal, ventral = muscle_traces(voltage)
    if config.detrend == "linear":
        dorsal, ventral = signal.detrend(dorsal, axis=-1), signal.detrend(ventral, axis=-1)
    dv, n = dorsal - ventral, dorsal.shape[0]
    f, seg = dominant_dv_frequency(time, dv, config.f_min_hz)
    order = [dorsal[seg], ventral[seg]] + [x for s in range(n) if s != seg for x in (dorsal[s], ventral[s])]
    side = first_frequency(time, order, config.f_min_hz)
    window_s = (float(time[-1]) - float(time[0])) / 1000.0
    out = {
        "frequency_hz": float(f), "frequency_segment": float(seg) if np.isfinite(f) else np.nan,
        "side_frequency_hz": float(side), "pa_cycles": np.nan, "linearity_r2": np.nan, "ui": np.nan, "ui_raw": np.nan,
        "phase_steps_cycles": np.full(n - 1, np.nan), "unwrap_flag": False, "mean_abs_dv_phase_dev": np.nan,
        "alternation_lost_fraction": np.nan, "alternation_flag": False, "dv_fundamental_pp_mv": 0.0,
        "dv_peak_to_peak_mv": float(np.mean(np.ptp(dv, axis=1))),
        "harmonic_flag": bool(np.isfinite(f) and np.isfinite(side) and abs(f / side - 2.0) <= config.harmonic_tolerance),
        "too_few_cycles": bool(np.isfinite(f) and f * window_s < config.min_cycles),
        "phase_drift_cycles": np.nan, "amp_drift_frac": np.nan, "drift_flag": False,
        "dc_h1": np.nan, "pk_asym": np.nan, "h2_h1": np.nan, "h3_h1": np.nan, "mid_amp_ratio": np.nan,
    }
    out.update(cycle_metrics(time, dv[seg]))
    if np.isfinite(f):
        lags, span, r2 = segment_phase_profile(time, dv, f)
        steps = np.diff(lags)
        phases = np.array([folded_dv_phase(time, dorsal[s], ventral[s], f) for s in range(n)])
        lost = ~(np.abs(phases - 0.5) <= config.alternation_threshold)  # a NaN phase (flat side) counts as lost
        ui = undulatory_index(steps)
        pd = phase_drift(time, dv, f, config)
        ad = amp_drift(time, dv, f)
        seg_pp = np.array([fundamental_pp(time, x, f) for x in dv], dtype=float)
        if np.all(np.isfinite(seg_pp)):
            max_pp = float(np.max(seg_pp))
            mid_amp = float(np.min(seg_pp[1:5])) / max_pp if max_pp >= MIN_PP_MV else np.nan
        else:
            mid_amp = np.nan
        shape = waveform_shape_metrics(time, muscle_pair_traces(voltage), f)
        out.update({
            "pa_cycles": span, "linearity_r2": r2, "phase_steps_cycles": steps, "ui": ui, "ui_raw": ui,
            "unwrap_flag": bool(np.any(np.abs(steps) > config.unwrap_limit)),
            "mean_abs_dv_phase_dev": float(np.mean(np.abs(phases - 0.5))) if np.all(np.isfinite(phases)) else np.nan,
            "alternation_lost_fraction": float(np.mean(lost)), "alternation_flag": bool(np.mean(lost) > config.alternation_fraction),
            "dv_fundamental_pp_mv": float(np.mean(seg_pp)),
            "phase_drift_cycles": pd, "amp_drift_frac": ad,
            "drift_flag": bool(np.isfinite(pd) and pd > config.drift_limit),
            "mid_amp_ratio": mid_amp,
            **shape,
        })
    neurons = voltage[model.CLASSES <= 7]
    if (np.isfinite(f) and f >= config.f_min_hz and not out["too_few_cycles"]
            and out["dv_fundamental_pp_mv"] >= config.rhythm_pp_mv):
        out["classification"] = "rhythm"
    else:
        out["classification"] = "latched" if np.any(neurons.mean(axis=1) > model.T) else "silent"
    return out
