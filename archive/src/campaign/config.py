"""``ScoreConfig``: every scoring choice as a named setting with a default, hashed into each result row.

Nothing here is a scientific decision; the defaults are placeholders Chris has not fixed.  All numeric
fields are coerced to float (``ensemble_k`` to int, ``fast`` to bool) and validated at construction, so
``30000`` and ``30000.0`` hash alike and an invalid config cannot be built.

Two hashes (sha1, first 12 hex, of canonical JSON of a subset of the fields):

``metric_hash``
    settings that change the stored metrics (``METRIC_FIELDS``: run length, windows, thresholds, frequency
    rule, detrend, guards).  ``rerun`` checks only this.  The stored UI is the raw ``ui_raw``; the UI gate, floor
    and bands act in the objective only, so changing them leaves ``metric_hash`` unchanged.
``objective_hash``
    settings that change how a stored row becomes J (``OBJECTIVE_FIELDS``: weights, penalty, bands, frequency
    band, UI handling, ensemble).  A stored row can be re-scored under new objective settings; only the
    objective hash then changes.
``config_hash`` is the hash of the whole config.

Slow-drift guard: each trace is detrended (``detrend``) before its spectrum is taken, and a run whose
``frequency_hz * analysis_s`` is below ``min_cycles`` is not a rhythm (``too_few_cycles``).
Alternation loss: a segment has lost alternation if |folded D-V phase - 0.5| > ``alternation_threshold``;
the run is flagged if more than ``alternation_fraction`` of the segments have.
"""

import hashlib
import json
import math
from dataclasses import asdict, dataclass, field, fields, replace

UI_GATES = ("in_band", "always", "abs_pa_floor", "max_outside", "off")
AGGREGATES = ("mean", "worst")
FREQUENCY_RULES = ("dv", "legacy")  # 'legacy' = 10/5 rule: dorsal-muscle frequency, neuron-based rhythm label
DETRENDS = ("linear", "none")

METRIC_FIELDS = ("duration_ms", "analysis_ms", "f_min_hz", "rhythm_pp_mv", "harmonic_tolerance", "unwrap_limit",
                 "fast", "frequency_rule", "detrend", "min_cycles", "alternation_threshold", "alternation_fraction")
OBJECTIVE_FIELDS = ("weights", "penalty", "pa_bands", "freq_band", "ui_gate", "ui_pa_floor", "ui_cap",
                    "ensemble_k", "ensemble_aggregate")


def _as_bool(v, name):
    """bool from bool/0/1 or the strings true/false/1/0/yes/no (any case); anything else is an error."""
    if isinstance(v, str):
        t = v.strip().lower()
        if t in ("true", "1", "yes"):
            return True
        if t in ("false", "0", "no"):
            return False
        raise ValueError(f"invalid ScoreConfig: {name}={v!r} is not a boolean")
    if v in (0, 1):
        return bool(v)
    raise ValueError(f"invalid ScoreConfig: {name}={v!r} is not a boolean")


def _as_int(v, name):
    """int from ints, integral floats and integer strings; 2.7 or 'two' is an error."""
    try:
        f = float(v)
    except (TypeError, ValueError):
        raise ValueError(f"invalid ScoreConfig: {name}={v!r} is not an integer") from None
    if not math.isfinite(f) or f != int(f):
        raise ValueError(f"invalid ScoreConfig: {name}={v!r} is not an integer")
    return int(f)


def _default_bands():
    return {"AVB": (1.24, 1.63), "AVA": (-1.43, -0.71)}


@dataclass(frozen=True)
class ScoreConfig:
    duration_ms: float = 30000.0
    analysis_ms: float = 20000.0  # last analysis_ms of the run (10/5 scripts: last 15 s)
    f_min_hz: float = 0.05  # rhythm floor; passed into graded_metrics (its own default stays 0.2)
    rhythm_pp_mv: float = 5.0  # D-V fundamental swing needed to count as rhythm
    detrend: str = "linear"  # trend removed from each trace before its spectrum ('linear' or 'none')
    min_cycles: float = 2.0  # frequency_hz * analysis_s below this: not rhythm (too_few_cycles); 0 disables
    alternation_threshold: float = 0.25  # segment lost alternation if |folded D-V phase - 0.5| > this (cycles)
    alternation_fraction: float = 0.5  # run flagged if MORE than this fraction of segments lost alternation
    ui_gate: str = "in_band"  # 'in_band' | 'always' | 'abs_pa_floor' | 'max_outside' | 'off' (see metrics/score)
    ui_pa_floor: float = 0.2  # used when ui_gate == 'abs_pa_floor': UI only if |P/A| >= floor
    ui_cap: float = 0.4  # UI is capped here wherever it enters J (and is the term outside the band, 'max_outside')
    pa_bands: dict = field(default_factory=_default_bands)
    freq_band: tuple = (0.25, 0.6)  # objective frequency term: distance to this band (Hz)
    harmonic_tolerance: float = 0.15  # harmonic_flag if |frequency / side_frequency - 2| <= tolerance
    unwrap_limit: float = 0.4  # |adjacent phase step| (cycles) above which the phase is ambiguous
    weights: tuple = (1.0, 1.0, 0.5, 0.5, 5.0)  # (pa, dv_phase, freq, linearity, ui)
    penalty: float = 1000.0  # contribution of a failed command to J
    ensemble_k: int = 1  # number of initial conditions the objective aggregates over
    ensemble_aggregate: str = "mean"  # 'mean' or 'worst' of the per-IC command objectives
    fast: bool = False  # solver path: analytic Jacobian (not bit-identical to the exact path)
    frequency_rule: str = "dv"  # 'dv' (D-V fundamental, largest-swing segment) or 'legacy' (10/5 dorsal rule)

    def __post_init__(self):
        sf = lambda name, v: object.__setattr__(self, name, v)  # noqa: E731
        for f in fields(self):
            v = getattr(self, f.name)
            if f.type is float or f.name in ("duration_ms", "analysis_ms"):
                sf(f.name, float(v))
        sf("ensemble_k", _as_int(self.ensemble_k, "ensemble_k"))
        sf("fast", _as_bool(self.fast, "fast"))
        sf("pa_bands", {str(k): tuple(float(x) for x in v) for k, v in dict(self.pa_bands).items()})
        sf("freq_band", tuple(float(x) for x in self.freq_band))
        sf("weights", tuple(float(x) for x in self.weights))
        bad = self.problems()
        if bad:
            raise ValueError("invalid ScoreConfig: " + "; ".join(bad))

    def problems(self):
        out = []
        fin = math.isfinite
        for name, ok in (("ui_gate", self.ui_gate in UI_GATES), ("ensemble_aggregate", self.ensemble_aggregate in AGGREGATES),
                         ("frequency_rule", self.frequency_rule in FREQUENCY_RULES), ("detrend", self.detrend in DETRENDS)):
            if not ok:
                out.append(f"{name}={getattr(self, name)!r} not allowed")
        if self.ensemble_k < 1:
            out.append("ensemble_k must be >= 1")
        if not (fin(self.duration_ms) and self.duration_ms > 0):
            out.append("duration_ms must be finite and > 0")
        if not (fin(self.analysis_ms) and 0 < self.analysis_ms <= self.duration_ms):
            out.append("analysis_ms must be in (0, duration_ms]")
        if not (fin(self.f_min_hz) and 0 < self.f_min_hz < 3.0):
            out.append("f_min_hz must be in (0, 3) Hz")
        for name in ("rhythm_pp_mv", "harmonic_tolerance", "min_cycles", "ui_pa_floor"):
            if not (fin(getattr(self, name)) and getattr(self, name) >= 0):
                out.append(f"{name} must be finite and >= 0")
        if not (fin(self.ui_cap) and self.ui_cap > 0):
            out.append("ui_cap must be finite and > 0")
        if not (fin(self.unwrap_limit) and 0 < self.unwrap_limit <= 0.5):
            out.append("unwrap_limit must be in (0, 0.5] cycles")
        if not (fin(self.alternation_threshold) and 0 <= self.alternation_threshold <= 0.5):
            out.append("alternation_threshold must be in [0, 0.5] cycles")
        if not (fin(self.alternation_fraction) and 0 <= self.alternation_fraction <= 1):
            out.append("alternation_fraction must be in [0, 1]")
        if len(self.weights) != 5 or not all(fin(w) and w >= 0 for w in self.weights):
            out.append("weights must be 5 finite values >= 0")
        if not (fin(self.penalty) and self.penalty > 0):
            out.append("penalty must be finite and > 0")
        for c in ("AVA", "AVB"):
            b = self.pa_bands.get(c)
            if b is None or len(b) != 2 or not all(fin(x) for x in b) or b[0] > b[1]:
                out.append(f"pa_bands[{c}] must be (lo, hi) finite with lo <= hi")
        if len(self.freq_band) != 2 or not all(fin(x) for x in self.freq_band) or self.freq_band[0] > self.freq_band[1]:
            out.append("freq_band must be (lo, hi) finite with lo <= hi")
        if not out and self.penalty <= self.max_valid_objective():
            out.append(f"penalty={self.penalty} must exceed the maximum valid J_c {self.max_valid_objective():.3f}")
        return out

    def max_valid_objective(self):
        """Upper bound of J_c for a run that is not failed: sum_i w_i * (largest value term i can take).

        |P/A| <= 5 * unwrap_limit (five steps, each within the limit), so the P/A term is at most
        max(lo + 5L, 5L - hi, 0) over both bands; |phi - 0.5| <= 0.5; the frequency lies in [f_min, 3] Hz;
        1 - R^2 <= 1; UI <= ui_cap.
        """
        span = 5.0 * self.unwrap_limit
        pa = max(max(lo + span, span - hi, 0.0) for lo, hi in self.pa_bands.values())
        freq = max(self.freq_band[0] - self.f_min_hz, 3.0 - self.freq_band[1], 0.0)
        w = self.weights
        return w[0] * pa + w[1] * 0.5 + w[2] * freq + w[3] * 1.0 + w[4] * self.ui_cap

    def to_dict(self):
        d = asdict(self)
        d["pa_bands"] = {k: list(v) for k, v in sorted(self.pa_bands.items())}
        d["freq_band"] = list(self.freq_band)
        d["weights"] = list(self.weights)
        return d

    def to_json(self):
        return json.dumps(self.to_dict(), sort_keys=True, separators=(",", ":"))

    @staticmethod
    def _hash(d):
        return hashlib.sha1(json.dumps(d, sort_keys=True, separators=(",", ":")).encode()).hexdigest()[:12]

    def hash(self):
        return self._hash(self.to_dict())

    def metric_hash(self):
        d = self.to_dict()
        return self._hash({k: d[k] for k in METRIC_FIELDS})

    def objective_hash(self):
        d = self.to_dict()
        return self._hash({k: d[k] for k in OBJECTIVE_FIELDS})

    def replace(self, **kw):
        return replace(self, **kw)


def config_from_dict(d):
    names = {f.name for f in fields(ScoreConfig)}
    return ScoreConfig(**{k: v for k, v in d.items() if k in names})


def config_from_json(s):
    return config_from_dict(json.loads(s))


# the 10/5 scripts: dorsal-muscle frequency, no drift/alternation guards, last 15 s
LEGACY_10_5 = ScoreConfig(analysis_ms=15000.0, f_min_hz=0.2, frequency_rule="legacy", detrend="none",
                          min_cycles=0.0, alternation_fraction=1.0)
