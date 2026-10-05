"""``ScoreConfig``: every scoring choice as a named setting with a default, hashed into each result row.

Nothing here is a scientific decision; the defaults are placeholders Chris has not fixed.
``config_hash`` is the sha1 (first 12 hex) of the canonical JSON of the config, so a row's hash
identifies exactly which settings produced its metrics.
"""

import hashlib
import json
from dataclasses import asdict, dataclass, field, fields, replace

UI_GATES = ("in_band", "always", "abs_pa_floor")
AGGREGATES = ("mean", "worst")
FREQUENCY_RULES = ("dv", "legacy")  # 'legacy' = 10/5 rule: dorsal-muscle frequency, neuron-based rhythm label


def _default_bands():
    return {"AVB": (1.24, 1.63), "AVA": (-1.43, -0.71)}


@dataclass(frozen=True)
class ScoreConfig:
    duration_ms: float = 30000.0
    analysis_ms: float = 20000.0  # last analysis_ms of the run (10/5 scripts: last 15 s)
    f_min_hz: float = 0.05  # rhythm floor; passed into graded_metrics (its own default stays 0.2)
    rhythm_pp_mv: float = 5.0  # D-V fundamental swing needed to count as rhythm
    ui_gate: str = "in_band"  # UI only when P/A is in the command's band ('always', 'abs_pa_floor' also)
    ui_pa_floor: float = 0.2  # used when ui_gate == 'abs_pa_floor': UI only if |P/A| >= floor
    pa_bands: dict = field(default_factory=_default_bands)
    freq_band: tuple = (0.25, 0.6)  # objective frequency term: distance to this band (Hz)
    harmonic_tolerance: float = 0.15  # harmonic_flag if |frequency / side_frequency - 2| <= tolerance
    unwrap_limit: float = 0.4  # |adjacent phase step| (cycles) above which the phase is ambiguous
    weights: tuple = (1.0, 1.0, 0.5, 0.5, 5.0)  # (pa, dv_phase, freq, linearity, ui)
    penalty: float = 1000.0  # contribution of a failed command to J
    ensemble_k: int = 1  # number of initial conditions the objective aggregates over
    ensemble_aggregate: str = "mean"  # 'mean' or 'worst' of the per-IC command objectives
    fast: bool = False  # solver path: analytic Jacobian (not bit-identical to the exact path)
    frequency_rule: str = "dv"  # 'dv' (D-V fundamental) or 'legacy' (10/5 dorsal rule)

    def __post_init__(self):
        object.__setattr__(self, "pa_bands", {k: tuple(float(x) for x in v) for k, v in dict(self.pa_bands).items()})
        object.__setattr__(self, "freq_band", tuple(float(x) for x in self.freq_band))
        object.__setattr__(self, "weights", tuple(float(x) for x in self.weights))
        if self.ui_gate not in UI_GATES:
            raise ValueError(f"ui_gate must be one of {UI_GATES}")
        if self.ensemble_aggregate not in AGGREGATES:
            raise ValueError(f"ensemble_aggregate must be one of {AGGREGATES}")
        if self.frequency_rule not in FREQUENCY_RULES:
            raise ValueError(f"frequency_rule must be one of {FREQUENCY_RULES}")
        if int(self.ensemble_k) < 1:
            raise ValueError("ensemble_k must be >= 1")

    def to_dict(self):
        d = asdict(self)
        d["pa_bands"] = {k: list(v) for k, v in sorted(self.pa_bands.items())}
        d["freq_band"] = list(self.freq_band)
        d["weights"] = list(self.weights)
        return d

    def to_json(self):
        return json.dumps(self.to_dict(), sort_keys=True, separators=(",", ":"))

    def hash(self):
        return hashlib.sha1(self.to_json().encode()).hexdigest()[:12]

    def replace(self, **kw):
        return replace(self, **kw)


def config_from_dict(d):
    names = {f.name for f in fields(ScoreConfig)}
    return ScoreConfig(**{k: v for k, v in d.items() if k in names})


def config_from_json(s):
    return config_from_dict(json.loads(s))


LEGACY_10_5 = ScoreConfig(analysis_ms=15000.0, f_min_hz=0.2, frequency_rule="legacy")
