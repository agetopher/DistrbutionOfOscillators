"""Rhythm-gated open-loop simple-worm locomotion scoring for DE over the whole-network model.

Stage 1 (neural ODE + Layer 1 gates):
    Simulates ``score_cfg.duration_ms`` via ``score._run(..., keep=True)`` and checks neural validity:
    status == 'ok', classification == 'rhythm', >= min_cycles, D-V alternation intact, no harmonic flag,
    and (when enabled) drift_flag False + finite drift.  By default ``check_unwrap=False`` so simple-worm
    judges short waves directly from the 18-muscle voltage profile rather than 6-segment phasor unwrapping.
    If Stage 1 fails, simple-worm is NEVER called and J_c = loco_cfg.penalty.

Stage 2 (mechanical rod readout via ``src/body.py``):
    Feeds the post-transient 18-muscle D - V window into ``body.body_test`` and minimizes
        J_c = w_speed * max(0, 1 - speed_cmd / v_ref)   # optionally capped by speed_cap
            + w_straight * (1 - signed_straightness)
            + w_stability * (phase_drift_cycles + amp_drift_frac)  # optionally capped by score_cfg.stability_cap
            + w_freq * band_distance(frequency_hz, score_cfg.freq_band)
            + w_asym * max(0, pk_asym - asym_tol),
    where ``speed_cmd`` is directed velocity in the commanded direction (+ = right way, - = wrong way) and
    ``signed_straightness`` = disp_cmd / path in [-1, +1] (preventing straight wrong-way travel from being
    rewarded).  ``body_speed_fwd`` (+ = forward / head-first, - = backward / tail-first) is also logged.
    Production no-floor configs set ``asym_tol = 0``, so any nonzero peak asymmetry is scored.
"""

import hashlib
import json
import time as _time
from dataclasses import asdict, dataclass, fields

import numpy as np

import body
import metrics
import model
import score

LOCO_TERMS = ("speed", "straight", "stability", "freq", "asym")
BODY_COLUMNS = (
    "body_ran",
    "body_speed_cmd",
    "body_speed_fwd",
    "body_straightness",
    "body_signed_straightness",
    "body_wall_time_s",
    "body_message",
    "loco_speed_term",
    "loco_straight_term",
    "loco_stability_term",
    "loco_freq_term",
    "loco_asym_term",
)


@dataclass(frozen=True)
class LocomotionConfig:
    """Parameters of the rhythm-gated simple-worm locomotion objective."""

    v_ref: float = 0.22  # L/s, synthetic 6-segment simple-worm speed ceiling at K=10, amp=6.3
    w_speed: float = 1.0
    w_straight: float = 1.0
    w_stability: float = 1.0
    w_freq: float = 2.0  # smooth penalty outside score_cfg.freq_band ([0.25, 0.60] Hz)
    w_asym: float = 0.0  # smooth D-V peak-asymmetry penalty above asym_tol (0 = off for v1 compatibility)
    asym_tol: float = 0.08  # free peak-asymmetry band [0, asym_tol]; production no-floor configs set 0
    f_max_hz: float = 1.0  # Stage-1 upper frequency gate (Hz); <= 0 disables hard upper cap
    speed_cap: float = 4.0  # upper bound on speed_term for fast wrong-way motion; None = no ceiling
    body_ends: str = "held"  # 'held' | 'zero'
    body_K: float = 10.0  # drag anisotropy ratio C_n / C_t (10 = agar)
    body_amp: float = body.AMP  # peak prescribed curvature (L^-1)
    check_unwrap: bool = False  # omit unwrap_flag by default so simple-worm evaluates short waves directly
    enforce_drift_flag: bool = True
    command_aggregate: str = "bottleneck"  # 'bottleneck' | 'sum'
    command_min_weight: float = 0.5
    ensemble_aggregate: str = "mean"  # 'mean' | 'worst'
    penalty: float = 1000.0

    def __post_init__(self):
        for name in ("v_ref", "w_speed", "w_straight", "w_stability", "w_freq", "w_asym", "asym_tol", "f_max_hz", "speed_cap", "body_K", "body_amp", "command_min_weight", "penalty"):
            val = getattr(self, name)
            if val is None and name == "speed_cap":
                continue
            if isinstance(val, (int, float, np.number)) and not isinstance(val, bool):
                object.__setattr__(self, name, float(val))

    def problems(self, score_cfg=None):
        """Return a list of validation error strings (empty when valid)."""
        out = []
        fin = lambda x: isinstance(x, (int, float, np.number)) and not isinstance(x, bool) and bool(np.isfinite(x))  # noqa: E731
        for name in ("w_speed", "w_straight", "w_stability", "w_freq", "w_asym", "f_max_hz"):
            if not (fin(getattr(self, name)) and getattr(self, name) >= 0.0):
                out.append(f"{name} must be finite and >= 0")
        if not (fin(self.asym_tol) and 0.0 <= self.asym_tol <= 1.0):
            out.append("asym_tol must be finite and in [0, 1]")
        for name in ("v_ref", "body_K", "body_amp", "penalty"):
            if not (fin(getattr(self, name)) and getattr(self, name) > 0.0):
                out.append(f"{name} must be finite and > 0")
        if self.speed_cap is not None and not (fin(self.speed_cap) and self.speed_cap >= 1.0):
            out.append("speed_cap must be finite and >= 1.0, or null for no ceiling")
        scfg = metrics.ScoreConfig() if score_cfg is None else score_cfg
        if fin(self.f_max_hz) and self.f_max_hz > 0.0 and self.f_max_hz < scfg.freq_band[1]:
            out.append(f"f_max_hz={self.f_max_hz} must be >= freq_band upper edge {scfg.freq_band[1]}")
        if self.body_ends not in body.ENDS:
            out.append(f"body_ends={self.body_ends!r} not in {body.ENDS}")
        if self.command_aggregate not in ("bottleneck", "sum"):
            out.append(f"command_aggregate={self.command_aggregate!r} not allowed")
        if self.ensemble_aggregate not in ("mean", "worst"):
            out.append(f"ensemble_aggregate={self.ensemble_aggregate!r} not allowed")
        if not (fin(self.command_min_weight) and 0.0 <= self.command_min_weight <= 1.0):
            out.append("command_min_weight must be in [0, 1]")
        if not isinstance(self.check_unwrap, bool):
            out.append("check_unwrap must be bool")
        if not isinstance(self.enforce_drift_flag, bool):
            out.append("enforce_drift_flag must be bool")
        if not out:
            upper = self.max_valid_objective(score_cfg)
            if np.isfinite(upper) and self.penalty <= upper:
                out.append(f"penalty={self.penalty} must exceed maximum valid J_c {upper:.3f}")
        return out

    def max_valid_objective(self, score_cfg=None):
        """Strict upper bound of J_c for a valid (non-failed) run. Infinite if a scored cap is null."""
        scfg = metrics.ScoreConfig() if score_cfg is None else score_cfg
        f_hi = min(metrics.F_MAX_HZ, self.f_max_hz) if self.f_max_hz > 0.0 else metrics.F_MAX_HZ
        f_max_dist = max(scfg.freq_band[0] - scfg.f_min_hz, f_hi - scfg.freq_band[1], 0.0)
        speed_bound = np.inf if self.speed_cap is None else float(self.speed_cap)
        stab_bound = np.inf if scfg.stability_cap is None else float(scfg.stability_cap)
        return float(
            self.w_speed * speed_bound
            + self.w_straight * 2.0
            + self.w_stability * stab_bound
            + self.w_freq * f_max_dist
            + self.w_asym * max(0.0, 1.0 - self.asym_tol)
        )

    def to_dict(self):
        return asdict(self)

    def to_json(self):
        return json.dumps(self.to_dict(), sort_keys=True, separators=(",", ":"))

    def hash(self):
        return hashlib.sha1(self.to_json().encode()).hexdigest()[:12]


def locomotion_config_from_dict(d, score_cfg=None):
    """Build ``LocomotionConfig`` from a dict, rejecting unknown keys and validating against ``score_cfg``."""
    bad = sorted(set(d) - {f.name for f in fields(LocomotionConfig)})
    if bad:
        raise ValueError(f"unknown LocomotionConfig key(s): {bad}")
    cfg = LocomotionConfig(**d)
    errs = cfg.problems(score_cfg)
    if errs:
        raise ValueError("invalid LocomotionConfig: " + "; ".join(errs))
    return cfg


def load_configs(path=None):
    """Load ``(ScoreConfig, LocomotionConfig)`` from a combined JSON file (keys 'score' and 'locomotion')."""
    if path is None:
        return metrics.ScoreConfig(ensemble_k=3, enforce_drift_flag=True, stability_weight=1.0), LocomotionConfig()
    raw = json.loads(open(path).read())
    bad = sorted(set(raw) - {"score", "locomotion"})
    if bad:
        raise ValueError(f"unknown top-level key(s) in {path}: {bad} (expected 'score' and/or 'locomotion')")
    score_cfg = metrics.config_from_dict(raw["score"]) if "score" in raw else metrics.ScoreConfig(ensemble_k=3, enforce_drift_flag=True, stability_weight=1.0)
    loco_cfg = locomotion_config_from_dict(raw["locomotion"], score_cfg=score_cfg) if "locomotion" in raw else LocomotionConfig()
    errs = score_cfg.problems() + loco_cfg.problems(score_cfg)
    if errs:
        raise ValueError("invalid locomotion config pair: " + "; ".join(errs))
    return score_cfg, loco_cfg


def signed_straightness(speed_cmd, straightness):
    """Signed straightness disp_cmd / path in [-1, +1] (+ = right way, - = wrong way, 0 = zero speed)."""
    v = score.as_float(speed_cmd)
    s = score.as_float(straightness)
    if not (np.isfinite(v) and np.isfinite(s)):
        return np.nan
    s = float(min(max(abs(s), 0.0), 1.0))
    if v == 0.0:
        return 0.0
    return float(np.copysign(s, v))


def stage1_failure(rec, loco_cfg=None):
    """Return a failure reason string if Stage 1 neural gates reject the row, else ''."""
    loco_cfg = LocomotionConfig() if loco_cfg is None else loco_cfg
    if rec.get("status") != "ok":
        return str(rec.get("status") or "status_error")
    if score.as_flag(rec.get("too_few_cycles")):
        return "too_few_cycles"
    if rec.get("classification") != "rhythm":
        return f"no_rhythm:{rec.get('classification')}"
    checks = [("alternation_flag", "alternation_lost"), ("harmonic_flag", "harmonic_flag")]
    if loco_cfg.check_unwrap:
        checks.append(("unwrap_flag", "unwrap_flag"))
    for flag, reason in checks:
        if score.as_flag(rec.get(flag)):
            return reason
    if loco_cfg.enforce_drift_flag:
        if "drift_flag" not in rec or "phase_drift_cycles" not in rec:
            raise ValueError("row missing drift columns (drift_flag, phase_drift_cycles)")
        if score.as_flag(rec.get("drift_flag")):
            return "drift_flag"
        if not np.isfinite(score.as_float(rec.get("phase_drift_cycles"))):
            return "undefined:stability"
    if loco_cfg.w_stability > 0.0:
        if "phase_drift_cycles" not in rec or "amp_drift_frac" not in rec:
            raise ValueError("row missing stability columns (phase_drift_cycles, amp_drift_frac)")
        pd = score.as_float(rec.get("phase_drift_cycles"))
        ad = score.as_float(rec.get("amp_drift_frac"))
        if not (np.isfinite(pd) and np.isfinite(ad)):
            return "undefined:stability"
    if loco_cfg.f_max_hz > 0.0 or loco_cfg.w_freq > 0.0:
        f = score.as_float(rec.get("frequency_hz"))
        if not np.isfinite(f):
            return "undefined:freq"
        if loco_cfg.f_max_hz > 0.0 and f > loco_cfg.f_max_hz:
            return "freq_too_high"
    if loco_cfg.w_asym > 0.0:
        if "pk_asym" not in rec:
            raise ValueError("row missing asymmetry column (pk_asym)")
        if not np.isfinite(score.as_float(rec.get("pk_asym"))):
            return "undefined:asym"
    return ""


def locomotion_terms(speed_cmd, straightness, rec, loco_cfg=None, score_cfg=None):
    """Unweighted (speed, straight, stability, freq, asym) terms for a passing run."""
    loco_cfg = LocomotionConfig() if loco_cfg is None else loco_cfg
    scfg = metrics.ScoreConfig() if score_cfg is None else score_cfg
    v = score.as_float(speed_cmd)
    s_dir = signed_straightness(v, straightness)
    if np.isfinite(v):
        speed_raw = max(0.0, 1.0 - v / loco_cfg.v_ref)
        speed_t = float(speed_raw if loco_cfg.speed_cap is None else min(speed_raw, loco_cfg.speed_cap))
    else:
        speed_t = np.nan
    straight_t = float(1.0 - s_dir) if np.isfinite(s_dir) else np.nan
    if loco_cfg.w_stability > 0.0:
        pd = score.as_float(rec.get("phase_drift_cycles"))
        ad = score.as_float(rec.get("amp_drift_frac"))
        if np.isfinite(pd) and np.isfinite(ad):
            stab_raw = pd + ad
            stab_t = float(stab_raw if scfg.stability_cap is None else min(stab_raw, float(scfg.stability_cap)))
        else:
            stab_t = np.nan
    else:
        stab_t = 0.0
    if loco_cfg.w_freq > 0.0:
        f = score.as_float(rec.get("frequency_hz"))
        freq_t = metrics.band_distance(f, scfg.freq_band) if np.isfinite(f) else np.nan
    else:
        freq_t = 0.0
    if loco_cfg.w_asym > 0.0:
        asym = score.as_float(rec.get("pk_asym"))
        asym_t = float(max(0.0, asym - loco_cfg.asym_tol)) if np.isfinite(asym) else np.nan
    else:
        asym_t = 0.0
    return {"speed": speed_t, "straight": straight_t, "stability": stab_t, "freq": freq_t, "asym": asym_t}


def _attach_body(rec, ran=False, speed_cmd=np.nan, command="AVB", straight=np.nan, body_wall_s=np.nan, message="", terms=None):
    v = score.as_float(speed_cmd)
    s = score.as_float(straight)
    s_dir = signed_straightness(v, s)
    v_fwd = (v if command == "AVB" else -v) if np.isfinite(v) else np.nan
    t = {} if terms is None else terms
    rec.update(
        body_ran=bool(ran),
        body_speed_cmd=v,
        body_speed_fwd=v_fwd,
        body_straightness=s,
        body_signed_straightness=s_dir,
        body_wall_time_s=score.as_float(body_wall_s),
        body_message=str(message or ""),
        loco_speed_term=score.as_float(t.get("speed", np.nan)),
        loco_straight_term=score.as_float(t.get("straight", np.nan)),
        loco_stability_term=score.as_float(t.get("stability", np.nan)),
        loco_freq_term=score.as_float(t.get("freq", np.nan)),
        loco_asym_term=score.as_float(t.get("asym", np.nan)),
    )


def evaluate_one(params, command, ic="rest", ic_seed=0, score_cfg=None, loco_cfg=None, body_fn=None):
    """Run Stage 1 ODE + gate, then Stage 2 simple-worm if passed.  Returns ``(rec, J_c, reason, terms)``."""
    score_cfg = metrics.ScoreConfig(ensemble_k=3, enforce_drift_flag=True, stability_weight=1.0) if score_cfg is None else score_cfg
    loco_cfg = LocomotionConfig() if loco_cfg is None else loco_cfg
    body_fn = body.body_test if body_fn is None else body_fn
    nan_terms = {k: np.nan for k in LOCO_TERMS}

    try:
        rec, sol = score._run(params, command, ic, ic_seed, score_cfg, embed_config=False, keep=True)
    except Exception as exc:  # noqa: BLE001
        rec = {"command": command, "ic": ic, "ic_seed": int(ic_seed), "status": "exception", "error": repr(exc)}
        _attach_body(rec, ran=False, command=command, message=f"stage1_exception:{type(exc).__name__}")
        return rec, float(loco_cfg.penalty), f"stage1_exception:{type(exc).__name__}", nan_terms

    reason = stage1_failure(rec, loco_cfg)
    if reason or sol is None:
        fail = reason or "no_solution"
        _attach_body(rec, ran=False, command=command, message=f"skipped:{fail}")
        return rec, float(loco_cfg.penalty), fail, nan_terms

    tb0 = _time.perf_counter()
    try:
        out = body_fn(
            sol.t,
            sol.y[: model.N],
            command,
            ends=loco_cfg.body_ends,
            K=loco_cfg.body_K,
            amp=loco_cfg.body_amp,
            window_ms=score_cfg.analysis_ms,
        )
    except Exception as exc:  # noqa: BLE001
        msg = f"body_exception:{type(exc).__name__}: {exc}"
        _attach_body(rec, ran=True, command=command, body_wall_s=_time.perf_counter() - tb0, message=msg)
        return rec, float(loco_cfg.penalty), f"body_exception:{type(exc).__name__}", nan_terms
    tb = _time.perf_counter() - tb0

    v = score.as_float(out.get("speed"))
    s = score.as_float(out.get("straightness"))
    msg = out.get("message", "")
    if not (np.isfinite(v) and np.isfinite(s)):
        _attach_body(rec, ran=True, speed_cmd=v, command=command, straight=s, body_wall_s=tb, message=msg or "non_finite_body")
        return rec, float(loco_cfg.penalty), "body_failed", nan_terms

    terms = locomotion_terms(v, s, rec, loco_cfg, score_cfg)
    if not all(np.isfinite(terms[k]) for k in LOCO_TERMS):
        bad = [k for k in LOCO_TERMS if not np.isfinite(terms[k])]
        _attach_body(rec, ran=True, speed_cmd=v, command=command, straight=s, body_wall_s=tb, message=msg, terms=terms)
        return rec, float(loco_cfg.penalty), f"undefined:{'+'.join(bad)}", terms

    Jc = float(
        loco_cfg.w_speed * terms["speed"]
        + loco_cfg.w_straight * terms["straight"]
        + loco_cfg.w_stability * terms["stability"]
        + loco_cfg.w_freq * terms["freq"]
        + loco_cfg.w_asym * terms["asym"]
    )
    if not np.isfinite(Jc):
        _attach_body(rec, ran=True, speed_cmd=v, command=command, straight=s, body_wall_s=tb, message=msg, terms=terms)
        return rec, float(loco_cfg.penalty), "undefined:J", terms

    _attach_body(rec, ran=True, speed_cmd=v, command=command, straight=s, body_wall_s=tb, message=msg, terms=terms)
    return rec, Jc, "", terms


def combine_commands(J_by_command, loco_cfg=None):
    """Combine per-command locomotion objectives {command: J_c} into candidate J."""
    loco_cfg = LocomotionConfig() if loco_cfg is None else loco_cfg
    vals = []
    for c in model.COMMANDS:
        v = score.as_float(J_by_command[c])
        vals.append(v if np.isfinite(v) else float(loco_cfg.penalty))
    if loco_cfg.command_aggregate == "bottleneck":
        return float(max(vals) + loco_cfg.command_min_weight * min(vals))
    if loco_cfg.command_aggregate == "sum":
        return float(sum(vals))
    raise ValueError(f"unknown command_aggregate {loco_cfg.command_aggregate!r}")


def objective(params, score_cfg=None, loco_cfg=None, ics=None, body_fn=None):
    """(J, details) for one parameter set under both commands.  Never raises; J is always finite."""
    score_cfg = metrics.ScoreConfig(ensemble_k=3, enforce_drift_flag=True, stability_weight=1.0) if score_cfg is None else score_cfg
    loco_cfg = LocomotionConfig() if loco_cfg is None else loco_cfg
    ics = score.default_ics(score_cfg.ensemble_k) if ics is None else list(ics)
    J_by_command, details = {}, {}
    for c in model.COMMANDS:
        try:
            ev = []
            for ic in ics:
                name, seed = (ic, 0) if isinstance(ic, str) else (ic[0], int(ic[1]))
                rec, Jc_ic, reason, terms = evaluate_one(params, c, ic=name, ic_seed=seed, score_cfg=score_cfg, loco_cfg=loco_cfg, body_fn=body_fn)
                ev.append({"J": Jc_ic, "failed": reason, "terms": terms, "record": rec})
            Jc = score.aggregate([e["J"] for e in ev], loco_cfg.ensemble_aggregate)
            worst = ev[int(np.argmax([e["J"] for e in ev]))]
            failed = [e["failed"] for e in ev if e["failed"]]
            reason = (failed[0] if len(ev) == 1 else f"{len(failed)}_of_{len(ev)}:{failed[0]}") if failed else ""
            details[c] = {"J": Jc, "failed": reason, "terms": worst["terms"], "record": worst["record"], "per_ic": ev}
        except Exception as exc:  # noqa: BLE001
            Jc = float(loco_cfg.penalty)
            details[c] = {"J": Jc, "failed": f"objective_exception:{type(exc).__name__}", "terms": {}, "record": {}, "per_ic": []}
        J_by_command[c] = Jc
    return combine_commands(J_by_command, loco_cfg), details
