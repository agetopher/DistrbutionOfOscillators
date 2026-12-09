"""Steady-state stability metrics (phase_drift_cycles, amp_drift_frac, drift_flag), scorer term, and config compatibility."""

import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

import metrics
import model
import score
from metrics import ScoreConfig

ROOT = Path(__file__).resolve().parents[1]
T = np.arange(0.0, 20000.0, 10.0)  # 20 s at 10 ms
F = 0.5  # Hz


def synth_wave(phase_fn=None, amp_fn=None, dv_phase=0.5, offset=-60.0, t=T, f=F):
    """Whole-network voltages (cells x time) with configurable per-segment phase (cycles) and amplitude (mV)."""
    t_s = t / 1000.0
    V = np.full((model.N, t.size), -50.0)
    lags = np.linspace(0.0, 1.4, model.N_SEG)
    for s in range(model.N_SEG):
        phi_c = (f * t_s - lags[s]) if phase_fn is None else phase_fn(s, t_s, lags[s])
        amp = 10.0 if amp_fn is None else amp_fn(s, t_s)
        V[(model.CLASSES == 8) & (model.SEGMENT == s)] = offset + amp * np.cos(2.0 * np.pi * phi_c)
        V[(model.CLASSES == 9) & (model.SEGMENT == s)] = offset + amp * np.cos(2.0 * np.pi * (phi_c - dv_phase))
    return V


def _row_from_metrics(m):
    rec = {"status": "ok", "classification": m["classification"]}
    for k in score.FLOAT_METRICS:
        if k.startswith("phase_step_"):
            rec[k] = float(m["phase_steps_cycles"][int(k.split("_")[-1]) - 1])
        elif k in m:
            rec[k] = float(m[k])
        else:
            rec[k] = np.nan
    for k in score.FLAG_METRICS:
        rec[k] = bool(m[k])
    return rec


def test_steady_travelling_wave_has_zero_drift():
    m = metrics.run_metrics(T, synth_wave())
    assert m["phase_drift_cycles"] < 0.01
    assert m["amp_drift_frac"] < 0.01
    assert m["drift_flag"] is False


def test_frequency_mismatched_tail_segment_slipping():
    # Segment 5 slips by ~1.2 cycles across 20 s (~1.0 cycle across the 16 s sub-window center span)
    df = 1.0 / 16.0  # 0.0625 Hz -> 1.0 cycle across centers [2 s, 18 s]

    def phase_fn(s, t_s, lag):
        return (F + (df if s == 5 else 0.0)) * t_s - lag

    m = metrics.run_metrics(T, synth_wave(phase_fn=phase_fn))
    assert abs(m["phase_drift_cycles"] - 1.0) <= 0.15
    assert m["drift_flag"] is True


def test_back_and_forth_phase_modulation():
    # Segment 5 phase oscillates back and forth with zero net drift and ~0.7 cycle peak-to-peak excursion
    def phase_fn(s, t_s, lag):
        mod = 0.35 * np.sin(2.0 * np.pi * t_s / 20.0) if s == 5 else 0.0
        return F * t_s - lag + mod

    m = metrics.run_metrics(T, synth_wave(phase_fn=phase_fn))
    assert abs(m["phase_drift_cycles"] - 0.7) <= 0.15
    assert m["drift_flag"] is True


def test_exponentially_decaying_amplitude():
    def amp_fn(s, t_s):
        return 15.0 * np.exp(-t_s / 8.0)

    m = metrics.run_metrics(T, synth_wave(amp_fn=amp_fn))
    assert m["amp_drift_frac"] > 0.5
    cfg = ScoreConfig(stability_weight=1.0, enforce_drift_flag=False)
    rec = _row_from_metrics(m)
    term = score.stability_term(rec, cfg)
    assert np.isfinite(term) and term > 0.5
    J, reason, terms = score.command_objective(rec, "AVB", cfg)
    assert reason == "" and terms["stability"] == pytest.approx(term) and J > 0.5


def test_mid_window_silent_gap_fails_as_undefined_stability():
    def amp_fn(s, t_s):
        return np.where((t_s >= 7.0) & (t_s <= 13.0), 0.0, 10.0)

    m = metrics.run_metrics(T, synth_wave(amp_fn=amp_fn))
    assert np.isnan(m["phase_drift_cycles"])
    assert m["drift_flag"] is False
    rec = _row_from_metrics(m)
    cfg = ScoreConfig(stability_weight=1.0, enforce_drift_flag=True)
    J, reason, terms = score.command_objective(rec, "AVB", cfg)
    assert reason == "undefined:stability" and J == cfg.penalty and np.isnan(terms["stability"])
    # Under default ScoreConfig (stability_weight=0), NaN phase_drift_cycles does NOT fail
    J0, reason0, terms0 = score.command_objective(rec, "AVB", ScoreConfig())
    assert reason0 == "" and terms0["stability"] == 0.0 and np.isfinite(J0)


def test_backwards_compatibility_and_steady_state_config():
    # Old synthetic row without stability columns scores identically under default ScoreConfig()
    old_row = dict(status="ok", classification="rhythm", pa_cycles=1.0, frequency_hz=0.5, mean_abs_dv_phase_dev=0.1,
                   linearity_r2=0.9, ui_raw=0.2, too_few_cycles=False, alternation_flag=False, harmonic_flag=False,
                   unwrap_flag=False)
    J, reason, terms = score.command_objective(old_row, "AVB", ScoreConfig())
    assert reason == "" and terms["stability"] == 0.0 and J == pytest.approx(0.24 + 0.1 + 0.0 + 0.05)

    # Old row missing stability columns raises ValueError when stability_weight > 0 or enforce_drift_flag=True
    with pytest.raises(ValueError, match="stability"):
        score.command_objective(old_row, "AVB", ScoreConfig(stability_weight=1.0))
    with pytest.raises(ValueError, match="drift_flag"):
        score.command_objective({**old_row, "phase_drift_cycles": 0.1, "amp_drift_frac": 0.1}, "AVB",
                                ScoreConfig(stability_weight=1.0, enforce_drift_flag=True))

    # Old run.json config dict (without the new stability keys) loads cleanly via config_from_dict
    old_cfg_dict = json.loads((ROOT / "configs" / "score_even_weights.json").read_text())
    loaded_old = metrics.config_from_dict(old_cfg_dict)
    assert loaded_old.stability_weight == 0.0 and loaded_old.enforce_drift_flag is False
    assert loaded_old.stability_window_ms == 4000.0 and loaded_old.stability_step_ms == 500.0 and loaded_old.drift_limit == 0.5

    # Steady-state config file loads, matches expected dataclass dict, and validates penalty > max_valid_objective()
    ss_dict = json.loads((ROOT / "configs" / "score_steady_state.json").read_text())
    ss = metrics.config_from_dict(ss_dict)
    expected = ScoreConfig(ensemble_k=3, stability_weight=1.0, drift_limit=0.5, enforce_drift_flag=True)
    assert ss == expected and all(expected.to_dict()[k] == v for k, v in ss_dict.items())
    assert ss.penalty > ss.max_valid_objective()
    assert ss.stability_weight == 1.0 and ss.enforce_drift_flag is True

    # Drift flag enforcement and stability_cap behavior
    drifting = {**old_row, "phase_drift_cycles": 0.8, "amp_drift_frac": 0.1, "drift_flag": True}
    assert score.command_objective(drifting, "AVB", ss)[:2] == (ss.penalty, "drift_flag")
    capped_cfg = ScoreConfig(stability_weight=2.0, stability_cap=1.5, enforce_drift_flag=False)
    J_cap, r_cap, t_cap = score.command_objective({**old_row, "phase_drift_cycles": 3.0, "amp_drift_frac": 1.0, "drift_flag": True},
                                                  "AVB", capped_cfg)
    assert r_cap == "" and t_cap["stability"] == pytest.approx(1.5)
    assert J_cap == pytest.approx(J + 2.0 * 1.5)


def test_stability_config_hashes_and_validation():
    c = ScoreConfig()
    # Metric fields affect metric_hash only
    assert replace(c, drift_limit=0.25).metric_hash() != c.metric_hash()
    assert replace(c, drift_limit=0.25).objective_hash() == c.objective_hash()
    assert replace(c, stability_window_ms=3000.0).metric_hash() != c.metric_hash()
    assert replace(c, stability_step_ms=250.0).metric_hash() != c.metric_hash()
    # Objective fields affect objective_hash only
    assert replace(c, stability_weight=1.0).metric_hash() == c.metric_hash()
    assert replace(c, stability_weight=1.0).objective_hash() != c.objective_hash()
    assert replace(c, stability_cap=2.0).objective_hash() != c.objective_hash()
    assert replace(c, enforce_drift_flag=True).objective_hash() != c.objective_hash()
    # Coercion via model.parse_bool
    assert ScoreConfig(enforce_drift_flag="yes").enforce_drift_flag is True
    assert ScoreConfig(enforce_drift_flag="0").enforce_drift_flag is False
    with pytest.raises(ValueError):
        ScoreConfig(enforce_drift_flag="maybe")
    with pytest.raises(ValueError):
        ScoreConfig(stability_weight=-0.1)
    with pytest.raises(ValueError):
        ScoreConfig(stability_cap=0.0)
    with pytest.raises(ValueError):
        ScoreConfig(drift_limit=0.0)
    with pytest.raises(ValueError):
        ScoreConfig(stability_window_ms=-1.0)
    with pytest.raises(ValueError):
        ScoreConfig(stability_step_ms=0.0)


def test_low_frequency_steady_wave_has_no_leakage_drift():
    # 0.11 Hz over 20 s (~2.2 cycles): Hann-WLS eliminates DC/negative-frequency leakage (old Hann phasor gave ~0.15 cycles)
    m_nodet = metrics.run_metrics(T, synth_wave(f=0.11), ScoreConfig(detrend="none"))
    assert m_nodet["phase_drift_cycles"] < 0.01
    assert m_nodet["amp_drift_frac"] < 0.01
    assert m_nodet["drift_flag"] is False
    # Under default linear detrending, 0.25 Hz (lower edge of freq_band) stays < 0.01, and 0.11 Hz stays small (< 0.05, well below old ~0.15)
    m_band = metrics.run_metrics(T, synth_wave(f=0.25))
    assert m_band["phase_drift_cycles"] < 0.01 and m_band["amp_drift_frac"] < 0.01 and m_band["drift_flag"] is False
    m_lin = metrics.run_metrics(T, synth_wave(f=0.11))
    assert m_lin["phase_drift_cycles"] < 0.05 and m_lin["amp_drift_frac"] < 0.06 and m_lin["drift_flag"] is False


def test_amp_drift_uses_temporal_midpoint_on_nonuniform_grid():
    # Dense first half (0..10 s at 5 ms = 2000 pts), sparse second half (10..20 s at 40 ms = 250 pts)
    t_dense = np.arange(0.0, 10000.0, 5.0)
    t_sparse = np.arange(10000.0, 20000.0, 40.0)
    t_nonunif = np.concatenate([t_dense, t_sparse])
    # Amplitude is 10 mV for t < 10 s and 20 mV for t >= 10 s -> true |20 - 10| / 15 = 2/3
    # (An index-midpoint split at t ~ 5.6 s would smear 10 and 20 mV into half 2 and mis-estimate.)
    V = synth_wave(amp_fn=lambda s, t_s: np.where(t_s < 10.0, 10.0, 20.0), t=t_nonunif, f=0.5)
    m = metrics.run_metrics(t_nonunif, V)
    assert m["amp_drift_frac"] == pytest.approx(2.0 / 3.0, abs=0.03)


def test_max_valid_objective_exact_delta_and_csv_string_inputs():
    base = ScoreConfig()
    for w, cap in ((1.0, 4.0), (2.5, 1.5), (0.0, 10.0)):
        c = ScoreConfig(stability_weight=w, stability_cap=cap)
        assert c.max_valid_objective() - base.max_valid_objective() == pytest.approx(w * cap, abs=1e-12)

    # CSV-string inputs (as read by csv.DictReader)
    csv_row = dict(status="ok", classification="rhythm", pa_cycles="1.3", frequency_hz="0.5",
                   mean_abs_dv_phase_dev="0.05", linearity_r2="0.98", ui_raw="0.02",
                   too_few_cycles="False", alternation_flag="False", harmonic_flag="False",
                   unwrap_flag="False", phase_drift_cycles="0.25", amp_drift_frac="0.1", drift_flag="False")
    ss = ScoreConfig(stability_weight=1.0, enforce_drift_flag=True)
    J, reason, terms = score.command_objective(csv_row, "AVB", ss)
    assert reason == "" and terms["stability"] == pytest.approx(0.35)
    assert J == pytest.approx(0.0 + 0.05 + 0.0 + 0.5 * 0.02 + 5.0 * 0.02 + 1.0 * 0.35)
    assert score.command_objective({**csv_row, "drift_flag": "True"}, "AVB", ss)[:2] == (ss.penalty, "drift_flag")
    assert score.command_objective({**csv_row, "phase_drift_cycles": ""}, "AVB", ss)[:2] == (ss.penalty, "undefined:stability")
    assert score.command_objective({**csv_row, "amp_drift_frac": "nan"}, "AVB", ss)[:2] == (ss.penalty, "undefined:stability")


def test_enforce_drift_flag_with_zero_stability_weight_rejects_nan_and_missing():
    cfg = ScoreConfig(stability_weight=0.0, enforce_drift_flag=True)
    row = dict(status="ok", classification="rhythm", pa_cycles=1.3, frequency_hz=0.5, mean_abs_dv_phase_dev=0.05,
               linearity_r2=0.98, ui_raw=0.02, too_few_cycles=False, alternation_flag=False, harmonic_flag=False,
               unwrap_flag=False, phase_drift_cycles=np.nan, amp_drift_frac=0.05, drift_flag=False)
    J, reason, terms = score.command_objective(row, "AVB", cfg)
    assert reason == "undefined:phase_drift" and J == cfg.penalty and terms["stability"] == 0.0

    # Finite phase_drift_cycles with drift_flag=False passes cleanly
    J_ok, r_ok, _ = score.command_objective({**row, "phase_drift_cycles": 0.1}, "AVB", cfg)
    assert r_ok == "" and np.isfinite(J_ok)

    # Missing phase_drift_cycles raises ValueError when enforce_drift_flag=True
    no_pd = {k: v for k, v in row.items() if k != "phase_drift_cycles"}
    with pytest.raises(ValueError, match="phase_drift_cycles"):
        score.command_objective(no_pd, "AVB", cfg)
