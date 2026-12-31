"""Tests for the ground-up 3-layer loss function: 18-muscle waveform metrics, mid_amp_ratio,
new objective terms/hinges/caps, bottleneck command aggregation, config validation, and run_de parity."""

import csv
import dataclasses
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import analyze_solution as an  # noqa: E402
import metrics  # noqa: E402
import model  # noqa: E402
import run_de  # noqa: E402
import score  # noqa: E402
from metrics import ScoreConfig  # noqa: E402

T_FRAC = np.arange(0.0, 20000.0, 10.0)  # 20 s at 10 ms
F_FRAC = 0.268  # Hz -> 5.36 cycles (non-integer cycle count!)


def _voltage_from_dv18(dv18, base=-60.0):
    """Build whole-network voltage array (102 x time) whose 18 raw muscle pairs D_j - V_j equal ``dv18``."""
    dv18 = np.asarray(dv18, dtype=float)
    assert dv18.shape[0] == 18
    V = np.full((model.N, dv18.shape[1]), -50.0)
    V[model.CLASSES == 8] = base + 0.5 * dv18
    V[model.CLASSES == 9] = base - 0.5 * dv18
    return V


def _pair_wave(fn, lags_cycles=None, f=F_FRAC, t=T_FRAC):
    """Evaluate ``fn(theta, j)`` across all 18 muscle pairs (segment-major), returning (18, time)."""
    if lags_cycles is None:
        lags_cycles = np.linspace(0.0, 0.8, 6)
    t_s = t / 1000.0
    out = np.empty((18, t.size), dtype=float)
    for j in range(18):
        s = j // 3
        theta = 2.0 * np.pi * (f * t_s - lags_cycles[s])
        out[j] = fn(theta, j)
    return out


# ----------------------------------------------------------------------------- 1. 18-muscle waveform metrics

def test_wls_harmonics_and_waveform_accuracy_at_fractional_cycles():
    A = 10.0  # mV amplitude per muscle pair (20 mV p-p >> MIN_PP_MV)

    # Pure sine: exact WLS at f = 0.268 Hz (5.36 cycles)
    dv_sine = _pair_wave(lambda th, j: A * np.cos(th))
    s_exact = metrics.waveform_shape_metrics(T_FRAC, dv_sine, F_FRAC)
    assert s_exact["dc_h1"] < 1e-10
    assert s_exact["h2_h1"] < 1e-10
    assert s_exact["h3_h1"] < 1e-10
    assert s_exact["pk_asym"] < 1e-3

    # End-to-end run_metrics on pure sine (with detrend="none" for exact f, and default detrend="linear")
    m_sine_nodet = metrics.run_metrics(T_FRAC, _voltage_from_dv18(dv_sine), ScoreConfig(detrend="none"))
    assert m_sine_nodet["dc_h1"] < 1e-4 and m_sine_nodet["h2_h1"] < 1e-4 and m_sine_nodet["h3_h1"] < 1e-4
    assert m_sine_nodet["pk_asym"] < 1e-3
    m_sine_lin = metrics.run_metrics(T_FRAC, _voltage_from_dv18(dv_sine))
    assert m_sine_lin["dc_h1"] < 1e-2 and m_sine_lin["pk_asym"] < 1e-2

    # Pure sine + DC offset (0.25 * A): dc_h1 == 0.25, pk_asym < 1e-3 (DC does NOT leak into pk_asym!)
    dv_dc = _pair_wave(lambda th, j: A * (np.cos(th) + 0.25))
    s_dc = metrics.waveform_shape_metrics(T_FRAC, dv_dc, F_FRAC)
    assert s_dc["dc_h1"] == pytest.approx(0.25, abs=1e-10)
    assert s_dc["h2_h1"] < 1e-10 and s_dc["h3_h1"] < 1e-10
    assert s_dc["pk_asym"] < 1e-3
    # Verify run_metrics with default detrend="linear" does NOT erase DC offset on raw 18 pairs
    m_dc = metrics.run_metrics(T_FRAC, _voltage_from_dv18(dv_dc))
    assert m_dc["dc_h1"] == pytest.approx(0.25, abs=5e-3)
    assert m_dc["pk_asym"] < 5e-3

    # Symmetric square-like: tanh(3.5 cos theta) -> odd harmonics only (h3_h1 > 0.20, dc/h2 ~ 0, pk_asym < 1e-3)
    # At integer cycles (0.5 Hz, 10 cycles): dc_h1 and h2_h1 < 1e-6; at 5.36 cycles (0.268 Hz), 5th+ odd harmonic
    # Hann sidelobe gives tiny ~2e-6 leakage into h2_h1 while staying < 1e-5.
    dv_sq_int = _pair_wave(lambda th, j: A * np.tanh(3.5 * np.cos(th)), f=0.5)
    s_sq_int = metrics.waveform_shape_metrics(T_FRAC, dv_sq_int, 0.5)
    assert s_sq_int["dc_h1"] < 1e-6
    assert s_sq_int["h2_h1"] < 1e-6
    assert s_sq_int["h3_h1"] > 0.20
    assert s_sq_int["pk_asym"] < 1e-3

    dv_sq = _pair_wave(lambda th, j: A * np.tanh(3.5 * np.cos(th)))
    s_sq = metrics.waveform_shape_metrics(T_FRAC, dv_sq, F_FRAC)
    assert s_sq["dc_h1"] < 1e-6
    assert s_sq["h2_h1"] < 1e-5
    assert s_sq["h3_h1"] > 0.20
    assert s_sq["pk_asym"] < 1e-3

    # Sawtooth: cos(theta) + 0.20 sin(2 theta) -> h2_h1 == 0.20, dc ~ 0, pk_asym < 1e-2
    dv_saw = _pair_wave(lambda th, j: A * (np.cos(th) + 0.20 * np.sin(2.0 * th)))
    s_saw = metrics.waveform_shape_metrics(T_FRAC, dv_saw, F_FRAC)
    assert s_saw["dc_h1"] < 1e-6
    assert s_saw["h2_h1"] == pytest.approx(0.20, abs=1e-6)
    assert s_saw["pk_asym"] < 1e-2

    # Zero-mean peak-asymmetric: cos(theta) + 0.20 cos(2 theta) -> h2_h1 == 0.20, pk_asym == 0.20!
    dv_asym = _pair_wave(lambda th, j: A * (np.cos(th) + 0.20 * np.cos(2.0 * th)))
    s_asym = metrics.waveform_shape_metrics(T_FRAC, dv_asym, F_FRAC)
    assert s_asym["dc_h1"] < 1e-6
    assert s_asym["h2_h1"] == pytest.approx(0.20, abs=1e-6)
    assert s_asym["pk_asym"] == pytest.approx(0.20, abs=1e-3)
    assert 0.0 <= s_asym["pk_asym"] <= 1.0


def test_opposite_sign_muscle_dc_caught_by_18_pairs_despite_segment_sum_cancellation():
    A = 10.0
    # Inside every segment, muscle 0 has +0.6*A DC, muscle 1 has -0.6*A DC, muscle 2 has 0 DC.
    # The 6-segment sum has ZERO DC offset, while the 18-pair metric catches mean(|dc|)/h1 = 0.4!
    offsets = (0.6, -0.6, 0.0)
    dv18 = _pair_wave(lambda th, j: A * (np.cos(th) + offsets[j % 3]))
    V = _voltage_from_dv18(dv18)
    d6, v6 = metrics.muscle_traces(V)
    seg_dv = d6 - v6
    dc6, _, _, _ = metrics._hann_wls_harmonics(T_FRAC, seg_dv, F_FRAC)
    assert np.max(np.abs(dc6)) < 1e-12  # 6-segment DC cancels identically to 0

    s = metrics.waveform_shape_metrics(T_FRAC, dv18, F_FRAC)
    assert s["dc_h1"] == pytest.approx(0.40, abs=1e-10)
    assert s["pk_asym"] < 1e-3
    m = metrics.run_metrics(T_FRAC, V)
    assert m["dc_h1"] == pytest.approx(0.40, abs=5e-3)


def test_waveform_and_mid_amp_guards_return_nan():
    # Flat signal
    flat = np.full((model.N, T_FRAC.size), -70.0)
    m = metrics.run_metrics(T_FRAC, flat)
    for k in ("dc_h1", "pk_asym", "h2_h1", "h3_h1", "mid_amp_ratio"):
        assert np.isnan(m[k]), k

    # Short time (< 9 samples, since Hann zeroes both endpoints leaving < 7 nonzero weights),
    # non-positive f, NaN f, coarse Nyquist aliasing (rank < 7), sub-threshold amplitude
    dv18 = _pair_wave(lambda th, j: 10.0 * np.cos(th))
    for bad_t, bad_f in ((T_FRAC[:7], F_FRAC), (T_FRAC[:8], F_FRAC), (T_FRAC, 0.0), (T_FRAC, -0.5), (T_FRAC, np.nan)):
        s = metrics.waveform_shape_metrics(bad_t, dv18[:, :bad_t.size], bad_f)
        assert all(np.isnan(v) for v in s.values())
    # Explicit _hann_wls_harmonics check at n=8 and coarse Nyquist aliasing (dt=100 ms, f=2.5 Hz -> rank < 7)
    res_n8 = metrics._hann_wls_harmonics(T_FRAC[:8], dv18[:, :8], F_FRAC)
    assert all(np.all(np.isnan(arr)) for arr in res_n8)
    t_coarse = np.arange(0.0, 2000.0, 100.0)  # dt=100 ms (fs=10 Hz); at f=2.5 Hz, 2f=5 Hz aliases to DC and 3f=7.5 Hz to f
    dv_coarse = _pair_wave(lambda th, j: 10.0 * np.cos(th), f=2.5, t=t_coarse)
    res_alias = metrics._hann_wls_harmonics(t_coarse, dv_coarse, 2.5)
    assert all(np.all(np.isnan(arr)) for arr in res_alias)
    assert all(np.isnan(v) for v in metrics.waveform_shape_metrics(t_coarse, dv_coarse, 2.5).values())

    tiny = _pair_wave(lambda th, j: 0.1 * np.cos(th))  # 2*h1 = 0.2 < MIN_PP_MV (0.5)
    s_tiny = metrics.waveform_shape_metrics(T_FRAC, tiny, F_FRAC)
    assert all(np.isnan(v) for v in s_tiny.values())


# ----------------------------------------------------------------------------- 2. mid_amp_ratio

def test_mid_amp_ratio():
    def run_with_seg_amps(amps):
        dv18 = _pair_wave(lambda th, j: 10.0 * amps[j // 3] * np.cos(th))
        return metrics.run_metrics(T_FRAC, _voltage_from_dv18(dv18), ScoreConfig(detrend="none"))["mid_amp_ratio"]

    assert run_with_seg_amps([1, 1, 1, 1, 1, 1]) == pytest.approx(1.0, abs=1e-3)
    assert run_with_seg_amps([0, 1, 1, 1, 1, 1]) == pytest.approx(1.0, abs=1e-3)
    assert run_with_seg_amps([1, 1, 1, 1, 1, 0]) == pytest.approx(1.0, abs=1e-3)
    assert run_with_seg_amps([1, 1, 0.1, 1, 1, 1]) == pytest.approx(0.1, abs=1e-3)
    r = run_with_seg_amps([1, 0.4, 0.8, 0.6, 0.5, 1])
    assert r == pytest.approx(0.4, abs=1e-3) and 0.0 <= r <= 1.0


# ----------------------------------------------------------------------------- 3. Term hinges, caps, and ui_tol

def _valid_row(**overrides):
    row = dict(
        status="ok", classification="rhythm",
        pa_cycles=0.80, frequency_hz=0.40, mean_abs_dv_phase_dev=0.02, linearity_r2=0.99,
        ui_raw=0.05,
        phase_step_1=0.16, phase_step_2=0.16, phase_step_3=0.16, phase_step_4=0.16, phase_step_5=0.16,
        phase_drift_cycles=0.05, amp_drift_frac=0.02,
        dc_h1=0.02, pk_asym=0.03, h2_h1=0.01, h3_h1=0.01, mid_amp_ratio=0.80,
        too_few_cycles=False, alternation_flag=False, harmonic_flag=False, unwrap_flag=False, drift_flag=False,
    )
    row.update(overrides)
    return row


def test_ui_tol_hinge_cap_and_gating():
    cfg = ScoreConfig(ui_gate="abs_pa_floor", ui_pa_floor=0.2, ui_tol=0.08, ui_cap=0.4)
    # Active at |P/A| = 0.55 (and -0.55): hinge at 0.08, capped at 0.4
    assert score.ui_term({"pa_cycles": 0.55, "ui_raw": 0.075}, "AVB", cfg) == 0.0
    assert score.ui_term({"pa_cycles": 0.55, "ui_raw": 0.08}, "AVB", cfg) == 0.0
    assert score.ui_term({"pa_cycles": 0.55, "ui_raw": 0.20}, "AVB", cfg) == pytest.approx(0.12)
    assert score.ui_term({"pa_cycles": -0.55, "ui_raw": 0.20}, "AVA", cfg) == pytest.approx(0.12)
    assert score.ui_term({"pa_cycles": 0.55, "ui_raw": 0.90}, "AVB", cfg) == pytest.approx(0.40)
    # Gated off below |P/A| = 0.20
    assert score.ui_term({"pa_cycles": 0.19, "ui_raw": 0.35}, "AVB", cfg) == 0.0
    assert score.ui_term({"pa_cycles": -0.10, "ui_raw": 0.35}, "AVA", cfg) == 0.0
    # max_outside: outside band still returns exact ui_cap; inside band applies ui_tol
    cfg_mo = ScoreConfig(ui_gate="max_outside", ui_tol=0.08, ui_cap=0.4, pa_bands={"AVB": (0.60, 0.95), "AVA": (-0.90, -0.45)})
    assert score.ui_term({"pa_cycles": 0.20, "ui_raw": 0.01}, "AVB", cfg_mo) == pytest.approx(0.40)
    assert score.ui_term({"pa_cycles": 0.75, "ui_raw": 0.20}, "AVB", cfg_mo) == pytest.approx(0.12)


def test_wrong_step_dc_asym_mid_amp_terms():
    cfg = ScoreConfig(wrong_step_weight=3.0, dc_weight=2.0, dc_tol=0.05, dc_cap=2.0,
                      asym_weight=2.0, asym_tol=0.08, mid_amp_weight=2.0, mid_amp_floor=0.25)

    # wrong_step_term
    avb_bad = {f"phase_step_{i + 1}": v for i, v in enumerate([-0.10, 0.25, 0.25, 0.25, 0.10])}
    ava_bad = {f"phase_step_{i + 1}": v for i, v in enumerate([0.10, -0.25, -0.25, -0.25, -0.10])}
    avb_ok = {f"phase_step_{i + 1}": v for i, v in enumerate([0.15, 0.15, 0.15, 0.15, 0.15])}
    ava_ok = {f"phase_step_{i + 1}": v for i, v in enumerate([-0.15, -0.15, -0.15, -0.15, -0.15])}
    assert score.wrong_step_term(avb_bad, "AVB", cfg) == pytest.approx(0.10)
    assert score.wrong_step_term(ava_bad, "AVA", cfg) == pytest.approx(0.10)
    assert score.wrong_step_term(avb_ok, "AVB", cfg) == 0.0
    assert score.wrong_step_term(ava_ok, "AVA", cfg) == 0.0
    assert np.isnan(score.wrong_step_term({**avb_ok, "phase_step_3": np.nan}, "AVB", cfg))

    # dc_term
    assert score.dc_term({"dc_h1": 0.04}, cfg) == 0.0
    assert score.dc_term({"dc_h1": 0.05}, cfg) == 0.0
    assert score.dc_term({"dc_h1": 0.25}, cfg) == pytest.approx(0.20)
    assert score.dc_term({"dc_h1": 5.0}, cfg) == pytest.approx(2.0)
    assert np.isnan(score.dc_term({"dc_h1": ""}, cfg))

    # asym_term
    assert score.asym_term({"pk_asym": 0.07}, cfg) == 0.0
    assert score.asym_term({"pk_asym": 0.20}, cfg) == pytest.approx(0.12)
    assert np.isnan(score.asym_term({"pk_asym": "nan"}, cfg))

    # mid_amp_term
    assert score.mid_amp_term({"mid_amp_ratio": 0.30}, cfg) == 0.0
    assert score.mid_amp_term({"mid_amp_ratio": 0.25}, cfg) == 0.0
    assert score.mid_amp_term({"mid_amp_ratio": 0.10}, cfg) == pytest.approx(0.15)
    assert np.isnan(score.mid_amp_term({"mid_amp_ratio": None}, cfg))

    # Weight == 0 returns 0.0 even when columns are absent
    zero = ScoreConfig()
    assert score.wrong_step_term({}, "AVB", zero) == 0.0
    assert score.dc_term({}, zero) == 0.0
    assert score.asym_term({}, zero) == 0.0
    assert score.mid_amp_term({}, zero) == 0.0

    # End-to-end command_objective weighting
    row = _valid_row(
        phase_step_1=-0.10, phase_step_2=0.25, phase_step_3=0.25, phase_step_4=0.25, phase_step_5=0.10,
        dc_h1=0.25, pk_asym=0.20, mid_amp_ratio=0.10,
        pa_cycles=0.75, frequency_hz=0.40, mean_abs_dv_phase_dev=0.0, linearity_r2=1.0, ui_raw=0.0,
        phase_drift_cycles=0.0, amp_drift_frac=0.0,
    )
    gu = metrics.config_from_dict(json.loads((ROOT / "configs" / "score_ground_up.json").read_text()))
    Jc, reason, terms = score.command_objective(row, "AVB", gu)
    assert reason == ""
    assert Jc == pytest.approx(3.0 * 0.10 + 2.0 * 0.20 + 2.0 * 0.12 + 2.0 * 0.15)


# ----------------------------------------------------------------------------- 4. Backward compat, config & validation

def test_backward_compatibility_and_ground_up_config():
    legacy_row = dict(
        status="ok", classification="rhythm", pa_cycles=1.0, frequency_hz=0.5,
        mean_abs_dv_phase_dev=0.1, linearity_r2=0.9, ui_raw=0.2,
        too_few_cycles=False, alternation_flag=False, harmonic_flag=False, unwrap_flag=False,
    )
    J, reason, terms = score.command_objective(legacy_row, "AVB", ScoreConfig())
    assert reason == ""
    assert J == pytest.approx(0.24 + 0.1 + 0.0 + 0.05)
    for k in ("stability", "wrong_step", "dc", "asym", "mid_amp"):
        assert terms[k] == 0.0

    # Production config loads, validates, and matches exact dataclass dict
    gu_dict = json.loads((ROOT / "configs" / "score_ground_up.json").read_text())
    gu = metrics.config_from_dict(gu_dict)
    assert gu.validate() == [] and gu.problems() == []
    assert gu_dict == gu.to_dict()
    assert gu.penalty > gu.max_valid_objective()
    assert gu.command_aggregate == "bottleneck" and gu.command_min_weight == 0.5
    assert gu.pa_bands == {"AVA": (-0.90, -0.45), "AVB": (0.60, 0.95)}
    assert gu.weights == (1.5, 1.0, 0.5, 0.5, 3.0)
    assert (gu.ui_gate, gu.ui_pa_floor, gu.ui_tol, gu.ui_cap) == ("abs_pa_floor", 0.2, 0.08, 0.4)
    assert (gu.wrong_step_weight, gu.dc_weight, gu.dc_tol, gu.dc_cap) == (3.0, 2.0, 0.05, 2.0)
    assert (gu.asym_weight, gu.asym_tol, gu.mid_amp_weight, gu.mid_amp_floor) == (2.0, 0.08, 2.0, 0.25)

    # Scoring a legacy row missing new columns raises clear ValueError under score_ground_up.json
    with pytest.raises(ValueError):
        score.command_objective(legacy_row, "AVB", gu)
    full = _valid_row()
    for col, cfg_kw in (
        ("phase_step_3", dict(wrong_step_weight=1.0)),
        ("dc_h1", dict(dc_weight=1.0)),
        ("pk_asym", dict(asym_weight=1.0)),
        ("mid_amp_ratio", dict(mid_amp_weight=1.0)),
    ):
        missing_row = {k: v for k, v in full.items() if k != col}
        with pytest.raises(ValueError, match=col):
            score.command_objective(missing_row, "AVB", ScoreConfig(**cfg_kw))


def test_config_validation_hashes_and_max_valid_objective():
    base = ScoreConfig()
    # All 11 new fields are objective-only: metric_hash unchanged, objective_hash changes
    for kw in (
        dict(ui_tol=0.05), dict(wrong_step_weight=1.0), dict(dc_weight=1.0), dict(dc_tol=0.1), dict(dc_cap=1.5),
        dict(asym_weight=1.0), dict(asym_tol=0.1), dict(mid_amp_weight=1.0), dict(mid_amp_floor=0.3),
        dict(command_aggregate="bottleneck"), dict(command_min_weight=0.25),
    ):
        c = dataclasses.replace(base, **kw)
        assert c.metric_hash() == base.metric_hash(), kw
        assert c.objective_hash() != base.objective_hash(), kw

    # Exact max_valid_objective delta
    c_new = ScoreConfig(wrong_step_weight=3.0, dc_weight=2.0, dc_cap=1.5, asym_weight=2.0, asym_tol=0.1,
                        mid_amp_weight=2.0, mid_amp_floor=0.3)
    expected_delta = 3.0 * (5.0 * 0.4) + 2.0 * 1.5 + 2.0 * 0.9 + 2.0 * 0.3
    assert c_new.max_valid_objective() - base.max_valid_objective() == pytest.approx(expected_delta, abs=1e-12)

    # Invalid parameter values rejected
    for bad in (
        dict(ui_tol=-0.01), dict(wrong_step_weight=-1.0), dict(dc_weight=-1.0), dict(dc_tol=-0.01),
        dict(dc_cap=0.0), dict(asym_weight=-1.0), dict(asym_tol=-0.01), dict(asym_tol=1.01),
        dict(mid_amp_weight=-1.0), dict(mid_amp_floor=-0.01), dict(mid_amp_floor=1.01),
        dict(command_aggregate="median"), dict(command_min_weight=-0.1), dict(command_min_weight=1.1),
    ):
        with pytest.raises(ValueError):
            ScoreConfig(**bad)


# ----------------------------------------------------------------------------- 5. Bottleneck & run_de parity

def test_combine_commands_sum_and_bottleneck():
    cfg_sum = ScoreConfig(command_aggregate="sum")
    cfg_bn = ScoreConfig(command_aggregate="bottleneck", command_min_weight=0.5)

    assert score.combine_commands({"AVB": 0.1, "AVA": 0.8}, cfg_sum) == pytest.approx(0.90)
    assert score.combine_commands({"AVB": 0.1, "AVA": 0.8}, cfg_bn) == pytest.approx(0.85)
    assert score.combine_commands({"AVB": 1000.0, "AVA": 0.2}, cfg_bn) == pytest.approx(1000.1)
    assert score.combine_commands({"AVB": 1000.0, "AVA": 0.8}, cfg_bn) == pytest.approx(1000.4)
    assert score.combine_commands({"AVB": 1000.0, "AVA": 1000.0}, cfg_bn) == pytest.approx(1500.0)
    assert (score.combine_commands({"AVB": 1000.0, "AVA": 0.2}, cfg_bn)
            < score.combine_commands({"AVB": 1000.0, "AVA": 0.8}, cfg_bn)
            < score.combine_commands({"AVB": 1000.0, "AVA": 1000.0}, cfg_bn))
    # Non-finite value replaced with penalty
    assert score.combine_commands({"AVB": np.nan, "AVA": 0.2}, cfg_bn) == pytest.approx(1000.1)
    assert run_de.combine({"AVB": [0.1, 0.1], "AVA": [0.8, 0.8]}, cfg_bn) == pytest.approx(0.85)
    # Unknown command_aggregate raises ValueError explicitly
    from types import SimpleNamespace
    with pytest.raises(ValueError, match="unknown command_aggregate"):
        score.combine_commands({"AVB": 0.1, "AVA": 0.8}, SimpleNamespace(command_aggregate="median", penalty=1000.0))


def test_rerun_rejects_missing_new_metric_columns_unless_forced():
    cfg = ScoreConfig(duration_ms=3000.0, analysis_ms=2000.0, ensemble_k=1)
    row = score.score(model.Params(), "AVB", config=cfg)
    legacy = {k: v for k, v in row.items() if k not in ("dc_h1", "pk_asym", "h2_h1", "h3_h1", "mid_amp_ratio")}
    with pytest.raises(ValueError, match="missing metric column"):
        score.rerun(legacy, config=cfg, force=False)
    re_row, _ = score.rerun(legacy, config=cfg, force=True)
    assert score.metrics_equal(row, re_row)
    for col in ("dc_h1", "pk_asym", "h2_h1", "h3_h1", "mid_amp_ratio"):
        assert col in re_row


def test_run_de_and_analyze_parity_with_ground_up_config(tmp_path):
    gu = metrics.config_from_dict(json.loads((ROOT / "configs" / "score_ground_up.json").read_text()))
    short_gu = dataclasses.replace(gu, duration_ms=6000.0, analysis_ms=4000.0, ensemble_k=1, enforce_drift_flag=False)

    X = np.vstack([run_de.default_x()])
    out_de = tmp_path / "de_run"
    out_de.mkdir()
    r = run_de.Runner(out_de, short_gu, workers=2)
    J_de, _ = r.evaluate(X)
    r.pool.shutdown()
    r.fh.close()

    J_obj, details = score.objective(run_de.decode(X[0]), short_gu)
    assert J_obj < short_gu.penalty
    assert details["AVA"]["J"] != details["AVB"]["J"]
    assert J_de[0] == J_obj
    # Check evals.csv has all 5 new metric columns
    rows = list(csv.DictReader(open(out_de / "evals.csv")))
    assert len(rows) == 2
    for col in ("dc_h1", "pk_asym", "h2_h1", "h3_h1", "mid_amp_ratio"):
        assert col in rows[0], col

    # Also verify parity under command_aggregate="sum" on the same short config (distinct from bottleneck!)
    short_sum = dataclasses.replace(short_gu, command_aggregate="sum")
    out_sum = tmp_path / "de_sum"
    out_sum.mkdir()
    r2 = run_de.Runner(out_sum, short_sum, workers=2)
    J_de_sum, _ = r2.evaluate(X)
    r2.pool.shutdown()
    r2.fh.close()
    J_obj_sum = score.objective(run_de.decode(X[0]), short_sum)[0]
    assert J_de_sum[0] == J_obj_sum and J_obj_sum != J_obj

    # Verify analyze_solution J_baseline matches score.objective under bottleneck config
    gen_dir = tmp_path / "an_point"
    gen_dir.mkdir()
    np.savez(gen_dir / "gen_0000.npz", population=X, energies=J_de, best_x=X[0], best_J=J_de[0], generation=0)
    (gen_dir / "run.json").write_text(json.dumps({"config": short_gu.to_dict()}))
    out_an = tmp_path / "an_out"
    an.main(["--point", str(gen_dir / "gen_0000.npz:0"), "--tests", "baseline", "--body", "none",
             "--out", str(out_an), "--workers", "2"])
    info = json.loads((out_an / "run_baseline.json").read_text())
    assert info["J_baseline"] == J_obj


def test_resume_preserves_phase2_evals_header_without_ground_up_cols(tmp_path):
    new_cols = {"dc_h1", "pk_asym", "h2_h1", "h3_h1", "mid_amp_ratio"}
    phase2_cols = [c for c in ["generation", "member", *run_de.NAMES, "J_c", "failed", *score.ROW_COLUMNS] if c not in new_cols]
    evals = tmp_path / "evals.csv"
    with open(evals, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=phase2_cols)
        w.writeheader()
        w.writerow({c: "rhythm" if c == "classification" else "0" for c in phase2_cols})
    cfg = ScoreConfig(duration_ms=3000.0, analysis_ms=2000.0, ensemble_k=1)
    r = run_de.Runner(tmp_path, cfg, workers=1, generation=1)
    r.evaluate(run_de.default_x()[None, :])
    r.pool.shutdown()
    r.fh.close()
    raw = list(csv.reader(open(evals)))
    assert raw[0] == phase2_cols and all(len(row) == len(phase2_cols) for row in raw)



def test_ui_gate_smooth_is_cliff_free_and_matches_exact_ui_above_floor():
    cfg = ScoreConfig(ui_gate="smooth", ui_pa_floor=0.45, ui_tol=0.08, ui_cap=0.4)

    # Above floor (|P/A| = 0.75 and -0.45 >= 0.45): equals exact ui_raw hinge for both AVB and AVA
    steps_tail = [0.04, 0.04, 0.04, 0.23, 0.40]
    rec_tail = {f"phase_step_{k+1}": s for k, s in enumerate(steps_tail)}
    rec_tail.update(pa_cycles=sum(steps_tail), ui_raw=metrics.undulatory_index(steps_tail))
    assert np.isclose(score.ui_term(rec_tail, "AVB", cfg), rec_tail["ui_raw"] - 0.08, atol=1e-12)

    steps_ava = [-0.45 * f for f in (0.05, 0.05, 0.05, 0.30, 0.55)]
    rec_ava = {f"phase_step_{k+1}": s for k, s in enumerate(steps_ava)}
    rec_ava.update(pa_cycles=sum(steps_ava), ui_raw=metrics.undulatory_index(steps_ava))
    assert np.isclose(score.ui_term(rec_ava, "AVA", cfg), rec_ava["ui_raw"] - 0.08, atol=1e-12)

    # Continuous non-zero ui_term across the regime boundary |P/A| = +-0.45 (both signs)
    rel = np.array([0.05, 0.05, 0.05, 0.30, 0.55])
    for sgn, cmd in ((1.0, "AVB"), (-1.0, "AVA")):
        vals = [score.ui_term({f"phase_step_{k+1}": float(sgn * pa * rel[k]) for k in range(5)}, cmd, cfg)
                for pa in (0.449, 0.450, 0.451)]
        assert vals[1] > 0.05  # strictly above hinge
        assert abs(vals[1] - vals[0]) < 1e-3 and abs(vals[2] - vals[1]) < 1e-3

    # Finite (not NaN) even when P/A == 0.0
    steps_zero = [-0.30, 0.30, 0.0, 0.0, 0.0]
    rec_zero = {f"phase_step_{k+1}": s for k, s in enumerate(steps_zero)}
    expected = min(max(0.0, float(np.std(steps_zero)) / 0.45 - 0.08), 0.4)
    assert np.isclose(score.ui_term(rec_zero, "AVB", cfg), expected, atol=1e-12)

    # NaN phase step propagates to undefined:ui -> penalty through command_objective
    rec_nan = {
        "status": "ok", "classification": "rhythm", "pa_cycles": 0.6, "frequency_hz": 0.4,
        "linearity_r2": 0.99, "mean_abs_dv_phase_dev": 0.02, "ui_raw": 0.05,
        "phase_step_1": 0.15, "phase_step_2": np.nan, "phase_step_3": 0.15, "phase_step_4": 0.15, "phase_step_5": 0.15,
    }
    J_nan, reason_nan, _ = score.command_objective(rec_nan, "AVB", cfg)
    assert J_nan == cfg.penalty and reason_nan == "undefined:ui"

    # Validation & missing columns
    with pytest.raises(ValueError, match="ui_pa_floor"):
        ScoreConfig(ui_gate="smooth", ui_pa_floor=0.0)
    with pytest.raises(ValueError, match="phase step columns"):
        score.command_objective({"status": "ok"}, "AVB", cfg)

    # Production smooth config loads, validates, preserves metric_hash, and updates objective_hash
    raw = json.loads((Path(__file__).resolve().parents[1] / "configs/score_ground_up_smooth.json").read_text())
    cfg_prod = metrics.config_from_dict(raw)
    cfg_prev = metrics.config_from_dict(json.loads((Path(__file__).resolve().parents[1] / "configs/score_ground_up.json").read_text()))
    assert cfg_prod.validate() == []
    assert cfg_prod.to_dict() == raw
    assert cfg_prod.metric_hash() == cfg_prev.metric_hash()
    assert cfg_prod.objective_hash() != cfg_prev.objective_hash()
    assert cfg_prod.ui_gate == "smooth" and cfg_prod.ui_pa_floor == 0.45
    assert (cfg_prod.ui_tol, cfg_prod.dc_tol, cfg_prod.asym_tol) == (0.08, 0.05, 0.08)


def test_nofloor_smooth_config_scores_ui_dc_and_asym_from_zero():
    raw = json.loads((Path(__file__).resolve().parents[1] / "configs/score_ground_up_smooth_nofloor.json").read_text())
    cfg = metrics.config_from_dict(raw)
    cfg_old = metrics.config_from_dict(json.loads((Path(__file__).resolve().parents[1] / "configs/score_ground_up_smooth.json").read_text()))
    assert cfg.validate() == []
    assert cfg.to_dict() == raw
    assert cfg.metric_hash() == cfg_old.metric_hash()
    assert cfg.objective_hash() != cfg_old.objective_hash()
    assert (cfg.ui_tol, cfg.dc_tol, cfg.asym_tol) == (0.0, 0.0, 0.0)
    assert (cfg.ui_cap, cfg.dc_cap, cfg.stability_cap) == (None, None, None)
    assert (cfg.ui_pa_floor, cfg.mid_amp_floor) == (0.45, 0.25)
    assert not np.isfinite(cfg.max_valid_objective())

    # Dead zones and ceilings removed: small values score from zero, large values keep growing.
    steps = [0.07, 0.11, 0.15, 0.19, 0.23]
    rec_ui = {f"phase_step_{i + 1}": s for i, s in enumerate(steps)}
    rec_ui.update(pa_cycles=sum(steps), ui_raw=metrics.undulatory_index(steps))
    assert rec_ui["ui_raw"] < 0.08
    assert score.ui_term(rec_ui, "AVB", cfg) == pytest.approx(rec_ui["ui_raw"])
    assert score.ui_term(rec_ui, "AVB", cfg_old) == 0.0
    rec_ui_hi = {f"phase_step_{i + 1}": s for i, s in enumerate([-0.30, 0.30, 0.0, 0.0, 0.0])}
    ui_hi = float(np.std([-0.30, 0.30, 0.0, 0.0, 0.0])) / 0.45
    assert ui_hi > 0.4
    assert score.ui_term(rec_ui_hi, "AVB", cfg) == pytest.approx(ui_hi)
    assert score.dc_term({"dc_h1": 0.04}, cfg) == pytest.approx(0.04)
    assert score.dc_term({"dc_h1": 5.0}, cfg) == pytest.approx(5.0)
    assert score.dc_term({"dc_h1": 5.0}, cfg_old) == pytest.approx(2.0)
    assert score.stability_term({"phase_drift_cycles": 0.4, "amp_drift_frac": 1.8}, cfg) == pytest.approx(2.2)
    assert score.asym_term({"pk_asym": 0.07}, cfg) == pytest.approx(0.07)
    assert score.mid_amp_term({"mid_amp_ratio": 0.30}, cfg) == 0.0
    with pytest.raises(ValueError, match="max_outside"):
        ScoreConfig(ui_gate="max_outside", ui_cap=None)
