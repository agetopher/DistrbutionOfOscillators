"""Campaign metrics on synthetic travelling waves."""

import numpy as np
import pytest

from campaign import metrics

T = np.arange(0.0, 15000.0, 10.0)  # 15 s at 10 ms, as a post-transient window
F = 0.5  # Hz


def wave(lags_cycles, amp=10.0, dv_phase=0.5, offset=-60.0):
    """Dorsal/ventral traces (segments x time); segment s lags segment 0 by lags_cycles[s]."""
    lags = np.asarray(lags_cycles, dtype=float)[:, None]
    ph = 2 * np.pi * (F * T[None, :] / 1000.0 - lags)
    return offset + amp * np.cos(ph), offset + amp * np.cos(ph - 2 * np.pi * dv_phase)


def test_known_pa_recovered():
    for pa in (1.40, -0.9, 0.2):
        d, v = wave(np.linspace(0.0, pa, 6))
        m = metrics.wave_metrics(T, d, v)
        assert abs(m["pa_cycles"] - pa) < 0.01
        assert abs(m["frequency_hz"] - F) < 1e-3
        assert m["linearity_r2"] > 0.999
        assert m["ui"] < 1e-3
        assert not m["unwrap_flag"]
        assert m["mean_abs_dv_phase_dev"] < 1e-3


def test_ui_definition_on_irregular_wave():
    steps = np.array([0.1, 0.3, 0.2, 0.3, 0.1])
    d, v = wave(np.concatenate([[0.0], np.cumsum(steps)]))
    m = metrics.wave_metrics(T, d, v)
    assert abs(m["pa_cycles"] - 1.0) < 0.01
    assert m["ui"] == pytest.approx(np.std(steps / steps.sum()), abs=2e-3)
    assert metrics.undulatory_index([0.28] * 5) == pytest.approx(0.0, abs=1e-12)
    assert np.isnan(metrics.undulatory_index([0.0] * 5))


def test_unwrap_flag_fires_above_0p4():
    d, v = wave(np.array([0.0, 0.1, 0.2, 0.65, 0.75, 0.85]))  # one step of 0.45 cycles
    m = metrics.wave_metrics(T, d, v)
    assert m["unwrap_flag"]
    d, v = wave(np.array([0.0, 0.1, 0.2, 0.55, 0.65, 0.75]))  # largest step 0.35
    assert not metrics.wave_metrics(T, d, v)["unwrap_flag"]


def test_dv_phase_and_cycles():
    d, v = wave(np.linspace(0.0, 1.0, 6), dv_phase=0.3)
    m = metrics.wave_metrics(T, d, v)
    np.testing.assert_allclose(m["dv_phase_per_segment"], 0.3, atol=1e-3)
    assert m["mean_abs_dv_phase_dev"] == pytest.approx(0.2, abs=1e-3)
    assert m["cycle_cv"] < 0.01
    assert m["n_cycles"] in (7, 8)  # 0.5 Hz over 15 s
    assert m["dv_fundamental_pp_mv"] == pytest.approx(2 * 10 * 2 * np.sin(np.pi * 0.3), rel=0.02)


def test_flat_output_is_undefined_not_an_error():
    flat = np.full((6, T.size), -70.0)
    m = metrics.wave_metrics(T, flat, flat)
    assert np.isnan(m["frequency_hz"]) and np.isnan(m["pa_cycles"]) and m["dv_fundamental_pp_mv"] == 0.0


def test_classification():
    osc = -55.0 + 10.0 * np.cos(2 * np.pi * F * T / 1000.0)
    neurons = np.vstack([osc, osc])
    assert metrics.classify(T, neurons, 10.0)[0] == "rhythm"
    assert metrics.classify(T, neurons, 1.0)[0] == "silent"  # no D-V output, neurons below T on average
    assert metrics.classify(T, np.vstack([osc, np.full(T.size, -40.0)]), 1.0)[0] == "latched"
    assert metrics.classify(T, np.full((2, T.size), -70.0), 0.0)[0] == "silent"
