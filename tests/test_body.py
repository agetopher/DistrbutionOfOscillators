"""Body mapping geometry (no FEniCS needed): positions, ends handling, scaling, window resampling."""

import numpy as np
import pytest

import body
import model


def test_positions():
    assert body.POSITIONS.shape == (18,) and np.allclose(np.diff(body.POSITIONS), 0.70 / 18)
    assert np.isclose(body.POSITIONS[0], 0.15 + 0.35 / 18) and np.isclose(body.POSITIONS[-1], 0.85 - 0.35 / 18)


def test_curvature_ends_and_scaling():
    rng = np.random.default_rng(0)
    dv = rng.normal(size=(18, 7))
    u = np.linspace(0, 1, body.N_ROD)
    held, zero = body.curvature(dv, "held"), body.curvature(dv, "zero")
    assert held.shape == (95, 7) and np.isclose(np.abs(held).max(), 6.3) and np.isclose(np.abs(zero).max(), 6.3)
    out = (u < 0.15) | (u > 0.85)
    assert np.allclose(held[u < 0.15], held[u < 0.15][0]) and np.allclose(held[u > 0.85], held[u > 0.85][0])  # end values extended
    assert np.all(zero[out] == 0) and np.all(np.abs(zero[~out]).max(axis=0) > 0)
    with pytest.raises(ValueError):
        body.curvature(dv, "bad")


def test_spline_passes_through_the_muscle_positions():
    dv = np.cumsum(np.ones((18, 1)), axis=0)  # 1..18
    a = body.curvature(dv, "held", amp=18.0)
    u = np.linspace(0, 1, body.N_ROD)
    for j in (0, 5, 17):
        k = np.argmin(np.abs(u - body.POSITIONS[j]))
        assert abs(a[k, 0] - dv[j, 0]) < 0.5  # nearest rod point to muscle j carries about D_j - V_j


def test_dv_signal_window_and_order():
    t = np.arange(0.0, 30001.0, 10.0)
    V = np.zeros((model.N, t.size))
    V[model.CLASSES == 8] = 2.0
    V[model.CLASSES == 9] = 0.5
    dv = body.dv_signal(t, V)
    assert dv.shape == (18, 400) and np.allclose(dv, 1.5)
    V[np.flatnonzero(model.CLASSES == 8)[0]] = t  # first dorsal muscle ramps; window starts at 10 s
    assert np.isclose(body.dv_signal(t, V)[0, 0], 10000.0 - 0.5)


def test_body_test_without_simple_worm_is_nan(monkeypatch):
    import sys
    monkeypatch.setitem(sys.modules, "simple_worm", None)
    monkeypatch.setitem(sys.modules, "simple_worm.controls", None)
    r = body.body_test(np.arange(0.0, 30001.0, 10.0), np.zeros((model.N, 3001)), "AVB")
    assert np.isnan(r["speed"]) and "unavailable" in r["message"]
