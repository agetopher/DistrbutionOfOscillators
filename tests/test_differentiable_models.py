from pathlib import Path
import runpy
import sys

import numpy as np
import pytest

import diff_segment
import functions
import settings


ROOT = Path(__file__).resolve().parents[1]
SMOOTH_GENERATOR = ROOT / "xppaut" / "generate_smooth_single_segment.py"
SMOOTH_ODE = ROOT / "xppaut" / "smooth_single_segment.ode"


def _piecewise_membrane(voltage):
    return np.select(
        [
            voltage > settings.H,
            voltage >= settings.T,
            voltage >= settings.L,
        ],
        [
            settings.m4 * (-voltage + settings.H),
            settings.m3 * (voltage - settings.H) * (voltage - settings.T),
            settings.m2 * (voltage - settings.L) * (voltage - settings.T),
        ],
        default=settings.m1 * (-voltage + settings.L),
    )


def setup_function():
    settings.reset_defaults()
    diff_segment.configure()


def test_cubic_gelu_rhs_is_finite_and_vectorized():
    state = diff_segment.rest_state()
    derivative = diff_segment.rhs(state, diff_segment.drive_along("AVA", 3.0))
    assert derivative.shape == state.shape
    assert np.all(np.isfinite(derivative))


def test_cubic_membrane_keeps_the_three_configured_roots():
    roots = np.array([settings.L, settings.T, settings.H])
    np.testing.assert_allclose(functions.f_diff(roots), 0.0, atol=1e-14)


def test_smooth_membrane_matches_piecewise_away_from_switches():
    voltage = np.array([-80.0, -75.0, -65.0, -55.0, -48.0, -42.0, -38.0, -30.0, -20.0])
    np.testing.assert_allclose(
        functions.f_smooth(voltage),
        _piecewise_membrane(voltage),
        rtol=0.0,
        atol=5e-6,
    )


def test_smooth_recovery_is_nonnegative_and_asymptotically_correct():
    voltage = np.array([-80.0, settings.T, -20.0])
    recovery = functions.smooth_winf(voltage)
    assert np.all(recovery >= 0.0)
    assert recovery[0] < 0.002
    assert abs(recovery[-1] - settings.beta * 25.0) < 0.003


def test_bistable_to_leak_homotopy_has_exact_endpoints():
    voltage = np.linspace(-80.0, -20.0, 13)
    np.testing.assert_allclose(
        functions.f_bistable_to_leak(voltage, 0.0),
        functions.f_smooth(voltage),
    )
    np.testing.assert_allclose(
        functions.f_bistable_to_leak(voltage, 1.0),
        functions.f_leak(voltage),
    )
    with pytest.raises(ValueError):
        functions.f_bistable_to_leak(voltage, 1.01)


def test_smooth_rhs_is_finite_and_vectorized():
    state = diff_segment.rest_state()
    derivative = diff_segment.rhs_smooth(
        state,
        diff_segment.drive_along("AVB", 2.5),
    )
    assert derivative.shape == state.shape
    assert np.all(np.isfinite(derivative))


def test_committed_smooth_xppaut_model_is_current():
    sys.path.insert(0, str(ROOT / "xppaut"))
    try:
        namespace = runpy.run_path(str(SMOOTH_GENERATOR), run_name="smooth_generator")
    finally:
        sys.path.pop(0)
    assert SMOOTH_ODE.read_text() == namespace["build_ode"]()


def test_smooth_xppaut_declares_active_smoothing_parameter():
    source = SMOOTH_ODE.read_text()
    assert f"par eps={functions.SMOOTH_WIDTH:g}" in source
    assert "sl(v)=0.5*(1+tanh((v-vl)/eps))" in source
    assert "winf(v)=0.5*beta*((v-vt)+sqrt((v-vt)^2+eps^2))" in source
