import numpy as np

import diff_network
import settings


def setup_function():
    settings.reset_defaults()
    diff_network.configure()


def test_exact_rest_state_has_reduced_network_shape():
    state = diff_network.exact_rest_state()
    assert state.shape == (2 * diff_network.N_CELLS,)
    np.testing.assert_allclose(state[: diff_network.N_CELLS], settings.L)
    np.testing.assert_allclose(state[diff_network.N_CELLS :], 0.0)


def test_whole_network_cubic_rhs_is_finite():
    state = diff_network.exact_rest_state()
    current = diff_network.drive_along("AVA", 5.0)
    derivative = diff_network.rhs(state, current)
    assert derivative.shape == state.shape
    assert np.all(np.isfinite(derivative))
