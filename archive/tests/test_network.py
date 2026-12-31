import numpy as np

import network
import settings


def setup_function():
    settings.reset_defaults()
    network.configure()


def test_command_drives_expected_full_network_classes():
    current = network.drive_vector(IAVA=2.0, IAVB=3.0)
    expected = np.zeros(network.N_CELLS)
    expected[np.isin(network.classes, network.AVA_CLASSES)] += 2.0
    expected[np.isin(network.classes, network.AVB_CLASSES)] += 3.0

    np.testing.assert_array_equal(current, expected)


def test_reduced_full_network_rhs_is_finite():
    derivative = network.rhs_vw(
        network.reduced_rest_state(),
        network.drive_vector(IAVB=3.0),
    )

    assert derivative.shape == (2 * network.N_CELLS,)
    assert np.all(np.isfinite(derivative))


def test_recovery_free_muscles_hold_w_and_leave_neuron_dynamics_unchanged():
    current = network.drive_vector(IAVA=3.0)
    muscles = network.muscle_indices()
    assert set(network.classes[muscles]) == {8, 9}

    n = network.N_CELLS
    state = network.reduced_rest_state()
    state[n:] = 5.0
    control = network.rhs_vw(state, current)
    free = network.rhs_vw(state, current, recovery_free_indices=muscles)

    assert np.all(free[n:][muscles] == 0.0)
    neurons = np.setdiff1d(np.arange(n), muscles)
    np.testing.assert_array_equal(free[n:][neurons], control[n:][neurons])
    np.testing.assert_array_equal(free[:n], control[:n])
