"""Shared AVA-master command simulation on the 102-cell network."""

import numpy as np
from scipy.integrate import solve_ivp

import network
import settings
from meng_command import MengCommand


DEFAULT_COMMAND = MengCommand()


DEFAULT_PULSE = (15000.0, 25000.0)


def ava_protocol(t_ms, command=DEFAULT_COMMAND, pulse=DEFAULT_PULSE):
    """Tonic AVA activity with one imposed phasic event."""
    return command.ava_phasic if pulse[0] <= t_ms < pulse[1] else command.ava_tonic


def _joint_rhs(t_ms, state, command, pulse):
    network_state = state[:-1]
    slow_state = state[-1]
    ava = ava_protocol(t_ms, command, pulse)
    iava, iavb = command.currents(ava, slow_state)
    current = network.drive_vector(IAVA=iava, IAVB=iavb)
    network_derivative = network.rhs_vw(network_state, current)
    slow_derivative = command.slow_derivative_per_ms(ava, slow_state)
    return np.concatenate([network_derivative, [slow_derivative]])


def simulate(
    command=DEFAULT_COMMAND,
    pulse=DEFAULT_PULSE,
    tf=45000.0,
    dt=20.0,
    conductances=None,
    k_syn=None,
):
    """Integrate the command filter and network as one ODE system.

    ``conductances`` may override one or more of ``G_syne``, ``G_syni``, and
    ``G_gap`` for sensitivity experiments. Connectivity remains unchanged.
    """
    settings.reset_defaults()
    network.configure()
    if k_syn is not None:
        settings.k_syn = float(k_syn)
    if conductances is not None:
        allowed = {'G_syne', 'G_syni', 'G_gap'}
        unknown = set(conductances) - allowed
        if unknown:
            raise ValueError(f'Unknown conductance overrides: {sorted(unknown)}')
        for name, value in conductances.items():
            setattr(settings, name, float(value))

    t_eval = np.arange(0.0, tf + 0.5 * dt, dt)
    initial = np.concatenate([network.reduced_rest_state(), [command.slow_tonic]])
    solution = solve_ivp(
        lambda t, x: _joint_rhs(t, x, command, pulse),
        (0.0, tf),
        initial,
        method='BDF',
        t_eval=t_eval,
        max_step=50.0,
        rtol=1e-5,
        atol=1e-7,
    )
    if not solution.success:
        raise RuntimeError(solution.message)

    voltage = solution.y[:settings.numCells]
    slow = solution.y[-1]
    ava = np.array([ava_protocol(t, command, pulse) for t in solution.t])
    iava, iavb = command.currents(ava, slow)
    return solution.t, voltage, ava, slow, iava, iavb
