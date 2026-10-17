"""Cubic/GELU variant of the reduced 102-cell whole-animal model."""

import numpy as np

from functions import diff_winf, f_diff
import network
import settings


N_CELLS = network.N_CELLS


def configure():
    """Attach the shared 102-cell circuit to the scalar settings."""
    network.configure()


def drive_along(branch, amplitude):
    """Return a class-targeted current for one command branch."""
    if branch == "AVA":
        return network.drive_vector(IAVA=amplitude)
    if branch == "AVB":
        return network.drive_vector(IAVB=amplitude)
    raise ValueError(f"unknown command branch: {branch!r}")


def exact_rest_state():
    """Return the reduced state with all cells at the scalar rest voltage."""
    return np.concatenate(
        [np.full(N_CELLS, settings.L), np.zeros(N_CELLS)]
    )


def rhs(state, current):
    """Reduced whole-animal dynamics using the cubic/GELU neuron model."""
    voltage = state[:N_CELLS]
    recovery = state[N_CELLS:]
    gating = 1.0 / (
        1.0 + np.exp(-settings.k_syn * (voltage - settings.V_th))
    )
    excitatory = (
        settings.G_syne
        * (network.E_CONN @ gating)
        * (voltage - settings.E_syne)
    )
    inhibitory = (
        settings.G_syni
        * (network.I_CONN @ gating)
        * (voltage - settings.E_syni)
    )
    voltage_difference = voltage[:, None] - voltage[None, :]
    gap = settings.G_gap * (
        network.GJ_CONN * voltage_difference
    ).sum(axis=1)
    voltage_dot = (
        settings.g * f_diff(voltage)
        - recovery
        - excitatory
        - inhibitory
        - gap
        + current
    ) / settings.C
    recovery_dot = (diff_winf(voltage) - recovery) / settings.tau_w
    return np.concatenate([voltage_dot, recovery_dot])
