import numpy as np
import settings

# Model Equations

# Synaptic Fatigue
def sf_vec(v, s):
    conditions = [
        (v > settings.L) & (s > 0),
        (v <= settings.L) & (s < 1)
    ]
    choices = [
        -settings.a*(v - settings.L),
        settings.b
    ]
    return np.select(conditions, choices)

# Vector of Neurons Internal dynamics
def f_vec(v):
    conditions = [
        v > settings.H, 
        v >= settings.T, 
        v >= settings.L
    ]
    choices = [
        settings.m4*(-v+settings.H), 
        settings.m3*(v-settings.H)*(v-settings.T), 
        settings.m2*(v-settings.L)*(v-settings.T)
    ]
    return np.select(conditions, choices, default=settings.m1*(-v+settings.L)).reshape(settings.numCells,)

# Slow recovery Variable
def w_inf_vec(v):
    conditions = [
        v > settings.T, 
    ]
    choices = [
        settings.beta*(v - settings.T)
    ]
    return np.select(conditions, choices, default=0).reshape(settings.numCells)

# Single neuron internal dynamics
def f(v):
    if (v > settings.H):
        return settings.m4*(-v+settings.H)
    elif (v >= settings.T):
        return settings.m3*(v-settings.H)*(v-settings.T)
    elif (v >= settings.L):
        return settings.m2*(v-settings.L)*(v-settings.T)
    else:
        return settings.m1*(-v+settings.L)

## Differentiable models

SMOOTH_WIDTH = 0.5  # mV; transition width for the smoothed-piecewise model


def f_diff(v):
    """Chris's cubic membrane rewrite, parameterized by the three roots."""
    return -0.001 * (v - settings.L) * (v - settings.T) * (v - settings.H)


def diff_winf(v):
    """Chris's GELU approximation to ``beta * max(v - T, 0)``."""
    shifted = v - settings.T
    return settings.beta * 0.5 * shifted * (
        1.0
        + np.tanh(
            np.sqrt(2.0 / np.pi)
            * (shifted + 0.044715 * shifted**3)
        )
    )


def _smooth_switch(v, threshold, width):
    """Smoothly transition from zero to one around ``threshold``."""
    if width <= 0.0:
        raise ValueError("smooth transition width must be positive")
    return 0.5 * (1.0 + np.tanh((v - threshold) / width))


def f_smooth(v, width=SMOOTH_WIDTH):
    """Smooth blend of the four established Yuval membrane branches.

    Each neighboring pair agrees in value at its switching voltage.  The
    sigmoid weights therefore remove the derivative jumps without replacing
    the branch geometry away from the transitions.
    """
    branch_1 = settings.m1 * (-v + settings.L)
    branch_2 = settings.m2 * (v - settings.L) * (v - settings.T)
    branch_3 = settings.m3 * (v - settings.H) * (v - settings.T)
    branch_4 = settings.m4 * (-v + settings.H)
    return (
        branch_1
        + _smooth_switch(v, settings.L, width) * (branch_2 - branch_1)
        + _smooth_switch(v, settings.T, width) * (branch_3 - branch_2)
        + _smooth_switch(v, settings.H, width) * (branch_4 - branch_3)
    )


def smooth_winf(v, width=SMOOTH_WIDTH):
    """Nonnegative smooth approximation to ``beta * max(v - T, 0)``."""
    if width <= 0.0:
        raise ValueError("smooth transition width must be positive")
    shifted = v - settings.T
    return 0.5 * settings.beta * (
        shifted + np.sqrt(shifted * shifted + width * width)
    )


def f_leak(v):
    """Purely leaky membrane current matched to the resting branch slope."""
    return settings.m1 * (settings.L - v)


def passive_leak_conductance():
    """Small-signal leak conductance (nS) of a passive membrane.

    Same "matched leak" as ``f_leak`` in the bistable-to-leaky homotopy: the
    resting-branch slope m1 of the intrinsic current, scaled by g.
    """
    return settings.g * settings.m1


def f_bistable_to_leak(v, leak_fraction, width=SMOOTH_WIDTH):
    """Continuous homotopy from the smooth bistable current to pure leak."""
    if not 0.0 <= leak_fraction <= 1.0:
        raise ValueError("leak_fraction must lie in [0, 1]")
    return (
        (1.0 - leak_fraction) * f_smooth(v, width=width)
        + leak_fraction * f_leak(v)
    )

r'''
Loss functions to consider
\distance^\alpha_0 * \kappa(s)^\alpha_1 * \var{\kapaa(s)_s)^{ -\apha_2} * \lambda^\alpha_3
\distance^\alpha_0  +  \kappa(s)^\alpha_1 * \var{\kapaa(s)_s) ^{ -\apha_2} * \lambda ^\alpha_3
'''
