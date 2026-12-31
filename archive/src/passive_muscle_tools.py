"""Simulation helpers that switch the muscle model: latching, recovery-free, or passive.

``mode`` is one of

* ``"latching"``  - original muscles (same reduced V-w equation as neurons);
* ``"no_w"``      - recovery variable held at 0, bistable current kept;
* ``"passive"``   - leak-only muscles, ``C dV/dt = g m1 (L - V) - I_syn - I_gap``
  (g_leak = g*m1 = 0.7 nS, the "matched leak" of the bistable-to-leaky homotopy).

Runs start from the exact rest state and use the reduced ``[V, w]`` system.
"""

import numpy as np
from scipy.integrate import solve_ivp

import network
import segment
from muscle_free_tools import configure_run  # noqa: F401  (re-exported)
from wave_tools import exact_rest_state

MODES = ("latching", "no_w", "passive")
SOLVER = dict(duration_ms=30000.0, sample_ms=5.0, max_step_ms=5.0, rtol=1e-3, atol=1e-6,
              transient_fraction=0.5)


def _muscle_kwargs(mode, muscles):
    if mode == "latching":
        return {}
    if mode == "no_w":
        return {"recovery_free_indices": muscles}
    if mode == "passive":
        return {"passive_indices": muscles}
    raise ValueError(f"unknown muscle mode {mode!r}")


def _integrate(rhs, initial, duration_ms, sample_ms, max_step_ms, rtol, atol):
    time = np.arange(0.0, duration_ms + 0.5 * sample_ms, sample_ms)
    sol = solve_ivp(lambda _, x: rhs(x), (0.0, duration_ms), initial, method="BDF", t_eval=time,
                    max_step=max_step_ms, rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.t, sol.y


def simulate_segment(branch, drive, mode="passive", ablated=None, *, duration_ms=30000.0,
                     sample_ms=5.0, max_step_ms=5.0, rtol=1e-3, atol=1e-6,
                     transient_fraction=0.5, keep_transient=False):
    """Return ``(time, voltage)`` for the 17-cell segment; time restarts at 0 after the transient."""
    current = segment.drive_along(branch, drive)
    extra = _muscle_kwargs(mode, segment.muscle_indices())
    time, state = _integrate(
        lambda x: segment.rhs_vw(x, current, ablated_indices=ablated, **extra),
        segment.reduced_rest_state(), duration_ms, sample_ms, max_step_ms, rtol, atol)
    voltage = state[: segment.N_CELLS]
    if keep_transient:
        return time, voltage
    cut = int(transient_fraction * time.size)
    return time[cut:] - time[cut], voltage[:, cut:]


def simulate_network(branch, drive, mode="passive", *, duration_ms=30000.0, sample_ms=10.0,
                     max_step_ms=2.5, rtol=1e-6, atol=1e-8):
    """Return the full ``(time, voltage)`` record for the 102-cell network (exact-rest start)."""
    current = network.drive_vector(IAVA=drive if branch == "AVA" else 0.0,
                                   IAVB=drive if branch == "AVB" else 0.0)
    extra = _muscle_kwargs(mode, network.muscle_indices())
    time, state = _integrate(lambda x: network.rhs_vw(x, current, **extra), exact_rest_state(),
                             duration_ms, sample_ms, max_step_ms, rtol, atol)
    return time, state[: network.N_CELLS]
