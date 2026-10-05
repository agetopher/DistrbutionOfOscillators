"""Command-alternation simulation and wave readout on the 102-cell network.

Integrates the reduced ``[V, w]`` system block by block on a fixed time grid while the
AVA/AVB command switches, and reads the dorsal-muscle phase gradient of each block.
Also builds structured initial states (uniform rest, or segments staggered along the
single-segment limit cycle to bias the wave direction).
"""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.signal import find_peaks

import network
import segment
import settings

SEGMENT_SIZE = 17
N_SEGMENTS = 6

DEFAULT_PROTOCOL = [("AVB", 8000.0), ("AVA", 8000.0), ("AVB", 8000.0), ("AVA", 8000.0)]


def amps(D):
    """Normalise D to a (D_AVA, D_AVB) pair; a scalar drives both commands equally."""
    if np.isscalar(D):
        return float(D), float(D)
    da, db = D
    return float(da), float(db)


def drive_of(phase, D):
    """Per-cell injection vector for a protocol phase ('AVA', 'AVB' or 'BOTH')."""
    da, db = amps(D)
    return network.drive_vector(
        IAVA=da if phase in ("AVA", "BOTH") else 0.0,
        IAVB=db if phase in ("AVB", "BOTH") else 0.0,
    )


def simulate_protocol(protocol=DEFAULT_PROTOCOL, D=2.5, dt=20.0, x0=None, recovery_free=None):
    """Integrate through the drive sequence, carrying ``[V, w]`` across switches.

    Returns ``(t, V, IAVA, IAVB)``. ``recovery_free`` lists cells whose ``w`` is held at zero.
    """
    n = network.N_CELLS
    da, db = amps(D)
    total = sum(d for _, d in protocol)
    t = np.arange(0.0, total, dt)
    V = np.zeros((n, t.size))
    IA = np.zeros(t.size)
    IB = np.zeros(t.size)
    x = network.reduced_rest_state() if x0 is None else np.array(x0, float)
    t0 = 0.0
    for phase, dur in protocol:
        s, e = t0, t0 + dur
        mask = (t >= s) & (t < e)
        current = drive_of(phase, D)
        sol = solve_ivp(
            lambda tt, xx: network.rhs_vw(xx, current, recovery_free_indices=recovery_free),
            [s, e], x, method="BDF", t_eval=t[mask],
        )
        assert sol.success and sol.t.size == mask.sum(), (phase, sol.message)
        V[:, mask] = sol.y[:n]
        x = sol.y[:, -1]
        IA[mask] = da if phase in ("AVA", "BOTH") else 0.0
        IB[mask] = db if phase in ("AVB", "BOTH") else 0.0
        t0 = e
    return t, V, IA, IB


def period_ms(trace, dt, prominence=8.0):
    peaks, _ = find_peaks(trace, prominence=prominence)
    return float(np.median(np.diff(peaks)) * dt) if len(peaks) >= 3 else np.nan


def wave_gradient(t, V, s_ms, e_ms, dt, skip_ms=2000.0):
    """Dorsal-muscle phase lag per body row over one block.

    Lags are cross-correlation peaks within +-half a period versus the anterior-most row.
    Returns ``(lags, slope)``; slope > 0 means posterior lags anterior (A->P wave),
    slope < 0 a P->A wave, and nan if the block does not oscillate cleanly.
    """
    dorsal = np.where(network.classes == 8)[0]
    m = (t >= s_ms + skip_ms) & (t < e_ms)
    seg = V[dorsal][:, m]
    seg = seg - seg.mean(axis=1, keepdims=True)
    P = period_ms(seg[0], dt)
    if not np.isfinite(P):
        return np.full(len(dorsal), np.nan), np.nan
    maxlag = int(P / 2 / dt)
    ref = seg[0]
    center = len(ref) - 1
    lags = []
    for row in seg:
        c = np.correlate(row, ref, mode="full")
        window = c[center - maxlag: center + maxlag + 1]
        lags.append((int(np.argmax(window)) - maxlag) * dt)
    lags = np.array(lags, float)
    return lags, np.polyfit(np.arange(len(lags)), lags, 1)[0]


def uniform_rest_state():
    """Every cell at rest (V=L, w=0): no built-in phase or wave bias."""
    n = network.N_CELLS
    return np.concatenate([np.full(n, settings.L), np.zeros(n)])


def segment_limit_cycle(branch, drive, recovery_free_local, settle_ms=20000.0,
                        record_ms=6000.0, dt=5.0):
    """One period of the single-segment limit cycle as an array of ``[V, w]`` states.

    Returns ``(states, period_samples, dt)`` with ``states`` shaped ``(samples, 34)``
    and the first ``period_samples`` rows covering exactly one dorsal-muscle period.
    """
    current = segment.drive_along(branch, drive)
    t = np.arange(0.0, settle_ms + record_ms + 0.5 * dt, dt)
    network_cells = settings.numCells
    segment.configure()  # the vectorised membrane functions size themselves from numCells
    try:
        sol = solve_ivp(
            lambda _, x: segment.rhs_vw(x, current, recovery_free_indices=recovery_free_local),
            (0.0, t[-1]), segment.reduced_rest_state(), method="BDF", t_eval=t,
            max_step=dt, rtol=1e-6, atol=1e-8,
        )
    finally:
        settings.numCells = network_cells
    if not sol.success:
        raise RuntimeError(sol.message)
    keep = t >= settle_ms
    states = sol.y[:, keep].T
    dorsal = sol.y[: segment.N_CELLS][segment.CLASSES == 8].mean(axis=0)[keep]
    peaks, _ = find_peaks(dorsal, prominence=10.0)
    if len(peaks) < 2:
        raise RuntimeError("segment does not oscillate; cannot build a biased start")
    return states[peaks[0]:], int(round(np.median(np.diff(peaks)))), dt


def staggered_start(direction, cycle, lag_fraction=1.0 / 12.0, recovery_free=None):
    """Network state with segment k placed ``k * lag_fraction`` of a period along the cycle.

    ``direction='forward'`` starts each posterior segment earlier in the cycle than its
    anterior neighbour (an anterior-to-posterior wave); ``'backward'`` reverses that.
    """
    sign = {"forward": -1, "backward": +1}[direction]
    states, period, _ = cycle
    shift = int(round(lag_fraction * period))
    n_seg = segment.N_CELLS
    V = np.zeros(network.N_CELLS)
    w = np.zeros(network.N_CELLS)
    for k in range(N_SEGMENTS):
        state = states[(sign * k * shift) % period]
        V[k * n_seg:(k + 1) * n_seg] = state[:n_seg]
        w[k * n_seg:(k + 1) * n_seg] = state[n_seg:]
    if recovery_free is not None:
        w[np.asarray(recovery_free, dtype=int)] = 0.0
    return np.concatenate([V, w])
