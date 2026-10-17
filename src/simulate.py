"""The canonical simulation protocol as one function: exact rest, BDF, rtol 1e-6, atol 1e-8, max step 2.5 ms, 30 s."""

import numpy as np
from scipy.integrate import solve_ivp
from threadpoolctl import threadpool_info, threadpool_limits

from model import System

DURATION_MS, SAMPLE_MS, MAX_STEP_MS, RTOL, ATOL = 30000.0, 10.0, 2.5, 1e-6, 1e-8


def simulate(p, command, ic="rest", ic_seed=0, duration_ms=DURATION_MS, sample_ms=SAMPLE_MS, x0=None):
    """Integrate one run; returns the ``solve_ivp`` solution (``sol.t`` in ms, ``sol.y`` = [V, w, (kappa)] x time).

    BLAS is limited to one thread (reproducibility: the summation order can change an irregular run).
    ``x0`` overrides the initial state.  ``sol.blas_threads`` records the BLAS thread count used.
    """
    system = System(p, command)
    t = np.arange(0.0, duration_ms + 0.5 * sample_ms, sample_ms)
    x0 = system.initial_state(ic, ic_seed) if x0 is None else x0
    with threadpool_limits(limits=1), np.errstate(all="ignore"):
        sol = solve_ivp(system.rhs, (0.0, duration_ms), x0, method="BDF", t_eval=t, max_step=MAX_STEP_MS,
                        rtol=RTOL, atol=ATOL, jac=system.jac)
        counts = [i["num_threads"] for i in threadpool_info() if i.get("user_api") == "blas"]
        sol.blas_threads = int(max(counts)) if counts else 0  # measured inside the limit
    return sol
