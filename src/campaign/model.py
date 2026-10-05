"""Right-hand side and simulation for one campaign run (wraps ``network.rhs_vw``).

State: ``[V (N), w (N)]`` and, only when g_B or g_A > 0, ``kappa (6)`` appended.

Proprioception (vectorized; same equations as experiments/mechanism_matrix/proprioception_network.py):
    tau_b dkappa_s/dt = (mean dorsal muscle V - mean ventral muscle V)_s - kappa_s
    DB(s) += g_B kappa_{s-1}, VB(s) -= g_B kappa_{s-1}   (s > 0)
    DA(s) += g_A kappa_{s+1}, VA(s) -= g_A kappa_{s+1}   (s < 5)
With gating, B terms are active only under AVB and A terms only under AVA.
"""

from contextlib import contextmanager

import numpy as np
from scipy.integrate import solve_ivp

import network
import settings
from wave_tools import exact_rest_state

DURATION_MS, SAMPLE_MS, MAX_STEP_MS, RTOL, ATOL = 30000.0, 10.0, 2.5, 1e-6, 1e-8


@contextmanager
def configured(setup):
    """Install ``setup.settings_overrides`` into ``settings``; restore the previous values on exit."""
    keys = list(setup.settings_overrides)
    saved = {k: getattr(settings, k, None) for k in keys}
    try:
        for k, v in setup.settings_overrides.items():
            setattr(settings, k, v)
        yield
    finally:
        for k, v in saved.items():
            setattr(settings, k, v)


def make_rhs(setup):
    """f(t, x) for ``solve_ivp``.  Must be called (and integrated) inside ``configured(setup)``."""
    N = network.N_CELLS
    current, kw = setup.current, setup.rhs_kwargs
    M = setup.proprio_matrix
    if M is None:
        return lambda _, x: network.rhs_vw(x, current, **kw)
    R, tau_b = setup.kappa_readout, setup.tau_b

    def rhs(_, x):
        y, kappa = x[: 2 * N], x[2 * N:]
        return np.concatenate([network.rhs_vw(y, current + M @ kappa, **kw), (R @ y[:N] - kappa) / tau_b])

    return rhs


PERTURB_MV = 1e-6


def parse_ic(ic, ic_seed=0):
    """Canonical (name, seed): 'rest' (seed 0) | 'rand' | 'perturb' with a seed; 'randK' means ('rand', K)."""
    if ic == "rest":
        return "rest", 0  # the seed is ignored: one canonical identity for the exact rest state
    if ic in ("rand", "perturb"):
        return ic, int(ic_seed)
    if isinstance(ic, str) and ic.startswith("rand") and ic[4:].isdigit():
        return "rand", int(ic[4:])
    raise ValueError(f"unknown ic {ic!r}")


def initial_state(setup, ic="rest", ic_seed=0, perturb_mv=PERTURB_MV):
    """Initial state, reproducible from (ic, ic_seed).

    'rest' = exact scalar rest (seed unused); 'rand' = voltages uniform in [L, H] from
    ``default_rng(ic_seed)`` (as the 10/5 scripts, 'randK' == ('rand', K)); 'perturb' = rest voltages
    plus uniform(-1, 1) * ``perturb_mv`` from ``default_rng(ic_seed)``.
    """
    name, seed = parse_ic(ic, ic_seed)
    x = exact_rest_state()
    if name == "rand":
        rng = np.random.default_rng(seed)
        x[: network.N_CELLS] = rng.uniform(settings.DEFAULTS["L"], settings.DEFAULTS["H"], network.N_CELLS)
    elif name == "perturb":
        rng = np.random.default_rng(seed)
        x[: network.N_CELLS] += perturb_mv * rng.uniform(-1.0, 1.0, network.N_CELLS)
    if setup.proprio_matrix is not None:
        x = np.concatenate([x, np.zeros(setup.proprio_matrix.shape[1])])
    return x


def simulate(setup, ic="rest", duration_ms=DURATION_MS, sample_ms=SAMPLE_MS, fast=False, ic_seed=0):
    """Integrate one run (BDF, rtol 1e-6, atol 1e-8, max step 2.5 ms).  Returns the ``solve_ivp`` solution.

    ``fast=False`` (default): ``network.rhs_vw`` with scipy's finite-difference Jacobian, the exact
    10/5 code path.  ``fast=True``: ``FastSystem`` (same equations, analytic Jacobian), several times
    faster but not bit-identical.  Call under ``blas_single_thread()`` for reproducible results.
    """
    t = np.arange(0.0, duration_ms + 0.5 * sample_ms, sample_ms)
    with configured(setup):
        if fast:
            system = FastSystem(setup)
            fun, jac = system.rhs, system.jac
        else:
            fun, jac = make_rhs(setup), None
        return solve_ivp(fun, (0.0, duration_ms), initial_state(setup, ic, ic_seed), method="BDF", t_eval=t,
                         max_step=MAX_STEP_MS, rtol=RTOL, atol=ATOL, jac=jac)


@contextmanager
def blas_single_thread():
    """Limit BLAS/OpenMP to one thread.

    The 10/5 reference CSVs were produced by joblib workers with one BLAS thread each; with more
    threads the summation order changes and the AVA control span moves (measured 10/5 code,
    AVA control: 1 thread -0.2124, 2 threads -0.2195, default threads -0.2878).
    """
    from threadpoolctl import threadpool_limits

    with threadpool_limits(limits=1):
        yield


class FastSystem:
    """Same equations as ``make_rhs`` (network.rhs_vw + proprioception) with an analytic Jacobian.

    Floating-point operation order differs from ``network.rhs_vw``, so trajectories agree only to
    solver tolerance, not bit-for-bit.  Build it inside ``configured(setup)`` (reads ``settings``).
    """

    def __init__(self, setup):
        s = settings
        N = network.N_CELLS
        self.N = N
        self.C, self.g = s.C, s.g
        self.L, self.T, self.H = s.L, s.T, s.H
        self.m1, self.m2, self.m3, self.m4 = s.m1, s.m2, s.m3, s.m4
        self.k, self.Vth = s.k_syn, s.V_th
        self.Ee, self.Ei = s.E_syne, s.E_syni
        self.beta, self.tau_w = s.beta, s.tau_w
        self.Ge = s.G_syne * np.asarray(s.E_conn, dtype=float)
        self.Gi = s.G_syni * np.asarray(s.I_conn, dtype=float)
        self.Gg = s.G_gap * np.asarray(s.GJ_conn, dtype=float)
        self.Gg_row = self.Gg.sum(axis=1)
        self.current = setup.current
        kw = setup.rhs_kwargs
        self.active = np.ones(N, dtype=bool)  # cells with the bistable intrinsic current
        self.has_w = np.ones(N, dtype=bool)  # cells whose w evolves
        if kw.get("passive_indices") is not None:
            p = np.asarray(kw["passive_indices"], dtype=int)
            self.active[p] = False
            self.has_w[p] = False
        if kw.get("recovery_free_indices") is not None:
            self.has_w[np.asarray(kw["recovery_free_indices"], dtype=int)] = False
        self.leak = s.g * s.m1
        self.M, self.R, self.tau_b = setup.proprio_matrix, setup.kappa_readout, setup.tau_b
        self.n_k = 0 if self.M is None else self.M.shape[1]
        n = 2 * N + self.n_k
        J = np.zeros((n, n))
        idx = np.arange(N)
        J[idx[self.active], N + idx[self.active]] = -1.0 / self.C  # dV/dw (passive: none)
        J[N + idx[self.has_w], N + idx[self.has_w]] = -1.0 / self.tau_w
        if self.n_k:
            J[:N, 2 * N:] = self.M / self.C
            J[2 * N:, :N] = self.R / self.tau_b
            J[2 * N + np.arange(self.n_k), 2 * N + np.arange(self.n_k)] = -1.0 / self.tau_b
        self._J0 = J
        # rhs helpers (passive cells: leak replaces g f(V) - w, as in network.rhs_vw).
        self._passive = ~self.active
        self._active_f = self.active.astype(float)
        self._edges = np.array([self.L, self.T, self.H])
        self._coef = self._pieces()
        self._mk, self._kVth = -self.k, self.k * self.Vth
        self._GEI = np.vstack([self.Ge, self.Gi])
        self._dw_scale = self.has_w / self.tau_w

    def _pieces(self):
        """Quadratic coefficients (a2, a1, a0) of the intrinsic current per piece; row 4 = passive leak."""
        L, T, H, g = self.L, self.T, self.H, self.g
        m1, m2, m3, m4 = self.m1, self.m2, self.m3, self.m4
        return np.array([
            [0.0, -g * m1, g * m1 * L],                       # V < L:       m1 (L - V)
            [g * m2, -g * m2 * (L + T), g * m2 * L * T],      # L <= V < T:  m2 (V - L)(V - T)
            [g * m3, -g * m3 * (H + T), g * m3 * H * T],      # T <= V <= H: m3 (V - H)(V - T)
            [0.0, -g * m4, g * m4 * H],                       # V > H:       m4 (H - V)
            [0.0, -self.leak, self.leak * L],                 # passive:     g m1 (L - V)
        ])

    def _piece_index(self, V):
        i = np.searchsorted(self._edges, V, side="right")  # 0: V<L, 1: L<=V<T, 2: T<=V<H, 3: V>=H
        i[self._passive] = 4
        return i

    def rhs(self, _, x):
        N = self.N
        V, w = x[:N], x[N:2 * N]
        sig = 1.0 / (1.0 + np.exp(self._mk * V + self._kVth))
        c = self._coef[self._piece_index(V)]
        f = (c[:, 0] * V + c[:, 1]) * V + c[:, 2]
        syn = self._GEI @ sig
        I_syn = syn[:N] * (V - self.Ee) + syn[N:] * (V - self.Ei)
        I_gap = self.Gg_row * V - self.Gg @ V
        out = np.empty(2 * N + self.n_k)
        cur = self.current if not self.n_k else self.current + self.M @ x[2 * N:]
        out[:N] = (f - self._active_f * w - I_syn - I_gap + cur) / self.C
        out[N:2 * N] = (self.beta * np.maximum(V - self.T, 0.0) - w) * self._dw_scale
        if self.n_k:
            out[2 * N:] = (self.R @ V - x[2 * N:]) / self.tau_b
        return out

    def jac(self, _, x):
        N = self.N
        V = x[:N]
        sig = 1.0 / (1.0 + np.exp(-self.k * (V - self.Vth)))
        dsig = self.k * sig * (1.0 - sig)
        c = self._coef[self._piece_index(V)]
        df = 2.0 * c[:, 0] * V + c[:, 1]
        J = self._J0.copy()
        A = (-(self.Ge * (V - self.Ee)[:, None]) - self.Gi * (V - self.Ei)[:, None]) * dsig[None, :] + self.Gg
        diag = df - self.Ge @ sig - self.Gi @ sig - self.Gg_row
        A[np.arange(N), np.arange(N)] += diag
        J[:N, :N] = A / self.C
        dwinf = np.where((V > self.T) & self.has_w, self.beta / self.tau_w, 0.0)
        J[N + np.arange(N), np.arange(N)] = dwinf
        return J
