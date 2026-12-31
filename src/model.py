"""The 102-cell C. elegans ventral-cord model: parameters, connectivity, right-hand side, sparse analytic Jacobian.

Units: mV, pA, nS, pF, ms.  State x = [V (N), w (N)] and, only when proprioception is on, kappa (6) appended.
Cell index = 17 s + n (segment s = 0..5, 0 = head).  Equations match docs/model/model_equations.tex.

Neurons (classes 1-7), with w = 0 for cells outside ``Params.placement`` (they keep V but no recovery current):
    C dV/dt = g f(V) - w - I_exc - I_inh - I_gap + I_cmd (+ proprioceptive current)          (eq. V)
    tau_w dw/dt = g_w max(V - T, 0) - w                                                       (eq. w)
    f(V) = m1 (L - V)                 V <  L
           m2 (V - L)(V - T)          L <= V < T
           m3 (V - H)(V - T)          T <= V <= H
           m4 (H - V)                 V >  H   (at V = H both branches are 0; the Jacobian there takes the m4 slope)
Muscles (classes 8-9) are passive: C dV/dt = g m1 (L - V) - I_exc - I_inh - I_gap, and w is held at 0.
Coupling (A = connectivity, row = post, col = pre; s_inf(V) = 1 / (1 + exp(-k_syn (V - V_th)))):
    I_exc_i = G_syne (sum_j A_exc_ij s_inf(V_j)) (V_i - E_exc)        E_exc = 0 mV
    I_inh_i = G_syni (sum_j A_inh_ij s_inf(V_j)) (V_i - E_inh)        E_inh = Params.E_inh (-100 mV)
    I_gap_i = sum_j Gg_ij (V_i - V_j),  Gg = G_gap_intra inside a segment, G_gap_inter * (motif weight) between segments
Command drive: AVA -> AS, DA, VA; AVB -> AS, DB, VB (one command per run), scaled per segment by the gradient.
Proprioception (gains g_B, g_A in pA/mV; tau_b in ms; D, V = mean dorsal, ventral muscle voltage of the segment):
    tau_b dkappa_s/dt = (D_s - V_s) - kappa_s
    DB(s) += g_B kappa_{s-1}, VB(s) -= g_B kappa_{s-1}  (s > 0);   DA(s) += g_A kappa_{s+1}, VA(s) -= g_A kappa_{s+1}  (s < 5)
    With ``gating`` the B terms act only under AVB and the A terms only under AVA.
Ablation (``Params.ablate``, class names and/or cell indices; default none): an ablated cell is clamped (dV/dt = dw/dt = 0) at rest (V = L, w = 0,
whatever the IC) and removed from chemical and gap coupling (it drives no one).  With the default empty tuple nothing changes.
"""

from dataclasses import asdict, dataclass, fields
from pathlib import Path
from typing import Tuple

import numpy as np
import scipy.sparse as sp

# Membrane and synapse constants (Yuval model; fixed, not campaign parameters).
C, G_MEM = 7.0, 1.0  # pF, nS
L, T, H = -70.0, -45.0, -35.0  # mV: rest, threshold, plateau
M1, M2, M3, M4 = 0.7, 1.0 / 81.0, -1.0 / 30.0, 0.17
E_EXC, K_SYN, V_TH = 0.0, 0.25, -52.0  # mV, 1/mV, mV

DATA = Path(__file__).resolve().parents[1] / "data"


def _load(name, **kw):
    a = np.loadtxt(DATA / name, **kw)
    a.flags.writeable = False
    return a


E_CONN = _load("ConnectivityMatrix_SixSegments_ExcitatorySynapses.txt", delimiter=",")
I_CONN = _load("ConnectivityMatrix_SixSegments_InhibitorySynapses.txt", delimiter=",")
GJ_CONN = _load("ConnectivityMatrix_SixSegments_GapJunctions.txt", delimiter=",")
CLASSES = _load("CellsClassification.dat").astype(int)
N = CLASSES.size
SEG = 17
N_SEG = N // SEG
SEGMENT = np.arange(N) // SEG
MUSCLES = np.flatnonzero(CLASSES >= 8)
NEURON = CLASSES <= 7

CLASS_NAMES = {1: "AS", 2: "DA", 3: "DB", 4: "DD", 5: "VD", 6: "VB", 7: "VA"}
ALL_CLASSES = tuple(CLASS_NAMES.values())
COMMANDS = ("AVA", "AVB")
CANONICAL = {"AVA": 3.0, "AVB": 2.5}  # pA
TARGETS = {"AVA": (1, 2, 7), "AVB": (1, 3, 6)}  # AS, DA, VA / AS, DB, VB
DRIVE_MODES = ("raw", "mean_preserving")

# Inter-segment gap motifs: (local cell in s, local cell in s+1), identical at the five boundaries.
MOTIFS = {"w_ASVA_1": (0, 9), "w_ASVA_2": (1, 10), "w_DBDB": (3, 3), "w_VBDB": (8, 3)}
INTER_PAIRS = ((0, 9), (1, 10), (3, 3), (4, 4), (6, 5), (8, 3), (8, 7))


# ----------------------------------------------------------------------------- gap_weights keys

def parse_gap_key(key):
    """'a-b' or 's:a-b' -> (boundary or None, a, b); ValueError if malformed or not an inter-segment pair."""
    try:
        head, _, tail = key.rpartition(":")
        boundary = int(head) if head else None
        a, b = (int(x) for x in tail.split("-"))
    except (ValueError, AttributeError) as exc:
        raise ValueError(f"bad gap_weights key {key!r} (use 'a-b' or 's:a-b')") from exc
    if (a, b) not in INTER_PAIRS or (boundary is not None and not 0 <= boundary < N_SEG - 1):
        raise ValueError(f"gap_weights key {key!r} is not an inter-segment gap pair {INTER_PAIRS}")
    return boundary, a, b


def parse_gap_weights(gw):
    """dict / ((key, w), ...) / 'k=w;k=w' -> sorted tuple of (canonical key, float); duplicate spellings raise."""
    if isinstance(gw, str):
        gw = dict(item.split("=") for item in gw.split(";") if item)
    out = {}
    for k, v in (gw.items() if hasattr(gw, "items") else gw):
        k = str(k).strip()
        try:  # canonical spelling ('00-9' -> '0-9'); an invalid key is kept and reported by Params.problems()
            b, a, c = parse_gap_key(k)
            k = f"{a}-{c}" if b is None else f"{b}:{a}-{c}"
        except ValueError:
            pass
        if k in out:
            raise ValueError(f"duplicate gap_weights key {k!r}")
        out[k] = float(v)
    return tuple(sorted(out.items()))


def parse_placement(p):
    """'AS+DA+VA' / iterable of names / '' or 'none' (none) / 'all' -> tuple of class names."""
    if isinstance(p, str):
        return ALL_CLASSES if p == "all" else tuple(n for n in p.split("+") if n and n != "none")
    return tuple(p)


def parse_ablate(a):
    """'AS+DA+17' / iterable of class names and cell indices / '' or 'none' -> tuple (names as str, indices as int)."""
    items = [t for t in a.split("+") if t and t != "none"] if isinstance(a, str) else list(a)
    return tuple(int(t) if not isinstance(t, str) or t.lstrip("-").isdigit() else t for t in items)


def ablated_cells(ablate):
    """Sorted array of the cell indices named by ``ablate`` (class names expand to every cell of the class)."""
    cells = set()
    for t in ablate:
        cells |= {int(t)} if isinstance(t, int) else set(np.flatnonzero(CLASSES == {v: k for k, v in CLASS_NAMES.items()}[t]).tolist())
    return np.array(sorted(cells), dtype=int)


def parse_ic(ic, ic_seed=0):
    """Canonical (name, seed): 'rest' (seed ignored) | 'rand' | 'perturb' with a seed; 'randK' means ('rand', K)."""
    if ic == "rest":
        return "rest", 0
    if ic in ("rand", "perturb"):
        return ic, int(ic_seed)
    if isinstance(ic, str) and ic.startswith("rand") and ic[4:].isdigit():
        return "rand", int(ic[4:])
    raise ValueError(f"unknown ic {ic!r}")


# ----------------------------------------------------------------------------- parameters

@dataclass(frozen=True)
class Params:
    """Everything a campaign varies.  Defaults = the whole-network control (canonical drives, passive muscles)."""

    G_syne: float = 0.07  # nS
    G_syni: float = 0.05  # nS
    G_gap_intra: float = 0.03  # nS, gap junctions inside a segment
    G_gap_inter: float = 0.03  # nS, gap junctions between segments (times the motif weights below)
    w_ASVA_1: float = 1.0  # inter-segment gap weights: (0 AS, 9 VA), (1 AS, 10 VA), (3 DB, 3 DB), (8 VB, 3 DB)
    w_ASVA_2: float = 1.0
    w_DBDB: float = 1.0
    w_VBDB: float = 1.0
    tau_w: float = 400.0  # ms
    g_w: float = 1.03  # nS, recovery slope
    E_inh: float = -100.0  # mV
    I_AVA: float = 3.0  # pA
    I_AVB: float = 2.5  # pA
    drive_gradient: float = 0.0  # segment-s command scale 1 + drive_gradient * s (s = 0 head), clipped at 0
    drive_gradient_mode: str = "raw"  # 'mean_preserving': scale divided by its mean over the six segments
    g_B: float = 0.0  # pA/mV
    g_A: float = 0.0  # pA/mV
    tau_b: float = 100.0  # ms
    gating: bool = False
    placement: Tuple[str, ...] = ALL_CLASSES  # neuron classes that keep the recovery variable w
    gap_weights: Tuple[Tuple[str, float], ...] = ()  # sparse per-pair weights, keys 'a-b' or 's:a-b' (see INTER_PAIRS)
    ablate: Tuple[object, ...] = ()  # cells removed from the network: class names (AS..VA) and/or cell indices; default none

    def __post_init__(self):
        object.__setattr__(self, "gap_weights", parse_gap_weights(self.gap_weights))
        object.__setattr__(self, "placement", parse_placement(self.placement))
        object.__setattr__(self, "ablate", parse_ablate(self.ablate))

    def to_dict(self):
        d = asdict(self)
        d["placement"] = "+".join(self.placement)
        d["gap_weights"] = ";".join(f"{k}={v!r}" for k, v in self.gap_weights)
        d["ablate"] = "+".join(str(t) for t in self.ablate)
        return d

    def problems(self):
        """Reasons these parameters are invalid (empty list = valid)."""
        out = []
        for name in ("G_syne", "G_syni", "G_gap_intra", "G_gap_inter", "w_ASVA_1", "w_ASVA_2", "w_DBDB", "w_VBDB",
                     "g_B", "g_A", "I_AVA", "I_AVB"):
            v = getattr(self, name)
            if not np.isfinite(v) or v < 0:
                out.append(f"{name}={v} must be finite and >= 0")
        for name in ("tau_w", "tau_b", "g_w"):
            v = getattr(self, name)
            if not np.isfinite(v) or v <= 0:
                out.append(f"{name}={v} must be finite and > 0")
        for name in ("E_inh", "drive_gradient"):
            if not np.isfinite(getattr(self, name)):
                out.append(f"{name} must be finite")
        for key, v in self.gap_weights:
            try:
                parse_gap_key(key)
            except ValueError as exc:
                out.append(str(exc))
            if not np.isfinite(v) or v < 0:
                out.append(f"gap_weights[{key}]={v} must be finite and >= 0")
        if self.drive_gradient_mode not in DRIVE_MODES:
            out.append(f"drive_gradient_mode={self.drive_gradient_mode!r} must be one of {DRIVE_MODES}")
        bad = [c for c in self.placement if c not in ALL_CLASSES]
        if bad:
            out.append(f"unknown placement classes {bad}")
        bad = [t for t in self.ablate if (t not in ALL_CLASSES if isinstance(t, str) else not 0 <= t < N)]
        if bad:
            out.append(f"unknown ablate entries {bad} (class names {ALL_CLASSES} or cell indices 0..{N - 1})")
        return out


def parse_bool(v):
    """bool from bool, 0/1/1.0/0.0 or true/false/1/0/1.0/0.0/yes/no (any case); anything else raises ValueError."""
    t = str(v).strip().lower()
    if t in ("true", "1", "1.0", "yes"):
        return True
    if t in ("false", "0", "0.0", "no"):
        return False
    raise ValueError(f"{v!r} is not a boolean (use true/false/1/0/yes/no)")


def params_from_dict(d):
    """Params from a dict (CSV strings allowed; a 'p_' prefix is stripped).  An unknown key raises ValueError naming it
    (``p_beta`` is the old name of ``g_w``)."""
    base, names = Params(), {f.name for f in fields(Params)}
    kw = {}
    for key, v in d.items():
        name = key[2:] if key.startswith("p_") and key[2:] in names else key
        if name not in names:
            hint = " (renamed to g_w)" if key in ("beta", "p_beta") else ""
            raise ValueError(f"unknown parameter {key!r}{hint}")
        default = getattr(base, name)
        if isinstance(v, str) and name not in ("placement", "gap_weights", "drive_gradient_mode", "ablate"):
            v = parse_bool(v) if isinstance(default, bool) else float(v)
        kw[name] = v
    return Params(**kw)


# ----------------------------------------------------------------------------- run-level pieces

def pair_weight(p, boundary, a, b):
    """Weight of the inter-segment pair (a in ``boundary``, b in ``boundary + 1``)."""
    w = 1.0
    for name, ab in MOTIFS.items():
        if ab == (a, b):
            w *= getattr(p, name)
    for key, v in p.gap_weights:
        kb, ka, kc = parse_gap_key(key)
        if (ka, kc) == (a, b) and kb in (None, boundary):
            w *= v
    return w


def gap_conductance(p):
    """Effective gap conductance matrix Gg (nS, symmetric): G_gap_intra inside a segment, G_gap_inter * weight between."""
    inter = SEGMENT[:, None] != SEGMENT[None, :]
    weights = np.ones((N, N))
    for s in range(N_SEG - 1):
        for a, b in INTER_PAIRS:
            i, j = s * SEG + a, (s + 1) * SEG + b
            weights[i, j] = weights[j, i] = pair_weight(p, s, a, b)
    return np.where(inter, p.G_gap_inter * weights, p.G_gap_intra) * GJ_CONN


def drive_scales(p):
    """(per-segment command scale (N_SEG,), clipped).  Raw: 1 + g s; mean_preserving: divided by the mean (of the clipped
    values).  Negative scales are clipped to 0 first; ``clipped`` records that."""
    raw = 1.0 + p.drive_gradient * np.arange(N_SEG)
    scale = np.maximum(raw, 0.0)
    if p.drive_gradient_mode == "mean_preserving" and scale.mean() > 0:
        scale = scale / scale.mean()
    return scale, bool(np.any(raw < 0.0))


def command_current(p, command):
    """(N,) command current in pA."""
    if command not in COMMANDS:
        raise ValueError(f"command must be one of {COMMANDS}, got {command!r}")
    cur = np.where(np.isin(CLASSES, TARGETS[command]), p.I_AVA if command == "AVA" else p.I_AVB, 0.0)
    return cur * drive_scales(p)[0][SEGMENT] if p.drive_gradient != 0.0 else cur


def proprio_matrices(p, command):
    """(N x N_SEG gain matrix M, N_SEG x N curvature readout R), or (None, None) when the effective gains are zero."""
    g_b, g_a = p.g_B, p.g_A
    if p.gating:
        g_b, g_a = (g_b if command == "AVB" else 0.0), (g_a if command == "AVA" else 0.0)
    if g_b <= 0 and g_a <= 0:
        return None, None
    R, M = np.zeros((N_SEG, N)), np.zeros((N, N_SEG))
    for s in range(N_SEG):
        dm, vm = np.flatnonzero((CLASSES == 8) & (SEGMENT == s)), np.flatnonzero((CLASSES == 9) & (SEGMENT == s))
        R[s, dm], R[s, vm] = 1.0 / dm.size, -1.0 / vm.size
        if s > 0:  # B senses the anterior segment
            M[(CLASSES == 3) & (SEGMENT == s), s - 1], M[(CLASSES == 6) & (SEGMENT == s), s - 1] = g_b, -g_b
        if s < N_SEG - 1:  # A senses the posterior segment
            M[(CLASSES == 2) & (SEGMENT == s), s + 1], M[(CLASSES == 7) & (SEGMENT == s), s + 1] = g_a, -g_a
    return M, R


# ----------------------------------------------------------------------------- the system

class System:
    """RHS and sparse analytic Jacobian for one (Params, command).  ``rhs(t, x)`` and ``jac(t, x)`` suit solve_ivp (BDF)."""

    def __init__(self, p, command):
        self.p, self.command = p, command
        self.current = command_current(p, command)
        self.M, self.R = proprio_matrices(p, command)
        self.n_k = 0 if self.M is None else N_SEG
        self.n = 2 * N + self.n_k
        neuron = CLASSES <= 7
        keep = np.isin(CLASSES, [k for k, v in CLASS_NAMES.items() if v in p.placement])
        self.has_w = keep & neuron  # cells whose recovery variable evolves
        self.Ee, self.Ei = E_EXC, p.E_inh
        self.Ge, self.Gi, self.Gg = (sp.csr_matrix(p.G_syne * E_CONN), sp.csr_matrix(p.G_syni * I_CONN),
                                     sp.csr_matrix(gap_conductance(p)))
        self.ablated = ablated_cells(p.ablate) if not p.problems() else np.array([], dtype=int)
        self.alive = np.ones(N)
        if self.ablated.size:  # clamp the cell and cut it out of chemical and gap coupling (rows and columns)
            self.alive[self.ablated] = 0.0
            D = sp.diags(self.alive)
            self.Ge, self.Gi, self.Gg = (D @ G @ D for G in (self.Ge, self.Gi, self.Gg))
            self.Ge, self.Gi, self.Gg = (sp.csr_matrix(G) for G in (self.Ge, self.Gi, self.Gg))
            self.has_w = self.has_w & (self.alive > 0)
        self.Gg_row = np.asarray(self.Gg.sum(axis=1)).ravel()
        self._GEI = sp.vstack([self.Ge, self.Gi]).tocsr()
        leak = G_MEM * M1
        # per-piece quadratic coefficients (a2, a1, a0) of the intrinsic current g f(V); row 4 = passive leak
        self._coef = np.array([
            [0.0, -G_MEM * M1, G_MEM * M1 * L],
            [G_MEM * M2, -G_MEM * M2 * (L + T), G_MEM * M2 * L * T],
            [G_MEM * M3, -G_MEM * M3 * (H + T), G_MEM * M3 * H * T],
            [0.0, -G_MEM * M4, G_MEM * M4 * H],
            [0.0, -leak, leak * L],
        ])
        self._active_f = NEURON.astype(float)
        self._dw_scale = self.has_w / p.tau_w
        self._build_pattern()

    def _piece(self, V):
        i = np.searchsorted((L, T, H), V, side="right")  # 0: V<L, 1: L<=V<T, 2: T<=V<H, 3: V>=H
        i[~NEURON] = 4
        return self._coef[i]

    def rhs(self, _, x):
        V, w = x[:N], x[N:2 * N]
        c = self._piece(V)
        f = (c[:, 0] * V + c[:, 1]) * V + c[:, 2]
        syn = self._GEI @ (1.0 / (1.0 + np.exp(-K_SYN * (V - V_TH))))
        I_syn = syn[:N] * (V - self.Ee) + syn[N:] * (V - self.Ei)
        I_gap = self.Gg_row * V - self.Gg @ V
        cur = self.current if not self.n_k else self.current + self.M @ x[2 * N:]
        out = np.empty(self.n)
        out[:N] = (f - self._active_f * w - I_syn - I_gap + cur) / C
        out[N:2 * N] = (self.p.g_w * np.maximum(V - T, 0.0) - w) * self._dw_scale
        if self.ablated.size:
            out[self.ablated] = 0.0
        if self.n_k:
            out[2 * N:] = (self.R @ V - x[2 * N:]) / self.p.tau_b
        return out

    # Jacobian: the sparsity pattern is fixed, so build it once (CSC, column-major) and only refill the values.
    def _build_pattern(self):
        p, idx = self.p, np.arange(N)
        vv = (abs(self.Ge) + abs(self.Gi) + abs(self.Gg)).tocoo()
        r, c = vv.row, vv.col
        r, c = np.concatenate([r, idx]), np.concatenate([c, idx])  # + diagonal (V-V block)
        key = np.unique(r * N + c)
        self._vr, self._vc = key // N, key % N  # V-V entries, unique
        self._diag_pos = np.searchsorted(key, idx * N + idx)
        self._ge, self._gi = (np.asarray(G[self._vr, self._vc]).ravel() for G in (self.Ge, self.Gi))
        self._gg = np.asarray(self.Gg[self._vr, self._vc]).ravel()
        rows = [self._vr, idx[NEURON], N + idx[self.has_w], N + idx[self.has_w]]  # V-V, dV/dw, dw/dw, dw/dV
        cols = [self._vc, N + idx[NEURON], N + idx[self.has_w], idx[self.has_w]]
        vals = [np.zeros(self._vr.size), np.full(NEURON.sum(), -1.0 / C), np.full(self.has_w.sum(), -1.0 / p.tau_w),
                np.zeros(self.has_w.sum())]
        if self.n_k:
            mi, mj = np.nonzero(self.M)
            ri, rj = np.nonzero(self.R)
            k = 2 * N + np.arange(N_SEG)
            rows += [mi, 2 * N + ri, k]
            cols += [2 * N + mj, rj, k]
            vals += [self.M[mi, mj] / C, self.R[ri, rj] / p.tau_b, np.full(N_SEG, -1.0 / p.tau_b)]
        rows, cols, vals = (np.concatenate(a) for a in (rows, cols, vals))
        order = np.lexsort((rows, cols))  # column-major
        rows, cols = rows[order], cols[order]
        self._static = vals[order]
        self._indices = rows.astype(np.int32)
        self._indptr = np.concatenate([[0], np.cumsum(np.bincount(cols, minlength=self.n))]).astype(np.int32)
        key = cols * self.n + rows  # sorted ascending (column-major)
        loc = lambda r, c: np.searchsorted(key, c * self.n + r)  # noqa: E731 - location of entry (r, c) in the CSC data
        self._pos_vv = loc(self._vr, self._vc)
        self._dwdv_cells = idx[self.has_w]
        self._pos_dwdv = loc(N + self._dwdv_cells, self._dwdv_cells)

    def jac(self, _, x):
        V = x[:N]
        sig = 1.0 / (1.0 + np.exp(-K_SYN * (V - V_TH)))
        dsig = K_SYN * sig * (1.0 - sig)
        c = self._piece(V)
        df = 2.0 * c[:, 0] * V + c[:, 1]
        vr, vc = self._vr, self._vc
        a = (-(self._ge * (V[vr] - self.Ee) + self._gi * (V[vr] - self.Ei)) * dsig[vc] + self._gg) / C
        a[self._diag_pos] += (df - self.Ge @ sig - self.Gi @ sig - self.Gg_row) / C
        data = self._static.copy()
        data[self._pos_vv] = a
        data[self._pos_dwdv] = np.where(V[self._dwdv_cells] > T, self.p.g_w / self.p.tau_w, 0.0)
        J = sp.csc_matrix((data, self._indices, self._indptr), shape=(self.n, self.n))
        if self.ablated.size:  # clamped cells: zero their dV/dt rows
            J = (sp.diags(np.concatenate([self.alive, np.ones(self.n - N)])) @ J).tocsc()
        return J

    def initial_state(self, ic="rest", ic_seed=0, perturb_mv=1e-6):
        """'rest' = V = L exactly, w = 0; 'rand' = V uniform in [L, H] (default_rng(seed)); 'perturb' = rest + uniform(+-perturb_mv)."""
        name, seed = parse_ic(ic, ic_seed)
        x = np.concatenate([np.full(N, L), np.zeros(N), np.zeros(self.n_k)])
        rng = np.random.default_rng(seed)
        if name == "rand":
            x[:N] = rng.uniform(L, H, N)
        elif name == "perturb":
            x[:N] += perturb_mv * rng.uniform(-1.0, 1.0, N)
        if self.ablated.size:  # ablated cells sit at exact rest whatever the IC
            x[self.ablated], x[N + self.ablated] = L, 0.0
        return x
