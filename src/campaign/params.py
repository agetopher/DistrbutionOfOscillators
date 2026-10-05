"""Campaign parameter object and ``apply`` (parameters -> one run's matrices, drive and options).

Defaults reproduce the 10/5 whole-network control (``settings`` baseline, canonical drives
AVA 3.0 / AVB 2.5 pA, all seven neuron classes keep ``w``, passive muscles, no proprioception).

Inter-segment gap junctions (identical at all five boundaries; local index = cell - 17 s;
pairs are (cell in s, cell in s+1), all symmetric):

    (0 AS, 9 VA)   w_ASVA_1     (1 AS, 10 VA)  w_ASVA_2
    (3 DB, 3 DB)   w_DBDB       (8 VB, 3 DB)   w_VBDB
    (4 DD, 4 DD), (6 VD, 5 VD), (8 VB, 7 VB)   no motif weight (G_gap_inter only)

Effective gap conductance of an edge: G_gap_intra inside a segment, G_gap_inter * w_motif
between segments.  ``apply`` never touches module globals; ``model.configured`` installs the
result for the duration of one run and restores the previous values.
"""

from dataclasses import asdict, dataclass, field, fields, replace
from typing import Tuple

import numpy as np

import network
import settings

SEG = 17
N_SEG = network.N_CELLS // SEG
CLASS_NAMES = {1: "AS", 2: "DA", 3: "DB", 4: "DD", 5: "VD", 6: "VB", 7: "VA"}
ALL_CLASSES = ("AS", "DA", "DB", "DD", "VD", "VB", "VA")
CANONICAL = {"AVA": 3.0, "AVB": 2.5}
COMMANDS = ("AVA", "AVB")

# (local pre in s, local post in s+1) for each weighted motif
MOTIFS = {
    "w_ASVA_1": (0, 9),
    "w_ASVA_2": (1, 10),
    "w_DBDB": (3, 3),
    "w_VBDB": (8, 3),
}

_D = settings.DEFAULTS


@dataclass(frozen=True)
class CampaignParams:
    G_syne: float = _D["G_syne"]
    G_syni: float = _D["G_syni"]
    G_gap_intra: float = _D["G_gap"]
    G_gap_inter: float = _D["G_gap"]
    w_ASVA_1: float = 1.0
    w_ASVA_2: float = 1.0
    w_DBDB: float = 1.0
    w_VBDB: float = 1.0
    tau_w: float = _D["tau_w"]
    beta: float = _D["beta"]
    I_AVA: float = CANONICAL["AVA"]
    I_AVB: float = CANONICAL["AVB"]
    drive_gradient: float = 0.0  # command current in segment s scaled by (1 + drive_gradient * s); s=0 head
    g_B: float = 0.0  # pA/mV
    g_A: float = 0.0  # pA/mV
    tau_b: float = 100.0  # ms
    gating: bool = False
    placement: Tuple[str, ...] = field(default=ALL_CLASSES)  # classes that keep w

    def to_dict(self):
        d = asdict(self)
        d["placement"] = "+".join(self.placement)
        return d

    def replace(self, **kw):
        if "placement" in kw:
            kw["placement"] = parse_placement(kw["placement"])
        return replace(self, **kw)

    def problems(self):
        """List of reasons these parameters are invalid (empty = valid)."""
        out = []
        for name in ("G_syne", "G_syni", "G_gap_intra", "G_gap_inter", "w_ASVA_1", "w_ASVA_2", "w_DBDB",
                     "w_VBDB", "g_B", "g_A", "I_AVA", "I_AVB"):
            v = getattr(self, name)
            if not np.isfinite(v) or v < 0:
                out.append(f"{name}={v} must be finite and >= 0")
        for name in ("tau_w", "tau_b", "beta"):
            v = getattr(self, name)
            if not np.isfinite(v) or v <= 0:
                out.append(f"{name}={v} must be finite and > 0")
        if not np.isfinite(self.drive_gradient):
            out.append("drive_gradient must be finite")
        bad = [c for c in self.placement if c not in ALL_CLASSES]
        if bad:
            out.append(f"unknown placement classes {bad}")
        return out


def parse_placement(placement):
    """'AS+DA+VA' / iterable of names / '' (none) / 'all' -> tuple of class names."""
    if isinstance(placement, str):
        if placement == "all":
            return ALL_CLASSES
        return tuple(n for n in placement.split("+") if n)
    return tuple(placement)


def from_dict(d):
    names = {f.name for f in fields(CampaignParams)}
    kw = {k: v for k, v in d.items() if k in names}
    if "placement" in kw:
        kw["placement"] = parse_placement(kw["placement"])
    return CampaignParams(**kw)


@dataclass
class RunSetup:
    """Everything one run needs.  ``settings_overrides`` are installed by ``model.configured``."""

    command: str
    settings_overrides: dict
    current: np.ndarray  # (N,) command current, pA
    rhs_kwargs: dict  # passive_indices / recovery_free_indices for network.rhs_vw
    proprio_matrix: np.ndarray = None  # (N, N_SEG): current += proprio_matrix @ kappa; None = no kappa states
    kappa_readout: np.ndarray = None  # (N_SEG, N): mean dorsal - mean ventral muscle V per segment
    tau_b: float = 100.0


def segment_of():
    return np.arange(network.N_CELLS) // SEG


def gap_matrix(p):
    """Return (G_gap scalar, GJ_conn) whose product is the effective gap conductance matrix."""
    G = network.GJ_CONN
    seg = segment_of()
    inter = seg[:, None] != seg[None, :]
    weights = np.ones_like(G)
    for name, (a, b) in MOTIFS.items():
        for s in range(N_SEG - 1):
            i, j = s * SEG + a, (s + 1) * SEG + b
            weights[i, j] = weights[j, i] = getattr(p, name)
    # Keep the scalar equal to G_gap_intra when possible so the default matrix is the raw file
    # bit-for-bit (G_gap = 0.03, GJ_conn = GJ_CONN).
    scale = p.G_gap_intra if p.G_gap_intra > 0 else 1.0
    eff = np.where(inter, p.G_gap_inter * weights, p.G_gap_intra) * G / scale
    if p.G_gap_intra > 0 and p.G_gap_inter == p.G_gap_intra and all(getattr(p, m) == 1.0 for m in MOTIFS):
        eff = G.copy()
    return scale, eff


def command_current(p, command):
    if command not in COMMANDS:
        raise ValueError(f"command must be one of {COMMANDS}, got {command!r}")
    amp = p.I_AVA if command == "AVA" else p.I_AVB
    cur = network.drive_vector(IAVA=amp if command == "AVA" else 0.0, IAVB=amp if command == "AVB" else 0.0)
    if p.drive_gradient != 0.0:
        cur = cur * (1.0 + p.drive_gradient * segment_of())
    return cur


def recovery_free_indices(p):
    inv = {v: k for k, v in CLASS_NAMES.items()}
    keep = [inv[n] for n in p.placement]
    c = network.classes
    neurons = np.flatnonzero(c <= 7)
    return neurons[~np.isin(c, keep)[neurons]]


def proprio_matrices(p, command):
    """(N x N_SEG) gain matrix and (N_SEG x N) curvature readout, or (None, None) when off."""
    g_b, g_a = p.g_B, p.g_A
    if p.gating:
        g_b = g_b if command == "AVB" else 0.0
        g_a = g_a if command == "AVA" else 0.0
    if p.g_B <= 0 and p.g_A <= 0:
        return None, None
    c, seg = network.classes, segment_of()
    N = network.N_CELLS
    readout = np.zeros((N_SEG, N))
    for s in range(N_SEG):
        dm, vm = np.flatnonzero((c == 8) & (seg == s)), np.flatnonzero((c == 9) & (seg == s))
        readout[s, dm] = 1.0 / dm.size
        readout[s, vm] = -1.0 / vm.size
    M = np.zeros((N, N_SEG))
    for s in range(N_SEG):
        if s > 0:  # B senses the anterior segment; head gets none
            M[(c == 3) & (seg == s), s - 1] = +g_b
            M[(c == 6) & (seg == s), s - 1] = -g_b
        if s < N_SEG - 1:  # A senses the posterior segment; tail gets none
            M[(c == 2) & (seg == s), s + 1] = +g_a
            M[(c == 7) & (seg == s), s + 1] = -g_a
    return M, readout


def apply(p, command="AVB"):
    """Build the ``RunSetup`` for parameters ``p`` under ``command`` ('AVA' or 'AVB')."""
    G_gap, GJ = gap_matrix(p)
    overrides = {
        "numCells": network.N_CELLS,
        "E_conn": network.E_CONN,
        "I_conn": network.I_CONN,
        "GJ_conn": GJ,
        "G_gap": G_gap,
        "G_syne": p.G_syne,
        "G_syni": p.G_syni,
        "tau_w": p.tau_w,
        "beta": p.beta,
    }
    kw = {"passive_indices": network.muscle_indices()}
    rf = recovery_free_indices(p)
    if rf.size:
        kw["recovery_free_indices"] = rf
    M, R = proprio_matrices(p, command)
    return RunSetup(command=command, settings_overrides=overrides, current=command_current(p, command),
                    rhs_kwargs=kw, proprio_matrix=M, kappa_readout=R, tau_b=p.tau_b)
