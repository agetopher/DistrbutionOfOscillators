"""Whole network + a minimal proprioceptive loop (no body mechanics).

Curvature proxy per segment s (positive = dorsal bend), driven by that segment's muscles:
    tau_b dkappa_s/dt = (mean dorsal muscle V - mean ventral muscle V)_s - kappa_s
Proprioceptive currents (pA), linear in curvature:
    B class senses the ANTERIOR segment (Wen 2012):    I_DB(s) = +g_B kappa_{s-1},  I_VB(s) = -g_B kappa_{s-1}
    A class senses the POSTERIOR segment (prediction):  I_DA(s) = +g_A kappa_{s+1},  I_VA(s) = -g_A kappa_{s+1}
The head segment's B cells and the tail segment's A cells receive none. Muscles passive throughout.
Omitted: mechanical coupling between segments, environmental load.

Matrix: pacemaker placement (which classes keep w) x sensing mode (off, B-anterior, A-posterior, both)
x gain x command. Protocol and metrics as pacemaker_placement_network.py. Biologically correct signs:
AVB (forward) span > 0 (head -> tail), AVA (backward) span < 0.

    python experiments/mechanism_matrix/proprioception_network.py [--n-jobs 7] [--tau-b 100]
"""

import argparse
import csv
import os
import sys
from pathlib import Path

import numpy as np
from joblib import Parallel, delayed
from scipy.integrate import solve_ivp

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
sys.path.insert(0, os.path.dirname(__file__))

import graded_metrics as gm
import network
import settings
from pacemaker_placement_network import (ATOL, CANONICAL, DURATION_MS, MAX_STEP_MS, RTOL, SAMPLE_MS,
                                         initial_state, placement_classes)
from wave_tools import muscle_traces

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT = ROOT / "results" / "mechanism_matrix" / "proprioception_network"
SEG = 17
PLACEMENTS = ["AS+DA+DB+DD+VD+VB+VA", "AS+DA+DB+VD+VB", ""]  # all, reversing placement, none
MODES = {"off": (0, 0), "B_anterior": (1, 0), "A_posterior": (0, 1), "both": (1, 1)}


def indices():
    c = network.classes
    n_seg = network.N_CELLS // SEG
    seg = np.arange(network.N_CELLS) // SEG
    by = lambda k: [np.flatnonzero((c == k) & (seg == s)) for s in range(n_seg)]
    return n_seg, by(8), by(9), by(2), by(3), by(6), by(7)  # Dm, Vm, DA, DB, VB, VA per segment


def make_rhs(current0, kw, g_b, g_a, tau_b):
    n_seg, dm, vm, da, db, vb, va = indices()
    N = network.N_CELLS

    def rhs(_, x):
        y, kappa = x[: 2 * N], x[2 * N:]
        V = y[:N]
        cur = current0.copy()
        for s in range(n_seg):
            if s > 0 and g_b:
                cur[db[s]] += g_b * kappa[s - 1]
                cur[vb[s]] -= g_b * kappa[s - 1]
            if s < n_seg - 1 and g_a:
                cur[da[s]] += g_a * kappa[s + 1]
                cur[va[s]] -= g_a * kappa[s + 1]
        drive = np.array([V[dm[s]].mean() - V[vm[s]].mean() for s in range(n_seg)])
        return np.concatenate([network.rhs_vw(y, cur, **kw), (drive - kappa) / tau_b])

    return rhs, n_seg


def run(placement, mode, gain, branch, tau_b):
    settings.reset_defaults()
    network.configure()
    c = network.classes
    neurons = np.flatnonzero(c <= 7)
    rf = neurons[~np.isin(c, placement_classes(placement))[neurons]]
    current = network.drive_vector(IAVA=CANONICAL[branch] if branch == "AVA" else 0.0,
                                   IAVB=CANONICAL[branch] if branch == "AVB" else 0.0)
    kw = {"passive_indices": network.muscle_indices()}
    if rf.size:
        kw["recovery_free_indices"] = rf
    fb, fa = MODES[mode]
    rhs, n_seg = make_rhs(current, kw, gain * fb, gain * fa, tau_b)
    x0 = np.concatenate([initial_state("rest"), np.zeros(n_seg)])
    t = np.arange(0.0, DURATION_MS + 0.5 * SAMPLE_MS, SAMPLE_MS)
    sol = solve_ivp(rhs, (0.0, DURATION_MS), x0, method="BDF", t_eval=t, max_step=MAX_STEP_MS, rtol=RTOL, atol=ATOL)
    row = {"placement": placement or "none", "mode": mode, "gain_pA_per_mV": gain, "branch": branch, "tau_b_ms": tau_b,
           "solver_ok": sol.success}
    if not sol.success:
        return row
    cut = t.size // 2
    tt, v = sol.t[cut:] - sol.t[cut], sol.y[: network.N_CELLS, cut:]
    kappa = sol.y[2 * network.N_CELLS:, cut:]
    _, _, dorsal, ventral = muscle_traces(v)
    f = gm.segment_phase_profile(tt, dorsal)["frequency_hz"]
    dv = dorsal - ventral
    prof = gm.segment_phase_profile(tt, dv, f)
    span = prof["span_cycles"]
    want = 1 if branch == "AVB" else -1
    row.update({
        "frequency_hz": f,
        "dv_fundamental_pp_mv": float(np.mean([gm.swing_metrics(tt, x, f)["fundamental_pp_mv"] for x in dv])) if np.isfinite(f) else 0.0,
        "dv_phase_cycles": gm.dv_phase(tt, dorsal[0], ventral[0], f)[0] if np.isfinite(f) else np.nan,
        "span_cycles": span, "linearity_r2": prof["linearity_r2"], "direction": prof["direction"],
        "kappa_pp_mv": float(np.mean(np.ptp(kappa, axis=1))),
        "correct_direction": bool(np.isfinite(span) and np.sign(span) == want and prof["linearity_r2"] >= 0.8),
    })
    return row


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    p.add_argument("--n-jobs", type=int, default=-1)
    p.add_argument("--tau-b", type=float, default=100.0)
    p.add_argument("--gains", type=float, nargs="+", default=[0.05, 0.1, 0.2, 0.4])
    a = p.parse_args(argv)
    a.output.mkdir(parents=True, exist_ok=True)
    jobs = [(pl, "off", 0.0, b, a.tau_b) for pl in PLACEMENTS for b in CANONICAL]
    jobs += [(pl, m, g, b, a.tau_b) for pl in PLACEMENTS for m in MODES if m != "off" for g in a.gains for b in CANONICAL]
    rows = Parallel(n_jobs=a.n_jobs, verbose=5)(delayed(run)(*j) for j in jobs)
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with (a.output / f"summary_tau{int(a.tau_b)}.csv").open("w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(f"{r['placement']:22s} {r['mode']:11s} g={r['gain_pA_per_mV']:<5g} {r['branch']} ok={r['solver_ok']} "
              f"span={r.get('span_cycles', np.nan):+.3f} R2={r.get('linearity_r2', np.nan):.2f} "
              f"DV={r.get('dv_fundamental_pp_mv', np.nan):.1f} ph={r.get('dv_phase_cycles', np.nan):.2f} "
              f"f={r.get('frequency_hz', np.nan):.3f} kpp={r.get('kappa_pp_mv', np.nan):.1f} correct={r.get('correct_direction')}")


if __name__ == "__main__":
    main()
