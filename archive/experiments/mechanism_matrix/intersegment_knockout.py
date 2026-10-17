"""Which inter-segment connection sets wave direction? Knock out each one (all five boundaries) in turn.

Orientation audit, 2026-10-05. Our inter-segment edges match Haspel & O'Donovan's unit as reported in
Olivares et al. 2021 (superscript +1 = posterior unit): AS<->VA(+1), VB<->DB(+1), DB->DD(+1), VA(+1)->DD,
so segment 0 is the head. Missing from ours: DA<->AS(+1). Olivares 2021 argue VB<->DB(+1) makes the anterior
unit lead (posterior-going wave) and AS<->VA(+1) makes the posterior unit lead (anterior-going wave).

Conditions: control; each inter-segment gap junction pair removed; each inter-segment chemical edge removed;
the missing DA<->AS(+1) added (weight 1). Placements: all neurons keep w, and AS+DA+DB+VD+VB.
Protocol and metrics as pacemaker_placement_network.py (canonical drives, exact rest, passive muscles).

    python experiments/mechanism_matrix/intersegment_knockout.py [--n-jobs 7]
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
from pacemaker_placement_network import (ATOL, CANONICAL, CLASS_NAMES, DURATION_MS, MAX_STEP_MS, RTOL, SAMPLE_MS,
                                         initial_state, placement_classes)
from wave_tools import muscle_traces

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT = ROOT / "results" / "mechanism_matrix" / "intersegment_knockout"
SEG = 17
NAMES = {**CLASS_NAMES, 8: "Dm", 9: "Vm"}


def inter_edges():
    """Unique local inter-segment edges at boundary 0|1: list of (type, pre_local, post_local, pre_seg_offset)."""
    E, I, G = network.E_CONN, network.I_CONN, network.GJ_CONN
    out = []
    for post in range(SEG, 2 * SEG):          # post in segment 1, pre in segment 0  -> forward (toward tail)
        for pre in range(SEG):
            if E[post, pre]:
                out.append(("E", pre, post - SEG, "fwd"))
            if G[post, pre]:
                out.append(("G", pre, post - SEG, "pair"))
    for post in range(SEG):                    # post in segment 0, pre in segment 1 -> backward (toward head)
        for pre in range(SEG, 2 * SEG):
            if E[post, pre]:
                out.append(("E", pre - SEG, post, "bwd"))
    return out


def label(edge):
    t, a, b, d = edge
    na, nb = f"{a}-{NAMES[network.classes[a]]}", f"{b}-{NAMES[network.classes[b]]}"
    if t == "G":
        return f"gap {na}(s)<->{nb}(s+1)"
    return f"exc {na}(s)->{nb}(s+1)" if d == "fwd" else f"exc {na}(s+1)->{nb}(s)"


def modified(edge, add=False):
    E, G = network.E_CONN.copy(), network.GJ_CONN.copy()
    n_seg = network.N_CELLS // SEG
    t, a, b, d = edge
    val = 1.0 if add else 0.0
    for s in range(n_seg - 1):
        if t == "G":
            i, j = s * SEG + a, (s + 1) * SEG + b
            G[i, j] = G[j, i] = val
        elif d == "fwd":
            E[(s + 1) * SEG + b, s * SEG + a] = val
        else:
            E[s * SEG + b, (s + 1) * SEG + a] = val
    return E, G


def run(condition, edge, add, placement, branch):
    settings.reset_defaults()
    network.configure()
    if edge is not None:
        settings.E_conn, settings.GJ_conn = modified(edge, add)
    c = network.classes
    neurons = np.flatnonzero(c <= 7)
    rf = neurons[~np.isin(c, placement_classes(placement))[neurons]]
    current = network.drive_vector(IAVA=CANONICAL[branch] if branch == "AVA" else 0.0,
                                   IAVB=CANONICAL[branch] if branch == "AVB" else 0.0)
    kw = {"passive_indices": network.muscle_indices()}
    if rf.size:
        kw["recovery_free_indices"] = rf
    t = np.arange(0.0, DURATION_MS + 0.5 * SAMPLE_MS, SAMPLE_MS)
    sol = solve_ivp(lambda _, x: network.rhs_vw(x, current, **kw), (0.0, DURATION_MS), initial_state("rest"),
                    method="BDF", t_eval=t, max_step=MAX_STEP_MS, rtol=RTOL, atol=ATOL)
    row = {"condition": condition, "placement": placement or "none", "branch": branch, "solver_ok": sol.success}
    if not sol.success:
        return row
    cut = t.size // 2
    tt, v = sol.t[cut:] - sol.t[cut], sol.y[: network.N_CELLS, cut:]
    _, _, dorsal, ventral = muscle_traces(v)
    f = gm.segment_phase_profile(tt, dorsal)["frequency_hz"]
    dv = dorsal - ventral
    prof = gm.segment_phase_profile(tt, dv, f)
    row.update({"frequency_hz": f,
                "dv_fundamental_pp_mv": float(np.mean([gm.swing_metrics(tt, x, f)["fundamental_pp_mv"] for x in dv])) if np.isfinite(f) else 0.0,
                "dv_phase_cycles": gm.dv_phase(tt, dorsal[0], ventral[0], f)[0] if np.isfinite(f) else np.nan,
                "span_cycles": prof["span_cycles"], "linearity_r2": prof["linearity_r2"], "direction": prof["direction"]})
    return row


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    p.add_argument("--n-jobs", type=int, default=-1)
    a = p.parse_args(argv)
    a.output.mkdir(parents=True, exist_ok=True)
    edges = inter_edges()
    da_as = ("G", 2, 0, "pair")  # DA(s) <-> AS(s+1), cell 0 is the first AS
    conds = [("control", None, False)] + [(f"remove {label(e)}", e, False) for e in edges] + \
            [(f"add {label(da_as)} (missing vs Haspel)", da_as, True)]
    placements = ["AS+DA+DB+DD+VD+VB+VA", "AS+DA+DB+VD+VB"]
    jobs = [(c, e, add, pl, b) for (c, e, add) in conds for pl in placements for b in CANONICAL]
    rows = Parallel(n_jobs=a.n_jobs, verbose=5)(delayed(run)(*j) for j in jobs)
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with (a.output / "summary.csv").open("w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(f"{r['placement']:22s} {r['branch']} {r['condition']:48s} span={r.get('span_cycles', np.nan):+.3f} "
              f"R2={r.get('linearity_r2', np.nan):.2f} DV={r.get('dv_fundamental_pp_mv', np.nan):.1f} "
              f"ph={r.get('dv_phase_cycles', np.nan):.2f} f={r.get('frequency_hz', np.nan):.3f}")


if __name__ == "__main__":
    main()
