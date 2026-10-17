"""Whole 102-cell network at E_inh in {-50, -85, -100, -150} mV, AVA 3.0 and AVB 2.5 pA.

Canonical reference protocol (passive muscles, exact rest, 30 s BDF, rtol 1e-6, atol 1e-8, max step 2.5 ms, first
half discarded), D-V = SUM of a segment's 3 dorsal minus SUM of its 3 ventral muscle voltages. Only settings.E_syni
changes. Per run: body frequency (dorsal-sum fundamental), each segment's own D-V fundamental (locked if all agree
within 2 %), D-V phase per segment relative to segment 0 (cycles), D-V wave span, linearity R^2, neuron latch counts
(post-transient ptp < 5 mV: 'latched' if mean V > T, else 'silent').  The -100 mV row is the Part 1 reference.

    python experiments/whole_network/einh_sweep.py [--output results/einh_2026-10-17/whole_network] [--n-jobs 6]
"""

import argparse
import csv
import os
import sys
from pathlib import Path

# The AVA reference (-0.2124) only reproduces with single-threaded BLAS (matmul roundoff changes the trajectory).
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "mechanism_matrix"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from joblib import Parallel, delayed
from scipy.integrate import solve_ivp

import graded_metrics as gm
import network
import settings
from pacemaker_placement_network import ATOL, CANONICAL, DURATION_MS, MAX_STEP_MS, RTOL, SAMPLE_MS
from wave_tools import exact_rest_state, muscle_traces

E_VALUES = (-50.0, -85.0, -100.0, -150.0)
LOCK_TOL = 0.02  # relative spread of segment D-V frequencies counted as locked


def run(e_inh, branch):
    settings.reset_defaults()
    network.configure()
    settings.E_syni = float(e_inh)
    current = network.drive_vector(IAVA=CANONICAL[branch] if branch == "AVA" else 0.0,
                                   IAVB=CANONICAL[branch] if branch == "AVB" else 0.0)
    kw = {"passive_indices": network.muscle_indices()}
    t = np.arange(0.0, DURATION_MS + 0.5 * SAMPLE_MS, SAMPLE_MS)
    sol = solve_ivp(lambda _, x: network.rhs_vw(x, current, **kw), (0.0, DURATION_MS), exact_rest_state(),
                    method="BDF", t_eval=t, max_step=MAX_STEP_MS, rtol=RTOL, atol=ATOL)
    row = {"E_inh_mV": e_inh, "command": branch, "drive_pA": CANONICAL[branch], "solver_ok": sol.success}
    if not sol.success:
        return row, None
    cut = t.size // 2
    tt, v = sol.t[cut:] - sol.t[cut], sol.y[: network.N_CELLS, cut:]
    _, _, dorsal, ventral = muscle_traces(v)
    dv = dorsal - ventral
    f = gm.segment_phase_profile(tt, dorsal)["frequency_hz"]
    prof = gm.segment_phase_profile(tt, dv, f)
    seg_f = np.array([gm.fundamental_frequency(tt, x) for x in dv])
    spread = (np.nanmax(seg_f) - np.nanmin(seg_f)) / np.nanmean(seg_f) if np.isfinite(seg_f).any() else np.nan
    classes = network.classes
    nv = v[classes <= 7]
    flat = np.ptp(nv, axis=1) < 5.0
    row.update({
        "body_frequency_hz": f,
        **{f"dv_freq_seg{k}_hz": seg_f[k] for k in range(len(seg_f))},
        "dv_freq_spread_rel": spread,
        "dv_locked": bool(np.isfinite(spread) and spread < LOCK_TOL),
        **{f"dv_phase_seg{k}_cycles": prof["lags_cycles"][k] for k in range(len(seg_f))},
        "span_cycles": prof["span_cycles"], "linearity_r2": prof["linearity_r2"], "direction": prof["direction"],
        "dv_phase_seg0_dorsal_vs_ventral": gm.dv_phase(tt, dorsal[0], ventral[0], f)[0] if np.isfinite(f) else np.nan,
        "dv_fundamental_pp_mv_mean": float(np.mean([gm.swing_metrics(tt, x, f)["fundamental_pp_mv"] for x in dv]))
        if np.isfinite(f) else 0.0,
        "neurons_latched": int(np.sum(flat & (nv.mean(axis=1) > settings.T))),
        "neurons_silent": int(np.sum(flat & (nv.mean(axis=1) <= settings.T))),
        "neurons_oscillating": int(np.sum(~flat)),
        "n_neurons": int(nv.shape[0]),
    })
    return row, (tt, dv)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", type=Path, default=Path("results/einh_2026-10-17/whole_network"))
    ap.add_argument("--n-jobs", type=int, default=6)
    a = ap.parse_args(argv)
    a.output.mkdir(parents=True, exist_ok=True)
    jobs = [(e, b) for e in E_VALUES for b in CANONICAL]
    out = Parallel(n_jobs=a.n_jobs)(delayed(run)(*j) for j in jobs)
    rows = [r for r, _ in out]
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with (a.output / "whole_network_einh.csv").open("w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)

    fig, axes = plt.subplots(len(E_VALUES), len(CANONICAL), figsize=(9, 2.3 * len(E_VALUES)), sharex=True)
    lim = max(np.abs(x[1]).max() for _, x in out if x is not None)
    for (e, b), (row, data) in zip(jobs, out):
        ax = axes[E_VALUES.index(e), list(CANONICAL).index(b)]
        if data is None:
            ax.set_title(f"E_inh {e:.0f}, {b}: solver failed")
            continue
        tt, dv = data
        m = tt <= 10000.0
        im = ax.imshow(dv[:, m], aspect="auto", origin="upper", cmap="RdBu_r", vmin=-lim, vmax=lim,
                       extent=[0, tt[m][-1] / 1000, dv.shape[0] - 0.5, -0.5])
        ax.set_title(f"E_inh {e:.0f} mV, {b} {CANONICAL[b]} pA\n"
                     f"f={row['body_frequency_hz']:.2f} Hz, span={row['span_cycles']:+.3f}, locked={row['dv_locked']}", fontsize=8)
        ax.set_ylabel("segment (0=head)")
    for ax in axes[-1]:
        ax.set_xlabel("time in kept window (s)")
    fig.colorbar(im, ax=axes, label="D-V (summed, mV)", shrink=0.8)
    fig.savefig(a.output / "whole_network_einh_kymograms.png", dpi=130, bbox_inches="tight")
    for r in rows:
        print(f"E={r['E_inh_mV']:6.0f} {r['command']} f={r.get('body_frequency_hz', np.nan):.3f} "
              f"span={r.get('span_cycles', np.nan):+.4f} R2={r.get('linearity_r2', np.nan):.2f} "
              f"locked={r.get('dv_locked')} spread={r.get('dv_freq_spread_rel', np.nan):.3f} "
              f"latched={r.get('neurons_latched')} silent={r.get('neurons_silent')} osc={r.get('neurons_oscillating')}")


if __name__ == "__main__":
    main()
