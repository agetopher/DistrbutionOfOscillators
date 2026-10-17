"""Whole network (102 cells, passive muscles): which neurons keep the recovery variable w?

First cells of the mechanism matrix (vault: "A whole-animal DoO paper asks where oscillators must sit
and what sets wave direction"). A neuron WITH w is a potential pacemaker (relaxation oscillator under
drive); a neuron WITHOUT w keeps its bistable current (rest/plateau switch) but cannot terminate a
plateau on its own -- the Olivares-style "network only" condition.

Placements (classes keeping w; all other neurons are recovery-free, muscles always passive):
  all  : AS DA DB DD VD VB VA   (current model)
  none : -                      (no intrinsic pacemakers; network oscillation only)
  A    : DA VA
  B    : DB VB

Part 1: each placement at the canonical operating points (AVA 3.0 / AVB 2.5 pA), exact-rest start.
Part 2: 'none' over a drive sweep, from exact rest and two random initial voltages, because removing
w moves the oscillation boundary.

Protocol as experiments/passive_muscle/ggap_sweep_network_passive.py: reduced V-w system, BDF,
30 s, max step 2.5 ms, rtol 1e-6, atol 1e-8, first 50% discarded; wave from the fundamental phase
of each segment's D-V signal (frequency from the dorsal traces).

    python experiments/mechanism_matrix/pacemaker_placement_network.py [--n-jobs 8]
"""

import argparse
import csv
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from joblib import Parallel, delayed
from scipy.integrate import solve_ivp

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))

import graded_metrics as gm
import network
import settings
from wave_tools import N_SEGMENTS, exact_rest_state, muscle_traces

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT = ROOT / "results" / "mechanism_matrix" / "pacemaker_placement_network"
CANONICAL = {"AVA": 3.0, "AVB": 2.5}
CLASS_NAMES = {1: "AS", 2: "DA", 3: "DB", 4: "DD", 5: "VD", 6: "VB", 7: "VA"}
PLACEMENTS = {"all": (1, 2, 3, 4, 5, 6, 7), "none": (), "A": (2, 7), "B": (3, 6)}
DURATION_MS, SAMPLE_MS, MAX_STEP_MS, RTOL, ATOL = 30000.0, 10.0, 2.5, 1e-6, 1e-8
RHYTHM_PP_MV = 5.0  # neuron fundamental p-p above this counts as rhythmic


def placement_classes(placement):
    """Named placement, or a code like 'AS+DA+VA' (class names joined by '+'; '' = none)."""
    if placement in PLACEMENTS:
        return PLACEMENTS[placement]
    inv = {v: k for k, v in CLASS_NAMES.items()}
    return tuple(inv[n] for n in placement.split("+") if n)


def initial_state(ic):
    x = exact_rest_state()
    if ic == "rest":
        return x
    rng = np.random.default_rng(int(ic.replace("rand", "")))
    x[: network.N_CELLS] = rng.uniform(settings.L, settings.H, network.N_CELLS)
    return x


def run_point(placement, branch, drive, ic):
    settings.reset_defaults()
    network.configure()
    classes = network.classes
    neurons = np.flatnonzero(classes <= 7)
    keep_w = np.isin(classes, placement_classes(placement))
    recovery_free = neurons[~keep_w[neurons]]
    current = network.drive_vector(IAVA=drive if branch == "AVA" else 0.0,
                                   IAVB=drive if branch == "AVB" else 0.0)
    kw = {"passive_indices": network.muscle_indices()}
    if recovery_free.size:
        kw["recovery_free_indices"] = recovery_free
    time = np.arange(0.0, DURATION_MS + 0.5 * SAMPLE_MS, SAMPLE_MS)
    sol = solve_ivp(lambda _, x: network.rhs_vw(x, current, **kw), (0.0, DURATION_MS), initial_state(ic),
                    method="BDF", t_eval=time, max_step=MAX_STEP_MS, rtol=RTOL, atol=ATOL)
    row = {"placement": placement, "branch": branch, "drive_pA": drive, "ic": ic, "solver_ok": sol.success}
    if not sol.success:
        return row, None
    cut = int(0.5 * sol.t.size)
    t = sol.t[cut:] - sol.t[cut]
    v = sol.y[: network.N_CELLS, cut:]
    _, _, dorsal, ventral = muscle_traces(v)
    dv = dorsal - ventral
    dprof = gm.segment_phase_profile(t, dorsal)
    f = dprof["frequency_hz"]
    prof = gm.segment_phase_profile(t, dv, f)
    neuron_v = v[neurons]
    nf = gm.reference_frequency(t, list(neuron_v))
    neuron_fund = [gm.swing_metrics(t, tr, nf)["fundamental_pp_mv"] for tr in neuron_v] if np.isfinite(nf) else [0.0]
    plateau_frac = float(np.mean(neuron_v.mean(axis=1) > settings.T))
    row.update({
        "neuron_frequency_hz": nf,
        "max_neuron_fundamental_pp_mv": float(np.max(neuron_fund)),
        "rhythmic": bool(np.isfinite(nf) and np.max(neuron_fund) >= RHYTHM_PP_MV),
        "fraction_neurons_mean_above_T": plateau_frac,
        "muscle_frequency_hz": f,
        "dv_fundamental_pp_mv": float(np.mean([gm.swing_metrics(t, tr, f)["fundamental_pp_mv"] for tr in dv])) if np.isfinite(f) else 0.0,
        "dv_phase_cycles": gm.dv_phase(t, dorsal[0], ventral[0], f)[0] if np.isfinite(f) else np.nan,
        "span_cycles": prof["span_cycles"], "lag_ms_per_segment": prof["slope_ms_per_segment"],
        "linearity_r2": prof["linearity_r2"], "direction": prof["direction"],
        "lags_ms": " ".join(f"{x:.0f}" for x in prof["lags_ms"]) if np.all(np.isfinite(prof["lags_ms"])) else "",
    })
    win = t >= t[-1] - 5000.0
    return row, (t[win] / 1000.0, dorsal[:, win], ventral[:, win])


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    p.add_argument("--n-jobs", type=int, default=-1)
    p.add_argument("--atlas", action="store_true",
                   help="all 128 class subsets at the canonical operating points (exact rest); no drive sweep")
    p.add_argument("--sweep-drives", type=float, nargs="+", default=[1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
    a = p.parse_args(argv)
    a.output.mkdir(parents=True, exist_ok=True)
    if a.atlas:
        from itertools import combinations
        names = [CLASS_NAMES[k] for k in sorted(CLASS_NAMES)]
        subsets = ["+".join(c) for r in range(len(names) + 1) for c in combinations(names, r)]
        jobs = [(pl, b, CANONICAL[b], "rest") for pl in subsets for b in CANONICAL]
        out = Parallel(n_jobs=a.n_jobs, verbose=5)(delayed(run_point)(*j) for j in jobs)
        rows = [r for r, _ in out]
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with (a.output / "atlas_summary.csv").open("w", newline="") as h:
            w = csv.DictWriter(h, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)
        return
    jobs = [(pl, b, CANONICAL[b], "rest") for pl in PLACEMENTS for b in CANONICAL]
    jobs += [("none", b, d, ic) for b in CANONICAL for d in a.sweep_drives for ic in ("rest", "rand1", "rand2")
             if not (d == CANONICAL[b] and ic == "rest")]
    out = Parallel(n_jobs=a.n_jobs, verbose=5)(delayed(run_point)(*j) for j in jobs)
    rows = [r for r, _ in out]
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with (a.output / "summary.csv").open("w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    canon = [(r, x) for r, x in out if r["ic"] == "rest" and r["drive_pA"] == CANONICAL[r["branch"]]]
    fig, axes = plt.subplots(2 * len(CANONICAL), len(PLACEMENTS), figsize=(3.2 * len(PLACEMENTS), 9), squeeze=False)
    for j, pl in enumerate(PLACEMENTS):
        for i, b in enumerate(CANONICAL):
            match = [x for r, x in canon if r["placement"] == pl and r["branch"] == b]
            for s, side in enumerate(("dorsal", "ventral")):
                ax = axes[2 * i + s, j]
                if not match or match[0] is None:
                    ax.axis("off"); continue
                t, d, v = match[0]
                ax.imshow(d if s == 0 else v, aspect="auto", extent=[t[0], t[-1], N_SEGMENTS, 0], cmap="viridis",
                          vmin=-75, vmax=-50)
                ax.set_title(f"w in {pl} | {b} {side}", fontsize=8)
                ax.set_ylabel("segment (head=0)", fontsize=7)
    fig.suptitle("Pacemaker placement, whole network, passive muscles: muscle kymograms (last 5 s)")
    fig.tight_layout()
    fig.savefig(a.output / "canonical_kymograms.png", dpi=130)
    plt.close(fig)
    for r in rows:
        print(f"{r['placement']:5s} {r['branch']} {r['drive_pA']:.1f}pA {r['ic']:5s} ok={r['solver_ok']} "
              f"rhythmic={r.get('rhythmic')} fN={r.get('neuron_frequency_hz', np.nan):.3f} "
              f"maxNfund={r.get('max_neuron_fundamental_pp_mv', np.nan):.1f} aboveT={r.get('fraction_neurons_mean_above_T', np.nan):.2f} "
              f"DV={r.get('dv_fundamental_pp_mv', np.nan):.1f} DVphase={r.get('dv_phase_cycles', np.nan):.2f} "
              f"span={r.get('span_cycles', np.nan):+.3f} R2={r.get('linearity_r2', np.nan):.2f} {r.get('direction', '')}")


if __name__ == "__main__":
    main()
