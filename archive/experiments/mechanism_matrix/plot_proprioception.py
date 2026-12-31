"""Figure: wave span vs proprioceptive gain (by sensing mode, placement, command) + four D-V kymograms."""

import csv
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from joblib import Parallel, delayed
from scipy.integrate import solve_ivp

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
sys.path.insert(0, os.path.dirname(__file__))
import network
import proprioception_network as P
import settings
from pacemaker_placement_network import ATOL, CANONICAL, DURATION_MS, MAX_STEP_MS, RTOL, SAMPLE_MS, initial_state
from wave_tools import muscle_traces

OUT = P.DEFAULT_OUTPUT
INK, MUTED, GRID, SURF = "#0b0b0b", "#52514e", "#e6e5e0", "#fcfcfb"
MODE_COL = {"B_anterior": "#2a78d6", "A_posterior": "#eb6834", "both": "#1baf7a"}
MODE_LAB = {"B_anterior": "B senses segment in front", "A_posterior": "A senses segment behind", "both": "both"}
PL = {"AS+DA+DB+DD+VD+VB+VA": "w in every neuron", "AS+DA+DB+VD+VB": "w in AS, DA, DB, VD, VB"}


def load():
    rows = list(csv.DictReader((OUT / "summary_tau100.csv").open()))
    for r in rows:
        for k in ("span_cycles", "linearity_r2", "gain_pA_per_mV", "dv_fundamental_pp_mv"):
            r[k] = float(r[k]) if r.get(k) not in (None, "", "nan") else np.nan
    return rows


def panel(ax, rows, placement, branch):
    want = 1 if branch == "AVB" else -1
    ax.axhspan(0, 0.75 * want, color="#e8f3ea", zorder=0)
    ax.axhline(0, color=MUTED, lw=1)
    ctrl = next(r for r in rows if r["placement"] == placement and r["branch"] == branch and r["mode"] == "off")
    for mode, col in MODE_COL.items():
        rs = sorted([r for r in rows if r["placement"] == placement and r["branch"] == branch and r["mode"] == mode],
                    key=lambda r: r["gain_pA_per_mV"])
        g = [0.0] + [r["gain_pA_per_mV"] for r in rs]
        s = [ctrl["span_cycles"]] + [r["span_cycles"] for r in rs]
        r2 = [ctrl["linearity_r2"]] + [r["linearity_r2"] for r in rs]
        ax.plot(g, s, "-", color=col, lw=2, zorder=2, label=MODE_LAB[mode])
        for gi, si, ri in zip(g, s, r2):
            if np.isfinite(si):
                ax.plot(gi, si, "o", ms=8, mfc=col if ri >= 0.8 else "white", mec=col, mew=2, zorder=3)
            else:
                ax.plot(gi, 0, "x", ms=9, mew=2.5, color=col, zorder=3)
    ax.set_xlim(-0.02, 0.42)
    ax.set_ylim(-0.75, 0.75)
    ax.set_xticks([0, 0.05, 0.1, 0.2, 0.4])
    ax.grid(color=GRID, lw=0.8)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    corr = "head → tail" if branch == "AVB" else "tail → head"
    ax.set_title(f"{branch} ({'forward' if branch == 'AVB' else 'backward'}) · {PL[placement]}", fontsize=10.5,
                 color=INK, loc="left")
    ax.text(0.41, 0.7 * want, f"correct: {corr}", ha="right", va="center", fontsize=9, color="#2f7d32")


def sim(placement, mode, gain, branch):
    settings.reset_defaults()
    network.configure()
    c = network.classes
    neurons = np.flatnonzero(c <= 7)
    from pacemaker_placement_network import placement_classes
    rf = neurons[~np.isin(c, placement_classes(placement))[neurons]]
    cur = network.drive_vector(IAVA=CANONICAL[branch] if branch == "AVA" else 0.0,
                               IAVB=CANONICAL[branch] if branch == "AVB" else 0.0)
    kw = {"passive_indices": network.muscle_indices()}
    if rf.size:
        kw["recovery_free_indices"] = rf
    fb, fa = P.MODES[mode]
    rhs, n = P.make_rhs(cur, kw, gain * fb, gain * fa, 100.0)
    t = np.arange(0.0, DURATION_MS + 0.5 * SAMPLE_MS, SAMPLE_MS)
    sol = solve_ivp(rhs, (0, DURATION_MS), np.concatenate([initial_state("rest"), np.zeros(n)]), method="BDF",
                    t_eval=t, max_step=MAX_STEP_MS, rtol=RTOL, atol=ATOL)
    _, _, d, v = muscle_traces(sol.y[: network.N_CELLS])
    keep = sol.t >= sol.t[-1] - 4000
    return (sol.t[keep] - sol.t[keep][0]) / 1000, (d - v)[:, keep]


def main():
    rows = load()
    fig = plt.figure(figsize=(15, 13.5), facecolor=SURF)
    gs = fig.add_gridspec(2, 1, height_ratios=[1.25, 1], hspace=0.28, left=0.07, right=0.98, top=0.9, bottom=0.05)
    top = gs[0].subgridspec(2, 2, hspace=0.38, wspace=0.12)
    for i, branch in enumerate(("AVB", "AVA")):
        for j, pl in enumerate(PL):
            ax = fig.add_subplot(top[i, j])
            panel(ax, rows, pl, branch)
            if j == 0:
                ax.set_ylabel("wave span over body (cycles)", fontsize=9, color=MUTED)
            if i == 1:
                ax.set_xlabel("proprioceptive gain (pA per mV of curvature proxy)", fontsize=9, color=MUTED)
            if i == 0 and j == 1:
                ax.legend(loc="lower right", fontsize=9, frameon=False)
    fig.text(0.07, 0.965, "Can proprioception set the wave's direction?", fontsize=15, weight="bold", color=INK)
    fig.text(0.07, 0.935, "Curvature proxy per segment from its own muscles (τ = 100 ms); B neurons sense the segment in "
             "front, A neurons the segment behind. Gain 0 = control. Green band = biologically correct direction.\n"
             "Hollow = poor fit (R² < 0.8); × = no rhythm. With no w in any neuron, no mode or gain produced a rhythm "
             "(not shown). AVA is sensitive to solver settings (its control moved from −0.21 to −0.33 here).",
             fontsize=10, color=MUTED)
    picks = [("AVB control", ("AS+DA+DB+DD+VD+VB+VA", "off", 0.0, "AVB")),
             ("AVB, B senses front, g 0.2", ("AS+DA+DB+DD+VD+VB+VA", "B_anterior", 0.2, "AVB")),
             ("AVA control", ("AS+DA+DB+DD+VD+VB+VA", "off", 0.0, "AVA")),
             ("AVA, B senses front, g 0.2", ("AS+DA+DB+DD+VD+VB+VA", "B_anterior", 0.2, "AVA"))]
    sims = Parallel(n_jobs=4)(delayed(sim)(*p) for _, p in picks)
    bot = gs[1].subgridspec(1, 4, wspace=0.1)
    for k, ((name, p), (t, dv)) in enumerate(zip(picks, sims)):
        ax = fig.add_subplot(bot[0, k])
        lim = np.nanmax(np.abs(dv))
        ax.imshow(dv, aspect="auto", cmap="RdBu_r", vmin=-lim, vmax=lim, extent=[t[0], t[-1], 5.5, -0.5])
        ax.set_title(name, fontsize=10, color=INK, loc="left")
        ax.set_yticks(range(6))
        ax.set_yticklabels(["0 head", "1", "2", "3", "4", "5 tail"] if k == 0 else [], fontsize=9)
        ax.set_xlabel("time (s)", fontsize=9, color=MUTED)
        r = next(r for r in rows if (r["placement"], r["mode"], r["gain_pA_per_mV"], r["branch"]) == (p[0], p[1], p[2], p[3]))
        ax.text(0.02, 0.03, f"span {r['span_cycles']:+.2f}, R² {r['linearity_r2']:.2f}", transform=ax.transAxes,
                fontsize=9, color=INK, bbox=dict(fc="white", ec="none", alpha=0.85, pad=2))
    fig.text(0.07, 0.405, "D−V muscle signal per segment, w in every neuron (red = dorsal contracted). "
             "Stripes sloping down-right = head → tail; down-left = tail → head.", fontsize=10, color=MUTED)
    fig.savefig(OUT / "figure.png", dpi=140, facecolor=SURF)
    print(OUT / "figure.png")


if __name__ == "__main__":
    main()
