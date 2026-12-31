"""Figure for the inter-segment knockout audit: wave span per knockout (dot plot) + D-V kymograms under AVB.

Reads results/mechanism_matrix/intersegment_knockout/summary.csv; re-simulates four AVB conditions for kymograms.
Writes figure.png in the same folder.
"""

import csv
import re
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
sys.path.insert(0, os.path.dirname(__file__))
import intersegment_knockout as K
import network
import settings
from pacemaker_placement_network import ATOL, CANONICAL, DURATION_MS, MAX_STEP_MS, RTOL, SAMPLE_MS, initial_state
from wave_tools import muscle_traces

OUT = K.DEFAULT_OUTPUT
BLUE, ORANGE, INK, MUTED, GRID = "#2a78d6", "#eb6834", "#0b0b0b", "#52514e", "#e6e5e0"
XLIM = 1.15


def short(cond):
    c = cond.replace("remove ", "− ").replace("add ", "+ ").replace(" (missing vs Haspel)", "  [missing in ours]")
    c = c.replace("gap ", "gap  ").replace("exc ", "exc  ")
    copies = {"0-AS": "AS₁", "1-AS": "AS₂", "5-VD": "VD₁", "6-VD": "VD₂", "7-VB": "VB₁", "8-VB": "VB₂",
              "9-VA": "VA₁", "10-VA": "VA₂"}
    c = re.sub(r"\b\d+-(AS|DA|DB|DD|VD|VB|VA|Dm|Vm)\b", lambda m: copies.get(m.group(0), m.group(1)), c)
    return c.replace("<->", " ↔ ").replace("->", " → ")


def load():
    rows = list(csv.DictReader((OUT / "summary.csv").open()))
    for r in rows:
        for k in ("span_cycles", "linearity_r2"):
            r[k] = float(r[k]) if r.get(k) not in (None, "") else np.nan
    return rows


def dot_panel(ax, rows, placement, title, order):
    y = {c: i for i, c in enumerate(order)}
    ax.axvspan(-XLIM, 0, color="#f4f1ec", zorder=0)
    ax.axvline(0, color=MUTED, lw=1, zorder=1)
    for branch, col, dy in (("AVA", BLUE, -0.17), ("AVB", ORANGE, 0.17)):
        for r in rows:
            if r["placement"] != placement or r["branch"] != branch:
                continue
            s, r2, yy = r["span_cycles"], r["linearity_r2"], y[r["condition"]] + dy
            if not np.isfinite(s):
                continue
            clipped = abs(s) > XLIM
            x = np.clip(s, -XLIM + 0.04, XLIM - 0.04)
            solid = r2 >= 0.8
            ax.plot(x, yy, "o", ms=8, mfc=col if solid else "white", mec=col, mew=2, zorder=3)
            if clipped:
                ax.annotate(f"{s:+.1f}", (x, yy), xytext=(6 if s > 0 else -6, 0), textcoords="offset points",
                            ha="left" if s > 0 else "right", va="center", fontsize=8, color=MUTED)
    ctrl = [r for r in rows if r["placement"] == placement and r["condition"] == "control"]
    for r in ctrl:
        ax.axvline(r["span_cycles"], color=BLUE if r["branch"] == "AVA" else ORANGE, lw=1, ls=":", zorder=1)
    ax.axhspan(-0.5, 0.5, color="#fff6d6", zorder=0)
    ax.set_xlim(-XLIM, XLIM)
    ax.set_ylim(len(order) - 0.5, -0.5)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([short(c) for c in order], fontsize=9, color=INK)
    ax.set_xlabel("wave span over the body (cycles)", fontsize=9, color=MUTED)
    ax.text(-XLIM + 0.03, len(order) - 0.6, "tail → head", fontsize=9, color=MUTED, va="bottom")
    ax.text(XLIM - 0.03, len(order) - 0.6, "head → tail", fontsize=9, color=MUTED, va="bottom", ha="right")
    ax.set_title(title, fontsize=11, color=INK, loc="left")
    ax.grid(axis="x", color=GRID, lw=0.8)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)


def simulate(edge):
    settings.reset_defaults()
    network.configure()
    if edge is not None:
        settings.E_conn, settings.GJ_conn = K.modified(edge)
    cur = network.drive_vector(IAVB=CANONICAL["AVB"])
    t = np.arange(0.0, DURATION_MS + 0.5 * SAMPLE_MS, SAMPLE_MS)
    sol = solve_ivp(lambda _, x: network.rhs_vw(x, cur, passive_indices=network.muscle_indices()), (0, DURATION_MS),
                    initial_state("rest"), method="BDF", t_eval=t, max_step=MAX_STEP_MS, rtol=RTOL, atol=ATOL)
    _, _, d, v = muscle_traces(sol.y[: network.N_CELLS])
    keep = sol.t >= sol.t[-1] - 4000
    return (sol.t[keep] - sol.t[keep][0]) / 1000, (d - v)[:, keep]


def main():
    rows = load()
    edges = K.inter_edges()
    conds = ["control"] + [f"remove {K.label(e)}" for e in edges] + [c for c in {r["condition"] for r in rows} if c.startswith("add")]
    fig = plt.figure(figsize=(15, 13), facecolor="#fcfcfb")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.35, 1], hspace=0.32, wspace=0.08, left=0.2, right=0.98, top=0.9, bottom=0.05)
    a1, a2 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    dot_panel(a1, rows, "AS+DA+DB+DD+VD+VB+VA", "A  w in every neuron (current model)", conds)
    dot_panel(a2, rows, "AS+DA+DB+VD+VB", "B  w in AS, DA, DB, VD, VB (reversing placement)", conds)
    a2.set_yticklabels([])
    fig.text(0.2, 0.965, "Which connection between segments sets the wave's direction?", fontsize=15, weight="bold", color=INK)
    fig.text(0.2, 0.94, "Each row removes one connection at all five boundaries. Dots: AVA (blue) and AVB (orange, the forward "
             "command; should run head → tail).\nHollow = poor fit (R² < 0.8). Dotted lines = control. Values beyond ±1.15 are pinned to the edge and printed.",
             fontsize=10, color=MUTED)
    picks = [("control", None), ("− gap AS ↔ VA(s+1)", ("G", 0, 9, "pair")), ("− gap VB ↔ DB(s+1)", ("G", 8, 3, "pair")),
             ("− gap DB ↔ DB(s+1)", ("G", 3, 3, "pair"))]
    sub = gs[1, :].subgridspec(1, 4, wspace=0.12)
    for i, (name, edge) in enumerate(picks):
        ax = fig.add_subplot(sub[0, i])
        t, dv = simulate(edge)
        lim = np.nanmax(np.abs(dv))
        ax.imshow(dv, aspect="auto", cmap="RdBu_r", vmin=-lim, vmax=lim, extent=[t[0], t[-1], 5.5, -0.5],
                  interpolation="nearest")
        ax.set_title(f"AVB: {name}", fontsize=10, color=INK, loc="left")
        ax.set_xlabel("time (s)", fontsize=9, color=MUTED)
        ax.set_yticks(range(6))
        ax.set_yticklabels(["0 head", "1", "2", "3", "4", "5 tail"] if i == 0 else [], fontsize=9)
        r = next(r for r in rows if r["placement"] == "AS+DA+DB+DD+VD+VB+VA" and r["branch"] == "AVB" and
                 (r["condition"] == "control" if edge is None else r["condition"] == f"remove {K.label(edge)}"))
        ax.text(0.02, 0.03, f"span {r['span_cycles']:+.2f}, R² {r['linearity_r2']:.2f}", transform=ax.transAxes,
                fontsize=9, color=INK, bbox=dict(fc="white", ec="none", alpha=0.85, pad=2))
    fig.text(0.2, 0.385, "C  Dorsal minus ventral muscle voltage per segment, AVB, w everywhere (red = dorsal contracted). "
             "Stripes sloping down-right = head → tail; down-left = tail → head.\n"
             "Removing DB ↔ DB(s+1) breaks the wave into uncoordinated segments; its +0.98 span is not a real head → tail wave.", fontsize=10, color=MUTED)
    fig.savefig(OUT / "figure.png", dpi=140, facecolor=fig.get_facecolor())
    print(OUT / "figure.png")


if __name__ == "__main__":
    main()
