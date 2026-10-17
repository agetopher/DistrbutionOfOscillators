"""Whole-network (102-cell) G_gap sweep 0-0.03 nS with passive muscles.

Same protocol as experiments/whole_network/ggap_sweep_no_muscle_recovery.py (exact-rest start, AVA 3.0 /
AVB 2.5 pA, 30 s, BDF, max step 2.5 ms, rtol 1e-6, atol 1e-8, first 50% discarded) with passive muscles.
Wave metrics: NEW = phase of the fundamental of each segment's D-V signal (summed dorsal minus summed
ventral muscle voltage) relative to segment 0, unwrapped along the body (graded_metrics.segment_phase_profile); OLD = peak-period +
cross-correlation lag (wave_tools.summarize) recomputed on the passive traces.  Latching-without-w
values are read from results/whole_network_ggap_sweep_no_muscle_recovery/ggap_sweep_summary.csv.

    python experiments/passive_muscle/ggap_sweep_network_passive.py [--g-gaps ...] [--branches AVA AVB]
"""

import argparse
import csv
import os
import sys
from pathlib import Path
from types import SimpleNamespace

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from joblib import Parallel, delayed

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))

import graded_metrics as gm
import network
import settings
from passive_muscle_tools import simulate_network
from wave_tools import N_SEGMENTS, muscle_traces, summarize

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT = ROOT / "results" / "passive_muscle" / "network_ggap_sweep"
LATCHING_CSV = ROOT / "results" / "whole_network_ggap_sweep_no_muscle_recovery" / "ggap_sweep_summary.csv"
DRIVES = {"AVA": 3.0, "AVB": 2.5}
COLORS = {"AVA": "#3569a8", "AVB": "#d06b32"}
SEG = SimpleNamespace(transient_fraction=0.5, duration_ms=30000.0, sample_ms=10.0)


def run_point(branch, g):
    settings.reset_defaults()
    network.configure()
    settings.G_gap = float(g)
    time, v = simulate_network(branch, DRIVES[branch], "passive")
    old = summarize(branch, "passive", time, v, np.array([], dtype=int), SEG, DRIVES[branch])
    t, vs = old["time"], old["voltage"]
    dv = old["dorsal"] - old["ventral"]
    dprof = gm.segment_phase_profile(t, old["dorsal"])  # frequency from dorsal traces, not dv
    prof = gm.segment_phase_profile(t, dv, dprof["frequency_hz"])
    vprof = gm.segment_phase_profile(t, old["ventral"], prof["frequency_hz"])
    f = prof["frequency_hz"]
    row = {
        "branch": branch, "g_gap": g,
        "frequency_hz": f, "span_cycles": prof["span_cycles"], "lag_ms_per_segment": prof["slope_ms_per_segment"],
        "linearity_r2": prof["linearity_r2"], "direction": prof["direction"],
        "dv_fundamental_pp_mv": float(np.mean([gm.swing_metrics(t, tr, f)["fundamental_pp_mv"] for tr in dv])),
        "dorsal_span_cycles": dprof["span_cycles"], "dorsal_linearity_r2": dprof["linearity_r2"],
        "ventral_span_cycles": vprof["span_cycles"], "ventral_linearity_r2": vprof["linearity_r2"],
        "dorsal_fundamental_pp_mv": float(np.mean([gm.swing_metrics(t, tr, f)["fundamental_pp_mv"] for tr in old["dorsal"]])),
        "ventral_fundamental_pp_mv": float(np.mean([gm.swing_metrics(t, tr, f)["fundamental_pp_mv"] for tr in old["ventral"]])),
        "old_frequency_hz": old["summary"]["frequency_hz"], "old_span_cycles": old["summary"]["body_phase_span_cycles"],
        "old_lag_ms_per_segment": old["summary"]["lag_per_segment_ms"], "old_linearity_r2": old["summary"]["phase_linearity_r2"],
        "lags_ms": " ".join(f"{x:.0f}" for x in prof["lags_ms"]),
    }
    win = t >= t[-1] - 5000.0
    dorsal_idx, ventral_idx = old["dorsal_indices"], old["ventral_indices"]
    return row, (t[win] / 1000, vs[dorsal_idx][:, win], vs[ventral_idx][:, win], prof["lags_ms"])


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--g-gaps", type=float, nargs="+", default=[0.0, 0.005, 0.01, 0.015, 0.02, 0.025, 0.03])
    p.add_argument("--branches", nargs="+", default=["AVA", "AVB"])
    p.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    p.add_argument("--n-jobs", type=int, default=-1)
    a = p.parse_args(argv)
    a.output.mkdir(parents=True, exist_ok=True)
    jobs = [(b, g) for b in a.branches for g in a.g_gaps]
    out = Parallel(n_jobs=a.n_jobs)(delayed(run_point)(*j) for j in jobs)
    lat = {}
    if LATCHING_CSV.exists():
        for r in csv.DictReader(LATCHING_CSV.open()):
            lat[r["branch"], round(float(r["g_gap"]), 6)] = r
    rows = []
    for r, _ in out:
        L = lat.get((r["branch"], round(r["g_gap"], 6)))
        if L:
            r.update({"latching_frequency_hz": float(L["frequency_hz"]), "latching_span_cycles": float(L["body_phase_span_cycles"]),
                      "latching_linearity_r2": float(L["phase_linearity_r2"]), "latching_direction": L["wave_direction"]})
        rows.append(r)
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with (a.output / "ggap_sweep_summary.csv").open("w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    look = {(r["branch"], r["g_gap"]): x for (r, x) in out}
    fig, axes = plt.subplots(4, len(a.g_gaps), figsize=(2.9 * len(a.g_gaps), 10), sharey=True, squeeze=False)
    for row_i, (b, side) in enumerate([(b, s) for b in ("AVA", "AVB") for s in (1, 2)]):
        for j, g in enumerate(a.g_gaps):
            ax = axes[row_i, j]
            if (b, g) not in look:
                ax.axis("off"); continue
            t, d, v, _ = look[b, g]
            m = ax.imshow(d if side == 1 else v, aspect="auto", extent=[t[0], t[-1], N_SEGMENTS * (3 if True else 1), 0],
                          cmap="viridis", vmin=-75, vmax=-50)
            ax.set_title(f"{b} {'dorsal' if side == 1 else 'ventral'} G_gap={g:g}", fontsize=7)
    fig.suptitle("Whole network, passive muscles: kymograms (rows = 18 muscle cells anterior to posterior, colour -75..-50 mV)")
    fig.tight_layout(rect=(0, 0, 0.97, 0.96))
    cax = fig.add_axes([0.975, 0.15, 0.01, 0.7]); fig.colorbar(m, cax=cax, label="mV")
    fig.savefig(a.output / "ggap_sweep_kymograms.png", dpi=130)
    plt.close(fig)
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    for ax, (k, lab, lk) in zip(axes.flat, [("frequency_hz", "frequency (Hz)", "latching_frequency_hz"),
                                            ("span_cycles", "body phase span (cycles; <0 = post->ant)", "latching_span_cycles"),
                                            ("linearity_r2", "lag linearity R2", "latching_linearity_r2"),
                                            ("dv_fundamental_pp_mv", "D-V fundamental p-p (mV)", None)]):
        for b in a.branches:
            rs = [r for r in rows if r["branch"] == b]
            ax.plot([r["g_gap"] for r in rs], [r[k] for r in rs], "o-", color=COLORS[b], label=f"{b} passive")
            if lk and lk in rs[0]:
                ax.plot([r["g_gap"] for r in rs], [r.get(lk, np.nan) for r in rs], "s--", color=COLORS[b], alpha=.6, label=f"{b} latching (no w)")
        ax.set_xlabel("G_gap (nS)"); ax.set_ylabel(lab, fontsize=8); ax.grid(alpha=.2)
    axes[0, 0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(a.output / "ggap_sweep_metrics.png", dpi=150)
    plt.close(fig)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)
    for ax, b in zip(axes, ("AVA", "AVB")):
        for g in a.g_gaps:
            if (b, g) in look:
                ax.plot(range(N_SEGMENTS), look[b, g][3], "o-", label=f"{g:g}")
        ax.set_title(b); ax.set_xlabel("segment"); ax.axhline(0, color=".7"); ax.grid(alpha=.2)
    axes[0].set_ylabel("D-V lag vs segment 0 (ms)"); axes[1].legend(title="G_gap", fontsize=7)
    fig.savefig(a.output / "ggap_sweep_phase_profiles.png", dpi=150)
    plt.close(fig)
    for r in rows:
        print(f"{r['branch']} g={r['g_gap']:<6g} f={r['frequency_hz']:.3f} span={r['span_cycles']:+.3f} R2={r['linearity_r2']:.3f} {r['direction']:22s} "
              f"lag/seg={r['lag_ms_per_segment']:+.0f}ms DVfund={r['dv_fundamental_pp_mv']:.1f} (D R2={r['dorsal_linearity_r2']:.2f} V R2={r['ventral_linearity_r2']:.2f}) | old span={r['old_span_cycles']:+.3f} R2={r['old_linearity_r2']:.2f} "
              f"| latching f={r.get('latching_frequency_hz', np.nan):.3f} span={r.get('latching_span_cycles', np.nan):+.3f} R2={r.get('latching_linearity_r2', np.nan):.2f} {r.get('latching_direction','')}")


if __name__ == "__main__":
    main()
