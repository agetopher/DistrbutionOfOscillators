"""Class-level ablation (7 classes x AVA/AVB + controls) with passive muscles.

Same protocol as experiments/ablation/class_ablation.py (cells of a class clamped at rest and
removed from chemical/electrical coupling; exact-rest start, 30 s, BDF, max step 5 ms, rtol 1e-3,
atol 1e-6, first 50% discarded) but muscles are passive.  Each row carries the NEW graded metrics
(src/graded_metrics.py; ratios are relative to the passive control of the same drive) and the OLD
metrics recomputed on the passive traces (dorsal-mean peak frequency, prominence 10; peak-timing
D-V phase; ptp >= 5 mV 'recruited'), plus the stored latching result from
results/class_ablation/run_summary.csv for cell-by-cell comparison.

Primary readout is the D-V signal (summed dorsal minus summed ventral muscle V): its fundamental swing relative
to the passive control ('dv_ratio_to_control').  Regime (new): 'silent' if the D-V signal has no rhythm;
'rhythmic_one_sided' if one side's fundamental swing is < 25% of its passive-control value; else 'rhythmic'.

    python experiments/passive_muscle/class_ablation_passive.py
"""

import argparse
import csv
import json
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from joblib import Parallel, delayed

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))

import analysis
import frequency_locking
import graded_metrics as gm
import segment
import settings
from passive_muscle_tools import SOLVER, simulate_segment

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "ablation"))

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT = ROOT / "results" / "passive_muscle" / "class_ablation"
LATCHING_CSV = ROOT / "results" / "class_ablation" / "run_summary.csv"
DRIVES = {"AVA": 3.0, "AVB": 2.5}
CLASS_CODES = {"AS": 1, "DA": 2, "DB": 3, "DD": 4, "VD": 5, "VB": 6, "VA": 7}


def targets():
    out = [("control", ())]
    for name, code in CLASS_CODES.items():
        out.append((name, tuple(int(i) for i in np.flatnonzero(segment.CLASSES == code))))
    return out


def run_one(branch, label, ablated):
    settings.reset_defaults()
    segment.configure()
    t, v = simulate_segment(branch, DRIVES[branch], "passive", ablated=ablated, **SOLVER)
    return branch, label, ablated, t, v


def old_metrics(t, v, ablated):
    d = v[segment.CLASSES == 8].sum(axis=0)
    ve = v[segment.CLASSES == 9].sum(axis=0)
    try:
        _, period = frequency_locking.reference_peak_times(t, d, prominence=10.0)
        f = 1000.0 / period
    except ValueError:
        f = np.nan
    keep = np.setdiff1d(np.arange(segment.N_CELLS), ablated)
    return {
        "old_frequency_hz": f,
        "old_dv_phase": float(analysis.phase_difference(t, d, ve, transient_frac=0.0, prominence=10.0)),
        "old_recruited": int(np.sum(np.ptp(v[keep], axis=1) >= 5.0)),
        "old_nonablated": int(keep.size),
    }


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    p.add_argument("--n-jobs", type=int, default=-1)
    args = p.parse_args(argv)
    args.output.mkdir(parents=True, exist_ok=True)
    jobs = [(b, l, a) for b in DRIVES for l, a in targets()]
    results = Parallel(n_jobs=args.n_jobs)(delayed(run_one)(*j) for j in jobs)
    control = {}
    for b, l, a, t, v in results:
        if l == "control":
            control[b] = gm.graded_segment_summary(t, v, segment.CLASSES)
    lat = {}
    with LATCHING_CSV.open() as h:
        for r in csv.DictReader(h):
            lat[r["branch"], r["ablation"].lower()] = r
    rows = []
    for b, l, a, t, v in results:
        n = gm.graded_segment_summary(t, v, segment.CLASSES, control[b])
        ratio = n["muscle_activation_ratio"]
        dr = np.mean([ratio[c] for c in (11, 12, 13)])
        vr = np.mean([ratio[c] for c in (14, 15, 16)])
        d_ratio = n["dorsal_fundamental_pp_mv"] / control[b]["dorsal_fundamental_pp_mv"]
        v_ratio = n["ventral_fundamental_pp_mv"] / control[b]["ventral_fundamental_pp_mv"]
        dv_ratio = n["dv_activation_ratio"]
        if not np.isfinite(n["frequency_hz"]):
            regime = "silent"
        elif min(d_ratio, v_ratio) < gm.ACTIVE_FRACTION:
            regime = "rhythmic_one_sided"
        else:
            regime = "rhythmic"
        o = old_metrics(t, v, a)
        L = lat[b, l.lower()]
        row = {
            "branch": b, "ablation": l, "regime": regime,
            "frequency_hz": n["frequency_hz"], "neuron_frequency_hz": n["neuron_frequency_hz"],
            "frequency_change_percent": 100 * (n["frequency_hz"] / control[b]["frequency_hz"] - 1),
            "dv_phase_cycles": n["dv_phase_cycles"],
            "dv_fundamental_pp_mv": n["dv_fundamental_pp_mv"], "dv_ratio_to_control": dv_ratio,
            "dorsal_fundamental_pp_mv": n["dorsal_fundamental_pp_mv"],
            "ventral_fundamental_pp_mv": n["ventral_fundamental_pp_mv"],
            "dorsal_ratio_to_control": d_ratio, "ventral_ratio_to_control": v_ratio,
            "dorsal_swing_mv": n["dorsal_swing_mv"], "ventral_swing_mv": n["ventral_swing_mv"],
            "active_muscles_of_6": n["active_muscles"], "muscle_recruitment_index": n["muscle_recruitment_index"],
            **o,
            "latching_regime": L["regime"], "latching_frequency_hz": float(L["reference_frequency_hz"]),
            "latching_dv_phase": float(L["dv_phase_cycles"]),
            "latching_dorsal_swing_mv": float(L["dorsal_mean_amplitude_mv"]),
            "latching_ventral_swing_mv": float(L["ventral_mean_amplitude_mv"]),
            "latching_active_cells": int(L["active_nonablated_cells"]),
        }
        rows.append(row)
        np.savez_compressed(args.output / f"{b.lower()}_{l.lower()}_trajectory.npz", time_ms=t, voltage_mv=v,
                            cell_classes=segment.CLASSES, ablated_indices=np.asarray(a, dtype=int))
    with (args.output / "run_summary.csv").open("w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    (args.output / "summary.json").write_text(json.dumps(rows, indent=2, default=float) + "\n")

    cols = [("frequency_change_percent", "Freq d%", "{:+.0f}"), ("dv_ratio_to_control", "D-V fund. / ctl", "{:.2f}"),
            ("dv_phase_cycles", "DV phase", "{:.2f}"),
            ("dorsal_ratio_to_control", "Dorsal fund. / ctl", "{:.2f}"), ("ventral_ratio_to_control", "Ventral fund. / ctl", "{:.2f}"),
            ("muscle_recruitment_index", "Recruit. index", "{:.2f}")]
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.6))
    for ax, b in zip(axes, DRIVES):
        rs = [r for r in rows if r["branch"] == b]
        rs.sort(key=lambda r: [x[0] for x in targets()].index(r["ablation"]))
        vals = np.full((len(rs), len(cols)), np.nan)
        for i, r in enumerate(rs):
            for j, (k, _, f) in enumerate(cols):
                x = r[k]
                vals[i, j] = {0: x / 50, 1: x - 1, 2: (x - 0.5) / 0.5, 3: x - 1, 4: x - 1, 5: x - 1}[j] if np.isfinite(x) else np.nan
                ax.text(j, i, f.format(x) if np.isfinite(x) else "n/a", ha="center", va="center", fontsize=8)
        ax.imshow(np.ma.masked_invalid(np.clip(vals, -1, 1)), cmap="PuOr", vmin=-1, vmax=1, aspect="auto")
        ax.set_xticks(range(len(cols)), [c[1] for c in cols], fontsize=7)
        ax.set_yticks(range(len(rs)), [f"{r['ablation']} ({r['regime'].replace('_', ' ')})" for r in rs], fontsize=8)
        ax.set_title(f"{b} {DRIVES[b]:g} pA, passive muscles", fontsize=10)
    fig.suptitle("Class ablation with passive muscles (graded metrics; D-V = dorsal minus ventral, fundamental swing relative to passive control)", fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(args.output / "class_ablation_heatmap.png", dpi=170)
    plt.close(fig)
    for r in sorted(rows, key=lambda r: (r["branch"], [x[0] for x in targets()].index(r["ablation"]))):
        print(f"{r['branch']} {r['ablation']:7s} {r['regime']:19s} f={r['frequency_hz']:.3f} ({r['frequency_change_percent']:+.0f}%) "
              f"DVr={r['dv_ratio_to_control']:.2f} ph={r['dv_phase_cycles']:.3f} Dr={r['dorsal_ratio_to_control']:.2f} Vr={r['ventral_ratio_to_control']:.2f} "
              f"| old f={r['old_frequency_hz']:.3f} ph={r['old_dv_phase']:.3f} rec={r['old_recruited']}/{r['old_nonablated']} "
              f"| LATCH {r['latching_regime']} f={r['latching_frequency_hz']:.3f} ph={r['latching_dv_phase']:.3f} "
              f"D={r['latching_dorsal_swing_mv']:.0f} V={r['latching_ventral_swing_mv']:.0f}")


if __name__ == "__main__":
    main()
