"""Isolated Yuval motor neuron with w: effect of one inhibitory conductance pulse vs E_inh.

Model (no network): C dV/dt = g f(V) - w + I - g_pulse(t) (V - E_inh),  tau_w dw/dt = g_w max(V - T, 0) - w.
Defaults g_w = 1.03, tau_w = 400 ms. Three constant-current levels set from an up-ladder onset search:
subthreshold rest, just above the oscillation onset, and well into the oscillation. After a >= 20 s settle a
square 200 ms inhibitory pulse (g = G_syni, 5x, 20x) is applied at 50 % and at 90 % of an interspike interval (oscillating
cases) or at the settle time (rest). E_inh in {-50, -85, -100, -150} mV.

-50 mV is ABOVE rest (-70 mV) and near V_th (-52 mV): below -50 mV the "inhibitory" current is depolarizing.
Events are V peaks with prominence >= 10 mV that exceed T = -45 mV. 'reset' (phase-independent response) is not assessed: one pulse
phase only.

    python experiments/circuit_buildup/einh_pulse.py [--output results/einh_2026-10-17/einh_pulse]
"""

import argparse
import csv
import os
import sys
from pathlib import Path

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.signal import find_peaks

import settings
from functions import f

E_VALUES = (-50.0, -85.0, -100.0, -150.0)
PULSE_MS, SETTLE_MS, TAIL_MS, DT = 200.0, 20000.0, 20000.0, 1.0
PROM = 10.0
PHASES = (0.5, 0.9)  # pulse position in the interspike interval (oscillating cases)


def rhs(t, y, current, g_pulse, e_inh):
    v, w = y
    inh = g_pulse * (v - e_inh)
    return [(settings.g * f(v) - w + current - inh) / settings.C,
            (settings.g_w * max(v - settings.T, 0.0) - w) / settings.tau_w]


def integrate(y0, t0, t1, current, g_pulse, e_inh):
    t = np.arange(t0, t1 + 0.5 * DT, DT)
    s = solve_ivp(rhs, (t0, t1), y0, args=(current, g_pulse, e_inh), method="BDF", t_eval=t,
                  rtol=1e-8, atol=1e-9, max_step=2.0)
    return s.t, s.y


def ladder(step=0.05, imax=6.0, dwell_ms=40000.0):
    """Up-ladder with carried state; returns (I_onset, I_upper, rows). Oscillating = ptp > 20 mV in last half."""
    y, rows = np.array([settings.L, 0.0]), []
    for current in np.arange(0.0, imax + 1e-9, step):
        t, s = integrate(y, 0.0, dwell_ms, current, 0.0, -100.0)
        y = s[:, -1]
        ptp = float(np.ptp(s[0][t > dwell_ms / 2]))
        rows.append((float(current), ptp, ptp > 20.0))
    osc = [r[0] for r in rows if r[2]]
    return min(osc), max(osc) + step, rows


def events(t, v):
    p, _ = find_peaks(v, prominence=PROM, height=settings.T)  # a spike must cross threshold
    return t[p]


def run_case(current, e_inh, g_pulse, ref=None, phase=0.5):
    """Settle, pulse, tail. Returns t, V, w, t_pulse. ``ref`` = (t_pulse) so pulses align across runs."""
    y0 = [settings.L, 0.0]
    if ref is None:
        t, s = integrate(y0, 0.0, SETTLE_MS + 10000.0, current, 0.0, e_inh)
        pk = events(t, s[0])
        pk = pk[pk > SETTLE_MS]
        if len(pk) >= 2:
            tp = pk[0] + phase * (pk[1] - pk[0])
        else:
            tp = SETTLE_MS
    else:
        tp = ref
    t1, s1 = integrate(y0, 0.0, tp, current, 0.0, e_inh)
    t2, s2 = integrate(s1[:, -1], tp, tp + PULSE_MS, current, g_pulse, e_inh)
    t3, s3 = integrate(s2[:, -1], tp + PULSE_MS, tp + PULSE_MS + TAIL_MS, current, 0.0, e_inh)
    t = np.concatenate([t1, t2[1:], t3[1:]])
    s = np.concatenate([s1, s2[:, 1:], s3[:, 1:]], axis=1)
    return t, s[0], s[1], tp


def classify(tp, t_u, v_u, t_p, v_p):
    eu, ep = events(t_u, v_u), events(t_p, v_p)
    eu_a, ep_a = eu[eu > tp], ep[ep > tp]
    osc = len(eu[(eu > tp - 20000) & (eu < tp)]) >= 2
    period = float(np.median(np.diff(eu[eu > SETTLE_MS * 0.5]))) if osc and len(eu) > 2 else np.nan
    out = dict(period_ms=period, vmin_pulse=float(v_p[(t_p >= tp) & (t_p <= tp + PULSE_MS)].min()),
               vmax_after=float(v_p[t_p > tp + PULSE_MS].max()), n_events_pert=int(len(ep_a)),
               n_events_unpert=int(len(eu_a)))
    if not osc:
        out.update(next_event_shift_cycles=np.nan, late_phase_shift_cycles=np.nan,
                   outcome="trigger (rebound event)" if len(ep_a) > 0 else "no effect")
        return out
    window = 3 * period
    nu = eu_a[0] if len(eu_a) else np.nan
    npert = ep_a[ep_a < tp + PULSE_MS + window]
    if len(npert) == 0:
        out.update(next_event_shift_cycles=np.inf, late_phase_shift_cycles=np.nan, outcome="suppress")
        return out
    shift = (npert[0] - nu) / period
    late = ep_a[-1]
    nearest = eu[np.argmin(np.abs(eu - late))]
    late_shift = (late - nearest) / period
    late_shift = (late_shift + 0.5) % 1.0 - 0.5
    outcome = "none" if abs(shift) < 0.05 else ("delay" if shift > 0 else "advance")
    out.update(next_event_shift_cycles=float(shift), late_phase_shift_cycles=float(late_shift), outcome=outcome)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", type=Path, default=Path("results/einh_2026-10-17/einh_pulse"))
    a = ap.parse_args(argv)
    a.output.mkdir(parents=True, exist_ok=True)
    settings.reset_defaults()
    i_on, i_up, lad = ladder()
    print(f"ladder: oscillation onset I = {i_on:.2f} pA, upper end (latch) I ~ {i_up:.2f} pA")
    with (a.output / "ladder.csv").open("w", newline="") as h:
        w = csv.writer(h)
        w.writerow(["I_pA", "ptp_mV", "oscillating"])
        w.writerows(lad)
    levels = {"subthreshold": 0.6 * i_on, "just above onset": i_on + 0.10, "well into oscillation": 1.8 * i_on}
    amps = {"1x (0.05 nS)": settings.G_syni, "5x (0.25 nS)": 5 * settings.G_syni, "20x (1.0 nS)": 20 * settings.G_syni}
    rows, all_traces = [], {}
    for phase in PHASES:
        traces = all_traces[phase] = {}
        for e in E_VALUES:
            for lname, cur in levels.items():
                t_u, v_u, w_u, tp = run_case(cur, e, 0.0, phase=phase)
                traces[(e, lname, "none")] = (t_u, v_u, w_u, tp)
                for aname, g in amps.items():
                    t_p, v_p, w_p, _ = run_case(cur, e, g, ref=tp)
                    traces[(e, lname, aname)] = (t_p, v_p, w_p, tp)
                    r = classify(tp, t_u, v_u, t_p, v_p)
                    rows.append(dict(isi_phase=phase, E_inh_mV=e, level=lname, I_pA=round(cur, 3), g_nS=g,
                                     amplitude=aname, t_pulse_ms=tp, **r))
                    print(f"ph={phase} E={e:6.0f} I={cur:5.2f} {aname:13s} {r['outcome']:24s} "
                          f"shift={r['next_event_shift_cycles']:+.2f} late={r['late_phase_shift_cycles']:+.2f} "
                          f"Vmin={r['vmin_pulse']:.1f} Vmax_after={r['vmax_after']:.1f}", flush=True)
    with (a.output / "einh_pulse.csv").open("w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for phase in PHASES:
        plot(a.output, traces=all_traces[phase], rows=[x for x in rows if x["isi_phase"] == phase], levels=levels,
             amps=amps, i_on=i_on, phase=phase)
    print("wrote", a.output)


def plot(output, traces, rows, levels, amps, i_on, phase):

    fig, axes = plt.subplots(2 * len(E_VALUES), len(levels), figsize=(4.2 * len(levels), 2.0 * 2 * len(E_VALUES)),
                             sharex="col")
    colors = {"1x (0.05 nS)": "#1f77b4", "5x (0.25 nS)": "#ff7f0e", "20x (1.0 nS)": "#d62728"}
    for r, e in enumerate(E_VALUES):
        for c, (lname, cur) in enumerate(levels.items()):
            av, aw = axes[2 * r, c], axes[2 * r + 1, c]
            t_u, v_u, w_u, tp = traces[(e, lname, "none")]
            per = next(x["period_ms"] for x in rows if x["E_inh_mV"] == e and x["level"] == lname)
            span = 3 * per if np.isfinite(per) else 6000.0
            lo, hi = tp - 1000.0, tp + PULSE_MS + span
            for ax, k, tr in ((av, 1, "V"), (aw, 2, "w")):
                m = (t_u >= lo) & (t_u <= hi)
                ax.plot((t_u[m] - tp) / 1000, (v_u if k == 1 else w_u)[m], "k", lw=1.2, label="unperturbed")
                for aname in amps:
                    t_p, v_p, w_p, _ = traces[(e, lname, aname)]
                    m = (t_p >= lo) & (t_p <= hi)
                    ax.plot((t_p[m] - tp) / 1000, (v_p if k == 1 else w_p)[m], color=colors[aname], lw=0.9, label=aname)
                ax.axvspan(0, PULSE_MS / 1000, color="0.85", zorder=0)
            av.axhline(settings.T, color="0.6", ls=":", lw=0.6)
            if c == 0:
                av.set_ylabel(f"E_inh = {e:.0f} mV\nV (mV)")
                aw.set_ylabel("w (pA)")
            if r == 0:
                av.set_title(f"{lname}\nI = {cur:.2f} pA", fontsize=9)
            if r == len(E_VALUES) - 1:
                aw.set_xlabel("time from pulse onset (s)")
    axes[0, 0].legend(fontsize=6, loc="upper right")
    fig.suptitle(f"Isolated neuron, 200 ms inhibitory pulse (grey) at {phase:.0%} of the interspike interval. Onset I = {i_on:.2f} pA.  "
                 "Note: E_inh = -50 mV is above rest (-70) and near V_th (-52): "
                 "the pulse is depolarizing when V < -50.", fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(output / f"einh_pulse_grid_phase{phase:.2f}.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    main()
