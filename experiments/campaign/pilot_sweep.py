"""Pilot sweep: one parameter at a time around the all-w canonical model, both commands, rest + seeded random ICs.

Names map directly to ``CampaignParams`` fields (G_gap -> G_gap_intra / G_gap_inter; the ranges are the brief's,
not read from the HPC table).  9 values per parameter, canonical value included.  I_AVA is swept under AVA only,
I_AVB under AVB only.  Exact solver, default ``ScoreConfig`` (override with --config-json).  Rows hold parameters
and scalar metrics only.

    python experiments/campaign/pilot_sweep.py --out results/campaign/pilot_sweep_2026-10-05 [--params a,b] [--n-jobs 6]
    python experiments/campaign/pilot_sweep.py --out ... --plot          # merge rows_*.csv, write summary + figure

``--params`` runs a subset (one rows_<param>.csv each, existing files are never overwritten), so a long sweep
can be split into several shorter invocations that share one ``--out`` folder.
"""

import argparse
import csv
import datetime
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from joblib import Parallel, delayed

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from campaign.config import ScoreConfig, config_from_json  # noqa: E402
from campaign.params import COMMANDS, CampaignParams  # noqa: E402
from campaign.score import ROW_COLUMNS, command_objective, score  # noqa: E402

D = CampaignParams()
# name: (field, lo, hi, commands)  -- ranges are absolute values of the field
SWEEPS = {
    "G_syne": ("G_syne", 0.5 * D.G_syne, 2.0 * D.G_syne, COMMANDS),
    "G_syni": ("G_syni", 0.5 * D.G_syni, 2.0 * D.G_syni, COMMANDS),
    "G_gap_intra": ("G_gap_intra", 0.0, 2.0 * D.G_gap_intra, COMMANDS),
    "G_gap_inter": ("G_gap_inter", 0.0, 2.0 * D.G_gap_inter, COMMANDS),
    "w_ASVA_1": ("w_ASVA_1", 0.0, 2.0, COMMANDS),
    "w_ASVA_2": ("w_ASVA_2", 0.0, 2.0, COMMANDS),
    "w_DBDB": ("w_DBDB", 0.0, 2.0, COMMANDS),
    "w_VBDB": ("w_VBDB", 0.0, 2.0, COMMANDS),
    "tau_w": ("tau_w", 200.0, 1500.0, COMMANDS),
    "beta": ("beta", 1.0, 1.5, COMMANDS),
    "I_AVA": ("I_AVA", 1.5, 6.0, ("AVA",)),
    "I_AVB": ("I_AVB", 1.5, 6.0, ("AVB",)),
    "drive_gradient": ("drive_gradient", -0.2, 0.2, COMMANDS),
    "g_B": ("g_B", 0.0, 0.5, COMMANDS),  # ungated
}
PLOT_METRICS = (("pa_cycles", "P/A (cycles)"), ("frequency_hz", "frequency (Hz)"),
                ("mean_abs_dv_phase_dev", "mean |phi - 0.5|"), ("one_minus_r2", "1 - R^2"), ("cycle_cv", "cycle CV"))


def grid(lo, hi, canonical):
    g = np.linspace(lo, hi, 9)
    if np.isclose(g, canonical).any():
        return [float(x) for x in g]
    return sorted(float(x) for x in np.append(np.linspace(lo, hi, 8), canonical))


def parse_ics(text):
    out = []
    for tok in text.split(","):
        out.append(("rest", 0) if tok == "rest" else (tok.rstrip("0123456789"), int(tok[len(tok.rstrip("0123456789")):])))
    return out


def run_one(params_dict, command, ic, seed, config_json):
    p = CampaignParams(**{**params_dict, "placement": tuple(params_dict["placement"].split("+"))})
    return score(p, command, ic=ic, ic_seed=seed, config=config_from_json(config_json), embed_config=False)


def sweep(names, ics, config, n_jobs):
    plan = []  # (sweep, value, command, ic, seed, key)
    unique = {}
    for name in names:
        field, lo, hi, cmds = SWEEPS[name]
        for v in grid(lo, hi, getattr(D, field)):
            p = D.replace(**{field: v})
            for c in cmds:
                for ic, seed in ics:
                    key = (tuple(sorted(p.to_dict().items())), c, ic, seed)
                    unique.setdefault(key, (p, c, ic, seed))
                    plan.append((name, v, c, ic, seed, key))
    keys = list(unique)
    rows = Parallel(n_jobs=n_jobs)(delayed(run_one)(unique[k][0].to_dict(), unique[k][1], unique[k][2], unique[k][3],
                                                    config.to_json()) for k in keys)
    by_key = dict(zip(keys, rows))
    return [{"sweep_param": n, "sweep_value": v, **by_key[k]} for n, v, _, _, _, k in plan], len(keys)


def load_rows(out):
    rows = []
    for f in sorted(Path(out).glob("rows_*.csv")):
        with open(f) as fh:
            rows += list(csv.DictReader(fh))
    return rows


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def summarize_and_plot(out, config):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rows = load_rows(out)
    for r in rows:
        r["one_minus_r2"] = 1.0 - fnum(r["linearity_r2"])
        _, r["failure"], _ = command_objective(r, r["command"], config)
        r["failure"] = r["failure"] or ""
    counts = Counter((r["sweep_param"], r["command"], r["failure"] or "ok") for r in rows)
    with open(Path(out) / "failures.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sweep_param", "command", "reason", "count"])
        for k, n in sorted(counts.items()):
            w.writerow([*k, n])
    total = Counter(r["failure"] or "ok" for r in rows)
    names = [n for n in SWEEPS if any(r["sweep_param"] == n for r in rows)]
    markers = {"too_few": "v", "no_rhythm": "x", "alternation": "^", "harmonic": "P", "unwrap": "d", "other": "*"}

    def marker(reason):
        for k, m in markers.items():
            if reason.startswith(k):
                return m
        return markers["other"]

    colors = {"AVA": "tab:red", "AVB": "tab:blue"}
    fig, axes = plt.subplots(len(PLOT_METRICS), len(names), figsize=(2.3 * len(names), 2.1 * len(PLOT_METRICS)),
                             squeeze=False)
    for j, name in enumerate(names):
        field = SWEEPS[name][0]
        for c in COMMANDS:
            sel = [r for r in rows if r["sweep_param"] == name and r["command"] == c]
            vals = sorted({float(r["sweep_value"]) for r in sel})
            for i, (m, label) in enumerate(PLOT_METRICS):
                ax = axes[i, j]
                xs, mu, sd = [], [], []
                for v in vals:
                    y = np.array([fnum(r[m]) for r in sel if float(r["sweep_value"]) == v and r["status"] == "ok"])
                    y = y[np.isfinite(y)]
                    if y.size:
                        xs.append(v), mu.append(y.mean()), sd.append(y.std())
                ax.errorbar(xs, mu, yerr=sd, color=colors[c], marker="o", ms=3, lw=1, capsize=2)
                if i == 0:  # failures marked by reason along the top of the P/A row
                    for v in vals:
                        for r in sel:
                            if float(r["sweep_value"]) == v and r["failure"]:
                                ax.plot(v, 1.0, marker=marker(r["failure"]), color=colors[c], ms=5, ls="none",
                                        transform=ax.get_xaxis_transform(), clip_on=False)
        for i, (_, label) in enumerate(PLOT_METRICS):
            ax = axes[i, j]
            ax.axvline(getattr(D, field), color="k", lw=0.7, ls="--")
            if j == 0:
                ax.set_ylabel(label)
            if i == 0:
                ax.set_title(name, fontsize=9)
            if i == len(PLOT_METRICS) - 1:
                ax.set_xlabel(field, fontsize=8)
            ax.tick_params(labelsize=7)
    handles = [plt.Line2D([], [], color=c, marker="o", label=k) for k, c in colors.items()]
    handles += [plt.Line2D([], [], color="gray", marker=m, ls="none", label=k) for k, m in markers.items()]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), fontsize=8)
    fig.suptitle("Pilot sweep (mean +- s.d. over ICs; dashed = canonical; markers on top = failed IC by reason)", fontsize=10)
    fig.tight_layout(rect=(0, 0.04, 1, 0.97))
    path = Path(out) / "pilot_sweep.png"
    fig.savefig(path, dpi=80)
    print(f"{len(rows)} rows; failures by reason: {dict(total)}\nfigure: {path}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "results" / "campaign" / f"pilot_sweep_{datetime.date.today().isoformat()}"))
    ap.add_argument("--params", default=",".join(SWEEPS))
    ap.add_argument("--ics", default="rest,rand1,rand2")
    ap.add_argument("--n-jobs", type=int, default=6)
    ap.add_argument("--config-json", default=None, help="ScoreConfig JSON (default: ScoreConfig())")
    ap.add_argument("--plot", action="store_true")
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    cfg_path = out / "config.json"
    config = config_from_json(args.config_json) if args.config_json else (
        config_from_json(cfg_path.read_text()) if cfg_path.exists() else ScoreConfig())
    if not cfg_path.exists():
        cfg_path.write_text(config.to_json())
    if args.plot:
        summarize_and_plot(out, config)
        return
    names = args.params.split(",")
    unknown = [n for n in names if n not in SWEEPS]
    if unknown:
        raise SystemExit(f"unknown parameters {unknown}; choose from {list(SWEEPS)}")
    for n in names:
        if (out / f"rows_{n}.csv").exists():
            raise SystemExit(f"{out / f'rows_{n}.csv'} exists; refusing to overwrite")
    import time

    t0 = time.perf_counter()
    rows, n_runs = sweep(names, parse_ics(args.ics), config, args.n_jobs)
    cols = ["sweep_param", "sweep_value", *ROW_COLUMNS]
    for n in names:
        with open(out / f"rows_{n}.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols)
            w.writeheader()
            w.writerows({k: r[k] for k in cols} for r in rows if r["sweep_param"] == n)
    print(f"{names}: {len(rows)} rows from {n_runs} simulations in {time.perf_counter() - t0:.0f} s -> {out}")


if __name__ == "__main__":
    main()
