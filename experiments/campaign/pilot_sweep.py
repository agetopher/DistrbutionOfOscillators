"""Pilot sweep: one parameter at a time around the all-w canonical model, both commands, rest + seeded random ICs.

Names map directly to ``CampaignParams`` fields (G_gap -> G_gap_intra / G_gap_inter; the ranges are the brief's,
not read from the HPC table).  9 values per parameter, canonical value included.  I_AVA is swept under AVA only,
I_AVB under AVB only.  Exact solver, default ``ScoreConfig`` (override with --config-json).  Rows hold parameters
and scalar metrics only.

    python experiments/campaign/pilot_sweep.py --out results/campaign/pilot_sweep_2026-10-05 [--params a,b] [--n-jobs 6]
    python experiments/campaign/pilot_sweep.py --out ... --plot [--figure-name pilot_sweep_v2.png]
        # merge rows_*.csv; figure uses VALID ICs only (objective failure reason empty); never overwrites
    --base drive_gradient_mode=mean_preserving      # sweep around a modified base (the canonical marker stays at D)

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

from campaign import pilot_tools  # noqa: E402
from campaign.config import ScoreConfig, config_from_json  # noqa: E402
from campaign.params import COMMANDS, CampaignParams  # noqa: E402
from campaign.score import ROW_COLUMNS, command_objective, score  # noqa: E402

D = CampaignParams()  # canonical; --base overrides are applied to the sweep base (BASE) only
BASE = D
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
            p = BASE.replace(**{field: v})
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


MARKERS = {"latched": ("s", "latched"), "silent": ("o", "silent"), "alternation_lost": ("^", "alternation_lost"),
           "unwrap": ("d", "unwrap"), "harmonic": ("P", "harmonic"), "too_few_cycles": ("v", "too_few_cycles"),
           "undefined": ("X", "undefined"), "other": ("*", "other")}
AXIS_LABELS = {"drive_gradient": "drive_gradient (+ = more drive to tail)"}


def summarize_and_plot(out, config, figure_name="pilot_sweep_v2.png"):
    """Figure from rows_*.csv: mean +- s.d. over VALID ICs only (objective failure reason empty).  A value where no
    IC is valid gets only a failure marker; failed-IC counts are annotated as 'failed/total'."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    path = Path(out) / figure_name
    if path.exists():
        raise SystemExit(f"{path} exists; refusing to overwrite")
    rows = pilot_tools.annotate(load_rows(out), config)
    counts = Counter((r["sweep_param"], r["command"], r["failure"] or "ok") for r in rows)
    with open(Path(out) / "failures_v2.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sweep_param", "command", "reason", "count"])
        for k, n in sorted(counts.items()):
            w.writerow([*k, n])
    total = Counter(r["failure"] or "ok" for r in rows)
    names = [n for n in SWEEPS if any(r["sweep_param"] == n for r in rows)]
    colors = {"AVA": "tab:red", "AVB": "tab:blue"}
    metrics = pilot_tools.PLOT_METRICS
    fig, axes = plt.subplots(len(metrics), len(names), figsize=(2.3 * len(names) + 0.6, 2.1 * len(metrics) + 0.6),
                             squeeze=False, sharex="col")
    for j, name in enumerate(names):
        field = SWEEPS[name][0]
        for k, c in enumerate(COMMANDS):
            for g in pilot_tools.group_stats(rows, name, c):
                for i, m in enumerate(metrics):
                    st = g["stats"][m]
                    if st is not None:
                        axes[i, j].errorbar(g["value"], st["mean"], yerr=st["sd"], color=colors[c], marker="o", ms=3,
                                            capsize=2, lw=0.8)
                if g["n_failed"]:
                    top = axes[0, j]
                    cls = g["reasons"].most_common(1)[0][0]
                    top.plot(g["value"], 1.04 + 0.07 * k, marker=MARKERS[cls][0], color=colors[c], ms=5, ls="none",
                             transform=top.get_xaxis_transform(), clip_on=False)
                    top.text(g["value"], 1.04 + 0.07 * k, f" {g['n_failed']}/{g['n']}", color=colors[c], fontsize=5,
                             transform=top.get_xaxis_transform(), va="center", clip_on=False)
        for i, m in enumerate(metrics):
            ax = axes[i, j]
            ax.axvline(getattr(D, field), color="k", lw=0.7, ls="--")
            ax.tick_params(labelsize=7)
            if j == 0:
                ax.set_ylabel(m)
            if i == 0:
                ax.set_title(name, fontsize=9, pad=14)
            if i == len(metrics) - 1:
                ax.set_xlabel(AXIS_LABELS.get(name, field), fontsize=7)
    handles = [plt.Line2D([], [], color=c, marker="o", label=k) for k, c in colors.items()]
    handles += [plt.Line2D([], [], color="gray", marker=m, ls="none", label=lab) for m, lab in MARKERS.values()]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), fontsize=8)
    fig.suptitle("Pilot sweep v2: mean +- s.d. over valid ICs only; markers on top = values with failed ICs "
                 "(class of most common reason, failed/total); dashed = canonical", fontsize=10)
    fig.tight_layout(rect=(0, 0.04, 1, 0.97))
    fig.savefig(path, dpi=80)
    print(f"{len(rows)} rows; failures by reason: {dict(total)}\nfigure: {path}")


def parse_base(items):
    """['drive_gradient_mode=mean_preserving', ...] -> dict of CampaignParams overrides (floats where numeric)."""
    out = {}
    for it in items or []:
        k, v = it.split("=", 1)
        try:
            v = float(v)
        except ValueError:
            pass
        out[k] = v
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "results" / "campaign" / f"pilot_sweep_{datetime.date.today().isoformat()}"))
    ap.add_argument("--params", default=",".join(SWEEPS))
    ap.add_argument("--ics", default="rest,rand1,rand2")
    ap.add_argument("--n-jobs", type=int, default=6)
    ap.add_argument("--config-json", default=None, help="ScoreConfig JSON (default: ScoreConfig())")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--figure-name", default="pilot_sweep_v2.png")
    ap.add_argument("--base", nargs="*", default=[], help="CampaignParams overrides for the sweep base, k=v")
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    cfg_path = out / "config.json"
    config = config_from_json(args.config_json) if args.config_json else (
        config_from_json(cfg_path.read_text()) if cfg_path.exists() else ScoreConfig())
    if not cfg_path.exists():
        cfg_path.write_text(config.to_json())
    if args.plot:
        summarize_and_plot(out, config, args.figure_name)
        return
    global BASE
    BASE = D.replace(**parse_base(args.base))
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
