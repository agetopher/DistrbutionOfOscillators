"""Noise floor of the campaign scorer: how much do the metrics move with the initial condition and the solver path?

Canonical parameters, both commands, two placements (the 'reversing' one AS+DA+DB+VD+VB, and all classes
keep w), IC set = rest + 4 seeded random voltage starts + 2 tiny perturbations of rest (1e-6 mV), on the exact
and fast solver paths.  Writes one row per run (CSV, config hash in the row, config in a sidecar JSON) and a
spread table (mean, s.d., range over the 7 ICs) to results/campaign/noise_floor_<date>/.  This informs the
later choice of the ensemble size K and of the fast path; it sets neither.

    python experiments/campaign/noise_floor.py [--n-jobs 6] [--date YYYY-MM-DD]
"""

import argparse
import csv
import datetime
import json
import os
import sys
from pathlib import Path

import numpy as np
from joblib import Parallel, delayed

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from campaign.config import ScoreConfig  # noqa: E402
from campaign.params import COMMANDS, CampaignParams  # noqa: E402
from campaign.score import ROW_COLUMNS, command_objective, score  # noqa: E402

PLACEMENTS = {"reversing": "AS+DA+DB+VD+VB", "all": "all"}
ICS = [("rest", 0)] + [("rand", s) for s in (1, 2, 3, 4)] + [("perturb", s) for s in (1, 2)]
SPREAD_METRICS = ("frequency_hz", "pa_cycles", "linearity_r2", "ui", "mean_abs_dv_phase_dev", "dv_fundamental_pp_mv", "J_c")


def one(placement, command, ic, seed, fast):
    cfg = ScoreConfig(fast=fast)
    return score(CampaignParams().replace(placement=PLACEMENTS[placement]), command, ic=ic, ic_seed=seed,
                 config=cfg, embed_config=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-jobs", type=int, default=6)
    ap.add_argument("--date", default=datetime.date.today().isoformat())
    args = ap.parse_args()
    out = ROOT / "results" / "campaign" / f"noise_floor_{args.date}"
    out.mkdir(parents=True, exist_ok=False)
    for fast in (False, True):
        (out / f"config_{'fast' if fast else 'exact'}.json").write_text(ScoreConfig(fast=fast).to_json())

    jobs = [(pl, c, ic, s, fast) for pl in PLACEMENTS for c in COMMANDS for fast in (False, True) for ic, s in ICS]
    rows = Parallel(n_jobs=args.n_jobs)(delayed(one)(*j) for j in jobs)
    cols = ("placement",) + ROW_COLUMNS
    with open(out / "rows.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for (pl, *_), r in zip(jobs, rows):
            w.writerow({"placement": pl, **r})

    table = []
    for pl in PLACEMENTS:
        for c in COMMANDS:
            for fast in (False, True):
                sel = [r for (p, cc, _, _, f), r in zip(jobs, rows) if (p, cc, f) == (pl, c, fast)]
                cfg = ScoreConfig(fast=fast)
                for r in sel:
                    r["J_c"] = command_objective(r, c, cfg)[0]
                labels = ",".join(sorted({f"{r['classification']}" for r in sel}))
                flags = sum(bool(r["harmonic_flag"]) or bool(r["unwrap_flag"]) for r in sel)
                for m in SPREAD_METRICS:
                    v = np.array([r[m] for r in sel], dtype=float)
                    ok = v[np.isfinite(v)]
                    table.append({"placement": pl, "command": c, "path": "fast" if fast else "exact", "metric": m,
                                  "n_ok": ok.size, "mean": ok.mean() if ok.size else np.nan,
                                  "sd": ok.std() if ok.size else np.nan, "range": np.ptp(ok) if ok.size else np.nan,
                                  "rest": sel[0][m], "classes": labels, "n_flagged": flags})
    with open(out / "spread.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(table[0]))
        w.writeheader()
        w.writerows(table)
    hdr = f"{'placement':10s} {'cmd':3s} {'path':5s} {'metric':22s} {'n':>2s} {'mean':>9s} {'sd':>9s} {'range':>9s} {'rest':>9s}  classes / flagged"
    print(hdr)
    for t in table:
        print(f"{t['placement']:10s} {t['command']:3s} {t['path']:5s} {t['metric']:22s} {t['n_ok']:2d} "
              f"{t['mean']:9.4f} {t['sd']:9.4f} {t['range']:9.4f} {t['rest']:9.4f}  {t['classes']} / {t['n_flagged']}")
    print(f"\nwrote {out}")
    print("wall time per run (s): median %.1f, max %.1f" % (np.median([r["wall_time_s"] for r in rows]),
                                                            max(r["wall_time_s"] for r in rows)))


if __name__ == "__main__":
    main()
