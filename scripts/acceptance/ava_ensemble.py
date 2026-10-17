"""Acceptance 3: AVA ensemble, old (archive/src/campaign, finite-difference Jacobian) vs new core, same protocol.

Starts: 'perturb' (exact rest + uniform(+-1e-6 mV), seeds 1..K).  Runs of 30, 60 and 90 s; the second half of each is analysed.
Both codes are analysed with the SAME (new) metrics, so only the model/solver path differs.
Usage: python scripts/acceptance/ava_ensemble.py OUT.csv [K] [WORKERS] [COMMAND]
"""

import csv
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "archive" / "src"))


def job(args):
    code, seed, duration_s, command = args
    import metrics
    import model
    import simulate

    d = duration_s * 1000.0
    if code == "new":
        sol = simulate.simulate(model.Params(), command, ic="perturb", ic_seed=seed, duration_ms=d)
    else:
        from campaign import model as om
        from campaign.params import CampaignParams, apply

        setup = apply(CampaignParams(), command)
        with om.blas_single_thread():
            sol = om.simulate(setup, ic="perturb", ic_seed=seed, duration_ms=d)
    cfg = metrics.ScoreConfig(duration_ms=d, analysis_ms=d / 2)
    cut = int(np.searchsorted(sol.t, d / 2 - 1e-6))
    m = metrics.run_metrics(sol.t[cut:] - sol.t[cut], sol.y[:model.N, cut:], cfg)
    return dict(code=code, seed=seed, duration_s=duration_s, command=command, span=m["pa_cycles"], frequency_hz=m["frequency_hz"],
                classification=m["classification"], nfev=sol.nfev)


if __name__ == "__main__":
    out, k = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 6
    workers, command = int(sys.argv[3]) if len(sys.argv) > 3 else 4, sys.argv[4] if len(sys.argv) > 4 else "AVA"
    jobs = [(c, s, d, command) for d in (90, 60, 30) for s in range(1, k + 1) for c in ("old", "new")]
    with Pool(workers) as pool:
        rows = pool.map(job, jobs, chunksize=1)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for code in ("old", "new"):
        for d in (30, 60, 90):
            r = [x for x in rows if x["code"] == code and x["duration_s"] == d]
            sp, fr = np.array([x["span"] for x in r]), np.array([x["frequency_hz"] for x in r])
            print(f"{code} {d:3d} s  span mean {sp.mean():+.4f} sd {sp.std():.4f} [{sp.min():+.4f}, {sp.max():+.4f}]  "
                  f"f mean {fr.mean():.4f} sd {fr.std():.4f}")
