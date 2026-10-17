"""Acceptance 5: one canonical 30 s run, single thread, old default (finite-difference Jacobian) vs core; median of 3.
Reports wall and CPU time of the integration only (metrics excluded).  Usage: python scripts/acceptance/speed.py"""

import os

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "1"

import statistics  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "archive" / "src"))

import model  # noqa: E402
import simulate  # noqa: E402
from campaign import model as om  # noqa: E402
from campaign.params import CampaignParams, apply  # noqa: E402


def old(command):
    with om.blas_single_thread():
        return om.simulate(apply(CampaignParams(), command))


def new(command):
    return simulate.simulate(model.Params(), command)


if __name__ == "__main__":
    print("cpus", os.cpu_count(), "load", os.getloadavg())
    for command in model.COMMANDS:
        res = {}
        for _ in range(3):
            for name, f in (("old", old), ("new", new)):
                w, c = time.perf_counter(), time.process_time()
                f(command)
                res.setdefault(name, []).append((time.perf_counter() - w, time.process_time() - c))
        med = {k: (statistics.median(x[0] for x in v), statistics.median(x[1] for x in v)) for k, v in res.items()}
        print(command, {k: f"wall {w:.2f} s, cpu {c:.2f} s" for k, (w, c) in med.items()},
              f"speedup wall {med['old'][0] / med['new'][0]:.2f}x cpu {med['old'][1] / med['new'][1]:.2f}x")
