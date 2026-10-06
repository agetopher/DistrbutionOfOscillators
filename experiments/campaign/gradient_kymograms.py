"""D-V kymograms (segments x last 4 s; red = dorsal contracted, segment 0 = head at the top) for drive gradients
-0.05 / 0 / +0.1, both commands, both gradient modes, IC rest, default ScoreConfig.  Panel titles carry P/A span,
R^2, frequency and the objective's failure reason.  Writes kymograms.png and rows.csv (new folder, no overwrite).

    python experiments/campaign/gradient_kymograms.py [--out results/campaign/pilot_gradient_kymograms_<date>]
"""

import argparse
import csv
import datetime
import sys
from pathlib import Path

import numpy as np
from joblib import Parallel, delayed

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from campaign.config import ScoreConfig  # noqa: E402
from campaign.params import COMMANDS, CampaignParams  # noqa: E402
from campaign.score import ROW_COLUMNS, command_objective, score_with_traces  # noqa: E402
from wave_tools import muscle_traces  # noqa: E402

GRADIENTS = (-0.05, 0.0, 0.1)
MODES = ("raw", "mean_preserving")
WINDOW_MS = 4000.0


def one(g, mode, command, config_json):
    from campaign.config import config_from_json

    row, tr = score_with_traces(CampaignParams(drive_gradient=g, drive_gradient_mode=mode), command,
                                config=config_from_json(config_json), embed_config=False)
    cfg = config_from_json(config_json)
    t, y = tr["t"], tr["y"]
    keep = t >= t[-1] - WINDOW_MS
    _, _, d, v = muscle_traces(y[:102][:, keep])
    return row, t[keep] / 1000.0, d - v, command_objective(row, command, cfg)[1] or "valid"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "results" / "campaign" / f"pilot_gradient_kymograms_{datetime.date.today().isoformat()}"))
    ap.add_argument("--n-jobs", type=int, default=6)
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=False)
    cfg = ScoreConfig()
    jobs = [(g, m, c) for c in COMMANDS for m in MODES for g in GRADIENTS]
    res = Parallel(n_jobs=args.n_jobs)(delayed(one)(g, m, c, cfg.to_json()) for g, m, c in jobs)
    with open(out / "rows.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(ROW_COLUMNS))
        w.writeheader()
        w.writerows({k: r[0][k] for k in ROW_COLUMNS} for r in res)

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    vmax = max(np.abs(r[2]).max() for r in res)
    fig, axes = plt.subplots(len(COMMANDS) * len(MODES), len(GRADIENTS), figsize=(12, 11), sharex=True, sharey=True)
    for (g, m, c), (row, t, dv, reason), ax in zip(jobs, res, axes.ravel()):
        im = ax.imshow(dv, aspect="auto", cmap="RdBu_r", vmin=-vmax, vmax=vmax, origin="upper",
                       extent=[t[0], t[-1], 5.5, -0.5], interpolation="nearest")
        ax.set_title(f"{c} {m} g={g:+.2f}\nP/A {row['pa_cycles']:.2f}  R2 {row['linearity_r2']:.2f}  "
                     f"f {row['frequency_hz']:.2f} Hz\n{reason}", fontsize=8)
        ax.set_yticks(range(6))
    for ax in axes[:, 0]:
        ax.set_ylabel("segment (0 = head)")
    for ax in axes[-1]:
        ax.set_xlabel("time (s)")
    fig.colorbar(im, ax=axes, shrink=0.5, label="D - V muscle voltage (mV); red = dorsal contracted")
    fig.suptitle("Drive-gradient D-V kymograms, last 4 s, IC rest (+ gradient = more drive to tail)")
    fig.savefig(out / "kymograms.png", dpi=90)
    print("failure reasons:", {f"{c} {m} {g:+.2f}": r[3] for (g, m, c), r in zip(jobs, res)})
    print(f"figure: {out / 'kymograms.png'}")


if __name__ == "__main__":
    main()
