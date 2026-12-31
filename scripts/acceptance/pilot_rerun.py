"""Acceptance 4: rerun stored round-two pilot rows with the core and compare to the stored metrics.

Usage: python scripts/acceptance/pilot_rerun.py PILOT_RESULTS_DIR OUT.csv [WORKERS]
PILOT_RESULTS_DIR = .../results/campaign (the hpc worktree).  Pilot rows predate the summed D-V and the beta -> g_w rename, so
``p_beta`` is read as g_w and the stored amplitude columns are expected to differ by the factor of 3 (3 muscles per side).
"""

import csv
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

# (file, sweep_value, command, ic, ic_seed)
PICK = [
    ("pilot_sweep_2026-10-05/rows_G_gap_inter.csv", None), ("pilot_sweep_2026-10-05/rows_G_syne.csv", None),
    ("pilot_sweep_2026-10-05/rows_g_B.csv", None), ("pilot_sweep_2026-10-05/rows_tau_w.csv", None),
    ("pilot_sweep_2026-10-05/rows_w_ASVA_1.csv", None), ("pilot_sweep_2026-10-05/rows_beta.csv", None),
    ("pilot_sweep_2026-10-05/rows_drive_gradient.csv", None), ("pilot_gradient_mean_preserving_2026-10-05/rows_drive_gradient.csv", None),
    ("pilot_sweep_2026-10-05/rows_G_syni.csv", None), ("pilot_sweep_2026-10-05/rows_w_DBDB.csv", None),
]
CHECK = ("pa_cycles", "frequency_hz", "linearity_r2", "mean_abs_dv_phase_dev", "phase_step_1", "phase_step_3", "phase_step_5")


def job(args):
    path, row = args
    import metrics
    import score
    from model import params_from_dict

    cfgd = json.loads((Path(path).parent / "config.json").read_text())
    assert cfgd.pop("frequency_rule") == "dv" and cfgd.pop("fast") is False  # removed fields, at their (only) core behaviour
    cfg = metrics.config_from_dict(cfgd)
    pars = {k: v for k, v in row.items() if k.startswith("p_")}
    if "p_beta" in pars:
        pars["p_g_w"] = pars.pop("p_beta")
    pars.pop("p_ui_gated_out", None)
    new = score.score(params_from_dict(pars), row["command"], ic=row["ic"], ic_seed=int(float(row["ic_seed"])), config=cfg)
    out = dict(file=Path(path).parent.name + "/" + Path(path).name, sweep=f"{row.get('sweep_param')}={row.get('sweep_value')}",
               command=row["command"], ic=f"{row['ic']}:{row['ic_seed']}", old_class=row["classification"], new_class=new["classification"],
               old_pp=float(row["dv_fundamental_pp_mv"]), new_pp=new["dv_fundamental_pp_mv"], status=new["status"])
    for k in CHECK:
        out["old_" + k], out["new_" + k] = float(row[k]), new[k]
    return out


if __name__ == "__main__":
    base, out = Path(sys.argv[1]), sys.argv[2]
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    jobs = []
    for f, _ in PICK:
        rows = list(csv.DictReader(open(base / f)))
        ok = [r for r in rows if r["status"] == "ok" and r["classification"] == "rhythm" and float(r["dv_fundamental_pp_mv"]) > 0]
        for cmd, n in (("AVB", 2), ("AVA", 1)):
            sel = [r for r in ok if r["command"] == cmd]
            for r in [sel[len(sel) // 3], sel[2 * len(sel) // 3]][:n]:
                jobs.append((str(base / f), r))
    for cmd in ("AVB", "AVA"):  # rows the old code did NOT classify as rhythm, so a change of class can be seen
        seen = []
        for f, _ in PICK:
            seen += [(str(base / f), r) for r in csv.DictReader(open(base / f))
                     if r["command"] == cmd and r["status"] == "ok" and r["classification"] != "rhythm"]
        jobs += seen[:: max(1, len(seen) // 4)][:4]
    with Pool(workers) as pool:
        res = pool.map(job, jobs, chunksize=1)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(res[0]))
        w.writeheader()
        w.writerows(res)
    for cmd in ("AVB", "AVA"):
        r = [x for x in res if x["command"] == cmd]
        nr = [x for x in r if x["old_class"] != "rhythm"]
        print(cmd, len(r), "rows; class agree", sum(x["old_class"] == x["new_class"] for x in r),
              f"| old non-rhythm rows: {len(nr)}, class agree {sum(x['old_class'] == x['new_class'] for x in nr)}")
        r = [x for x in r if x["old_class"] == "rhythm" and x["new_class"] == "rhythm"]
        for k in CHECK:
            d = np.array([x["new_" + k] - x["old_" + k] for x in r])
            print(f"  {k:24s} max|diff| {np.nanmax(np.abs(d)):.5f}  median|diff| {np.nanmedian(np.abs(d)):.5f}")
        ratio = np.array([x["new_pp"] / x["old_pp"] for x in r])
        print(f"  dv_fundamental_pp new/old: min {ratio.min():.4f} median {np.median(ratio):.4f} max {ratio.max():.4f}")
