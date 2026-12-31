"""Table: drive gradient x command x mode -> valid ICs, P/A mean (range), frequency, mean |phi - 0.5| (valid ICs only).

Reads rows_drive_gradient.csv from a raw-mode pilot folder and a mean-preserving one (both from pilot_sweep.py);
writes gradient_table.csv next to the mean-preserving rows (refuses to overwrite).

    python experiments/campaign/gradient_table.py RAW_DIR MP_DIR
"""

import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from campaign import pilot_tools  # noqa: E402
from campaign.config import config_from_json  # noqa: E402


def load(folder):
    folder = Path(folder)
    cfg = config_from_json((folder / "config.json").read_text())
    with open(folder / "rows_drive_gradient.csv") as fh:
        return pilot_tools.annotate(list(csv.DictReader(fh)), cfg)


def main(raw_dir, mp_dir):
    out = Path(mp_dir) / "gradient_table.csv"
    if out.exists():
        raise SystemExit(f"{out} exists; refusing to overwrite")
    table = []
    for mode, folder in (("raw", raw_dir), ("mean_preserving", mp_dir)):
        rows = load(folder)
        for c in ("AVA", "AVB"):
            for g in pilot_tools.group_stats(rows, "drive_gradient", c):
                pa, f, ph = (g["stats"][m] for m in ("pa_cycles", "frequency_hz", "mean_abs_dv_phase_dev"))
                table.append({"gradient": g["value"], "command": c, "mode": mode, "valid": f"{g['n_valid']}/{g['n']}",
                              "pa_mean": pa and pa["mean"], "pa_min": pa and pa["min"], "pa_max": pa and pa["max"],
                              "freq_hz": f and f["mean"], "mean_abs_phi_dev": ph and ph["mean"],
                              "failed": dict(g["reasons"])})
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(table[0]))
        w.writeheader()
        w.writerows(table)
    fmt = lambda x, p=3: "  -  " if x is None else f"{x:.{p}f}"  # noqa: E731
    print(f"{'g':>6} {'cmd':3} {'mode':16} {'valid':>5} {'P/A mean [min, max]':>24} {'f Hz':>6} {'|phi-.5|':>8}  failed")
    for t in sorted(table, key=lambda t: (t["command"], t["gradient"], t["mode"])):
        rng = f"{fmt(t['pa_mean'])} [{fmt(t['pa_min'])}, {fmt(t['pa_max'])}]"
        print(f"{t['gradient']:6.3f} {t['command']:3} {t['mode']:16} {t['valid']:>5} {rng:>24} {fmt(t['freq_hz']):>6} "
              f"{fmt(t['mean_abs_phi_dev']):>8}  {t['failed'] or ''}")


if __name__ == "__main__":
    main(*sys.argv[1:3])
