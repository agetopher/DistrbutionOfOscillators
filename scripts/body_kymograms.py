"""Generate side-by-side prescribed vs. realized body curvature kymograms for one or more DE points.

    python scripts/body_kymograms.py --point results/de_run/gen_0100.npz:0 --out results/kymograms_2026-12-05
    python scripts/body_kymograms.py --point a/gen_0100.npz:0 --point b/gen_0100.npz:0 --ic rand2 --ends zero --K 10 --out results/kym

Simulates each point under AVB and AVA, runs ``body.body_test()`` on rhythmic runs (skipping silent/latched unless
``--force-body`` is passed), saves a side-by-side PNG kymogram per (point, command) plus ``summary.csv`` and
``kymograms.npz`` (storing ``alpha_in`` and ``kappa`` as float32).  Never overwrites existing files.
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"

import argparse  # noqa: E402
import csv  # noqa: E402
import dataclasses  # noqa: E402
import re  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "src"))
import analyze_solution as an  # noqa: E402
import body  # noqa: E402
import model  # noqa: E402
import score  # noqa: E402
from metrics import ScoreConfig  # noqa: E402

COMMANDS = ("AVB", "AVA")


def _point_tag(spec, idx, seen):
    path, _, rank = spec.partition(":")
    p = Path(path)
    raw = f"{p.parent.name}_{p.stem}_r{int(rank or 0)}"
    tag = re.sub(r"[^A-Za-z0-9._-]+", "_", raw).strip("_") or f"point_{idx}"
    if tag in seen:
        tag = f"{tag}_{idx}"
    seen.add(tag)
    return tag


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--point", action="append", nargs="+", required=True, help="<npz:rank> (repeat or pass multiple)")
    ap.add_argument("--ic", default="rest", help="initial condition: rest | randK (default: rest)")
    ap.add_argument("--ends", default="held", choices=body.ENDS, help="curvature end treatment (default: held)")
    ap.add_argument("--K", type=float, default=10.0, help="drag ratio K (default: 10.0)")
    ap.add_argument("--out", required=True, help="output directory (existing files are never overwritten)")
    ap.add_argument("--force-body", action="store_true", help="run body_test even on silent/latched networks")
    ap.add_argument("--duration-ms", type=float, default=None, help="override config duration (dry runs)")
    ap.add_argument("--analysis-ms", type=float, default=None, help="override config analysis window (dry runs)")
    a = ap.parse_args(argv)

    specs = [s for group in a.point for s in group]
    try:
        ic_name, ic_seed = model.parse_ic(a.ic)
    except ValueError as exc:
        sys.exit(f"error: {exc}")
    if not np.isfinite(a.K) or a.K <= 0:
        sys.exit(f"error: --K must be finite and > 0 (got {a.K})")

    # Validate all points, params, configs, and output paths upfront before creating `out`
    loaded, seen = [], set()
    for i, spec in enumerate(specs):
        try:
            tag = _point_tag(spec, i, seen)
            params, J_de, cfg, desc = an.load_point(spec)
        except Exception as exc:  # noqa: BLE001
            sys.exit(f"error: failed to load --point {spec!r}: {exc}")
        if problems := params.problems():
            sys.exit(f"error: invalid parameters for {spec}: {problems}")
        cfg = cfg or ScoreConfig(ensemble_k=3)
        if a.duration_ms is not None or a.analysis_ms is not None:
            try:
                cfg = dataclasses.replace(
                    cfg,
                    duration_ms=cfg.duration_ms if a.duration_ms is None else a.duration_ms,
                    analysis_ms=cfg.analysis_ms if a.analysis_ms is None else a.analysis_ms,
                )
            except ValueError as exc:
                sys.exit(f"error: invalid config for {spec}: {exc}")
        loaded.append((spec, tag, params, J_de, cfg, desc))

    out = Path(a.out)
    expected = [out / "summary.csv", out / "kymograms.npz"] + [out / f"{t}_{c}.png" for _, t, *_ in loaded for c in COMMANDS]
    if clash := [str(p.name) for p in expected if p.exists()]:
        sys.exit(f"error: refusing to overwrite {clash} in {out}")

    try:
        import simple_worm  # noqa: F401
    except Exception as exc:  # noqa: BLE001
        print(f"warning: simple_worm unavailable ({type(exc).__name__}: {exc}); set PKG_CONFIG_PATH to the env's "
              "lib/pkgconfig if using simple-worm-scripts; body results will be NaN", file=sys.stderr, flush=True)

    out.mkdir(parents=True, exist_ok=True)

    rows, arrays = [], {}
    t0 = time.perf_counter()
    for spec, tag, params, J_de, cfg, desc in loaded:
        for cmd in COMMANDS:
            rec, sol = score._run(params, cmd, ic_name, ic_seed, cfg, embed_config=False, keep=True)
            Jc, reason, _ = score.command_objective(rec, cmd, cfg)
            b = {"speed": np.nan, "straightness": np.nan, "traj": None, "kappa": None, "alpha_in": None, "message": ""}
            if sol is None or rec["status"] != "ok":
                b["message"] = f"simulation status={rec['status']}: {rec['error']}"
            elif rec["classification"] != "rhythm" and not a.force_body:
                b["message"] = f"skipped ({rec['classification']})"
            else:
                b = body.body_test(sol.t, sol.y[:model.N], cmd, ends=a.ends, K=a.K, window_ms=cfg.analysis_ms)
            png_name = ""
            if b["kappa"] is not None:
                png_name = f"{tag}_{cmd}.png"
                title = f"{tag} | {cmd} | {a.ic} | ends={a.ends} K={a.K:g}"
                if reason:
                    title += f" | FAILED: {reason}"
                body.plot_kymogram(b["alpha_in"], b["kappa"], out / png_name, title=title, dt_s=body.DT_S,
                                   speed=b["speed"], straightness=b["straightness"])
                arrays[f"alpha_in|{tag}|{cmd}"] = b["alpha_in"].astype(np.float32)
                arrays[f"kappa|{tag}|{cmd}"] = b["kappa"].astype(np.float32)
            rows.append({
                "tag": tag, "point": spec, "description": desc, "command": cmd, "ic": rec["ic"], "ic_seed": rec["ic_seed"],
                "ends": a.ends, "K": a.K, "J_DE": J_de, "status": rec["status"], "classification": rec["classification"],
                "pa_cycles": rec["pa_cycles"], "frequency_hz": rec["frequency_hz"], "linearity_r2": rec["linearity_r2"],
                "ui_raw": rec["ui_raw"], "phase_drift_cycles": rec["phase_drift_cycles"],
                "amp_drift_frac": rec["amp_drift_frac"], "drift_flag": rec["drift_flag"],
                "J_c": Jc, "failure": reason, "speed": b["speed"], "straightness": b["straightness"],
                "kymogram_png": png_name, "body_message": b["message"],
            })
            print(f"{tag} {cmd}: speed={b['speed']:+.4f} straight={b['straightness']:.3f} {b['message']}", flush=True)

    with open(out / "summary.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    if arrays:
        np.savez_compressed(out / "kymograms.npz", **arrays)
    print(f"done in {time.perf_counter() - t0:.1f} s -> {out}")


if __name__ == "__main__":
    main()
