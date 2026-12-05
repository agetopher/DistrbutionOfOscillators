"""Run a battery of tests on one whole-network solution (a DE result or a parameter set): fictive metrics + simple-worm body outcome.

    python analyze_solution.py --point results/de_2026-11-04/gen_0100.npz:0 --tests baseline,ablation,drive,pacemaker,viscosity --out results/<dated>
    python analyze_solution.py --params params.json --tests baseline --body held --out results/<dated> --workers 6

--point  gen file [:rank]  rank by energy (0 = best); the config is the run's own run.json (next to the gen file) if present, else ScoreConfig(ensemble_k=3)
--params JSON dict of ``model.Params`` fields ('p_' prefix allowed); config = ScoreConfig(ensemble_k=3)
Tests (each writes <test>.csv, <test>.png; trajectories in <test>_traj.npz):
  baseline   both commands x the K starts of the config (score.default_ics); J_c per run, J = sum over commands of the mean over starts; body at rest
  ablation   each neuron class (AS DA DB DD VD VB VA) removed in turn (clamped at rest, out of chemical and gap coupling), both commands, rest start
  pacemaker  placement minus one class (that class loses its recovery variable), both commands, rest start
  drive      I_AVA and I_AVB each x 9 log-spaced factors 0.25..4 (its own command only), rest start
  viscosity  body only: K = 1.5 .. 10 (water .. agar), both commands, one network run per command
Each of ablation / pacemaker also has an 'intact' reference row; drive's is the x1 point, viscosity's is K = 10.  The body runs only for a valid rhythm (no failure reason); otherwise its columns are NaN and body_skipped gives the reason. Body speed is directed (L/s, + = commanded direction).
--body held,zero (or none) picks the end treatments.  Output files are never overwritten (the folder may exist: run tests one at a time).
Stage 1 runs the network simulations in a process pool, stage 2 the body runs (about 50 s each); --workers default 6 (the body runs are ~50 s each).
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"

import argparse  # noqa: E402
import csv  # noqa: E402
import dataclasses  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from concurrent.futures import ProcessPoolExecutor  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
import body  # noqa: E402
import model  # noqa: E402
import score  # noqa: E402
from metrics import ScoreConfig, config_from_dict  # noqa: E402

TESTS = ("baseline", "ablation", "pacemaker", "drive", "viscosity")
CLASSES = model.ALL_CLASSES
DRIVE_FACTORS = 0.25 * 16.0 ** (np.arange(9) / 8.0)  # 0.25 .. 4, log-spaced, 1.0 in the middle
VISC_K = (1.5, 2.0, 3.0, 4.0, 5.0, 6.5, 8.0, 10.0)
SHOW = ("p_placement", "p_I_AVA", "p_I_AVB")


# ----------------------------------------------------------------------------- inputs

def load_point(spec):
    """'file.npz[:rank]' -> (Params, J_DE, config or None, description)."""
    path, _, rank = spec.partition(":")
    from run_de import decode  # deferred: run_de sets thread env vars and pulls in scipy.optimize

    z = np.load(path)
    i = int(np.argsort(z["energies"])[int(rank or 0)])
    cfg = None
    if (Path(path).parent / "run.json").is_file():
        cfg = config_from_dict(json.loads((Path(path).parent / "run.json").read_text())["config"])
    return decode(z["population"][i]), float(z["energies"][i]), cfg, f"{path} rank {int(rank or 0)} (member {i}, generation {int(z['generation'])})"


def build_jobs(test, params, config):
    """Network runs of one test: dicts (test, label, params, command, ic, seed, body, Ks)."""
    job = lambda label, p, c, ic=("rest", 0), body=True, Ks=(10.0,): dict(  # noqa: E731
        test=test, label=label, params=p, command=c, ic=ic[0], seed=ic[1], body=body, Ks=Ks)
    R = dataclasses.replace
    jobs = []
    if test == "baseline":
        jobs = [job(f"{ic[0]}{ic[1] or ''}", params, c, ic, body=ic[0] == "rest") for c in model.COMMANDS for ic in score.default_ics(config.ensemble_k)]
    else:
        for c in model.COMMANDS:
            if test == "ablation":
                jobs += [job("intact", params, c)] + [job(f"-{k}", R(params, ablate=(k,)), c) for k in CLASSES]
            elif test == "pacemaker":
                jobs += [job("intact", params, c)] + [job(f"-{k}", R(params, placement=tuple(x for x in params.placement if x != k)), c) for k in params.placement]
            elif test == "drive":
                name = f"I_{c}"
                jobs += [job(f"x{f:.3g}", R(params, **{name: getattr(params, name) * f}), c) for f in DRIVE_FACTORS]
            elif test == "viscosity":
                jobs += [job("water-agar", params, c, Ks=VISC_K)]
    return jobs


# ----------------------------------------------------------------------------- workers (module level: picklable)

def run_network(args):
    job, config = args
    rec, sol = score._run(job["params"], job["command"], job["ic"], job["seed"], config, embed_config=False, keep=True)
    Jc, reason, _ = score.command_objective(rec, job["command"], config)
    dv = None
    if job["body"] and sol is not None and not reason:  # body only for a valid rhythm
        dv = body.dv_signal(sol.t, sol.y[:model.N], config.analysis_ms)
    return rec, Jc, reason, dv


def run_body(args):
    dv, command, ends, K, window_ms = args
    r = body.body_test(None, None, command, ends, K, window_ms=window_ms, dv=dv)
    return r


# ----------------------------------------------------------------------------- driver

def analyze(params, config, tests, ends_list, workers, out, pool_factory=ProcessPoolExecutor):
    """Run the tests; write CSV, figure and trajectories per test into ``out``.  Returns {test: list of row dicts}."""
    results = {}
    with pool_factory(max_workers=workers) as pool:
        for test in tests:
            t0 = time.perf_counter()
            jobs = build_jobs(test, params, config)
            nets = list(pool.map(run_network, [(j, config) for j in jobs]))
            tasks = [(k, K, e) for k, (j, n) in enumerate(zip(jobs, nets)) if n[3] is not None for K in j["Ks"] for e in ends_list]
            bodies = list(pool.map(run_body, [(nets[k][3], jobs[k]["command"], e, K, config.analysis_ms) for k, K, e in tasks]))
            res = {t: b for t, b in zip(tasks, bodies)}
            rows, trajs = [], {}
            for k, (j, (rec, Jc, reason, dv)) in enumerate(zip(jobs, nets)):  # noqa: B007
                for K in j["Ks"]:
                    row = {"test": test, "label": j["label"], "command": j["command"], "ic": rec["ic"], "ic_seed": rec["ic_seed"],
                           "K": K if j["body"] else np.nan, "p_ablate": j["params"].to_dict()["ablate"], **{c: rec.get(c) for c in SHOW}, "drive_clipped": rec["drive_clipped"], "status": rec["status"], "error": rec["error"],
                           **{c: rec[c] for c in score.METRIC_COLUMNS}, "J_c": Jc, "failure": reason, "wall_time_s": rec["wall_time_s"]}
                    msgs = []
                    for e in ends_list:
                        b = res.get((k, K, e))
                        row[f"speed_{e}"], row[f"straight_{e}"] = (b["speed"], b["straightness"]) if b else (np.nan, np.nan)
                        if b and b["message"]:
                            msgs.append(f"{e}: {b['message']}")
                        if b and b["traj"] is not None:
                            key = f"{j['label']}|{j['command']}|{e}|K{K:g}"
                            trajs[key] = b["traj"]
                            if b.get("kappa") is not None:
                                trajs[f"kappa|{key}"] = b["kappa"].astype(np.float32)
                                trajs[f"alpha_in|{key}"] = b["alpha_in"].astype(np.float32)
                    row["body_skipped"] = ("" if dv is not None else "non_rest_ic" if not j["body"] else reason.replace("no_rhythm:", "")) if ends_list else "body_off"
                    row["body_message"] = "; ".join(msgs)
                    rows.append(row)
            with open(out / f"{test}.csv", "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0]))
                w.writeheader()
                w.writerows(rows)
            if trajs:
                np.savez_compressed(out / f"{test}_traj.npz", **trajs)
            figure(rows, test, ends_list, out / f"{test}.png")
            results[test] = rows
            print(f"{test}: {len(rows)} rows, {len(tasks)} body runs, {time.perf_counter() - t0:.0f} s", flush=True)
    return results


def figure(rows, test, ends_list, path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    num = lambda sub, k: np.array([np.nan if r[k] in (None, "") else float(r[k]) for r in sub])  # noqa: E731
    numeric = test in ("drive", "viscosity")
    panels = [("pa_cycles", "P/A (cycles)"), ("frequency_hz", "frequency (Hz)"), ("J_c", "J_c (symlog)")]
    panels += [(f"speed_{e}", f"body speed, ends {e} (L/s)") for e in ends_list] + [(f"straight_{e}", f"straightness, ends {e}") for e in ends_list]
    panels = [(c, t) for c, t in panels if np.isfinite(num(rows, c)).any()]
    labels = list(dict.fromkeys(r["label"] for r in rows))
    fig, axes = plt.subplots(len(panels), 1, figsize=(max(6, 0.5 * len(labels) + 4), 2.2 * len(panels)), squeeze=False, sharex=True)
    for ax, (col, title) in zip(axes[:, 0], panels):
        for n, c in enumerate(model.COMMANDS):
            d = [r for r in rows if r["command"] == c]
            if test == "viscosity":
                ax.plot(num(d, "K"), num(d, col), "o-", label=c)
            elif test == "drive":
                ax.plot([float(r["label"][1:]) for r in d], num(d, col), "o-", label=c)
            else:
                ax.bar([labels.index(r["label"]) + (n - 0.5) * 0.4 for r in d], num(d, col), width=0.4, label=c)
                ax.set_xticks(range(len(labels)))
                ax.set_xticklabels(labels, rotation=45)
        ax.set_ylabel(title, fontsize=8)
        if col == "J_c":
            ax.set_yscale("symlog", linthresh=1.0)
        if col.startswith("speed"):
            ax.axhline(0, color="k", lw=0.4)
    if numeric:
        axes[-1, 0].set_xscale("log")
        axes[-1, 0].set_xlabel("I scale factor (own command)" if test == "drive" else "drag ratio K")
    axes[0, 0].legend(fontsize=8)
    axes[0, 0].set_title(f"{test}", fontsize=10, loc="left")
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--point")
    g.add_argument("--params")
    ap.add_argument("--tests", default="baseline")
    ap.add_argument("--body", default="held,zero")
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--duration-ms", type=float, help="override the config duration (dry runs)")
    ap.add_argument("--analysis-ms", type=float, help="override the config analysis window (dry runs)")
    a = ap.parse_args(argv)
    tests = [t for t in a.tests.split(",") if t]
    ends_list = [e for e in a.body.split(",") if e and e != "none"]
    if bad := [t for t in tests if t not in TESTS] + [e for e in ends_list if e not in body.ENDS]:
        sys.exit(f"error: unknown test/body option(s) {bad}; tests {TESTS}, body {body.ENDS}")
    if len(set(tests)) != len(tests):
        sys.exit(f"error: duplicate names in --tests {tests}")
    if a.workers < 1:
        sys.exit("error: --workers must be >= 1")
    if a.point:
        params, J_de, config, desc = load_point(a.point)
    else:
        params, J_de, config, desc = model.params_from_dict(json.loads(Path(a.params).read_text())), None, None, a.params
    if problems := params.problems():
        sys.exit(f"error: invalid parameters: {problems}")
    config = config or ScoreConfig(ensemble_k=3)
    if a.duration_ms or a.analysis_ms:
        config = dataclasses.replace(config, duration_ms=a.duration_ms or config.duration_ms, analysis_ms=a.analysis_ms or config.analysis_ms)
    out = Path(a.out)
    names = [f"{t}{x}" for t in tests for x in (".csv", ".png", "_traj.npz")] + [f"run_{'_'.join(tests)}.json"]
    if clash := [n for n in names if (out / n).exists()]:
        sys.exit(f"error: refusing to overwrite {clash} in {out}")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    info = {"args": vars(a), "point": desc, "J_DE": J_de, "params": params.to_dict(), "config": config.to_dict(), "config_hash": config.hash(),
            "git_commit": score.git_commit(), **score.environment()}
    try:
        import simple_worm  # noqa: F401

        info["simple_worm"] = getattr(simple_worm, "__version__", "installed")
    except Exception as exc:  # noqa: BLE001
        info["simple_worm"] = f"unavailable ({type(exc).__name__}: {exc}); body results will be NaN"
        print("warning:", info["simple_worm"])
    results = analyze(params, config, tests, ends_list, a.workers, out)
    if "baseline" in results:
        b = results["baseline"]
        info["J_baseline"] = float(sum(score.aggregate([r["J_c"] for r in b if r["command"] == c], config.ensemble_aggregate) for c in model.COMMANDS))
    info["wall_time_s"] = time.perf_counter() - t0
    (out / f"run_{'_'.join(tests)}.json").write_text(json.dumps(info, indent=1, sort_keys=True, default=str))
    print(f"done in {info['wall_time_s']:.0f} s -> {out}")


if __name__ == "__main__":
    main()
