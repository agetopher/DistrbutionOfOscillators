"""Differential evolution over seven parameters, scored exactly as ``score.objective`` (K = 3 starts, mean over starts, command aggregation per ``config.command_aggregate``).

    python run_de.py --out results/de_2026-11-04 --workers 32 [--pop 20 --maxiter 100 --tol 0.01 --seed 0 --config cfg.json]
    python run_de.py --out results/de_2026-11-04 --resume [--maxiter 50]      # continue from the latest generation

Free parameters (log-space DE vector, box default/B .. default*B with B = --box, default 4; g_w lower bound 1.0): G_syne, G_syni, G_gap (written into BOTH
G_gap_intra and G_gap_inter), I_AVA, I_AVB, tau_w, g_w.  All others stay at ``model.Params`` defaults.  Population = explicit ``init``:
row 0 the default point, the rest a seeded Latin hypercube.  ``vectorized=True``: each generation's S x 2 commands x K simulations
fan out over a process pool (``--workers``, default $SLURM_CPUS_PER_TASK else cpu_count); the main process writes results as they finish.

Output (never overwritten; --out must not exist unless --resume):
  evals.csv        one row per simulation: generation, member (scipy's population slot in that generation; slots are reordered
                   when the best member is promoted to slot 0, so a member index is not a lineage), the 7 values (natural units), J_c, failed, score.ROW_COLUMNS
  gen_XXXX.npz     after each generation (0 = initial population): population (log space), energies, best_x (log), best_J, generation
  run.json         arguments, bounds, ScoreConfig JSON + hashes, git commit, versions (resume writes run_resume_N.json)
Resume: the latest gen file's population becomes ``init`` and its saved energies are reused (no re-simulation); numbering continues and
evals.csv is appended.  The RNG state is NOT restored (the seed becomes seed + last generation), so a resumed run is not bit-identical
to an uninterrupted one.  Config, population size and seed come from run.json; --maxiter / --tol / --workers apply to the new segment.
Untested on Wulver (see scripts/wulver_de.sh).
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
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import scipy  # noqa: E402
from scipy.optimize import differential_evolution  # noqa: E402
from scipy.stats import qmc  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
import model  # noqa: E402
import score  # noqa: E402
from metrics import ScoreConfig, config_from_dict  # noqa: E402

NAMES = ("G_syne", "G_syni", "G_gap", "I_AVA", "I_AVB", "tau_w", "g_w")
G_W_FLOOR = 1.0


def decode(x_log):
    """Log-space vector (7,) -> ``Params``; G_gap goes into both gap fields."""
    v = dict(zip(NAMES, np.exp(np.asarray(x_log, dtype=float)).tolist()))
    g = v.pop("G_gap")
    return model.Params(G_gap_intra=g, G_gap_inter=g, **v)


def default_x():
    d = dataclasses.asdict(model.Params())
    d["G_gap"] = d["G_gap_intra"]
    return np.log([d[n] for n in NAMES])


def log_bounds(box=4.0):
    """(lo, hi) in log space: default/box .. default*box, g_w lower bound 1.0."""
    c = default_x()
    lo, hi = c - np.log(box), c + np.log(box)
    lo[NAMES.index("g_w")] = np.log(G_W_FLOOR)
    return lo, hi


def initial_population(n, seed, box=4.0):
    lo, hi = log_bounds(box)
    return np.vstack([default_x(), qmc.scale(qmc.LatinHypercube(d=len(NAMES), seed=seed).random(n - 1), lo, hi)])


def simulate_one(task):
    """Worker (top level so it pickles under spawn): one (candidate, command, ic) simulation -> (key, record, J_c, reason)."""
    key, params, command, ic, config = task
    try:
        rec = score.score(params, command, ic=ic[0], ic_seed=ic[1], config=config, embed_config=False)
        J, reason, _ = score.command_objective(rec, command, config)
    except Exception as exc:  # noqa: BLE001 - score() should not raise; treat as a failed command
        rec, J, reason = {"command": command, "ic": ic[0], "ic_seed": ic[1], "status": "exception", "error": repr(exc)}, config.penalty, f"objective_exception:{type(exc).__name__}"
    return key, rec, J, reason


def combine(J_by_command, config):
    """{command: [J per IC]} -> candidate J, as ``score.objective`` does (aggregate over ICs, then ``score.combine_commands``)."""
    Jc = {c: score.aggregate(J_by_command[c], config.ensemble_aggregate) for c in model.COMMANDS}
    return score.combine_commands(Jc, config)


class Runner:
    """Vectorized DE objective with logging.  ``generation`` is the label of the next evaluated population (0 = initial)."""

    def __init__(self, out, config, workers, generation=0, saved=None):
        self.out, self.config, self.generation = Path(out), config, generation
        self.ics = score.default_ics(config.ensemble_k)
        self.pool = ProcessPoolExecutor(max_workers=workers)
        self.pop = self.energies = None
        self.reuse = saved  # (population, energies) of a resumed run: returned for the first call without simulating
        if saved is not None:
            self.pop, self.energies = saved[0].copy(), saved[1].copy()
        evals_path = self.out / "evals.csv"
        fieldnames = ["generation", "member", *NAMES, "J_c", "failed", *score.ROW_COLUMNS]
        new = not evals_path.exists() or evals_path.stat().st_size == 0
        if not new:
            with open(evals_path, newline="") as rf:
                fieldnames = next(csv.reader(rf))
        self.fh = open(evals_path, "a", newline="")
        self.w = csv.DictWriter(self.fh, fieldnames=fieldnames, extrasaction="ignore")
        if new:
            self.w.writeheader()

    def evaluate(self, X):
        """X (S, 7) log-space -> (J (S,), n_failed).  Rows are logged as simulations finish."""
        S = len(X)
        tasks = [((i, c, k), decode(X[i]), c, ic, self.config) for i in range(S) for c in model.COMMANDS for k, ic in enumerate(self.ics)]
        Jc = [{c: [None] * len(self.ics) for c in model.COMMANDS} for _ in range(S)]
        failed = np.zeros(S, dtype=bool)
        for f in as_completed([self.pool.submit(simulate_one, t) for t in tasks]):
            (i, c, k), rec, J, reason = f.result()
            Jc[i][c][k] = J
            failed[i] |= bool(reason)
            self.w.writerow({"generation": self.generation, "member": i, **dict(zip(NAMES, np.exp(X[i]).tolist())), "J_c": J, "failed": reason, **rec})
            self.fh.flush()
        return np.array([combine(Jc[i], self.config) for i in range(S)]), int(failed.sum())

    def objective(self, xT):
        """scipy's vectorized objective: xT is (7, S); returns J (S,)."""
        X = np.asarray(xT, dtype=float).T
        if self.reuse is not None:
            if X.shape != self.reuse[0].shape or not np.allclose(X, self.reuse[0], rtol=1e-9, atol=0):
                raise RuntimeError("resume: scipy's first population differs from the saved one")
            E, self.reuse = self.reuse[1].copy(), None
            return E
        t0 = time.perf_counter()
        E, nfail = self.evaluate(X)
        if self.pop is None:
            self.pop, self.energies = X.copy(), E.copy()
        else:
            better = E <= self.energies  # scipy's deferred selection rule
            self.pop[better], self.energies[better] = X[better], E[better]
        b = int(np.argmin(self.energies))  # scipy's _promote_lowest_energy: swap the best member into slot 0
        self.pop[[0, b]], self.energies[[0, b]] = self.pop[[b, 0]], self.energies[[b, 0]]
        np.savez(self.out / f"gen_{self.generation:04d}.npz", population=self.pop, energies=self.energies, best_x=self.pop[0],
                 best_J=self.energies[0], generation=self.generation)
        print(f"gen {self.generation:4d}  best J {self.energies[0]:.4f}  failed candidates {nfail}/{len(X)}  wall {time.perf_counter() - t0:.1f} s", flush=True)
        self.generation += 1
        return E


def parse_mutation(val):
    """Parse ``--mutation``: a single float in [0, 2) or a 'lo,hi' dithering pair with 0 <= lo < hi <= 2."""
    if isinstance(val, (tuple, list)):
        parts = [float(x) for x in val]
    else:
        parts = [float(x.strip()) for x in str(val).split(",") if x.strip()]
    if len(parts) == 1:
        m = parts[0]
        if not (0.0 <= m < 2.0):
            raise argparse.ArgumentTypeError(f"--mutation must be in [0, 2); got {m}")
        return m
    if len(parts) == 2:
        lo, hi = parts
        if not (0.0 <= lo < hi <= 2.0):
            raise argparse.ArgumentTypeError(f"--mutation lo,hi must satisfy 0 <= lo < hi <= 2; got {val!r}")
        return (lo, hi)
    raise argparse.ArgumentTypeError(f"--mutation expects a float or 'lo,hi'; got {val!r}")


def build_parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--resume", action="store_true", help="continue the run in --out")
    ap.add_argument("--config", help="ScoreConfig JSON (default ScoreConfig(ensemble_k=3))")
    ap.add_argument("--box", type=float, default=4.0, help="box half-width factor: default/box .. default*box (> 1)")
    ap.add_argument("--pop", type=int, default=20, help="population size (>= 5)")
    ap.add_argument("--maxiter", type=int, default=100, help="generations after the initial population")
    ap.add_argument("--tol", type=float, default=0.01, help="scipy's convergence tolerance (scipy default 0.01)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--workers", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 0)) or os.cpu_count())
    ap.add_argument("--strategy", default="rand1bin")
    ap.add_argument("--mutation", type=parse_mutation, default=0.5, help="DE mutation factor: float in [0, 2) or 'lo,hi' for dithering (e.g. 0.5,1.0)")
    ap.add_argument("--recombination", type=float, default=0.7)
    return ap


def main(argv=None):
    a = build_parser().parse_args(argv)
    out = Path(a.out)
    if a.resume:
        if not (out / "run.json").is_file():
            sys.exit(f"error: {out}/run.json not found; nothing to resume")
        prev = json.loads((out / "run.json").read_text())
        files = sorted(out.glob("gen_*.npz"))
        if not files:
            sys.exit(f"error: no gen_*.npz in {out}; nothing to resume")
        config, pop_n, base_seed = config_from_dict(prev["config"]), prev["args"]["pop"], prev["args"]["seed"]
        box = float(prev["args"].get("box", 4.0))  # runs before --box existed used 4
        z = np.load(files[-1])
        gen, init, saved = int(z["generation"]), z["population"], (z["population"], z["energies"])
        info, start, seed = f"run_resume_{len(list(out.glob('run_resume_*.json'))) + 1}.json", gen + 1, base_seed + gen
    else:
        if out.exists():
            sys.exit(f"error: {out} already exists; refusing to overwrite (use --resume to continue it)")
        if not a.box > 1:
            sys.exit("error: --box must be > 1")
        if a.pop < 5:
            sys.exit("error: --pop must be >= 5 for rand1bin")
        config = config_from_dict(json.loads(Path(a.config).read_text())) if a.config else ScoreConfig(ensemble_k=3)
        pop_n, seed, start, saved, info, box = a.pop, a.seed, 0, None, "run.json", a.box
        init = initial_population(pop_n, seed, box)
        out.mkdir(parents=True)
    lo, hi = log_bounds(box)
    (out / info).write_text(json.dumps({
        "args": {**vars(a), "pop": pop_n, "box": box, "seed": a.seed if not a.resume else base_seed}, "first_generation_label": start,
        "names": NAMES, "log_lo": lo.tolist(), "log_hi": hi.tolist(), "lo": np.exp(lo).tolist(), "hi": np.exp(hi).tolist(),
        "config": config.to_dict(), "config_hash": config.hash(), "metric_hash": config.metric_hash(), "objective_hash": config.objective_hash(),
        "git_commit": score.git_commit(), "scipy": scipy.__version__, "numpy": np.__version__}, indent=1, sort_keys=True))
    runner = Runner(out, config, a.workers, generation=start, saved=saved)
    res = differential_evolution(runner.objective, list(zip(lo, hi)), strategy=a.strategy, maxiter=a.maxiter, tol=a.tol, mutation=a.mutation,
                                 recombination=a.recombination, seed=seed, polish=False, init=init, updating="deferred", vectorized=True)
    runner.pool.shutdown()
    runner.fh.close()
    print(f"done: {res.nit} generations, best J {res.fun:.4f}, {res.message}")
    print("best:", dict(zip(NAMES, np.exp(res.x).tolist())))
    return res


if __name__ == "__main__":
    main()
