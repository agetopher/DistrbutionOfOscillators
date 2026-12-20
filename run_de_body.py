"""Rhythm-gated simple-worm locomotion DE over the seven homogeneous parameters.

    PKG_CONFIG_PATH=~/miniconda3/envs/simple-worm-scripts/lib/pkgconfig \\
      python run_de_body.py --out results/de_loco_x10_2026-12-19 \\
      --box 10 --pop 20 --maxiter 20 --tol 0 --mutation 0.5,1.0 \\
      --seed-point results/de_groundup_smooth_x10_pop100_2026-12-15/gen_0300.npz:0

Reuses ``run_de``'s 7-parameter log-space encoding, bounds, dithering parser, and checkpoint format so
``analyze_solution.py --point <out>/gen_XXXX.npz:0`` loads any saved generation cleanly (note:
``analyze_solution.py`` still applies its fictive ``ScoreConfig`` gate, so winners with ``unwrap_flag=True``
are best inspected via ``locomotion.evaluate_one`` or ``scripts/body_kymograms.py --force-body``).
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"

import argparse  # noqa: E402
import csv  # noqa: E402
import json  # noqa: E402
import multiprocessing as mp  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import scipy  # noqa: E402
from scipy.optimize import differential_evolution  # noqa: E402
from scipy.stats import qmc  # noqa: E402

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))
import locomotion  # noqa: E402
import model  # noqa: E402
import run_de  # noqa: E402
import score  # noqa: E402
from metrics import config_from_dict  # noqa: E402

DEFAULT_CONFIG = ROOT / "configs" / "score_locomotion.json"


def check_simple_worm():
    """Fail fast if simple-worm / DOLFIN cannot be imported or initialized in this environment."""
    try:
        from simple_worm.material_parameters import MaterialParametersFenics  # noqa: F401
        from simple_worm.worm import Worm  # noqa: F401
    except Exception as exc:  # noqa: BLE001
        raise RuntimeError(
            f"simple-worm unavailable ({type(exc).__name__}: {exc}). "
            "Run with simple-worm-scripts Python and PKG_CONFIG_PATH=<env>/lib/pkgconfig."
        ) from exc


def load_seed_vector(spec, lo, hi):
    """Load a log-space (7,) vector from 'gen_XXXX.npz[:rank]' and verify it lies inside [lo, hi]."""
    path_str, _, rank_str = spec.partition(":")
    p = Path(path_str)
    if not p.is_file():
        raise ValueError(f"--seed-point file not found: {p}")
    rank = int(rank_str) if rank_str else 0
    z = np.load(p)
    order = np.argsort(z["energies"])
    if not (0 <= rank < len(order)):
        raise ValueError(f"--seed-point rank {rank} out of range [0, {len(order) - 1}] in {p}")
    x = np.asarray(z["population"][int(order[rank])], dtype=float).copy()
    if x.shape != (len(run_de.NAMES),):
        raise ValueError(f"--seed-point vector shape {x.shape} != ({len(run_de.NAMES)},) in {p}")
    if not np.all(np.isfinite(x)):
        raise ValueError(f"--seed-point {spec!r} contains non-finite values")
    tol = 1e-9
    if np.any(x < lo - tol) or np.any(x > hi + tol):
        bad = [
            f"{n}={np.exp(v):.4g} not in [{np.exp(a):.4g}, {np.exp(b):.4g}]"
            for n, v, a, b in zip(run_de.NAMES, x, lo, hi)
            if v < a - tol or v > b + tol
        ]
        raise ValueError(f"--seed-point {spec!r} outside box: {', '.join(bad)}")
    return np.clip(x, lo, hi)


def initial_population(n, seed, box=10.0, seed_points=()):
    """Row 0 = default, rows 1..m = seed_points, remaining rows = seeded Latin hypercube inside [lo, hi]."""
    lo, hi = run_de.log_bounds(box)
    rows = [run_de.default_x()]
    for spec in seed_points:
        rows.append(load_seed_vector(spec, lo, hi))
    if len(rows) > n:
        raise ValueError(f"population --pop {n} is smaller than 1 (default) + {len(seed_points)} seed point(s)")
    rem = n - len(rows)
    if rem > 0:
        lhs = qmc.scale(qmc.LatinHypercube(d=len(run_de.NAMES), seed=seed).random(rem), lo, hi)
        return np.vstack([np.asarray(rows, dtype=float), lhs])
    return np.asarray(rows, dtype=float)


def simulate_one(task):
    """Top-level worker (picklable under spawn): one (candidate, command, ic) -> (key, rec, J_c, reason)."""
    key, params, command, ic, score_cfg, loco_cfg = task
    try:
        rec, J_c, reason, _ = locomotion.evaluate_one(
            params, command, ic=ic[0], ic_seed=ic[1], score_cfg=score_cfg, loco_cfg=loco_cfg
        )
    except Exception as exc:  # noqa: BLE001
        rec = {"command": command, "ic": ic[0], "ic_seed": int(ic[1]), "status": "exception", "error": repr(exc), "body_ran": False}
        J_c, reason = float(loco_cfg.penalty), f"worker_exception:{type(exc).__name__}"
    return key, rec, J_c, reason


def combine(J_by_command, loco_cfg):
    """{command: [J per IC]} -> candidate J."""
    Jc = {c: score.aggregate(J_by_command[c], loco_cfg.ensemble_aggregate) for c in model.COMMANDS}
    return locomotion.combine_commands(Jc, loco_cfg)


class Runner:
    """Vectorized locomotion DE objective with full CSV + NPZ logging."""

    def __init__(self, out, score_cfg, loco_cfg, workers, generation=0, saved=None, body_fn=None):
        self.out = Path(out)
        self.score_cfg = score_cfg
        self.loco_cfg = loco_cfg
        self.generation = generation
        self.ics = score.default_ics(score_cfg.ensemble_k)
        self.body_fn = body_fn
        # Always use 'spawn' so workers never fork after parent-process DOLFIN/MPI/PETSc initialization on Linux.
        self.pool = None if body_fn is not None else ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context("spawn"))
        self.pop = self.energies = None
        self.reuse = saved
        if saved is not None:
            self.pop, self.energies = saved[0].copy(), saved[1].copy()

        evals_path = self.out / "evals.csv"
        fieldnames = ["generation", "member", *run_de.NAMES, "J_c", "failed", *locomotion.BODY_COLUMNS, *score.ROW_COLUMNS]
        new = not evals_path.exists() or evals_path.stat().st_size == 0
        if not new:
            with open(evals_path, newline="") as rf:
                fieldnames = next(csv.reader(rf))
        self.fh = open(evals_path, "a", newline="")
        self.w = csv.DictWriter(self.fh, fieldnames=fieldnames, extrasaction="ignore")
        if new:
            self.w.writeheader()

    def evaluate(self, X):
        """X (S, 7) log-space -> (J (S,), n_failed_candidates, n_body_runs)."""
        S = len(X)
        Jc = [{c: [None] * len(self.ics) for c in model.COMMANDS} for _ in range(S)]
        failed = np.zeros(S, dtype=bool)
        n_body = 0

        if self.body_fn is not None:
            results = []
            for i in range(S):
                p = run_de.decode(X[i])
                for c in model.COMMANDS:
                    for k, ic in enumerate(self.ics):
                        rec, J_val, reason, _ = locomotion.evaluate_one(
                            p, c, ic=ic[0], ic_seed=ic[1],
                            score_cfg=self.score_cfg, loco_cfg=self.loco_cfg, body_fn=self.body_fn,
                        )
                        results.append(((i, c, k), rec, J_val, reason))
        else:
            tasks = [
                ((i, c, k), run_de.decode(X[i]), c, ic, self.score_cfg, self.loco_cfg)
                for i in range(S)
                for c in model.COMMANDS
                for k, ic in enumerate(self.ics)
            ]
            results = (f.result() for f in as_completed([self.pool.submit(simulate_one, t) for t in tasks]))

        for (i, c, k), rec, J_val, reason in results:
            Jc[i][c][k] = J_val
            failed[i] |= bool(reason)
            n_body += int(bool(rec.get("body_ran")))
            self.w.writerow({
                "generation": self.generation,
                "member": i,
                **dict(zip(run_de.NAMES, np.exp(X[i]).tolist())),
                "J_c": J_val,
                "failed": reason,
                **rec,
            })
            self.fh.flush()

        return np.array([combine(Jc[i], self.loco_cfg) for i in range(S)]), int(failed.sum()), n_body

    def objective(self, xT):
        """SciPy vectorized objective: xT is (7, S); returns J (S,)."""
        X = np.asarray(xT, dtype=float).T
        if self.reuse is not None:
            if X.shape != self.reuse[0].shape or not np.allclose(X, self.reuse[0], rtol=1e-9, atol=1e-12):
                raise RuntimeError("resume: scipy's first population differs from the saved one")
            E, self.reuse = self.reuse[1].copy(), None
            return E
        t0 = time.perf_counter()
        E, nfail, nbody = self.evaluate(X)
        if self.pop is None:
            self.pop, self.energies = X.copy(), E.copy()
        else:
            better = E <= self.energies
            self.pop[better], self.energies[better] = X[better], E[better]
        b = int(np.argmin(self.energies))
        self.pop[[0, b]], self.energies[[0, b]] = self.pop[[b, 0]], self.energies[[b, 0]]
        np.savez(
            self.out / f"gen_{self.generation:04d}.npz",
            population=self.pop,
            energies=self.energies,
            best_x=self.pop[0],
            best_J=self.energies[0],
            generation=self.generation,
        )
        print(
            f"gen {self.generation:4d}  best J {self.energies[0]:.4f}  "
            f"failed {nfail}/{len(X)}  body_runs {nbody}/{len(X) * 2 * len(self.ics)}  "
            f"wall {time.perf_counter() - t0:.1f} s",
            flush=True,
        )
        self.generation += 1
        return E

    def close(self):
        if self.pool is not None:
            self.pool.shutdown()
        self.fh.close()


def build_parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--resume", action="store_true", help="continue the run in --out")
    ap.add_argument("--config", default=str(DEFAULT_CONFIG), help="combined ScoreConfig+LocomotionConfig JSON")
    ap.add_argument("--box", type=float, default=10.0, help="box half-width factor: default/box .. default*box (> 1)")
    ap.add_argument("--pop", type=int, default=20, help="population size (>= 5)")
    ap.add_argument("--maxiter", type=int, default=20, help="generations after the initial population")
    ap.add_argument("--tol", type=float, default=0.0, help="scipy convergence tolerance (0 disables early stopping)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--workers", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 0)) or os.cpu_count())
    ap.add_argument("--strategy", default="rand1bin")
    ap.add_argument("--mutation", type=run_de.parse_mutation, default=(0.5, 1.0),
                    help="DE mutation factor: float in [0, 2) or 'lo,hi' for dithering (default 0.5,1.0)")
    ap.add_argument("--recombination", type=float, default=0.7)
    ap.add_argument("--seed-point", action="append", default=[], dest="seed_points",
                    help="repeatable 'gen_XXXX.npz[:rank]' point injected into initial population")
    return ap


def main(argv=None, body_fn=None):
    a = build_parser().parse_args(argv)
    if a.workers < 1:
        sys.exit("error: --workers must be >= 1")
    if body_fn is None:
        check_simple_worm()

    out = Path(a.out)
    if a.resume:
        if not (out / "run.json").is_file():
            sys.exit(f"error: {out}/run.json not found; nothing to resume")
        prev = json.loads((out / "run.json").read_text())
        files = sorted(out.glob("gen_*.npz"))
        if not files:
            sys.exit(f"error: no gen_*.npz in {out}; nothing to resume")
        score_cfg = config_from_dict(prev["config"])
        loco_cfg = locomotion.locomotion_config_from_dict(prev["locomotion"], score_cfg=score_cfg)
        pop_n = prev["args"]["pop"]
        base_seed = prev["args"]["seed"]
        box = float(prev["args"].get("box", 10.0))
        seed_points = prev.get("seed_points", [])
        z = np.load(files[-1])
        gen, init, saved = int(z["generation"]), z["population"], (z["population"], z["energies"])
        info = f"run_resume_{len(list(out.glob('run_resume_*.json'))) + 1}.json"
        start, seed = gen + 1, base_seed + gen
    else:
        if out.exists():
            sys.exit(f"error: {out} already exists; refusing to overwrite (use --resume to continue it)")
        if not a.box > 1:
            sys.exit("error: --box must be > 1")
        if a.pop < 5:
            sys.exit("error: --pop must be >= 5 for rand1bin")
        score_cfg, loco_cfg = locomotion.load_configs(a.config)
        pop_n, seed, start, saved, info, box = a.pop, a.seed, 0, None, "run.json", a.box
        seed_points = list(a.seed_points)
        init = initial_population(pop_n, seed, box=box, seed_points=seed_points)
        out.mkdir(parents=True)

    lo, hi = run_de.log_bounds(box)
    (out / info).write_text(json.dumps({
        "args": {**vars(a), "pop": pop_n, "box": box, "seed": a.seed if not a.resume else base_seed},
        "first_generation_label": start,
        "seed_points": seed_points,
        "names": run_de.NAMES,
        "log_lo": lo.tolist(),
        "log_hi": hi.tolist(),
        "lo": np.exp(lo).tolist(),
        "hi": np.exp(hi).tolist(),
        "config": score_cfg.to_dict(),
        "locomotion": loco_cfg.to_dict(),
        "config_hash": score_cfg.hash(),
        "metric_hash": score_cfg.metric_hash(),
        "objective_hash": score_cfg.objective_hash(),
        "locomotion_hash": loco_cfg.hash(),
        "git_commit": score.git_commit(),
        "scipy": scipy.__version__,
        "numpy": np.__version__,
    }, indent=1, sort_keys=True))

    runner = Runner(out, score_cfg, loco_cfg, a.workers, generation=start, saved=saved, body_fn=body_fn)
    try:
        res = differential_evolution(
            runner.objective,
            list(zip(lo, hi)),
            strategy=a.strategy,
            maxiter=a.maxiter,
            tol=a.tol,
            mutation=a.mutation,
            recombination=a.recombination,
            seed=seed,
            polish=False,
            init=init,
            updating="deferred",
            vectorized=True,
        )
    finally:
        runner.close()

    print(f"done: {res.nit} generations, best J {res.fun:.4f}, {res.message}")
    print("best:", dict(zip(run_de.NAMES, np.exp(res.x).tolist())))
    return res


if __name__ == "__main__":
    main()
