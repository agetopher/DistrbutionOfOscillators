"""run_de.py: parameter mapping and equivalence of the runner's J with score.objective (short runs)."""

import dataclasses
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import run_de  # noqa: E402
import model  # noqa: E402
import score  # noqa: E402
from metrics import ScoreConfig  # noqa: E402

SHORT = ScoreConfig(duration_ms=6000.0, analysis_ms=4000.0, ensemble_k=3)


def test_mapping_and_bounds():
    p0 = run_de.decode(run_de.default_x())
    assert p0.G_gap_intra == p0.G_gap_inter
    for f in dataclasses.fields(model.Params):
        a, b = getattr(p0, f.name), getattr(model.Params(), f.name)
        assert (np.isclose(a, b, rtol=1e-12) if isinstance(b, float) else a == b), f.name
    x = run_de.default_x().copy()
    x[run_de.NAMES.index("G_gap")] = np.log(0.1)
    p = run_de.decode(x)
    assert p.G_gap_intra == p.G_gap_inter == np.exp(np.log(0.1))
    lo, hi = run_de.log_bounds()
    c = run_de.default_x()
    k = run_de.NAMES.index("g_w")
    keep = np.arange(len(c)) != k
    assert np.allclose((lo + hi)[keep] / 2, c[keep], rtol=0, atol=1e-12)
    assert np.isclose(np.exp(lo[k]), 1.0) and np.exp(lo[k]) > model.Params().g_w / 4 and c[k] < hi[k]
    assert np.allclose(np.exp(hi[keep] - c[keep]), 4) and np.allclose(np.exp(c[keep] - lo[keep]), 4)
    pop = run_de.initial_population(6, seed=3)
    assert pop.shape == (6, 7) and np.all(pop >= lo) and np.all(pop <= hi)
    assert np.array_equal(pop[0], run_de.default_x()) and np.array_equal(pop, run_de.initial_population(6, seed=3))


def test_runner_equals_objective(tmp_path):
    other = run_de.default_x() + np.array([0.3, -0.2, 0.4, 0.1, -0.1, -0.3, 0.2])
    X = np.vstack([run_de.default_x(), other])
    r = run_de.Runner(tmp_path, SHORT, workers=2)
    J, nfail = r.evaluate(X)
    r.pool.shutdown()
    r.fh.close()
    for j, x in zip(J, X):
        assert j == score.objective(run_de.decode(x), SHORT)[0]
    assert len((tmp_path / "evals.csv").read_text().splitlines()) == 1 + 2 * 2 * 3


def test_gen_file_matches_scipy_population(tmp_path):
    cfg = tmp_path / "cfg.json"
    cfg.write_text('{"duration_ms":3000,"analysis_ms":2000,"ensemble_k":3}')
    res = run_de.main(["--out", str(tmp_path / "run"), "--config", str(cfg), "--pop", "5", "--maxiter", "2", "--workers", "4", "--seed", "1"])
    z = np.load(tmp_path / "run" / "gen_0002.npz")
    assert np.allclose(z["population"], res.population, rtol=0, atol=1e-9)
    assert np.array_equal(z["energies"], res.population_energies)
    assert z["best_J"] == res.fun


def test_resume_preserves_legacy_evals_header(tmp_path):
    import csv

    legacy_cols = [c for c in ["generation", "member", *run_de.NAMES, "J_c", "failed", *score.ROW_COLUMNS]
                   if c not in ("phase_drift_cycles", "amp_drift_frac", "drift_flag")]
    assert len(legacy_cols) == len(score.ROW_COLUMNS) + 11 - 3
    evals = tmp_path / "evals.csv"
    with open(evals, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=legacy_cols)
        w.writeheader()
        w.writerow({c: "legacy" if c == "classification" else "0" for c in legacy_cols})

    cfg = ScoreConfig(duration_ms=3000.0, analysis_ms=2000.0, ensemble_k=1)
    r = run_de.Runner(tmp_path, cfg, workers=1, generation=1)
    r.evaluate(run_de.default_x()[None, :])
    r.pool.shutdown()
    r.fh.close()

    with open(evals, newline="") as fh:
        raw_rows = list(csv.reader(fh))
    assert raw_rows[0] == legacy_cols and all(len(row) == len(legacy_cols) for row in raw_rows)
    dicts = list(csv.DictReader(open(evals)))
    assert len(dicts) == 3 and dicts[0]["classification"] == "legacy"
    for row in dicts[1:]:
        assert row["classification"] in ("rhythm", "latched", "silent")
        assert row["unwrap_flag"] in ("True", "False")
        assert row["status"] == "ok"


def test_parse_mutation_and_dithering_run(tmp_path):
    import argparse
    import json
    import pytest

    assert run_de.parse_mutation("0.5") == 0.5
    assert run_de.parse_mutation("0.5,1.0") == (0.5, 1.0)
    assert run_de.parse_mutation(" 0.4 , 1.2 ") == (0.4, 1.2)
    for bad in ("-0.1", "2.0", "1.0,0.5", "0.5,0.5", "0.5,2.5", "0.1,0.2,0.3"):
        with pytest.raises(argparse.ArgumentTypeError):
            run_de.parse_mutation(bad)

    cfg = tmp_path / "cfg.json"
    cfg.write_text('{"duration_ms":3000,"analysis_ms":2000,"ensemble_k":1}')
    out = tmp_path / "dither"
    res = run_de.main(["--out", str(out), "--config", str(cfg), "--box", "15", "--pop", "5", "--maxiter", "1",
                       "--mutation", "0.5,1.0", "--workers", "2", "--seed", "0"])
    meta = json.loads((out / "run.json").read_text())
    assert meta["args"]["mutation"] == [0.5, 1.0]
    assert meta["args"]["box"] == 15.0
    assert np.isfinite(res.fun)
