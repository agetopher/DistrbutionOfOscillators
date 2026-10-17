"""Metrics on synthetic travelling waves, ScoreConfig hashes, the objective and the scorer (short simulations only)."""

from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace

import numpy as np
import pytest

import metrics
import model
import score
from metrics import ScoreConfig
from model import Params

T = np.arange(0.0, 15000.0, 10.0)  # 15 s at 10 ms
F = 0.5  # Hz
SHORT = ScoreConfig(duration_ms=3000.0, analysis_ms=1500.0)


def wave(lags_cycles, amp=10.0, dv_phase=0.5, offset=-60.0):
    """Whole-network voltages (cells x time): dorsal/ventral muscles of segment s lag segment 0 by lags_cycles[s]."""
    ph = 2 * np.pi * (F * T[None, :] / 1000.0 - np.asarray(lags_cycles, dtype=float)[:, None])
    V = np.full((model.N, T.size), -50.0)
    for s in range(model.N_SEG):
        V[(model.CLASSES == 8) & (model.SEGMENT == s)] = offset + amp * np.cos(ph[s])
        V[(model.CLASSES == 9) & (model.SEGMENT == s)] = offset + amp * np.cos(ph[s] - 2 * np.pi * dv_phase)
    return V


def test_known_pa_recovered():
    for pa in (1.40, -0.9, 0.2):
        m = metrics.run_metrics(T, wave(np.linspace(0.0, pa, 6)))
        assert abs(m["pa_cycles"] - pa) < 0.01 and abs(m["frequency_hz"] - F) < 1e-3
        assert m["linearity_r2"] > 0.999 and m["ui"] < 1e-3 and not m["unwrap_flag"]
        assert m["mean_abs_dv_phase_dev"] < 1e-3 and m["classification"] == "rhythm" and not m["alternation_flag"]


def test_summed_dv_amplitude():
    m = metrics.run_metrics(T, wave(np.linspace(0, 1.0, 6), dv_phase=0.3))
    # 3 muscles per side are summed: D-V fundamental p-p = 3 * 2 * 10 * 2 sin(pi 0.3)
    assert m["dv_fundamental_pp_mv"] == pytest.approx(3 * 2 * 10 * 2 * np.sin(np.pi * 0.3), rel=0.02)
    assert m["mean_abs_dv_phase_dev"] == pytest.approx(0.2, abs=1e-3)
    assert m["cycle_cv"] < 0.01 and m["n_cycles"] in (7, 8)


def test_ui_and_unwrap():
    steps = np.array([0.1, 0.3, 0.2, 0.3, 0.1])
    m = metrics.run_metrics(T, wave(np.concatenate([[0.0], np.cumsum(steps)])))
    assert abs(m["pa_cycles"] - 1.0) < 0.01 and m["ui"] == pytest.approx(np.std(steps / steps.sum()), abs=2e-3)
    assert metrics.undulatory_index([0.28] * 5) == pytest.approx(0.0, abs=1e-12) and np.isnan(metrics.undulatory_index([0.0] * 5))
    assert metrics.run_metrics(T, wave(np.array([0.0, 0.1, 0.2, 0.65, 0.75, 0.85])))["unwrap_flag"]  # step 0.45
    assert not metrics.run_metrics(T, wave(np.array([0.0, 0.1, 0.2, 0.55, 0.65, 0.75])))["unwrap_flag"]  # largest 0.35


def test_flat_and_inphase_outputs():
    m = metrics.run_metrics(T, np.full((model.N, T.size), -70.0))
    assert np.isnan(m["frequency_hz"]) and np.isnan(m["pa_cycles"]) and m["dv_fundamental_pp_mv"] == 0.0 and m["classification"] == "silent"
    m = metrics.run_metrics(T, wave(np.linspace(0, 0.5, 6), dv_phase=0.0))  # sides in phase: D-V cancels
    assert m["classification"] != "rhythm"
    latched = np.full((model.N, T.size), -70.0)
    latched[0] = -40.0
    assert metrics.run_metrics(T, latched)["classification"] == "latched"


def test_config_hashes():
    c = ScoreConfig()
    assert c.metric_hash() == ScoreConfig(duration_ms=30000, analysis_ms=20000).metric_hash()
    assert replace(c, weights=(2, 1, 0.5, 0.5, 5)).metric_hash() == c.metric_hash()
    assert replace(c, weights=(2, 1, 0.5, 0.5, 5)).objective_hash() != c.objective_hash()
    assert replace(c, analysis_ms=15000).metric_hash() != c.metric_hash() and replace(c, analysis_ms=15000).objective_hash() == c.objective_hash()
    assert metrics.config_from_dict(c.to_dict()) == c
    with pytest.raises(ValueError):
        ScoreConfig(penalty=1.0)  # below the largest valid J_c
    with pytest.raises(ValueError):
        ScoreConfig(ui_gate="sometimes")
    assert (c.rhythm_pp_mv, c.f_min_hz, c.min_cycles, c.alternation_threshold, c.unwrap_limit) == (15.0, 0.05, 2.0, 0.25, 0.4)


def test_band_distance_and_ui_gate():
    assert metrics.band_distance(1.3, (1.24, 1.63)) == 0.0 and metrics.band_distance(0.24, (1.24, 1.63)) == pytest.approx(1.0)
    rec = {"pa_cycles": -0.2, "ui_raw": 0.1}
    cfg = ScoreConfig()
    assert score.ui_term(rec, "AVB", cfg) == 0.0 and score.ui_term(rec, "AVB", replace(cfg, ui_gate="always")) == 0.1
    assert score.ui_term(rec, "AVB", replace(cfg, ui_gate="max_outside")) == cfg.ui_cap
    assert score.ui_term({"pa_cycles": 1.3, "ui_raw": 0.9}, "AVB", cfg) == cfg.ui_cap


def test_command_objective_on_synthetic_rows():
    row = dict(status="ok", classification="rhythm", pa_cycles=1.0, frequency_hz=0.5, mean_abs_dv_phase_dev=0.1, linearity_r2=0.9,
               ui_raw=0.2, too_few_cycles=False, alternation_flag=False, harmonic_flag=False, unwrap_flag=False)
    J, reason, terms = score.command_objective(row, "AVB")
    assert reason == "" and J == pytest.approx(0.24 + 0.1 + 0.0 + 0.05)  # pa dist 0.24, dv 0.1, freq in band, 1-r2 0.1 * 0.5; ui gated out
    assert score.command_objective({**row, "unwrap_flag": "True"}, "AVB")[:2] == (1000.0, "unwrap_flag")
    assert score.command_objective({**row, "classification": "silent"}, "AVB")[1] == "no_rhythm:silent"
    assert score.command_objective({**row, "pa_cycles": np.nan}, "AVB")[1].startswith("undefined")


def test_invalid_parameters_give_penalized_record_not_exception():
    rec = score.score(Params(G_syne=-0.1), "AVB", config=SHORT)
    assert rec["status"] == "invalid_params" and "G_syne" in rec["error"]
    J, details = score.objective(Params(G_syne=-0.1), config=SHORT)
    assert J == 2 * SHORT.penalty and details["AVA"]["failed"] == "invalid_params"
    assert score.score(Params(), "FWD", config=SHORT)["status"] == "invalid_params"
    assert score.score(Params(), "AVB", ic="banana", config=SHORT)["status"] == "exception"


def test_score_columns_deterministic_and_rerun():
    p = Params(g_B=0.1)
    a, b = score.score(p, "AVB", config=SHORT), score.score(p, "AVB", config=SHORT)
    assert a["status"] == "ok" and score.metrics_equal(a, b)
    assert set(score.ROW_COLUMNS) <= set(a) and a["p_g_B"] == 0.1 and a["metric_hash"] == SHORT.metric_hash()
    new, traces = score.rerun(a, save_traces=True)
    assert score.metrics_equal(a, new) and traces["y"].shape[0] == 2 * model.N + model.N_SEG
    with pytest.raises(ValueError):
        score.rerun(a, config=replace(SHORT, analysis_ms=1000.0))


def test_old_rows_and_keys_are_refused():
    a = score.score(Params(), "AVB", config=SHORT)
    old = {k: v for k, v in a.items() if k != "metric_hash"}
    with pytest.raises(ValueError, match="predates the core rewrite"):
        score.rerun(old, config=SHORT)
    with pytest.raises(ValueError, match="predates the core rewrite"):
        score.rerun({**a, "metric_hash": "000000000000"}, config=SHORT)
    for key in ("fast", "frequency_rule"):
        with pytest.raises(ValueError, match=key):
            metrics.config_from_dict({**SHORT.to_dict(), key: 1})
    no_ui = {k: v for k, v in a.items() if k != "ui_raw"}
    with pytest.raises(ValueError, match="ui_raw"):
        score.command_objective(no_ui, "AVB", SHORT)


def test_blas_threads_recorded_inside_limit():
    assert score.score(Params(), "AVB", config=SHORT)["blas_threads"] == 1


def _objective(p):
    return score.objective(p, config=SHORT)


def test_objective_process_pool_equals_serial():
    ps = [Params(), Params(G_gap_inter=0.045, tau_w=600.0)]
    serial = [_objective(p) for p in ps]
    with ProcessPoolExecutor(max_workers=2) as ex:
        pooled = list(ex.map(_objective, ps))
    assert [J for J, _ in pooled] == [J for J, _ in serial] and all(np.isfinite(J) for J, _ in serial)
