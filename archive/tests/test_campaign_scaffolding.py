"""Scorer scaffolding: config, D-V frequency rule, flags, UI gate, gap weights, ICs, objective failure modes, rerun."""

import csv
import io

import numpy as np
import pytest

import campaign.score as score_module
import network
from campaign import metrics, model
from campaign.config import LEGACY_10_5, ScoreConfig, config_from_json
from campaign.params import INTER_PAIRS, CampaignParams, apply, gap_matrix, proprio_matrices
from campaign.score import (METRIC_COLUMNS, ROW_COLUMNS, command_objective, metrics_equal, objective, rerun, ui_term,
                            score, score_ensemble)

T = np.arange(0.0, 20000.0, 10.0)
F = 0.5
SHORT = ScoreConfig(duration_ms=3000.0, analysis_ms=1500.0)


def pulses(lags, duty, height):
    """Plateau (pulse) waves, segments x time: ``height`` while cos(2 pi (F t - lag)) >= cos(pi duty)."""
    ph = 2 * np.pi * (F * T[None, :] / 1000.0 - np.asarray(lags, dtype=float)[:, None])
    return height * (np.cos(ph) >= np.cos(np.pi * duty))


LAGS = np.linspace(0.0, 0.9, 6)


# ----------------------------------------------------------------------------- config

def test_config_hash_stable_and_sensitive():
    a, b = ScoreConfig(), ScoreConfig()
    assert a.hash() == b.hash() and len(a.hash()) == 12
    assert a.hash() != ScoreConfig(f_min_hz=0.2).hash()
    assert a.hash() != ScoreConfig(pa_bands={"AVB": (1.0, 2.0), "AVA": (-1.43, -0.71)}).hash()
    assert config_from_json(a.to_json()) == a and config_from_json(LEGACY_10_5.to_json()).hash() == LEGACY_10_5.hash()


def test_config_defaults_match_brief():
    c = ScoreConfig()
    assert (c.duration_ms, c.analysis_ms, c.f_min_hz, c.rhythm_pp_mv) == (30000.0, 20000.0, 0.05, 5.0)
    assert (c.ui_gate, c.harmonic_tolerance, c.unwrap_limit) == ("in_band", 0.15, 0.4)
    assert c.pa_bands == {"AVB": (1.24, 1.63), "AVA": (-1.43, -0.71)}
    assert (c.ensemble_k, c.ensemble_aggregate, c.fast) == (1, "mean", False)
    with pytest.raises(ValueError):
        ScoreConfig(ui_gate="sometimes")


# ----------------------------------------------------------------------------- synthetic waves

def test_antiphase_plateau_waves_have_no_harmonic_flag():
    m = metrics.wave_metrics(T, pulses(LAGS, 0.5, 10.0), pulses(LAGS + 0.5, 0.5, 10.0))
    assert not m["harmonic_flag"]
    assert m["frequency_hz"] == pytest.approx(F, abs=1e-3) and m["side_frequency_hz"] == pytest.approx(F, abs=1e-3)
    assert m["dv_fundamental_pp_mv"] > 5.0
    assert not m["too_few_cycles"]


def test_inplace_unequal_plateaus_flag_harmonic():
    # equal fundamentals (H sin(pi duty) equal) cancel in D-V; the second harmonic of the narrow pulse remains
    d = pulses(LAGS, 0.5, 10.0)
    v = pulses(LAGS, 0.25, 10.0 / np.sin(np.pi / 4))
    m = metrics.wave_metrics(T, d, v)
    assert m["side_frequency_hz"] == pytest.approx(F, abs=1e-3)
    assert m["frequency_hz"] == pytest.approx(2 * F, abs=0.01)
    assert m["harmonic_flag"]
    # the old dorsal rule would not have noticed
    legacy = metrics.wave_metrics(T, d, v, config=LEGACY_10_5)
    assert legacy["frequency_hz"] == pytest.approx(F, abs=1e-3)


def test_too_few_cycles_flag():
    t = np.arange(0.0, 3000.0, 10.0)
    x = 10 * np.cos(2 * np.pi * 0.5 * t / 1000.0)
    m = metrics.wave_metrics(t, np.tile(x, (6, 1)), np.tile(-x, (6, 1)))
    assert m["frequency_hz"] == pytest.approx(0.5, abs=0.05) and m["too_few_cycles"]


def sine_wave(pa):
    lags = np.linspace(0.0, pa, 6)[:, None]
    ph = 2 * np.pi * (F * T[None, :] / 1000.0 - lags)
    return -60 + 10 * np.cos(ph), -60 + 10 * np.cos(ph - np.pi)


def test_ui_gate_in_band_and_alternatives():
    """Metrics store the raw UI; the gate acts in the objective (``ui_term``) from P/A and the command's band."""
    d, v = sine_wave(0.3)  # P/A 0.3 is outside the AVB band [1.24, 1.63]
    m = metrics.wave_metrics(T, d, v, command="AVB")
    assert np.isfinite(m["ui_raw"]) and m["pa_cycles"] == pytest.approx(0.3, abs=0.01) and "ui_gated_out" not in m
    rec = {"pa_cycles": m["pa_cycles"], "ui_raw": 0.3}
    assert ui_term(rec, "AVB", ScoreConfig()) == 0.0  # in_band: no term outside the band
    assert ui_term({"pa_cycles": 1.4, "ui_raw": 0.3}, "AVB", ScoreConfig()) == pytest.approx(0.3)
    assert ui_term({"pa_cycles": 1.4, "ui_raw": 0.3}, "AVA", ScoreConfig()) == 0.0  # same wave is out of the AVA band
    assert ui_term(rec, "AVB", ScoreConfig(ui_gate="always")) == pytest.approx(0.3)
    assert ui_term(rec, "AVB", ScoreConfig(ui_gate="abs_pa_floor", ui_pa_floor=0.5)) == 0.0
    assert ui_term(rec, "AVB", ScoreConfig(ui_gate="abs_pa_floor", ui_pa_floor=0.2)) == pytest.approx(0.3)


# ----------------------------------------------------------------------------- inter-segment weights

def test_gap_weights_default_is_raw_matrix_and_generalizes():
    scale, eff = gap_matrix(CampaignParams())
    assert scale == 0.03 and np.array_equal(eff, network.GJ_CONN)
    assert np.array_equal(gap_matrix(CampaignParams(gap_weights={"0-9": 1.0}))[1], network.GJ_CONN)
    # named weight and per-pair key are the same knob
    a = gap_matrix(CampaignParams(w_ASVA_1=0.5))[1]
    b = gap_matrix(CampaignParams(gap_weights={"0-9": 0.5}))[1]
    assert np.array_equal(a, b)
    # every inter-segment pair type is addressable; changing one edge changes exactly 2 entries x 5 boundaries
    for ia, ib in INTER_PAIRS:
        eff = gap_matrix(CampaignParams(gap_weights={f"{ia}-{ib}": 0.0}))[1]
        assert np.count_nonzero(eff != network.GJ_CONN) == 10
    # boundary-specific key
    eff = gap_matrix(CampaignParams(gap_weights={"2:4-4": 0.0}))[1]
    assert np.count_nonzero(eff != network.GJ_CONN) == 2 and eff[2 * 17 + 4, 3 * 17 + 4] == 0.0
    # every pair in the connectivity file is covered
    seg = np.arange(network.N_CELLS) // 17
    found = {(i % 17, j % 17) for i in range(102) for j in range(102)
             if network.GJ_CONN[i, j] and seg[j] == seg[i] + 1}
    assert found == set(INTER_PAIRS)


def test_gap_weights_validation_and_roundtrip():
    assert CampaignParams(gap_weights={"9-9": 1.0}).problems()
    assert CampaignParams(gap_weights={"7:0-9": 1.0}).problems()
    assert CampaignParams(gap_weights={"0-9": -1.0}).problems()
    p = CampaignParams(gap_weights={"1:3-3": 0.25, "0-9": 2.0})
    assert not p.problems()
    assert score_module.row_to_params({f"p_{k}": v for k, v in p.to_dict().items()}) == p


# ----------------------------------------------------------------------------- proprioception off

def test_zero_gain_proprioception_adds_no_kappa_states():
    for p, cmd in [(CampaignParams(), "AVB"), (CampaignParams(g_B=0.0, g_A=0.0, tau_b=50.0), "AVA"),
                   (CampaignParams(g_B=0.2, gating=True), "AVA")]:  # gated B under AVA: effective gains 0
        setup = apply(p, cmd)
        assert setup.proprio_matrix is None and proprio_matrices(p, cmd) == (None, None)
        assert model.initial_state(setup).size == 2 * network.N_CELLS
    assert apply(CampaignParams(g_B=0.2, gating=True), "AVB").proprio_matrix is not None


# ----------------------------------------------------------------------------- initial conditions

def test_ic_reproducible_from_id_and_seed():
    s = apply(CampaignParams(), "AVB")
    for ic in ("rest", "rand", "perturb"):
        assert np.array_equal(model.initial_state(s, ic, 3), model.initial_state(s, ic, 3))
    assert not np.array_equal(model.initial_state(s, "rand", 1), model.initial_state(s, "rand", 2))
    assert np.array_equal(model.initial_state(s, "rand", 7), model.initial_state(s, "rand7"))  # legacy spelling
    d = model.initial_state(s, "perturb", 1) - model.initial_state(s, "rest")
    assert 0 < np.abs(d[: network.N_CELLS]).max() <= 1e-6 and not d[network.N_CELLS:].any()
    with pytest.raises(ValueError):
        model.initial_state(s, "banana")


# ----------------------------------------------------------------------------- objective failure modes

def good(command):
    return {"status": "ok", "classification": "rhythm", "pa_cycles": 1.4 if command == "AVB" else -1.0,
            "mean_abs_dv_phase_dev": 0.05, "frequency_hz": 0.4, "linearity_r2": 0.99, "ui": 0.1,
            "unwrap_flag": False, "harmonic_flag": False, "too_few_cycles": False, "alternation_flag": False, "ui_gated_out": False,
            "ic": "rest", "ic_seed": 0}


@pytest.fixture
def fake(monkeypatch):
    """Patch ``score`` so each command returns good(command) updated by ``fake.mods[command]``."""
    state = {"AVA": {}, "AVB": {}}

    def fake_score(params, command, ic="rest", ic_seed=0, config=None, embed_config=True):
        return {**good(command), **state[command], "ic": ic, "ic_seed": ic_seed}

    monkeypatch.setattr(score_module, "score", fake_score)
    return state


def test_objective_good_records_are_finite_and_small(fake):
    J, d = objective(CampaignParams())
    assert np.isfinite(J) and J < 5 and d["AVA"]["failed"] == "" and d["AVB"]["failed"] == ""


@pytest.mark.parametrize("mods,reason", [
    ({"status": "solver_failure"}, "solver_failure"),
    ({"status": "exception"}, "exception"),
    ({"classification": "latched"}, "no_rhythm:latched"),
    ({"classification": "silent"}, "no_rhythm:silent"),
    ({"unwrap_flag": True}, "unwrap_flag"),
    ({"harmonic_flag": True}, "harmonic_flag"),
    ({"linearity_r2": np.nan}, "undefined:linearity"),
    ({"pa_cycles": np.nan}, "undefined:pa"),
    ({"mean_abs_dv_phase_dev": None}, "undefined:dv_phase"),
    ({"ui": np.nan, "ui_gated_out": False}, "undefined:ui"),
    ({"frequency_hz": np.nan}, "undefined:freq"),
])
def test_objective_failure_modes_give_finite_penalty(fake, mods, reason):
    fake["AVB"].update(mods)
    J, d = objective(CampaignParams())
    assert np.isfinite(J) and J >= ScoreConfig().penalty
    assert d["AVB"]["failed"].startswith(reason) and d["AVA"]["failed"] == ""
    assert d["AVB"]["J"] == ScoreConfig().penalty


def test_objective_ui_gated_out_is_not_a_failure_and_has_no_term(fake):
    fake["AVB"].update({"ui": np.nan, "ui_gated_out": True, "pa_cycles": 0.3})
    J, d = objective(CampaignParams())
    assert d["AVB"]["failed"] == "" and d["AVB"]["terms"]["ui"] == 0.0
    assert np.isfinite(J) and J < ScoreConfig().penalty


def test_objective_never_raises_on_garbage_records(monkeypatch):
    monkeypatch.setattr(score_module, "score", lambda *a, **k: {"status": "ok", "classification": "rhythm",
                                                                 "pa_cycles": "oops"})
    J, d = objective(CampaignParams())
    assert np.isfinite(J) and J >= ScoreConfig().penalty
    monkeypatch.setattr(score_module, "score", lambda *a, **k: 1 / 0)
    J, d = objective(CampaignParams())
    assert J == 2 * ScoreConfig().penalty


def test_command_objective_respects_config_weights_and_bands():
    rec = good("AVB")
    base, _, _ = command_objective(rec, "AVB", ScoreConfig())
    shifted, _, _ = command_objective(rec, "AVB", ScoreConfig(pa_bands={"AVB": (1.6, 1.9), "AVA": (-1.43, -0.71)}))
    assert shifted == pytest.approx(base + 0.2 - 0.5)  # band moved: pa term +0.2, UI (0.1 x 5) gated out
    zero, _, _ = command_objective(rec, "AVB", ScoreConfig(weights=(0, 0, 0, 0, 0)))
    assert zero == 0.0


# ----------------------------------------------------------------------------- ensemble

def test_ensemble_k_and_aggregate(monkeypatch):
    values = {("rest", 0): 0.4, ("rand", 1): 0.8, ("rand", 2): 1.2}

    def fake_score(params, command, ic="rest", ic_seed=0, config=None, embed_config=True):
        r = good(command)
        r.update(ic=ic, ic_seed=ic_seed, mean_abs_dv_phase_dev=values[(ic, ic_seed)])
        r.update({k: np.nan for k in score_module.FLOAT_METRICS if k not in r})
        r.update({f"p_{f}": 0 for f in ()})
        return r

    monkeypatch.setattr(score_module, "score", fake_score)
    monkeypatch.setattr(score_module, "PARAM_COLUMNS", ())
    one = objective(CampaignParams())[0]
    mean3 = objective(CampaignParams(), ScoreConfig(ensemble_k=3))[0]
    worst3 = objective(CampaignParams(), ScoreConfig(ensemble_k=3, ensemble_aggregate="worst"))[0]
    assert mean3 - one == pytest.approx(2 * 0.4)  # dv term 0.8 vs 0.4 in each command
    assert worst3 - one == pytest.approx(2 * (1.2 - 0.4))
    rows, summ = score_ensemble(CampaignParams(), "AVB", [("rest", 0), ("rand", 1), ("rand", 2)], ScoreConfig())
    assert len(rows) == 3 and summ["n_ic"] == 3 and summ["ic_worst"] == "rand:2"
    assert summ["mean_abs_dv_phase_dev_mean"] == pytest.approx(0.8)
    assert summ["mean_abs_dv_phase_dev_worst"] == pytest.approx(1.2)
    assert summ["mean_abs_dv_phase_dev_sd"] == pytest.approx(np.std([0.4, 0.8, 1.2]))
    assert summ["mean_abs_dv_phase_dev_range"] == pytest.approx(0.8)


# ----------------------------------------------------------------------------- rows and rerun

def test_row_is_flat_scalars_with_fixed_columns_and_rerun_is_exact():
    p = CampaignParams(g_B=0.1, gap_weights={"0-9": 0.7})
    row = score(p, "AVB", ic="perturb", ic_seed=4, config=SHORT)
    assert row["status"] == "ok"
    assert set(ROW_COLUMNS) <= set(row) <= set(ROW_COLUMNS) | {"config_json"}
    assert all(v is None or isinstance(v, (bool, int, float, str)) for v in row.values())
    assert row["metric_hash"] == SHORT.metric_hash() and row["objective_hash"] == SHORT.objective_hash() and row["blas_threads"] == 1 and row["ic_seed"] == 4
    new, traces = rerun(row)
    assert traces is None and metrics_equal(row, new)
    # through a CSV round trip (all strings)
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=list(row))
    w.writeheader()
    w.writerow(row)
    back = next(csv.DictReader(io.StringIO(buf.getvalue())))
    new, traces = rerun(back, save_traces=True)
    assert metrics_equal(row, new) and metrics_equal(back, new)
    assert traces["t"][-1] == 3000.0 and traces["y"].shape[0] == 2 * network.N_CELLS + 6
    # a row without the embedded config needs it passed, and a wrong one is rejected
    lean = score(p, "AVB", config=SHORT, embed_config=False)
    assert "config_json" not in lean
    with pytest.raises(ValueError):
        rerun(lean)
    with pytest.raises(ValueError):
        rerun(lean, config=ScoreConfig())  # different metric settings
    assert metrics_equal(lean, rerun(lean, config=SHORT)[0])


def test_failed_rows_keep_the_column_set():
    row = score(CampaignParams(G_syne=-1.0), "AVB", config=SHORT)
    assert row["status"] == "invalid_params" and set(ROW_COLUMNS) <= set(row)
    assert set(METRIC_COLUMNS) <= set(row)
