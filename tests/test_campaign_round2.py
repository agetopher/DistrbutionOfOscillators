"""Round two: drift guard, alternation loss, flag coercion, environment, config validation/hashes, UI options."""

import csv
import io
import warnings

import numpy as np
import pytest

import network
from campaign import metrics
from campaign.config import ScoreConfig
from campaign.params import CampaignParams, parse_gap_weights
from campaign.score import (ENV_COLUMNS, as_flag, command_objective, command_terms, failure_reason, metrics_equal,
                            rerun, score, ui_term)

T = np.arange(0.0, 20000.0, 10.0)
CFG = ScoreConfig()


def sines(freq, amps_d, amps_v, lags_d=None, lags_v=None, offset=-60.0):
    n = len(amps_d)
    ld = np.zeros(n) if lags_d is None else np.asarray(lags_d)
    lv = np.zeros(n) if lags_v is None else np.asarray(lags_v)
    ph = lambda l: 2 * np.pi * (freq * T[None, :] / 1000.0 - l[:, None])  # noqa: E731
    return (offset + np.asarray(amps_d)[:, None] * np.cos(ph(ld)), offset + np.asarray(amps_v)[:, None] * np.cos(ph(lv)))


def antiphase(freq=0.8, amp=10.0, n=6):
    lags = np.linspace(0, 0.9, n)
    return sines(freq, [amp] * n, [amp] * n, lags, lags + 0.5)


# ----------------------------------------------------------------------------- A1 drift guard

def full_voltage(dorsal6, ventral6):
    """Whole-network voltages (102 x time): neurons quiet at -70 mV, muscles from the per-segment traces."""
    v = np.full((network.N_CELLS, T.size), -70.0)
    seg = np.arange(network.N_CELLS) // 17
    for s in range(6):
        v[(network.classes == 8) & (seg == s)] = dorsal6[s]
        v[(network.classes == 9) & (seg == s)] = ventral6[s]
    return v


def test_pure_exponential_relaxation_is_not_rhythm():
    decay = -60.0 + 30.0 * np.exp(-T / 4000.0)
    d, v = np.tile(decay, (6, 1)), np.full((6, T.size), -60.0)
    m = metrics.run_metrics(T, full_voltage(d, v), config=CFG, command="AVB")
    assert m["classification"] != "rhythm"
    assert m["too_few_cycles"] or not np.isfinite(m["frequency_hz"])
    # the old behaviour (no detrend, no cycle guard) labels it rhythm at the lowest frequency
    old = metrics.run_metrics(T, full_voltage(d, v), config=CFG.replace(detrend="none", min_cycles=0.0), command="AVB")
    assert old["classification"] == "rhythm" and old["frequency_hz"] < 0.1


def test_rhythm_on_large_drift_keeps_its_frequency():
    d, v = antiphase(0.8)
    drift = np.linspace(0.0, 25.0, T.size)[None, :]
    m = metrics.wave_metrics(T, d + drift, v - drift, config=CFG)
    assert m["frequency_hz"] == pytest.approx(0.8, abs=0.01) and not m["too_few_cycles"]
    full = metrics.run_metrics(T, full_voltage(d + drift, v - drift), config=CFG, command="AVB")
    assert full["classification"] == "rhythm"
    nodrift = metrics.wave_metrics(T, d, v, config=CFG)
    assert m["pa_cycles"] == pytest.approx(nodrift["pa_cycles"], abs=0.02)


def test_min_cycles_is_configurable():
    d, v = antiphase(0.08)  # 1.6 cycles in 20 s
    assert metrics.wave_metrics(T, d, v, config=CFG)["too_few_cycles"]
    assert not metrics.wave_metrics(T, d, v, config=CFG.replace(min_cycles=1.0))["too_few_cycles"]


# ----------------------------------------------------------------------------- A2 alternation

def two_sided(inphase_segments, amp_v=6.0):
    n = 6
    ad, av = [10.0] * n, [10.0] * n
    lv = np.full(n, 0.5)
    for s in inphase_segments:
        av[s], lv[s] = amp_v, 0.0
    return sines(0.8, ad, av, None, lv)


def test_inphase_lock_with_unequal_heights_is_flagged():
    d, v = two_sided(range(6))
    m = metrics.wave_metrics(T, d, v, config=CFG)
    assert m["alternation_flag"] and m["alternation_lost_fraction"] == 1.0
    assert m["dv_fundamental_pp_mv"] > 5.0  # D-V still swings: only the alternation check catches it


@pytest.mark.parametrize("segs,flag", [([2], False), ([0, 1, 2], False), ([0, 1, 2, 3], True), ([1, 2, 3, 4, 5], True)])
def test_alternation_flag_needs_most_segments(segs, flag):
    d, v = two_sided(segs)
    m = metrics.wave_metrics(T, d, v, config=CFG)
    assert m["alternation_flag"] == flag
    assert m["alternation_lost_fraction"] == pytest.approx(len(segs) / 6)


def test_alternation_settings_are_configurable():
    d, v = two_sided([0, 1, 2])
    assert metrics.wave_metrics(T, d, v, config=CFG.replace(alternation_fraction=0.4))["alternation_flag"]
    d, v = two_sided(range(6))
    assert not metrics.wave_metrics(T, d, v, config=CFG.replace(alternation_threshold=0.5))["alternation_flag"]


def test_head_cancelling_exactly_frequency_from_the_body_without_false_harmonic_flag():
    n = 6
    amps = [10.0, 10.0, 10.0, 16.0, 10.0, 10.0]  # segment 3 has the largest D-V swing
    d, v = sines(0.8, amps, amps, None, np.full(n, 0.5))
    d[0], v[0] = d[0], d[0]  # head: dorsal == ventral, D-V exactly zero
    m = metrics.wave_metrics(T, d, v, config=CFG)
    assert m["frequency_segment"] == 3.0
    assert m["frequency_hz"] == pytest.approx(0.8, abs=0.01) and m["side_frequency_hz"] == pytest.approx(0.8, abs=0.01)
    assert not m["harmonic_flag"] and not m["alternation_flag"]  # one lost segment of six


# ----------------------------------------------------------------------------- B flags from files / numpy

def good(command="AVB"):
    return {"status": "ok", "classification": "rhythm", "pa_cycles": 1.4 if command == "AVB" else -1.0,
            "mean_abs_dv_phase_dev": 0.05, "frequency_hz": 0.4, "linearity_r2": 0.99, "ui": 0.1, "ui_raw": 0.1,
            "unwrap_flag": False, "harmonic_flag": False, "too_few_cycles": False, "alternation_flag": False}


def test_flag_coercion_python_numpy_and_strings():
    assert [as_flag(x) for x in (True, np.bool_(True), "True", "true", 1, 1.0, "1")] == [True] * 7
    assert [as_flag(x) for x in (False, np.bool_(False), "False", "", None, 0, np.nan, "0")] == [False] * 8


@pytest.mark.parametrize("flag", ["unwrap_flag", "harmonic_flag", "too_few_cycles", "alternation_flag"])
def test_failure_reasons_survive_every_representation(flag):
    base = command_objective(good(), "AVB", CFG)
    for off in (False, np.bool_(False), "False"):
        assert command_objective({**good(), flag: off}, "AVB", CFG) == base
    for on in (True, np.bool_(True), "True"):
        J, reason, _ = command_objective({**good(), flag: on}, "AVB", CFG)
        assert J == CFG.penalty and reason


def test_csv_round_trip_gives_identical_objective():
    cfg = ScoreConfig(duration_ms=3000.0, analysis_ms=1500.0)
    rows = [score(CampaignParams(), c, config=cfg, embed_config=False) for c in ("AVA", "AVB")]
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
    back = list(csv.DictReader(io.StringIO(buf.getvalue())))
    for r, b in zip(rows, back):
        assert command_objective(r, r["command"], cfg) == command_objective(b, b["command"], cfg)
    pd = pytest.importorskip("pandas")
    df = pd.read_csv(io.StringIO(buf.getvalue()))
    for r, (_, b) in zip(rows, df.iterrows()):
        assert command_objective(r, r["command"], cfg) == command_objective(b.to_dict(), r["command"], cfg)


# ----------------------------------------------------------------------------- B environment, config, hashes

def test_rows_record_environment_and_rerun_warns_on_commit_change():
    cfg = ScoreConfig(duration_ms=3000.0, analysis_ms=1500.0)
    row = score(CampaignParams(), "AVB", config=cfg)
    for c in ENV_COLUMNS:
        assert isinstance(row[c], str) and row[c]
    assert row["numpy_version"] == np.__version__
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        rerun(row)  # same commit: no warning
    with pytest.warns(UserWarning, match="deadbeef"):
        rerun({**row, "git_commit": "deadbeef"})


@pytest.mark.parametrize("kw", [
    {"weights": (1, 1, -1, 1, 1)}, {"weights": (1, 1, 1)}, {"penalty": 0.0}, {"penalty": float("inf")},
    {"pa_bands": {"AVB": (1.6, 1.2), "AVA": (-1.43, -0.71)}}, {"pa_bands": {"AVB": (1.2, 1.6)}},
    {"freq_band": (0.6, 0.25)}, {"analysis_ms": 40000.0}, {"f_min_hz": 0.0}, {"unwrap_limit": 0.7},
    {"alternation_threshold": 0.7}, {"alternation_fraction": 1.5}, {"ui_cap": 0.0}, {"detrend": "quadratic"},
    {"min_cycles": -1.0}, {"ensemble_k": 0}, {"duration_ms": float("nan")}, {"ui_gate": "maybe"},
])
def test_config_validation(kw):
    with pytest.raises(ValueError):
        ScoreConfig(**kw)


def test_hash_coerces_types_and_splits_metric_from_objective():
    assert ScoreConfig(duration_ms=30000, f_min_hz=1 / 20).hash() == ScoreConfig(duration_ms=30000.0, f_min_hz=0.05).hash()
    assert ScoreConfig(ensemble_k=3.0).hash() == ScoreConfig(ensemble_k=3).hash()
    a = ScoreConfig()
    b = a.replace(weights=(2, 1, 1, 1, 1), penalty=500.0, ensemble_k=4, ensemble_aggregate="worst",
                  freq_band=(0.2, 0.7), ui_cap=0.3)
    assert a.metric_hash() == b.metric_hash() and a.objective_hash() != b.objective_hash()
    c = a.replace(detrend="none")
    assert a.metric_hash() != c.metric_hash() and a.objective_hash() == c.objective_hash()
    assert a.hash() not in (a.metric_hash(), a.objective_hash())


def test_rescoring_a_row_under_new_objective_settings_and_rerun_still_works():
    cfg = ScoreConfig(duration_ms=3000.0, analysis_ms=1500.0)
    row = score(CampaignParams(), "AVB", config=cfg)
    new = cfg.replace(weights=(0.0, 0.0, 0.0, 0.0, 0.0))  # objective-only change
    again, _ = rerun(row, config=new)
    assert metrics_equal(row, again) and again["objective_hash"] == new.objective_hash() != row["objective_hash"]


def test_gap_keys_canonical_and_duplicates_rejected():
    assert parse_gap_weights({"00-9": 0.5, "02:3-3": 2}) == (("0-9", 0.5), ("2:3-3", 2.0))
    assert parse_gap_weights({"3-3": 1, "0-9": 2}) == parse_gap_weights({"0-9": 2, "3-3": 1})
    with pytest.raises(ValueError):
        parse_gap_weights({"0-9": 1.0, "00-9": 2.0})
    assert CampaignParams(gap_weights={"01-10": 0.5}) == CampaignParams(gap_weights={"1-10": 0.5})


def test_ic_identity_is_canonical():
    cfg = ScoreConfig(duration_ms=3000.0, analysis_ms=1500.0)
    r = score(CampaignParams(), "AVB", ic="rest", ic_seed=5, config=cfg)
    assert (r["ic"], r["ic_seed"]) == ("rest", 0)
    a = score(CampaignParams(), "AVB", ic="rand3", config=cfg)
    b = score(CampaignParams(), "AVB", ic="rand", ic_seed=3, config=cfg)
    assert (a["ic"], a["ic_seed"]) == (b["ic"], b["ic_seed"]) == ("rand", 3) and metrics_equal(a, b)


# ----------------------------------------------------------------------------- UI cap and options

def test_ui_is_capped_wherever_it_enters_j():
    rec = {**good(), "ui_raw": 3.0, "ui": 3.0}
    for gate in ("in_band", "always", "abs_pa_floor", "max_outside"):
        assert ui_term(rec, "AVB", CFG.replace(ui_gate=gate)) <= CFG.ui_cap
    J, reason, _ = command_objective(rec, "AVB", CFG)
    assert not reason and J < 10 and J < CFG.penalty / 100


def test_ui_off_records_but_does_not_score():
    rec = {**good(), "ui_raw": 0.3}
    assert ui_term(rec, "AVB", CFG.replace(ui_gate="off")) == 0.0
    assert command_objective(rec, "AVB", CFG.replace(ui_gate="off"))[0] == pytest.approx(
        command_objective({**rec, "ui_raw": 0.0}, "AVB", CFG)[0])


def test_max_outside_has_no_upward_jump_at_band_edge_but_in_band_does():
    lo, hi = CFG.pa_bands["AVB"]
    mo, ib = CFG.replace(ui_gate="max_outside"), CFG
    for edge, inside, outside in ((hi, hi - 1e-9, hi + 1e-9), (lo, lo + 1e-9, lo - 1e-9)):
        for ui in (0.0, 0.1, 0.39, 0.4, 2.0):
            r_in, r_out = ({**good(), "pa_cycles": x, "ui_raw": ui} for x in (inside, outside))
            assert ui_term(r_in, "AVB", mo) <= ui_term(r_out, "AVB", mo) == mo.ui_cap
    r_in, r_out = ({**good(), "pa_cycles": x, "ui_raw": 0.3} for x in (hi - 1e-9, hi + 1e-9))
    assert ui_term(r_in, "AVB", ib) > ui_term(r_out, "AVB", ib)  # in_band: UI switches on when entering the band


def test_ui_nan_inside_the_band_is_undefined_not_zero():
    rec = {**good(), "ui_raw": np.nan, "ui": np.nan}
    assert failure_reason(rec, command_terms(rec, "AVB", CFG)).startswith("undefined:ui")
