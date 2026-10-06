"""Round three: dirty check, hash split, validation, drift/detrend behaviour, valid-IC grouping, drive-gradient mode."""

import numpy as np
import pytest

import campaign.score as score_module
import network
from campaign import metrics, pilot_tools
from campaign.config import ScoreConfig
from campaign.params import CampaignParams, apply, command_current, drive_scales
from campaign.score import command_objective, metrics_equal, rerun, score
from test_campaign_round2 import T, antiphase  # shared synthetic waves

SHORT = ScoreConfig(duration_ms=3000.0, analysis_ms=1500.0)


# ----------------------------------------------------------------------------- A2 dirty check

def fake_git(tracked_diff="", untracked=""):
    calls = []

    def _git(*args):
        calls.append(args)
        if args[0] == "rev-parse":
            return "abc1234567"
        if args[0] == "status":
            return tracked_diff
        if args[0] == "ls-files":
            return untracked
        raise AssertionError(args)

    return _git, calls


@pytest.mark.parametrize("tracked,untracked,expected", [
    ("", "", "abc1234567"),
    (" M data/ConnectivityMatrix.txt", "", "abc1234567+dirty"),  # a tracked edit outside src/
    ("M  docs/x.md", "", "abc1234567+dirty"),  # staged
    ("", "src/new_module.py", "abc1234567+dirty"),
    ("", "data/new.dat", "abc1234567+dirty"),
])
def test_git_dirty_check(monkeypatch, tracked, untracked, expected):
    _git, calls = fake_git(tracked, untracked)
    monkeypatch.setattr(score_module, "_git", _git)
    assert score_module.compute_git_commit() == expected
    status = next(c for c in calls if c[0] == "status")
    assert "--untracked-files=no" in status and ".." not in status and "--" not in status  # whole repo
    ls = next(c for c in calls if c[0] == "ls-files")
    assert ":/src" in ls and ":/data" in ls


def test_git_failure_is_unknown(monkeypatch):
    def boom(*a):
        raise RuntimeError("no git")

    monkeypatch.setattr(score_module, "_git", boom)
    assert score_module.compute_git_commit() == "unknown"


# ----------------------------------------------------------------------------- A3 hash split

def test_objective_only_changes_keep_metric_hash_and_rerun_works():
    base = ScoreConfig(duration_ms=3000.0, analysis_ms=1500.0)
    row = score(CampaignParams(), "AVB", config=base)
    assert "ui_gated_out" not in row and "ui" not in row and "ui_raw" in row
    for kw in ({"ui_gate": "max_outside"}, {"ui_gate": "off"}, {"ui_pa_floor": 0.9},
               {"pa_bands": {"AVB": (1.0, 2.0), "AVA": (-2.0, -0.5)}}):
        new = base.replace(**kw)
        assert new.metric_hash() == base.metric_hash() and new.objective_hash() != base.objective_hash()
        again, _ = rerun(row, config=new)
        assert metrics_equal(row, again) and again["objective_hash"] == new.objective_hash()


def test_old_row_with_gated_ui_column_still_rescores():
    old = {"status": "ok", "classification": "rhythm", "pa_cycles": 1.4, "mean_abs_dv_phase_dev": 0.05,
           "frequency_hz": 0.4, "linearity_r2": 0.99, "ui": 0.1, "ui_gated_out": False, "unwrap_flag": False,
           "harmonic_flag": False, "below_two_cycles": False}
    J, reason, terms = command_objective(old, "AVB", ScoreConfig())
    assert reason == "" and terms["ui"] == pytest.approx(0.1) and np.isfinite(J)
    gated = {**old, "ui": float("nan"), "ui_gated_out": True, "pa_cycles": 0.3}
    assert command_objective(gated, "AVB", ScoreConfig())[1] == ""


# ----------------------------------------------------------------------------- A4 validation

def test_penalty_must_exceed_maximum_valid_j():
    cfg = ScoreConfig()
    jmax = cfg.max_valid_objective()
    assert 5 < jmax < cfg.penalty
    with pytest.raises(ValueError, match="penalty"):
        ScoreConfig(penalty=jmax - 0.01)
    ScoreConfig(penalty=jmax + 0.01)
    with pytest.raises(ValueError, match="penalty"):  # heavier weights raise the bound
        ScoreConfig(weights=(1000, 1000, 1000, 1000, 1000))
    ScoreConfig(weights=(1000, 1000, 1000, 1000, 1000), penalty=1e7)


def test_fast_and_ensemble_k_parsing():
    assert ScoreConfig(fast="False").fast is False and ScoreConfig(fast="true").fast is True
    assert ScoreConfig(fast=1).fast is True and ScoreConfig(fast=0).fast is False
    assert ScoreConfig(ensemble_k=3.0).ensemble_k == 3 and ScoreConfig(ensemble_k="4").ensemble_k == 4
    for bad in ("maybe", 2, [1]):
        with pytest.raises(ValueError):
            ScoreConfig(fast=bad)
    for bad in (2.7, "two", float("nan"), None):
        with pytest.raises(ValueError):
            ScoreConfig(ensemble_k=bad)


# ----------------------------------------------------------------------------- A5 drift and detrend

def test_curved_drift_on_a_weak_rhythm_is_never_accepted_at_a_wrong_frequency():
    """Documented limit: exponential drift (tau 3 s) with a weak 0.8 Hz rhythm defeats the linear detrend.
    The run is then rejected (too_few_cycles), never labelled rhythm at the drift frequency."""
    cfg = ScoreConfig()
    drift = np.exp(-T / 3000.0)[None, :]
    d, v = antiphase(0.8, 3.0)
    m = metrics.wave_metrics(T, d + 25 * drift, v - 25 * drift, config=cfg)
    assert m["frequency_hz"] == pytest.approx(0.8, abs=0.01) and not m["too_few_cycles"]  # strong enough: recovered
    for amp in (1.5, 2.0):
        d, v = antiphase(0.8, amp)
        m = metrics.wave_metrics(T, d + 25 * drift, v - 25 * drift, config=cfg)
        assert m["too_few_cycles"] and m["frequency_hz"] < 0.1  # rejected, not accepted at the wrong frequency
        assert not (abs(m["frequency_hz"] - 0.8) > 0.05 and not m["too_few_cycles"])


@pytest.mark.parametrize("true,estimate", [(0.08, 0.0736), (0.09, 0.0814), (0.10, 0.0926), (0.11, 0.1062),
                                           (0.12, 0.1193), (0.13, 0.1302)])
def test_linear_detrend_bias_on_slow_rhythms_is_the_documented_one(true, estimate):
    """Linear detrend of a 20 s window pulls slow frequencies down (0.007 Hz at 0.09-0.10, 0.004 at 0.11, ~0 from
    0.12).  The effective floor for min_cycles = 2 is therefore a TRUE frequency of ~0.105 Hz, not 0.1."""
    d, v = antiphase(true, 10.0)
    m = metrics.wave_metrics(T, d, v, config=ScoreConfig())
    assert m["frequency_hz"] == pytest.approx(estimate, abs=0.0015)
    assert m["too_few_cycles"] == (true <= 0.105)
    plain = metrics.wave_metrics(T, d, v, config=ScoreConfig(detrend="none"))
    assert plain["frequency_hz"] == pytest.approx(true, abs=0.001)


# ----------------------------------------------------------------------------- A1 figure helper

def row(param, value, command, **kw):
    r = {"sweep_param": param, "sweep_value": str(value), "command": command, "status": "ok", "classification": "rhythm",
         "pa_cycles": "-0.25", "mean_abs_dv_phase_dev": "0.03", "frequency_hz": "0.7", "linearity_r2": "0.99",
         "ui_raw": "0.1", "unwrap_flag": "False", "harmonic_flag": "False", "too_few_cycles": "False",
         "alternation_flag": "False", "cycle_cv": "0.01"}
    r.update({k: str(v) for k, v in kw.items()})
    return r


def test_group_stats_exclude_failed_ics_and_report_all_failed_groups():
    rows = [row("g", -0.1, "AVA"), row("g", -0.1, "AVA", pa_cycles=1.1, unwrap_flag=True),
            row("g", -0.1, "AVA", pa_cycles=1.2, unwrap_flag=True),  # the H1 case: failed ICs would drag the mean up
            row("g", 0.0, "AVA", classification="latched"), row("g", 0.0, "AVA", status="solver_failure"),
            row("g", 0.1, "AVA", pa_cycles=-0.3), row("g", 0.1, "AVA", pa_cycles=-0.2),
            row("g", 0.1, "AVB")]
    pilot_tools.annotate(rows, ScoreConfig())
    a = pilot_tools.group_stats(rows, "g", "AVA")
    first, second, third = a
    assert (first["n"], first["n_valid"], first["n_failed"]) == (3, 1, 2)
    assert first["stats"]["pa_cycles"]["mean"] == pytest.approx(-0.25)  # NOT (-0.25 + 1.1 + 1.2) / 3
    assert first["reasons"] == {"unwrap": 2}
    assert second["n_valid"] == 0 and all(v is None for v in second["stats"].values())
    assert second["reasons"] == {"latched": 1, "other": 1}
    assert third["stats"]["pa_cycles"]["mean"] == pytest.approx(-0.25) and third["stats"]["pa_cycles"]["max"] == -0.2
    assert [g["value"] for g in pilot_tools.group_stats(rows, "g", "AVB")] == [0.1]


# ----------------------------------------------------------------------------- B drive gradient mode

def test_drive_gradient_modes_and_defaults():
    p = CampaignParams()
    assert p.drive_gradient_mode == "raw" and p.to_dict()["drive_gradient_mode"] == "raw"
    base = command_current(p, "AVB")
    assert np.array_equal(base, command_current(CampaignParams(drive_gradient_mode="mean_preserving"), "AVB"))
    raw = drive_scales(CampaignParams(drive_gradient=0.1))[0]
    np.testing.assert_allclose(raw, 1 + 0.1 * np.arange(6))
    mp = drive_scales(CampaignParams(drive_gradient=0.1, drive_gradient_mode="mean_preserving"))[0]
    np.testing.assert_allclose(mp, raw / raw.mean())
    np.testing.assert_allclose(mp.mean(), 1.0)
    cur = command_current(CampaignParams(drive_gradient=0.1, drive_gradient_mode="mean_preserving"), "AVB")
    seg = np.arange(network.N_CELLS) // 17
    ratio = cur[seg == 5].sum() / base[seg == 5].sum()
    assert ratio == pytest.approx(mp[5])
    assert cur.sum() == pytest.approx(base.sum())  # same total drive when every segment carries equal command current


def test_drive_gradient_clipping_is_recorded():
    s, clipped = drive_scales(CampaignParams(drive_gradient=-0.3))
    assert clipped and s.min() == 0.0 and (s >= 0).all()
    s, clipped = drive_scales(CampaignParams(drive_gradient=-0.2))  # 1 - 0.2 * 5 = 0 exactly: not clipped
    assert not clipped and s.min() == pytest.approx(0.0)
    s, clipped = drive_scales(CampaignParams(drive_gradient=-0.3, drive_gradient_mode="mean_preserving"))
    assert clipped and s.mean() == pytest.approx(1.0) and s.min() == 0.0
    assert CampaignParams(drive_gradient_mode="sideways").problems()
    row_ = score(CampaignParams(drive_gradient=-0.3, drive_gradient_mode="mean_preserving"), "AVB", config=SHORT)
    assert row_["drive_clipped"] is True and row_["p_drive_gradient_mode"] == "mean_preserving"
    assert score(CampaignParams(), "AVB", config=SHORT)["drive_clipped"] is False
    back, _ = rerun(row_)
    assert metrics_equal(row_, back)
