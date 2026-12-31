"""Tests for rhythm-gated simple-worm locomotion scoring (src/locomotion.py) and DE runner (run_de_body.py)."""

import csv
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

import analyze_solution  # noqa: E402
import body  # noqa: E402
import locomotion  # noqa: E402
import metrics  # noqa: E402
import model  # noqa: E402
import run_de  # noqa: E402
import run_de_body  # noqa: E402
import score  # noqa: E402

SHORT_SCORE = metrics.ScoreConfig(duration_ms=7000.0, analysis_ms=5000.0, stability_window_ms=2000.0, ensemble_k=1, enforce_drift_flag=True, stability_weight=1.0)


def _valid_rec(**over):
    base = {
        "status": "ok",
        "classification": "rhythm",
        "too_few_cycles": False,
        "alternation_flag": False,
        "harmonic_flag": False,
        "unwrap_flag": False,
        "drift_flag": False,
        "frequency_hz": 0.45,
        "phase_drift_cycles": 0.05,
        "amp_drift_frac": 0.02,
        "pk_asym": 0.05,
    }
    base.update(over)
    return base


def test_config_validation_and_json():
    score_cfg, loco_cfg = locomotion.load_configs(ROOT / "configs" / "score_locomotion.json")
    assert score_cfg.problems() == []
    assert loco_cfg.problems(score_cfg) == []
    assert loco_cfg.check_unwrap is False
    assert loco_cfg.body_ends == "held"
    assert loco_cfg.v_ref == 0.22
    assert loco_cfg.w_stability == 1.0
    assert loco_cfg.w_freq == 2.0
    assert loco_cfg.w_asym == 0.0
    assert loco_cfg.f_max_hz == 1.0
    assert loco_cfg.penalty > loco_cfg.max_valid_objective(score_cfg)

    score_cfg_v2, loco_cfg_v2 = locomotion.load_configs(ROOT / "configs" / "score_locomotion_v2.json")
    assert score_cfg_v2.problems() == []
    assert loco_cfg_v2.problems(score_cfg_v2) == []
    assert loco_cfg_v2.w_speed == 3.0
    assert loco_cfg_v2.w_straight == 1.0
    assert loco_cfg_v2.w_asym == 2.0
    assert loco_cfg_v2.asym_tol == 0.08
    assert loco_cfg_v2.penalty > loco_cfg_v2.max_valid_objective(score_cfg_v2)

    score_cfg_nf, loco_cfg_nf = locomotion.load_configs(ROOT / "configs" / "score_locomotion_v2_nofloor.json")
    assert score_cfg_nf.problems() == []
    assert loco_cfg_nf.problems(score_cfg_nf) == []
    assert loco_cfg_nf.w_speed == 3.0 and loco_cfg_nf.w_asym == 2.0
    assert loco_cfg_nf.asym_tol == 0.0
    assert (score_cfg_nf.ui_tol, score_cfg_nf.dc_tol, score_cfg_nf.asym_tol) == (0.0, 0.0, 0.0)
    assert loco_cfg_nf.speed_cap is None
    assert score_cfg_nf.stability_cap is None
    assert not np.isfinite(loco_cfg_nf.max_valid_objective(score_cfg_nf))
    rec_nf = _valid_rec(pk_asym=0.05)
    assert locomotion.locomotion_terms(0.20, 0.98, rec_nf, loco_cfg_nf, score_cfg_nf)["asym"] == pytest.approx(0.05)
    t_wrong_nf = locomotion.locomotion_terms(-5.0, 0.95, rec_nf, loco_cfg_nf, score_cfg_nf)
    assert t_wrong_nf["speed"] == pytest.approx(1.0 - (-5.0) / loco_cfg_nf.v_ref)
    rec_drift = _valid_rec(phase_drift_cycles=0.4, amp_drift_frac=1.8)
    assert locomotion.locomotion_terms(0.20, 0.98, rec_drift, loco_cfg_nf, score_cfg_nf)["stability"] == pytest.approx(2.2)

    with pytest.raises(ValueError, match="unknown"):
        locomotion.locomotion_config_from_dict({"bogus": 1})
    with pytest.raises(ValueError, match="v_ref"):
        locomotion.locomotion_config_from_dict({"v_ref": 0.0})
    with pytest.raises(ValueError, match="f_max_hz"):
        locomotion.locomotion_config_from_dict({"f_max_hz": 0.4})
    with pytest.raises(ValueError, match="w_asym"):
        locomotion.locomotion_config_from_dict({"w_asym": -1.0})
    with pytest.raises(ValueError, match="asym_tol"):
        locomotion.locomotion_config_from_dict({"asym_tol": 1.5})
    with pytest.raises(ValueError, match="penalty"):
        locomotion.locomotion_config_from_dict({"penalty": 5.0})


def test_signed_straightness_and_terms():
    cfg = locomotion.LocomotionConfig(v_ref=0.20, w_speed=1.0, w_straight=1.0, w_stability=1.0, speed_cap=4.0)
    scfg = metrics.ScoreConfig(stability_cap=4.0)
    rec = _valid_rec(phase_drift_cycles=0.10, amp_drift_frac=0.05)

    # Dead straight right-way at ceiling speed (in-band freq 0.45 Hz -> freq term 0)
    assert locomotion.signed_straightness(0.20, 0.98) == pytest.approx(0.98)
    t_good = locomotion.locomotion_terms(0.20, 0.98, rec, cfg, scfg)
    assert t_good["speed"] == pytest.approx(0.0)
    assert t_good["straight"] == pytest.approx(0.02)
    assert t_good["stability"] == pytest.approx(0.15)
    assert t_good["freq"] == pytest.approx(0.0)

    # Out-of-band frequency (0.80 Hz vs [0.25, 0.60]) adds 0.20 unweighted freq distance
    t_fast = locomotion.locomotion_terms(0.20, 0.98, _valid_rec(frequency_hz=0.80), cfg, scfg)
    assert t_fast["freq"] == pytest.approx(0.20)
    assert t_fast["asym"] == pytest.approx(0.0)

    # Peak-asymmetry penalty: zero within asym_tol (0.08), linear above when w_asym > 0
    cfg_asym = locomotion.LocomotionConfig(w_speed=3.0, w_straight=1.0, w_asym=2.0, asym_tol=0.08)
    assert locomotion.locomotion_terms(0.20, 0.98, _valid_rec(pk_asym=0.08), cfg_asym, scfg)["asym"] == pytest.approx(0.0)
    assert locomotion.locomotion_terms(0.20, 0.98, _valid_rec(pk_asym=0.75), cfg_asym, scfg)["asym"] == pytest.approx(0.67)
    cfg_asym0 = locomotion.LocomotionConfig(w_speed=3.0, w_straight=1.0, w_asym=2.0, asym_tol=0.0)
    assert locomotion.locomotion_terms(0.20, 0.98, _valid_rec(pk_asym=0.05), cfg_asym0, scfg)["asym"] == pytest.approx(0.05)
    assert np.isnan(locomotion.locomotion_terms(0.20, 0.98, _valid_rec(pk_asym=np.nan), cfg_asym, scfg)["asym"])

    # Straight WRONG-WAY travel must be penalized (> 1.0), NOT rewarded!
    assert locomotion.signed_straightness(-0.10, 0.90) == pytest.approx(-0.90)
    t_wrong = locomotion.locomotion_terms(-0.10, 0.90, rec, cfg, scfg)
    assert t_wrong["speed"] == pytest.approx(1.5)
    assert t_wrong["straight"] == pytest.approx(1.90)

    # Zero speed gives 0 signed straightness (not NaN)
    assert locomotion.signed_straightness(0.0, 0.0) == 0.0
    assert np.isnan(locomotion.signed_straightness(np.nan, 0.5))
    assert np.isnan(locomotion.signed_straightness(0.1, np.nan))
    t_nan = locomotion.locomotion_terms(np.nan, 0.5, rec, cfg, scfg)
    assert np.isnan(t_nan["speed"]) and np.isnan(t_nan["straight"])

    # Combine commands: bottleneck vs sum
    assert locomotion.combine_commands({"AVB": 1.2, "AVA": 0.6}, cfg) == pytest.approx(1.2 + 0.5 * 0.6)
    cfg_sum = locomotion.LocomotionConfig(command_aggregate="sum")
    assert locomotion.combine_commands({"AVB": 1.2, "AVA": 0.6}, cfg_sum) == pytest.approx(1.8)
    # Int/float hash equivalence
    assert locomotion.LocomotionConfig(v_ref=1).hash() == locomotion.LocomotionConfig(v_ref=1.0).hash()

    # Extreme wrong-way speed respects speed_cap
    t_cap = locomotion.locomotion_terms(-5.0, 0.95, rec, cfg, scfg)
    assert t_cap["speed"] == pytest.approx(4.0)

    # Works even when score_cfg.stability_weight == 0 (independent of fictive weight!)
    t_indep = locomotion.locomotion_terms(0.10, 0.50, rec, cfg, metrics.ScoreConfig(stability_weight=0.0, stability_cap=4.0))
    assert t_indep["stability"] == pytest.approx(0.15)


def test_stage1_gates_and_unwrap_handling():
    cfg_no_unwrap = locomotion.LocomotionConfig(check_unwrap=False, enforce_drift_flag=True)
    cfg_unwrap = locomotion.LocomotionConfig(check_unwrap=True, enforce_drift_flag=True)

    assert locomotion.stage1_failure(_valid_rec(), cfg_no_unwrap) == ""
    # unwrap_flag allowed when check_unwrap=False, blocked when True
    assert locomotion.stage1_failure(_valid_rec(unwrap_flag=True), cfg_no_unwrap) == ""
    assert locomotion.stage1_failure(_valid_rec(unwrap_flag=True), cfg_unwrap) == "unwrap_flag"

    # All other Stage-1 gates block cleanly
    assert locomotion.stage1_failure(_valid_rec(status="solver_failed"), cfg_no_unwrap) == "solver_failed"
    assert locomotion.stage1_failure(_valid_rec(too_few_cycles=True), cfg_no_unwrap) == "too_few_cycles"
    assert locomotion.stage1_failure(_valid_rec(classification="silent"), cfg_no_unwrap) == "no_rhythm:silent"
    assert locomotion.stage1_failure(_valid_rec(alternation_flag=True), cfg_no_unwrap) == "alternation_lost"
    assert locomotion.stage1_failure(_valid_rec(harmonic_flag=True), cfg_no_unwrap) == "harmonic_flag"
    assert locomotion.stage1_failure(_valid_rec(drift_flag=True), cfg_no_unwrap) == "drift_flag"
    assert locomotion.stage1_failure(_valid_rec(phase_drift_cycles=np.nan), cfg_no_unwrap) == "undefined:stability"
    assert locomotion.stage1_failure(_valid_rec(frequency_hz=1.01), cfg_no_unwrap) == "freq_too_high"
    assert locomotion.stage1_failure(_valid_rec(frequency_hz=0.99), cfg_no_unwrap) == ""
    assert locomotion.stage1_failure(_valid_rec(frequency_hz=np.nan), cfg_no_unwrap) == "undefined:freq"
    assert locomotion.stage1_failure(_valid_rec(frequency_hz=2.5), locomotion.LocomotionConfig(f_max_hz=0.0)) == ""
    # w_asym > 0 checks pk_asym in Stage 1 so NaN asymmetry skips simple-worm; w_asym == 0 ignores it
    cfg_asym = locomotion.LocomotionConfig(w_asym=2.0, asym_tol=0.08)
    assert locomotion.stage1_failure(_valid_rec(pk_asym=np.nan), cfg_no_unwrap) == ""
    assert locomotion.stage1_failure(_valid_rec(pk_asym=np.nan), cfg_asym) == "undefined:asym"
    assert locomotion.stage1_failure(_valid_rec(pk_asym=0.75), cfg_asym) == ""


def test_stage1_failure_skips_body_call():
    calls = []

    def spy_body(*args, **kwargs):
        calls.append(args)
        return {"speed": 0.1, "straightness": 0.8, "message": ""}

    # Zero drive -> silent -> Stage 1 fails and body_fn must NEVER be called
    silent_p = model.Params(I_AVA=0.0, I_AVB=0.0)
    rec, J_c, reason, _ = locomotion.evaluate_one(silent_p, "AVB", score_cfg=SHORT_SCORE, body_fn=spy_body)
    assert len(calls) == 0
    assert rec["body_ran"] is False
    assert reason.startswith("no_rhythm") or reason == "too_few_cycles"
    assert J_c == 1000.0


def test_mocked_body_parity_and_runner(tmp_path):
    def fake_body(t_ms, V, command, ends="held", K=10.0, amp=6.3, window_ms=20000.0):
        # AVB crawls forward (+0.11, str 0.8), AVA crawls backward (+0.055 commanded -> -0.055 fwd, str 0.5)
        if command == "AVB":
            return {"speed": 0.11, "straightness": 0.80, "message": ""}
        return {"speed": 0.055, "straightness": 0.50, "message": ""}

    loco_cfg = locomotion.LocomotionConfig(v_ref=0.22, w_speed=3.0, w_straight=1.0, w_stability=1.0, w_asym=2.0, asym_tol=0.08)
    p = run_de.decode(run_de.default_x())
    J_obj, det = locomotion.objective(p, score_cfg=SHORT_SCORE, loco_cfg=loco_cfg, body_fn=fake_body)
    assert np.isfinite(J_obj)
    avb_rec = det["AVB"]["record"]
    assert avb_rec["body_ran"] is True
    assert np.isfinite(avb_rec["loco_asym_term"])
    expected_avb_J = (
        loco_cfg.w_speed * avb_rec["loco_speed_term"]
        + loco_cfg.w_straight * avb_rec["loco_straight_term"]
        + loco_cfg.w_stability * avb_rec["loco_stability_term"]
        + loco_cfg.w_freq * avb_rec["loco_freq_term"]
        + loco_cfg.w_asym * avb_rec["loco_asym_term"]
    )
    assert det["AVB"]["J"] == pytest.approx(expected_avb_J)
    # Unconditional check of unified forward sign convention on AVA using a guaranteed-passing AVB/AVA pair
    # (check via evaluate_one on AVA directly using a known steady parameter set if canonical AVA fails)
    ava_rec = det["AVA"]["record"]
    if not ava_rec["body_ran"]:
        # Verify AVA sign inversion directly via _attach_body
        r_ava = {}
        locomotion._attach_body(r_ava, ran=True, speed_cmd=0.055, command="AVA", straight=0.50)
        assert r_ava["body_speed_cmd"] == pytest.approx(0.055)
        assert r_ava["body_speed_fwd"] == pytest.approx(-0.055)
        assert r_ava["body_signed_straightness"] == pytest.approx(0.50)
    else:
        assert ava_rec["body_speed_cmd"] == pytest.approx(0.055)
        assert ava_rec["body_speed_fwd"] == pytest.approx(-0.055)

    # Runner parity with locomotion.objective
    r = run_de_body.Runner(tmp_path, SHORT_SCORE, loco_cfg, workers=1, body_fn=fake_body)
    J_run, nfail, nbody = r.evaluate(run_de.default_x()[None, :])
    r.close()
    assert J_run[0] == pytest.approx(J_obj)
    assert nbody >= 1

    # Verify body_failed returns penalty
    def broken_body(*a, **kw):
        return {"speed": np.nan, "straightness": np.nan, "message": "boom"}

    rec_b, J_b, reason_b, _ = locomotion.evaluate_one(p, "AVB", score_cfg=SHORT_SCORE, loco_cfg=loco_cfg, body_fn=broken_body)
    assert rec_b["body_ran"] is True
    assert reason_b == "body_failed"
    assert J_b == loco_cfg.penalty


def test_seed_point_population(tmp_path):
    lo, hi = run_de.log_bounds(10.0)
    # Save a synthetic checkpoint with 2 members; member 1 has lower energy (rank 0)
    x_best = run_de.default_x() + np.array([0.2, 0.3, -0.1, 0.4, 0.3, 0.5, 0.1])
    x_worse = run_de.default_x() - 0.2
    ckpt = tmp_path / "gen_0000.npz"
    np.savez(ckpt, population=np.vstack([x_worse, x_best]), energies=np.array([2.5, 1.2]), best_x=x_best, best_J=1.2, generation=0)

    pop = run_de_body.initial_population(6, seed=7, box=10.0, seed_points=[f"{ckpt}:0"])
    assert pop.shape == (6, 7)
    assert np.allclose(pop[0], run_de.default_x())
    assert np.allclose(pop[1], x_best)
    assert np.all(pop >= lo) and np.all(pop <= hi)

    # Out-of-bounds seed point rejected for tighter box=4 when tau_w > 1600? Here check explicit OOB
    x_oob = run_de.default_x() + 5.0
    ckpt_oob = tmp_path / "oob.npz"
    np.savez(ckpt_oob, population=x_oob[None, :], energies=np.array([1.0]), best_x=x_oob, best_J=1.0, generation=0)
    with pytest.raises(ValueError, match="outside box"):
        run_de_body.initial_population(6, seed=0, box=4.0, seed_points=[str(ckpt_oob)])

    # NaN seed point rejected
    x_nan = run_de.default_x().copy()
    x_nan[0] = np.nan
    ckpt_nan = tmp_path / "nan.npz"
    np.savez(ckpt_nan, population=x_nan[None, :], energies=np.array([1.0]), best_x=x_nan, best_J=1.0, generation=0)
    with pytest.raises(ValueError, match="non-finite"):
        run_de_body.initial_population(6, seed=0, box=10.0, seed_points=[str(ckpt_nan)])

    # Too many seed points rejected
    with pytest.raises(ValueError, match="smaller than"):
        run_de_body.initial_population(2, seed=0, box=10.0, seed_points=[f"{ckpt}:0", f"{ckpt}:0"])


def _has_simple_worm():
    try:
        run_de_body.check_simple_worm()
        return True
    except RuntimeError:
        return False


@pytest.mark.skipif(not _has_simple_worm(), reason="simple-worm / DOLFIN unavailable")
def test_real_simple_worm_parity_and_de_smoke(tmp_path):
    # 1. Exact parity with body.body_test
    scfg = metrics.ScoreConfig(duration_ms=7000.0, analysis_ms=5000.0, stability_window_ms=2000.0, ensemble_k=1, enforce_drift_flag=True, stability_weight=1.0)
    lcfg = locomotion.LocomotionConfig(body_ends="held", body_K=10.0)
    p = model.Params()
    rec, J_c, reason, terms = locomotion.evaluate_one(p, "AVB", ic="rest", ic_seed=0, score_cfg=scfg, loco_cfg=lcfg)
    assert reason == ""
    assert rec["body_ran"] is True

    _, sol = score._run(p, "AVB", "rest", 0, scfg, embed_config=False, keep=True)
    ref = body.body_test(sol.t, sol.y[: model.N], "AVB", ends="held", K=10.0, window_ms=5000.0)
    assert rec["body_speed_cmd"] == pytest.approx(ref["speed"], rel=1e-12, abs=1e-12)
    assert rec["body_straightness"] == pytest.approx(ref["straightness"], rel=1e-12, abs=1e-12)

    # 2. End-to-end 1-gen run_de_body + --seed-point + --resume + analyze_solution.load_point compatibility
    cfg_path = tmp_path / "loco_short.json"
    cfg_path.write_text(json.dumps({"score": scfg.to_dict(), "locomotion": lcfg.to_dict()}))
    ckpt = tmp_path / "seed.npz"
    x_seed = run_de.default_x() + np.array([0.1, 0.1, -0.05, 0.1, 0.1, 0.1, 0.05])
    np.savez(ckpt, population=x_seed[None, :], energies=np.array([1.0]), best_x=x_seed, best_J=1.0, generation=0)

    out = tmp_path / "loco_run"
    res = run_de_body.main([
        "--out", str(out), "--config", str(cfg_path), "--box", "10", "--pop", "5", "--maxiter", "1",
        "--mutation", "0.5,1.0", "--workers", "2", "--seed", "0", "--seed-point", f"{ckpt}:0",
    ])
    assert (out / "gen_0001.npz").is_file()
    assert np.isfinite(res.fun)
    z1 = np.load(out / "gen_0001.npz")
    assert np.allclose(z1["population"], res.population, rtol=0, atol=1e-9)
    assert np.array_equal(z1["energies"], res.population_energies)

    # Resume for 1 more generation
    res2 = run_de_body.main(["--out", str(out), "--resume", "--maxiter", "1", "--workers", "2"])
    assert (out / "gen_0002.npz").is_file()
    assert (out / "run_resume_1.json").is_file()
    assert res2.fun <= res.fun + 1e-12
    z2 = np.load(out / "gen_0002.npz")
    assert np.allclose(z2["population"], res2.population, rtol=0, atol=1e-9)
    assert np.array_equal(z2["energies"], res2.population_energies)

    # Check CSV schema & analyze_solution.load_point native compatibility
    rows = list(csv.DictReader(open(out / "evals.csv")))
    assert len(rows) == (5 * 2 * 1) * 3  # gens 0, 1, 2
    assert "body_speed_fwd" in rows[0] and "body_signed_straightness" in rows[0]

    p_loaded, J_loaded, cfg_loaded, _ = analyze_solution.load_point(f"{out / 'gen_0002.npz'}:0")
    assert isinstance(p_loaded, model.Params)
    assert J_loaded == pytest.approx(res2.fun)
    assert isinstance(cfg_loaded, metrics.ScoreConfig)
