"""analyze_solution.py dry run (short runs, no body) and job construction (fast)."""

import csv
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import analyze_solution as an  # noqa: E402
import model  # noqa: E402
from metrics import ScoreConfig  # noqa: E402


def test_jobs():
    p, cfg = model.Params(), ScoreConfig(ensemble_k=3)
    assert len(an.build_jobs("baseline", p, cfg)) == 6
    ab = an.build_jobs("ablation", p, cfg)
    assert len(ab) == 16 and {j["params"].ablate for j in ab} == {(), *((k,) for k in model.ALL_CLASSES)}
    pm = [j for j in an.build_jobs("pacemaker", p, cfg) if j["label"] == "-DB"]
    assert all("DB" not in j["params"].placement and len(j["params"].placement) == 6 for j in pm)
    dr = an.build_jobs("drive", p, cfg)
    assert len(dr) == 18 and abs(an.DRIVE_FACTORS[4] - 1) < 1e-12 and abs(an.DRIVE_FACTORS[-1] - 4) < 1e-12
    assert all((j["params"].I_AVA == p.I_AVA) for j in dr if j["command"] == "AVB")  # only its own command is scaled
    assert [j["Ks"] for j in an.build_jobs("viscosity", p, cfg)] == [an.VISC_K] * 2
    assert len(an.build_jobs("duration", p, cfg)) == 6
    wins = an.duration_windows(cfg, 90000.0)
    assert wins == [("10-30s", 10000.0, 30000.0), ("40-60s", 40000.0, 60000.0),
                    ("70-90s", 70000.0, 90000.0), ("10-90s", 10000.0, 90000.0)]


def test_dry_run_and_no_overwrite(tmp_path):
    pj = tmp_path / "p.json"
    pj.write_text(json.dumps({"G_syne": 0.07}))
    out = tmp_path / "out"
    argv = ["--params", str(pj), "--tests", "baseline,ablation", "--body", "none", "--out", str(out), "--workers", "2",
            "--duration-ms", "6000", "--analysis-ms", "4000"]
    an.main(argv)
    rows = list(csv.DictReader(open(out / "ablation.csv")))
    assert len(rows) == 16 and {r["label"] for r in rows} >= {"intact", "-AS", "-VA"} and (out / "ablation.png").stat().st_size > 0
    assert len(list(csv.DictReader(open(out / "baseline.csv")))) == 6
    assert json.loads((out / "run_baseline_ablation.json").read_text())["config"]["duration_ms"] == 6000
    assert "drive_clipped" in rows[0] and rows[0]["p_ablate"] == ""
    with pytest.raises(SystemExit):
        an.main(argv)
    (out / "drive_traj.npz").write_bytes(b"")  # an existing trajectory file blocks a test too
    with pytest.raises(SystemExit):
        an.main(argv[:3] + ["drive"] + argv[4:])
    with pytest.raises(SystemExit):  # duplicate test names
        an.main(argv[:3] + ["baseline,baseline", "--body", "none", "--out", str(tmp_path / "o2")])


class _Serial:
    def __init__(self, max_workers=None):
        pass

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False

    def map(self, f, it):
        return map(f, it)


def test_silent_run_skips_body(tmp_path, monkeypatch):
    import dataclasses
    import math

    monkeypatch.setattr(an.body, "body_test", lambda *a, **k: pytest.fail("body must not run for a silent network"))
    cfg = dataclasses.replace(ScoreConfig(ensemble_k=1), duration_ms=6000.0, analysis_ms=4000.0)
    p = model.Params(I_AVA=0.0, I_AVB=0.0)
    res = an.analyze(p, cfg, ["drive"], ["held", "zero"], 1, tmp_path, pool_factory=_Serial)["drive"]
    assert res and all(r["body_skipped"] == "silent" for r in res)
    assert all(math.isnan(r[k]) for r in res for k in ("speed_held", "speed_zero", "straight_held", "straight_zero"))


def test_duration_dry_run(tmp_path):
    pj = tmp_path / "p.json"
    pj.write_text(json.dumps({"G_syne": 0.07}))
    out = tmp_path / "out_dur"
    argv = ["--params", str(pj), "--tests", "duration", "--body", "none", "--out", str(out), "--workers", "2",
            "--duration-ms", "4000", "--analysis-ms", "2000", "--long-duration-ms", "8000"]
    an.main(argv)
    rows = list(csv.DictReader(open(out / "duration.csv")))
    assert len(rows) == 2 * 3 * 4  # 2 commands x 3 ICs x 4 windows
    assert [r["window_label"] for r in rows[:4]] == ["2-4s", "4-6s", "6-8s", "2-8s"]
    assert {r["label"] for r in rows} == {"rest", "rand1", "rand2"}
    assert all(k in rows[0] for k in ("window_start_s", "window_end_s", "J_c", "failure", "phase_drift_cycles", "amp_drift_frac", "drift_flag"))
    assert (out / "duration.png").stat().st_size > 1000
    assert json.loads((out / "run_duration.json").read_text())["long_duration_ms"] == 8000.0
    with pytest.raises(SystemExit):
        an.main(argv)
    # long_duration_ms == config.duration_ms is rejected (windows must be distinct)
    with pytest.raises(ValueError):
        an.duration_windows(ScoreConfig(duration_ms=4000.0, analysis_ms=2000.0), 4000.0)
    with pytest.raises(SystemExit):
        an.main(["--params", str(pj), "--tests", "duration", "--body", "none", "--out", str(tmp_path / "o_bad"),
                 "--duration-ms", "4000", "--analysis-ms", "2000", "--long-duration-ms", "4000"])
    # Config with duration_ms > 90000 defaults cleanly to 3 * duration_ms
    long_cfg = ScoreConfig(duration_ms=100000.0, analysis_ms=20000.0)
    wins = an.duration_windows(long_cfg, 3.0 * long_cfg.duration_ms)
    assert len(wins) == 4 and len({w[0] for w in wins}) == 4 and wins[-1] == ("80-300s", 80000.0, 300000.0)


def test_duration_body_only_on_final_window_rest(tmp_path, monkeypatch):
    import dataclasses
    import numpy as np

    calls = []

    def _fake_body(t_ms, V, command, ends="held", K=10.0, amp=an.body.AMP, window_ms=20000.0, dv=None):
        calls.append((command, ends, window_ms))
        a = an.body.curvature(dv, ends, amp)
        return {"speed": 0.05, "straightness": 0.9, "traj": np.zeros((1, 3, an.body.N_ROD)),
                "kappa": 0.8 * a, "alpha_in": a, "message": ""}

    monkeypatch.setattr(an.body, "body_test", _fake_body)
    cfg = dataclasses.replace(ScoreConfig(ensemble_k=2), duration_ms=6000.0, analysis_ms=4000.0)
    res = an.analyze(model.Params(), cfg, ["duration"], ["held"], 1, tmp_path, pool_factory=_Serial, long_duration_ms=18000.0)["duration"]
    assert len(res) == 2 * 2 * 4
    # Exactly 2 body calls: rest IC x both commands on final window (14-18s) only
    assert len(calls) == 2 and {c for c, _, _ in calls} == {"AVA", "AVB"} and all(w == 4000.0 for _, _, w in calls)
    for r in res:
        if r["ic"] != "rest":
            assert r["body_skipped"] == "non_rest_ic"
        elif r["window_label"] != "14-18s":
            assert r["body_skipped"] == "non_final_window"
        else:
            assert r["body_skipped"] == ""
    assert (tmp_path / "duration_traj.npz").exists()
    z = np.load(tmp_path / "duration_traj.npz")
    assert any(k.startswith("kappa|") for k in z.files) and any(k.startswith("alpha_in|") for k in z.files)
