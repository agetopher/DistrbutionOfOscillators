"""Body mapping geometry (no FEniCS needed): positions, ends handling, scaling, window resampling."""

import numpy as np
import pytest

import body
import model


def test_positions():
    assert body.POSITIONS.shape == (18,) and np.allclose(np.diff(body.POSITIONS), 0.70 / 18)
    assert np.isclose(body.POSITIONS[0], 0.15 + 0.35 / 18) and np.isclose(body.POSITIONS[-1], 0.85 - 0.35 / 18)


def test_curvature_ends_and_scaling():
    rng = np.random.default_rng(0)
    dv = rng.normal(size=(18, 7))
    u = np.linspace(0, 1, body.N_ROD)
    held, zero = body.curvature(dv, "held"), body.curvature(dv, "zero")
    assert held.shape == (95, 7) and np.isclose(np.abs(held).max(), 6.3) and np.isclose(np.abs(zero).max(), 6.3)
    out = (u < 0.15) | (u > 0.85)
    assert np.allclose(held[u < 0.15], held[u < 0.15][0]) and np.allclose(held[u > 0.85], held[u > 0.85][0])  # end values extended
    assert np.all(zero[out] == 0) and np.all(np.abs(zero[~out]).max(axis=0) > 0)
    with pytest.raises(ValueError):
        body.curvature(dv, "bad")


def test_spline_passes_through_the_muscle_positions():
    dv = np.cumsum(np.ones((18, 1)), axis=0)  # 1..18
    a = body.curvature(dv, "held", amp=18.0)
    u = np.linspace(0, 1, body.N_ROD)
    for j in (0, 5, 17):
        k = np.argmin(np.abs(u - body.POSITIONS[j]))
        assert abs(a[k, 0] - dv[j, 0]) < 0.5  # nearest rod point to muscle j carries about D_j - V_j


def test_dv_signal_window_and_order():
    t = np.arange(0.0, 30001.0, 10.0)
    V = np.zeros((model.N, t.size))
    V[model.CLASSES == 8] = 2.0
    V[model.CLASSES == 9] = 0.5
    dv = body.dv_signal(t, V)
    assert dv.shape == (18, 400) and np.allclose(dv, 1.5)
    V[np.flatnonzero(model.CLASSES == 8)[0]] = t  # first dorsal muscle ramps; window starts at 10 s
    assert np.isclose(body.dv_signal(t, V)[0, 0], 10000.0 - 0.5)


def test_body_test_without_simple_worm_is_nan(monkeypatch):
    import sys
    monkeypatch.setitem(sys.modules, "simple_worm", None)
    monkeypatch.setitem(sys.modules, "simple_worm.controls", None)
    r = body.body_test(np.arange(0.0, 30001.0, 10.0), np.zeros((model.N, 3001)), "AVB")
    assert np.isnan(r["speed"]) and "unavailable" in r["message"]
    assert r["kappa"] is None and r["alpha_in"] is None


def test_body_test_returns_kappa_and_alpha_in_with_fake_worm(monkeypatch):
    import sys
    import types

    class _FakeFrame:
        def __init__(self, alpha):
            self.x = np.zeros((3, body.N_ROD))
            self.x[0] = np.linspace(1.0, 0.0, body.N_ROD)
            self.alpha = 0.8 * alpha

        def to_numpy(self):
            return self

    class _FakeControls:
        def __init__(self, alpha, beta, gamma):
            self.alpha = alpha

        def to_fenics(self, worm):
            return self

    class _FakeWorm:
        def __init__(self, n, dt):
            self.n, self.dt, self._k = n, dt, 0

        def initialise(self, MP=None):
            pass

        def update_solution(self, ctrl):
            self._k += 1
            f = _FakeFrame(ctrl.alpha)
            f.x[0] += 0.01 * self._k
            return f

    sw = types.ModuleType("simple_worm")
    sw_ctrl = types.ModuleType("simple_worm.controls")
    sw_ctrl.ControlsNumpy = _FakeControls
    sw_mp = types.ModuleType("simple_worm.material_parameters")
    sw_mp.MaterialParametersFenics = lambda K=10.0: K
    sw_w = types.ModuleType("simple_worm.worm")
    sw_w.Worm = _FakeWorm
    for name, mod in (("simple_worm", sw), ("simple_worm.controls", sw_ctrl),
                      ("simple_worm.material_parameters", sw_mp), ("simple_worm.worm", sw_w)):
        monkeypatch.setitem(sys.modules, name, mod)

    dv = np.sin(np.linspace(0, 2 * np.pi, 18)[:, None] - np.linspace(0, 4 * np.pi, 20)[None, :])
    r = body.body_test(None, None, "AVB", window_ms=1000.0, dv=dv)
    assert r["message"] == "" and r["kappa"].shape == (body.N_ROD, 20) and r["alpha_in"].shape == (body.N_ROD, 20)
    assert np.allclose(r["kappa"], 0.8 * r["alpha_in"])
    assert np.isfinite(r["speed"]) and r["speed"] > 0 and np.isfinite(r["straightness"])


def test_plot_kymogram_writes_png(tmp_path):
    u = np.linspace(0.0, 1.0, body.N_ROD)[:, None]
    t = np.arange(40)[None, :] * body.DT_S
    alpha_in = 6.3 * np.sin(2.0 * np.pi * (0.5 * t - 1.2 * u))
    kappa = 0.7 * alpha_in
    out = tmp_path / "kym.png"
    body.plot_kymogram(alpha_in, kappa, out, title="synthetic AVB", dt_s=body.DT_S, speed=0.08, straightness=0.95)
    assert out.exists() and out.stat().st_size > 1000
    with pytest.raises(ValueError):
        body.plot_kymogram(alpha_in, kappa[:, :10], out)
    with pytest.raises(ValueError):
        body.plot_kymogram(np.empty((0, 0)), np.empty((0, 0)), out)
    with pytest.raises(ValueError):
        body.plot_kymogram(alpha_in, kappa, out, dt_s=0.0)


def test_body_kymograms_cli_and_no_overwrite(tmp_path, monkeypatch):
    import csv
    import sys
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(root))
    sys.path.insert(0, str(root / "scripts"))
    import body_kymograms as bk
    import run_de

    gen_dir = tmp_path / "de_run"
    gen_dir.mkdir()
    x0 = run_de.default_x()
    np.savez(gen_dir / "gen_0000.npz", population=x0[None, :], energies=np.array([1.0]), best_x=x0, best_J=1.0, generation=0)

    # Invalid point spec fails before creating output dir
    bad_out = tmp_path / "never_created"
    with pytest.raises(SystemExit):
        bk.main(["--point", str(gen_dir / "missing.npz:0"), "--out", str(bad_out)])
    assert not bad_out.exists()

    def _fake_body(t_ms, V, command, ends="held", K=10.0, amp=body.AMP, window_ms=20000.0, dv=None):
        a = body.curvature(body.dv_signal(t_ms, V, window_ms), ends, amp)
        return {"speed": 0.05, "straightness": 0.9, "traj": np.zeros((1, 3, body.N_ROD)),
                "kappa": 0.8 * a, "alpha_in": a, "message": ""}

    monkeypatch.setattr(bk.body, "body_test", _fake_body)
    out = tmp_path / "kym_out"
    # Use 6000/4000 ms so default Params is a rhythm under both commands
    argv = ["--point", f"{gen_dir / 'gen_0000.npz'}:0", "--ic", "rest", "--ends", "held", "--K", "10",
            "--out", str(out), "--duration-ms", "6000", "--analysis-ms", "4000"]
    bk.main(argv)
    rows = list(csv.DictReader(open(out / "summary.csv")))
    assert len(rows) == 2 and {r["command"] for r in rows} == {"AVB", "AVA"}
    z = np.load(out / "kymograms.npz")
    assert any(k.startswith("kappa|") for k in z.files) and any(k.startswith("alpha_in|") for k in z.files)
    assert all((out / r["kymogram_png"]).stat().st_size > 1000 for r in rows)
    with pytest.raises(SystemExit):
        bk.main(argv)

    # Silent network skips body_test unless --force-body is passed
    silent_x = x0.copy()
    silent_x[run_de.NAMES.index("I_AVA")] = np.log(1e-6)
    silent_x[run_de.NAMES.index("I_AVB")] = np.log(1e-6)
    np.savez(gen_dir / "gen_silent.npz", population=silent_x[None, :], energies=np.array([2000.0]), best_x=silent_x, best_J=2000.0, generation=0)
    monkeypatch.setattr(bk.body, "body_test", lambda *a, **k: pytest.fail("body must be skipped for silent network"))
    out_s = tmp_path / "kym_silent"
    bk.main(["--point", f"{gen_dir / 'gen_silent.npz'}:0", "--out", str(out_s), "--duration-ms", "3000", "--analysis-ms", "1500"])
    srows = list(csv.DictReader(open(out_s / "summary.csv")))
    assert all(r["body_message"] == "skipped (silent)" and r["kymogram_png"] == "" for r in srows)
    assert not (out_s / "kymograms.npz").exists()
