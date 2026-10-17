"""Core model: parameters, gap weights, drives, placement, proprioception matrices, initial states (fast)."""

import numpy as np
import pytest

import model
from model import MOTIFS, N, N_SEG, SEG, SEGMENT, Params, System


def test_defaults_are_the_control():
    p = Params()
    assert (p.G_syne, p.G_syni, p.G_gap_intra, p.G_gap_inter, p.tau_w, p.g_w, p.E_inh) == (0.07, 0.05, 0.03, 0.03, 400.0, 1.03, -100.0)
    assert p.placement == model.ALL_CLASSES and p.problems() == []
    np.testing.assert_array_equal(model.gap_conductance(p), 0.03 * model.GJ_CONN)
    for command, amp in (("AVA", 3.0), ("AVB", 2.5)):
        cur = model.command_current(p, command)
        assert set(np.unique(cur)) == {0.0, amp}
        assert set(model.CLASSES[cur > 0]) == set(model.TARGETS[command])


def test_params_are_frozen_and_round_trip():
    p = Params(placement="DB+VB", gap_weights="3:4-4=0.5;0-9=2")
    with pytest.raises(Exception):
        p.G_syne = 1.0
    assert p.placement == ("DB", "VB") and p.gap_weights == (("0-9", 2.0), ("3:4-4", 0.5))
    assert model.params_from_dict({f"p_{k}": str(v) if not isinstance(v, str) else v for k, v in p.to_dict().items()}) == p
    assert model.params_from_dict({"placement": ""}).placement == ()
    assert model.params_from_dict({"gating": "True"}).gating is True


def test_problems():
    assert any("G_syne" in s for s in Params(G_syne=-0.1).problems())
    assert any("tau_b" in s for s in Params(tau_b=0.0).problems())
    assert any("placement" in s for s in Params(placement=("XX",)).problems())
    assert any("gap_weights" in s for s in Params(gap_weights="1-2=0.5").problems())
    assert any("drive_gradient_mode" in s for s in Params(drive_gradient_mode="x").problems())
    with pytest.raises(ValueError):
        Params(gap_weights=(("0-9", 1.0), ("00-9", 2.0)))  # same key twice


def effective_gap(p):
    return model.gap_conductance(p)


def test_split_gap_and_motif_weights():
    inter = SEGMENT[:, None] != SEGMENT[None, :]
    G = model.GJ_CONN
    e = effective_gap(Params(G_gap_intra=0.01, G_gap_inter=0.05))
    np.testing.assert_allclose(e[~inter], 0.01 * G[~inter])
    np.testing.assert_allclose(e[inter], 0.05 * G[inter])
    for name, (a, b) in MOTIFS.items():
        e = effective_gap(Params(**{name: 0.5}))
        diff = {tuple(d) for d in np.argwhere(~np.isclose(e, 0.03 * G))}
        expected = {(s * SEG + a, (s + 1) * SEG + b) for s in range(N_SEG - 1)}
        expected |= {(j, i) for i, j in expected}
        assert diff == expected, name
    # per-boundary weight on a pair without a named motif; symmetric
    e = effective_gap(Params(gap_weights="2:4-4=0.0"))
    assert e[2 * SEG + 4, 3 * SEG + 4] == 0 == e[3 * SEG + 4, 2 * SEG + 4] and e[SEG + 4, 2 * SEG + 4] == 0.03
    assert np.all(effective_gap(Params(G_gap_intra=0.0))[~inter] == 0)
    np.testing.assert_array_equal(e, e.T)


def test_drive_gradient_modes_and_clipping():
    seg = SEGMENT
    base = model.command_current(Params(), "AVB")
    np.testing.assert_allclose(model.command_current(Params(drive_gradient=0.1), "AVB"), base * (1 + 0.1 * seg))
    scale, clipped = model.drive_scales(Params(drive_gradient=0.1, drive_gradient_mode="mean_preserving"))
    assert scale.mean() == pytest.approx(1.0) and not clipped
    scale, clipped = model.drive_scales(Params(drive_gradient=-0.3))
    assert clipped and scale.min() == 0.0


def test_placement_removes_recovery():
    s = System(Params(placement=("AS", "DA", "DB", "VD", "VB")), "AVA")
    assert set(model.CLASSES[(model.CLASSES <= 7) & ~s.has_w]) == {4, 7}
    assert not s.has_w[model.CLASSES >= 8].any() and not model.NEURON[model.CLASSES >= 8].any()
    x = s.initial_state()
    x[N:2 * N] = 5.0
    assert np.all(s.rhs(0, x)[N:2 * N][~s.has_w] == 0.0)


def test_proprioception_matrices_and_gating():
    c = model.CLASSES
    M, R = model.proprio_matrices(Params(g_B=0.2, g_A=0.3), "AVB")
    assert M.shape == (N, N_SEG) and np.all(M[(c == 3) & (SEGMENT == 0)] == 0) and np.all(M[(c == 2) & (SEGMENT == N_SEG - 1)] == 0)
    assert M[np.flatnonzero((c == 3) & (SEGMENT == 2))[0], 1] == 0.2 and M[np.flatnonzero((c == 6) & (SEGMENT == 2))[0], 1] == -0.2
    assert M[np.flatnonzero((c == 2) & (SEGMENT == 2))[0], 3] == 0.3 and M[np.flatnonzero((c == 7) & (SEGMENT == 2))[0], 3] == -0.3
    np.testing.assert_allclose(R.sum(axis=1), 0.0, atol=1e-12)
    gb, _ = model.proprio_matrices(Params(g_B=0.2, g_A=0.3, gating=True), "AVB")
    ga, _ = model.proprio_matrices(Params(g_B=0.2, g_A=0.3, gating=True), "AVA")
    assert not gb[np.isin(c, (2, 7))].any() and gb[np.isin(c, (3, 6))].any()
    assert not ga[np.isin(c, (3, 6))].any() and ga[np.isin(c, (2, 7))].any()
    assert model.proprio_matrices(Params(g_B=0.2, gating=True), "AVA") == (None, None)
    assert System(Params(g_B=0.2), "AVB").n == 2 * N + N_SEG and System(Params(), "AVB").n == 2 * N


def test_strict_parsing():
    vals = ("True", "yes", "1", "1.0", "NO", "0", "0.0", "false", True)
    assert [model.parse_bool(v) for v in vals] == [True, True, True, True, False, False, False, False, True]
    with pytest.raises(ValueError):
        model.parse_bool("maybe")
    with pytest.raises(ValueError, match="g_w"):
        model.params_from_dict({"p_beta": "1.0"})
    with pytest.raises(ValueError, match="G_syn"):
        model.params_from_dict({"G_syn": "0.1"})
    with pytest.raises(ValueError):
        model.params_from_dict({"gating": "maybe"})


def test_jacobian_pattern_positions():
    s = System(Params(placement=("DB", "VB"), g_B=0.1), "AVB")
    x = s.initial_state("rand", 3)
    np.testing.assert_allclose(s.jac(0, x).toarray()[N + np.flatnonzero(s.has_w), np.flatnonzero(s.has_w)],
                               np.where(x[:N][s.has_w] > model.T, s.p.g_w / s.p.tau_w, 0.0))


def test_initial_states():
    s = System(Params(), "AVB")
    x = s.initial_state()
    assert np.all(x[:N] == model.L) and np.all(x[N:] == 0)
    assert model.parse_ic("rand3") == ("rand", 3) and model.parse_ic("rest", 7) == ("rest", 0)
    r1, r2 = s.initial_state("rand", 4), s.initial_state("rand", 4)
    np.testing.assert_array_equal(r1, r2)
    assert r1[:N].min() >= model.L and r1[:N].max() <= model.H
    assert np.abs(s.initial_state("perturb", 1)[:N] - model.L).max() <= 1e-6
    with pytest.raises(ValueError):
        model.parse_ic("banana")

