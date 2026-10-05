"""Campaign parameter object and model extensions (fast checks; no long simulations)."""

import numpy as np
import pytest
from scipy.optimize._numdiff import approx_derivative

import network
import settings
from campaign import model
from campaign.params import ALL_CLASSES, MOTIFS, N_SEG, SEG, CampaignParams, apply, from_dict


def setup_function():
    settings.reset_defaults()
    network.configure()


def random_state(setup, seed=0):
    rng = np.random.default_rng(seed)
    x = model.initial_state(setup)
    x[: network.N_CELLS] = rng.uniform(-75.0, -30.0, network.N_CELLS)
    x[network.N_CELLS: 2 * network.N_CELLS] = rng.uniform(0.0, 5.0, network.N_CELLS)
    if setup.proprio_matrix is not None:
        x[2 * network.N_CELLS:] = rng.normal(0.0, 5.0, N_SEG)
    return x


def test_defaults_reproduce_network_configuration_exactly():
    s = apply(CampaignParams(), "AVB")
    o = s.settings_overrides
    assert o["G_gap"] == settings.DEFAULTS["G_gap"]
    np.testing.assert_array_equal(o["GJ_conn"], network.GJ_CONN)
    np.testing.assert_array_equal(o["E_conn"], network.E_CONN)
    assert (o["G_syne"], o["G_syni"], o["tau_w"], o["beta"]) == tuple(
        settings.DEFAULTS[k] for k in ("G_syne", "G_syni", "tau_w", "beta"))
    np.testing.assert_array_equal(s.current, network.drive_vector(IAVB=2.5))
    np.testing.assert_array_equal(apply(CampaignParams(), "AVA").current, network.drive_vector(IAVA=3.0))
    assert "recovery_free_indices" not in s.rhs_kwargs
    np.testing.assert_array_equal(s.rhs_kwargs["passive_indices"], network.muscle_indices())
    assert s.proprio_matrix is None
    assert model.initial_state(s).size == 2 * network.N_CELLS


def test_apply_leaves_settings_untouched_and_configured_restores():
    before = {k: getattr(settings, k) for k in ("G_gap", "G_syne", "tau_w", "beta", "GJ_conn")}
    s = apply(CampaignParams(G_syne=0.1, tau_w=900.0, G_gap_inter=0.0), "AVA")
    assert all(getattr(settings, k) is v for k, v in before.items())
    with model.configured(s):
        assert settings.G_syne == 0.1 and settings.tau_w == 900.0
    assert all(getattr(settings, k) is v for k, v in before.items())


def effective_gap(p):
    o = apply(p, "AVB").settings_overrides
    return o["G_gap"] * o["GJ_conn"]


def test_split_gap_and_motif_weights():
    seg = np.arange(network.N_CELLS) // SEG
    inter = seg[:, None] != seg[None, :]
    G = network.GJ_CONN
    e = effective_gap(CampaignParams(G_gap_intra=0.01, G_gap_inter=0.05))
    np.testing.assert_allclose(e[~inter], 0.01 * G[~inter])
    np.testing.assert_allclose(e[inter], 0.05 * G[inter])
    for name, (a, b) in MOTIFS.items():
        e = effective_gap(CampaignParams(**{name: 0.5}))
        diff = np.argwhere(~np.isclose(e, 0.03 * G))
        expected = {(s * SEG + a, (s + 1) * SEG + b) for s in range(N_SEG - 1)}
        expected |= {(j, i) for i, j in expected}
        assert {tuple(d) for d in diff} == expected, name
        for i, j in expected:
            assert G[i, j] == 1.0 and np.isclose(e[i, j], 0.015)
    # intra = 0 still works (scalar falls back to 1)
    e = effective_gap(CampaignParams(G_gap_intra=0.0))
    assert np.all(e[~inter] == 0) and np.allclose(e[inter], 0.03 * G[inter])


def test_drive_gradient_and_placement():
    s = apply(CampaignParams(drive_gradient=0.1), "AVB")
    seg = np.arange(network.N_CELLS) // SEG
    np.testing.assert_allclose(s.current, network.drive_vector(IAVB=2.5) * (1 + 0.1 * seg))
    s = apply(CampaignParams(placement=("AS", "DA", "DB", "VD", "VB")), "AVA")
    rf = s.rhs_kwargs["recovery_free_indices"]
    assert set(network.classes[rf]) == {4, 7}
    assert from_dict(CampaignParams(placement=("DB",)).to_dict()).placement == ("DB",)
    assert from_dict({"placement": ""}).placement == ()
    assert CampaignParams().placement == ALL_CLASSES


def test_proprioception_matrices_and_gating():
    c = network.classes
    seg = np.arange(network.N_CELLS) // SEG
    s = apply(CampaignParams(g_B=0.2, g_A=0.3), "AVB")
    M = s.proprio_matrix
    assert M.shape == (network.N_CELLS, N_SEG)
    assert np.all(M[(c == 3) & (seg == 0)] == 0) and np.all(M[(c == 2) & (seg == N_SEG - 1)] == 0)
    assert M[np.flatnonzero((c == 3) & (seg == 2))[0], 1] == 0.2
    assert M[np.flatnonzero((c == 6) & (seg == 2))[0], 1] == -0.2
    assert M[np.flatnonzero((c == 2) & (seg == 2))[0], 3] == 0.3
    assert M[np.flatnonzero((c == 7) & (seg == 2))[0], 3] == -0.3
    assert np.count_nonzero(M[(c != 2) & (c != 3) & (c != 6) & (c != 7)]) == 0
    np.testing.assert_allclose(s.kappa_readout.sum(axis=1), 0.0, atol=1e-12)
    gated_b = apply(CampaignParams(g_B=0.2, g_A=0.3, gating=True), "AVB").proprio_matrix
    gated_a = apply(CampaignParams(g_B=0.2, g_A=0.3, gating=True), "AVA").proprio_matrix
    assert np.count_nonzero(gated_b[np.isin(c, (2, 7))]) == 0 and np.count_nonzero(gated_b[np.isin(c, (3, 6))]) > 0
    assert np.count_nonzero(gated_a[np.isin(c, (3, 6))]) == 0 and np.count_nonzero(gated_a[np.isin(c, (2, 7))]) > 0
    assert model.initial_state(s).size == 2 * network.N_CELLS + N_SEG


def test_problems_flag_invalid_parameters():
    assert CampaignParams().problems() == []
    assert any("G_syne" in p for p in CampaignParams(G_syne=-0.1).problems())
    assert any("tau_b" in p for p in CampaignParams(tau_b=0.0).problems())
    assert any("placement" in p for p in CampaignParams(placement=("XX",)).problems())


def test_default_rhs_is_network_rhs_vw():
    s = apply(CampaignParams(placement=("AS", "DA", "DB", "VD", "VB")), "AVA")
    x = random_state(s)
    with model.configured(s):
        settings.reset_defaults()  # make sure configured() alone supplies everything rhs_vw reads
    with model.configured(s):
        got = model.make_rhs(s)(0.0, x)
        want = network.rhs_vw(x, s.current, **s.rhs_kwargs)
    np.testing.assert_array_equal(got, want)


def loop_proprio_rhs(s, g_b, g_a, tau_b):
    """The 10/5 loop implementation (experiments/mechanism_matrix/proprioception_network.py)."""
    c, N = network.classes, network.N_CELLS
    seg = np.arange(N) // SEG
    by = lambda k: [np.flatnonzero((c == k) & (seg == q)) for q in range(N_SEG)]
    dm, vm, da, db, vb, va = by(8), by(9), by(2), by(3), by(6), by(7)

    def rhs(_, x):
        y, kappa = x[: 2 * N], x[2 * N:]
        V = y[:N]
        cur = s.current.copy()
        for q in range(N_SEG):
            if q > 0:
                cur[db[q]] += g_b * kappa[q - 1]
                cur[vb[q]] -= g_b * kappa[q - 1]
            if q < N_SEG - 1:
                cur[da[q]] += g_a * kappa[q + 1]
                cur[va[q]] -= g_a * kappa[q + 1]
        drive = np.array([V[dm[q]].mean() - V[vm[q]].mean() for q in range(N_SEG)])
        return np.concatenate([network.rhs_vw(y, cur, **s.rhs_kwargs), (drive - kappa) / tau_b])

    return rhs


@pytest.mark.parametrize("g_b,g_a", [(0.2, 0.0), (0.0, 0.3), (0.2, 0.3)])
def test_vectorized_proprioception_matches_loop(g_b, g_a):
    s = apply(CampaignParams(g_B=g_b, g_A=g_a, tau_b=150.0), "AVB")
    x = random_state(s, seed=1)
    with model.configured(s):
        np.testing.assert_allclose(model.make_rhs(s)(0.0, x), loop_proprio_rhs(s, g_b, g_a, 150.0)(0.0, x),
                                   rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("p", [
    CampaignParams(),
    CampaignParams(placement=("AS", "DA", "DB", "VD", "VB"), G_gap_inter=0.05, w_DBDB=0.3, drive_gradient=-0.1),
    CampaignParams(g_B=0.2, g_A=0.1, tau_b=80.0, beta=1.2, tau_w=700.0, G_syni=0.08),
])
def test_fast_system_matches_rhs_and_jacobian(p):
    for command in ("AVA", "AVB"):
        s = apply(p, command)
        x = random_state(s, seed=2)
        with model.configured(s):
            fs = model.FastSystem(s)
            f0 = model.make_rhs(s)
            np.testing.assert_allclose(fs.rhs(0.0, x), f0(0.0, x), rtol=1e-10, atol=1e-10)
            Jn = approx_derivative(lambda y: f0(0.0, y), x, method="3-point")
            np.testing.assert_allclose(fs.jac(0.0, x), Jn, atol=1e-7)
