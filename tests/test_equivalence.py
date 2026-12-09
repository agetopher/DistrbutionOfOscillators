"""Acceptance 1: the core RHS equals the archived ``campaign.model`` RHS (rhs_vw + proprioception) to 1e-10 relative,
and the analytic sparse Jacobian equals finite differences and the archived dense analytic Jacobian."""

import sys
from pathlib import Path

import numpy as np
import pytest

import model

ARCHIVE_SRC = Path(__file__).resolve().parents[1] / "archive" / "src"
sys.path.insert(0, str(ARCHIVE_SRC))
old_params = pytest.importorskip("campaign.params")
old_model = pytest.importorskip("campaign.model")
old_settings = pytest.importorskip("settings")

RICH = dict(G_syne=0.09, G_syni=0.06, G_gap_intra=0.02, G_gap_inter=0.05, w_ASVA_1=0.5, w_ASVA_2=1.7, w_DBDB=1.5,
            w_VBDB=0.3, gap_weights="2:4-4=0.3;6-5=2.0;1:8-7=0.0", tau_w=300.0, g_w=1.1, I_AVA=3.3, I_AVB=2.2,
            drive_gradient=0.1, drive_gradient_mode="mean_preserving", g_B=0.2, g_A=0.15, tau_b=80.0,
            placement="AS+DA+VA+VB")
CASES = {
    "default": {},
    "rich": RICH,
    "rich_gated": {**RICH, "gating": True},
    "raw_gradient_clipped": dict(drive_gradient=-0.3, g_B=0.1, placement="DB+VB"),
    "no_w": dict(placement="", g_A=0.2),
}


def old_pair(kw, command, E_inh=None):
    """(old rhs, old FastSystem, new System) for the same parameters; old objects must run inside ``configured``."""
    new_kw = {k: v for k, v in kw.items() if k != "E_inh"}
    if "placement" in new_kw:
        new_kw["placement"] = old_params.parse_placement(new_kw["placement"])
    setup = old_params.apply(old_params.CampaignParams(**new_kw), command)
    if E_inh is not None:
        setup.settings_overrides["E_syni"] = E_inh
    return setup, model.System(model.Params(**kw, **({} if E_inh is None else {"E_inh": E_inh})), command)


def states(system, rng, n=20):
    out = []
    for _ in range(n):
        x = np.concatenate([rng.uniform(-80, -28, model.N), rng.uniform(0, 15, model.N), rng.normal(0, 3, system.n_k)])
        out.append(x)
    return out


@pytest.mark.parametrize("name", CASES)
@pytest.mark.parametrize("command", model.COMMANDS)
@pytest.mark.parametrize("E_inh", [None, -85.0])
def test_rhs_and_jacobian_match_archive(name, command, E_inh):
    setup, new = old_pair(CASES[name], command, E_inh)
    rng = np.random.default_rng(1)
    with old_model.configured(setup):
        rhs_old, fast_old = old_model.make_rhs(setup), old_model.FastSystem(setup)
        for x in states(new, rng):
            a, b = rhs_old(0.0, x), new.rhs(0.0, x)
            np.testing.assert_allclose(b, a, rtol=1e-10, atol=1e-12)
            np.testing.assert_allclose(new.jac(0.0, x).toarray(), fast_old.jac(0.0, x), rtol=1e-10, atol=1e-13)


@pytest.mark.parametrize("name", ["default", "rich_gated"])
def test_jacobian_matches_finite_differences(name):
    new = model.System(model.Params(**CASES[name]), "AVB")
    rng = np.random.default_rng(2)
    for x in states(new, rng, n=3):
        h, J = 1e-6, new.jac(0.0, x).toarray()
        fd = np.column_stack([(new.rhs(0, x + h * e) - new.rhs(0, x - h * e)) / (2 * h) for e in np.eye(new.n)])
        np.testing.assert_allclose(J, fd, rtol=1e-4, atol=1e-6)


@pytest.mark.parametrize("command", model.COMMANDS)
def test_metrics_match_archived_campaign_metrics(command):
    """Merged/trimmed metrics give the archived values (default 'dv' frequency rule) on the same simulated traces."""
    import metrics
    import simulate
    from campaign import metrics as old_metrics
    from campaign.config import ScoreConfig as OldConfig

    sol = simulate.simulate(model.Params(), command, duration_ms=9000.0)
    t, V = sol.t[300:] - sol.t[300], sol.y[:model.N, 300:]
    kw = dict(min_cycles=0.0)
    a = old_metrics.run_metrics(t, V, config=OldConfig(duration_ms=9000.0, analysis_ms=6000.0, **kw))
    b = metrics.run_metrics(t, V, metrics.ScoreConfig(duration_ms=9000.0, analysis_ms=6000.0, **kw))
    assert set(b) - set(a) == {
        "phase_drift_cycles", "amp_drift_frac", "drift_flag",
        "dc_h1", "pk_asym", "h2_h1", "h3_h1", "mid_amp_ratio",
    }
    for k in sorted(set(a) & set(b)):
        np.testing.assert_allclose(np.asarray(a[k], dtype=float) if k != "classification" else 0.0,
                                   np.asarray(b[k], dtype=float) if k != "classification" else 0.0, rtol=1e-9, atol=1e-12, err_msg=k)
    assert a["classification"] == b["classification"]
