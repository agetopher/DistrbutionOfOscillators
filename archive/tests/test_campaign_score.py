"""Campaign scorer: never raises, deterministic, process-pool safe (short simulations)."""

from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pytest

from campaign.params import CampaignParams
import campaign.score as score_module
from campaign.config import ScoreConfig
from campaign.score import PENALTY, band_distance, objective, score

SHORT_MS = 3000.0
SHORT = ScoreConfig(duration_ms=SHORT_MS, analysis_ms=1500.0)


def test_band_distance():
    assert band_distance(1.3, (1.24, 1.63)) == 0.0
    assert band_distance(0.24, (1.24, 1.63)) == pytest.approx(1.0)
    assert band_distance(2.0, (1.24, 1.63)) == pytest.approx(0.37)
    assert band_distance(-0.2, (-1.43, -0.71)) == pytest.approx(0.51)


def test_invalid_parameters_give_penalized_record_not_exception():
    p = CampaignParams(G_syne=-0.1)
    rec = score(p, "AVB", config=SHORT)
    assert rec["status"] == "invalid_params" and "G_syne" in rec["error"]
    J, details = objective(p, config=SHORT)
    assert J == 2 * PENALTY
    assert details["AVA"]["failed"] == "invalid_params"


def test_bad_command_and_bad_ic_do_not_raise():
    assert score(CampaignParams(), "FWD", config=SHORT)["status"] == "invalid_params"
    assert score(CampaignParams(), "AVB", ic="banana", config=SHORT)["status"] == "exception"


def test_score_is_deterministic():
    p = CampaignParams(g_B=0.1)
    a, b = score(p, "AVB", config=SHORT), score(p, "AVB", config=SHORT)
    assert a["status"] == "ok"
    assert score_module.metrics_equal(a, b)


def _objective(p):
    return objective(p, config=SHORT)


def test_objective_process_pool_equals_serial():
    ps = [CampaignParams(), CampaignParams(G_gap_inter=0.045, tau_w=600.0)]
    serial = [_objective(p) for p in ps]
    with ProcessPoolExecutor(max_workers=2) as ex:
        pooled = list(ex.map(_objective, ps))
    assert [J for J, _ in pooled] == [J for J, _ in serial]
    for (_, dp), (_, ds) in zip(pooled, serial):
        for c in ("AVA", "AVB"):
            assert score_module.metrics_equal(dp[c]["record"], ds[c]["record"])
    assert all(np.isfinite(J) for J, _ in serial)
