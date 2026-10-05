"""Campaign scorer: never raises, deterministic, process-pool safe (short simulations)."""

from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pytest

from campaign.params import CampaignParams
from campaign.score import PENALTY, band_distance, objective, score

SHORT_MS = 3000.0


def test_band_distance():
    assert band_distance(1.3, (1.24, 1.63)) == 0.0
    assert band_distance(0.24, (1.24, 1.63)) == pytest.approx(1.0)
    assert band_distance(2.0, (1.24, 1.63)) == pytest.approx(0.37)
    assert band_distance(-0.2, (-1.43, -0.71)) == pytest.approx(0.51)


def test_invalid_parameters_give_penalized_record_not_exception():
    p = CampaignParams(G_syne=-0.1)
    rec = score(p, "AVB", duration_ms=SHORT_MS)
    assert rec["status"] == "invalid_params" and "G_syne" in rec["error"]
    J, details = objective(p, duration_ms=SHORT_MS)
    assert J == 2 * PENALTY
    assert details["AVA"]["failed"] == "invalid_params"


def test_bad_command_and_bad_ic_do_not_raise():
    assert score(CampaignParams(), "FWD", duration_ms=SHORT_MS)["status"] == "invalid_params"
    assert score(CampaignParams(), "AVB", ic="banana", duration_ms=SHORT_MS)["status"] == "exception"


def test_score_is_deterministic():
    p = CampaignParams(g_B=0.1)
    a, b = score(p, "AVB", duration_ms=SHORT_MS), score(p, "AVB", duration_ms=SHORT_MS)
    assert a["status"] == "ok"
    np.testing.assert_equal(a, b)


def _objective(p):
    return objective(p, duration_ms=SHORT_MS)


def test_objective_process_pool_equals_serial():
    ps = [CampaignParams(), CampaignParams(G_gap_inter=0.045, tau_w=600.0)]
    serial = [_objective(p) for p in ps]
    with ProcessPoolExecutor(max_workers=2) as ex:
        pooled = list(ex.map(_objective, ps))
    np.testing.assert_equal(pooled, serial)
    assert all(np.isfinite(J) for J, _ in serial)
