"""Campaign defaults and extensions reproduce the 10/5 reference results (30 s runs).

Slow (about 15-20 s per run): skipped unless DOO_SLOW=1.
Reference values: results/mechanism_matrix/intersegment_knockout/summary.csv (control rows,
placement AS+DA+DB+DD+VD+VB+VA) and .../proprioception_network/summary_tau100.csv
(B_anterior, gain 0.2), both produced by joblib workers with one BLAS thread each.
"""

import os

import pytest

from campaign.params import CampaignParams
from campaign.config import LEGACY_10_5
from campaign.score import score

pytestmark = pytest.mark.skipif(os.environ.get("DOO_SLOW") != "1", reason="set DOO_SLOW=1 for 30 s reference runs")


@pytest.mark.parametrize("params,command,expected,tol", [
    (CampaignParams(), "AVA", -0.2124060962986165, 1e-4),
    (CampaignParams(), "AVB", -0.25573602536685486, 1e-4),
    (CampaignParams(w_ASVA_1=0.0), "AVB", -0.03199712099949268, 0.005),
    (CampaignParams(w_ASVA_1=0.0), "AVA", -0.20645912863732493, 0.005),
    (CampaignParams(g_B=0.2, tau_b=100.0), "AVB", 0.18892350185067167, 0.005),
    (CampaignParams(g_B=0.2, tau_b=100.0), "AVA", 0.5795673653736523, 0.005),
])
def test_reference_spans(params, command, expected, tol):
    rec = score(params, command, config=LEGACY_10_5)
    assert rec["status"] == "ok"
    assert abs(rec["pa_cycles"] - expected) < tol
