"""The DE / campaign CSV schema is unchanged by Params.ablate (fast)."""

import model
import score
from metrics import ScoreConfig

OLD_PARAMS = ("G_syne G_syni G_gap_intra G_gap_inter w_ASVA_1 w_ASVA_2 w_DBDB w_VBDB tau_w g_w E_inh I_AVA I_AVB drive_gradient "
              "drive_gradient_mode g_B g_A tau_b gating placement gap_weights").split()  # Params fields at 4d98870


def test_row_columns_unchanged_since_4d98870():
    assert score.PARAM_COLUMNS == tuple(f"p_{n}" for n in OLD_PARAMS)
    assert not any("ablate" in c for c in score.ROW_COLUMNS)
    row = score.score(model.Params(ablate="DB"), "AVB", config=ScoreConfig(duration_ms=2000.0, analysis_ms=1000.0))
    assert set(row) - {"config_json"} == set(score.ROW_COLUMNS)


def test_ablated_start_is_rest_under_rand_ic_and_not_latched():
    p = model.Params(ablate="DB")
    s = model.System(p, "AVB")
    cells = model.ablated_cells(p.ablate)
    x = s.initial_state("rand", 1)
    assert (x[cells] == model.L).all() and (x[model.N + cells] == 0).all()
