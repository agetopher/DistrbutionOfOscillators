"""Core reproduces the 10/5 reference spans (30 s protocol, first half discarded).  Slow (~7 s per run): DOO_SLOW=1.

AVB control: -0.25574 (10/5 reference -0.25574; new solver path agrees to < 1e-5).  The AVA control row is irregular, so its
single-run value is NOT pinned (old code -0.2124, core -0.328 at the same start); it is compared as an ensemble by
scripts/acceptance/ava_ensemble.py.  Also tests ``run_campaign.py`` end to end on a two-row table (short runs).
"""

import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import model
from metrics import ScoreConfig
from score import score

ROOT = Path(__file__).resolve().parents[1]
slow = pytest.mark.skipif(os.environ.get("DOO_SLOW") != "1", reason="set DOO_SLOW=1 for 30 s reference runs")
CANONICAL = ScoreConfig(analysis_ms=15000.0)  # 30 s, first half discarded


@slow
def test_avb_control_span():
    rec = score(model.Params(), "AVB", config=CANONICAL)
    assert rec["status"] == "ok" and rec["classification"] == "rhythm"
    assert abs(rec["pa_cycles"] - (-0.25573602536685486)) < 1e-4


@slow
def test_proprioception_and_knockout_spans_close_to_10_5():
    rec = score(model.Params(w_ASVA_1=0.0), "AVB", config=CANONICAL)
    assert abs(rec["pa_cycles"] - (-0.03199712099949268)) < 0.005
    rec = score(model.Params(g_B=0.2, tau_b=100.0), "AVB", config=CANONICAL)
    assert abs(rec["pa_cycles"] - 0.18892350185067167) < 0.005


def test_run_campaign_end_to_end(tmp_path):
    table = tmp_path / "t.csv"
    table.write_text("id,G_syne,command,placement\na,0.07,AVB,AS+DA+DB+DD+VD+VB+VA\nb,0.08,both,\n")
    cfg = tmp_path / "c.json"
    cfg.write_text(json.dumps(ScoreConfig(duration_ms=3000.0, analysis_ms=1500.0).to_dict()))
    out = tmp_path / "out"
    run = [sys.executable, str(ROOT / "run_campaign.py"), str(table), "--out", str(out), "--config", str(cfg)]
    subprocess.run(run + ["--rows", "0:2"], check=True, capture_output=True)
    lines = (out / "rows_0_2.csv").read_text().splitlines()
    assert len(lines) == 1 + 3  # header + (row 0 AVB) + (row 1 AVA, AVB)
    header = lines[0].split(",")
    assert header[:2] == ["table_row", "id"] and "git_commit" in header and "p_G_syne" in header and "metric_hash" in header
    subprocess.run(run + ["--chunk", "1", "--task", "1"], check=True, capture_output=True)
    assert len((out / "rows_1_2.csv").read_text().splitlines()) == 1 + 2
    # never overwrites: the second run of the same chunk is refused and the file is untouched
    before = (out / "rows_1_2.csv").read_text()
    r = subprocess.run(run + ["--chunk", "1", "--task", "1"], capture_output=True, text=True)
    assert r.returncode == 1 and "refusing to overwrite" in r.stderr and (out / "rows_1_2.csv").read_text() == before
    # a surplus array task exits cleanly without a file; negative indices are rejected
    r = subprocess.run(run + ["--chunk", "1", "--task", "7"], capture_output=True, text=True)
    assert r.returncode == 0 and not list(out.glob("rows_7*"))
    assert subprocess.run(run + ["--rows", "-1:2"], capture_output=True).returncode == 2
    # the whole table is validated before anything runs: row 1 is bad, so row 0 must not be run either
    bad = tmp_path / "bad.csv"
    bad.write_text("G_syne,ic_seed\n0.07,0\nabc,0\n")
    out2 = tmp_path / "out2"
    r = subprocess.run([sys.executable, str(ROOT / "run_campaign.py"), str(bad), "--out", str(out2), "--rows", "0:1"],
                       capture_output=True, text=True)
    assert r.returncode == 2 and "table row 1" in r.stderr and not out2.exists()
    for text in ("G_syn\n0.07\n", "p_beta\n1.0\n", "ic_seed\n1.5\n", "gap_weights\n0-9=1;00-9=2\n", "gating\nmaybe\n"):
        bad.write_text(text)
        assert subprocess.run([sys.executable, str(ROOT / "run_campaign.py"), str(bad), "--out", str(out2)],
                              capture_output=True).returncode == 2, text
