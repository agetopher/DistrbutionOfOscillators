import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments" / "ablation"))

from va10_vb8_adjacent_connectivity import adjacent_edge_rows, pattern_rows


def test_va10_vb8_adjacent_edge_patterns_match_full_matrices():
    patterns = pattern_rows(adjacent_edge_rows())
    compact = {
        (
            row["focus_cell"],
            row["role"],
            row["connection_type"],
            row["partner_direction"],
            row["partner_cell"],
        ): row["boundary_instances"]
        for row in patterns
    }

    assert compact == {
        ("10-VA", "bidirectional", "gap junction", "anterior", "1-AS"): 5,
        ("8-VB", "bidirectional", "gap junction", "posterior", "3-DB"): 5,
        ("8-VB", "bidirectional", "gap junction", "posterior", "7-VB"): 5,
        ("8-VB", "outgoing", "excitatory", "posterior", "4-DD"): 5,
    }


def test_all_adjacent_weights_are_one():
    assert {row["matrix_weight"] for row in adjacent_edge_rows()} == {1.0}
