import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments" / "ablation"))

import segment
import settings
from class_ablation import class_targets, one_cycle_correlation


def setup_module():
    settings.reset_defaults()
    segment.configure()


def test_class_targets_partition_the_segment_neurons():
    targets = dict(class_targets())

    assert targets == {
        "AS": (0, 1),
        "DA": (2,),
        "DB": (3,),
        "DD": (4,),
        "VD": (5, 6),
        "VB": (7, 8),
        "VA": (9, 10),
    }
    covered = sorted(i for indices in targets.values() for i in indices)
    assert covered == list(np.flatnonzero(segment.CLASSES <= 7))


def test_class_ablation_clamps_every_member():
    state = segment.reduced_rest_state()
    state[: segment.N_CELLS] += 10.0
    current = segment.drive_along("AVB", 2.5)
    ablated = dict(class_targets())["VB"]

    derivative = segment.rhs_vw(state, current, ablated_indices=ablated)

    for cell in ablated:
        assert derivative[cell] == 0.0
        assert derivative[segment.N_CELLS + cell] == 0.0


def test_one_cycle_correlation_detects_periodic_trace():
    time = np.arange(0.0, 10000.0, 5.0)
    trace = np.sin(2.0 * np.pi * time / 1250.0)

    assert one_cycle_correlation(time, trace, 0.8) > 0.999
    assert np.isnan(one_cycle_correlation(time, trace, np.nan))
