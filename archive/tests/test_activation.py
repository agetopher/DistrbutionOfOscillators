import numpy as np

from activation import (
    cycle_anchored_statistics,
    neuron_labels,
    ordered_neuron_indices,
    threshold_crossings,
)


def test_threshold_crossings_interpolate_upward_events():
    time = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
    voltage = np.array([[-2.0, -1.0, 1.0, -1.0, 1.0]])

    events = threshold_crossings(time, voltage, threshold=0.0)

    assert [event["event_number"] for event in events] == [1, 2]
    np.testing.assert_allclose(
        [event["crossing_time_ms"] for event in events],
        [1.5, 3.5],
    )


def test_threshold_crossings_apply_refractory_interval():
    time = np.arange(7.0)
    voltage = np.array([[-1.0, 1.0, -1.0, 1.0, -1.0, -1.0, 1.0]])

    events = threshold_crossings(time, voltage, threshold=0.0, refractory_ms=3.0)

    np.testing.assert_allclose(
        [event["crossing_time_ms"] for event in events],
        [0.5, 5.5],
    )


def test_neuron_order_is_biological_then_original_index():
    classes = np.array([5, 1, 8, 3, 1, 7, 9, 2])

    indices = ordered_neuron_indices(classes)

    np.testing.assert_array_equal(indices, np.array([1, 4, 7, 3, 0, 5]))
    assert neuron_labels(classes, indices) == [
        "1-AS",
        "4-AS",
        "7-DA",
        "3-DB",
        "0-VD",
        "5-VA",
    ]


def test_muscles_can_be_appended_in_dorsal_then_ventral_order():
    classes = np.array([9, 1, 8, 7, 8, 9])

    indices = ordered_neuron_indices(classes, include_muscles=True)

    np.testing.assert_array_equal(indices, np.array([1, 3, 2, 4, 0, 5]))
    assert neuron_labels(classes, indices) == [
        "1-AS",
        "3-VA",
        "2-D-muscle",
        "4-D-muscle",
        "0-V-muscle",
        "5-V-muscle",
    ]


def test_cycle_anchored_statistics_use_first_event_and_retain_multiplicity():
    peaks = np.array([0.0, 10.0, 20.0, 30.0, 40.0])
    events = [
        {"cell_index": 0, "crossing_time_ms": 7.0},
        {"cell_index": 0, "crossing_time_ms": 17.0},
        {"cell_index": 0, "crossing_time_ms": 19.0},
        {"cell_index": 0, "crossing_time_ms": 27.0},
        {"cell_index": 1, "crossing_time_ms": 9.0},
        {"cell_index": 1, "crossing_time_ms": 29.0},
    ]

    rows = cycle_anchored_statistics(events, peaks, [0, 1])

    assert rows[0]["cycles_analyzed"] == 3
    assert rows[0]["activation_probability"] == 1.0
    assert rows[0]["events_per_cycle"] == 4.0 / 3.0
    assert abs(rows[0]["mean_first_phase"] - 0.2) < 1e-12
    assert rows[0]["mean_activation_rank"] == 1.0
    assert rows[1]["cycles_active"] == 2
    assert rows[1]["activation_probability"] == 2.0 / 3.0
    assert rows[1]["mean_activation_rank"] == 2.0
