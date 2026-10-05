"""Activation-event extraction for segment-level raster diagnostics."""

import numpy as np


CLASS_NAMES = {
    1: "AS",
    2: "DA",
    3: "DB",
    4: "DD",
    5: "VD",
    6: "VB",
    7: "VA",
    8: "D-muscle",
    9: "V-muscle",
}


CLASS_COLORS = {
    1: "#4c78a8",
    2: "#72b7b2",
    3: "#54a24b",
    4: "#eeca3b",
    5: "#f58518",
    6: "#e45756",
    7: "#b279a2",
    8: "#1f77b4",
    9: "#d62728",
}


def ordered_neuron_indices(classes, include_muscles=False):
    """Return cells in fixed biological class/index order.

    By default this preserves the original neuron-only behavior. Set
    ``include_muscles=True`` to append dorsal and then ventral muscle cells.
    """
    classes = np.asarray(classes, dtype=int)
    indices = np.where(classes <= (9 if include_muscles else 7))[0]
    return indices[np.lexsort((indices, classes[indices]))]


def neuron_labels(classes, indices=None):
    """Return index-first labels such as ``0-AS`` and ``6-VD`` for raster rows.

    The integer is the model's local cell index, not part of the biological
    neuron name. Keeping it first avoids collisions with canonical C. elegans
    names such as VA10 and VB8.
    """
    classes = np.asarray(classes, dtype=int)
    if indices is None:
        indices = ordered_neuron_indices(classes)
    return [f"{int(i)}-{CLASS_NAMES[int(classes[i])]}" for i in indices]


def threshold_crossings(
    time,
    voltage,
    threshold=-45.0,
    cell_indices=None,
    refractory_ms=0.0,
):
    """Extract linearly interpolated upward voltage-threshold crossings.

    Returns a list of dictionaries so the exact events can be written directly
    to CSV. A refractory interval may be used to suppress numerical chatter,
    but defaults to zero because the plateau model normally crosses once per
    activation.
    """
    time = np.asarray(time, dtype=float)
    voltage = np.asarray(voltage, dtype=float)
    if time.ndim != 1 or time.size < 2:
        raise ValueError("time must be a one-dimensional array with >= 2 samples")
    if np.any(np.diff(time) <= 0):
        raise ValueError("time must be strictly increasing")
    if voltage.ndim != 2 or voltage.shape[1] != time.size:
        raise ValueError("voltage must have shape (cells, time)")
    if refractory_ms < 0:
        raise ValueError("refractory_ms must be nonnegative")

    if cell_indices is None:
        cell_indices = np.arange(voltage.shape[0])

    events = []
    for row, cell in enumerate(np.asarray(cell_indices, dtype=int)):
        trace = voltage[cell]
        crossings = np.where((trace[:-1] < threshold) & (trace[1:] >= threshold))[0]
        last_time = -np.inf
        event_number = 0
        for sample in crossings:
            v0, v1 = trace[sample], trace[sample + 1]
            fraction = (threshold - v0) / (v1 - v0)
            crossing_time = time[sample] + fraction * (time[sample + 1] - time[sample])
            if crossing_time - last_time < refractory_ms:
                continue
            event_number += 1
            events.append(
                {
                    "cell_index": int(cell),
                    "raster_row": int(row),
                    "event_number": event_number,
                    "crossing_time_ms": float(crossing_time),
                }
            )
            last_time = crossing_time
    return events


def cycle_anchored_statistics(events, reference_peak_times, cell_indices):
    """Summarize threshold events within peak-centered reference cycles.

    Cycle boundaries lie halfway between consecutive reference peaks.  Event
    phase runs from zero at the left boundary to one at the right boundary.
    For cells with multiple crossings in one cycle, the first crossing defines
    activation order while the full count is retained separately.
    """
    peaks = np.asarray(reference_peak_times, dtype=float)
    cells = np.asarray(cell_indices, dtype=int)
    if peaks.ndim != 1 or peaks.size < 3:
        raise ValueError("reference_peak_times must contain at least three peaks")
    if np.any(np.diff(peaks) <= 0.0):
        raise ValueError("reference_peak_times must be strictly increasing")
    if cells.ndim != 1 or np.unique(cells).size != cells.size:
        raise ValueError("cell_indices must be a one-dimensional unique sequence")

    boundaries = 0.5 * (peaks[:-1] + peaks[1:])
    starts = boundaries[:-1]
    stops = boundaries[1:]
    periods = stops - starts
    n_cycles = starts.size
    cell_set = set(cells.tolist())
    by_cycle = [{int(cell): [] for cell in cells} for _ in range(n_cycles)]

    for event in events:
        cell = int(event["cell_index"])
        if cell not in cell_set:
            continue
        event_time = float(event["crossing_time_ms"])
        cycle = int(np.searchsorted(stops, event_time, side="right"))
        if cycle >= n_cycles or event_time < starts[cycle]:
            continue
        phase = (event_time - starts[cycle]) / periods[cycle]
        by_cycle[cycle][cell].append(float(phase))

    ranks = {int(cell): [] for cell in cells}
    for cycle_events in by_cycle:
        first = sorted(
            (phases[0], cell)
            for cell, phases in cycle_events.items()
            if phases
        )
        for rank, (_, cell) in enumerate(first, start=1):
            ranks[cell].append(rank)

    summaries = []
    for cell in cells:
        cell = int(cell)
        counts = np.asarray([len(cycle[cell]) for cycle in by_cycle], dtype=float)
        first_phases = np.asarray(
            [cycle[cell][0] for cycle in by_cycle if cycle[cell]],
            dtype=float,
        )
        if first_phases.size:
            angles = 2.0 * np.pi * first_phases
            mean_vector = np.mean(np.exp(1j * angles))
            mean_phase = float((np.angle(mean_vector) / (2.0 * np.pi)) % 1.0)
            concentration = float(abs(mean_vector))
            median_phase = float(np.median(first_phases))
        else:
            mean_phase = np.nan
            concentration = np.nan
            median_phase = np.nan
        summaries.append(
            {
                "cell_index": cell,
                "cycles_analyzed": int(n_cycles),
                "cycles_active": int(np.count_nonzero(counts)),
                "activation_probability": float(np.count_nonzero(counts) / n_cycles),
                "events_per_cycle": float(np.mean(counts)),
                "mean_first_phase": mean_phase,
                "median_first_phase": median_phase,
                "first_phase_concentration": concentration,
                "mean_activation_rank": (
                    float(np.mean(ranks[cell])) if ranks[cell] else np.nan
                ),
            }
        )
    return summaries
