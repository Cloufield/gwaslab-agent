"""Index inclusive gene intervals for point annotation."""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class GeneIntervals:
    starts: np.ndarray
    ends: np.ndarray
    genes: tuple


def index_gene_intervals(starts, *, ends):
    """Split overlapping genes into disjoint covered spans.

Parameters
----------
starts, ends : ndarray
    Inclusive gene bounds in reference row order.

Returns
-------
GeneIntervals
    Sorted, inclusive span bounds and the covering row indices for each span.
"""
    # Close each interval at end + 1 so both GTF endpoints are included.
    events = [(int(start), row, True) for row, start in enumerate(starts)]
    events.extend((int(end) + 1, row, False) for row, end in enumerate(ends))
    events.sort()
    active = set()
    span_starts, span_ends, genes = [], [], []
    previous = None
    for position, row, opens in events:
        if position != previous and active:
            span_starts.append(previous)
            span_ends.append(position - 1)
            genes.append(tuple(sorted(active)))
        if opens:
            active.add(row)
        else:
            active.remove(row)
        previous = position
    return GeneIntervals(np.asarray(span_starts, dtype=np.int64),
                         np.asarray(span_ends, dtype=np.int64), tuple(genes))


def locate_gene_intervals(positions, *, intervals, max_distance):
    """Find covering spans or the closest gene boundaries in a batch.

Parameters
----------
positions : ndarray
    Query coordinates in input order.
intervals : GeneIntervals
    Nonempty index of covered spans.
max_distance : int
    Exclusive distance limit for intergenic queries.

Returns
-------
tuple of ndarray
    Selected span indices (-1 for no match), signed distances, and a mask
    for ties between adjacent spans. Tied queries select the left span here.
"""
    previous = np.searchsorted(intervals.starts, positions, side="right") - 1
    following = previous + 1
    left_distance = positions - intervals.ends[np.maximum(previous, 0)]
    right_distance = intervals.starts[np.minimum(following, len(intervals.starts) - 1)] - positions
    inside = (previous >= 0) & (left_distance <= 0)

    left_distance = np.where(previous >= 0, left_distance, max_distance)
    right_distance = np.where(following < len(intervals.starts), right_distance, max_distance)
    use_left = left_distance <= right_distance
    distance = np.where(use_left, left_distance, -right_distance)
    nearby = np.minimum(left_distance, right_distance) < max_distance
    selected = np.where(inside, previous, np.where(nearby, np.where(use_left, previous, following), -1))
    ties = ~inside & nearby & (left_distance == right_distance)
    return selected, np.where(inside, 0, distance), ties
