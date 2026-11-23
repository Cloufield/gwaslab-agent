"""Build a disjoint index and lift points between aligned sequence blocks."""

# Adapted from sumstats-liftover 1.1.0.
# Copyright (c) 2025 Yunye He
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

from dataclasses import dataclass
from heapq import heappop, heappush

import numpy as np


@dataclass(frozen=True)
class IntervalIndex:
    starts: np.ndarray
    ends: np.ndarray
    winners: np.ndarray
    multiple: np.ndarray


def index_blocks(starts, *, ends, scores) -> IntervalIndex:
    """Index half-open source intervals by highest chain score.

Parameters
----------
starts, ends, scores : ndarray
    Source bounds and chain scores in file order. Ties prefer the earlier
    block start, then file order. Blocks in a single chain never overlap.

Returns
-------
IntervalIndex
    Disjoint source intervals, winning block indices and overlapping-hit flags.
"""
    bounds = np.concatenate((ends, starts))
    count = len(starts)
    order = np.argsort(bounds, kind="stable")
    active = np.zeros(count, dtype=bool)
    heap = []
    active_count = 0
    interval_starts, interval_ends, winners, multiple = [], [], [], []
    previous = None
    for event in order.tolist():
        position = int(bounds[event])
        if position != previous and active_count:
            while not active[heap[0][2]]:
                heappop(heap)
            interval_starts.append(previous)
            interval_ends.append(position)
            winners.append(heap[0][2])
            multiple.append(active_count > 1)

        if event < count:
            active[event] = False
            active_count -= 1
        else:
            block = event - count
            active[block] = True
            active_count += 1
            heappush(heap, (-int(scores[block]), position, block))
        previous = position
    return IntervalIndex(
        np.asarray(interval_starts, dtype=np.int64),
        np.asarray(interval_ends, dtype=np.int64),
        np.asarray(winners, dtype=np.intp),
        np.asarray(multiple, dtype=bool),
    )


def lift_points(positions, *, index, starts, target_starts, target_sizes, reverse):
    """Map points through the winning blocks.

Parameters
----------
positions : ndarray
    Zero-based positions on one source chromosome in input order.
index : IntervalIndex
    Disjoint lookup index over the source chromosome.
starts, target_starts, target_sizes, reverse : ndarray
    Source starts, target starts on their chain strands, target sequence
    lengths and whether each block maps to the reverse strand.

Returns
-------
tuple of ndarray
    Input offsets with a match, winning block indices, zero-based positions
    on the forward target strand, and overlapping-hit flags for those matches.
"""
    intervals = np.searchsorted(index.starts, positions, side="right") - 1
    rows = np.flatnonzero(intervals >= 0)
    rows = rows[positions[rows] < index.ends[intervals[rows]]]
    intervals = intervals[rows]
    blocks = index.winners[intervals]
    target = target_starts[blocks] + (positions[rows] - starts[blocks])
    reversed_rows = reverse[blocks]
    target[reversed_rows] = target_sizes[blocks[reversed_rows]] - 1 - target[reversed_rows]
    return rows, blocks, target, index.multiple[intervals]
