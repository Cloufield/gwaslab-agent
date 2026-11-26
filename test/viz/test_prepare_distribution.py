"""Plot preparation agrees with the count and Tukey definitions used by Matplotlib."""

import numpy as np
import pandas as pd
from matplotlib.cbook import boxplot_stats

from gwaslab_agent.viz.prepare.distribution import box_summaries, histogram_counts


def test_histogram_edges_and_out_of_range_values():
    table = histogram_counts([-2, 0, 0, 1, 3, 5, np.nan], [0, 1, 3])
    np.testing.assert_array_equal(table, [[0, 1, 2], [1, 3, 2]])


def test_box_summaries_preserve_order_and_handle_ties_and_missing_values():
    frame = pd.DataFrame({"left": [0, 2, 1, 3, 20, None], "right": [100, 100, 100, 100, None, 101],
                          "single": [42, None, None, None, None, None], "empty": [None] * 6})
    fields = ["single", "right", "left", "empty"]
    actual = box_summaries(frame, fields)
    assert list(actual.index) == fields
    for field in fields:
        expected = boxplot_stats(frame[field].dropna().to_numpy(float))[0]
        for statistic in ["q1", "med", "q3", "whislo", "whishi", "fliers"]:
            np.testing.assert_allclose(actual.at[field, statistic], expected[statistic])
