"""Counts and Tukey box summaries for the distribution layers."""

import numpy as np
import pandas as pd


def histogram_counts(values, edges):
    """Count observations on explicit edges, including the rightmost endpoint."""
    counts, edges = np.histogram(values, bins=edges)
    return pd.DataFrame({"left": edges[:-1], "right": edges[1:], "count": counts})


def box_summaries(frame, fields):
    """One Matplotlib-compatible Tukey summary per field, in caller order."""
    summaries = []
    for field in fields:
        values = frame[field].dropna().to_numpy(dtype=float)
        q1 = median = q3 = low = high = np.nan
        if values.size:
            q1, median, q3 = np.percentile(values, [25, 50, 75])
            fence = 1.5 * (q3 - q1)
            # With sparse tails an interpolated quartile can lie beyond the last inlier.
            low = min(q1, values[values >= q1 - fence].min())
            high = max(q3, values[values <= q3 + fence].max())
        summaries.append({"q1": q1, "med": median, "q3": q3, "whislo": low,
                          "whishi": high, "fliers": np.concatenate([values[values < low], values[values > high]])})
    return pd.DataFrame(summaries, index=fields)
