"""Check bounded genotype reads, mean imputation, and reference row order."""

import numpy as np
import pandas as pd

from gwaslab_agent.analysis.smr_ld import _HardcallLD


def test_mean_imputed_ld_counts_once_and_reads_in_batches():
    calls = np.array([[0, 1, 2, 0, -9], [0, 0, 2, 2, 0], [2, -9, 0, 2, 2], [0, 1, 0, 1, 2]])

    class Reader:
        sample_count = calls.shape[1]
        counted = []

        def count(self, rows):
            assert len(rows) <= 2
            self.counted.extend(rows)
            return np.stack([(calls[rows] == code).sum(axis=1) for code in (0, 1, 2, -9)], axis=1)

        def read(self, rows):
            assert len(rows) <= 2
            assert np.all(rows[1:] > rows[:-1])
            return calls[rows]

    reader = Reader()
    source = _HardcallLD(pd.DataFrame(index=range(len(calls))), reader, batch_size=2)
    order = np.array([2, 0, 3, 1])
    eaf, valid = source.frequencies(order)
    assert valid.all()
    values = np.where(calls < 0, np.nan, calls)
    means = np.nanmean(values, axis=1)
    np.testing.assert_allclose(eaf, means[order] / 2)
    expected = np.corrcoef(np.nan_to_num(values - means[:, None]))
    np.testing.assert_allclose(source.lead_ld(3, order), expected[3, order])
    np.testing.assert_allclose(source.square_ld(order), expected[np.ix_(order, order)])
    source.frequencies(order[:2])
    assert reader.counted == [0, 1, 2, 3]
