"""Native LD operations for the bounded candidate sets used by SMR/HEIDI."""

from contextlib import contextmanager

import numpy as np
from pandas import to_numeric
from scipy.sparse import issparse

from gwaslab_agent.algorithm.core.genotypes import center_hardcalls, genotype_moments
from gwaslab_agent.analysis.ld_sources import open_precomputed
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.io.genotypes import open_genotypes


class _BundleLD:
    def __init__(self, source):
        self.variants = source.variants
        values = source.correlation.values
        self.values = values.tocsr(copy=False) if issparse(values) else values
        self.eaf = np.full(len(self.variants), np.nan)
        if {"EA", "NEA", "EAF"} <= set(self.variants.columns):
            ea, nea = (self.variants[col].astype("string").str.upper() for col in ("EA", "NEA"))
            counted = self.variants["COUNTED_ALLELE"].astype("string").str.upper()
            other = self.variants["OTHER_ALLELE"].astype("string").str.upper()
            freq = to_numeric(self.variants["EAF"], errors="coerce").to_numpy(dtype=float, na_value=np.nan)
            self.eaf = np.where((ea.eq(counted) & nea.eq(other)).fillna(False), freq, self.eaf)
            self.eaf = np.where((ea.eq(other) & nea.eq(counted)).fillna(False), 1 - freq, self.eaf)

    def frequencies(self, indices):
        return self.eaf[indices], np.ones(len(indices), dtype=bool)

    def lead_ld(self, lead, indices):
        values = self.values[lead:lead + 1, indices]
        return np.asarray(values.toarray() if issparse(values) else values).ravel()

    def square_ld(self, indices):
        values = self.values[np.ix_(indices, indices)]
        return values.toarray() if issparse(values) else values


class _HardcallLD:
    def __init__(self, variants, reader, batch_size):
        if reader.sample_count < 2:
            raise InputError("SMR requires at least two reference samples for LD")
        self.variants = variants
        self.reader = reader
        self.batch_size = batch_size
        self.means = np.full(len(variants), np.nan)
        self.variances = np.full(len(variants), np.nan)

    def frequencies(self, indices):
        needed = np.unique(indices[np.isnan(self.means[indices])])
        for start in range(0, len(needed), self.batch_size):
            batch = needed[start:start + self.batch_size]
            calls = self.reader.count(batch)
            self.means[batch], self.variances[batch] = genotype_moments(calls, self.reader.sample_count)
        return self.means[indices] / 2, self.variances[indices] > 0

    def _standardized(self, indices):
        order = np.argsort(indices)
        ordered = indices[order]
        calls = self.reader.read(ordered)
        values = center_hardcalls(calls, self.means[ordered])
        values /= np.sqrt(self.variances[ordered, None] * self.reader.sample_count)
        return values if np.array_equal(indices, ordered) else values[np.argsort(order)]

    def lead_ld(self, lead, indices):
        anchor, = self._standardized(np.array([lead]))
        result = np.empty(len(indices))
        for start in range(0, len(indices), self.batch_size):
            stop = start + self.batch_size
            result[start:stop] = self._standardized(indices[start:stop]) @ anchor
        return result

    def square_ld(self, indices):
        result = np.empty((len(indices), len(indices)))
        for start in range(0, len(indices), self.batch_size):
            left = slice(start, start + self.batch_size)
            lhs = self._standardized(indices[left])
            for other in range(start, len(indices), self.batch_size):
                right = slice(other, other + self.batch_size)
                rhs = lhs if other == start else self._standardized(indices[right])
                block = lhs @ rhs.T
                result[left, right] = block
                if other != start:
                    result[right, left] = block.T
        return result


@contextmanager
def open_smr_ld(*, bfile, pfile, ld, species, build, batch_size, log):
    """Keep one source open for the run and preserve each source's counted allele."""
    if ld is not None:
        source = open_precomputed(ld, species=species, build=build, statistic="r", log=log)
        yield _BundleLD(source)
    elif bfile is not None or pfile is not None:
        path, fmt = (bfile, "bed") if bfile is not None else (pfile, "pgen")
        dataset = open_genotypes(path, format=fmt, species=species, build=build)
        variants = dataset.variant_table.data
        with dataset.open_genotype_reader() as reader:
            yield _HardcallLD(variants, reader, batch_size)
    else:
        yield None
