"""Probe-oriented reads from an SMR BESD/ESI/EPI fileset."""

from contextlib import contextmanager
from mmap import ACCESS_READ, mmap
from pathlib import Path
from struct import unpack_from

import numpy as np

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.io.formats.tabular import read_delimited

_DENSE = {0: 4, 5: 64}
_SPARSE = {0x40400000: 4, 3: 64}
_ESI = ("CHR", "SNPID", "DISTANCE", "POS", "EA", "NEA", "EAF")
_EPI = ("PROBE_CHR", "PROBE_ID", "DISTANCE", "PROBE_POS", "GENE", "STRAND")


def _read_annotation(path, columns, identifier):
    table = read_delimited(path, sep=r"\s+", header=None, dtype="string", keep_default_na=False)
    size = table.shape[1]
    if size != len(columns) and not (columns == _ESI and size == len(columns) - 1):
        expected = "6 or 7" if columns == _ESI else str(len(columns))
        raise InputError(f"{path} must have {expected} columns")
    table.columns = list(columns[:size])
    if "EAF" in columns and "EAF" not in table:
        table["EAF"] = np.nan
    if table[identifier].isna().any() or table[identifier].isin(["", "NA", "-9", "."]).any():
        raise InputError(f"{path} contains a missing {identifier}")
    if table[identifier].duplicated().any():
        raise InputError(f"{path} contains duplicate {identifier} values")
    return table.drop(columns="DISTANCE")


class BesdReader:
    """Keep annotations in memory and read effect arrays one probe at a time."""

    def __init__(self, data, variants, probes):
        self.variants = variants
        self.probes = probes
        self._data = data
        if len(data) < 4:
            raise InputError("BESD header is truncated")
        kind, = unpack_from("<I", data)
        self._sparse = kind in _SPARSE
        self._payload = (_SPARSE if self._sparse else _DENSE).get(kind)
        if self._payload is None:
            raise InputError(f"Unsupported BESD format code 0x{kind:08x}")
        if self._payload == 64:
            if len(data) < 64:
                raise InputError("BESD header is truncated")
            n_variants, n_probes = unpack_from("<ii", data, 8)
            if (n_variants, n_probes) != (len(variants), len(probes)):
                raise InputError("BESD header dimensions disagree with ESI/EPI")
        if self._sparse:
            self._read_offsets()
        elif len(data) != self._payload + 8 * len(variants) * len(probes):
            raise InputError("Dense BESD file length disagrees with ESI/EPI dimensions")

    def _read_offsets(self):
        n_offsets = 2 * len(self.probes) + 1
        count_start = self._payload
        self._rows_start = count_start + 8 + 8 * n_offsets
        if self._rows_start > len(self._data):
            raise InputError("Sparse BESD offsets are truncated")
        count, = unpack_from("<Q", self._data, count_start)
        if len(self._data) != self._rows_start + 8 * count:
            raise InputError("Sparse BESD file length disagrees with the declared value count")
        self._values_start = self._rows_start + 4 * count
        offsets = np.frombuffer(self._data, dtype="<u8", count=n_offsets, offset=count_start + 8).copy()
        if offsets[0] != 0 or offsets[-1] != count or np.any(offsets[1:] < offsets[:-1]):
            raise InputError("Sparse BESD offsets are out of range or unordered")
        if np.any(offsets[1::2] - offsets[:-1:2] != offsets[2::2] - offsets[1::2]):
            raise InputError("Sparse BESD beta and SE slices have different lengths")
        self._offsets = offsets

    def read_probe(self, index, *, dense_indices=None):
        """Return ESI row positions and float32 beta and SE arrays for one EPI row."""
        if not 0 <= index < len(self.probes):
            raise IndexError(index)
        if self._sparse:
            return self._read_sparse_probe(index)
        size = len(self.variants)
        offset = self._payload + index * 8 * size
        values = np.frombuffer(self._data, dtype="<f4", count=2 * size, offset=offset).reshape(2, size)
        if dense_indices is None:
            beta, se = values.copy()
            return np.arange(size), beta, se
        beta, se = values[:, dense_indices]
        return dense_indices, beta, se

    def _read_sparse_probe(self, index):
        start, middle, stop = map(int, self._offsets[2 * index:2 * index + 3])
        count = stop - start
        rows = np.frombuffer(self._data, dtype="<u4", count=count, offset=self._rows_start + 4 * start).copy()
        beta_rows = rows[:middle - start]
        se_rows = rows[middle - start:]
        if (np.any(beta_rows >= len(self.variants)) or not np.array_equal(beta_rows, se_rows)
                or np.unique(beta_rows).size != beta_rows.size):
            probe = self.probes.iloc[index]["PROBE_ID"]
            raise InputError(f"Sparse BESD has invalid beta/SE row IDs for probe {probe}")
        beta, se = np.frombuffer(self._data, dtype="<f4", count=count,
                                 offset=self._values_start + 4 * start).copy().reshape(2, -1)
        return beta_rows, beta, se


@contextmanager
def open_besd(prefix):
    """Open a little-endian dense or sparse BESD fileset for bounded probe reads."""
    prefix = str(Path(prefix).expanduser()).removesuffix(".besd")
    path = f"{prefix}.besd"
    try:
        variants = _read_annotation(f"{prefix}.esi", _ESI, "SNPID")
        probes = _read_annotation(f"{prefix}.epi", _EPI, "PROBE_ID")
        with open(path, "rb") as stream:
            data = mmap(stream.fileno(), length=0, access=ACCESS_READ)
    except (OSError, ValueError) as exc:
        raise InputError(f"Could not open BESD fileset {prefix}: {exc}") from exc
    with data:
        yield BesdReader(data, variants, probes)
