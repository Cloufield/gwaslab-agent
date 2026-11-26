"""Local codecs for dense and sparse numeric matrices."""

from __future__ import annotations

from itertools import chain
from pathlib import Path

import numpy as np
from scipy import sparse

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.io.formats.compress import open_text


def read_matrix(path, *, fmt=None, layout="square", precision=None, delimiter=None, size=None):
    """Read a matrix, expanding lower-triangular storage and retaining sparse NPZ."""
    path = Path(path)
    if fmt is None:
        fmt = path.suffix.removeprefix(".") if path.suffix in (".npy", ".npz", ".bin") else "txt"
    if layout not in ("square", "square0", "triangle"):
        raise InputError(f"Unsupported matrix layout {layout!r}")
    if fmt == "npz":
        matrix = sparse.load_npz(path)
    elif fmt == "npy":
        matrix = np.load(path, allow_pickle=False, mmap_mode="r")
    elif fmt == "bin":
        matrix = _read_binary(path, layout, precision, size)
    elif fmt == "txt":
        with open_text(path) as stream:
            matrix = _read_triangle(stream, delimiter) if layout == "triangle" else _read_square(stream, delimiter)
    else:
        raise InputError(f"Unsupported matrix format {fmt!r}")

    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
        raise InputError(f"Expected a square matrix in {path}, got {matrix.shape}")
    if size is not None and matrix.shape != (size, size):
        raise InputError(f"Matrix shape {matrix.shape} disagrees with {size} variants in {path}")
    if layout == "square0":
        upper = sparse.triu(matrix, k=1) if sparse.issparse(matrix) else np.triu(matrix, k=1)
        upper_has_values = upper.count_nonzero() if sparse.issparse(upper) else np.any(upper)
        if upper_has_values:
            raise InputError(f"Expected a zero upper triangle in {path}")
        matrix = matrix + _upper_transpose(matrix)
    return matrix


def _upper_transpose(matrix):
    """Mirror the strict lower triangle into the upper triangle."""
    return sparse.tril(matrix, k=-1).T if sparse.issparse(matrix) else np.tril(matrix, k=-1).T


def _read_square(stream, delimiter):
    if delimiter is None:
        first = next((line for line in stream if line.strip() and not line.lstrip().startswith("#")), "")
        delimiter = "\t" if "\t" in first else None
        stream = chain((first,), stream)
    return np.loadtxt(stream, delimiter=delimiter, ndmin=2, quotechar='"',
                      converters=_numeric_field if delimiter is not None else None)


def _numeric_field(value):
    value = value.strip()
    return np.nan if not value or value.lower() == "na" else float(value)


def _read_triangle(stream, delimiter):
    rows = []
    for line in stream:
        fields = line.strip().split(delimiter)
        if not fields or fields == [""]:
            continue
        if len(fields) != len(rows) + 1:
            raise InputError(f"Expected {len(rows) + 1} entries in triangular row {len(rows) + 1}")
        rows.append(np.asarray(fields, dtype=float))
    size = len(rows)
    matrix = np.empty((size, size))
    for index, row in enumerate(rows):
        matrix[index, :index + 1] = row
        matrix[:index, index] = row[:-1]
    return matrix


def _read_binary(path, layout, precision, size):
    if precision not in (4, 8) or size is None:
        raise InputError("Binary matrix input requires a variant count and 4- or 8-byte precision")
    dtype = np.dtype(f"<f{precision}")
    count = size * (size + 1) // 2 if layout == "triangle" else size * size
    if path.stat().st_size != count * dtype.itemsize:
        raise InputError(f"Binary matrix file size disagrees with layout, precision or variant count: {path}")
    data = np.fromfile(path, dtype=dtype)
    if layout != "triangle":
        return data.reshape(size, size)
    matrix = np.empty((size, size), dtype=dtype)
    offset = 0
    for index in range(size):
        row = data[offset:offset + index + 1]
        matrix[index, :index + 1] = row
        matrix[:index, index] = row[:-1]
        offset += index + 1
    return matrix


def subset_matrix(matrix, indices):
    """Select the same ordered positions on both axes without densifying sparse data."""
    indices = np.asarray(indices, dtype=np.intp)
    if sparse.issparse(matrix):
        return matrix.tocsr()[indices][:, indices]
    return matrix[np.ix_(indices, indices)]


def matrix_row(matrix, row, columns):
    """Collect one row at requested columns without densifying a sparse matrix."""
    values = matrix[row, columns]
    return values.toarray().ravel() if sparse.issparse(values) else np.asarray(values).ravel()


def write_matrix(path, matrix, *, fmt=None, delimiter="\t"):
    """Write a numeric matrix using NPY, sparse NPZ or delimited text."""
    path = Path(path)
    if fmt is None:
        fmt = path.suffix.removeprefix(".") if path.suffix in (".npy", ".npz") else "txt"
    if fmt == "npz":
        with path.open("wb") as stream:
            sparse.save_npz(stream, matrix)
    elif fmt == "npy":
        with path.open("wb") as stream:
            np.save(stream, matrix, allow_pickle=False)
    elif fmt == "txt":
        with open_text(path, "wt") as stream:
            # Explicit NaN tokens also represent an entirely missing single-variant matrix.
            import pandas as pd

            table = pd.DataFrame(matrix.toarray() if sparse.issparse(matrix) else matrix)
            table.to_csv(stream, sep=delimiter, index=False, header=False, na_rep="nan")
    else:
        raise InputError(f"Unsupported matrix output format {fmt!r}")
