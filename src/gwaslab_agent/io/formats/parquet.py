"""Parquet file and dataset codecs. Metadata values are passed through as bytes."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

import pyarrow as pa

if TYPE_CHECKING:
    import pyarrow.dataset as ds

# pyarrow.dataset and pyarrow.parquet are imported where used: they add ~35 ms to
# ``import gwaslab_agent`` (ARCHITECTURE.md §7.2), and pandas already loads pyarrow core.


def open_parquet(path: str | Path) -> ds.Dataset:
    """Open a Parquet file or dataset for schema inspection and predicate pushdown."""
    import pyarrow.dataset as ds

    path = Path(path)
    return ds.dataset(str(path), format="parquet", partitioning="hive" if path.is_dir() else None)


def write_parquet(table: pa.Table, path, *, metadata=None, partition_cols=None, **options) -> None:
    """Write a Parquet file or partitioned dataset with optional schema metadata."""
    import pyarrow.parquet as pq

    if metadata:
        table = table.replace_schema_metadata({**(table.schema.metadata or {}), **metadata})
    if partition_cols:
        pq.write_to_dataset(table, root_path=str(path), partition_cols=partition_cols, **options)
    else:
        pq.write_table(table, str(path) if isinstance(path, Path) else path, **options)


def read_parquet_table(source, **options) -> pa.Table:
    """Read a Parquet table from a file path or readable binary stream."""
    import pyarrow.parquet as pq

    return pq.read_table(source, **options)


def read_parquet_frame(path, **options):
    """Decode a Parquet table with pandas dtype and projection options."""
    import pandas as pd

    return pd.read_parquet(path, **options)


def write_parquet_frame(table, path, **options):
    """Encode a DataFrame with pandas Parquet options."""
    table.to_parquet(path, **options)


def parquet_metadata(path):
    """Read file schema metadata without loading row data."""
    import pyarrow.parquet as pq

    return pq.read_schema(path).metadata or {}


def iter_parquet_frames(path, *, batch_size, **options):
    """Decode a Parquet file in bounded batches."""
    import pyarrow.parquet as pq

    with pq.ParquetFile(path) as source:
        for batch in source.iter_batches(batch_size=batch_size, **options):
            yield batch.to_pandas()


def write_parquet_frames(path, frames, *, compression="zstd"):
    """Atomically publish a streaming collection of frames as one Parquet file."""
    import pyarrow.parquet as pq

    from itertools import chain
    from gwaslab_agent.io.files import stage_output

    frames = iter(frames)
    first = pa.Table.from_pandas(next(frames), preserve_index=False)
    with stage_output(path) as staged, pq.ParquetWriter(staged, first.schema, compression=compression) as writer:
        for table in chain((first,), (pa.Table.from_pandas(frame, schema=first.schema, preserve_index=False)
                                     for frame in frames)):
            writer.write_table(table)


def scan_parquet_frame(path):
    """Open a lazy Polars scan where the caller can push down its query."""
    import polars as pl

    return pl.scan_parquet(path)


def write_polars_parquet(table, path, **options):
    """Write an eager Polars frame without converting it to pandas."""
    from gwaslab_agent.io.files import stage_output

    with stage_output(path) as staged:
        table.write_parquet(staged, **options)


def parquet_layout(path):
    """Return physical column names and the row count from Parquet metadata."""
    import pyarrow.parquet as pq

    with pq.ParquetFile(path) as source:
        return list(source.schema.names), source.metadata.num_rows


def open_parquet_writer(path, schema, **options):
    """Open a streaming writer for a caller-managed staged Parquet file."""
    import pyarrow.parquet as pq

    return pq.ParquetWriter(path, schema, **options)
