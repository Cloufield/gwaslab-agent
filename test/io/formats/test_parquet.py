"""Parquet metadata and projection work independently of GSF."""

import pyarrow as pa
import pyarrow.dataset as ds

from gwaslab_agent.io.formats.parquet import open_parquet, write_parquet


def test_partitioned_parquet_preserves_metadata_and_filtering(tmp_path):
    target = tmp_path / "partitioned"
    write_parquet(pa.table({"CHR": [1, 2], "POS": [20, 30]}), target,
                  metadata={b"format": b"example"}, partition_cols=["CHR"])
    dataset = open_parquet(target)
    assert dataset.schema.metadata[b"format"] == b"example"
    assert dataset.to_table(columns=["POS"], filter=ds.field("CHR") == 2).to_pydict() == {"POS": [30]}
