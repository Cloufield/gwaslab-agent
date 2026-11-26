"""Round-trip LD through the typed public entry points."""

import numpy as np
import pandas as pd


def test_public_ld_bundle_preserves_source_labels(tmp_path):
    from gwaslab_agent.io import read_ld, write_ld
    from gwaslab_agent.schema.genomic import GenomicMetadata, MetadataSource

    matrix = tmp_path / "source.npy"
    np.save(matrix, [[1.0]])
    source = MetadataSource("panel", "human", "hg38", "JPT")
    metadata = GenomicMetadata.resolve(source)
    ld = read_ld(matrix, variants=pd.DataFrame({"SNPID": ["rs1"]}),
                 statistic="r", allele_coding="ref", metadata=metadata)
    target = tmp_path / "out.ld.zip"
    write_ld(target, ld)
    restored = read_ld(target)
    assert restored.metadata.sources == (source,)
    assert restored.allele_coding == "ref"
    np.testing.assert_array_equal(restored.values, [[1]])


def test_corrupt_native_ld_bundle_reports_file(tmp_path):
    import pytest

    from gwaslab_agent import io
    from gwaslab_agent.common.errors import InputError

    bundle = tmp_path / "corrupt.ld.zip"
    bundle.write_bytes(b"PK incomplete")
    with pytest.raises(InputError, match="corrupt.ld.zip"):
        io.read_ld(bundle)
