"""Registry identity and local validation for Catalog files."""

from pathlib import Path

import pytest

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.reference.catalog_data import catalog_lookup_keys, identify_catalog_file


def test_catalog_keys_normalize_accessions_and_keep_variant_preference():
    assert catalog_lookup_keys("gcst123") == ("GCST123:harmonised", "GCST123:raw", "GCST123")
    assert catalog_lookup_keys("gcst123:RAW") == ("GCST123:raw",)
    assert catalog_lookup_keys("pgs000001:grch38") == ("PGS000001:GRCh38",)
    assert catalog_lookup_keys("user_reference") == ("user_reference",)


def test_local_catalog_file_requires_data_and_matching_metadata(tmp_path: Path):
    main_file = tmp_path / "GCST123.h.tsv"
    main_file.write_text("chromosome\tbase_pair_location\n1\t100\n")
    sidecar = tmp_path / f"{main_file.name}-meta.yaml"
    sidecar.write_text(
        f"data_file_name: {main_file.name}\ndata_file_md5sum: {'0' * 32}\ngenome_assembly: GRCh38\n"
    )
    with pytest.raises(InputError, match="failed MD5 verification"):
        identify_catalog_file(main_file)

    formatted = tmp_path / "GCST123.f.tsv"
    formatted.write_text(main_file.read_text())
    assert identify_catalog_file(formatted) is None
