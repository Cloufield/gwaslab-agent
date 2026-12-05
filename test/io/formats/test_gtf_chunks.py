"""Chunked GTF parsing gives the same table as one full read, and builds the gene cache from it."""

import gzip

import pandas as pd
import polars as pl
import pytest

from gwaslab_agent.io.formats.gtf import read_gtf, read_gtf_chunks
from gwaslab_agent.reference.gene_annotation import GENE_COLUMNS, _gene_table_cache

LINES = [
    "#!genome-build GRCh37.p13",
    '1\thavana\tgene\t11869\t14409\t.\t+\t.\tgene_id "G1"; gene_name "DDX11L1"; gene_biotype "pseudogene";',
    '1\thavana\texon\t11869\t12227\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; exon_number "1";',
    '1\tensembl\tCDS\t12010\t12057\t.\t+\t0\tgene_id "G1"; gene_name "DDX11L1"; gene_biotype "pseudogene";',
    '2\thavana\tgene\t38814\t46870\t.\t-\t.\tgene_id "G2"; gene_name "FAM110C"; gene_biotype "protein_coding";',
    "#a comment between records",
    '2\thavana\texon\t38814\t41627\t.\t-\t.\tgene_id "G2"; gene_name "FAM110C"; gene_biotype "protein_coding";',
    'X\thavana\tgene\t99883667\t99894988\t.\t-\t.\tgene_id "G3"; gene_name "TSPAN6"; gene_biotype "protein_coding";',
    'MT\tinsdc\tgene\t3307\t4262\t.\t+\t.\tgene_id "G4"; gene_name "MT-ND1"; gene_biotype "protein_coding";',
    'GL000192.1\tensembl\tgene\t493\t5000\t.\t+\t.\tgene_id "G5"; gene_name "NA5"; gene_biotype "lincRNA";',
    '22\thavana\tgene\t16062157\t16063236\t.\t+\t.\tgene_id "G6"; gene_name "LA16c"; gene_biotype "lincRNA";',
]


@pytest.fixture
def gtf(tmp_path):
    path = tmp_path / "genes.gtf.gz"
    with gzip.open(path, "wt") as handle:
        handle.write("\n".join(LINES) + "\n")
    return path


@pytest.mark.parametrize("chunk_lines", [1, 3, 4, 100])
def test_chunks_match_a_full_read(gtf, chunk_lines):
    full = read_gtf(str(gtf), usecols=GENE_COLUMNS)
    parts = list(read_gtf_chunks(str(gtf), chunk_lines=chunk_lines, usecols=GENE_COLUMNS))
    pd.testing.assert_frame_equal(pd.concat(parts, ignore_index=True), full)
    assert len(full) == 9


def test_chunk_filters_match_a_full_read(gtf):
    full = read_gtf(str(gtf), usecols=GENE_COLUMNS, features={"gene"}, chrom="X")
    parts = list(read_gtf_chunks(str(gtf), chunk_lines=2, usecols=GENE_COLUMNS, features={"gene"}, chrom="X"))
    assert len(parts) == 1
    pd.testing.assert_frame_equal(parts[0].reset_index(drop=True), full)


def test_gene_cache_holds_every_row_sorted_by_chromosome_number(gtf):
    full = read_gtf(str(gtf), usecols=GENE_COLUMNS)
    number = {"1": 1, "2": 2, "22": 22, "X": 23, "MT": 25}  # GL000192.1 has none
    expected = (pl.from_pandas(full)
                .with_columns(pl.col("seqname").replace_strict(number, default=None, return_dtype=pl.Int16)
                              .alias("_chr"))
                .sort("_chr", maintain_order=True))
    cache = pl.read_parquet(_gene_table_cache(str(gtf)))
    assert cache.equals(expected)
    assert cache["_chr"].to_list() == [None, 1, 1, 1, 2, 2, 22, 23, 25]


def test_comment_only_file_yields_nothing(tmp_path):
    path = tmp_path / "empty.gtf"
    path.write_text("#!genome-build GRCh37\n")
    assert list(read_gtf_chunks(str(path), usecols=GENE_COLUMNS)) == []
    assert pl.read_parquet(_gene_table_cache(str(path))).columns == [*GENE_COLUMNS, "_chr"]
