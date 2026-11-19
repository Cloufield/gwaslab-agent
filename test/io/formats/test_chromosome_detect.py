"""L1 io: chromosome notation detection (``ChromosomeFormatDetectionMixin``).

Calls the detection methods of ``ChromosomeMapper`` directly with hand-built contig
lists and tiny reference files in ``tmp_path``. Expected formats are written by hand.
"""

from __future__ import annotations

import gzip

import numpy as np
import pandas as pd
import pytest

from gwaslab.io.formats.chromosome_mapper import ChromosomeMapper

VCF_HEAD = "##fileformat=VCFv4.2\n"
VCF_COLS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"


@pytest.fixture
def mapper():
    return ChromosomeMapper()


def _write(path, text):
    path.write_text(text)
    return str(path)


def _write_gz(path, text):
    with gzip.open(path, "wt") as f:
        f.write(text)
    return str(path)


def _vcf(contigs=(), records=()):
    head = VCF_HEAD + "".join(f"##contig=<ID={c}>\n" for c in contigs) + VCF_COLS
    body = "".join(f"{c}\t{100 + i}\t.\tA\tG\t.\t.\t.\n" for i, c in enumerate(records))
    return head + body


# ---------------------------------------------------------------------------
# detect_format: lists / Series
# ---------------------------------------------------------------------------

@pytest.mark.parametrize(
    "data, expected",
    [
        (["1", "2", "22"], "numeric"),
        ([1, 2, 23, 24, 25], "numeric"),
        ([1.0, 2.0], "numeric"),
        (["X", "Y", "MT"], "string"),
        (["1", "X"], "string"),            # one non-numeric value makes it string
        (["M"], "string"),
        (["unknown_contig"], "string"),
        (["chr1", "chrX"], "chr"),
        (["Chr1"], "chr"),
        (["CHRX"], "chr"),
        (["cHr1"], "chr"),                 # prefix match is case-insensitive
        ([" chr1 "], "chr"),               # surrounding whitespace stripped
        (["NC_000001.11", "NC_000023.11"], "nc"),
        (["nc_000001.11"], "nc"),
        (["CM_000001.2"], "nc"),
        (["NC_000001"], "string"),         # RefSeq without version is not NC
        (["1", "chr2"], "chr"),            # chr beats numeric
        (["chr1", "NC_000002.12"], "nc"),  # NC beats chr
        ([], "string"),
        ([None, None], "string"),
        (["1", None, "2"], "numeric"),     # missing values dropped
    ],
)
def test_detect_format_list(mapper, data, expected):
    assert mapper.detect_format(data) == expected


def test_detect_format_series_integer_dtype(mapper):
    assert mapper.detect_format(pd.Series([1, 2, 3], dtype="int64")) == "numeric"
    assert mapper.detect_format(pd.Series([1, pd.NA, 3], dtype="Int64")) == "numeric"


def test_detect_format_series_strings_with_nan(mapper):
    s = pd.Series(["chr1", np.nan, "chr2"], dtype="object")
    assert mapper.detect_format(s) == "chr"
    assert mapper.detect_format(pd.Series([np.nan, np.nan])) == "string"


def test_detect_format_respects_sample_size(mapper):
    data = ["1"] * 5 + ["chrX"]
    assert mapper.detect_format(data, sample_size=5) == "numeric"
    assert mapper.detect_format(data) == "chr"


# ---------------------------------------------------------------------------
# detect_format: single values
# ---------------------------------------------------------------------------

@pytest.mark.parametrize(
    "value, expected",
    [
        (5, "numeric"),
        (np.int64(23), "numeric"),
        ("chrX", "chr"),
        ("  Chr1 ", "chr"),
        ("NC_000023.11", "nc"),
        ("X", "string"),
        ("x", "string"),
        ("MT", "string"),
        ("mt", "string"),
        ("foo", "string"),
        ("23", "string"),  # a lone string is never classified numeric
    ],
)
def test_detect_format_single_value(mapper, value, expected):
    assert mapper.detect_format(value) == expected


# ---------------------------------------------------------------------------
# Non-human species
# ---------------------------------------------------------------------------

def test_detect_format_mouse():
    m = ChromosomeMapper(species="mus musculus")
    assert m.detect_format(["19", "X"]) == "string"
    assert m.detect_format(["1", "19"]) == "numeric"
    assert m.detect_format(["chr19"]) == "chr"


def test_detect_format_chicken_sex_chromosomes():
    m = ChromosomeMapper(species="gallus gallus")
    assert m.detect_format("Z") == "string"
    assert m.detect_format("w") == "string"
    assert m.detect_format(["1", "Z", "W"]) == "string"


# ---------------------------------------------------------------------------
# detect_sumstats_format / _extract_prefix
# ---------------------------------------------------------------------------

@pytest.mark.parametrize(
    "data, expected",
    [([1, 2, 23], "numeric"), (["chr1", "chrX"], "chr"), (["1", "X"], "string")],
)
def test_detect_sumstats_format_returns_detected(mapper, data, expected):
    assert mapper.detect_sumstats_format(data) == expected
    assert mapper._sumstats_format == expected


@pytest.mark.parametrize(
    "chrom, prefix",
    [("chr1", "chr"), ("Chr1", "Chr"), ("CHRX", "CHR"), ("1", ""), ("X", ""), ("NC_000001.11", "")],
)
def test_extract_prefix(mapper, chrom, prefix):
    assert mapper._extract_prefix(chrom) == prefix


# ---------------------------------------------------------------------------
# detect_reference_format: missing file, cache, dispatch
# ---------------------------------------------------------------------------

def test_reference_missing_file_defaults_to_string(mapper, tmp_path):
    assert mapper.detect_reference_format(str(tmp_path / "absent.vcf")) == ("string", "")


def test_reference_result_is_cached(mapper, tmp_path):
    path = _write(tmp_path / "r.gtf", "chr1\tsrc\tgene\t1\t10\t.\t+\t.\tgene_id \"a\";\n")
    assert mapper.detect_reference_format(path) == ("chr", "chr")
    assert mapper._reference_cache[path] == ("chr", "chr")
    # Rewrite the file as numeric: the cached answer is still returned.
    _write(tmp_path / "r.gtf", "1\tsrc\tgene\t1\t10\t.\t+\t.\tgene_id \"a\";\n")
    assert mapper.detect_reference_format(path) == ("chr", "chr")
    assert mapper._reference_format == "chr"
    assert mapper._reference_prefix == "chr"


@pytest.mark.parametrize(
    "name, text, expected",
    [
        ("r.gtf", "Chr1\ts\tgene\t1\t2\t.\t+\t.\tx\n", ("chr", "Chr")),
        ("r.gff", "1\ts\tgene\t1\t2\t.\t+\t.\tx\n", ("numeric", "")),
        ("r.fa", ">NC_000001.11 Homo sapiens\nACGT\n", ("nc", "")),
        ("r.chain", "chain 1 chr1 10 + 0 10 chr1 10 + 0 10 1\n10\n", ("chr", "chr")),
        ("r.bim", "1\trs1\t0\t100\tA\tG\n", ("numeric", "")),
        ("r.bed", "X\t0\t10\nY\t0\t10\n", ("string", "")),
        ("r.txt", "chrX 100\n", ("chr", "chr")),
    ],
)
def test_reference_dispatch_by_suffix(mapper, tmp_path, name, text, expected):
    path = _write(tmp_path / name, text)
    assert mapper.detect_reference_format(path) == expected


def test_reference_suffix_match_is_case_insensitive(mapper, tmp_path):
    path = _write(tmp_path / "R.GTF", "chr2\ts\tgene\t1\t2\t.\t+\t.\tx\n")
    assert mapper.detect_reference_format(path) == ("chr", "chr")


# ---------------------------------------------------------------------------
# VCF
# ---------------------------------------------------------------------------

def test_vcf_header_contigs_chr(mapper, tmp_path):
    path = _write(tmp_path / "a.vcf", _vcf(contigs=["chr1", "chr2", "chrX"]))
    assert mapper._detect_vcf_format(path) == ("chr", "chr")


def test_vcf_header_contigs_string(mapper, tmp_path):
    path = _write(tmp_path / "a.vcf", _vcf(contigs=["1", "X", "MT"]))
    assert mapper._detect_vcf_format(path) == ("string", "")


def test_vcf_numeric_contigs_fall_back_to_records(mapper, tmp_path):
    path = _write(tmp_path / "a.vcf", _vcf(contigs=["1", "2"], records=["1", "2"]))
    assert mapper._detect_vcf_format(path) == ("numeric", "")


def test_vcf_no_header_contigs_uses_records(mapper, tmp_path):
    path = _write(tmp_path / "a.vcf", _vcf(records=["chr3", "chr4"]))
    assert mapper._detect_vcf_format(path) == ("chr", "chr")


def test_vcf_unparsable_falls_back_to_text(mapper, tmp_path):
    # No ##fileformat / #CHROM header: pysam refuses it, the text reader still works.
    path = _write(tmp_path / "a.vcf", "chr1\t100\tA\nchr2\t200\tG\n")
    assert mapper._detect_vcf_format(path) == ("chr", "chr")


def test_vcf_unparsable_gz_text_fallback(mapper, tmp_path):
    path = _write_gz(tmp_path / "a.vcf.gz", "#comment\nNC_000001.11\t100\n")
    assert mapper._detect_vcf_format(path) == ("nc", "")


def test_vcf_unreadable_returns_string(mapper, tmp_path):
    path = tmp_path / "a.vcf.gz"
    path.write_bytes(b"not gzip at all")
    assert mapper._detect_vcf_format(str(path)) == ("string", "")


@pytest.mark.xfail(
    strict=True,
    reason="numeric VCF header contigs are ignored; with no records the VCF is reported as 'string'",
)
def test_vcf_numeric_contigs_without_records(mapper, tmp_path):
    path = _write(tmp_path / "a.vcf", _vcf(contigs=["1", "2", "22"]))
    assert mapper._detect_vcf_format(path) == ("numeric", "")


# ---------------------------------------------------------------------------
# GTF
# ---------------------------------------------------------------------------

def test_gtf_skips_comment_lines(mapper, tmp_path):
    path = _write(tmp_path / "a.gtf", "#!genome-build GRCh38\n#chr\n1\ts\tgene\t1\t2\t.\t+\t.\tx\n")
    assert mapper._detect_gtf_format(path) == ("numeric", "")


def test_gtf_gz(mapper, tmp_path):
    path = _write_gz(tmp_path / "a.gtf.gz", "chrX\ts\tgene\t1\t2\t.\t+\t.\tx\n")
    assert mapper._detect_gtf_format(path) == ("chr", "chr")


def test_gtf_only_comments_returns_string(mapper, tmp_path):
    path = _write(tmp_path / "a.gtf", "# nothing here\n")
    assert mapper._detect_gtf_format(path) == ("string", "")


def test_gtf_bad_gzip_returns_string(mapper, tmp_path):
    path = _write(tmp_path / "a.gtf.gz", "chr1\ts\tgene\n")
    assert mapper._detect_gtf_format(path) == ("string", "")


# ---------------------------------------------------------------------------
# FASTA
# ---------------------------------------------------------------------------

def test_fasta_header_first_word(mapper, tmp_path):
    path = _write(tmp_path / "a.fa", ">chr1 AC:CM000663.2 LN:248956422\nACGT\n>chr2\nACGT\n")
    assert mapper._detect_fasta_format(path) == ("chr", "chr")


@pytest.mark.parametrize("name", ["a.fa.gz", "a.fa.bgz"])
def test_fasta_compressed(mapper, tmp_path, name):
    path = _write_gz(tmp_path / name, ">1\nACGT\n>2\nACGT\n")
    assert mapper._detect_fasta_format(path) == ("numeric", "")


def test_fasta_without_headers_returns_string(mapper, tmp_path):
    path = _write(tmp_path / "a.fa", "ACGT\nACGT\n")
    assert mapper._detect_fasta_format(path) == ("string", "")


def test_fasta_bad_gzip_returns_string(mapper, tmp_path):
    path = _write(tmp_path / "a.fa.gz", ">chr1\nACGT\n")
    assert mapper._detect_fasta_format(path) == ("string", "")


# ---------------------------------------------------------------------------
# Chain
# ---------------------------------------------------------------------------

def test_chain_uses_target_name(mapper, tmp_path):
    # Target (tName, 3rd field) is numeric although the query is chr-prefixed.
    path = _write(tmp_path / "a.chain", "chain 100 1 10 + 0 10 chr1 10 + 0 10 1\n10\n\n")
    assert mapper._detect_chain_format(path) == ("numeric", "")


def test_chain_gz(mapper, tmp_path):
    path = _write_gz(tmp_path / "a.chain.gz", "chain 100 CHR1 10 + 0 10 1 10 + 0 10 1\n")
    assert mapper._detect_chain_format(path) == ("chr", "CHR")


def test_chain_without_chain_lines_returns_string(mapper, tmp_path):
    path = _write(tmp_path / "a.chain", "chain 1\n10\n0\n")
    assert mapper._detect_chain_format(path) == ("string", "")


def test_chain_bad_gzip_returns_string(mapper, tmp_path):
    path = _write(tmp_path / "a.chain.gz", "chain 1 chr1 10\n")
    assert mapper._detect_chain_format(path) == ("string", "")


# ---------------------------------------------------------------------------
# PLINK
# ---------------------------------------------------------------------------

def test_plink_bim(mapper, tmp_path):
    path = _write(tmp_path / "a.bim", "1 rs1 0 100 A G\n23 rs2 0 200 C T\n26 rs3 0 300 A C\n")
    assert mapper._detect_plink_format(path) == ("numeric", "")


def test_plink_always_numeric_even_for_chr_names(mapper, tmp_path):
    path = _write(tmp_path / "a.pvar", "#CHROM\tPOS\tID\tREF\tALT\nchr1\t100\trs1\tA\tG\n")
    assert mapper._detect_plink_format(path) == ("numeric", "")


def test_plink_gz(mapper, tmp_path):
    path = _write_gz(tmp_path / "a.bim.gz", "X rs1 0 100 A G\n")
    assert mapper._detect_plink_format(path) == ("numeric", "")


def test_plink_pvar_zst(mapper, tmp_path):
    zstd = pytest.importorskip("zstandard")
    path = tmp_path / "a.pvar.zst"
    path.write_bytes(zstd.ZstdCompressor().compress(b"#CHROM\tPOS\n1\t100\n2\t200\n"))
    assert mapper._detect_plink_format(str(path)) == ("numeric", "")
    assert mapper._extract_contigs_from_file(str(path)) == ["1", "2"]


def test_plink_empty_file(mapper, tmp_path):
    path = _write(tmp_path / "a.map", "")
    assert mapper._detect_plink_format(path) == ("numeric", "")


def test_plink_missing_file_defaults_numeric(mapper, tmp_path):
    assert mapper._detect_plink_format(str(tmp_path / "absent.bim")) == ("numeric", "")


@pytest.mark.xfail(
    strict=True,
    reason="corrupt .pvar.zst raises zstandard.ZstdError (not in _READ_ERRORS) instead of defaulting to numeric",
)
def test_plink_corrupt_zst_defaults_numeric(mapper, tmp_path):
    pytest.importorskip("zstandard")
    path = tmp_path / "a.pvar.zst"
    path.write_bytes(b"garbage")
    assert mapper._detect_plink_format(str(path)) == ("numeric", "")


# ---------------------------------------------------------------------------
# BED
# ---------------------------------------------------------------------------

@pytest.mark.parametrize(
    "text, expected",
    [
        ("chr1\t0\t10\nchr2\t5\t20\n", ("chr", "chr")),
        ("1\t0\t10\n23\t0\t10\n", ("numeric", "")),
        ("NC_000001.11\t0\t10\n", ("nc", "")),
    ],
)
def test_bed_formats(mapper, tmp_path, text, expected):
    path = _write(tmp_path / "a.bed", text)
    assert mapper._detect_bed_format(path) == expected


def test_bed_gz(mapper, tmp_path):
    path = _write_gz(tmp_path / "a.bed.gz", "chrX\t0\t10\n")
    assert mapper._detect_bed_format(path) == ("chr", "chr")


def test_bed_empty_returns_string(mapper, tmp_path):
    path = _write(tmp_path / "a.bed", "")
    assert mapper._detect_bed_format(path) == ("string", "")


@pytest.mark.xfail(
    strict=True,
    reason="BED 'track'/'browser' header lines (documented as supported) make read_bed fail, so detection falls back to 'string'",
)
def test_bed_with_track_line(mapper, tmp_path):
    path = _write(tmp_path / "a.bed", "track name=x\nchr1\t0\t10\nchr2\t0\t10\n")
    assert mapper._detect_bed_format(path) == ("chr", "chr")


# ---------------------------------------------------------------------------
# Generic
# ---------------------------------------------------------------------------

def test_generic_first_column(mapper, tmp_path):
    path = _write(tmp_path / "a.tsv", "chr1 100\n\nchr2 200\n")
    assert mapper._detect_generic_format(path) == ("chr", "chr")


def test_generic_gz(mapper, tmp_path):
    path = _write_gz(tmp_path / "a.txt.gz", "1\t100\n2\t200\n")
    assert mapper._detect_generic_format(path) == ("numeric", "")


def test_generic_empty_returns_string(mapper, tmp_path):
    path = _write(tmp_path / "a.txt", "")
    assert mapper._detect_generic_format(path) == ("string", "")


def test_generic_undecodable_returns_string(mapper, tmp_path):
    path = tmp_path / "a.bin"
    path.write_bytes(b"\xff\xfe\x00\x81\x82\x83\n")
    assert mapper._detect_generic_format(str(path)) == ("string", "")


# ---------------------------------------------------------------------------
# _extract_contigs_from_file
# ---------------------------------------------------------------------------

def test_contigs_vcf_header(mapper, tmp_path):
    path = _write(tmp_path / "a.vcf", _vcf(contigs=["chr1", "chr2", "chrM"]))
    assert mapper._extract_contigs_from_file(path) == ["chr1", "chr2", "chrM"]


def test_contigs_vcf_unreadable_is_empty(mapper, tmp_path):
    path = _write(tmp_path / "a.vcf", "chr1\t100\n")
    assert mapper._extract_contigs_from_file(path) == []


def test_contigs_gtf_unique_in_order(mapper, tmp_path):
    text = "#hdr\nchr2\ts\tgene\n chr1\ts\tgene\nchr2\ts\texon\n"
    path = _write(tmp_path / "a.gtf", text)
    assert mapper._extract_contigs_from_file(path) == ["chr2", "chr1"]


def test_contigs_gtf_gz(mapper, tmp_path):
    path = _write_gz(tmp_path / "a.gff.gz", "1\ts\tgene\nX\ts\tgene\n")
    assert mapper._extract_contigs_from_file(path) == ["1", "X"]


def test_contigs_fasta(mapper, tmp_path):
    path = _write(tmp_path / "a.fa", ">chr1 desc\nACGT\n>chrX\nACGT\n")
    assert mapper._extract_contigs_from_file(path) == ["chr1", "chrX"]


def test_contigs_fasta_unreadable_is_empty(mapper, tmp_path):
    assert mapper._extract_contigs_from_file(str(tmp_path / "absent.fa")) == []


def test_contigs_bed(mapper, tmp_path):
    path = _write(tmp_path / "a.bed", "chr2\t0\t10\nchr1\t0\t10\nchr2\t20\t30\n")
    assert mapper._extract_contigs_from_file(path) == ["chr2", "chr1"]


def test_contigs_bed_empty(mapper, tmp_path):
    path = _write(tmp_path / "a.bed", "")
    assert mapper._extract_contigs_from_file(path) == []


def test_contigs_plink_skips_comments_and_dedups(mapper, tmp_path):
    path = _write(tmp_path / "a.pvar", "#CHROM\tPOS\n1\t1\n1\t2\n23\t3\n\n")
    assert mapper._extract_contigs_from_file(path) == ["1", "23"]


def test_contigs_unknown_suffix_is_empty(mapper, tmp_path):
    path = _write(tmp_path / "a.txt", "chr1\t100\n")
    assert mapper._extract_contigs_from_file(path) == []
