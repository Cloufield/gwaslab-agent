"""Filters of the ops group (§4.8): filter_value, filter_region, filter_flanking,
filter_variants, search and random_variants, as L2 functions and Sumstats methods."""

import pandas as pd
import pytest

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.ops.filter import (
    _get_region_start_and_end,
    filter_flanking,
    filter_region,
    filter_value,
    filter_variants,
    sample_variants,
    search_variants,
)
from gwaslab_agent.schema.region import format_region, parse_region
from gwaslab_agent.sumstats.sumstats import Sumstats


def make_df():
    rows = [
        {"CHR": 1, "POS": 1000, "P": 5e-8, "EA": "A", "NEA": "G", "SNPID": "1:1000_G_A", "rsID": "rs1000", "EAF": 0.25, "INFO": 0.95},
        {"CHR": 1, "POS": 2000, "P": 0.05, "EA": "AT", "NEA": "A", "SNPID": "1:2000_A_AT", "rsID": "rs2000", "EAF": 0.10, "INFO": 0.80},
        {"CHR": 1, "POS": 3000, "P": 0.5, "EA": "A", "NEA": "T", "SNPID": "1:3000_T_A", "rsID": "rs3000", "EAF": 0.30, "INFO": None},
        {"CHR": 2, "POS": 1500, "P": 1e-3, "EA": "C", "NEA": "T", "SNPID": "2:1500_T_C", "rsID": "rs1500", "EAF": 0.45, "INFO": 0.99},
        {"CHR": 2, "POS": 2500, "P": 0.2, "EA": "G", "NEA": "GT", "SNPID": "2:2500_GT_G", "rsID": "rs2500", "EAF": 0.55, "INFO": 0.60},
        {"CHR": 6, "POS": 30_000_000, "P": 0.3, "EA": "C", "NEA": "G", "SNPID": "6:30000000_G_C", "rsID": "rs6", "EAF": 0.2, "INFO": 0.9},
        {"CHR": 23, "POS": 5000, "P": 1e-5, "EA": "A", "NEA": "G", "SNPID": "X:5000_G_A", "rsID": "rs23", "EAF": 0.2, "INFO": 0.9},
    ]
    return pd.DataFrame(rows)


@pytest.fixture
def df():
    return make_df()


@pytest.fixture
def gl():
    s = Sumstats(sumstats=make_df(), chrom="CHR", pos="POS", p="P", ea="EA", nea="NEA", snpid="SNPID",
                 rsid="rsID", eaf="EAF", other=["INFO"], verbose=False)
    s.set_build(build="19", verbose=False)
    return s


LOG = Log()


# --------------------------------------------------------------------------- region parser

def test_parse_region_formats():
    assert parse_region("1:100-200") == (1, 100, 200)
    assert parse_region("chr6:25,000,000-34,000,000") == (6, 25_000_000, 34_000_000)
    assert parse_region("X:1-2") == (23, 1, 2)
    assert format_region(6, 1, 2) == "6:1-2"
    with pytest.raises(InputError):
        parse_region("1:200-100")
    with pytest.raises(InputError):
        parse_region("1-100-200")


# --------------------------------------------------------------------------- filter_value

def test_filter_value_sql(df):
    out = filter_value(df, expr="P < 0.01 AND EAF > 0.2", log=LOG)
    assert set(out["SNPID"]) == {"1:1000_G_A", "2:1500_T_C"}
    assert len(df) == 7  # input untouched


def test_filter_value_not_and_null(df):
    out = filter_value(df, expr="NOT (INFO < 0.9)", log=LOG)
    # the NULL INFO row is dropped: NOT (NULL) is NULL
    assert "1:3000_T_A" not in set(out["SNPID"])
    assert (out["INFO"] >= 0.9).all()


def test_filter_value_bad_expression(df):
    with pytest.raises(InputError):
        filter_value(df, expr="NOSUCHCOL > 1", log=LOG)
    with pytest.raises(InputError):
        filter_value(df, expr="P + 1", log=LOG)


# --------------------------------------------------------------------------- filter_region

def test_filter_region_inclusive_bounds(df):
    out = filter_region(df, region="1:1000-2000", log=LOG)
    assert list(out["POS"]) == [1000, 2000]
    out = filter_region(df, region="1:1000-2000", keep=False, log=LOG)
    assert len(out) == 5


def test_filter_region_needs_exactly_one(df, tmp_path):
    with pytest.raises(UsageError):
        filter_region(df, log=LOG)
    bed = tmp_path / "r.bed"
    bed.write_text("chr1\t900\t2100\n")
    with pytest.raises(UsageError):
        filter_region(df, region="1:1-2", bed=bed, log=LOG)


@pytest.mark.parametrize("chrom", ["chr1", "1"])
def test_filter_region_bed(df, tmp_path, chrom):
    bed = tmp_path / "r.bed"
    # BED is 0-based half-open: [999, 2000) covers 1-based positions 1000..2000
    bed.write_text(f"{chrom}\t999\t2000\nchrX\t4999\t5000\n")
    kept = filter_region(df, bed=bed, log=LOG)
    assert set(kept["SNPID"]) == {"1:1000_G_A", "1:2000_A_AT", "X:5000_G_A"}
    dropped = filter_region(df, bed=bed, keep=False, log=LOG)
    assert len(dropped) + len(kept) == len(df)
    assert list(kept.index) == sorted(kept.index)  # order preserved


def test_filter_region_bed_overlapping_intervals(df, tmp_path):
    bed = tmp_path / "r.bed"
    bed.write_text("1\t0\t5000\n1\t1500\t1600\n2\t2000\t3000\n")
    kept = filter_region(df, bed=bed, log=LOG)
    assert set(kept["SNPID"]) == {"1:1000_G_A", "1:2000_A_AT", "1:3000_T_A", "2:2500_GT_G"}


def test_filter_region_string_chromosomes(df):
    df = df.assign(CHR=df["CHR"].astype(str).replace({"23": "X"}))
    out = filter_region(df, region="X:1-10000", log=LOG)
    assert list(out["SNPID"]) == ["X:5000_G_A"]


# --------------------------------------------------------------------------- filter_flanking

def test_filter_flanking(df):
    out = filter_flanking(df, variant_ids=["rs2000"], window_kb=1, log=LOG)
    assert set(out["POS"]) == {1000, 2000, 3000}
    out = filter_flanking(df, variant_ids=["1:1000_G_A", "rs1500"], window_kb=0, log=LOG)
    assert set(out["SNPID"]) == {"1:1000_G_A", "2:1500_T_C"}


def test_filter_flanking_missing_id(df):
    with pytest.raises(InputError):
        filter_flanking(df, variant_ids=["rs_missing"], window_kb=1, log=LOG)


def test_filter_flanking_compares_chromosomes_as_numbers(df):
    # text CHR ("1", "chr1", "X") matches the numeric chromosome of the same variant
    text = df.assign(CHR=["1", "chr1", "1", "2", "2", "6", "X"])
    out = filter_flanking(text, variant_ids=["rs2000"], window_kb=1, log=LOG)
    assert out["SNPID"].tolist() == ["1:1000_G_A", "1:2000_A_AT", "1:3000_T_A"]
    out = filter_flanking(text, variant_ids=["rs23"], window_kb=1, log=LOG)
    assert out["SNPID"].tolist() == ["X:5000_G_A"]


@pytest.mark.parametrize("column, value", [("POS", float("nan")), ("CHR", None)])
def test_filter_flanking_centre_without_position_raises(df, column, value):
    bad = df.astype({column: object})
    bad.loc[1, column] = value
    with pytest.raises(InputError, match="rs2000"):
        filter_flanking(bad, variant_ids=["rs2000"], window_kb=1, log=LOG)


# --------------------------------------------------------------------------- filter_variants

def test_filter_variants_kinds(df):
    snps = filter_variants(df, kind="snp", log=LOG)
    assert ((snps["EA"].str.len() == 1) & (snps["NEA"].str.len() == 1)).all()
    indels = filter_variants(df, kind="indel", log=LOG)
    assert set(indels["SNPID"]) == {"1:2000_A_AT", "2:2500_GT_G"}
    pal = filter_variants(df, kind="palindromic", log=LOG)
    assert set(pal["SNPID"]) == {"1:3000_T_A", "6:30000000_G_C"}
    no_pal = filter_variants(df, kind="palindromic", keep=False, log=LOG)
    assert len(pal) + len(no_pal) == len(df)
    no_hla = filter_variants(df, kind="hla", keep=False, log=LOG)
    assert 6 not in set(no_hla["CHR"])


def test_filter_variants_hapmap3_needs_build(df):
    with pytest.raises(UsageError):
        filter_variants(df, kind="hapmap3", log=LOG)


# --------------------------------------------------------------------------- search / sample

def test_search_variants(df):
    found = search_variants(df, variant_ids=["rs1000", "1:2000", "2:2500:G:GT", "2:1500:C:T"], log=LOG)
    assert set(found["SNPID"]) == {"1:1000_G_A", "1:2000_A_AT", "2:2500_GT_G", "2:1500_T_C"}


def test_sample_variants(df):
    a = sample_variants(df, n=3, seed=1, log=LOG)
    b = sample_variants(df, n=3, seed=1, log=LOG)
    assert len(a) == 3 and list(a.index) == list(b.index)
    with pytest.raises(UsageError):
        sample_variants(df, n=1, frac=0.5, log=LOG)


def test_region_start_and_end():
    assert _get_region_start_and_end(1, 600_000, window_kb=500) == [1, 100_000, 1_100_000]
    assert _get_region_start_and_end(1, 100, window_kb=500)[1] == 1


# --------------------------------------------------------------------------- Sumstats methods mutate self

def test_methods_mutate_and_return_self(gl):
    out = gl.filter_value(expr="P < 0.1", verbose=False)
    assert out is gl and len(gl.data) == 4
    gl.filter_region(region="1:1-5000", verbose=False)
    assert set(gl.data["CHR"].astype(int)) == {1}
    gl.filter_variants(kind="snp", verbose=False)
    assert list(gl.data["SNPID"]) == ["1:1000_G_A"]


def test_methods_flanking_search_random(gl):
    gl.filter_flanking(variant_ids=["rs1000"], window_kb=2, verbose=False)
    assert set(gl.data["POS"]) == {1000, 2000, 3000}
    gl.search(variant_ids=["rs3000"], verbose=False)
    assert list(gl.data["SNPID"]) == ["1:3000_T_A"]


def test_random_variants_method(gl):
    gl.random_variants(n_variants=2, seed=0, verbose=False)
    assert len(gl.data) == 2


def test_filter_expression_accepts_scientific_notation():
    import pandas as pd

    from gwaslab_agent.ops.filter import _normalize_numbers, _sql_mask

    df = pd.DataFrame({"P": [1e-9, 1e-3, 0.5], "SNPID": ["a", "5e-8", "c"]})
    assert _sql_mask(df, "P < 5e-8").tolist() == [True, False, False]
    assert _sql_mask(df, "P < 1E-2 AND P > 2.5e-10").tolist() == [True, True, False]
    assert _sql_mask(df, "SNPID = '5e-8'").tolist() == [False, True, False]
    assert _normalize_numbers("x1e5 < 5.5e-8 OR P < 5e-8") == "x1e5 < 5.5e-8 OR P < 5.0e-8"
