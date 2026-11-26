"""HapMap3 variant lists shipped in gwaslab_agent/data/hapmap3_SNPs, loaded as cached polars DataFrames."""
from __future__ import annotations

from gwaslab_agent.io.formats.tabular import read_delimited, read_polars_delimited
from gwaslab_agent.common.package_data import DATA_DIR

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import polars as pl

_HAPMAP_DF_CACHE = {}
_HAPMAP_FULL_CACHE = {}

def _get_hapmap_df_polars(build: str) -> pl.DataFrame:
    """Get Hapmap3 coordinates as a Polars DataFrame for fast lookup.
"""
    import polars as pl
    if build in _HAPMAP_DF_CACHE:
        return _HAPMAP_DF_CACHE[build]
    
    # Read directly with Polars - no pandas conversion
    base = DATA_DIR / "hapmap3_SNPs"
    if build == "19":
        p = base / "hapmap3_db150_hg19.snplist.gz"
    else:
        p = base / "hapmap3_db151_hg38.snplist.gz"
    
    # Read with Polars - keep as Polars DataFrame
    # File is tab-separated, so we use "\t" as separator
    try:
        hapmap_df = read_polars_delimited(
            p,
            separator="\t",
            columns=["#CHROM", "POS"],
            schema={"#CHROM": pl.Int64, "POS": pl.Int64},
            null_values=["", "NA", "N/A"]
        ).rename({"#CHROM": "CHR"})
    except pl.exceptions.PolarsError:
        # Fallback to pandas if Polars fails, then convert to Polars
        df = read_delimited(p, sep="\t", usecols=["#CHROM", "POS"], dtype={"#CHROM": "Int64", "POS": "Int64"})
        df = df.rename(columns={"#CHROM": "CHR"})
        hapmap_df = pl.from_pandas(df[["CHR", "POS"]])
    
    _HAPMAP_DF_CACHE[build] = hapmap_df
    return hapmap_df

def _get_hapmap_full_polars(build: str, include_alleles: bool = True) -> pl.DataFrame:
    """Get full Hapmap3 data as a Polars DataFrame with rsid, CHR, POS, and optionally A1, A2.
    
Parameters
----------
build : str
    Genome build version ("19" or "38")
include_alleles : bool, default True
    If True, includes A1 and A2 columns. If False, only includes rsid, CHR, POS.
Returns
-------
pl.DataFrame
    Polars DataFrame with hapmap3 data
"""
    import polars as pl
    cache_key = f"{build}_{include_alleles}"
    if cache_key in _HAPMAP_FULL_CACHE:
        return _HAPMAP_FULL_CACHE[cache_key]
    
    # Read directly with Polars - no pandas conversion
    base = DATA_DIR / "hapmap3_SNPs"
    if build == "19":
        p = base / "hapmap3_db150_hg19.snplist.gz"
    else:
        p = base / "hapmap3_db151_hg38.snplist.gz"
    
    # Determine columns to read
    columns = ["#CHROM", "POS", "rsid"]
    if include_alleles:
        columns.extend(["A1", "A2"])
    
    # Read directly with Polars - file is tab-separated
    # Define schema for type safety and performance
    schema = {
        "#CHROM": pl.Int64,
        "POS": pl.Int64,
        "rsid": pl.Utf8
    }
    if include_alleles:
        schema["A1"] = pl.Utf8
        schema["A2"] = pl.Utf8
    
    try:
        hapmap_df = read_polars_delimited(
            p,
            separator="\t",
            columns=columns,
            schema=schema,
            null_values=["", "NA", "N/A"]
        ).rename({"#CHROM": "CHR"})
    except pl.exceptions.PolarsError:
        # Fallback to pandas if Polars fails, then convert to Polars
        df = read_delimited(
            p, 
            sep="\t", 
            usecols=columns, 
            dtype={"#CHROM": "Int64", "POS": "Int64", "rsid": "string"}
        )
        df = df.rename(columns={"#CHROM": "CHR"})
        hapmap_df = pl.from_pandas(df)
        # Ensure A1 and A2 are strings if included
        if include_alleles:
            hapmap_df = hapmap_df.with_columns([
                pl.col("A1").cast(pl.Utf8),
                pl.col("A2").cast(pl.Utf8)
            ])
    
    _HAPMAP_FULL_CACHE[cache_key] = hapmap_df
    return hapmap_df
