"""Gene annotation (GTF) resources: download the reference GTF, then read it with io/formats/gtf."""
import pandas as pd
from gwaslab_agent.reference.download import check_and_download
from gwaslab_agent.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab_agent.io.formats.gtf import read_gtf, read_gtf_chunks

# Module-level cache for GTF data
_GTF_CACHE = {}
_GTF_PATH_CACHE = {}


GENE_COLUMNS = ["seqname", "start", "end", "strand", "feature", "gene_biotype", "gene_id", "gene_name"]


def _chrom_number(chrom) -> int:
    mapper = ChromosomeMapper()
    mapper.detect_sumstats_format(pd.Series([str(chrom)]))
    return int(mapper.to_numeric(str(chrom)))


def _gene_table_cache(data_path: str) -> str:
    """Path of the columnar sidecar of a downloaded GTF: ``<gtf>.genes.parquet``.

    Built once (sorted by chromosome, small row groups) so later reads fetch only the
    row groups of one chromosome instead of parsing the whole text file again.
    """
    import os

    import polars as pl

    cache = f"{data_path}.genes.parquet"
    if os.path.exists(cache) and os.path.getmtime(cache) >= os.path.getmtime(data_path):
        return cache
    # Parse in blocks: reading the whole Ensembl GTF at once peaks at several GB.
    parts = []
    for part in read_gtf_chunks(data_path, usecols=GENE_COLUMNS):
        mapper = ChromosomeMapper()
        mapper.detect_sumstats_format(part["seqname"])
        # Contigs without a chromosome number (e.g. GL000192.1) get a missing _chr.
        number = pd.to_numeric(pd.Series(mapper.to_numeric(part["seqname"])), errors="coerce").astype("Int16")
        parts.append(pl.from_pandas(part).with_columns(pl.Series("_chr", number, dtype=pl.Int16)))
    if not parts:
        parts = [pl.DataFrame(schema={**{c: pl.String for c in GENE_COLUMNS}, "_chr": pl.Int16})]
    table = pl.concat(parts, how="diagonal_relaxed").sort("_chr", maintain_order=True)
    from gwaslab_agent.io.formats.parquet import write_polars_parquet

    write_polars_parquet(table, cache, row_group_size=50_000, statistics=True)
    return cache


def _read_gene_rows(data_path: str, chrom) -> pd.DataFrame:
    """Rows of one chromosome from the GTF, via the parquet sidecar when it can be written."""
    import polars as pl

    try:
        cache = _gene_table_cache(data_path)
    except OSError:  # read-only reference directory: parse the text file for this chromosome
        return read_gtf(data_path, chrom=str(chrom), usecols=GENE_COLUMNS)
    from gwaslab_agent.io.formats.parquet import scan_parquet_frame

    rows = (
        scan_parquet_frame(cache)
        .filter(pl.col("_chr") == _chrom_number(chrom))
        .drop("_chr")
        .collect()
    )
    out = rows.to_pandas()
    out["seqname"] = out["seqname"].astype("string")
    return out

def get_gtf(chrom, build, source="ensembl", if_return_path=False):
    """Get GTF data for a specific chromosome.
    
    Optimized to filter by chromosome early during file reading for speed.
    Results are cached for faster subsequent access.
    
Parameters
----------
chrom : str or int
    Chromosome number or name (e.g., "1", "X", 23)
build : str
    Genome build ("19" or "38")
source : str
    Data source ("ensembl" or "refseq")
if_return_path : bool, optional
    If True, return both the GTF data and the actual file path as a tuple.
Returns
-------
pandas.DataFrame or tuple
    If if_return_path is False: GTF data for the specified chromosome
    If if_return_path is True: tuple of (GTF data, file path)

Raises
------
InputError
    Build other than "19"/"38" or source other than "ensembl"/"refseq".
"""
    cache_key = f"{build}_{source}_{chrom}"
    
    if cache_key in _GTF_CACHE:
        gtf = _GTF_CACHE[cache_key].copy()
        if if_return_path:
            data_path = _GTF_PATH_CACHE.get(cache_key, None)
            return gtf, data_path
        return gtf
    
    gtf = None
    data_path = None
    if build not in ("19", "38") or source not in ("ensembl", "refseq"):
        from gwaslab_agent.common.errors import InputError
        raise InputError(f"get_gtf: build must be '19' or '38' and source 'ensembl' or 'refseq', "
                         f"got build={build!r}, source={source!r}")

    if source == "ensembl":
        if build == "19":
            data_path = check_and_download("ensembl_hg19_gtf")
            gtf = _read_gene_rows(data_path, chrom)
        if build == "38":
            data_path = check_and_download("ensembl_hg38_gtf")
            gtf = _read_gene_rows(data_path, chrom)
    if source == "refseq":
        # Use ChromosomeMapper to convert chromosome to NCBI RefSeq ID format
        mapper = ChromosomeMapper(species="homo sapiens", build=build)
        mapper.detect_sumstats_format(pd.Series([chrom]))
        chrom_NC = mapper.to_nc(chrom)
        
        if build == "19":
            data_path = check_and_download("refseq_hg19_gtf")
            # Filter by chromosome early for speed
            gtf = read_gtf(
                data_path,
                chrom=chrom_NC,  # Early filtering by chromosome (NC format)
                usecols=[
                    "seqname",
                    "start",
                    "end",
                    "strand",
                    "feature",
                    "gene_biotype",
                    "gene_id",
                    "gene_name",
                ],
            )
            # Convert seqname back to chromosome number using ChromosomeMapper
            mapper_back = ChromosomeMapper(species="homo sapiens", build=build)
            mapper_back.detect_sumstats_format(gtf["seqname"])
            gtf["seqname"] = mapper_back.to_string(gtf["seqname"]).astype("string")
        if build == "38":
            data_path = check_and_download("refseq_hg38_gtf")
            # Filter by chromosome early for speed
            gtf = read_gtf(
                data_path,
                chrom=chrom_NC,  # Early filtering by chromosome (NC format)
                usecols=[
                    "seqname",
                    "start",
                    "end",
                    "strand",
                    "feature",
                    "gene_biotype",
                    "gene_id",
                    "gene_name",
                ],
            )
            # Convert seqname back to chromosome number using ChromosomeMapper
            mapper_back = ChromosomeMapper(species="homo sapiens", build=build)
            mapper_back.detect_sumstats_format(gtf["seqname"])
            gtf["seqname"] = mapper_back.to_string(gtf["seqname"]).astype("string")
    if gtf is None:
        gtf = pd.DataFrame(
            columns=[
                "seqname",
                "start",
                "end",
                "strand",
                "feature",
                "gene_biotype",
                "gene_id",
                "gene_name",
            ]
        )
    
    _GTF_CACHE[cache_key] = gtf.copy()
    if data_path is not None:
        _GTF_PATH_CACHE[cache_key] = data_path
    
    # Return based on if_return_path flag
    if if_return_path:
        return gtf, data_path
    return gtf
