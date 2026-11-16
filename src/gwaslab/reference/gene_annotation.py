"""Gene annotation (GTF) resources: download the reference GTF, then read it with io/formats/gtf."""
import pandas as pd
from gwaslab.reference.download import check_and_download
from gwaslab.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab.io.formats.gtf import read_gtf

# Module-level cache for GTF data
_GTF_CACHE = {}
_GTF_PATH_CACHE = {}

def get_gtf(chrom, build="19", source="ensembl", if_return_path=False):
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
    Default is False.
Returns
-------
pandas.DataFrame or tuple
    If if_return_path is False: GTF data for the specified chromosome
    If if_return_path is True: tuple of (GTF data, file path)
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
    
    if source == "ensembl":
        if build == "19":
            data_path = check_and_download("ensembl_hg19_gtf")
            gtf = read_gtf(
                data_path,
                chrom=str(chrom),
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
        if build == "38":
            data_path = check_and_download("ensembl_hg38_gtf")
            gtf = read_gtf(
                data_path,
                chrom=str(chrom),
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
