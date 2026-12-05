"""GTF and GFF3 annotation reader (Polars) and protein-coding / all-gene GTF extracts."""

import pandas as pd

from gwaslab_agent.io.formats.tabular import read_delimited
from os import path
from os.path import exists
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab_agent.io.formats.compress import PANDAS_GZIP_COMPRESSION

# GTF/GFF file suffix definitions
from gwaslab_agent.io.formats.contigs import GTF_GFF_SUFFIXES as GTF_GFF_SUFFIXES

# GTF required columns
REQUIRED_COLUMNS = [
    "seqname",
    "source",
    "feature",
    "start",
    "end",
    "score",
    "strand",
    "frame",
    "attribute",
]


def _parse_frame(value):
    """Parse the frame column: 0, 1 or 2; '.' and invalid values are missing (None).
"""
    if value == "." or value is None:
        return None
    try:
        frame = int(value)
    except (ValueError, TypeError):
        return None
    return frame if frame in (0, 1, 2) else None


# GFF3 attributes that stand in for GTF gene attributes on "gene" rows (Ensembl/NCBI GFF3).
_GFF3_GENE_EQUIVALENTS = {"gene_id": "ID", "gene_name": "Name", "gene_biotype": "biotype"}


def _is_gff3(df) -> bool:
    """True when attributes are GFF3 ``key=value`` pairs rather than GTF ``key "value"`` pairs."""
    import polars as pl

    sample = df.select(pl.col("attribute").drop_nulls().head(100))["attribute"]
    return len(sample) > 0 and bool(sample.str.contains(r'^\s*[^\s=;"]+=').all())


def _attribute_pairs(gff3: bool):
    """Expression giving each row's attributes as "key value" strings, respecting GTF quotes."""
    import polars as pl

    if not gff3:
        return pl.col("attribute").str.extract_all(r'[^\s;]+[ \t]+(?:"[^"]*"|[^;"]*)').list.eval(
            pl.element().str.strip_chars())
    pair = pl.element().str.strip_chars().str.replace("=", " ", literal=True)
    for code, char in (("%3B", ";"), ("%3D", "="), ("%26", "&"), ("%2C", ","), ("%09", "\t"), ("%25", "%")):
        pair = pair.str.replace_all(code, char, literal=True)
    return pl.col("attribute").str.extract_all(r"[^;=]+=[^;]*").list.eval(pair)


def _expand_attributes(df, restrict_attribute_columns):
    """Replace the attribute column by one column per GTF (or GFF3) attribute key."""
    import polars as pl

    gff3 = _is_gff3(df)
    if not gff3:
        # Fix broken quotes first (handles some Ensembl GTF issues)
        df = df.with_columns(pl.col("attribute").str.replace_all(';"', '"').str.replace_all(";-", "-"))
    pairs = _attribute_pairs(gff3)
    if restrict_attribute_columns is None:
        keys = (df.select(pairs.alias("p")).explode("p")
                .select(pl.col("p").str.extract(r"^(\S+)\s", 1).alias("k"))
                .drop_nulls().unique(maintain_order=True)["k"].to_list())
    else:
        keys = list(restrict_attribute_columns)
        if gff3:
            keys += [_GFF3_GENE_EQUIVALENTS[k] for k in keys if k in _GFF3_GENE_EQUIVALENTS]

    def _value_of(key: str) -> pl.Expr:
        prefix = key + " "
        value = pl.element().str.strip_prefix(prefix).str.strip_chars()
        unquoted = (pl.when(value.str.starts_with('"'))
                    .then(value.str.slice(1).str.strip_suffix('"')).otherwise(value))
        found = pairs.list.eval(pl.element().filter(pl.element().str.starts_with(prefix))).list.eval(unquoted)
        return pl.when(found.list.len() > 0).then(found.list.join(",")).otherwise(None).alias(key)

    df = df.with_columns([_value_of(k) for k in dict.fromkeys(keys)]).drop("attribute")
    if gff3:
        is_gene = pl.col("feature") == "gene"
        for target, source in _GFF3_GENE_EQUIVALENTS.items():
            if source in df.columns:
                derived = pl.when(is_gene).then(pl.col(source).str.replace(r"^gene[:-]", ""))
                current = pl.col(target) if target in df.columns else pl.lit(None, dtype=pl.String)
                df = df.with_columns(pl.coalesce(current, derived).alias(target))
    return df


def read_gtf(
    filepath_or_buffer,
    usecols=None,
    features=None,
    chrom=None,
    expand_attribute_column=True,
    infer_biotype_column=False,
    species=None,
):
    """Fast GTF file reader using Polars.

    Returns a pandas DataFrame for compatibility.
    
Parameters
----------
filepath_or_buffer : str or buffer
    Path to GTF file (may be gzip compressed) or buffer object
usecols : list of str or None
    Restrict which columns are loaded. If None, load all columns.
    Common columns: seqname, start, end, strand, feature,
    gene_biotype, gene_id, gene_name
features : set of str or None
    Drop rows which aren't one of the features in the supplied set
    (e.g., {'gene', 'transcript', 'exon'})
chrom : str or None
    Filter by chromosome/seqname early for speed. If None, load all chromosomes.
    Can be chromosome number (e.g., "1", "23" for human X) or name (e.g., "X", "chr1").
species : str or None
    Species whose chromosome names and numbers are used; human by default.
    For X chromosome, can use "X", "chrX", or "23".
    For Y chromosome, can use "Y", "chrY", or "24".
    For MT chromosome, can use "MT", "chrMT", "M", "chrM", or "25".
expand_attribute_column : bool
    Expand the 'attribute' column into separate columns (default: True)
infer_biotype_column : bool
    Infer biotype from 'source' column if gene_biotype/transcript_biotype missing
Returns
-------
pandas.DataFrame
    DataFrame containing parsed GTF data
"""
    if isinstance(filepath_or_buffer, str) and not exists(filepath_or_buffer):
        raise InputError(f"GTF file not found: {filepath_or_buffer}")
    return _parse_gtf(_read_raw_gtf(filepath_or_buffer), usecols, features, chrom,
                      expand_attribute_column, infer_biotype_column, species)


def _read_raw_gtf(source):
    """The nine GTF columns as strings ('.' missing); None when the input has no records.

    Every column is read as a string so that invalid values can be handled while parsing.
    """
    import polars as pl

    try:
        df = pl.read_csv(
            source,
            separator="\t",
            has_header=False,
            comment_prefix="#",
            new_columns=REQUIRED_COLUMNS,
            null_values=".",  # Only '.' is null, 'X' is valid chromosome name
            try_parse_dates=False,
            infer_schema_length=0,  # Don't infer types, read everything as string
        )
    except pl.exceptions.NoDataError:  # only comments, or empty
        return None
    return df


def read_gtf_chunks(filepath, chunk_lines=100_000, **kwargs):
    """Parse a GTF in blocks of ``chunk_lines`` lines, yielding one pandas DataFrame per block.

    Takes the keyword arguments of :func:`read_gtf`. Peak memory follows the block size
    rather than the file size, so a whole-genome GTF can be converted on a small machine.
    Blocks with no rows left after filtering are skipped.
    """
    import io
    from itertools import islice

    from gwaslab_agent.io.formats.compress import open_text

    if not exists(filepath):
        raise InputError(f"GTF file not found: {filepath}")
    with open_text(filepath) as handle:
        while True:
            lines = list(islice(handle, chunk_lines))
            if not lines:
                return
            raw = _read_raw_gtf(io.BytesIO("".join(lines).encode("utf-8")))
            part = _parse_gtf(raw, kwargs.get("usecols"), kwargs.get("features"), kwargs.get("chrom"),
                              kwargs.get("expand_attribute_column", True),
                              kwargs.get("infer_biotype_column", False), kwargs.get("species"))
            if len(part):
                yield part


def _empty_table(usecols):
    return pd.DataFrame(columns=usecols if usecols is not None else REQUIRED_COLUMNS)


def _parse_gtf(df, usecols, features, chrom, expand_attribute_column, infer_biotype_column, species):
    """Typed, filtered pandas table from the raw string columns of :func:`_read_raw_gtf`."""
    import polars as pl

    if features is not None:
        features = set(features)

    # Determine which attribute columns we need to extract
    restrict_attribute_columns = None
    if usecols is not None:
        standard_cols = set(REQUIRED_COLUMNS) - {"attribute"}
        restrict_attribute_columns = [c for c in usecols if c not in standard_cols]
        if not restrict_attribute_columns:
            restrict_attribute_columns = None

    if df is None or len(df) == 0:
        return _empty_table(usecols)
    
    # Convert sex chromosomes to numeric in seqname column using ChromosomeMapper
    # Convert Polars DataFrame to pandas for ChromosomeMapper, then back
    species = species or "homo sapiens"
    df_pd_temp = df.select("seqname").to_pandas()
    mapper = ChromosomeMapper(species=species)
    mapper.detect_sumstats_format(df_pd_temp["seqname"])
    numeric = mapper.to_numeric(df_pd_temp["seqname"])
    # Contigs without a chromosome number (e.g. KI270728.1) keep their original label
    labels = numeric.astype("string").where(numeric.notna(), df_pd_temp["seqname"].astype("string"))
    df = df.with_columns(pl.Series("seqname", labels))
    
    # Early chromosome filtering for speed (before processing attributes)
    if chrom is not None:
        # Use ChromosomeMapper to normalize chromosome identifier
        # Convert to numeric format (which is what seqname column now contains)
        mapper = ChromosomeMapper(species=species)
        mapper.detect_sumstats_format(pd.Series([chrom]))
        chrom_numeric = mapper.to_numeric(chrom)
        chrom_numeric_str = str(chrom_numeric)
        
        # Also get string format for matching
        chrom_str = str(mapper.to_string(chrom_numeric))
        
        # seqname holds numbers after the conversion above; names cover unmapped contigs
        chrom_values = [chrom_numeric_str, chrom_str, str(chrom), f"chr{chrom_str}"]
        
        df = df.filter(pl.col("seqname").is_in(chrom_values))
        if len(df) == 0:
            return _empty_table(usecols)
    
    # Parse frame column ('.' and invalid values become missing)
    df = df.with_columns(
        pl.col("frame")
        .fill_null(".")
        .map_elements(_parse_frame, return_dtype=pl.Int8, skip_nulls=False)
        .alias("frame")
    )
    
    # Convert numeric columns, handling nulls and invalid values
    # Replace invalid values (like 'X') with null before casting
    df = df.with_columns([
        # Start: replace invalid values with null, then cast to int64
        pl.when(pl.col("start").is_in(["X", ".", ""]) | pl.col("start").is_null())
        .then(None)
        .otherwise(pl.col("start"))
        .cast(pl.Int64)
        .alias("start"),
        # End: replace invalid values with null, then cast to int64
        pl.when(pl.col("end").is_in(["X", ".", ""]) | pl.col("end").is_null())
        .then(None)
        .otherwise(pl.col("end"))
        .cast(pl.Int64)
        .alias("end"),
        # Score: replace invalid values with null, then cast to float32
        pl.when(pl.col("score").is_in(["X", ".", ""]) | pl.col("score").is_null())
        .then(None)
        .otherwise(pl.col("score"))
        .cast(pl.Float32)
        .alias("score"),
    ])
    
    # Early feature filtering
    if features is not None:
        df = df.filter(pl.col("feature").is_in(list(features)))
        if len(df) == 0:
            return _empty_table(usecols)
    
    # Expand attributes if needed
    if expand_attribute_column and "attribute" in df.columns:
        df = _expand_attributes(df, restrict_attribute_columns)

    # Infer biotype column if requested
    if infer_biotype_column:
        if "protein_coding" in df["source"].unique().to_list():
            if "gene_biotype" not in df.columns:
                df = df.with_columns(pl.col("source").alias("gene_biotype"))
            if "transcript_biotype" not in df.columns:
                df = df.with_columns(pl.col("source").alias("transcript_biotype"))
    
    # Select only requested columns
    if usecols is not None:
        available_cols = [c for c in usecols if c in df.columns]
        df = df.select(available_cols)
    
    # Convert to pandas for compatibility
    result = df.to_pandas()
    if "frame" in result.columns:
        result["frame"] = result["frame"].astype("Int8")  # '.' stays missing
    # Convert seqname from numeric ("23"/"24"/"25") to "X"/"Y"/"MT" so it matches gtf_chr_dict
    if len(result) > 0 and "seqname" in result.columns:
        seqname = result["seqname"].astype("string")
        numbered = seqname.str.fullmatch(r"\d+").fillna(False)
        if numbered.any():
            mapper = ChromosomeMapper(species=species)
            mapper.detect_sumstats_format(seqname[numbered].astype(int))
            seqname = seqname.copy()
            seqname[numbered] = mapper.to_string(seqname[numbered].astype(int)).astype("string")
        result["seqname"] = seqname
    return result


def read_gtf_file(gtf_path):
    return read_gtf(
        gtf_path,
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

def _derived_gtf_path(gtfpath, label):
    """``genes.gtf.gz`` or ``genes.gtf`` -> ``genes.<label>.gtf.gz`` next to the input."""
    gtfpath = str(gtfpath)
    lower = gtfpath.lower()
    for suffix in (".gtf.gz", ".gtf.bgz", ".gtf"):
        if lower.endswith(suffix):
            return f"{gtfpath[:-len(suffix)]}.{label}.gtf.gz"
    return f"{gtfpath}.{label}.gtf.gz"


def gtf_to_protein_coding(gtfpath, log=None):
    if log is None:
        log = Log()
    protein_coding_path = _derived_gtf_path(gtfpath, "protein_coding")
    if not path.isfile(protein_coding_path):
        log.write(
            " - Extracting protein_coding genes from {}".format(gtfpath),
        )
        gtf = read_gtf(
            gtfpath,
            usecols=["feature", "gene_biotype", "gene_id", "gene_name"],
        )
        gene_list = (
            gtf.loc[
                (gtf["feature"] == "gene") & (gtf["gene_biotype"] == "protein_coding"),
                "gene_id",
            ]
            .values
        )
        log.write(
            " - Loaded {} protein_coding genes.".format(len(gene_list)),
        )
        gtf_raw = read_delimited(gtfpath, sep="\t", header=None, comment="#", dtype="string")
        gtf_raw["_gene_id"] = gtf_raw[8].str.extract(r'gene_id "([\w\.-]+)"')
        gtf_raw = gtf_raw.loc[gtf_raw["_gene_id"].isin(gene_list), :]
        gtf_raw = gtf_raw.drop("_gene_id", axis=1)
        log.write(
            " - Extracted records are saved to : {} ".format(protein_coding_path),
        )
        gtf_raw.to_csv(
            protein_coding_path,
            header=None,
            index=None,
            sep="\t",
            compression=PANDAS_GZIP_COMPRESSION,
        )
    return protein_coding_path

def gtf_to_all_gene(gtfpath, log=None):
    if log is None:
        log = Log()
    all_gene_path = _derived_gtf_path(gtfpath, "all_genes")
    if not path.isfile(all_gene_path):
        log.write(" - Extracting genes from {}".format(gtfpath))
        gtf = read_gtf(
            gtfpath,
            usecols=["feature", "gene_biotype", "gene_id", "gene_name"],
        )
        gene_list = gtf.loc[gtf["feature"] == "gene", "gene_id"].values
        log.write(" - Loaded {} genes.".format(len(gene_list)))
        gtf_raw = read_delimited(gtfpath, sep="\t", header=None, comment="#", dtype="string")
        gtf_raw["_gene_id"] = gtf_raw[8].str.extract(r'gene_id "([\w\.-]+)"')
        gtf_raw = gtf_raw.loc[gtf_raw["_gene_id"].isin(gene_list), :]
        gtf_raw = gtf_raw.drop("_gene_id", axis=1)
        log.write(
            " - Extracted records are saved to : {} ".format(all_gene_path),
        )
        gtf_raw.to_csv(
            all_gene_path,
            header=None,
            index=None,
            sep="\t",
            compression=PANDAS_GZIP_COMPRESSION,
        )
    return all_gene_path
