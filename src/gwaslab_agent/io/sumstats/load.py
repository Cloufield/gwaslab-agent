"""L2 io: load a sumstats table into reserved columns (``_preformat``): format config, reading, renaming, post-processing (alleles, NEAF, STATUS, SNPID), dtype checks.

Reading files and headers: ``io/sumstats/read_table``; format configs and column mappings:
``io/sumstats/format_config``.
"""

import gc
import os
from collections import Counter

import pandas as pd
from gwaslab_agent.schema.chromosomes import non_human_refseq_accessions
from gwaslab_agent.schema.headers import order as header_order
from gwaslab_agent.schema.build import _process_build
from gwaslab_agent.schema.dtypes import check_datatype
from gwaslab_agent.schema.dtypes import quick_convert_datatype
from gwaslab_agent.schema.dtypes import check_dataframe_memory_usage
from gwaslab_agent.schema.status import FIELDS, build_value, from_legacy, is_status, new_status, write_status
from gwaslab_agent.schema.dtypes import categorical_safe_str
from gwaslab_agent.common.log import Log
from gwaslab_agent.io.formats.parquet import iter_parquet_frames, read_parquet_frame
from gwaslab_agent.io.sumstats.format_config import _apply_column_filters, _build_column_mappings, _load_format_config
from gwaslab_agent.io.sumstats.read_table import _check_path_and_header, _load_sumstats_data


#### Helper functions for _preformat #######################################################################

def _initialize_preformat_parameters(*, tab_fmt, readargs=None, kwreadargs=None, log=None,
                                     other=None, exclude=None, include=None):
    """Initialize and validate parameters for preformatting.
"""
    if readargs is None:
        readargs = dict()
    if kwreadargs is None:
        kwreadargs = dict()
    readargs = readargs | kwreadargs
    if tab_fmt == "csv":
        readargs.setdefault("sep", ",")
    
    if log is None:
        log = Log()
    
    if other is None:
        other = list()
    if exclude is None:
        exclude = list()
    if include is None:
        include = list()
    
    return readargs, log, other, exclude, include


def _check_unique_targets(usecols, rename_dictionary):
    """Raise when two input columns would be renamed to the same column."""
    sources = {}
    for col in sorted(usecols):
        sources.setdefault(rename_dictionary[col], []).append(col)
    clashes = {target: cols for target, cols in sources.items() if len(cols) > 1}
    if clashes:
        from gwaslab_agent.common.errors import InputError

        detail = "; ".join(f"{', '.join(cols)} -> {target}" for target, cols in clashes.items())
        raise InputError(f"several input columns map to the same column ({detail}); "
                         "map them with the column parameters (e.g. snpid=, rsid=) or drop one with exclude=")


def _warn_if_non_human_chromosomes(chromosomes, log):
    """Look for specific non-human labels while the input spellings are still available."""
    if chromosomes is None or pd.api.types.is_numeric_dtype(chromosomes.dtype):
        return
    labels = Counter()
    for value, count in chromosomes.value_counts(sort=False).items():
        if count and isinstance(value, str):
            label = value.strip().upper().removeprefix("CHR")
            if label in ("Z", "W") or label.startswith("NC_"):
                labels[label] += count

    evidence = []
    sex_chromosomes = [label for label in ("Z", "W") if labels[label]]
    sex_rows = sum(labels[label] for label in sex_chromosomes)
    if sex_rows >= 3:
        evidence.append(f"{sex_rows:,} rows on {'/'.join(sex_chromosomes)}")
    accessions = {label for label in labels if label.startswith("NC_")}
    if accessions:
        matches = accessions & non_human_refseq_accessions()
        if matches:
            evidence.append(f"non-human RefSeq accession {min(matches)}")
    if evidence:
        log.warning(f"Possible non-human coordinates ({', '.join(evidence)}).",
                    "Specify species= and build= before QC if the study uses a non-human reference.")


def _postprocess_sumstats(*, sumstats=None, fmt=None, study=None, vcf_usecols=None, usecols=None,
                         rename_dictionary=None, n=None, ncase=None, ncontrol=None, build=None, status=None, neaf=None, species="homo sapiens", log=None,
                         from_file=False):
    """Apply post-processing steps to loaded sumstats (``from_file``: warn about unmapped core columns).
"""
    # Handle VCF format
    if fmt == "vcf":
        sumstats = _parse_vcf_study(sumstats, study, vcf_usecols, log=log)
        usecols = sumstats.columns
    
    # Log column information
    usecols_set = list(dict.fromkeys(usecols))  # header order, duplicates removed
    converted_columns = [rename_dictionary[x] for x in usecols_set]
    log.write(" -Reading columns          :", ",".join(usecols_set))
    log.write(" -Renaming columns to      :", ",".join(converted_columns))
    log.write(" -Current Dataframe shape :", len(sumstats), " x ", len(sumstats.columns))
    _check_unique_targets(usecols_set, rename_dictionary)

    # Rename columns
    sumstats = sumstats.rename(columns=rename_dictionary)
    if species is None:
        _warn_if_non_human_chromosomes(sumstats.get("CHR"), log)
        species = "homo sapiens"
    
    # Add constant numeric values if provided
    if isinstance(n, int):
        sumstats["N"] = n
    if isinstance(ncase, int):
        sumstats["N_CASE"] = ncase
    if isinstance(ncontrol, int):
        sumstats["N_CONTROL"] = ncontrol
    
    # Process status
    sumstats = _process_status(sumstats=sumstats, build=build, status=status, log=log, species=species)
    
    # Process alleles
    sumstats = _process_allele(sumstats=sumstats, log=log, rename_dictionary=rename_dictionary)
    
    # Process NEAF to EAF
    if neaf is not None or ("NEAF" in sumstats.columns and "EAF" not in sumstats.columns):
        sumstats = _process_neaf(sumstats=sumstats, log=log)
    
    # Sort columns and convert datatypes
    sumstats = sumstats[header_order(sumstats.columns)]
    sumstats = quick_convert_datatype(sumstats, log=log)
    _warn_zero_p(sumstats, log)
    if from_file:
        _warn_missing_core_columns(sumstats.columns, log)
    
    # Create SNPID if missing
    sumstats = _ensure_snpid_column(sumstats=sumstats, log=log)
    
    # Final checks
    check_datatype(sumstats, log=log)
    gc.collect()
    check_dataframe_memory_usage(sumstats, log=log)
    
    return sumstats


def _warn_missing_core_columns(columns, log):
    """Warn when a P value, the position or the alleles of a file did not map to any column.

    A P value counts as present when it can be derived (MLOG10P, Z, CHISQ, T, or BETA with SE).
    """
    columns = set(columns)
    missing = []
    if not columns & {"P", "MLOG10P", "Z", "CHISQ", "T"} and not {"BETA", "SE"} <= columns:
        missing.append("a P value (P, MLOG10P, Z, CHISQ, or BETA with SE)")
    if "POS" not in columns:
        missing.append("POS")
    missing += [allele for allele in ("EA", "NEA") if allele not in columns]
    if missing:
        log.warning(f"No column maps to {', '.join(missing)}. If the file has them, name them "
                    "(e.g. pos=, p=, ea=, nea=) or check the separator.")


def _read_parquet_input(path, readargs, log):
    """Read a parquet path for ``_preformat``; ``nrows`` reads only the first row batches.

    Text read options (``sep``, ``comment``, ...) do not apply to parquet and raise ``InputError``.
"""
    from gwaslab_agent.common.errors import InputError

    if not isinstance(path, str):
        raise ValueError("Please input a path for parquet file.")
    options = dict(readargs)
    nrows = options.pop("nrows", None)
    if options:
        raise InputError(f"{', '.join(sorted(options))} cannot be used with parquet input {path} "
                         "(text read options); only nrows applies")
    log.write(" -Loading data from parquet file....")
    log.write(" -path: {}".format(path))
    if nrows is None:
        return read_parquet_frame(path)
    frames, total = [], 0
    for frame in iter_parquet_frames(path, batch_size=max(1, min(int(nrows), 65536))):
        frames.append(frame)
        total += len(frame)
        if total >= nrows:
            break
    if not frames:
        return read_parquet_frame(path).head(0)
    return pd.concat(frames, ignore_index=True).head(int(nrows))


def _require_mapped_columns(path, usecols, raw_cols, readargs):
    """Raise when no input column maps to a GWASLab column (often a wrong separator)."""
    from gwaslab_agent.common.errors import InputError

    if not any(col in set(raw_cols) for col in usecols):
        header = ", ".join(map(str, list(raw_cols)[:5])) + (", ..." if len(raw_cols) > 5 else "")
        raise InputError(f"No column of {path} maps to a GWASLab column (header read as: {header}). "
                         f"Make sure the separator is correct (sep={readargs.get('sep')!r}) and the columns "
                         "you specified are in the file.")


def _warn_zero_p(sumstats, log):
    """Warn about P = 0: float64 cannot hold P below ~2.2e-308 (e.g. 1e-400 is read as 0)."""
    if "P" not in sumstats.columns or not pd.api.types.is_numeric_dtype(sumstats["P"].dtype):
        return
    zeros = int((sumstats["P"] == 0).sum())
    if zeros:
        log.warning(f"{zeros} variants have P = 0: P values below ~2.2e-308 (e.g. 1e-400) underflow to 0 "
                    "when read as float64. Load MLOG10P (mlog10p=) or BETA/SE to keep their significance.")


def _ensure_snpid_column(*, sumstats=None, log=None):
    """Create SNPID column if both rsID and SNPID are absent.
"""
    sumstats_cols = sumstats.columns
    if "rsID" not in sumstats_cols and "SNPID" not in sumstats_cols:
        if "CHR" in sumstats_cols and "POS" in sumstats_cols:
            # Optimize string concatenation by converting once and using vectorized operations
            chr_str = sumstats["CHR"].astype("string")
            pos_str = sumstats["POS"].astype("string")
            if "EA" in sumstats_cols and "NEA" in sumstats_cols:
                sumstats["SNPID"] = (chr_str + ":" + pos_str + ":" + categorical_safe_str(sumstats["NEA"]) + ":" + categorical_safe_str(sumstats["EA"])).astype("string[pyarrow]")
            else:
                sumstats["SNPID"] = (chr_str + ":" + pos_str).astype("string[pyarrow]")
            log.write(" -No rsID/SNPID found; created SNPID from CHR:POS[:NEA:EA]")
        else:
            sumstats["SNPID"] = pd.Series([None] * len(sumstats), dtype="string[pyarrow]", index=sumstats.index)
            log.warning(" -No rsID/SNPID and missing CHR/POS; created empty SNPID")
    return sumstats


#20221030
def _check_input_exists(sumstats):
    """``InputError`` for a path that names no file (the reader also tries with and without ``.gz``)."""
    if not isinstance(sumstats, str) or "@" in os.path.basename(sumstats):
        return  # a DataFrame, or a per-chromosome pattern resolved by the reader (@ in the file name only)
    from glob import glob, has_magic
    from pathlib import Path

    from gwaslab_agent.common.errors import InputError

    if has_magic(sumstats):
        if not glob(sumstats):
            raise InputError(f"no input file matches {sumstats}")
        return
    alternative = sumstats[:-3] if sumstats.endswith(".gz") else sumstats + ".gz"
    if not Path(sumstats).exists() and not Path(alternative).exists():
        raise InputError(f"input file not found: {sumstats}")


def _preformat(sumstats,
          *,
          fmt=None,
          tab_fmt="tsv",
          snpid=None,
          rsid=None,
          chrom=None,
          pos=None,
          ea=None,
          nea=None,
          ref=None,
          alt=None,
          eaf=None,
          neaf=None,
          maf=None,
          n=None,
          beta=None,
          se=None,
          chisq=None,
          z=None,
          f=None,
          t=None,
          p=None,
          q=None,
          mlog10p=None,
          test=None,
          info=None,
          OR=None,
          OR_95L=None,
          OR_95U=None,
          beta_95L=None,
          beta_95U=None,
          HR=None,
          HR_95L=None,
          HR_95U=None,
          i2=None,
          snpr2=None,
          phet=None,
          dof=None,
          ncase=None,
          ncontrol=None,
          neff=None,
          direction=None,
          status=None,
          study=None,
          build=None,
          species="homo sapiens",
          other=None,
          exclude=None,
          include=None,
          chrom_pat=None,
          snpid_pat=None,
          log: Log,
          readargs=None,
          **kwreadargs):
    """Load and preformat summary statistics data into standardized GWASLab format.
    
    Workflow and Priority
    ---------------------
    The function follows a strict 9-step workflow where each step builds upon previous ones:
    
    **Phase 1: Configuration (Steps 1-3)**
    1. Initialize parameters - Set up basic data structures and validate inputs
    2. Handle parquet format - Special handling for parquet files (early exit)
    3. Load format configuration - Load predefined format mappings from formatbook if fmt specified
    
    **Phase 2: Mapping (Steps 4-7)**
    4. Check path and header - Discover available columns in input data
    5. Build column mappings - Map user-specified column names to GWASLab standard names
    6. Handle VCF format special case - VCF requires special column handling
    7. Apply include/exclude filters - Apply user-specified column inclusion/exclusion filters
    
    **Phase 3: Data (Steps 8-9)**
    8. Load data - Actually load data from file(s) or DataFrame
    9. Post-process data - Transform loaded data into final GWASLab format
    
    **Priority Order for Column Mappings:**
    1. Formatbook (fmt parameter) - Base mappings (Step 3)
    2. User-specified headers - Override/extend formatbook (Step 5)
    3. Include filter - Subset to specified columns (Step 7)
    4. Exclude filter - Remove excluded columns (Step 7)
    
    **Design Principles:**
    - Configuration before data: All setup happens before data loading
    - User overrides formatbook: User parameters take precedence over formatbook defaults
    - Transform after load: All data transformations happen after data is loaded
    - Early validation: Column existence and type validation happens during discovery phase

Parameters
----------
sumstats : str or pandas.DataFrame
    Input summary statistics, provided either as a file path or a DataFrame.
    When summary statistics are split by chromosome, a single path pattern
    may be supplied using the `@` symbol as a placeholder for the chromosome
    number. For example: "gwas/chr@.sumstats.gz" will load
    "gwas/chr1.sumstats.gz", "gwas/chr2.sumstats.gz", ... automatically.
fmt : str, optional
    Format name to get predefined mapping if provided. (e.g., 'gwaslab', 'vcf').
tab_fmt : str, default: 'tsv'
    Table format ('tsv', 'parquet').
snpid : str, optional
    Column name for SNP identifiers in the input data. Expected format is CHR:POS:NEA:EA (e.g., 1:123:A:G), although the delimiter may vary depending on the source.
rsid : str, optional
    Column name for rsID in the input data. Values should follow the standard "rs" prefix (e.g., rs12345).
chrom : str, optional
    Column name for chromosome in input data.
pos : str, optional
    Column name for position in input data.
ea : str, optional
    Column name for effect allele in input data. (assuming alternative allele)
nea : str, optional
    Column name for non-effect allele in input data. (assuming reference allele)
eaf : str, optional
    Column name for effect allele frequency in input data.
neaf : str, optional
    Column name for non-effect allele frequency in input data.
maf : str, optional
    Column name for minor allele frequency in input data.
n : str or int, optional
    Column name or constant value for sample size.
beta : str, optional
    Column name for beta in input data.
se : str, optional
    Column name for standard error in input data.
chisq : str, optional
    Column name for chi-square in input data.
z : str, optional
    Column name for z-score in input data.
f : str, optional
    Column name for F-statistic in input data.
t : str, optional
    Column name for T-statistic in input data.
p : str, optional
    Column name for p-value in input data.
q : str, optional
    Column name for Q-statistic in input data.
mlog10p : str, optional
    Column name for -log10(p) in input data.
test : str, optional
    Column name for test type in input data.
info : str, optional
    Column name for imputation info in input data.
OR : str, optional
    Column name for odds ratio in input data.
OR_95L : str, optional
    Column name for lower 95% CI of OR in input data.
OR_95U : str, optional
    Column name for upper 95% CI of OR in input data.
beta_95L : str, optional
    Column name for lower 95% CI of beta in input data.
beta_95U : str, optional
    Column name for upper 95% CI of beta in input data.
HR : str, optional
    Column name for hazard ratio in input data.
HR_95L : str, optional
    Column name for lower 95% CI of HR in input data.
HR_95U : str, optional
    Column name for upper 95% CI of HR in input data.
i2 : str, optional
    Column name for I2 statistic in input data.
snpr2 : str, optional
    Column name for SNP R2 in input data.
phet : str, optional
    Column name for p-heterogeneity in input data.
dof : str, optional
    Column name for degrees of freedom in input data.
ncase : str or int, optional
    Column name or constant value for case count.
ncontrol : str or int, optional
    Column name or constant value for control count.
neff : str or int, optional
    Column name or constant value for effective sample size.
direction : str, optional
    Column name for meta-analysis effect-direction strings, where each character
    ("+", "-", "0") represents the direction of effect for one cohort (e.g., "++-0+").
status : str, optional
    Column name for status in input data.
study : str, optional, default "Study_1"
    Column name for study ID in input data.
build : str, optional
    Genome build version (e.g., '19' and '38').
species : str, default "homo sapiens"
    Species name. None assumes human and warns on evidence of non-human chromosome labels.
other : list, optional
    Additional columns in the raw file to load.
chrom_pat : str, optional
    Regex matched from the start of the CHR column, e.g. 'chrX'; InputError without CHR.
snpid_pat : str, optional
    Regex matched from the start of the SNPID column, e.g. 'chrX:'; InputError without SNPID.
log : Log
    Logger for progress messages.
readargs : dict, optional
    Additional arguments for reading files using pd.read_csv() like `nrows`, `comment`.
    Example, {"nrows": 1000} means to load first 1000 rows.
Returns
-------
pandas.DataFrame
    Formatted summary statistics with standardized column names.
dict
    Updated readargs dictionary.

Raises
------
    ValueError
        If input is not a path or DataFrame, or if columns are missing.

    Less used parameters
    -------------------------
    exclude : list, optional
        Columns to exclude explicitly. Columns should be passed as GWASLab built-in HEADER keywords in uppercase like BETA, DIRECTION. Not original headers.
    include : list, optional
        Columns to include explicitly. Columns should be passed as GWASLab built-in HEADER keywords in uppercase like BETA, DIRECTION. Not original headers.
"""
    # Step 1: Initialize parameters
    readargs, log, other, exclude, include = _initialize_preformat_parameters(
        tab_fmt=tab_fmt, readargs=readargs, kwreadargs=kwreadargs, log=log, other=other, exclude=exclude, include=include
    )
    if fmt == "cojo" and tab_fmt == "tsv":
        readargs.setdefault("sep", r"\s+")
    _check_input_exists(sumstats)
    # Step 2: Handle parquet format (must be done before other processing)
    if tab_fmt == "parquet":
        sumstats, readargs = _read_parquet_input(sumstats, readargs, log), {}
    
    # Step 3: Load format configuration
    # Pass sumstats path for separator detection when fmt="auto"
    sumstats_path_for_detection = sumstats if isinstance(sumstats, str) else None
    meta_data, rename_dictionary, readargs, other = _load_format_config(
        fmt=fmt, readargs=readargs, other=other, log=log, sumstats_path=sumstats_path_for_detection
    )
    
    # Initialize data structures
    usecols = []
    dtype_dictionary = {}
    
    # Step 4: Check path and header, get available columns
    inpath, inpath_chr_list, inpath_chr_num_list, raw_cols, usecols, dtype_dictionary = _check_path_and_header(
        sumstats, fmt, meta_data, readargs, usecols, dtype_dictionary, rename_dictionary, log
    )
    
    # Step 5: Build column mappings from user parameters
    column_params = {
        'snpid': snpid, 'rsid': rsid, 'chrom': chrom, 'pos': pos, 'ea': ea, 'nea': nea,
        'ref': ref, 'alt': alt, 'eaf': eaf, 'neaf': neaf, 'maf': maf, 'n': n,
        'ncase': ncase, 'ncontrol': ncontrol, 'neff': neff, 'beta': beta,
        'beta_95L': beta_95L, 'beta_95U': beta_95U, 'se': se, 'chisq': chisq,
        'z': z, 'q': q, 'p': p, 't': t, 'f': f, 'mlog10p': mlog10p, 'test': test,
        'info': info, 'OR': OR, 'OR_95L': OR_95L, 'OR_95U': OR_95U, 'HR': HR,
        'HR_95L': HR_95L, 'HR_95U': HR_95U, 'i2': i2, 'snpr2': snpr2, 'phet': phet,
        'dof': dof, 'direction': direction, 'status': status, 'other': other
    }
    _build_column_mappings(
        column_params=column_params, rename_dictionary=rename_dictionary, 
        usecols=usecols, dtype_dictionary=dtype_dictionary, log=log
    )
    if isinstance(sumstats, str) and fmt != "vcf":
        _require_mapped_columns(sumstats, usecols, raw_cols, readargs)
    
    # Step 6: Handle VCF format special case
    # VCF FORMAT fields are row-dependent. Filter the decoded fields, keeping
    # the fixed columns and sample available for the decoder.
    vcf_usecols = None
    if fmt == "vcf":
        study, vcf_usecols = _select_vcf_study(
            raw_cols, study, rename_dictionary, include=include, exclude=exclude, log=log,
        )
        usecols = meta_data["format_fixed"] + [study]
    else:
        usecols = _apply_column_filters(
            include=include, exclude=exclude, usecols=usecols,
            rename_dictionary=rename_dictionary, log=log,
        )
    
    # Step 8: Load data
    sumstats = _load_sumstats_data(
        sumstats=sumstats, inpath=inpath, inpath_chr_list=inpath_chr_list, inpath_chr_num_list=inpath_chr_num_list,
        usecols=usecols, dtype_dictionary=dtype_dictionary, readargs=readargs, rename_dictionary=rename_dictionary,
        meta_data=meta_data, chrom_pat=chrom_pat, snpid_pat=snpid_pat, log=log
    )
    
    sumstats = _postprocess_sumstats(
        sumstats=sumstats, fmt=fmt, study=study, vcf_usecols=vcf_usecols, usecols=usecols,
        rename_dictionary=rename_dictionary, n=n, ncase=ncase, ncontrol=ncontrol, from_file=inpath is not None,
        build=build, status=status, neaf=neaf, species=species, log=log
    )
    
    return sumstats


def _select_vcf_study(raw_cols, study, rename_dictionary, *, include, exclude, log):
    studies = list(raw_cols[9:])
    if not studies:
        raise ValueError("GWAS-VCF requires at least one study column")
    study = studies[0] if study is None else study
    if study not in studies:
        raise ValueError(f"GWAS-VCF study {study!r} not found. Set study= to one of: {', '.join(studies)}")
    fields = _apply_column_filters(
        include=include, exclude=exclude, usecols=list(rename_dictionary),
        rename_dictionary=rename_dictionary, log=log,
    )
    return study, fields


def _parse_vcf_study(sumstats, study, vcf_usecols, log):
    log.write(" -Parsing GWAS-VCF study: ", study)
    selected = set(vcf_usecols)
    decoded = {}
    for layout, rows in sumstats.groupby("FORMAT", sort=False).groups.items():
        fields = layout.split(":")
        if not selected.intersection(fields):
            continue
        values = sumstats.loc[rows, study].astype("string").str.split(":", expand=True)
        if len(values.columns) > len(fields):
            raise ValueError(f"GWAS-VCF sample has more fields than FORMAT {layout!r}")
        for index, name in enumerate(fields):
            if name in selected:
                column = values[index] if index in values else pd.Series(pd.NA, index=rows, dtype="string")
                decoded.setdefault(name, []).append(column.replace(".", pd.NA))
    data = sumstats.drop(columns=["FORMAT", study])
    for name, parts in decoded.items():
        column = pd.concat(parts).reindex(data.index)
        # The file-level ID remains available on rows without a study-level ID.
        data[name] = column.fillna(data[name]) if name == "ID" else column
    return data[[name for name in vcf_usecols if name in data]]

def _process_neaf(sumstats,log):
    """EAF = 1 - NEAF; drop rows whose NEAF is nonnumeric or outside [0, 1], keep missing NEAF as missing EAF."""
    log.write(" -NEAF is specified...")
    pre_number=len(sumstats)
    log.write(" -Checking if 0<= NEAF <=1 ...")
    col = "NEAF" if "NEAF" in sumstats.columns else "EAF"  # neaf= is read into EAF
    raw = sumstats[col]
    neaf = pd.to_numeric(raw, errors="coerce")
    keep = raw.isna() | ((neaf >= 0) & (neaf <= 1))
    sumstats = sumstats.loc[keep, :].copy()
    sumstats["EAF"] = 1 - neaf[keep]
    if col == "NEAF":
        sumstats = sumstats.drop(columns=["NEAF"])
    log.write(" -Converted NEAF to EAF.")
    removed_count = pre_number - len(sumstats)
    log.write(" -Removed "+str(removed_count)+" variants with bad NEAF.", verbose=removed_count > 0)
    return sumstats

def _process_allele(sumstats,
                   log,
                   rename_dictionary):
    
    if "EA" in sumstats.columns:

        if "REF" in sumstats.columns and "ALT" in sumstats.columns:

            if "NEA" not in sumstats.columns:
                log.write(" NEA not available: assigning REF to NEA...") 
                sumstats["NEA"]=sumstats["REF"]    
            
            log.write(" -EA,REF and ALT columns are available: assigning NEA...") 
            ea_alt = sumstats["EA"]==sumstats["ALT"]
            
            log.write(" -For variants with EA == ALT : assigning REF to NEA ...") 
            sumstats.loc[ea_alt,"NEA"] = sumstats.loc[ea_alt,"REF"]
            
            ea_not_alt = sumstats["EA"]!=sumstats["ALT"]
            log.write(" -For variants with EA != ALT : assigning ALT to NEA ...") 
            sumstats.loc[ea_not_alt,"NEA"] = sumstats.loc[ea_not_alt,"ALT"]

            #sumstats = sumstats.drop(labels=["REF","ALT"],axis=1)
            sumstats["REF"]=sumstats["REF"].astype("category") 
            sumstats["ALT"]=sumstats["ALT"].astype("category") 
            
        sumstats["EA"]=sumstats["EA"].astype("category")     
    if "NEA" in sumstats.columns:
        sumstats["NEA"]=sumstats["NEA"].astype("category")  

    if "NEA" not in sumstats.columns and "EA" not in sumstats.columns:
        if "REF" in sumstats.columns and "ALT" in sumstats.columns:
            log.write(" -Converting REF and ALT to NEA and EA ...")
            sumstats["REF"]=sumstats["REF"].astype("category") 
            sumstats["ALT"]=sumstats["ALT"].astype("category") 
            sumstats["NEA"]=sumstats["REF"].astype("category") 
            sumstats["EA"]=sumstats["ALT"].astype("category") 
            sumstats = sumstats.drop(columns=["ALT","REF"])
    return sumstats

def _process_status(sumstats, build, status, log, species="homo sapiens"):
    """Keep the input STATUS column (``status=`` or a format that maps one), or create one.

    Kept v4 7-digit codes are converted to v5 codes (allele types refined from EA/NEA); values
    that are neither are replaced by a fresh code. A known ``build`` fills the rows whose build
    is unchecked or unknown.
    """
    build = _process_build(build, log, species=species)
    if "STATUS" not in sumstats.columns:
        log.write(" -Initiating a status column: STATUS ...")
        sumstats["STATUS"] = new_status(sumstats.index).array
    else:
        log.write(" -Keeping the STATUS column from the input ...")
        column = sumstats["STATUS"]
        if not pd.api.types.is_numeric_dtype(column.dtype):  # nullable ints: v5 codes do not fit a float
            column = pd.to_numeric(categorical_safe_str(column), errors="coerce", dtype_backend="numpy_nullable")
        if pd.api.types.is_float_dtype(column.dtype):
            column = column.astype("Float64")
            column = column.where((column == column.round()) & (column.abs() < 2 ** 53), pd.NA)
        column = column.astype("Int64")
        legacy = ((column >= 10 ** 6) & (column < 10 ** 7)).fillna(False)
        bad = ~legacy & ~(column >= 1 << FIELDS["version"].shift).fillna(False)
        if bad.any():
            log.warning(f"{int(bad.sum())} STATUS values are not STATUS codes; they are reset to unchecked.")
            column = column.mask(bad, int(new_status(1)[0]))
        alleles = {k: sumstats[c] for k, c in (("ea", "EA"), ("nea", "NEA")) if c in sumstats.columns}
        sumstats["STATUS"] = from_legacy(column, log=log, **alleles).set_axis(sumstats.index).array
    if build_value(build):
        write_status(sumstats, is_status(sumstats["STATUS"], build=["unchecked", "unknown"]),
                     build=build_value(build))
    return sumstats
