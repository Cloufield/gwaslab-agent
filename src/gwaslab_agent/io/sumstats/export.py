import pandas as pd
from gwaslab_agent.io.formats.compress import open_text
from gwaslab_agent.io.formats.tabular import write_delimited
import numpy as np
import yaml
import hashlib
import copy
import os
"""
Convert summary statistics to specified output format with various processing options.
"""

from datetime import datetime
from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.schema.status.boundary import frame_for_output
from gwaslab_agent.common.version import gwaslab_info
from gwaslab_agent.schema.dtypes import categorical_safe_str
from gwaslab_agent.schema.ssf import SSF_EFFECT_FIELDS, SSF_PVALUE_FIELDS, SSF_VARIANT_ID_PATTERN, ssf_field_order

from gwaslab_agent.io.sumstats.format_config import _print_format_info
from gwaslab_agent.io.formats.compress import PANDAS_GZIP_COMPRESSION

from gwaslab_agent.io.formatbook import get_format_inverse_for_export
from gwaslab_agent.schema.chromosomes import get_number_to_chr
from gwaslab_agent.io.formatbook import get_formats_list
from gwaslab_agent.schema.chromosomes import Chromosomes

from gwaslab_agent.algorithm.core.conversions import mantissa_exponent_to_p_format_str
from gwaslab_agent.algorithm.core.conversions import mlog10p_to_p_format_str
from gwaslab_agent.algorithm.core.conversions import p_to_mlog10p

_FLOAT_DTYPES = frozenset({"Float32", "Float64", "float64", "float32", "float16", "float"})

# Output formats: vcf, vep, bed, annovar and the formatbook tables (ldsc, plink, plink2, saige, regenie, ...)
def _to_format(sumstats: pd.DataFrame,
              *,
              path="./sumstats",
              fmt="gwaslab",   
              tab_fmt="tsv",
              cols=None,
              name_prefix="",
              build=None, 
              n=None,
              no_status=False,
              legacy_status=False,
              output_log=True,
              float_formats=None,
              xymt_number=False,
              xymt=None,
              chr_prefix="",
              meta=None,
              ssfmeta=False,
              md5sum=False,
              gzip=True,
              bgzip=False,
              tabix=False,
              tabix_indexargs=None,
              to_csvargs=None,
              to_tabular_kwargs=None,
              validate=False,
              chromosomes: Chromosomes | None = None,
              log: Log):
    """Convert summary statistics to a tool-specific output format.

    Supports VCF, VEP, BED, tabular (TSV/CSV/Parquet), and other presets
    registered in the formatbook.

Parameters
----------
sumstats : pandas.DataFrame
    Input summary statistics.
path : str, default "./sumstats"
    Output file path prefix.
fmt : str, default "gwaslab"
    Output format preset. See ``get_formats_list()`` for available names.
tab_fmt : str, default "tsv"
    Tabular format when ``fmt`` is not ``vcf``, ``bed``, or ``annovar``
    (``tsv``, ``csv``, or ``parquet``).
cols : list, optional
    Extra columns to include in tabular output.
build : str, optional
    Genome build label written to metadata.
n : float, optional
    Sample size value added as **N** when missing.
no_status : bool, default False
    Omit the **STATUS** column from output.
legacy_status : bool, default False
    Write **STATUS** as v4 7-digit codes instead of v5 codes (``schema.status``).
output_log : bool, default True
    Write a companion ``.log`` file.
float_formats : dict, optional
    Per-column float format strings for tabular export.
xymt_number : bool, default False
    Encode sex chromosomes and MT as numeric codes.
xymt : list, default ["X", "Y", "MT"]
    Sex/MT chromosome labels when ``xymt_number`` is False.
chr_prefix : str, default ""
    Prefix prepended to chromosome names.
meta : dict, optional
    Metadata merged into SSF-style sidecar files.
ssfmeta : bool, default False
    Emit GWAS-SSF metadata JSON alongside the sumstats file.
md5sum : bool, default False
    Write an MD5 checksum file. Hashes the **compressed** output file on disk
    (``.tsv.gz`` / ``.csv.gz``), not decompressed TSV content. The digest
    identifies the gwaslab-produced artifact; it will not match ``md5sum`` on
    the same TSV compressed manually with the ``gzip`` command, because Python
    and GNU gzip write different gzip headers even at the same level.
gzip : bool, default True
    Gzip-compress tabular output (``.tsv.gz`` / ``.csv.gz``). Uses gzip
    **compression level 6** (same default as the ``gzip`` command), not
    pandas' inferred level 9. Decompressed content matches the same plain file
    compressed with ``gzip -6``; compressed file size is equivalent within ~1%.
    Override via ``to_csvargs={"compression": {"method": "gzip",
    "compresslevel": N}}``.
bgzip : bool, default False
    BGzip-compress output (requires ``tabix`` indexing).
tabix : bool, default False
    Build a Tabix index for compressed output.
tabix_indexargs : dict, default {}
    Extra arguments passed to the Tabix indexer.
to_csvargs : dict, optional
    Extra ``DataFrame.to_csv`` keyword arguments.
to_tabular_kwargs : dict, optional
    Extra tabular writer keyword arguments.
chromosomes : Chromosomes, optional
    Species chromosome set used for the default ``xymt`` labels; human when omitted.
log : gwaslab_agent.Log
    Logging object.

Returns
-------
str
    Path of the main output file written to disk.
"""
    chromosomes_obj = chromosomes
    if to_csvargs is None:
        to_csvargs=dict()
    if tabix_indexargs is None:
        tabix_indexargs=dict()
    if to_tabular_kwargs is None:
        to_tabular_kwargs=dict()
    if  float_formats is None:
        float_formats=dict()
    if cols is None:
        cols=[]
    if xymt is None:
        xymt = default_xymt(chromosomes_obj)
    non_gzip_tab_fmt = ["parquet"]
    non_md5sum_tab_fmt = ["parquet"]

    # A copy keeps the records written so far for the companion .log file; deepcopy
    # resets the mute state (Log.__getstate__), so carry over whether info is shown.
    onetime_log = copy.deepcopy(log)
    onetime_log.verbose = log.shows_info
    onetime_log.sink = log.sink

    formatlist= get_formats_list() + ["vep","bed","annovar","vcf"]
    if fmt in formatlist:
        onetime_log.write(" -Converting the output sumstats in: ",fmt, " format")
    else:
        raise UsageError(f"unknown output format {fmt!r}; see `gwaslab-agent list formats`", hint_command="gwaslab-agent list formats")
    suffix = name_prefix + fmt
    output = _sort_for_tabix(sumstats, onetime_log) if tabix else sumstats.copy(deep=False)

    # add a n column
    if n is not None:
        output["N"] = n

    output = _derive_mlog10p_for_export(output, fmt, onetime_log)

    #formatting float statistics
    if tab_fmt!="parquet":
        output = _format_float_statistics(output, fmt, float_formats, onetime_log)

    ##########################################################################################################          
    # output, mapping column names
    
    if fmt in get_formats_list() + ["vep","bed","annovar","vcf"]:
        output_file = tofmt(output,
              path=path,
              fmt=fmt,
              tab_fmt=tab_fmt,
              cols=cols,
              suffix=suffix,
              build=build,
              no_status=no_status,
              legacy_status=legacy_status,
                log=onetime_log,
                to_csvargs=to_csvargs,
                chr_prefix=chr_prefix,
                meta=meta,
                ssfmeta=ssfmeta,
                gzip=gzip,
                bgzip=bgzip,
                non_gzip_tab_fmt=non_gzip_tab_fmt,
                non_md5sum_tab_fmt=non_md5sum_tab_fmt,
                tabix=tabix,
                tabix_indexargs=tabix_indexargs,
                to_tabular_kwargs=to_tabular_kwargs,
                md5sum=md5sum,
                xymt_number=xymt_number,
                xymt=xymt)
    
    if output_log is True:
        log_path = path + "."+ suffix + ".log"
        onetime_log.write(" -Saving log file to: {}".format(log_path))
        try:
            onetime_log.save(log_path, verbose=False)
        except OSError:
            pass

    return output_file


def default_xymt(chromosomes=None):
    """X, Y and MT labels of a species chromosome set; human labels when it is omitted."""
    if chromosomes is None:
        return ["X", "Y", "MT"]
    labels = list(chromosomes.sex_chromosomes[:2])
    if chromosomes.mitochondrial:
        labels.append(chromosomes.mitochondrial)
    return labels or ["X", "Y", "MT"]


def _format_float_statistics(output, fmt, float_formats, onetime_log):
    """Format float statistics as strings for text export."""
    onetime_log.write(" -Formatting statistics ...")
    formats = dict.fromkeys(["EAF", "MAF"], '{:.4g}')
    formats.update(dict.fromkeys(["BETA", "SE", "BETA_95U", "BETA_95L", "Z", "CHISQ", "F", "OR", "OR_95U",
                                  "OR_95L", "HR", "HR_95U", "HR_95L", "INFO"], '{:.4f}'))
    formats.update({"P": '{:.4e}', "P_MANTISSA": '{:.6g}', "P_EXPONENT": '{:.0f}', "MLOG10P": '{:.4f}',
                    "DAF": '{:.4f}'})
    
    # Default fixed-point columns switch to scientific notation for nonzero values
    # that four decimals would round to zero; user float_formats are applied as given.
    small_safe = {col for col, f in formats.items() if f == '{:.4f}'} - set(float_formats)

    for col, f in float_formats.items():
        if col in output.columns:
            formats[col]=f

    for col, f in formats.items():
        if col in output.columns:
            values = output[col]
            if str(values.dtype) in _FLOAT_DTYPES:
                if col == "P" and (
                    "MLOG10P" in output.columns
                    or {"P_MANTISSA", "P_EXPONENT"}.issubset(output.columns)
                ):
                    formatted = _format_p_column(output, f, onetime_log)
                elif col in small_safe:
                    formatted = _format_fixed_small_safe(values, f)
                else:
                    formatted = values.map(f.format)
                # SSF and GWAS-VCF write their own missing-value marks, not "nan".
                output[col] = formatted.where(values.notna()) if fmt in ("ssf", "vcf") else formatted
    
    onetime_log.write(" -Float statistics formats:")  
    keys=[]
    values=[]
    for key,value in formats.items():
        if key in output.columns: 
            keys.append(key)
            values.append(value)
    
    onetime_log.write("  - Columns       :",keys) 
    onetime_log.write("  - Output formats:",values) 
    return output


def _format_fixed_small_safe(values, fmt, small_fmt="{:.4e}", threshold=5e-5):
    """Format with ``fmt`` but use ``small_fmt`` for nonzero values below ``threshold``.

    ``'{:.4f}'`` writes ``0.0000`` for any absolute value below 5e-5, which turns a
    small but nonzero BETA or SE into an exact zero in the output file.
    """
    formatted = values.map(fmt.format)
    numeric = pd.to_numeric(values, errors="coerce").astype("float64")
    small = (numeric.abs() < threshold) & (numeric != 0)
    if small.any():
        formatted = formatted.astype(object)
        formatted[small] = numeric[small].map(small_fmt.format)
    return formatted


def _derive_mlog10p_for_export(output, fmt, log):
    """Add MLOG10P from P when the target format stores only -log10(P).

    GWAS-VCF (``LP``), REGENIE (``LOG10P``) and similar formats have no P column.
    Without this step, sumstats that carry only P would be written without any
    significance value. P outside (0, 1] gives a missing MLOG10P because a P that
    underflowed to 0 cannot be converted.
    """
    if "MLOG10P" in output.columns or "P" not in output.columns:
        return output
    if fmt not in get_formats_list() + ["vcf"]:
        return output
    _, rename_dictionary, coalesce_groups = get_format_inverse_for_export(fmt)
    exported = set(rename_dictionary)
    for group in coalesce_groups or []:
        exported.update(group["canon_order"])
    if "MLOG10P" not in exported or "P" in exported:
        return output

    p = pd.to_numeric(output["P"], errors="coerce").to_numpy(dtype="float64", na_value=np.nan)
    valid = (p > 0) & (p <= 1)
    mlog10p = np.full(p.shape, np.nan)
    mlog10p[valid] = p_to_mlog10p(p[valid]) + 0.0  # + 0.0 turns -log10(1) = -0.0 into 0.0
    output = output.assign(MLOG10P=mlog10p)
    log.write(f" -Derived MLOG10P from P because {fmt} stores -log10(P) only")
    n_missing = int((~valid & ~np.isnan(p)).sum())
    if n_missing:
        log.warning(f"  - MLOG10P set to missing for {n_missing} variant(s) with P outside (0, 1]")
    return output


def _recover_underflowed_p_string(row, fmt, has_mlog10p, has_decomp):
    """Return scientific-notation P when P==0 but MLOG10P or P_MANTISSA/P_EXPONENT is available."""
    p = row["P"]
    if p != 0 or pd.isna(p):
        return None

    if has_mlog10p:
        mlog10p = row["MLOG10P"]
        if pd.notna(mlog10p) and np.isfinite(mlog10p) and mlog10p > 0:
            return mlog10p_to_p_format_str(float(mlog10p), fmt)
        return None

    if has_decomp:
        mantissa, exponent = row["P_MANTISSA"], row["P_EXPONENT"]
        if pd.notna(mantissa) and pd.notna(exponent):
            return mantissa_exponent_to_p_format_str(float(mantissa), float(exponent), fmt)

    return None


def _format_p_column(output, fmt, log):
    """Format P for tabular export, recovering underflowed zeros from MLOG10P."""
    p = output["P"]
    formatted = p.map(fmt.format).astype(object)

    zero_mask = (p == 0) & p.notna()
    if not zero_mask.any():
        return formatted

    has_mlog10p = "MLOG10P" in output.columns
    has_decomp = {"P_MANTISSA", "P_EXPONENT"}.issubset(output.columns)
    recovered = output.loc[zero_mask].apply(
        _recover_underflowed_p_string,
        axis=1,
        fmt=fmt,
        has_mlog10p=has_mlog10p,
        has_decomp=has_decomp,
    )
    n = recovered.notna().sum()
    if n:
        recovered = recovered.dropna()
        formatted.loc[recovered.index] = recovered
        log.write(
            "  - Recovered P string for {} variant(s) where P underflowed to 0".format(n),
        )

    return formatted


###################################################################################################################################################
def _format_output_chromosomes(sumstats, meta, xymt, xymt_number, chr_prefix):
    if "CHR" not in sumstats.columns:
        return
    if xymt_number is False and pd.api.types.is_integer_dtype(sumstats["CHR"]):
        species = meta.get("gwaslab", {}).get("species") if isinstance(meta, dict) else None
        labels = get_number_to_chr(xymt=xymt, prefix=chr_prefix, species=species)
        sumstats["CHR"] = sumstats["CHR"].map(labels)
    elif len(chr_prefix) > 0:
        sumstats["CHR"] = chr_prefix + sumstats["CHR"].astype("string")


def tofmt(sumstats,
          *,
          meta,
          path=None,
          suffix=None,
          fmt=None,
          tab_fmt="csv",
          cols=None,
          xymt_number=False,
          xymt=None,
          build=None,
          chr_prefix="",
          ssfmeta=False,
          md5sum=False,
          bgzip=False,
          gzip=True,
          non_gzip_tab_fmt=None,
          non_md5sum_tab_fmt=None,
          tabix=False,
          tabix_indexargs=None,
          no_status=False,
          legacy_status=False,
          log: Log,
          to_csvargs=None,
          to_tabular_kwargs=None):
    cols = [] if cols is None else cols
    xymt = ["X", "Y", "MT"] if xymt is None else xymt

    if fmt in ["ssf"]: 
        xymt_number=True
        if "SNPID" in sumstats.columns:
            log.write(' -Replacing SNPID separator from ":" to "_"...')
            sumstats["SNPID"] = sumstats["SNPID"].str.replace(":","_")
        _prepare_ssf_alleles(sumstats)
    log.write(" -Start outputting sumstats in "+fmt+" format...")
    
    _format_output_chromosomes(sumstats, meta, xymt, xymt_number, chr_prefix)

    ####################################################################################################################
    if fmt=="bed":
        # bed-like format, 0-based, 
        # first 3 columns : chromosome, start, end
        # https://genome.ucsc.edu/FAQ/FAQformat.html#format1
        is_snp,is_insert,is_delete = _check_indel(sumstats,log)
        log.write(" -formatting to 0-based bed-like file...")
        log.write(" -format description: {}".format("https://genome.ucsc.edu/FAQ/FAQformat.html#format1"))
        
        sumstats = _adjust_position(sumstats, fmt, is_snp, is_insert, is_delete, log )

        ouput_cols=["CHR","START","END","NEA/EA","STRAND","SNPID"] + cols

        _output_bed_like(sumstats,  path, "bed", suffix, ouput_cols,to_csvargs,bgzip, tabix, tabix_indexargs, md5sum, log)
    ####################################################################################################################   
    elif fmt=="vep":
        # bed-like format, 1-based
        # first 6 columns : chromosome, start, end, allele, strand, identifier
        # https://asia.ensembl.org/info/docs/tools/vep/vep_formats.html
        
        is_snp,is_insert,is_delete = _check_indel(sumstats,log)
            
        log.write(" -formatting to 1-based bed-like file (for vep)...")
        log.write(" -format description: {}".format("http://asia.ensembl.org/info/docs/tools/vep/vep_formats.html"))
        sumstats = _adjust_position(sumstats, fmt, is_snp, is_insert, is_delete , log)
        
        ouput_cols=["CHR","START","END","NEA/EA","STRAND","SNPID"]+ cols

        _output_bed_like(sumstats,  path,"vep", suffix, ouput_cols,to_csvargs,bgzip, tabix, tabix_indexargs, md5sum, log)

    ####################################################################################################################
    elif fmt=="annovar":
        # bed-like format, 1-based, 
        # first 3 columns : Chromosome ("chr" prefix is optional), Start, End, Reference Allelel, Alternative Allele
        # https://annovar.openbioinformatics.org/en/latest/user-guide/input/
        is_snp,is_insert,is_delete = _check_indel(sumstats,log)

        log.write(" -formatting to 1-based bed-like file...")
        log.write(" -format description: {}".format("https://annovar.openbioinformatics.org/en/latest/user-guide/input/"))
        
        sumstats = _adjust_position(sumstats, fmt, is_snp, is_insert, is_delete, log )

        ouput_cols=["CHR","START","END","NEA_out","EA_out","SNPID"]+ cols
        
        _output_bed_like(sumstats, path, fmt, suffix, ouput_cols,to_csvargs,bgzip, tabix, tabix_indexargs, md5sum, log)
    
    ####################################################################################################################       
    elif fmt=="vcf":
        # GWAS-VCF
        log.write(" -"+fmt+" format will be loaded...")
        meta_data, rename_dictionary, coalesce_groups = get_format_inverse_for_export(fmt)
        _print_format_info(fmt=fmt, meta_data=meta_data,rename_dictionary=rename_dictionary,log=log, output=True, skip_meta_records=["format_fixed_header","format_contig_19","format_contig_38"])
        
        if coalesce_groups:
            sumstats = _apply_inverse_coalesce_for_export(sumstats, coalesce_groups)
        coalesce_raws = {g["raw"] for g in coalesce_groups}

        # Fixed VCF ID column: use rsID or SNPID only, never both (prefer rsID),
        # unless formatbook coalesce already produced ``ID``.
        rename_dictionary = {k: v for k, v in rename_dictionary.items() if v != "ID"}
        if "ID" not in sumstats.columns:
            if "rsID" in sumstats.columns:
                rename_dictionary["rsID"] = "ID"
            elif "SNPID" in sumstats.columns:
                rename_dictionary["SNPID"] = "ID"
        
        # get the columns to output
        ouput_cols=[]
        for i in sumstats.columns:
            if i in rename_dictionary.keys() or i in coalesce_raws:
                ouput_cols.append(i)  
        ouput_cols = ouput_cols +["STATUS"]+ cols
        sumstats = sumstats[ouput_cols]
        sumstats = sumstats.rename(columns=rename_dictionary) 
        
        # replace : with _
        sumstats["ID"] = sumstats["ID"].str.replace(":","_")
        
        sumstats, output_format = _vcf_info_and_format(sumstats, meta_data)
        format_cols = [c for c in output_format if c not in ("#CHROM", "POS", "ID", "REF", "ALT", "INFO")]

        # determine path
        path = path + "."+suffix
        
        
        vcf_header =  _process_vcf_header(sumstats, meta, meta_data, build, log)

        log.write(" -Writing sumstats to: {}...".format(path))
        try:
            fast_to_vcf(sumstats, path, vcf_header, output_format, meta_data, meta)
        except (TypeError, ValueError, KeyError):
            log.write(f"Error in using fast_to_vcf. Falling back to original implementation.")
            # output header
            with open_text(path, "wt", compression=None) as file:
                file.write(vcf_header)
            
            with open_text(path, "at", compression=None) as file:
                log.write(" -Output columns:"," ".join(meta_data["format_fixed"]+[meta["gwaslab"]["study_name"]]))
                file.write("\t".join(meta_data["format_fixed"]+[meta["gwaslab"]["study_name"]])+"\n")
                log.write(" -Outputing data...")
                QUAL="."
                FILTER="PASS"
                for index,row in sumstats.iterrows():
                    CHROM=str(row["#CHROM"])
                    POS=str(row["POS"])
                    ID=str(row["ID"])
                    REF=str(row["REF"])
                    ALT=str(row["ALT"])
                    INFO=str(row["INFO"])
                    FORMAT=":".join(format_cols)
                    DATA=":".join(row[format_cols].astype("string"))
                    file.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO, FORMAT, DATA))
        _bgzip_tabix_md5sum(path, fmt, bgzip, md5sum, tabix, tabix_indexargs, log)
    
    ####################################################################################################################
    elif fmt in get_formats_list() :      
        # tabular 
        log.write(" -"+fmt+" format will be loaded...")
        meta_data, rename_dictionary, coalesce_groups = get_format_inverse_for_export(fmt)
        if fmt == "ssf":
            rename_dictionary.setdefault("Z", "z-score")
        _print_format_info(fmt=fmt, meta_data=meta_data,rename_dictionary=rename_dictionary,log=log, output=True)
        
        # determine if gzip or not / create path for output
        if gzip ==True and tab_fmt not in non_gzip_tab_fmt:
            path = path + "."+suffix+".{}.gz".format(tab_fmt)
        else:
            path = path + "."+suffix+".{}".format(tab_fmt)

        yaml_path = path + "-meta.yaml"  # GWAS-SSF: <data file name>-meta.yaml
        log.write(" -Output path:",path) 

        if not no_status:
            sumstats = frame_for_output(sumstats, legacy_status=legacy_status, log=log)
        source = sumstats
        sumstats,to_csvargs = _configure_output_cols_and_kwargs(
            sumstats, rename_dictionary, cols, no_status, path, meta_data, to_csvargs, log, coalesce_groups=coalesce_groups,
            fmt=fmt,
        )
        
        log.write(" -Writing sumstats to: {}...".format(path))
        
        _write_tabular(sumstats,rename_dictionary, path, tab_fmt, to_csvargs, to_tabular_kwargs, log, gzip)
        
        if tab_fmt not in non_md5sum_tab_fmt:
            if md5sum == True: 
                # write a md5sum file
                md5_value = md5sum_file(path,log)
            else:
                # calculate md5sum without saveing a file
                md5_value = calculate_md5sum_file(path)
        else:
            md5_value = "NA"

        ## update ssf-style meta data and export to yaml file (statistics from GWASLab column names)
        _configure_ssf_meta(source, fmt, ssfmeta, meta, meta_data, path, md5_value, yaml_path, log)
        
        return path  
    
####################################################################################################################
def _write_tabular(sumstats,rename_dictionary, path, tab_fmt, to_csvargs, to_tabular_kwargs, log, gzip):
    if tab_fmt=="tsv" or tab_fmt=="csv":
        # Match CLI `gzip` default (level 6); pandas .gz infer uses Python level 9.
        if gzip and "compression" not in to_csvargs:
            to_csvargs["compression"] = PANDAS_GZIP_COMPRESSION
        # "@" in a file name (one file per chromosome) is split in io.sumstats.write_mapped_sumstats.
        write_delimited(sumstats, path, index=False, **to_csvargs)

    elif tab_fmt=="parquet":
        # When partition_cols is provided, PyArrow expects a directory path, not a file path
        if to_tabular_kwargs and "partition_cols" in to_tabular_kwargs and to_tabular_kwargs["partition_cols"]:
            # Convert file path to directory path by removing .parquet extension
            if path.endswith(".parquet"):
                path = path[:-8]  # Remove ".parquet" extension
            # Create directory if it doesn't exist
            os.makedirs(path, exist_ok=True)
            log.write("  -Partitioned parquet will be written to directory: {}".format(path))
        sumstats.to_parquet(path, index=None, **to_tabular_kwargs)


def _vcf_info_and_format(sumstats, meta_data):
    """Build INFO and the per-study FORMAT fields, writing missing values as ``.``.

    GWAS-VCF stores the study allele frequency as the FORMAT field ``AF`` (the reader maps it
    back to EAF); it is also kept in INFO as before.
    """
    if "AF" in sumstats.columns:
        sumstats["INFO"] = ("AF=" + sumstats["AF"].astype("string")).fillna(".")
    else:
        sumstats["INFO"] = "."
    fields = list(meta_data["format_format"]) + ["AF"]
    output_format = [name for name in sumstats.columns if name in fields]
    for name in output_format:
        if name != "ID":
            sumstats[name] = sumstats[name].astype("string").fillna(".")
    return sumstats, output_format


def fast_to_vcf(dataframe, path, vcf_header, output_format, meta_data, meta):
    # Fixed columns + FORMAT fields; omit duplicates (e.g. ID appears in both fixed and format_format)
    fixed_cols = ["#CHROM", "POS", "ID", "REF", "ALT", "INFO"]
    seen = set(fixed_cols)
    format_cols = [c for c in output_format if c not in seen]
    df_numpy = dataframe[fixed_cols + format_cols].to_numpy()

    sep = '\t'
    QUAL = "."
    FILTER = "PASS"
    FORMAT = ":".join(format_cols)
    format_format = ':'.join(['%s'] * len(format_cols))

    single_row_format = f'%s %s %s %s %s {QUAL} {FILTER} %s {FORMAT} {format_format}'

    out_string = vcf_header
    out_string += sep.join(meta_data["format_fixed"]+[meta["gwaslab"]["study_name"]]) + "\n"
    fmt = sep.join(single_row_format.split(' ')) # build formatting for one single row
    fmt = '\n'.join([fmt]*dataframe.shape[0]) # add newline and replicate the formatting for all rows
    out_string += fmt % tuple(df_numpy.ravel()) # flatten the array and then apply formatting
    out_string += '\n'

    with open_text(path, "wt", compression=None) as f:
        f.write(out_string)

def _apply_inverse_coalesce_for_export(sumstats, coalesce_groups):
    """Merge GWASLab canonical columns that share one on-disk header (``format_dict`` +
    ``format_dict_2``). Uses primary-first ``combine_first``, per formatbook reverse policy.
"""
    if not coalesce_groups:
        return sumstats
    for g in coalesce_groups:
        raw = g["raw"]
        order = g.get("canon_order") or []
        present = [c for c in order if c in sumstats.columns]
        if not present:
            continue
        s = sumstats[present[0]]
        for c in present[1:]:
            s = s.combine_first(sumstats[c])
        sumstats = sumstats.drop(columns=present)
        sumstats[raw] = s
    return sumstats


####################################################################################################################
def _configure_output_cols_and_kwargs(
    sumstats,
    rename_dictionary,
    cols,
    no_status,
    path,
    meta_data,
    to_csvargs,
    log,
    coalesce_groups=None,
    *,
    fmt,
):
    if coalesce_groups is None:
        coalesce_groups = []
    coalesce_canon = set()
    for g in coalesce_groups:
        coalesce_canon.update(g.get("canon_order") or [])
    # grab format cols that exist in sumstats (including canon columns merged by coalesce)
    ouput_cols = []
    for i in sumstats.columns:
        if i in rename_dictionary.keys() or i in coalesce_canon:
            ouput_cols.append(i)
    
    # + additional cols and remove duplicated
    ouput_cols_final = []
    for i in ouput_cols + cols:
        if i not in ouput_cols_final:
            ouput_cols_final.append(i)
    
    # remove STATUS
    try:
        if no_status == True:
            ouput_cols_final.remove("STATUS")
    except ValueError:
        pass
    
    # filter, merge dual-mapped columns, then rename to target format headers
    sumstats = sumstats[ouput_cols_final]
    sumstats = _apply_inverse_coalesce_for_export(sumstats, coalesce_groups)
    sumstats = sumstats.rename(columns=rename_dictionary) 

    # configure target format args and reorder columns
    sep = meta_data.get("format_separator")
    to_csvargs["sep"] = sep if isinstance(sep, str) and len(sep) > 0 else "\t"
    na_rep = meta_data.get("format_na")
    if na_rep is not None:
        to_csvargs["na_rep"] = na_rep
    col_order = meta_data.get("format_col_order")
    if col_order is not None:
        fixed_col = []
        other_col = []
        for i in col_order:
            if i in sumstats.columns:
                fixed_col.append(i)
        for i in sumstats.columns:
            if i not in col_order:
                other_col.append(i)
        sumstats = sumstats[fixed_col + other_col]
    if fmt == "ssf":
        sumstats = _order_ssf_columns(sumstats)
    log.write(" -Output columns: {}".format(",".join(sumstats.columns)))
    return sumstats, to_csvargs


def _prepare_ssf_alleles(sumstats):
    """Normalize allele text and express the reference as EA or OA."""
    for column in ("EA", "NEA"):
        if column in sumstats.columns:
            sumstats[column] = categorical_safe_str(sumstats[column]).str.upper()

    if "REF" in sumstats.columns:
        ref = categorical_safe_str(sumstats["REF"]).str.upper()
        labels = ref.where(ref.isin(("EA", "OA")))
        if {"EA", "NEA"}.issubset(sumstats.columns):
            is_effect = ref.eq(sumstats["EA"]).fillna(False)
            is_other = ref.eq(sumstats["NEA"]).fillna(False)
            labels = labels.mask(is_effect & ~is_other, "EA").mask(is_other & ~is_effect, "OA")
        sumstats["REF"] = labels


def _primary_ssf_field(sumstats, choices):
    present = [name for name in choices if name in sumstats.columns]
    return next((name for name in present if sumstats[name].notna().any()), (present or choices)[0])


def _order_ssf_columns(sumstats):
    effect = _primary_ssf_field(sumstats, SSF_EFFECT_FIELDS)
    significance = _primary_ssf_field(sumstats, SSF_PVALUE_FIELDS)
    if effect == "z-score":
        sumstats = sumstats.assign(standard_error="#NA")
    if significance == "neg_log_10_p_value" and "p_value" in sumstats.columns:
        # The alternative is entirely missing and would hide the populated field in upstream tools.
        sumstats = sumstats.drop(columns="p_value")
    if "variant_id" in sumstats.columns:
        identifiers = categorical_safe_str(sumstats["variant_id"])
        sumstats = sumstats.assign(variant_id=identifiers.where(identifiers.str.fullmatch(SSF_VARIANT_ID_PATTERN)))
    required = ssf_field_order(effect, significance)
    leading = [name for name in required if name in sumstats.columns]
    trailing = [name for name in sumstats.columns if name not in required]
    return sumstats[leading + trailing]


def _ssf_meta_statistics(sumstats):
    """Lowest MAF and N max, min and median of the exported rows (GWASLab column names)."""
    def numeric(name):
        if name not in sumstats.columns:
            return None
        values = pd.to_numeric(sumstats[name], errors="coerce").astype("float64").dropna()
        return values if len(values) else None

    eaf, n = numeric("EAF"), numeric("N")
    min_maf = "Unknown" if eaf is None else float(np.minimum(eaf, 1 - eaf).min())
    if n is None:
        return min_maf, "Unknown", "Unknown", "Unknown"
    as_number = lambda value: int(value) if float(value).is_integer() else float(value)  # noqa: E731
    return min_maf, as_number(n.max()), as_number(n.min()), as_number(n.median())


def _configure_ssf_meta(sumstats, fmt, ssfmeta, meta, meta_data, path, md5_value, yaml_path, log):
    min_maf, n_max, n_min, n_median = _ssf_meta_statistics(sumstats)

    if ssfmeta==True:
        sumstats_meta_copy = copy.deepcopy(meta)  # the object's own meta must not change
        if "format_cite_name" in meta_data.keys():
            sumstats_meta_copy["file_type"] = meta_data["format_cite_name"]
        else:
            sumstats_meta_copy["file_type"] = fmt
        sumstats_meta_copy["minor_allele_freq_lower_limit"] = min_maf
        sumstats_meta_copy["data_file_name"] = path
        sumstats_meta_copy["data_file_md5sum"] = md5_value
        sumstats_meta_copy["date_last_modified"] = get_format_date_and_time()
        study = sumstats_meta_copy.setdefault("gwaslab", {})
        sumstats_meta_copy.setdefault("samples", {})["sample_size"] = n_max
        study.setdefault("samples", {})["sample_size_min"] = n_min
        study["samples"]["sample_size_median"] = n_median
        study.setdefault("variants", {})["variant_number"] = len(sumstats)
        log.write(" -Exporting SSF-style meta data to {}".format(yaml_path)) 
        with open(yaml_path, 'w') as outfile:
            yaml.dump(sumstats_meta_copy, outfile)


def _sort_for_tabix(sumstats, log):
    """A copy sorted by CHR and POS: tabix needs each contig in one block, sorted by position."""
    keys = [c for c in ("CHR", "POS") if c in sumstats.columns]
    log.write(" -Sorting variants by {} for tabix indexing...".format(" and ".join(keys)))
    return sumstats.sort_values(keys, kind="stable") if keys else sumstats.copy(deep=False)


def _output_bed_like(sumstats, path, fmt, suffix, ouput_cols,to_csvargs,bgzip, tabix, tabix_indexargs, md5sum, log):
    sumstats = sumstats[ouput_cols]
    if tabix:  # START shifts by variant type: re-sort START within each contig, keeping the contig order
        sumstats = sumstats.iloc[np.lexsort((sumstats["START"].to_numpy(), pd.factorize(sumstats["CHR"])[0]))]
    path = path + "."+suffix
    log.write(" -Output columns: {}".format(",".join(sumstats.columns)))
    log.write(" -Writing sumstats to: {}...".format(path))
    if to_csvargs is None:
        to_csvargs = {}
    write_delimited(sumstats, path, index=False, header=None, **to_csvargs)
    _bgzip_tabix_md5sum(path, fmt, bgzip, md5sum, tabix, tabix_indexargs, log)


def _bgzip_tabix_md5sum(path, fmt, bgzip, md5sum, tabix, tabix_indexargs, log):
    from pysam import tabix_compress
    from pysam import tabix_index
    if bgzip == True:
        log.write(" -bgzip compressing : {}...".format(path+".gz")) 
        tabix_compress(path, path+".gz",force=True)
        os.remove(path)  # like the bgzip command: the .gz replaces the uncompressed file
    if md5sum == True: 
        if bgzip == True:
            md5sum_file(path+".gz",log)
        else:
            md5sum_file(path,log)
    if tabix == True and bgzip == True:
        log.write(" -tabix indexing : : {}...".format(path+".gz.tbi"))
        if "preset" not in  tabix_indexargs:
            tabix_indexargs["preset"] = fmt
        if "force" not in tabix_indexargs:
            tabix_indexargs["force"] = True
        tabix_index(path+".gz", **tabix_indexargs)    


def _check_indel(sumstats,log):
    ea = categorical_safe_str(sumstats["EA"])
    nea = categorical_safe_str(sumstats["NEA"])
    ea_len = ea.str.len()
    nea_len = nea.str.len()
    is_insert = (ea_len > 1) & (nea_len == 1)
    is_delete = (ea_len == 1) & (nea_len > 1)
    # SNPs, MNPs and complex variants (both alleles >1 bp, e.g. GCC>AT) replace the whole
    # NEA (REF) span with EA, so they share one rule: the interval covers NEA.
    is_snp = (ea_len > 0) & (nea_len > 0) & ~is_insert & ~is_delete
    n_complex = int((is_snp & (ea_len != nea_len)).sum())

    log.write(" -Number of SNPs, MNPs and complex variants :",sum(is_snp), f"(complex: {n_complex})")
    log.write(" -Number of Insertions :",sum(is_insert)) 
    log.write(" -Number of Deletions :",sum(is_delete)) 
    return is_snp,is_insert,is_delete


def md5sum_file(filename,log):
    log.write(" -md5sum hashing for the file:",filename) 
    md5_hash = hashlib.md5()
    with open(filename,"rb") as f:
        # Read and update hash in chunks
        for byte_block in iter(lambda: f.read(4096*1000),b""):
            md5_hash.update(byte_block)
    with open(filename+".md5sum","w") as f:
        out = str(md5_hash.hexdigest())
        f.write(out+"\n")
        log.write(" -md5sum path:",filename+".md5sum")    
        log.write(" -md5sum: {}".format(out)) 
        return out

def calculate_md5sum_file(filename):
    md5_hash = hashlib.md5()
    with open(filename,"rb") as f:
        # Read and update hash in chunks
        for byte_block in iter(lambda: f.read(4096*1000),b""):
            md5_hash.update(byte_block)
        out = str(md5_hash.hexdigest())
        return out    

def get_format_date_and_time():
    now = datetime.now()
    dt_string = now.strftime("%Y-%m-%d-%H:%M:%S")
    return dt_string


def _adjust_position(sumstats, fmt,is_snp, is_insert, is_delete, log):
    log.write(" -Adjusting positions in format-specific manner..") 
    
    # Pre-compute common values to avoid repeated operations
    pos = sumstats["POS"]
    nea_str = categorical_safe_str(sumstats["NEA"])
    ea_str = categorical_safe_str(sumstats["EA"])
    nea_len = nea_str.str.len()
    ea_slice = ea_str.str.slice(start=1)
    nea_slice = nea_str.str.slice(start=1)
    
    # Initialize START and END columns
    sumstats["START"] = pd.NA
    sumstats["END"] = pd.NA
    
    if fmt=="bed":
        # SNPs: 0-based coordinates
        sumstats.loc[is_snp,"START"] = pos[is_snp] - 1
        sumstats.loc[is_snp,"END"] = pos[is_snp] - 1 + nea_len[is_snp]
        sumstats.loc[is_snp,"NEA/EA"] = nea_str[is_snp] + "/" + ea_str[is_snp]
        
        # Insertions: START = END = POS (0-based)
        sumstats.loc[is_insert,"START"] = pos[is_insert]
        sumstats.loc[is_insert,"END"] = pos[is_insert]
        sumstats.loc[is_insert,"NEA/EA"] = "-/" + ea_slice[is_insert]
        
        # Deletions: START = POS, END = POS + len(NEA) - 1 (0-based)
        sumstats.loc[is_delete,"START"] = pos[is_delete]
        sumstats.loc[is_delete,"END"] = pos[is_delete] + nea_len[is_delete] - 1
        sumstats.loc[is_delete,"NEA/EA"] = nea_slice[is_delete] + "/-"
        
        sumstats["STRAND"] = "+"
        
    elif fmt=="vep":
        # SNPs, MNPs and complex variants: 1-based span of NEA (START = POS, END = POS + len(NEA) - 1)
        sumstats.loc[is_snp,"START"] = pos[is_snp]
        sumstats.loc[is_snp,"END"] = pos[is_snp] + nea_len[is_snp] - 1
        sumstats.loc[is_snp,"NEA/EA"] = nea_str[is_snp] + "/" + ea_str[is_snp]
        
        # Insertions: START = POS + 1, END = POS (VEP convention: START > END)
        sumstats.loc[is_insert,"START"] = pos[is_insert] + 1
        sumstats.loc[is_insert,"END"] = pos[is_insert]
        sumstats.loc[is_insert,"NEA/EA"] = "-/" + ea_slice[is_insert]
        
        # Deletions: START = POS + 1, END = POS + len(NEA) - 1 (1-based)
        nea_len_del = nea_len[is_delete] - 1
        sumstats.loc[is_delete,"START"] = pos[is_delete] + 1
        sumstats.loc[is_delete,"END"] = pos[is_delete] + nea_len_del
        sumstats.loc[is_delete,"NEA/EA"] = nea_slice[is_delete] + "/-"
        
        sumstats["STRAND"] = "+"
        
    elif fmt=="annovar":
        # SNPs: 1-based coordinates
        sumstats.loc[is_snp,"START"] = pos[is_snp]
        sumstats.loc[is_snp,"END"] = pos[is_snp] - 1 + nea_len[is_snp]
        sumstats.loc[is_snp,"NEA_out"] = nea_str[is_snp]
        sumstats.loc[is_snp,"EA_out"] = ea_str[is_snp]
        
        # Insertions: START = END = POS (ANNOVAR convention)
        sumstats.loc[is_insert,"START"] = pos[is_insert]
        sumstats.loc[is_insert,"END"] = pos[is_insert]
        sumstats.loc[is_insert,"NEA_out"] = "-"
        sumstats.loc[is_insert,"EA_out"] = ea_slice[is_insert]
        
        # Deletions: START = POS, END = POS - 1 + len(NEA) (1-based)
        sumstats.loc[is_delete,"START"] = pos[is_delete]
        sumstats.loc[is_delete,"END"] = pos[is_delete] - 1 + nea_len[is_delete]
        sumstats.loc[is_delete,"NEA_out"] = nea_slice[is_delete]
        sumstats.loc[is_delete,"EA_out"] = "-"
    
    # Convert to Int64 at the end (more efficient than per-assignment)
    sumstats["START"] = sumstats["START"].astype("Int64")
    sumstats["END"] = sumstats["END"].astype("Int64")
    return sumstats

def _process_vcf_header(sumstats, meta, meta_data, build, log):
    log.write(" -Creating VCF file header...")
    log.write("  -VCF header contig build:"+str(build))
    # header counts from the STATUS presets (docs/StatusCode.md)
    from gwaslab_agent.schema import status
    codes = sumstats["STATUS"]
    harmonised = int(status.is_(codes, preset="harmonised").sum())
    switchedalleles = int(status.is_(codes, preset="switched").sum())

    # Create vcf header
    if "format_contig_"+str(build) not in meta_data:
        from gwaslab_agent.common.errors import InputError
        raise InputError(f"VCF output has contig headers for builds 19 and 38, not {build!r}; set_build() first")
    vcf_header = meta_data["format_fixed_header"] +"\n"+ meta_data["format_contig_"+str(build)]+"\n"

    # Create sample header
    vcf_header+="##SAMPLE=<ID={},TotalVariants={},VariantsNotRead=0,HarmonisedVariants={},VariantsNotHarmonised={},SwitchedAlleles={},StudyType={}>\n".format(
                    meta["gwaslab"]["study_name"], len(sumstats), harmonised, len(sumstats)-harmonised, switchedalleles, meta["gwaslab"]["study_type"])
    vcf_header+="##gwaslab_version="+gwaslab_info()["version"]+"\n"

    log.write("  -ID:{}".format( meta["gwaslab"]["study_name"])) 
    log.write("  -StudyType:{}".format(meta["gwaslab"]["study_type"])) 
    log.write("  -TotalVariants:{}".format(len(sumstats))) 
    log.write("  -HarmonisedVariants:{}".format(harmonised)) 
    log.write("  -VariantsNotHarmonised:{}".format(len(sumstats)-harmonised)) 
    log.write("  -SwitchedAlleles:{}".format(switchedalleles)) 

    return vcf_header
