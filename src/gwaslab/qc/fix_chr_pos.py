"""L2 qc: standardise chromosome notation (CHR) and validate positions (POS)."""

from typing import Optional
import pandas as pd
import numpy as np

from gwaslab.schema.status import vchange_status
from gwaslab.common.log import Log
from gwaslab.common.decorators import with_logging

from gwaslab.schema.chromosomes import get_chr_list
from gwaslab.schema.chromosomes import Chromosomes

from gwaslab.qc.fix_helpers import _has_columns, _pl_vchange_status, _status_back, _status_frame_column


def _build_chrom_list_with_numeric(chrom_list, chromosomes_obj):
    """Build a chromosome list that includes both string and numeric representations.
    This is needed after sex chromosomes are converted to numeric values.
    
Parameters
----------
chrom_list : list
    Original chromosome list with string identifiers
chromosomes_obj : Chromosomes or None
    Chromosomes instance to get numeric mappings
Returns
-------
list
    Extended chromosome list with numeric sex chromosome values
"""
    chrom_list_with_numeric = chrom_list.copy()
    
    if chromosomes_obj is not None:
        all_sex_chr_numeric = chromosomes_obj.get_all_sex_chromosomes_numeric()
        # Add numeric values as strings (since sumstats[chrom] is still string at this point)
        for num_val in all_sex_chr_numeric:
            chrom_list_with_numeric.append(str(num_val))
    else:
        # Default numeric values for X, Y, MT
        chrom_list_with_numeric.extend(["23", "24", "25"])
    
    return chrom_list_with_numeric


def _sex_chromosome_labels(x, y, mt):
    """Case variants accepted for X/Y/MT and their numeric codes (as strings)."""
    labels = {}
    for label, num in (x, y, mt):
        for variant in (label.lower(), label.upper()):
            labels[variant] = str(num)
    return labels


###############################################################################################################
# 20230128
@with_logging(
    start_to_msg="fix chromosome notation (CHR)",
    finished_msg="fixing chromosome notation (CHR)",
)
def fix_chr(
    sumstats: pd.DataFrame,
    *,
    chromosomes: Optional[Chromosomes] = None,
    remove: bool = False,
    skip_status: bool = False,
    log: Log,
    verbose: bool = True,
) -> pd.DataFrame:
    """Standardize chromosome notation and handle special chromosome cases (X, Y, MT).

    Chromosome labels such as "chr1", "1" or "chrX" are converted to integers; the sex and
    mitochondrial chromosomes are mapped to the species' numeric codes. Variants with CHR
    below the species minimum are removed, and with ``remove`` also variants whose CHR is not
    a chromosome of the species.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics with CHR and STATUS columns.
chromosomes : Chromosomes, optional
    Species chromosome table; human (X=23, Y=24, MT=25) when omitted.
remove : bool
    Remove variants with invalid or unrecognised chromosome labels.
skip_status : bool
    Do not update the STATUS column.
log : Log
    Logger.
verbose : bool
    Write progress to the log.

Returns
-------
pd.DataFrame
    A new table with CHR as Int64.
"""
    if not _has_columns(sumstats, ["CHR", "STATUS"], function=".fix_chr()", log=log, verbose=verbose):
        return sumstats
    import polars as pl
    from gwaslab.common.frames import to_pandas, to_polars

    chrom, status = "CHR", "STATUS"
    chromosomes_obj = chromosomes
    if chromosomes_obj is not None:
        x, y, mt = chromosomes_obj.get_chromosome_mappings()
        chrom_list = chromosomes_obj.chromosomes.copy()
        minchr = chromosomes_obj.get_min_chromosome()
    else:
        x, y, mt = ("X", 23), ("Y", 24), ("MT", 25)
        chrom_list = get_chr_list()
        minchr = 1

    # CHR as text: numbers, strings and categories all become their string form
    log.write(" -Checking CHR data type...", verbose=verbose)
    chr_col = sumstats[chrom]
    if not (pd.api.types.is_integer_dtype(chr_col.dtype) or pd.api.types.is_float_dtype(chr_col.dtype)
            or pd.api.types.is_string_dtype(chr_col.dtype) and chr_col.dtype != object):
        chr_col = chr_col.astype("string")
    update_status = (not skip_status) and (status in sumstats.columns)
    cols = {chrom: chr_col}
    if update_status:
        cols[status] = _status_frame_column(sumstats, status)
    frame = to_polars(pd.DataFrame(cols, copy=False))
    if frame.schema[chrom] != pl.String:
        frame = frame.with_columns(pl.col(chrom).cast(pl.String))
    c = pl.col(chrom)
    n_all = frame.height

    # Step 3: which labels are already numbers
    frame = frame.with_columns(c.str.contains(r"^[0-9]+$").fill_null(False).alias("_fixed"))
    n_fixed = int(frame["_fixed"].sum())
    log.write(" -Variants with standardized chromosome notation: {}".format(n_fixed), verbose=verbose)

    keep_good = None
    if n_fixed == n_all:
        log.write(" -All CHR are already fixed...", verbose=verbose)
        chr_text = c
    else:
        # Step 4: extract the chromosome from the other labels (CHR_PATTERN_EXTRACT:
        # optional case-insensitive "chr", then 1-3 digits, X, Y, M or MT); unmatched -> NA
        sex_labels = _sex_chromosome_labels(x, y, mt)
        body = pl.when(c.str.to_lowercase().str.starts_with("chr")).then(c.str.slice(3)).otherwise(c)
        frame = frame.with_columns(
            pl.when(~pl.col("_fixed") & body.str.contains(r"^(?:\d{1,3}|[XYMxym]|[Mm][Tt])$"))
            .then(body).alias("_x"))
        xcol = pl.col("_x")
        not_fixed = ~pl.col("_fixed")
        stats = frame.select(
            xcol.is_not_null().sum().alias("fixable"),
            (not_fixed & c.is_null()).sum().alias("na"),
            (not_fixed & xcol.is_null() & c.is_not_null()).sum().alias("invalid"),
            *[xcol.is_in([label.lower(), label.upper()]).sum().alias(f"sex_{i}")
              for i, (label, _) in enumerate((x, y, mt))],
        ).row(0, named=True)
        log.write(" -Variants with fixable chromosome notations: {}".format(stats["fixable"]), verbose=verbose)
        if stats["na"] > 0:
            log.write(" -Variants with NA chromosome notations: {}".format(stats["na"]), verbose=verbose)
        if stats["invalid"] > 0:
            log.write(" -Variants with invalid chromosome notations: {}".format(stats["invalid"]), verbose=verbose)
            invalid_examples = set(
                frame.filter(not_fixed & xcol.is_null() & c.is_not_null())[chrom].head(5).to_list()
            )
            log.write(" -A look at invalid chromosome notations:", invalid_examples, verbose=verbose)
        else:
            log.write(" -No unrecognized chromosome notations...", verbose=verbose)

        # Step 6: X/Y/MT (upper- or lower-case) to their numeric codes
        n_sex = sum(stats[f"sex_{i}"] for i in range(3))
        if n_sex > 0:
            log.write(" -Identifying non-autosomal chromosomes : {}, {}, and {} ...".format(x[0], y[0], mt[0]), verbose=verbose)
            log.write(" -Identified {} variants on sex chromosomes...".format(n_sex), verbose=verbose)
            for i, (label, num, description) in enumerate(
                ((x[0], x[1], "first sex chromosome"), (y[0], y[1], "second sex chromosome"),
                 (mt[0], mt[1], "mitochondrial"))):
                if stats[f"sex_{i}"] > 0:
                    log.write(" -Standardizing {} chromosome notations: {} to {}...".format(description, label, num), verbose=verbose)
            mapped = xcol.replace(sex_labels)
        else:
            mapped = xcol
        chr_text = pl.when(pl.col("_fixed")).then(c).otherwise(mapped)

        # Step 8: labels not in the species list
        if remove:
            chrom_list_with_numeric = _build_chrom_list_with_numeric(chrom_list, chromosomes_obj)
            frame = frame.with_columns(chr_text.alias(chrom)).drop("_fixed", "_x")
            chr_text = c
            frame = frame.with_columns(c.is_in(chrom_list_with_numeric).fill_null(False).alias("_good"))
            unrecognized_num = frame.height - int(frame["_good"].sum())
            if unrecognized_num > 0:
                numeric_chrs = [int(v) for v in chrom_list_with_numeric if v.isnumeric()]
                if numeric_chrs:
                    log.write(" -Valid CHR list: {} - {}".format(min(numeric_chrs), max(numeric_chrs)), verbose=verbose)
                log.log_variants_removed(unrecognized_num, reason="with chromosome notations not in CHR list", verbose=verbose)
                invalid_examples = set(
                    pd.NA if v is None else v
                    for v in frame.filter(~pl.col("_good"))[chrom].head(5).to_list()
                )
                log.write(" -A look at chromosome notations not in CHR list:", invalid_examples, verbose=verbose)
            keep_good = pl.col("_good")

    # Step 7: STATUS digit 4 (every row: fixed, fixable and invalid labels all go 986 -> 520)
    out = [chr_text.cast(pl.Int64, strict=False).alias(chrom)]
    if update_status:
        out.append(_pl_vchange_status(pl.col(status), 4, "986", "520").alias(status))
    if keep_good is not None:
        out.append(keep_good.alias("_good"))
    frame = frame.select(out)

    # Step 10: CHR below the species minimum
    below = frame.select((pl.col(chrom) < minchr).fill_null(False)).to_series()
    if keep_good is not None:
        below = below & frame["_good"]
    out_of_range_num = int(below.sum())
    if out_of_range_num > 0:
        log.write(" -Sanity check for CHR...", verbose=verbose)
        log.log_variants_removed(out_of_range_num, reason="with CHR < {}".format(minchr), verbose=verbose)

    back = to_pandas(frame.select([chrom] + ([status] if update_status else [])), nullable_int=True)
    result = sumstats.copy(deep=False)
    result[chrom] = back[chrom].array
    if update_status:
        result[status] = _status_back(back[status], sumstats[status]).array
    if keep_good is not None or out_of_range_num > 0:
        mask = ~below
        if keep_good is not None:
            mask = mask & frame["_good"]
        result = result.loc[mask.to_numpy()]
    return result

###############################################################################################################    
# 20230128
@with_logging(
    start_to_msg="fix basepair positions (POS)",
    finished_msg="fixing basepair positions (POS)",
)
def fix_pos(
    sumstats: pd.DataFrame,
    *,
    remove: bool = False,
    lower_limit: int = 0,
    upper_limit: int = 250000000,
    skip_status: bool = False,
    log: Log,
    verbose: bool = True,
) -> pd.DataFrame:
    """Standardize and validate genomic base-pair positions.

    Removes thousands separators from string positions, converts POS to Int64, records the
    result in STATUS and removes positions outside (``lower_limit``, ``upper_limit``).

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics with POS and STATUS columns.
remove : bool
    Also remove variants whose POS is missing or could not be converted.
lower_limit : int
    Positions less than or equal to this value are removed.
upper_limit : int
    Positions greater than or equal to this value are removed.
skip_status : bool
    Do not update the STATUS column.
log : Log
    Logger.
verbose : bool
    Write progress to the log.

Returns
-------
pd.DataFrame
    A new table with POS as Int64.
"""
    if not _has_columns(sumstats, ["POS", "STATUS"], function=".fix_pos()", log=log, verbose=verbose):
        return sumstats
    sumstats = sumstats.copy(deep=False)  # POS and STATUS are written in place below
    pos, status = "POS", "STATUS"

    # Track initial number of variants for reporting
    all_var_num = len(sumstats)
    
    # Check for missing positions before processing
    is_pos_na = sumstats[pos].isna()
    
    # Handle string/object types: remove thousands separators
    try:
        dtype_str = str(sumstats[pos].dtype)
        if dtype_str == "string" or dtype_str == "object":
            sumstats[pos] = sumstats[pos].astype('string')
            log.write(' -Removing thousands separator "," or underbar "_" ...', verbose=verbose)
            sumstats.loc[~is_pos_na, pos] = sumstats.loc[~is_pos_na, pos].str.replace(r'[,_]', '', regex=True)
    except (TypeError, ValueError, AttributeError):
        pass

    # Convert POS to integer type
    try:
        log.log_datatype_change("POS", str(sumstats[pos].dtype), "Int64", status="attempt", verbose=verbose)
        sumstats[pos] = sumstats[pos].astype('Int64')
    except (TypeError, ValueError):
        log.log_datatype_change("POS", str(sumstats[pos].dtype), "Int64", status="attempt", verbose=verbose)
        sumstats[pos] = np.floor(pd.to_numeric(sumstats[pos], errors='coerce')).astype('Int64')
    
    # Identify fixed and invalid positions
    # Performance optimization: Compute is_pos_na once after conversion and reuse
    is_pos_na_after = sumstats[pos].isna()
    is_pos_fixed = ~is_pos_na_after
    is_pos_invalid = (~is_pos_na) & (~is_pos_fixed)
    
    # Update status codes for fixed and invalid positions
    if not skip_status and status in sumstats.columns:
        try:
            sumstats.loc[is_pos_fixed, status] = vchange_status(sumstats.loc[is_pos_fixed, status], 4, "975", "630")
            sumstats.loc[is_pos_invalid, status] = vchange_status(sumstats.loc[is_pos_invalid, status], 4, "975", "842")
        except (TypeError, ValueError, KeyError):
            pass  # Skip status update if it fails
    
    # Remove outliers outside the specified bounds
    log.write(" -Position bound:({} , {:,})".format(lower_limit, upper_limit), verbose=verbose)
    # Performance optimization: Reuse is_pos_na_after instead of recomputing, and compute outlier count once
    is_outlier = ((sumstats[pos] <= lower_limit) | (sumstats[pos] >= upper_limit)) & (~is_pos_na_after)
    outlier_num = is_outlier.sum()
    if outlier_num == 0:
        log.write(" -No outlier variants were removed.", verbose=verbose)
    else:
        log.log_variants_removed(outlier_num, reason="outliers", verbose=verbose)
    sumstats = sumstats.loc[~is_outlier, :]
    
    # Optionally remove remaining NA positions
    if remove is True:
        # Performance optimization: Recompute is_pos_na only after outlier filtering
        is_pos_na_final = sumstats[pos].isna()
        sumstats = sumstats.loc[~is_pos_na_final, :]
        remain_var_num = len(sumstats)
        log.log_variants_removed(all_var_num - remain_var_num, reason="with bad positions", verbose=verbose)
 
    return sumstats
