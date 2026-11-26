"""L2 qc: standardise chromosome notation (CHR) and validate positions (POS)."""

from typing import Optional
import pandas as pd

from gwaslab_agent.common.log import Log

from gwaslab_agent.schema.chromosomes import get_chr_list
from gwaslab_agent.schema.chromosomes import Chromosomes

from gwaslab_agent.qc.fix_helpers import (
    _whole_numbers_int64,
    write_valid,
)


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


###############################################################################################################
# 20230128


def fix_chr(
    sumstats: pd.DataFrame,
    *,
    chromosomes: Optional[Chromosomes] = None,
    remove: bool = False,
    skip_status: bool = False,
    log: Log,
) -> pd.DataFrame:
    """Standardize chromosome notation and handle special chromosome cases (X, Y, MT).

    Chromosome labels such as "chr1", "1", "01", "1.0" or "chrX" are converted to integers; the
    sex and mitochondrial chromosomes (``MT`` also written ``M``) are mapped to the species'
    numeric codes. Variants with CHR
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

Returns
-------
pd.DataFrame
    A new table with CHR as Int64.
"""
    import polars as pl
    from gwaslab_agent.common.frames import to_pandas, to_polars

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
    log.write(" -Checking CHR data type...")
    chr_col = sumstats[chrom]
    if not (pd.api.types.is_integer_dtype(chr_col.dtype) or pd.api.types.is_float_dtype(chr_col.dtype)
            or pd.api.types.is_string_dtype(chr_col.dtype) and chr_col.dtype != object):
        chr_col = chr_col.astype("string")
    update_status = (not skip_status) and (status in sumstats.columns)
    cols = {chrom: chr_col}
    frame = to_polars(pd.DataFrame(cols, copy=False))
    if frame.schema[chrom] != pl.String:
        frame = frame.with_columns(pl.col(chrom).cast(pl.String))
    c = pl.col(chrom)
    n_all = frame.height
    # Integer labels written as "01" or "1.0" (CHR read as float) become "1".
    frame = frame.with_columns(_integer_text(c))

    # Step 3: which labels are already numbers
    frame = frame.with_columns(c.str.contains(r"^[0-9]+$").fill_null(False).alias("_fixed"))
    n_fixed = int(frame["_fixed"].sum())
    log.write(" -Variants with standardized chromosome notation: {}".format(n_fixed))

    keep_good = None
    if n_fixed == n_all:
        log.write(" -All CHR are already fixed...")
        chr_text = c
    else:
        # Strip the optional chr prefix and get the special labels defined for this species.
        spellings = [_label_spellings(label) for label, _ in (x, y, mt)]
        sex_labels = {
            variant: str(number)
            for (label, number), variants in zip((x, y, mt), spellings)
            if label in chrom_list
            for variant in variants
        }
        body = _integer_text(
            pl.when(c.str.to_lowercase().str.starts_with("chr")).then(c.str.slice(3)).otherwise(c))
        valid_label = body.str.contains(r"^\d{1,3}$") | body.is_in(list(sex_labels))
        frame = frame.with_columns(
            pl.when(~pl.col("_fixed") & valid_label).then(body).alias("_x"))
        xcol = pl.col("_x")
        not_fixed = ~pl.col("_fixed")
        stats = frame.select(
            xcol.is_not_null().sum().alias("fixable"),
            (not_fixed & c.is_null()).sum().alias("na"),
            (not_fixed & xcol.is_null() & c.is_not_null()).sum().alias("invalid"),
            *[xcol.is_in(variants).sum().alias(f"sex_{i}") for i, variants in enumerate(spellings)],
        ).row(0, named=True)
        log.write(" -Variants with fixable chromosome notations: {}".format(stats["fixable"]))
        if stats["na"] > 0:
            log.write(" -Variants with NA chromosome notations: {}".format(stats["na"]))
        if stats["invalid"] > 0:
            log.write(" -Variants with invalid chromosome notations: {}".format(stats["invalid"]))
            invalid_examples = set(
                frame.filter(not_fixed & xcol.is_null() & c.is_not_null())[chrom].head(5).to_list()
            )
            log.write(" -A look at invalid chromosome notations:", invalid_examples)
        else:
            log.write(" -No unrecognized chromosome notations...")

        # Step 6: species-specific sex and mitochondrial labels to their numeric codes
        n_sex = sum(stats[f"sex_{i}"] for i in range(3))
        if n_sex > 0:
            log.write(" -Identifying non-autosomal chromosomes : {}, {}, and {} ...".format(x[0], y[0], mt[0]))
            log.write(" -Identified {} variants on sex chromosomes...".format(n_sex))
            for i, (label, num, description) in enumerate(
                ((x[0], x[1], "first sex chromosome"), (y[0], y[1], "second sex chromosome"),
                 (mt[0], mt[1], "mitochondrial"))):
                if stats[f"sex_{i}"] > 0:
                    log.write(" -Standardizing {} chromosome notations: {} to {}...".format(description, label, num))
            mapped = xcol.replace(sex_labels)
        else:
            mapped = xcol
        chr_text = pl.when(pl.col("_fixed")).then(c).otherwise(mapped)

    # Step 8: labels not in the species list (numeric ones such as 26 included)
    if remove:
        chrom_list_with_numeric = _build_chrom_list_with_numeric(chrom_list, chromosomes_obj)
        frame = frame.with_columns(chr_text.alias(chrom)).drop([n for n in ("_fixed", "_x") if n in frame.columns])
        chr_text = c
        frame = frame.with_columns(c.is_in(chrom_list_with_numeric).fill_null(False).alias("_good"))
        _log_unrecognized_chromosomes(frame, chrom, chrom_list_with_numeric, log)
        keep_good = pl.col("_good")

    # Step 7: STATUS chr: valid when the label is a chromosome of the species
    out = [chr_text.cast(pl.Int64, strict=False).alias(chrom)]
    if update_status:
        species_chrs = _build_chrom_list_with_numeric(chrom_list, chromosomes_obj)
        out.append(chr_text.is_in(species_chrs).fill_null(False).alias("_chr_ok"))
    if keep_good is not None:
        out.append(keep_good.alias("_good"))
    frame = frame.select(out)
    # Step 10: CHR below the species minimum
    below = frame.select((pl.col(chrom) < minchr).fill_null(False)).to_series()
    if keep_good is not None:
        below = below & frame["_good"]
    out_of_range_num = int(below.sum())
    if out_of_range_num > 0:
        log.write(" -Sanity check for CHR...")
        log.log_variants_removed(out_of_range_num, reason="with CHR < {}".format(minchr))

    back = to_pandas(frame.select([chrom]), nullable_int=True)
    result = sumstats.copy(deep=False)
    result[chrom] = back[chrom].array
    if update_status:
        write_valid(result, "chr", frame["_chr_ok"].to_numpy())
    if keep_good is not None or out_of_range_num > 0:
        mask = ~below
        if keep_good is not None:
            mask = mask & frame["_good"]
        result = result.loc[mask.to_numpy()]
    return result


def _integer_text(expr):
    """Write integer CHR text without leading zeros or a zero fraction ("01", "1.0" -> "1")."""
    return expr.str.replace(r"^(\d+)\.0*$", "${1}").str.replace(r"^0+(\d)", "${1}")


def _label_spellings(label):
    """Accepted spellings of a non-numeric chromosome label; ``MT`` is also written ``M``."""
    variants = [label.lower(), label.upper()]
    if label.upper() == "MT":
        variants += ["M", "m", "Mt"]
    return variants


def _log_unrecognized_chromosomes(frame, chrom, chrom_list, log):
    good = frame["_good"]
    unrecognized = frame.height - int(good.sum())
    if not unrecognized:
        return
    numeric = [int(label) for label in chrom_list if label.isnumeric()]
    if numeric:
        log.write(f" -Valid CHR list: {min(numeric)} - {max(numeric)}")
    log.log_variants_removed(unrecognized, reason="with chromosome notations not in CHR list")
    examples = {pd.NA if value is None else value for value in frame.filter(~good)[chrom].head(5).to_list()}
    log.write(" -A look at chromosome notations not in CHR list:", examples)

###############################################################################################################    
# 20230128
def fix_pos(
    sumstats: pd.DataFrame,
    *,
    remove: bool = False,
    lower_limit: int = 0,
    upper_limit: int = 250000000,
    skip_status: bool = False,
    log: Log,
) -> pd.DataFrame:
    """Standardize and validate genomic base-pair positions.

    Removes thousands separators from string positions, converts POS to Int64 (a position
    with a fractional part, such as 13.5, an infinite one or one beyond the Int64 range
    becomes missing), records the result in STATUS and removes positions outside (``lower_limit``, ``upper_limit``).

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

Returns
-------
pd.DataFrame
    A new table with POS as Int64.
"""
    sumstats = sumstats.copy(deep=False)  # POS and STATUS are written in place below
    pos, status = "POS", "STATUS"
    
    # Check for missing positions before processing
    is_pos_na = sumstats[pos].isna()
    
    # Handle string/object types: remove thousands separators
    try:
        dtype_str = str(sumstats[pos].dtype)
        if dtype_str == "string" or dtype_str == "object":
            sumstats[pos] = sumstats[pos].astype('string')
            log.write(' -Removing thousands separator "," or underbar "_" ...')
            sumstats.loc[~is_pos_na, pos] = sumstats.loc[~is_pos_na, pos].str.replace(r'[,_]', '', regex=True)
    except (TypeError, ValueError, AttributeError):
        pass

    # Convert POS to integer type
    try:
        log.log_datatype_change("POS", str(sumstats[pos].dtype), "Int64", status="attempt")
        sumstats[pos] = sumstats[pos].astype('Int64')
    except (TypeError, ValueError, ArithmeticError):  # ArithmeticError: inf/1e20 overflow, or np.seterr(invalid="raise")
        log.log_datatype_change("POS", str(sumstats[pos].dtype), "Int64", status="attempt")
        # Text such as "1.5e+06" or "13.0" is a whole number; "13.5", inf and values beyond
        # the Int64 range (1e20) are not positions and become missing (STATUS pos invalid).
        sumstats[pos] = _whole_numbers_int64(sumstats[pos])
    
    # Identify fixed and invalid positions
    # Performance optimization: Compute is_pos_na once after conversion and reuse
    is_pos_na_after = sumstats[pos].isna()
    is_pos_fixed = ~is_pos_na_after
    is_pos_invalid = (~is_pos_na) & (~is_pos_fixed)
    
    # Update status codes for fixed and invalid positions
    if not skip_status and status in sumstats.columns:
        write_valid(sumstats, "pos", is_pos_fixed, is_pos_invalid)
    
    # Remove outliers outside the specified bounds
    log.write(" -Position bound:({} , {:,})".format(lower_limit, upper_limit))
    # Performance optimization: Reuse is_pos_na_after instead of recomputing, and compute outlier count once
    is_outlier = ((sumstats[pos] <= lower_limit) | (sumstats[pos] >= upper_limit)) & (~is_pos_na_after)
    outlier_num = is_outlier.sum()
    if outlier_num == 0:
        log.write(" -No outlier variants were removed.")
    else:
        log.log_variants_removed(outlier_num, reason="outliers")
    sumstats = sumstats.loc[~is_outlier, :]
    
    # Optionally remove remaining NA positions
    if remove:
        # Performance optimization: Recompute is_pos_na only after outlier filtering
        is_pos_na_final = sumstats[pos].isna()
        sumstats = sumstats.loc[~is_pos_na_final, :]
        log.log_variants_removed(int(is_pos_na_final.sum()), reason="with bad positions")
 
    return sumstats
