"""L2 qc: standardise one sumstats table (IDs, CHR, POS, alleles, indel normalisation, duplicates, sorting).

Every public function takes ``sumstats: pd.DataFrame`` first, everything else keyword-only, and
returns a new DataFrame; the input is never modified (ARCHITECTURE.md §5.3). STATUS digits are
updated here; metadata is updated by the L4 op.
"""
from typing import List, Literal, Optional, Tuple
import gc
import re
import pandas as pd
import numpy as np
from multiprocessing import Pool
from functools import partial

from gwaslab.schema.status import vchange_status, status_match
from gwaslab.common.log import Log
from gwaslab.common.version import _get_version
from gwaslab.common.decorators import with_logging

from gwaslab.schema.chromosomes import get_chr_list
from gwaslab.schema.chromosomes import Chromosomes
from gwaslab.schema.columns import check_col
from gwaslab.reference.common_data import NA_STRINGS

from gwaslab.schema.dtypes import categorical_safe_str
from gwaslab.schema.dtypes import is_valid_dtype
from gwaslab.schema.dtypes import categorical_str_len
from gwaslab.schema.dtypes import categorical_str_upper
from gwaslab.schema.dtypes import categorical_str_contains
from gwaslab.common.patterns import RSID_PATTERN, SNPID_PATTERN_EXTRACT, CHR_PATTERN_EXTRACT, FLAGS, SNPID_SEP_PATTERN, CHR_PREFIX_PATTERN, SNPID_PATTERN_STRIP
from gwaslab.schema.dtypes import check_dataframe_shape
from gwaslab.schema.reserved_headers import DEFAULT_COLUMN_ORDER
from gwaslab.qc.fill import fill_extreme_mlog10p

# Public functions in this module:
# - fix_id: Fix SNPID/rsID format, extract CHR/POS/EA/NEA from IDs
# - strip_snpid / flip_snpid: rewrite SNPID strings
# - remove_dup: Remove duplicate or multiallelic variants
# - fix_chr: Standardize chromosome notation (handle X, Y, MT, prefixes)
# - fix_pos: Validate and standardize genomic positions
# - fix_allele: Validate and standardize allele representations (EA/NEA)
# - normalize_allele: left-align and trim indels
# - flip_allele_stats: Adjust statistics when alleles are flipped/reverse complemented
# - sort_coordinate: Sort variants by genomic coordinates (CHR, then POS)
# - sort_column: Reorder DataFrame columns according to standard order


def _has_columns(sumstats: pd.DataFrame, cols: List[str], *, function: str, log: Log, verbose: bool) -> bool:
    """Return False (with a warning) when ``cols`` are missing; the step is then skipped."""
    return check_col(sumstats.columns, verbose=verbose, log=log, cols=cols, function=function)


# ---------------------------------------------------------------------------------------------
# polars helpers (ARCHITECTURE.md §7.1). Accelerated functions convert only the columns they
# read to polars (common/frames.py), compute new columns and row masks there, and write the
# results back into the pandas table, so the index and untouched columns pass through.
# ---------------------------------------------------------------------------------------------

def _pl_status_digit(expr, digit: int):
    """polars expression: digit ``digit`` (1 = leftmost of 7) of an integer STATUS expression."""
    return (expr // (10 ** (7 - digit))) % 10


def _pl_vchange_status(expr, digit: int, before: str, after: str):
    """polars twin of ``schema.status.vchange_status`` for a whole column expression."""
    mapping = {int(b): int(a) for b, a in zip(str(before), str(after)) if b != a}
    if not mapping:
        return expr
    d = _pl_status_digit(expr, digit)
    new_d = d.replace(mapping)
    return expr + (new_d - d) * (10 ** (7 - digit))


def _pl_status_match(expr, digit: int, values: List[int]):
    """polars twin of ``schema.status.status_match``: null STATUS gives False."""
    return _pl_status_digit(expr, digit).is_in(list(values)).fill_null(False)


def _pl_status_steps(frame, steps, status: str = "STATUS"):
    """Apply ``(mask, digit, before, after)`` STATUS changes in order to the rows of each mask.

    Masks are evaluated first (they must not read STATUS); each change is materialised before
    the next one so the expression does not grow with the number of steps.
    """
    import polars as pl

    names = ["_status_mask_{}".format(i) for i in range(len(steps))]
    frame = frame.with_columns([m.fill_null(False).alias(name) for (m, *_), name in zip(steps, names)])
    s = pl.col(status)
    for (_, digit, before, after), name in zip(steps, names):
        frame = frame.with_columns(
            pl.when(pl.col(name)).then(_pl_vchange_status(s, digit, before, after)).otherwise(s).alias(status))
    return frame.drop(names)


_SNPID_PATTERN_EXTRACT_CI = SNPID_PATTERN_EXTRACT.replace("chr", "[cC][hH][rR]").replace("[ACGT]", "[ACGTacgt]")
_RSID_PATTERN_CI = RSID_PATTERN.replace("^rs", "^[rR][sS]")


def _status_frame_column(sumstats: pd.DataFrame, status: str = "STATUS") -> pd.Series:
    """STATUS as an integer Series that polars can take without copying."""
    col = sumstats[status]
    if col.dtype.name in ("Int64", "int64", "Int32", "int32"):
        return col
    from gwaslab.schema.status import _normalize_to_integer_series
    return _normalize_to_integer_series(col)


def _arrow_strings_back(values, index: pd.Index) -> pd.Series:
    """A polars string Series as a ``string[pyarrow]`` pandas Series on ``index``."""
    from gwaslab.common.frames import to_pandas

    out = to_pandas(values.to_frame(), arrow_strings=True).iloc[:, 0]
    if out.dtype != pd.StringDtype("pyarrow"):  # an all-null column comes back untyped
        out = out.astype("string[pyarrow]")
    out.index = index
    return out


def _status_back(values: pd.Series, original: pd.Series) -> pd.Series:
    """Polars result (Int64) back in the original STATUS dtype."""
    if original.dtype.name in ("int64", "int32") and not values.isna().any():
        return values.astype(original.dtype.name)
    return values


@with_logging(start_to_msg="check SNPID/rsID", finished_msg="checking SNPID/rsID")
def fix_id(
    sumstats: pd.DataFrame,
    *,
    fixprefix: bool = False,
    fixchrpos: bool = False,
    fixid: bool = False,
    fixeanea: bool = False,
    fixeanea_flip: bool = False,
    fixsep: bool = False,
    reversea: bool = False,
    overwrite: bool = False,
    forcefixid: bool = False,
    log: Log,
    verbose: bool = True,
) -> pd.DataFrame:
    """Check and fix SNPID and rsID, and fill CHR, POS, EA and NEA from them.

    Validates SNPID (CHR:POS:NEA:EA) and rsID (rsxxxxxx) formats and records the result in
    STATUS, then optionally extracts CHR/POS and EA/NEA from the IDs, standardises separators,
    removes ``chr`` prefixes and builds new SNPIDs from CHR, POS, NEA and EA.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics.
fixprefix : bool
    Remove the 'chr' prefix in SNPID.
fixchrpos : bool
    Fill CHR and POS from SNPID (or from CHR:POS:NEA:EA values in rsID).
fixid : bool
    Build SNPID from CHR, POS, NEA and EA.
fixeanea : bool
    Fill EA and NEA from SNPID.
fixeanea_flip : bool
    With fixeanea, read SNPID as CHR:POS:EA:NEA instead of CHR:POS:NEA:EA.
fixsep : bool
    Replace '_' and '-' separators in SNPID with ':'.
reversea : bool
    Swap the two alleles in SNPID.
overwrite : bool
    Overwrite existing values instead of filling only missing ones.
forcefixid : bool
    With fixid, build SNPID regardless of the allele STATUS digits.
log : Log
    Logger.
verbose : bool
    Write progress to the log.

Returns
-------
pd.DataFrame
    A new table with fixed IDs.
"""
    sumstats = sumstats.copy(deep=False)  # columns are written in place below
    snpid, rsid, chrom, pos, nea, ea, status = "SNPID", "rsID", "CHR", "POS", "NEA", "EA", "STATUS"

    ############################  checking datatype ###################################################  
    if rsid in sumstats.columns:
        log.log_operation("Checking rsID data type...", verbose=verbose)
        if not is_valid_dtype("rsID", sumstats[rsid].dtype):
            log.log_datatype_change("rsID", str(sumstats[rsid].dtype), "string[pyarrow]", success=True, verbose=verbose)
            sumstats[rsid] = sumstats[rsid].astype("string[pyarrow]")

    if snpid in sumstats.columns:
        log.log_operation("Checking SNPID data type...", verbose=verbose)
        if not is_valid_dtype("SNPID", sumstats[snpid].dtype):
            log.log_datatype_change("SNPID", str(sumstats[snpid].dtype), "string[pyarrow]", success=True, verbose=verbose)
            sumstats[snpid] = sumstats[snpid].astype("string[pyarrow]")
            
    # SNPID, rsID and STATUS go to polars (regex checks, extraction, NA strings and the
    # STATUS digits); CHR/POS/EA/NEA are written in pandas, so their dtypes behave as before.
    import polars as pl
    from gwaslab.common.frames import to_pandas, to_polars

    has_snpid, has_rsid = snpid in sumstats.columns, rsid in sumstats.columns
    status_orig = sumstats[status]
    frame = to_polars(pd.DataFrame(
        {**({snpid: sumstats[snpid]} if has_snpid else {}), **({rsid: sumstats[rsid]} if has_rsid else {}),
         status: _status_frame_column(sumstats, status)}, copy=False))
    snpid_changed = False

    ############################  checking string NA ###################################################
    for col, has, label in ((snpid, has_snpid, "SNPID"), (rsid, has_rsid, "rsID")):
        if not has:
            continue
        log.write(" -Checking if {} contains NA strings :{}...".format(label, ",".join(NA_STRINGS)), verbose=verbose)
        is_na_string = pl.col(col).is_in(NA_STRINGS).fill_null(False)
        n_na_string = int(frame.select(is_na_string.sum()).item())
        if n_na_string > 0:
            log.log_operation("Converting {} NA strings in {} to pd.NA".format(n_na_string, label), indent=1, verbose=verbose)
            frame = frame.with_columns(pl.when(is_na_string).then(None).otherwise(pl.col(col)).alias(col))
            if col == snpid:
                snpid_changed = True
            else:
                sumstats[rsid] = _arrow_strings_back(frame[rsid], sumstats.index)

    def _mask(name):
        return pd.Series(frame[name].to_numpy(), index=sumstats.index)

    ############################  checking ###################################################
    # case-insensitive patterns spelled out: the regex engine's (?i) is several times slower
    pattern = _SNPID_PATTERN_EXTRACT_CI
    steps = []
    if has_snpid:
        log.write(" -Checking if SNPID is CHR:POS:NEA:EA...(separator: - ,: , _)",verbose=verbose)
        is_chr = pl.col(snpid).str.contains(pattern).fill_null(False)
        frame = frame.with_columns(is_chr.alias("_is_chrposrefalt"))
        is_chr = pl.col("_is_chrposrefalt")
        steps += [(is_chr, 3, "975", "630"), (~is_chr & pl.col(snpid).is_not_null(), 3, "975", "842")]

    if has_rsid:
        log.write(" -Checking if rsID is rsxxxxxx...", verbose=verbose)
        is_rsid = pl.col(rsid).str.contains(_RSID_PATTERN_CI).fill_null(False)
        is_rs_chrpos_expr = pl.col(rsid).str.contains(pattern).fill_null(False)
        frame = frame.with_columns(is_rsid.alias("_is_rsid"), is_rs_chrpos_expr.alias("_is_rs_chrpos"))
        is_rsid = pl.col("_is_rsid")
        steps += [(is_rsid, 3, "986", "520"), (~is_rsid, 3, "986", "743")]

        log.write(" -Checking if CHR:POS:NEA:EA is mixed in rsID column ...", verbose=verbose)
        n_rs_chrpos = int(frame["_is_rs_chrpos"].sum())
        n_rsid = int(frame["_is_rsid"].sum())
        log.write(" -Number of CHR:POS:NEA:EA mixed in rsID column :", n_rs_chrpos, verbose=verbose)
        log.write(" -Number of Unrecognized rsID :", len(sumstats) - n_rs_chrpos - n_rsid, verbose=verbose)
        unrecognized = frame.filter(~pl.col("_is_rsid") & ~pl.col("_is_rs_chrpos"))[rsid].head(5).to_list()
        log.write(" -A look at the unrecognized rsID :", set(pd.NA if v is None else v for v in unrecognized), "...", verbose=verbose)
        is_rs_chrpos = _mask("_is_rs_chrpos")
    if has_snpid or has_rsid:
        frame = _pl_status_steps(frame, steps, status)
        sumstats[status] = _status_back(to_pandas(frame.select(status), nullable_int=True)[status], status_orig).array
    if has_snpid:
        is_chrposrefalt = _mask("_is_chrposrefalt")

    def _snpid_parts():
        """CHR, POS, NEA, EA groups of the current SNPID (pandas string Series, NA if no match)."""
        groups = frame.select(pl.col(snpid).str.extract_groups(pattern).alias("_g")).unnest("_g")
        parts = to_pandas(groups.select("CHR", "POS", "NEA", "EA"), arrow_strings=True)
        parts.index = sumstats.index
        return parts

    ############################  fixing chr pos###################################################
    if reversea == True:
        if snpid in sumstats.columns:
            log.write(" -Reversing Alleles in SNPID...", verbose=verbose)
            to_fix_num = int(frame["_is_chrposrefalt"].sum())
            if to_fix_num>0: log.log_variants_count(to_fix_num, "variants could be reversed", verbose=verbose)
            g = pl.col(snpid).str.extract_groups(pattern)
            reversed_id = pl.concat_str([g.struct.field("CHR"), g.struct.field("POS"), g.struct.field("EA"),
                                         g.struct.field("NEA")], separator=":")
            frame = frame.with_columns(
                pl.when(pl.col("_is_chrposrefalt")).then(reversed_id).otherwise(pl.col(snpid)).alias(snpid))
            snpid_changed = True

    if fixchrpos == True:
    # from snpid or rsid, extract CHR:POS to fix CHR and POS
        if snpid in sumstats.columns:
            log.write(" -Fixing CHR and POS...", verbose=verbose)
            if overwrite is True:
                log.write(" -Overwrite is applied...", verbose=verbose)
                # fix all
                to_fix = is_chrposrefalt

            elif (chrom in sumstats.columns) and (pos in sumstats.columns) :
                #fix variants with chr and pos being NA
                to_fix = is_chrposrefalt & sumstats[chrom].isna() & sumstats[pos].isna()
                to_fix_num = to_fix.sum()
                if to_fix_num:
                    log.log_variants_count(to_fix_num, "variants could be fixed", verbose=verbose)
                else:
                    log.log_operation("No fixable variants", verbose=verbose)

            elif (chrom not in sumstats.columns) and (pos in sumstats.columns):
                log.log_column_added("CHR", verbose=verbose)
                sumstats[chrom]=pd.Series(dtype="string")
                to_fix = is_chrposrefalt & sumstats[chrom].isna() & sumstats[pos].isna()
                to_fix_num = to_fix.sum()
                if to_fix_num>0:
                    log.log_variants_count(to_fix_num, "variants could be fixed", verbose=verbose)
                else:
                    log.log_operation("No fixable variants", verbose=verbose)

            elif (chrom in sumstats.columns) and (pos not in sumstats.columns):
                log.log_column_added("CHR and POS", verbose=verbose)
                sumstats[pos]=pd.Series(dtype="Int64")
                to_fix = is_chrposrefalt & sumstats[chrom].isna() & sumstats[pos].isna()
                to_fix_num = to_fix.sum()
                if to_fix_num>0:
                    log.log_variants_count(to_fix_num, "variants could be fixed", verbose=verbose)
                else:
                    log.log_operation("No fixable variants", verbose=verbose)

            else:
                log.log_column_added("CHR and POS", verbose=verbose)
                sumstats[chrom]=pd.Series(dtype="string")
                sumstats[pos]=pd.Series(dtype="Int64")
                to_fix = is_chrposrefalt
                to_fix_num = to_fix.sum()
                if to_fix_num>0:
                    log.log_variants_count(to_fix_num, "variants could be fixed", verbose=verbose)
                else:
                    log.log_operation("No fixable variants", verbose=verbose)

            if to_fix.sum()>0:
                log.log_formula("CHR and POS", "from SNPID", source_columns=["SNPID"], verbose=verbose)
                # format and qc filled chr and pos
                extracted = _snpid_parts()[to_fix]
                sumstats.loc[to_fix, chrom] = extracted["CHR"].astype("string")
                sumstats.loc[to_fix, pos] = pd.to_numeric(extracted["POS"], errors='coerce').astype('Int64')

        if rsid in sumstats.columns:
            log.write(" -Fixing CHR and POS using chr:pos:ref:alt format variants in rsID column...", verbose=verbose)
            if overwrite is True:
                log.write(" -Overwrite is applied...", verbose=verbose)
                to_fix = is_rs_chrpos
            elif (chrom in sumstats.columns) and (pos in sumstats.columns) :
                to_fix = is_rs_chrpos & sumstats[chrom].isna() & sumstats[pos].isna()
                if to_fix.sum()>0:
                    log.log_variants_count(to_fix.sum(), "variants could be fixed", verbose=verbose)
                else:
                    log.log_operation("No fixable variants", verbose=verbose)
            elif (chrom not in sumstats.columns) and (pos in sumstats.columns):
                log.log_column_added("CHR", verbose=verbose)
                sumstats[chrom]=pd.Series(dtype="string")
                to_fix = is_rs_chrpos & sumstats[chrom].isna() & sumstats[pos].isna()
                if to_fix.sum()>0:
                    log.log_variants_count(to_fix.sum(), "variants could be fixed", verbose=verbose)
                else:
                    log.log_operation("No fixable variants", verbose=verbose)
            elif (chrom in sumstats.columns) and (pos not in sumstats.columns):
                log.log_column_added("CHR and POS", verbose=verbose)
                sumstats[pos]=pd.Series(dtype="Int64")
                to_fix = is_rs_chrpos & sumstats[chrom].isna() & sumstats[pos].isna()
                if to_fix.sum()>0:
                    log.log_variants_count(to_fix.sum(), "variants could be fixed", verbose=verbose)
                else:
                    log.log_operation("No fixable variants", verbose=verbose)
            else:
                log.log_column_added("CHR and POS", verbose=verbose)
                sumstats[chrom]=pd.Series(dtype="string")
                sumstats[pos]=pd.Series(dtype="Int64")
                to_fix = is_rs_chrpos
                if to_fix.sum()>0:
                    log.log_variants_count(to_fix.sum(), "variants could be fixed", verbose=verbose)
                else:
                    log.log_operation("No fixable variants", verbose=verbose)

            if to_fix.sum()>0:

                log.log_formula("CHR and POS", "from rsID", source_columns=["rsID"], verbose=verbose)
                # the first two fields of rsID split at the first two separators (':', '_' or '-')
                parts = to_pandas(frame.select(
                    pl.col(rsid).str.extract(r"^([^:_-]*)", 1).alias("_p0"),
                    pl.col(rsid).str.extract(r"^[^:_-]*[:_-]([^:_-]*)", 1).alias("_p1")), arrow_strings=True)
                parts.index = sumstats.index
                parts = parts[to_fix]
                sumstats.loc[to_fix,chrom] = parts["_p0"].astype("string")
                sumstats.loc[to_fix,pos] = pd.to_numeric(parts["_p1"], errors='coerce').astype('Int64')

    ############################  fixing chr pos###################################################
    if fixeanea == True:
        log.warning("gwaslab assumes SNPID is in the format of CHR:POS:NEA:EA / CHR:POS:REF:ALT", verbose=verbose)
        if overwrite is True:
            log.write(" -Overwrite mode is applied...", verbose=verbose)
            to_fix = is_chrposrefalt
        elif (nea in sumstats.columns) and (ea in sumstats.columns):
            to_fix = is_chrposrefalt&(sumstats[nea].isna()|sumstats[ea].isna())
            if to_fix.sum()>0 and verbose: log.write(" -Number of variants could be fixed: "+str(to_fix.sum())+" ...")
        elif (nea in sumstats.columns) and (ea not in sumstats.columns):
            log.log_column_added("EA", verbose=verbose)
            sumstats[ea]=pd.Series(dtype="string")
            to_fix = is_chrposrefalt&(sumstats[nea].isna()|sumstats[ea].isna())
            if to_fix.sum()>0 and verbose: log.write(" -Number of variants could be fixed: "+str(to_fix.sum())+" ...")
        elif (nea not in sumstats.columns) and (ea in sumstats.columns):
            log.log_column_added("NEA", verbose=verbose)
            sumstats[nea]=pd.Series(dtype="string")
            to_fix = is_chrposrefalt&(sumstats[nea].isna()|sumstats[ea].isna())
            if to_fix.sum()>0 and verbose: log.write(" -Number of variants could be fixed: "+str(to_fix.sum())+" ...")
        else:
            log.log_column_added("EA and NEA", verbose=verbose)
            sumstats[nea]=pd.Series(dtype="string")
            sumstats[ea]=pd.Series(dtype="string")
            to_fix = is_chrposrefalt
            if to_fix.sum()>0:
                log.write(" -Number of variants could be fixed: "+str(to_fix.sum())+" ...", verbose=verbose)
    #
        if to_fix.sum()>0:
            log.log_formula("EA and NEA", "from SNPID", source_columns=["SNPID"], verbose=verbose)
            extracted = _snpid_parts()[to_fix]
            if fixeanea_flip == True:
                log.write(" -Flipped : CHR:POS:NEA:EA -> CHR:POS:EA:NEA ", verbose=verbose)
                sumstats.loc[to_fix, ea] = categorical_safe_str(extracted["NEA"])
                sumstats.loc[to_fix, nea] = categorical_safe_str(extracted["EA"])
            else:
                log.write(" -Chr:pos:a1:a2...a1->EA , a2->NEA ", verbose=verbose)
                sumstats.loc[to_fix, ea] = categorical_safe_str(extracted["EA"])
                sumstats.loc[to_fix, nea] = categorical_safe_str(extracted["NEA"])

    ############################  fixing id ###################################################
    if fixsep == True:
        if snpid in sumstats.columns:
            log.write(' -Replacing separators in SNPID with ":" ...', verbose=verbose)
            frame = frame.with_columns(pl.col(snpid).str.replace_all(SNPID_SEP_PATTERN, ":"))
            snpid_changed = True

    if fixprefix == True:
        if snpid in sumstats.columns:
            log.write(' -Removing /^chr/ in SNPID ...', verbose=verbose)
            frame = frame.with_columns(pl.col(snpid).str.replace("^[cC][hH][rR]", ""))
            snpid_changed = True

    if snpid_changed:
        sumstats[snpid] = _arrow_strings_back(frame[snpid], sumstats.index)

    if fixid == True:
        if snpid not in sumstats.columns: 
        # initiate a SNPID column
            sumstats[snpid]=pd.Series(dtype="string[pyarrow]")
        
        if (rsid in sumstats.columns) and (is_rs_chrpos.sum()>0) :
            sumstats[snpid]= sumstats.loc[is_rs_chrpos,rsid]
            
        if (chrom in sumstats.columns) and (pos in sumstats.columns):
            #only fix when CHR and POS is available
            pre_number=sumstats[snpid].isna().sum()                                
            
            if overwrite is False:
                #fix empty - digit 4 = 0
                to_fix = sumstats[snpid].isna() & status_match(sumstats[status], 4, [0])
            else:
                #fix all - digit 4 = 0
                to_fix = status_match(sumstats[status], 4, [0])
            
            if (ea in sumstats.columns) and (nea in sumstats.columns):
            # when ea and nea is available  -> check status -> fix to chr:pos:nea:ea 
                
                # digit 4 = 0
                matched_index = status_match(sumstats[status], 4, [0])
                to_part_fix = matched_index & to_fix 
                
                # digit 5 in [0,1,2,3] AND digit 6 in [0,1,2,6,7] AND digit 7 in [0,1,2,3,4]
                digit_5_match = status_match(sumstats[status], 5, [0, 1, 2, 3])
                digit_6_match = status_match(sumstats[status], 6, [0, 1, 2, 6, 7])
                digit_7_match = status_match(sumstats[status], 7, [0, 1, 2, 3, 4])
                matched_index = digit_5_match & digit_6_match & digit_7_match
                if forcefixid is True:
                    matched_index = to_fix
                to_full_fix = matched_index & to_fix 
                
                
                if to_part_fix.sum() > 0:
                    sumstats.loc[to_part_fix,snpid] = sumstats.loc[to_part_fix,chrom].astype("string") + ":"+sumstats.loc[to_part_fix,pos].astype("string")
                if to_full_fix.sum() > 0:
                    sumstats.loc[to_full_fix,snpid] = sumstats.loc[to_full_fix,chrom].astype("string") + ":"+sumstats.loc[to_full_fix,pos].astype("string") +":"+ categorical_safe_str(sumstats.loc[to_full_fix,nea]) +":"+ categorical_safe_str(sumstats.loc[to_full_fix,ea])
                log.log_formula("SNPID", "from CHR:POS", source_columns=["CHR", "POS"], verbose=verbose)
                log.log_formula("SNPID", "from CHR:POS:NEA:EA", source_columns=["CHR", "POS", "EA", "NEA"], verbose=verbose)
                sumstats.loc[(to_full_fix),status] = vchange_status(sumstats.loc[(to_full_fix),status],3,"975","630") 
                sumstats.loc[(to_part_fix),status] = vchange_status(sumstats.loc[(to_part_fix),status],3,"975","842")  
                
            else:
            #when these is no ea or ena, just fix to chr:pos
                to_part_fix = to_fix & sumstats[chrom].notnull() & sumstats[pos].notnull()
                log.log_formula("SNPID", "from CHR POS", source_columns=["CHR", "POS"], verbose=verbose)
                if to_part_fix.sum() > 0:
                    sumstats.loc[to_part_fix,snpid] = sumstats.loc[to_part_fix,chrom].astype("string") + ":"+sumstats.loc[to_part_fix,pos].astype("string")
                    sumstats.loc[to_part_fix,status] = vchange_status(sumstats.loc[(to_part_fix),status],3,"975","842")
                    
            after_number = sumstats[snpid].isna().sum()
            log.write(" -Fixed "+ str(pre_number - after_number) +" variants ID...", verbose=verbose)
        else:
            log.write(" -ID unfixable: no CHR and POS columns or no SNPID. ", verbose=verbose)

    return sumstats

@with_logging(start_to_msg="strip SNPID", finished_msg="stripping SNPID")
def strip_snpid(sumstats: pd.DataFrame, *, log: Log, verbose: bool = True) -> pd.DataFrame:
    """Strip extra parts from SNPIDs that contain CHR:POS:REF:ALT.

    SNPIDs of the form ``(xxx:)CHR:POS:REF:ALT(:xxx)`` are rewritten to ``CHR:POS:REF:ALT``
    (``chr`` prefix removed, ``:`` as separator). Other SNPIDs are left unchanged. Only the
    SNPID column is read and written.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics with a SNPID column.
log : Log
    Logger.
verbose : bool
    Write progress to the log.

Returns
-------
pd.DataFrame
    A new table with stripped SNPIDs.
"""
    if not _has_columns(sumstats, ["SNPID"], function=".strip_snpid()", log=log, verbose=verbose):
        return sumstats
    sumstats = sumstats.copy(deep=False)  # SNPID is written in place below
    snpid = "SNPID"
    log.write(" -Checking if SNPID is (xxx:)CHR:POS:ATCG_Allele:ATCG_Allele(:xxx)...(separator: - ,: , _)",verbose=verbose)
    extracted = sumstats[snpid].astype("string").str.extract(SNPID_PATTERN_STRIP, flags=FLAGS)
    is_chrposrefalt = extracted["CHR"].notna()
    log.write(" -Stripping {} non-NA fixable SNPIDs...".format(int(is_chrposrefalt.sum())),verbose=verbose)
    extracted = extracted.loc[is_chrposrefalt]
    sumstats.loc[is_chrposrefalt, snpid] = (
        extracted["CHR"].astype("string") + ":" +
        extracted["POS"].astype("string") + ":" +
        extracted["REF"].astype("string") + ":" +
        extracted["ALT"].astype("string")
    )
    return sumstats

@with_logging(
    start_to_msg="flip SNPID from CHR:POS:A1:A2 to CHR:POS:A2:A1",
    finished_msg="flipping SNPID",
)
def flip_snpid(sumstats: pd.DataFrame, *, log: Log, verbose: bool = True) -> pd.DataFrame:
    """Swap the two alleles in SNPIDs of the form CHR:POS:A1:A2.

    Only the SNPID column changes; EA, NEA, STATUS and statistics are not touched.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics with a SNPID column.
log : Log
    Logger.
verbose : bool
    Write progress to the log.

Returns
-------
pd.DataFrame
    A new table with flipped SNPIDs.
"""
    if not _has_columns(sumstats, ["SNPID"], function=".flip_snpid()", log=log, verbose=verbose):
        return sumstats
    sumstats = sumstats.copy(deep=False)  # SNPID is written in place below
    snpid = "SNPID"
    log.warning("This function only flips alleles in SNPID without changing EA, NEA, STATUS or any statistics.", verbose=verbose)
    log.write(" -Checking if SNPID is CHR:POS:ATCG_Allele:ATCG_Allele...(separator: - ,: , _)",verbose=verbose)
    is_chrposrefalt = sumstats[snpid].str.match(SNPID_PATTERN_EXTRACT, flags=FLAGS, na=False)

    log.write(" -Flipping {} non-NA fixable SNPIDs...".format(sum(is_chrposrefalt)),verbose=verbose)

    # flip
    parts = sumstats.loc[is_chrposrefalt, snpid].str.extract(SNPID_PATTERN_EXTRACT, flags=FLAGS)
    parts = parts.astype({"CHR":"string", "POS":"string", "NEA":"string", "EA":"string"})
    sumstats.loc[is_chrposrefalt, snpid] = parts["CHR"].str.cat([parts["POS"], parts["EA"], parts["NEA"]], sep=":")

    return sumstats

###############################################################################################################
# 20230128 
@with_logging(
    start_to_msg="remove duplicated/multiallelic variants",
    finished_msg="removing duplicated/multiallelic variants",
)
def remove_dup(
    sumstats: pd.DataFrame,
    *,
    mode: str = "dm",
    keep: Literal["first", "last", "none"] = "first",
    keep_col: Optional[str] = "P",
    remove_na: bool = False,
    keep_ascend: bool = True,
    log: Log,
    verbose: bool = True,
) -> pd.DataFrame:
    """Remove duplicated or multiallelic variants.

    Variants are sorted by ``keep_col`` first, so that the best record of each group is kept,
    then duplicates are identified by SNPID, rsID or CHR/POS/EA/NEA, and multiallelic sites
    by CHR/POS, according to ``mode``.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics.
mode : str
    Deduplication rules, any combination of: 'd' (all duplicate rules: SNPID, rsID and
    CHR/POS/EA/NEA), 's' (SNPID), 'r' (rsID), 'c' (CHR, POS, EA, NEA), 'm' (multiallelic:
    same CHR and POS), 'n' (also remove rows with NA in the columns used).
keep : {'first', 'last', 'none'}
    Which record of a duplicated group to keep; 'none' removes all of them.
keep_col : str, optional
    Column to sort by before removing duplicates; ``None`` keeps the current order.
remove_na : bool
    Remove rows with NA in the columns used for deduplication.
keep_ascend : bool
    Sort ``keep_col`` in ascending order.
log : Log
    Logger.
verbose : bool
    Write progress to the log.

Returns
-------
pd.DataFrame
    A new table without the removed variants, sorted by CHR and POS when ``keep_col`` is set.
"""
    chrom, pos, snpid, ea, nea, rsid = "CHR", "POS", "SNPID", "EA", "NEA", "rsID"
    if keep == "none":
        keep = False

    log.log_operation("Removing mode:{}".format(mode), verbose=verbose)
    if keep_col == "P" and ("P" in sumstats.columns):
        zero_count = (sumstats["P"] == 0).sum()
        if zero_count > 1:
            log.log_operation("Detected {} variants with P=0; converting to MLOG10P and sorting descending".format(zero_count), verbose=verbose)
            sumstats = sumstats.copy(deep=False)  # MLOG10P is added in place below
            status, _ = fill_extreme_mlog10p(sumstats, None, log, verbose=verbose, filled_count=0)
            if status == 1 and ("MLOG10P" in sumstats.columns):
                keep_col = "MLOG10P"
                keep_ascend = False
    # sort the variants using the specified column before removing
    if keep_col is not None : 
        if keep_col in sumstats.columns:
            log.log_operation_start("sort the sumstats using {}".format(keep_col), verbose=verbose)
            sumstats = sumstats.sort_values(by=keep_col, ascending=keep_ascend, kind="mergesort")
        else:
            log.write("Column" + keep_col +" was not detected... skipping... ", verbose=verbose)
    total_number = len(sumstats)  
    
    # remove by duplicated SNPID
    if (snpid in sumstats.columns) and ("d" in mode or "s" in mode):
        log.log_operation_start("remove duplicated variants based on snpid", version=_get_version(), verbose=verbose)
        check_dataframe_shape(sumstats, log, verbose)
        log.write(" -Which variant to keep: ",  keep , verbose=verbose)   
        pre_number =len(sumstats)   
        if snpid in sumstats.columns:
            # keep na and remove duplicated
            sumstats = sumstats.loc[sumstats[snpid].isna() | (~sumstats.duplicated(subset=[snpid], keep=keep)),:]
            after_number=len(sumstats)   
            log.log_variants_removed(pre_number - after_number, reason="based on SNPID", verbose=verbose)
    
    # remove by duplicated rsID
    if (rsid in sumstats.columns) and ("d" in mode or "r" in mode):
        # keep na and remove duplicated
        pre_number =len(sumstats)
        log.log_operation_start("remove duplicated variants based on rsID", verbose=verbose)
        check_dataframe_shape(sumstats, log, verbose)
        sumstats = sumstats.loc[sumstats[rsid].isna() | (~sumstats.duplicated(subset=rsid, keep=keep)),:]
        after_number=len(sumstats)   
        log.log_variants_removed(pre_number - after_number, reason="based on rsID", verbose=verbose)
    
    # remove by duplicated variants by CHR:POS:NEA:EA
    if (chrom in sumstats.columns) and (pos in sumstats.columns) and (nea in sumstats.columns) and (ea in sumstats.columns) and ("d" in mode or "c" in mode):
        log.log_operation_start("remove duplicated variants based on CHR,POS,EA and NEA", verbose=verbose)
        check_dataframe_shape(sumstats, log, verbose)
        log.write(" -Which variant to keep: ",  keep , verbose=verbose)   
        pre_number =len(sumstats)   
        if snpid in sumstats.columns:
            # keep na and remove duplicated
            sumstats = sumstats.loc[(~sumstats[[chrom,pos,ea,nea]].all(axis=1)) | (~sumstats.duplicated(subset=[chrom,pos,ea,nea], keep=keep)),:]
            after_number=len(sumstats)   
            log.log_variants_removed(pre_number - after_number, reason="based on CHR,POS,EA and NEA", verbose=verbose) 
    
    # remove by multiallelic variants by CHR:POS
    if (chrom in sumstats.columns) and (pos in sumstats.columns) and "m" in mode:
        # keep na and remove duplicated
        pre_number =len(sumstats) 
        log.log_operation_start("remove multiallelic variants based on chr:pos", verbose=verbose)    
        check_dataframe_shape(sumstats, log, verbose)
        log.write(" -Which variant to keep: ",  keep , verbose=verbose) 
        sumstats = sumstats.loc[(~sumstats[[chrom,pos]].all(axis=1)) | (~sumstats.duplicated(subset=[chrom,pos], keep=keep)),:]
        after_number=len(sumstats)  
        log.log_variants_removed(pre_number - after_number, reason="multiallelic variants", verbose=verbose)   
    after_number=len(sumstats)   
    
    # resort the coordinates
    log.log_variants_removed(total_number - after_number, reason="in total", verbose=verbose)
    if keep_col is not None : 
        log.write(" -Sort the coordinates based on CHR and POS...", verbose=verbose)
        sumstats = sort_coordinate(sumstats, log=log, verbose=False)
    
    if "n" in mode or remove_na==True:
        # if remove==True, remove NAs
        log.write(" -Removing NAs...", verbose=verbose)
        pre_number =len(sumstats) 
        specified_columns = []
        if "d" in mode:
            if rsid in sumstats.columns: specified_columns.append(rsid)
            if snpid in sumstats.columns: specified_columns.append(snpid)
            if chrom in sumstats.columns: specified_columns.append(chrom)
            if pos in sumstats.columns: specified_columns.append(pos)
            if ea in sumstats.columns: specified_columns.append(ea)
            if nea in sumstats.columns: specified_columns.append(nea)
        if "r" in mode:
            if rsid in sumstats.columns:specified_columns.append(rsid)
        if "s" in mode:
            if snpid in sumstats.columns:specified_columns.append(snpid)
        if "m" in mode:
            if chrom in sumstats.columns:specified_columns.append(chrom)
            if pos in sumstats.columns:specified_columns.append(pos)
        if "c" in mode:
            if chrom in sumstats.columns:specified_columns.append(chrom)
            if pos in sumstats.columns:specified_columns.append(pos)
            if ea in sumstats.columns:specified_columns.append(ea)
            if nea in sumstats.columns:specified_columns.append(nea)
        specified_columns = list(set(specified_columns))
        sumstats = sumstats.loc[~sumstats[specified_columns].isna().any(axis=1),:]
        after_number=len(sumstats) 
        log.log_variants_removed(pre_number - after_number, reason="with NA values in {}".format(specified_columns), verbose=verbose)  

    return sumstats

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
    log.log_variants_with_condition("standardized chromosome notation", n_fixed, verbose=verbose)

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
        log.log_variants_with_condition("fixable chromosome notations", stats["fixable"], verbose=verbose)
        if stats["na"] > 0:
            log.log_variants_with_condition("NA chromosome notations", stats["na"], verbose=verbose)
        if stats["invalid"] > 0:
            log.log_variants_with_condition("invalid chromosome notations", stats["invalid"], verbose=verbose)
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
    except Exception:
        pass

    # Convert POS to integer type
    try:
        log.log_datatype_change("POS", str(sumstats[pos].dtype), "Int64", status="attempt", verbose=verbose)
        sumstats[pos] = sumstats[pos].astype('Int64')
    except Exception:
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
        except Exception:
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

###############################################################################################################    
# 20220514
@with_logging(start_to_msg="fix alleles (EA and NEA)", finished_msg="fixing alleles (EA and NEA)")
def fix_allele(sumstats: pd.DataFrame, *, remove: bool = False, log: Log, verbose: bool = True) -> pd.DataFrame:
    """Validate and standardize allele representations.

    Converts EA and NEA to upper-case categoricals, checks that they contain only A/C/T/G,
    and classifies variants in STATUS as SNPs, indels, normalized or not normalized.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics with EA, NEA and STATUS columns.
remove : bool
    Remove variants with invalid or missing alleles, or with EA equal to NEA.
log : Log
    Logger.
verbose : bool
    Write progress to the log.

Returns
-------
pd.DataFrame
    A new table with standardized alleles.
"""
    if not _has_columns(sumstats, ["EA", "NEA", "STATUS"], function=".fix_allele()", log=log, verbose=verbose):
        return sumstats
    import polars as pl
    from gwaslab.common.frames import to_pandas, to_polars

    ea, nea, status = "EA", "NEA", "STATUS"

    log.log_operation("Converted all bases to string datatype and UPPERCASE", verbose=verbose)
    # Alleles are classified once per category (upper-cased label, non-ACGT flag, length);
    # polars maps the row codes to those classes and computes counts, masks and STATUS.
    ea_codes, ea_labels = _allele_codes(sumstats[ea])
    nea_codes, nea_labels = _allele_codes(sumstats[nea])
    labels = list(dict.fromkeys(list(ea_labels) + list(nea_labels) + ["N"]))  # upper-case, unique
    label_id = {label: i for i, label in enumerate(labels)}
    label_bad = pl.Series([bool(re.search("[^ATCG]", label)) for label in labels], dtype=pl.Boolean)
    label_len = pl.Series([len(label) for label in labels], dtype=pl.Int64)
    n_id = label_id["N"]

    frame = to_polars(pd.DataFrame({"_ea": ea_codes, "_nea": nea_codes,
                                    status: _status_frame_column(sumstats, status)}, copy=False))
    ea_map = {i: label_id[v] for i, v in enumerate(ea_labels)}
    nea_map = {i: label_id[v] for i, v in enumerate(nea_labels)}
    e = pl.col("_ea").replace_strict(ea_map, default=None, return_dtype=pl.Int64)
    n = pl.col("_nea").replace_strict(nea_map, default=None, return_dtype=pl.Int64)
    frame = frame.select(e.alias(ea), n.alias(nea), pl.col(status))

    def bad(col):
        return pl.lit(label_bad).gather(pl.col(col).fill_null(n_id)).fill_null(True) | pl.col(col).is_null()

    frame = frame.with_columns(
        bad(ea).alias("_bad_ea"), bad(nea).alias("_bad_nea"),
        (pl.col(ea).is_null() | pl.col(nea).is_null()).alias("_na"),
        (pl.col(ea) == pl.col(nea)).fill_null(False).alias("_same"),
    )
    all_var_num = frame.height
    counts = frame.select(pl.col("_bad_ea", "_bad_nea", "_na", "_same").sum(),
                          (pl.col("_bad_ea") | pl.col("_bad_nea")).sum().alias("_exclude")).row(0, named=True)
    bad_ea_num, bad_nea_num = counts["_bad_ea"], counts["_bad_nea"]
    eanea_na_num, not_variant_num = counts["_na"], counts["_same"]
    exclude_num = counts["_exclude"]

    # Check if all counts are 0 - if so, skip individual logs and add summary message
    if bad_ea_num == 0 and bad_nea_num == 0 and eanea_na_num == 0 and not_variant_num == 0:
        log.write(" -All variants have valid alleles (EA and NEA are A/C/T/G, not NA, and different).", verbose=verbose)
    else:
        log.log_variants_with_condition("bad EA", bad_ea_num, verbose=verbose)
        log.log_variants_with_condition("bad NEA", bad_nea_num, verbose=verbose)
        log.log_variants_with_condition("NA for EA or NEA", eanea_na_num, verbose=verbose)
        log.log_variants_with_condition("same EA and NEA", not_variant_num, verbose=verbose)

    for col, flag, label in ((ea, "_bad_ea", "EA"), (nea, "_bad_nea", "NEA")):
        # categorical NA iterates as nan in pandas
        ids = frame.filter(pl.col(flag))[col].head(5).to_list()
        examples = set(np.nan if v is None else labels[v] for v in ids)
        if len(examples) > 0:
            log.write(" -A look at the non-ATCG {}:".format(label), examples, "...", verbose=verbose)

    good = ~pl.col("_bad_ea") & ~pl.col("_bad_nea")
    fixed = ~pl.col("_bad_ea") | ~pl.col("_bad_nea")
    invalid = pl.col("_bad_ea") | pl.col("_bad_nea") | pl.col("_same")
    keep = None
    if remove == True:
        good_eanea_num = int(frame.select(good.sum()).item())
        log.log_variants_removed(all_var_num - good_eanea_num, reason="with NA alleles or alleles that contain bases other than A/C/T/G", verbose=verbose)
        good_eanea_notsame_num = int(frame.select((good & ~pl.col("_same")).sum()).item())
        log.log_variants_removed(good_eanea_num - good_eanea_notsame_num, reason="with same allele for EA and NEA", verbose=verbose)
        keep = good & ~pl.col("_same")
    else:
        frame = frame.with_columns(pl.col(ea, nea).fill_null(n_id))
        if exclude_num > 0:
            log.write(" -Detected "+str(exclude_num)+" variants with alleles that contain bases other than A/C/T/G .", verbose=verbose)

    ea_len = pl.lit(label_len).gather(pl.col(ea).fill_null(n_id))
    nea_len = pl.lit(label_len).gather(pl.col(nea).fill_null(n_id))
    is_snp = (ea_len == 1) & (nea_len == 1)
    is_indel = ea_len != nea_len
    is_not_normalized = (ea_len > 1) & (nea_len > 1)
    # normalized = indel AND (one length is 1 and the other is > 1)
    is_normalized = is_indel & ((ea_len == 1) & (nea_len > 1) | (ea_len > 1) & (nea_len == 1))

    # STATUS digit 5, in the same order as the pandas implementation
    frame = _pl_status_steps(frame, [
        (invalid, 5, "9", "6"), (pl.col("_na"), 5, "9", "7"),
        (fixed & is_not_normalized, 5, "9", "5"), (fixed & is_snp, 5, "9", "0"),
        (fixed & is_indel, 5, "9", "4"), (fixed & is_normalized, 5, "4", "3")], status)
    keep_np = None
    if keep is not None:
        frame = frame.with_columns(keep.alias("_keep"))
        keep_np = frame["_keep"].to_numpy()
        frame = frame.filter(pl.col("_keep"))
    present = pl.concat([frame[ea], frame[nea]]).drop_nulls().unique().to_list()
    categories = set(labels[i] for i in present) | set("N")

    status_new = _status_back(to_pandas(frame.select(status), nullable_int=True)[status], sumstats[status])
    ea_cat = _upper_categorical(sumstats[ea], categories)
    nea_cat = _upper_categorical(sumstats[nea], categories)
    result = sumstats.copy(deep=False)
    if keep_np is not None:
        result = result.loc[keep_np]
        ea_cat, nea_cat = ea_cat[keep_np], nea_cat[keep_np]
    else:
        ea_cat, nea_cat = ea_cat.fillna("N"), nea_cat.fillna("N")
    result[status] = status_new.array
    result[ea] = ea_cat
    result[nea] = nea_cat
    return result


def _allele_codes(series: pd.Series):
    """Row codes (-1 for NA) and the upper-cased label of every code."""
    if isinstance(series.dtype, pd.CategoricalDtype):
        codes, cats = series.cat.codes.to_numpy(), series.cat.categories
    else:
        codes, cats = pd.factorize(series, use_na_sentinel=True)
    labels = pd.Index(cats).astype("string").str.upper().tolist()
    return codes, labels


def _upper_categorical(series: pd.Series, categories: set) -> pd.Categorical:
    """Upper-cased alleles as a Categorical over ``categories`` (recoded at category level)."""
    upper = categorical_str_upper(series)
    if not isinstance(upper.dtype, pd.CategoricalDtype):
        upper = upper.astype("category")
    return pd.Categorical(upper.array, categories=categories)

###############################################################################################################   
# 20220721

@with_logging(start_to_msg="normalize indels", finished_msg="normalizing indels")
def normalize_allele(
    sumstats: pd.DataFrame,
    *,
    chunk: int = 3000000,
    threads: int = 1,
    log: Log,
    verbose: bool = True,
) -> pd.DataFrame:
    """Normalize indels by parsimony and left alignment.

    Removes common suffixes and prefixes shared by EA and NEA and shifts POS accordingly
    (VCF normalization), for variants whose STATUS marks them as indels or not normalized.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics with POS, EA, NEA and STATUS columns.
chunk : int
    Number of variants processed per chunk.
threads : int
    Number of processes; one process is used below 100,000 variants.
log : Log
    Logger.
verbose : bool
    Write progress to the log.

Returns
-------
pd.DataFrame
    A new table with normalized alleles.
"""
    if not _has_columns(sumstats, ["POS", "EA", "NEA", "STATUS"], function=".normalize_allele()", log=log, verbose=verbose):
        return sumstats
    snpid, rsid, pos, nea, ea, status = "SNPID", "rsID", "POS", "NEA", "EA", "STATUS"

    # digit 5 in [4,5]
    variants_to_check = status_match(sumstats[status], 5, [4, 5])
    # Performance optimization: Compute sum once and reuse
    variants_to_check_num = variants_to_check.sum()
    if variants_to_check_num == 0:
        log.write(" -No available variants to normalize..", verbose=verbose)
        return sumstats
    ###############################################################################################################
    # Performance optimization: Extract subset once and reuse
    variants_subset = sumstats.loc[variants_to_check, [pos, nea, ea, status]]
    
    # Use vectorized fast normalization (previously mode="v")
    if variants_to_check_num < 100000:
        threads=1  
    if threads==1:
        normalized_pd, changed_index = fastnormalizeallele(variants_subset, pos=pos, nea=nea, ea=ea, status=status, chunk=chunk, log=log, verbose=verbose)
    else:
        map_func = partial(fastnormalizeallele, pos=pos, nea=nea, ea=ea, status=status)
        df_split = _df_split(variants_subset, threads)
        with Pool(threads) as pool:
            results = pool.map(map_func,df_split)
        normalized_pd = pd.concat([i[0] for i in results])
        changed_index = np.concatenate([i[1] for i in results])
        del results
        gc.collect()
    ###############################################################################################################
    try:
        # Performance optimization: changed_index may not align with sumstats index, use it directly
        changed_num = len(changed_index)
        if changed_num>0:
            # Get example variants from the changed_index (which are indices from variants_subset)
            # Map back to original sumstats indices
            if hasattr(changed_index, '__len__') and len(changed_index) > 0:
                variant_indices = variants_subset.index[changed_index]
                if len(variant_indices) > 0:
                    example_sumstats = sumstats.loc[variant_indices[:5], :]  # Get first 5 examples
                    if snpid in example_sumstats.columns:
                        before_normalize_id = example_sumstats[snpid]
                    elif rsid in example_sumstats.columns:
                        before_normalize_id = example_sumstats[rsid]
                    else:
                        before_normalize_id = example_sumstats.index
                    
                    log.write(" -Not normalized allele IDs:",end="", verbose=verbose)
                    for i in before_normalize_id.values:
                        log.write(i,end=" ",show_time=False)
                    log.write("... \n",end="",show_time=False, verbose=verbose) 
                
                    log.write(" -Not normalized allele:",end="", verbose=verbose)
                    for i in example_sumstats[[ea,nea]].values:
                        log.write(i,end="",show_time=False, verbose=verbose)
                    log.write("... \n",end="",show_time=False, verbose=verbose)     
            log.write(" -Modified "+str(changed_num) +" variants according to parsimony and left alignment principal.", verbose=verbose)
        else:
            log.write(" -All variants are already normalized..", verbose=verbose)
    except (KeyError, IndexError, TypeError):
        pass
    
    # Performance optimization: Compute categories more efficiently by combining sets in one operation
    categories = set(sumstats[ea]) | set(sumstats[nea]) | set(normalized_pd[ea]) | set(normalized_pd[nea])
    categories = {x for x in categories if pd.notna(x)}
    sumstats = sumstats.copy(deep=False)  # POS, EA, NEA and STATUS are written in place below
    sumstats[ea] = pd.Categorical(sumstats[ea], categories=categories) 
    sumstats[nea] = pd.Categorical(sumstats[nea], categories=categories) 
    sumstats.loc[variants_to_check,[pos,nea,ea,status]] = normalized_pd.values
    
    # Optimize POS conversion: check dtype first, then convert only if needed
    if sumstats[pos].dtype.name != 'Int64':
        try:
            sumstats[pos] = sumstats[pos].astype('Int64')
        except (ValueError, TypeError):
            sumstats[pos] = np.floor(pd.to_numeric(sumstats[pos], errors='coerce')).astype('Int64')

    return sumstats

def fastnormalizeallele(insumstats: pd.DataFrame, pos: str = "POS", nea: str = "NEA", ea: str = "EA", status: str = "STATUS", chunk: int = 3000000, log: Optional[Log] = None, verbose: bool = False) -> Tuple[pd.DataFrame, np.ndarray]:
    if log is None:  # worker processes of normalize_allele get no logger
        log = Log()
    log.write(" -Number of variants to check:{}".format(len(insumstats)), verbose=verbose)
    log.write(" -Chunk size:{}".format(chunk), verbose=verbose)
    log.write(" -Processing in chunks:",end="", verbose=verbose)
    # Performance optimization: Convert to string once before loop instead of every iteration
    insumstats[nea] = categorical_safe_str(insumstats[nea])
    insumstats[ea] = categorical_safe_str(insumstats[ea])
    # Performance optimization: Use list to collect indices, then concatenate once (O(n) instead of O(n²))
    changed_index_list = []
    num_chunks = len(insumstats) // chunk + 1
    for part_n in range(num_chunks):
        log.write(part_n, end=" ",show_time=False, verbose=verbose)
        chunk_slice = slice(part_n * chunk, (part_n + 1) * chunk)
        insumstats.iloc[chunk_slice, :], changed_index_single = normalizae_chunk(
            insumstats.iloc[chunk_slice, :].copy(), pos=pos, nea=nea, ea=ea, status=status
        )
        changed_index_list.append(changed_index_single)
    # Performance optimization: Concatenate once at the end
    changed_index = np.concatenate(changed_index_list) if changed_index_list else np.array([], dtype=int)
    log.write("\n",end="",show_time=False, verbose=verbose)   
    return insumstats, changed_index

def normalizae_chunk(sumstats: pd.DataFrame, pos: str = "POS", nea: str = "NEA", ea: str = "EA", status: str = "STATUS") -> Tuple[pd.DataFrame, np.ndarray]:
    """Normalize indels in a chunk by removing common suffixes and prefixes.
    Optimized version using vectorized pandas operations.
"""
    # Early exit if empty
    if len(sumstats) == 0:
        return sumstats, np.array([], dtype=int)
    
    # Pre-compute boolean masks and lengths
    is_same = sumstats[nea] == sumstats[ea]
    nea_len = categorical_str_len(sumstats[nea])
    ea_len = categorical_str_len(sumstats[ea])
    is_normalized = ((nea_len == 1) | (ea_len == 1)) & (~is_same)
    
    # Early exit if all are already normalized
    if is_normalized.all():
        sumstats.loc[is_normalized, status] = vchange_status(sumstats.loc[is_normalized, status], 5, "4", "0")
        sumstats.loc[is_same, status] = vchange_status(sumstats.loc[is_same, status], 5, "4", "3")
        return sumstats, np.array([], dtype=int)
    
    # Track changed variants
    changed = pd.Series(False, index=sumstats.index, dtype=bool)
    
    # Right side - remove common suffixes
    max_length = max(nea_len.max(), ea_len.max()) if len(sumstats) > 0 else 0
    
    for i in range(1, max_length):
        # Use vectorized string operations - more efficient than individual string access
        is_pop = (sumstats[nea].str[-1] == sumstats[ea].str[-1]) & (~is_normalized)
        is_pop_num = is_pop.sum()
        if is_pop_num == 0:
            break
        
        if i == 1:
            changed |= is_pop
        
        # Update lengths incrementally
        nea_len[is_pop] = nea_len[is_pop] - 1
        ea_len[is_pop] = ea_len[is_pop] - 1
        
        # Vectorized string slicing - pandas handles this efficiently
        sumstats.loc[is_pop, nea] = sumstats.loc[is_pop, nea].str[:-1]
        sumstats.loc[is_pop, ea] = sumstats.loc[is_pop, ea].str[:-1]
        
        # Update is_normalized mask using cached lengths
        is_normalized = ((nea_len == 1) | (ea_len == 1)) & (~is_same)
    
    # Left side - remove common prefixes and adjust position
    max_length = max(nea_len.max(), ea_len.max()) if len(sumstats) > 0 else 0
    
    for i in range(1, max_length):
        # Use vectorized string operations
        is_pop = (sumstats[nea].str[0] == sumstats[ea].str[0]) & (~is_normalized)
        is_pop_num = is_pop.sum()
        if is_pop_num == 0:
            break
        
        if i == 1:
            changed |= is_pop
        
        # Vectorized string slicing and position update
        sumstats.loc[is_pop, nea] = sumstats.loc[is_pop, nea].str[1:]
        sumstats.loc[is_pop, ea] = sumstats.loc[is_pop, ea].str[1:]
        sumstats.loc[is_pop, pos] = sumstats.loc[is_pop, pos] + 1
        
        # Update lengths incrementally
        nea_len[is_pop] = nea_len[is_pop] - 1
        ea_len[is_pop] = ea_len[is_pop] - 1
        
        # Update is_normalized mask using cached lengths
        is_normalized = ((nea_len == 1) | (ea_len == 1)) & (~is_same)
    
    # Update status
    # Update variants that were previously classified as indel (digit 5 = 4) to SNP (0) or normalized indel (3)
    sumstats.loc[is_normalized, status] = vchange_status(sumstats.loc[is_normalized, status], 5, "4", "0")
    sumstats.loc[is_same, status] = vchange_status(sumstats.loc[is_same, status], 5, "4", "3")
    # Also update variants that were previously classified as not normalized (digit 5 = 5) to normalized indel (3)
    # This handles cases where variants like AT/GT get normalized to A/G
    # Note: These variants get status 3 (normalized indel) even if they become SNPs after normalization,
    # because they were originally not normalized and got normalized
    sumstats.loc[is_normalized, status] = vchange_status(sumstats.loc[is_normalized, status], 5, "5", "3")
    
    # Return changed indices
    changed_index = sumstats.index[changed]
    return sumstats, changed_index.values

###############################################################################################################
# 20220426
def get_reverse_complementary_allele(a: str) -> str:
    from gwaslab.algorithm.allele.complement import reverse_complement
    return reverse_complement(a)

def flip_direction(series: pd.Series) -> pd.Series:
    """Flip direction string by swapping '+' and '-' characters (vectorized).
    
    Converts '+' to '-' and '-' to '+', while preserving '?' and other characters.
    This is used to flip the direction of effect when alleles are swapped.
    
Parameters
----------
series : pd.Series
    Series of direction strings to flip (e.g., "++-?", "+-+", etc.)
Returns
-------
pd.Series
    Series with flipped direction strings (e.g., "--+?", "-+-", etc.)
"""
    # Use vectorized string operations with translate for maximum performance
    # Create translation table once and apply to all values
    translation_table = str.maketrans("+-", "-+")
    return categorical_safe_str(series).apply(lambda x: x.translate(translation_table) if pd.notna(x) else x)

def flip_by_swap(sumstats: pd.DataFrame, matched_index: pd.Series, log: Log, verbose: bool) -> pd.DataFrame:
    """Swap NEA and EA columns for matched variants.
"""
    # Early exit if no matches
    if not matched_index.any():
        return sumstats
    
    if ("NEA" in sumstats.columns) and ("EA" in sumstats.columns):
        log.write(" -Swapping column: NEA <=> EA...", verbose=verbose) 
        # Efficient swap using values to avoid index alignment issues
        sumstats.loc[matched_index, ['NEA', 'EA']] = sumstats.loc[matched_index, ['EA', 'NEA']].values
    return sumstats

def flip_by_inverse(sumstats: pd.DataFrame, matched_index: pd.Series, log: Log, verbose: bool, cols: Optional[List[str]] = None, factor: float = 1) -> pd.DataFrame:
    """Flip ratio statistics (OR, HR) by taking inverse (1/x) for matched variants.
"""
    # Early exit if no matches
    if not matched_index.any():
        return sumstats
    
    # Cache column checks
    has_or = "OR" in sumstats.columns
    has_or_95l = "OR_95L" in sumstats.columns
    has_or_95u = "OR_95U" in sumstats.columns
    has_hr = "HR" in sumstats.columns
    has_hr_95l = "HR_95L" in sumstats.columns
    has_hr_95u = "HR_95U" in sumstats.columns
    
    if has_or:
        log.write(" -Flipping column: OR = 1 / OR...", verbose=verbose) 
        sumstats.loc[matched_index, "OR"] = factor / sumstats.loc[matched_index, "OR"].values
    
    if has_or_95l and has_or_95u:
        log.write(" -Flipping column: OR_95U = 1 / OR_95L...", verbose=verbose)
        log.write(" -Flipping column: OR_95L = 1 / OR_95U...", verbose=verbose)
        original_or_95l = sumstats.loc[matched_index, "OR_95L"].values
        original_or_95u = sumstats.loc[matched_index, "OR_95U"].values
        sumstats.loc[matched_index, "OR_95U"] = factor / original_or_95l
        sumstats.loc[matched_index, "OR_95L"] = factor / original_or_95u
    elif has_or_95l:
        log.write(" -Flipping column: OR_95U = 1 / OR_95L...", verbose=verbose)
        sumstats.loc[matched_index, "OR_95U"] = factor / sumstats.loc[matched_index, "OR_95L"].values
    elif has_or_95u:
        log.write(" -Flipping column: OR_95L = 1 / OR_95U...", verbose=verbose)
        sumstats.loc[matched_index, "OR_95L"] = factor / sumstats.loc[matched_index, "OR_95U"].values
    
    if has_hr:
        log.write(" -Flipping column: HR = 1 / HR...", verbose=verbose) 
        sumstats.loc[matched_index, "HR"] = factor / sumstats.loc[matched_index, "HR"].values
    
    if has_hr_95l and has_hr_95u:
        log.write(" -Flipping column: HR_95U = 1 / HR_95L...", verbose=verbose)
        log.write(" -Flipping column: HR_95L = 1 / HR_95U...", verbose=verbose)
        original_hr_95l = sumstats.loc[matched_index, "HR_95L"].values
        original_hr_95u = sumstats.loc[matched_index, "HR_95U"].values
        sumstats.loc[matched_index, "HR_95U"] = factor / original_hr_95l
        sumstats.loc[matched_index, "HR_95L"] = factor / original_hr_95u
    elif has_hr_95l:
        log.write(" -Flipping column: HR_95U = 1 / HR_95L...", verbose=verbose)
        sumstats.loc[matched_index, "HR_95U"] = factor / sumstats.loc[matched_index, "HR_95L"].values
    elif has_hr_95u:
        log.write(" -Flipping column: HR_95L = 1 / HR_95U...", verbose=verbose)
        sumstats.loc[matched_index, "HR_95L"] = factor / sumstats.loc[matched_index, "HR_95U"].values
    
    return sumstats

def flip_by_subtract(sumstats: pd.DataFrame, matched_index: pd.Series, log: Log, verbose: bool, cols: Optional[List[str]] = None, factor: float = 1) -> pd.DataFrame:
    """Flip frequency statistics (EAF) by subtracting from factor (1 - EAF) for matched variants.
"""
    # Early exit if no matches
    if not matched_index.any():
        return sumstats
    
    if "EAF" in sumstats.columns:
        log.write(" -Flipping column: EAF = 1 - EAF...", verbose=verbose) 
        sumstats.loc[matched_index, "EAF"] = factor - sumstats.loc[matched_index, "EAF"].values
    return sumstats

def flip_by_sign(sumstats: pd.DataFrame, matched_index: pd.Series, log: Log, verbose: bool, cols: Optional[List[str]] = None) -> pd.DataFrame:
    """Flip sign of effect size statistics (BETA, Z, T) and swap confidence intervals for matched variants.
"""
    # Early exit if no matches
    if not matched_index.any():
        return sumstats
    
    # Cache column checks
    has_beta = "BETA" in sumstats.columns
    has_beta_95l = "BETA_95L" in sumstats.columns
    has_beta_95u = "BETA_95U" in sumstats.columns
    has_z = "Z" in sumstats.columns
    has_t = "T" in sumstats.columns
    has_direction = "DIRECTION" in sumstats.columns
    
    if has_beta:
        log.write(" -Flipping column: BETA = - BETA...", verbose=verbose) 
        sumstats.loc[matched_index, "BETA"] = -sumstats.loc[matched_index, "BETA"].values
    
    if has_beta_95l:
        log.write(" -Flipping column: BETA_95U = - BETA_95L...", verbose=verbose) 
        sumstats.loc[matched_index, "BETA_95U"] = -sumstats.loc[matched_index, "BETA_95L"].values
    
    if has_beta_95u:
        log.write(" -Flipping column: BETA_95L = - BETA_95U...", verbose=verbose) 
        sumstats.loc[matched_index, "BETA_95L"] = -sumstats.loc[matched_index, "BETA_95U"].values
    
    if has_z:
        log.write(" -Flipping column: Z = - Z...", verbose=verbose) 
        sumstats.loc[matched_index, "Z"] = -sumstats.loc[matched_index, "Z"].values
    
    if has_t:
        log.write(" -Flipping column: T = - T...", verbose=verbose) 
        # Bug fix: was assigning to "Z" instead of "T"
        sumstats.loc[matched_index, "T"] = -sumstats.loc[matched_index, "T"].values
    
    if has_direction:
        log.write(" -Flipping column: DIRECTION +-?0 <=> -+?0 ...", verbose=verbose) 
        # Use vectorized flip_direction function
        sumstats.loc[matched_index, "DIRECTION"] = flip_direction(sumstats.loc[matched_index, "DIRECTION"])
    
    return sumstats

@with_logging(
    start_to_msg="adjust statistics based on STATUS code",
    finished_msg="adjusting statistics based on STATUS code",
)
def flip_allele_stats(sumstats: pd.DataFrame, *, log: Log, verbose: bool = True) -> pd.DataFrame:
    """Flip alleles and allele-specific statistics as recorded in STATUS.

    Run after checking alleles against a reference. Handles reverse complements of SNPs,
    swapped REF/ALT, standardized indels and palindromic SNPs on the reverse strand: EA/NEA
    are swapped and BETA, Z, T, DIRECTION, EAF, OR and HR (with confidence intervals) are
    adjusted, then STATUS records the flip.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics with a STATUS column.
log : Log
    Logger.
verbose : bool
    Write progress to the log.

Returns
-------
pd.DataFrame
    A new table with flipped alleles and statistics.
"""
    if not _has_columns(sumstats, ["STATUS"], function=".flip_allele_stats()", log=log, verbose=verbose):
        return sumstats
    sumstats = sumstats.copy(deep=False)  # alleles, statistics and STATUS are written in place below
    status = "STATUS"

    # Cache column checks for performance
    has_nea_ea = ("NEA" in sumstats.columns) and ("EA" in sumstats.columns)
    
    if_stats_flipped = False
    
    ###################get reverse complementary####################
    # Use status_match for integer status codes (digit 6, values 4 or 5)
    matched_index = status_match(sumstats[status], 6, [4, 5])
    matched_count = matched_index.sum()
    if matched_count > 0:
        log.log_operation_start("convert alleles to reverse complement for SNPs with status xxxxx[45]x", version=_get_version(), verbose=verbose) 
        log.write(f" -Flipping {matched_count:,} variants...", verbose=verbose) 
        if has_nea_ea:
            log.log_operation("Converting to reverse complement: EA and NEA", verbose=verbose) 
            # Vectorized reverse complement conversion
            matched_subset = sumstats.loc[matched_index, ['NEA', 'EA']]
            reverse_complement_nea = matched_subset['NEA'].apply(get_reverse_complementary_allele)
            reverse_complement_ea = matched_subset['EA'].apply(get_reverse_complementary_allele)
            
            # Convert to strings once to avoid categorical dtype conflicts when assigning
            reverse_complement_nea = categorical_safe_str(reverse_complement_nea)
            reverse_complement_ea = categorical_safe_str(reverse_complement_ea)

            # Extend categories from index metadata (avoid full-column string materialization)
            if isinstance(sumstats['EA'].dtype, pd.CategoricalDtype):
                existing_cats = set(sumstats['EA'].cat.categories) | set(sumstats['NEA'].cat.categories)
            else:
                existing_cats = set(sumstats['EA'].dropna().unique()) | set(sumstats['NEA'].dropna().unique())

            categories = (
                existing_cats
                | set(reverse_complement_nea.unique())
                | set(reverse_complement_ea.unique())
            )
            categories = {c for c in categories if pd.notna(c) and c not in ('nan', '<NA>', 'None')}

            for col in ('EA', 'NEA'):
                if isinstance(sumstats[col].dtype, pd.CategoricalDtype):
                    new_cats = [c for c in categories if c not in sumstats[col].cat.categories]
                    if new_cats:
                        sumstats[col] = sumstats[col].cat.add_categories(new_cats)
                else:
                    sumstats[col] = pd.Categorical(sumstats[col], categories=sorted(categories))

            sumstats.loc[matched_index, 'NEA'] = reverse_complement_nea
            sumstats.loc[matched_index, 'EA'] = reverse_complement_ea
            sumstats.loc[matched_index, status] = vchange_status(sumstats.loc[matched_index, status], 6, "4", "2")
            log.write(" -Changed the status for flipped variants : xxxxx4x -> xxxxx2x", verbose=verbose)
        if_stats_flipped = True
    
    ###################flip ref####################
    # digit 6 in [3,5]
    matched_index = status_match(sumstats[status], 6, [3, 5])
    matched_count = matched_index.sum()
    if matched_count > 0:
        log.write(f"Start to flip allele-specific stats for SNPs with status xxxxx[35]x: ALT->EA , REF->NEA ...{_get_version()}", verbose=verbose) 
        log.write(f" -Flipping {matched_count:,} variants...", verbose=verbose) 
        
        flip_by_swap(sumstats, matched_index, log, verbose)
        flip_by_sign(sumstats, matched_index, log, verbose, cols=None)
        flip_by_subtract(sumstats, matched_index, log, verbose, cols=None, factor=1)
        flip_by_inverse(sumstats, matched_index, log, verbose, cols=None, factor=1)
        
        #change status    
        log.write(" -Changed the status for flipped variants : xxxxx[35]x -> xxxxx[12]x", verbose=verbose) 
        sumstats.loc[matched_index, status] = vchange_status(sumstats.loc[matched_index, status], 6, "35", "12")
        if_stats_flipped = True
        
    ###################flip ref for undistingushable indels####################
    # Pattern: xxxx[123][67]6 means digit 5 in [1,2,3] AND digit 6 in [6,7] AND digit 7 = 6
    # Use status_match to ensure all conditions are met (more reliable than regex pattern)
    digit_5_match = status_match(sumstats[status], 5, [1, 2, 3])
    digit_6_match = status_match(sumstats[status], 6, [6, 7])
    digit_7_match = status_match(sumstats[status], 7, [6])
    matched_index = digit_5_match & digit_6_match & digit_7_match
    matched_count = matched_index.sum()
    if matched_count > 0:
        log.write(f"Start to flip allele-specific stats for standardized indels with status xxxx[123][67][6]: ALT->EA , REF->NEA...{_get_version()}", verbose=verbose) 
        log.write(f" -Flipping {matched_count:,} variants...", verbose=verbose) 
        
        flip_by_swap(sumstats, matched_index, log, verbose)
        flip_by_sign(sumstats, matched_index, log, verbose, cols=None)
        flip_by_subtract(sumstats, matched_index, log, verbose, cols=None, factor=1)
        flip_by_inverse(sumstats, matched_index, log, verbose, cols=None, factor=1)
        
        #change status    
        log.write(" -Changed the status for flipped variants xxxx[123][67]6 -> xxxx[123][67]4", verbose=verbose) 
        sumstats.loc[matched_index, status] = vchange_status(sumstats.loc[matched_index, status], 7, "6", "4")
        if_stats_flipped = True
    
    ###################flip statistics for reverse strand panlindromic variants####################
    # Pattern: xxxxx[012]5 means digit 6 in [0,1,2] AND digit 7 = 5
    # Use status_match to ensure both conditions are met (more reliable than regex pattern with literal digits)
    digit_6_match = status_match(sumstats[status], 6, [0, 1, 2])
    digit_7_match = status_match(sumstats[status], 7, [5])
    matched_index = digit_6_match & digit_7_match
    matched_count = matched_index.sum()
    if matched_count > 0:
        log.write(f"Start to flip allele-specific stats for palindromic SNPs with status xxxxx[12]5: (-)strand <=> (+)strand...{_get_version()}", verbose=verbose) 
        log.write(f" -Flipping {matched_count:,} variants...", verbose=verbose) 

        flip_by_sign(sumstats, matched_index, log, verbose, cols=None)
        flip_by_subtract(sumstats, matched_index, log, verbose, cols=None, factor=1)
        flip_by_inverse(sumstats, matched_index, log, verbose, cols=None, factor=1)
        
        #change status    
        log.write(" -Changed the status for flipped variants:  xxxxx[012]5: ->  xxxxx[012]2", verbose=verbose) 
        sumstats.loc[matched_index, status] = vchange_status(sumstats.loc[matched_index, status], 7, "5", "2")
        if_stats_flipped = True

    if not if_stats_flipped:
        log.write(" -No statistics have been changed.", verbose=verbose)
    
    return sumstats


###############################################################################################################
# 20220426
@with_logging(start_to_msg="sort the genome coordinates", finished_msg="sorting coordinates")
def sort_coordinate(sumstats: pd.DataFrame, *, reindex: bool = True, log: Log, verbose: bool = True) -> pd.DataFrame:
    """Sort variants by genomic coordinates (CHR, then POS).

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics with CHR and POS columns.
reindex : bool
    Reset the index to 0..n-1 after sorting.
log : Log
    Logger.
verbose : bool
    Write progress to the log.

Returns
-------
pd.DataFrame
    A new, sorted table.
"""
    if not _has_columns(sumstats, ["CHR", "POS"], function=".sort_coordinate()", log=log, verbose=verbose):
        return sumstats
    chrom, pos = "CHR", "POS"
    if sumstats[pos].dtype != "Int64":
        try:
            log.log_datatype_change("POS", str(sumstats[pos].dtype), "Int64", status="attempt", verbose=verbose)
            sumstats = sumstats.assign(**{pos: np.floor(pd.to_numeric(sumstats[pos], errors='coerce')).astype('Int64')})
        except (TypeError, ValueError):
            pass
    order = _row_order(sumstats[[chrom, pos]])
    out = sumstats.take(order)
    if reindex:
        out = out.reset_index(drop=True)
    return out


def _row_order(keys: pd.DataFrame, *, descending: bool = False) -> np.ndarray:
    """Stable row order by the key columns, NA last within each key, as pandas sorts (polars)."""
    from gwaslab.common.frames import to_polars

    keys = keys.copy(deep=False)
    for col in keys.columns:
        if isinstance(keys[col].dtype, pd.CategoricalDtype):
            # pandas orders categoricals by category position
            keys[col] = keys[col].cat.codes.where(keys[col].notna()).astype("Int64")
    frame = to_polars(_polars_safe_keys(keys)).with_row_index("_row")
    ordered = frame.sort(list(keys.columns), descending=descending, nulls_last=True, maintain_order=True)
    return ordered["_row"].to_numpy()


def _polars_safe_keys(keys: pd.DataFrame) -> pd.DataFrame:
    """Key columns polars can take: object columns become Arrow strings."""
    obj = [c for c in keys.columns if keys[c].dtype == object]
    if not obj:
        return keys
    return keys.astype({c: "string[pyarrow]" for c in obj})

###############################################################################################################
# 20230430 added HR HR_95 BETA_95 N_CASE N_CONTROL
@with_logging(start_to_msg="reorder the columns", finished_msg="reordering the columns")
def sort_column(sumstats: pd.DataFrame, *, order: Optional[List[str]] = None, log: Log, verbose: bool = True) -> pd.DataFrame:
    """Reorder columns: reserved GWAS columns in the standard order, then all others.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics.
order : list of str, optional
    Column order to use instead of the default reserved-column order.
log : Log
    Logger.
verbose : bool
    Write progress to the log.

Returns
-------
pd.DataFrame
    A new table with reordered columns.
"""
    if order is None:
        order = DEFAULT_COLUMN_ORDER
    order_set = set(order)
    sumstats_columns_set = set(sumstats.columns)
    output_columns = [col for col in order if col in sumstats_columns_set]
    output_columns.extend([col for col in sumstats.columns if col not in order_set])
    log.write(" -Reordering columns to    :", ",".join(output_columns), verbose=verbose)
    return sumstats[output_columns]


###############################################################################################################
def _df_split(dataframe: pd.DataFrame, n: int) -> List[pd.DataFrame]:
    k, m = divmod(len(dataframe), n)
    return [dataframe.iloc[i*k+min(i, m):(i+1)*k+min(i+1, m)] for i in range(n)]
