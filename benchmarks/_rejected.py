"""Rejected polars candidates (ARCHITECTURE.md §7.1 gate), kept so the benchmark is reproducible.

``remove_dup_polars``: duplicate masks computed with polars on the key columns, applied by
pandas so the intermediate tables logged by ``check_dataframe_shape`` stay identical. The row
takes are the same as in pandas and dominate, so the speedup stays near 2x while the key
frames add memory (V5_PLAN.md step 8). Output is identical to ``qc.fix_sumstats.remove_dup``.

``normalize_allele_polars``: indel mask and trimming in polars. The frame matches
``qc.fix_sumstats.normalize_allele``; the log is abridged (no chunk progress or examples).
"""
from typing import Literal, Optional

import pandas as pd

from gwaslab.common.decorators import with_logging
from gwaslab.common.log import Log
from gwaslab.common.version import _get_version
from gwaslab.qc.fill import fill_extreme_mlog10p
from gwaslab.qc.fix_sumstats import _polars_safe_keys, _row_order, sort_coordinate
from gwaslab.schema.dtypes import check_dataframe_shape


def _pl_not_duplicated(expr, keep):
    """polars twin of ``~DataFrame.duplicated(keep=keep)`` (nulls compare equal)."""
    if keep == "first":
        return expr.is_first_distinct()
    if keep == "last":
        return expr.is_last_distinct()
    return ~expr.is_duplicated()


def _pl_any_falsy(frame, cols):
    """polars twin of ``~df[cols].all(axis=1)``: a 0 or "" in any column; NA is skipped."""
    import polars as pl

    out = pl.lit(False)
    for col in cols:
        dtype = frame.schema[col]
        c = pl.col(col)
        if dtype == pl.Boolean:
            falsy = ~c
        elif dtype.is_numeric():
            falsy = c == 0
        else:
            falsy = c.cast(pl.String) == ""
        out = out | falsy.fill_null(False)
    return out


@with_logging(
    start_to_msg="remove duplicated/multiallelic variants",
    finished_msg="removing duplicated/multiallelic variants",
)
def remove_dup_polars(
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
    # The duplicate masks are computed with polars on the key columns; pandas applies them so
    # that the intermediate tables (logged by check_dataframe_shape) are the same as before.
    import polars as pl
    from gwaslab.common.frames import to_polars

    key_cols = [c for c in dict.fromkeys([snpid, rsid, chrom, pos, ea, nea]) if c in sumstats.columns]
    keys = to_polars(_polars_safe_keys(sumstats[key_cols])) if key_cols else None

    # sort the variants using the specified column before removing
    if keep_col is not None :
        if keep_col in sumstats.columns:
            log.log_operation_start("sort the sumstats using {}".format(keep_col), verbose=verbose)
            order = _row_order(sumstats[[keep_col]], descending=not keep_ascend)
            sumstats = sumstats.take(order)
            if keys is not None:
                keys = keys[order]
        else:
            log.write("Column" + keep_col +" was not detected... skipping... ", verbose=verbose)
    total_number = len(sumstats)

    def _apply(keep_expr):
        nonlocal sumstats, keys
        mask = keys.select(keep_expr).to_series()
        keys = keys.filter(mask)
        sumstats = sumstats.loc[mask.to_numpy(), :]

    # remove by duplicated SNPID
    if (snpid in sumstats.columns) and ("d" in mode or "s" in mode):
        log.log_operation_start("remove duplicated variants based on snpid", version=_get_version(), verbose=verbose)
        check_dataframe_shape(sumstats, log, verbose)
        log.write(" -Which variant to keep: ",  keep , verbose=verbose)
        pre_number =len(sumstats)
        # keep na and remove duplicated
        _apply(pl.col(snpid).is_null() | _pl_not_duplicated(pl.col(snpid), keep))
        after_number=len(sumstats)
        log.log_variants_removed(pre_number - after_number, reason="based on SNPID", verbose=verbose)

    # remove by duplicated rsID
    if (rsid in sumstats.columns) and ("d" in mode or "r" in mode):
        # keep na and remove duplicated
        pre_number =len(sumstats)
        log.log_operation_start("remove duplicated variants based on rsID", verbose=verbose)
        check_dataframe_shape(sumstats, log, verbose)
        _apply(pl.col(rsid).is_null() | _pl_not_duplicated(pl.col(rsid), keep))
        after_number=len(sumstats)
        log.log_variants_removed(pre_number - after_number, reason="based on rsID", verbose=verbose)

    # remove by duplicated variants by CHR:POS:NEA:EA
    if (chrom in sumstats.columns) and (pos in sumstats.columns) and (nea in sumstats.columns) and (ea in sumstats.columns) and ("d" in mode or "c" in mode):
        log.log_operation_start("remove duplicated variants based on CHR,POS,EA and NEA", verbose=verbose)
        check_dataframe_shape(sumstats, log, verbose)
        log.write(" -Which variant to keep: ",  keep , verbose=verbose)
        pre_number =len(sumstats)
        if snpid in sumstats.columns:
            # keep rows with a falsy key (0 or "") and remove duplicated
            subset = [chrom, pos, ea, nea]
            _apply(_pl_any_falsy(keys, subset) | _pl_not_duplicated(pl.struct(subset), keep))
            after_number=len(sumstats)
            log.log_variants_removed(pre_number - after_number, reason="based on CHR,POS,EA and NEA", verbose=verbose)

    # remove by multiallelic variants by CHR:POS
    if (chrom in sumstats.columns) and (pos in sumstats.columns) and "m" in mode:
        # keep na and remove duplicated
        pre_number =len(sumstats)
        log.log_operation_start("remove multiallelic variants based on chr:pos", verbose=verbose)
        check_dataframe_shape(sumstats, log, verbose)
        log.write(" -Which variant to keep: ",  keep , verbose=verbose)
        subset = [chrom, pos]
        _apply(_pl_any_falsy(keys, subset) | _pl_not_duplicated(pl.struct(subset), keep))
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


def _used_values(series):
    """set(series) without NA, read from the categories actually used when categorical."""
    import numpy as np
    if isinstance(series.dtype, pd.CategoricalDtype):
        codes = series.cat.codes.to_numpy()
        return set(series.cat.categories[np.unique(codes[codes >= 0])])
    return set(series.dropna())


def _pl_normalize_subset(subset, pos, nea, ea, status):
    """polars twin of ``normalizae_chunk`` on the whole subset: (normalized pandas frame, changed labels)."""
    import numpy as np
    import polars as pl

    from gwaslab.common.frames import to_pandas
    from gwaslab.qc.fix_sumstats import _pl_status_steps

    def ints(s):
        return pl.Series(s.to_numpy(dtype="float64", na_value=np.nan)).fill_nan(None).cast(pl.Int64)

    def strs(s):
        return pl.Series(s.astype("string").to_numpy(dtype=object, na_value=None), dtype=pl.String)

    f = pl.DataFrame({pos: ints(subset[pos]), nea: strs(subset[nea]), ea: strs(subset[ea]),
                      status: ints(subset[status])})
    same = (f[nea] == f[ea]).fill_null(False)

    def normalized(frame):
        nl, el = frame[nea].str.len_chars(), frame[ea].str.len_chars()
        return (((nl == 1) | (el == 1)) & ~same).fill_null(False)

    norm = normalized(f)
    changed = pl.Series([False] * len(f))
    for side in ("right", "left"):
        max_length = max(f[nea].str.len_chars().max() or 0, f[ea].str.len_chars().max() or 0)
        for i in range(1, max_length):
            if side == "right":
                pop = (f[nea].str.slice(-1) == f[ea].str.slice(-1)) & ~norm
            else:
                pop = (f[nea].str.slice(0, 1) == f[ea].str.slice(0, 1)) & ~norm
            pop = pop.fill_null(False)
            if not pop.any():
                break
            if i == 1:
                changed = changed | pop
            if side == "right":
                new = {c: pl.col(c).str.slice(0, pl.col(c).str.len_chars() - 1) for c in (nea, ea)}
            else:
                new = {nea: pl.col(nea).str.slice(1), ea: pl.col(ea).str.slice(1), pos: pl.col(pos) + 1}
            f = f.with_columns(pl.when(pl.lit(pop)).then(e).otherwise(pl.col(c)).alias(c) for c, e in new.items())
            norm = normalized(f)
    f = f.with_columns(_n=norm, _s=same)
    f = _pl_status_steps(f, [(pl.col("_n"), 5, "4", "0"), (pl.col("_s"), 5, "4", "3"),
                             (pl.col("_n"), 5, "5", "3")], status).drop("_n", "_s")
    out = to_pandas(f, nullable_int=True)
    out.index = subset.index
    out[nea] = out[nea].astype(object)
    out[ea] = out[ea].astype(object)
    return out, subset.index[changed.to_numpy()].values


@with_logging(start_to_msg="normalize indels", finished_msg="normalizing indels")
def normalize_allele_polars(sumstats, *, chunk=3000000, threads=1, log, verbose=True):
    """Rejected polars candidate for ``normalize_allele``: indel mask and trimming in polars.

    The table write-back and allele categories are the same pandas code. Only the small indel
    subset is processed, so the pandas function is already ~50 ms per 1M rows.
    """
    import numpy as np
    import polars as pl

    from gwaslab.qc.fix_sumstats import _has_columns, _pl_status_match

    if not _has_columns(sumstats, ["POS", "EA", "NEA", "STATUS"], function=".normalize_allele()", log=log,
                        verbose=verbose):
        return sumstats
    pos, nea, ea, status = "POS", "NEA", "EA", "STATUS"
    st = pl.Series(sumstats[status].to_numpy(dtype="float64", na_value=np.nan)).fill_nan(None).cast(pl.Int64)
    variants_to_check = pl.select(_pl_status_match(pl.lit(st), 5, [4, 5])).to_series().to_numpy()
    if not variants_to_check.any():
        log.write(" -No available variants to normalize..", verbose=verbose)
        return sumstats
    variants_subset = sumstats.loc[variants_to_check, [pos, nea, ea, status]]
    log.write(" -Number of variants to check:{}".format(len(variants_subset)), verbose=verbose)
    normalized_pd, changed_index = _pl_normalize_subset(variants_subset, pos, nea, ea, status)
    changed_num = len(changed_index)
    if changed_num > 0:
        log.write(" -Modified " + str(changed_num) + " variants according to parsimony and left alignment principal.",
                  verbose=verbose)
    else:
        log.write(" -All variants are already normalized..", verbose=verbose)
    categories = (_used_values(sumstats[ea]) | _used_values(sumstats[nea])
                  | set(normalized_pd[ea].dropna()) | set(normalized_pd[nea].dropna()))
    sumstats = sumstats.copy(deep=False)
    sumstats[ea] = pd.Categorical(sumstats[ea], categories=categories)
    sumstats[nea] = pd.Categorical(sumstats[nea], categories=categories)
    sumstats.loc[variants_to_check, [pos, nea, ea, status]] = normalized_pd.values
    if sumstats[pos].dtype.name != "Int64":
        sumstats[pos] = sumstats[pos].astype("Int64")
    return sumstats
