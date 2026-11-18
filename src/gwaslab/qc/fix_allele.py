"""L2 qc: validate alleles (EA/NEA) and left-align/trim indels."""

from typing import List, Optional, Tuple
import gc
import re
import pandas as pd
import numpy as np
from multiprocessing import Pool
from functools import partial

from gwaslab.schema.status import SHADOW, shadow_set, vchange_status, status_match
from gwaslab.common.log import Log


from gwaslab.schema.dtypes import categorical_safe_str
from gwaslab.schema.dtypes import categorical_str_len
from gwaslab.schema.dtypes import categorical_str_upper
from gwaslab.qc.fix_helpers import _pl_status_steps, _status_back, _status_frame_column


###############################################################################################################    
# 20220514
def fix_allele(sumstats: pd.DataFrame, *, remove: bool = False, log: Log) -> pd.DataFrame:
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

Returns
-------
pd.DataFrame
    A new table with standardized alleles.
"""
    import polars as pl
    from gwaslab.common.frames import to_pandas, to_polars

    ea, nea, status = "EA", "NEA", "STATUS"

    log.write(" -Converted all bases to string datatype and UPPERCASE")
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
        log.write(" -All variants have valid alleles (EA and NEA are A/C/T/G, not NA, and different).")
    else:
        log.write(" -Variants with bad EA: {}".format(bad_ea_num))
        log.write(" -Variants with bad NEA: {}".format(bad_nea_num))
        log.write(" -Variants with NA for EA or NEA: {}".format(eanea_na_num))
        log.write(" -Variants with same EA and NEA: {}".format(not_variant_num))

    for col, flag, label in ((ea, "_bad_ea", "EA"), (nea, "_bad_nea", "NEA")):
        # categorical NA iterates as nan in pandas
        ids = frame.filter(pl.col(flag))[col].head(5).to_list()
        examples = set(np.nan if v is None else labels[v] for v in ids)
        if len(examples) > 0:
            log.write(" -A look at the non-ATCG {}:".format(label), examples, "...")

    good = ~pl.col("_bad_ea") & ~pl.col("_bad_nea")
    fixed = ~pl.col("_bad_ea") | ~pl.col("_bad_nea")
    invalid = pl.col("_bad_ea") | pl.col("_bad_nea") | pl.col("_same")
    keep = None
    if remove == True:
        good_eanea_num = int(frame.select(good.sum()).item())
        log.log_variants_removed(all_var_num - good_eanea_num, reason="with NA alleles or alleles that contain bases other than A/C/T/G")
        good_eanea_notsame_num = int(frame.select((good & ~pl.col("_same")).sum()).item())
        log.log_variants_removed(good_eanea_num - good_eanea_notsame_num, reason="with same allele for EA and NEA")
        keep = good & ~pl.col("_same")
    else:
        frame = frame.with_columns(pl.col(ea, nea).fill_null(n_id))
        if exclude_num > 0:
            log.write(" -Detected "+str(exclude_num)+" variants with alleles that contain bases other than A/C/T/G .")

    ea_len = pl.lit(label_len).gather(pl.col(ea).fill_null(n_id))
    nea_len = pl.lit(label_len).gather(pl.col(nea).fill_null(n_id))
    is_snp = (ea_len == 1) & (nea_len == 1)
    is_indel = ea_len != nea_len
    is_not_normalized = (ea_len > 1) & (nea_len > 1)
    is_normalized = is_indel & ((ea_len == 1) & (nea_len > 1) | (ea_len > 1) & (nea_len == 1))

    frame = frame.with_columns(_allele_type(ea_len, nea_len, is_snp, is_not_normalized, is_normalized),
                               (pl.col(status) // 100 % 10 == 9).fill_null(False).alias("_unchecked5"))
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
    ea_cat, nea_cat = (_upper_categorical(sumstats[c], categories) for c in (ea, nea))
    result = sumstats.copy(deep=False)
    if keep_np is not None:
        result = result.loc[keep_np]
        ea_cat, nea_cat = ea_cat[keep_np], nea_cat[keep_np]
    else:
        ea_cat, nea_cat = ea_cat.fillna("N"), nea_cat.fillna("N")
    result[status] = status_new.array
    _shadow_values(result, "allele", frame["_allele5"].to_numpy(), frame["_unchecked5"].to_numpy())
    result[ea], result[nea] = ea_cat, nea_cat
    return result


def _allele_type(ea_len, nea_len, is_snp, is_not_normalized, is_normalized):
    """polars expression ``_allele5``: the ``_STATUS5`` allele value of each row (0 when unknown)."""
    import polars as pl

    return (pl.when(pl.col("_na")).then(8).when(pl.col("_bad_ea") | pl.col("_bad_nea")).then(7)
            .when(pl.col("_same")).then(6)
            .when(is_not_normalized & (ea_len == nea_len)).then(4).when(is_not_normalized).then(5)
            .when(is_snp).then(1).when(is_normalized & (ea_len > nea_len)).then(2).when(is_normalized).then(3)
            .otherwise(0).alias("_allele5"))


def _shadow_values(sumstats: pd.DataFrame, field: str, values: np.ndarray, rows: np.ndarray) -> None:
    """``_STATUS5`` ``field`` = ``values[i]`` on the selected rows (value 0: left as is)."""
    if SHADOW not in sumstats.columns:
        return
    for value in np.unique(values[rows]):
        if value:
            shadow_set(sumstats, rows & (values == value), **{field: int(value)})


def _shadow_normalized(sumstats: pd.DataFrame, checked, changed, ea: str, nea: str) -> None:
    """``_STATUS5`` after ``normalize_allele``: allele type of the checked rows that are now
    normalized; ``fixed`` normalized (and downstream resets) where the alleles were trimmed."""
    if SHADOW not in sumstats.columns:
        return
    checked = np.asarray(checked, dtype=bool)
    le, ln = categorical_str_len(sumstats[ea]).to_numpy(), categorical_str_len(sumstats[nea]).to_numpy()
    done = checked & ((le == 1) | (ln == 1)) & (sumstats[ea].astype("string") != sumstats[nea].astype("string")
                                                ).to_numpy(dtype=bool, na_value=False)
    kind = np.where((le == 1) & (ln == 1), 1, np.where(le > ln, 2, 3))
    for value in (1, 2, 3):
        shadow_set(sumstats, done & (kind == value) & changed, data_changed=True, allele=value)
        shadow_set(sumstats, done & (kind == value) & ~changed, allele=value)
    shadow_set(sumstats, checked & changed, data_changed=True, fixed="normalized")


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

def normalize_allele(
    sumstats: pd.DataFrame,
    *,
    chunk: int = 3000000,
    threads: int = 1,
    log: Log,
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

Returns
-------
pd.DataFrame
    A new table with normalized alleles.
"""
    snpid, rsid, pos, nea, ea, status = "SNPID", "rsID", "POS", "NEA", "EA", "STATUS"

    # digit 5 in [4,5]
    variants_to_check = status_match(sumstats[status], 5, [4, 5])
    # Performance optimization: Compute sum once and reuse
    variants_to_check_num = variants_to_check.sum()
    if variants_to_check_num == 0:
        log.write(" -No available variants to normalize..")
        return sumstats
    ###############################################################################################################
    # Performance optimization: Extract subset once and reuse
    variants_subset = sumstats.loc[variants_to_check, [pos, nea, ea, status]]
    
    # Use vectorized fast normalization (previously mode="v")
    if variants_to_check_num < 100000:
        threads=1  
    if threads==1:
        normalized_pd, changed_index = fastnormalizeallele(variants_subset, pos=pos, nea=nea, ea=ea, status=status, chunk=chunk, log=log)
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
                    
                    log.write(" -Not normalized allele IDs:",end="")
                    for i in before_normalize_id.values:
                        log.write(i,end=" ",show_time=False)
                    log.write("... \n",end="",show_time=False) 
                
                    log.write(" -Not normalized allele:",end="")
                    for i in example_sumstats[[ea,nea]].values:
                        log.write(i,end="",show_time=False)
                    log.write("... \n",end="",show_time=False)     
            log.write(" -Modified "+str(changed_num) +" variants according to parsimony and left alignment principal.")
        else:
            log.write(" -All variants are already normalized..")
    except (KeyError, IndexError, TypeError):
        pass
    
    # Performance optimization: Compute categories more efficiently by combining sets in one operation
    categories = set(sumstats[ea]) | set(sumstats[nea]) | set(normalized_pd[ea]) | set(normalized_pd[nea])
    categories = {x for x in categories if pd.notna(x)}
    sumstats = sumstats.copy(deep=False)  # POS, EA, NEA and STATUS are written in place below
    sumstats[ea] = pd.Categorical(sumstats[ea], categories=categories) 
    sumstats[nea] = pd.Categorical(sumstats[nea], categories=categories) 
    sumstats.loc[variants_to_check,[pos,nea,ea,status]] = normalized_pd.values
    _shadow_normalized(sumstats, variants_to_check, sumstats.index.isin(changed_index), ea, nea)
    
    # Optimize POS conversion: check dtype first, then convert only if needed
    if sumstats[pos].dtype.name != 'Int64':
        try:
            sumstats[pos] = sumstats[pos].astype('Int64')
        except (ValueError, TypeError):
            sumstats[pos] = np.floor(pd.to_numeric(sumstats[pos], errors='coerce')).astype('Int64')

    return sumstats

def fastnormalizeallele(insumstats: pd.DataFrame, pos: str = "POS", nea: str = "NEA", ea: str = "EA", status: str = "STATUS", chunk: int = 3000000, log: Optional[Log] = None) -> Tuple[pd.DataFrame, np.ndarray]:
    if log is None:  # worker processes of normalize_allele get no logger
        log = Log()
    log.write(" -Number of variants to check:{}".format(len(insumstats)))
    log.write(" -Chunk size:{}".format(chunk))
    log.write(" -Processing in chunks:",end="")
    # Performance optimization: Convert to string once before loop instead of every iteration
    insumstats[nea] = categorical_safe_str(insumstats[nea])
    insumstats[ea] = categorical_safe_str(insumstats[ea])
    # Performance optimization: Use list to collect indices, then concatenate once (O(n) instead of O(n²))
    changed_index_list = []
    num_chunks = len(insumstats) // chunk + 1
    for part_n in range(num_chunks):
        log.write(part_n, end=" ",show_time=False)
        chunk_slice = slice(part_n * chunk, (part_n + 1) * chunk)
        insumstats.iloc[chunk_slice, :], changed_index_single = normalizae_chunk(
            insumstats.iloc[chunk_slice, :].copy(), pos=pos, nea=nea, ea=ea, status=status
        )
        changed_index_list.append(changed_index_single)
    # Performance optimization: Concatenate once at the end
    changed_index = np.concatenate(changed_index_list) if changed_index_list else np.array([], dtype=int)
    log.write("\n",end="",show_time=False)   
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
def _df_split(dataframe: pd.DataFrame, n: int) -> List[pd.DataFrame]:
    k, m = divmod(len(dataframe), n)
    return [dataframe.iloc[i*k+min(i, m):(i+1)*k+min(i+1, m)] for i in range(n)]
