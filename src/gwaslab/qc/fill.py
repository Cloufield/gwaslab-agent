"""L2 qc: derive missing statistics columns from present ones (fill_data) and the conversions behind it."""
from pathlib import Path
from typing import List, Optional, Tuple, Union
import pandas as pd
import numpy as np
from gwaslab.common.log import Log
import gc
from gwaslab.common.decorators import with_logging
from gwaslab.schema.dtypes import check_datatype
from gwaslab.schema.status import status_match
from gwaslab.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab.algorithm._compat import map_array_func
from gwaslab.algorithm.core import conversions as _conv

FILL_DATA_TARGETS = frozenset({
    "OR", "OR_95L", "OR_95U", "BETA", "SE", "P", "Z",
    "CHISQ", "MLOG10P", "MAF", "SIG", "P_MANTISSA", "P_EXPONENT", "EAF",
})

_P_DECOMP_TARGETS = frozenset({"P_MANTISSA", "P_EXPONENT"})

#: Reserved column holding degrees of freedom for CHISQ conversions.
_DOF = "DOF"


@with_logging(start_to_msg="fill data using existing columns", finished_msg="filling data using existing columns")
def fill_data(
    sumstats: pd.DataFrame,
    *,
    cols: List[str],
    ref_path: Optional[Path] = None,
    ref_alt_freq: str = "AF",
    mapper: Optional[ChromosomeMapper] = None,
    overwrite: bool = False,
    only_sig: bool = False,
    sig_level: float = 5e-8,
    log: Log,
    verbose: bool = True,
) -> pd.DataFrame:
    """Derive missing statistics columns from the columns already present.

    Uses the relations between statistics (BETA/SE -> Z -> P -> MLOG10P, OR <-> BETA, ...)
    and fills in several rounds, so that a newly filled column can feed the next one.
    MLOG10P is computed in log space, so P < 1e-300 does not underflow. CHISQ conversions
    use the DOF column when present (1 degree of freedom otherwise). EAF is inferred from
    MAF with a reference VCF: EAF = 1 - MAF where the reference frequency of EA is >= 0.5,
    otherwise EAF = MAF.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics.
cols : list of str
    Columns to fill: OR, OR_95L, OR_95U, BETA, SE, P, Z, CHISQ, MLOG10P, MAF, SIG,
    P_MANTISSA, P_EXPONENT, EAF.
ref_path : Path, optional
    Reference VCF/BCF (indexed) with ALT allele frequencies in INFO; needed for EAF.
ref_alt_freq : str
    INFO field of ``ref_path`` holding the ALT allele frequency.
mapper : ChromosomeMapper, optional
    Chromosome name mapping between the table and ``ref_path``.
overwrite : bool
    Recompute columns that already exist.
only_sig : bool
    When P is recomputed from CHISQ with ``overwrite``, only update significant variants.
sig_level : float
    Significance threshold on the P scale (for SIG and ``only_sig``).
log : Log
    Logger.
verbose : bool
    Write progress to the log.

Returns
-------
pd.DataFrame
    A new table with the filled columns.
"""
    to_fill = list(cols)

    sumstats = sumstats.copy(deep=False)  # filled columns are added in place below
    check_datatype(sumstats, verbose=verbose, log=log)
    df = _DOF if _DOF in sumstats.columns else None

    unknown = [col for col in to_fill if col not in FILL_DATA_TARGETS]
    if unknown:
        log.warning(" -Cannot fill: {} (supported: {})".format(unknown, sorted(FILL_DATA_TARGETS)), verbose=verbose)
    to_fill = [col for col in to_fill if col in FILL_DATA_TARGETS]

    if not to_fill:
        log.write(" -No valid columns to fill.", verbose=verbose)
        return sumstats

    if not overwrite:
        existing_cols = [col for col in to_fill if col in sumstats.columns]
        to_fill = [col for col in to_fill if col not in sumstats.columns]
        if existing_cols:
            log.write(" -Skipping existing columns: {}".format(existing_cols), verbose=verbose)

    if not to_fill:
        log.write(" -All target columns already exist.", verbose=verbose)
        return sumstats

    log.write(" -Target columns: {}".format(to_fill), verbose=verbose)
    requested = list(to_fill)
    if "EAF" in to_fill:
        to_fill.remove("EAF")
        fill_eaf(sumstats, log, ref_path=ref_path, ref_alt_freq=ref_alt_freq, mapper=mapper, verbose=verbose)
    if to_fill:
        fill_iteratively(sumstats, to_fill, log, only_sig, df, verbose, sig_level)

    still_missing = [col for col in requested if col not in sumstats.columns]
    if still_missing:
        log.write(" -Warning: Could not fill: {}".format(still_missing), verbose=verbose)
    else:
        log.write(" -Successfully filled all requested columns.", verbose=verbose)

    gc.collect()
    return sumstats


def fill_eaf(
    sumstats: pd.DataFrame,
    log: Log,
    *,
    ref_path: Optional[Path],
    ref_alt_freq: str = "AF",
    mapper: Optional[ChromosomeMapper] = None,
    verbose: bool = True,
) -> Tuple[int, int]:
    """Fill EAF from MAF and the reference ALT frequency (in place on ``sumstats``).

    Only variants with standardised CHR/POS (STATUS digit 4 = 0, when STATUS exists) and
    non-missing MAF are looked up; variants not found in the reference keep EAF missing.
"""
    needed = ["CHR", "POS", "EA", "NEA", "MAF"]
    missing = [c for c in needed if c not in sumstats.columns]
    if missing:
        log.write("    Cannot fill EAF: missing column(s) {}".format(missing), verbose=verbose)
        return 0, 0
    if ref_path is None:
        log.write("    Cannot fill EAF: ref_path (reference VCF with ALT frequency) is required", verbose=verbose)
        return 0, 0
    log.write("    Filling EAF from MAF using {} in {}...".format(ref_alt_freq, ref_path), verbose=verbose)
    to_check = sumstats[needed].notna().all(axis=1)
    if "STATUS" in sumstats.columns:
        to_check &= status_match(sumstats["STATUS"], 4, [0])
    log.write("    Checking variants: {}".format(int(to_check.sum())), verbose=verbose)

    ref_ea_af = _lookup_ref_ea_af(
        sumstats.loc[to_check, ["CHR", "POS", "EA", "NEA"]],
        ref_path=ref_path, ref_alt_freq=ref_alt_freq, mapper=mapper, log=log,
    )
    maf = sumstats.loc[to_check, "MAF"].astype("float64")
    flipped = ref_ea_af >= 0.5
    eaf = pd.Series(np.where(flipped, 1 - maf, maf), index=maf.index)
    eaf[ref_ea_af.isna()] = np.nan
    sumstats["EAF"] = np.nan
    sumstats.loc[to_check, "EAF"] = eaf
    log.write("    Flipping MAF to obtain EAF for {} variants".format(int((flipped & ref_ea_af.notna()).sum())), verbose=verbose)
    log.write("    Inferred EAF for {} variants; EAF is missing for {} variants".format(
        int(sumstats["EAF"].notna().sum()), int(sumstats["EAF"].isna().sum())), verbose=verbose)
    return 1, 1


def _lookup_ref_ea_af(
    variants: pd.DataFrame,
    *,
    ref_path: Path,
    ref_alt_freq: str,
    mapper: Optional[ChromosomeMapper],
    log: Log,
) -> pd.Series:
    """Frequency of EA in a reference VCF for each row of ``variants`` (CHR, POS, EA, NEA).

    A record matches when REF/ALT equal NEA/EA (frequency = ALT frequency) or EA/NEA
    (frequency = 1 - ALT frequency); unmatched variants get NaN.
"""
    from pysam import VariantFile

    if mapper is None:
        mapper = ChromosomeMapper(log=log, verbose=False)
    mapper.detect_reference_format(str(ref_path))
    out = np.full(len(variants), np.nan)
    with VariantFile(str(ref_path)) as vcf:
        contigs = set(vcf.header.contigs)
        for i, (chrom, pos, ea, nea) in enumerate(variants.itertuples(index=False, name=None)):
            contig = str(mapper.sumstats_to_reference(chrom, reference_file=None, as_string=True))
            if contigs and contig not in contigs:
                continue
            pos = int(pos)
            ea, nea = str(ea), str(nea)
            for record in vcf.fetch(contig, pos - 1, pos):
                if record.pos != pos or ref_alt_freq not in record.info:
                    continue
                alts = record.alts or ()
                value = record.info[ref_alt_freq]
                if record.ref == nea and ea in alts:
                    out[i] = _alt_freq(value, alts.index(ea))
                    break
                if record.ref == ea and nea in alts:
                    out[i] = 1 - _alt_freq(value, alts.index(nea))
                    break
    return pd.Series(out, index=variants.index)


def _alt_freq(value: object, index: int) -> float:
    """ALT frequency of the ``index``-th ALT allele from an INFO value (scalar or per-ALT tuple)."""
    if isinstance(value, (tuple, list)):
        return float(value[index]) if index < len(value) else np.nan
    return float(value)


##########################################################################################################################    
    
def fill_p(sumstats: pd.DataFrame, log: Log, df: Optional[str] = None, only_sig: bool = False, sig_level: float = 5e-8, overwrite: bool = False, verbose: bool = True, filled_count: int = 0) -> Tuple[int, int]:
    """Fill P column from MLOG10P, Z, or CHISQ.
"""
    from scipy import stats
    if "MLOG10P" in sumstats.columns:
        log.write("    Filling P from MLOG10P...", verbose=verbose)
        sumstats["P"] = _convert_mlog10p_to_p(sumstats["MLOG10P"])
        return 1, filled_count + 1
    
    if "Z" in sumstats.columns:
        log.write("    Filling P from Z...", verbose=verbose)
        sumstats["P"] = _convert_z_to_p(sumstats["Z"])
        return 1, filled_count + 1
    
    if "CHISQ" in sumstats.columns:
        log.write("    Filling P from CHISQ...", verbose=verbose)
        if df is None:
            if only_sig and overwrite:
                sumstats.loc[sumstats["P"] < sig_level, "P"] = _convert_chisq_to_p(
                    sumstats.loc[sumstats["P"] < sig_level, "CHISQ"])
            else:
                sumstats["P"] = _convert_chisq_to_p(sumstats["CHISQ"])
        else:
            if only_sig and overwrite:
                # For non-standard df, use chi2.sf directly
                sumstats.loc[sumstats["P"] < sig_level, "P"] = stats.chi2.sf(
                    sumstats.loc[sumstats["P"] < sig_level, "CHISQ"],
                    sumstats.loc[sumstats["P"] < sig_level, df].astype("int"))
            else:
                # For non-standard df, use chi2.sf directly
                sumstats["P"] = stats.chi2.sf(sumstats["CHISQ"], sumstats[df].astype("int"))
        return 1, filled_count + 1
    
    return 0, filled_count


def _assign_mantissa_exponent(
    sumstats: pd.DataFrame,
    log10_p: Union[pd.Series, np.ndarray],
) -> None:
    """Write P_MANTISSA and P_EXPONENT from log10(P) arrays."""
    if isinstance(log10_p, pd.Series):
        mantissa, exponent = _conv.log10_p_to_mantissa_exponent(log10_p.to_numpy())
        sumstats["P_MANTISSA"] = pd.Series(mantissa, index=log10_p.index)
        sumstats["P_EXPONENT"] = pd.Series(exponent, index=log10_p.index)
    else:
        mantissa, exponent = _conv.log10_p_to_mantissa_exponent(log10_p)
        sumstats["P_MANTISSA"] = mantissa
        sumstats["P_EXPONENT"] = exponent


def fill_p_mantissa_exponent(
    sumstats: pd.DataFrame,
    log: Log,
    df: Optional[str] = None,
    verbose: bool = True,
    filled_count: int = 0,
) -> Tuple[int, int]:
    """Fill P_MANTISSA and P_EXPONENT from MLOG10P, P, Z, or CHISQ."""
    import scipy.stats as ss
    log10_p: Optional[Union[pd.Series, np.ndarray]] = None

    if "MLOG10P" in sumstats.columns:
        log.write("    Filling P_MANTISSA/P_EXPONENT from MLOG10P...", verbose=verbose)
        log10_p = -sumstats["MLOG10P"].astype(np.float64)
    elif "P" in sumstats.columns:
        log.write("    Filling P_MANTISSA/P_EXPONENT from P...", verbose=verbose)
        p = sumstats["P"].astype(np.float64)
        if (p <= 0).any():
            log.write(
                "    Warning: P contains zero or negative values; prefer MLOG10P for extreme hits.",
                verbose=verbose,
            )
        with np.errstate(divide="ignore", invalid="ignore"):
            log10_p = np.log10(p)
    elif "Z" in sumstats.columns:
        log.write("    Filling P_MANTISSA/P_EXPONENT from Z...", verbose=verbose)
        log10_p = -_convert_z_to_mlog10p(sumstats["Z"])
    elif "CHISQ" in sumstats.columns:
        log.write("    Filling P_MANTISSA/P_EXPONENT from CHISQ...", verbose=verbose)
        if df is not None and df in sumstats.columns:
            log_pvalue = ss.chi2.logsf(sumstats["CHISQ"], sumstats[df].astype("int"))
        else:
            log_pvalue = ss.chi2.logsf(sumstats["CHISQ"], 1)
        log10_p = log_pvalue / np.log(10)
    else:
        return 0, filled_count

    _assign_mantissa_exponent(sumstats, log10_p)
    return 1, filled_count + 2


def fill_z(sumstats: pd.DataFrame, log: Log, verbose: bool = True, filled_count: int = 0) -> Tuple[int, int]:
    """Fill Z column from BETA/SE.
"""
    if "BETA" in sumstats.columns and "SE" in sumstats.columns:
        log.write("    Filling Z from BETA/SE...", verbose=verbose)
        sumstats["Z"] = _convert_betase_to_z(sumstats["BETA"], sumstats["SE"])
        return 1, filled_count + 1
    return 0, filled_count

def fill_chisq(sumstats: pd.DataFrame, log: Log, verbose: bool = True, filled_count: int = 0) -> Tuple[int, int]:
    """Fill CHISQ column from Z or P.
"""
    if "Z" in sumstats.columns:
        log.write("    Filling CHISQ from Z...", verbose=verbose)
        sumstats["CHISQ"] = _convert_z_to_chisq(sumstats["Z"])
        return 1, filled_count + 1
    if "P" in sumstats.columns:
        log.write("    Filling CHISQ from P...", verbose=verbose)
        sumstats["CHISQ"] = _convert_p_to_chisq(sumstats["P"])
        return 1, filled_count + 1
    return 0, filled_count

def fill_or(sumstats: pd.DataFrame, log: Log, verbose: bool = True, filled_count: int = 0) -> Tuple[int, int]:
    """Fill OR and optionally OR_95L/OR_95U from BETA/SE.
"""
    if "BETA" in sumstats.columns:
        log.write("    Filling OR from BETA...", verbose=verbose)
        sumstats["OR"] = _convert_beta_to_or(sumstats["BETA"])
        filled_count += 1
        
        if "SE" in sumstats.columns:
            log.write("    Filling OR_95L/OR_95U from BETA/SE...", verbose=verbose)
            sumstats["OR_95L"] = _convert_betase_to_or_95l(sumstats["BETA"], sumstats["SE"])
            sumstats["OR_95U"] = _convert_betase_to_or_95u(sumstats["BETA"], sumstats["SE"])
            filled_count += 1
        return 1, filled_count
    return 0, filled_count
def fill_or_95l(sumstats: pd.DataFrame, log: Log, verbose: bool = True, filled_count: int = 0) -> Tuple[int, int]:
    """Fill OR_95L column from BETA/SE.
"""
    if "BETA" in sumstats.columns and "SE" in sumstats.columns:
        log.write("    Filling OR_95L from BETA/SE...", verbose=verbose)
        sumstats["OR_95L"] = _convert_betase_to_or_95l(sumstats["BETA"], sumstats["SE"])
        return 1, filled_count + 1
    return 0, filled_count

def fill_or_95u(sumstats: pd.DataFrame, log: Log, verbose: bool = True, filled_count: int = 0) -> Tuple[int, int]:
    """Fill OR_95U column from BETA/SE.
"""
    if "BETA" in sumstats.columns and "SE" in sumstats.columns:
        log.write("    Filling OR_95U from BETA/SE...", verbose=verbose)
        sumstats["OR_95U"] = _convert_betase_to_or_95u(sumstats["BETA"], sumstats["SE"])
        return 1, filled_count + 1
    return 0, filled_count

def fill_beta(sumstats: pd.DataFrame, log: Log, verbose: bool = True, filled_count: int = 0) -> Tuple[int, int]:
    """Fill BETA column from OR.
"""
    if "OR" in sumstats.columns:
        log.write("    Filling BETA from OR...", verbose=verbose)
        sumstats["BETA"] = _convert_or_to_beta(sumstats["OR"])
        return 1, filled_count + 1
    return 0, filled_count

def fill_se(sumstats: pd.DataFrame, log: Log, verbose: bool = True, filled_count: int = 0) -> Tuple[int, int]:
    """Fill SE column from BETA/P, OR/OR_95U, or OR/OR_95L.
"""
    if "BETA" in sumstats.columns and "P" in sumstats.columns:
        log.write("    Filling SE from BETA/P...", verbose=verbose)
        sumstats["SE"] = _convert_betap_to_se(sumstats["BETA"], sumstats["P"])
        return 1, filled_count + 1
    
    if "OR" in sumstats.columns and "OR_95U" in sumstats.columns:
        log.write("    Filling SE from OR/OR_95U...", verbose=verbose)
        sumstats["SE"] = _convert_or_or95u_to_se(sumstats["OR"], sumstats["OR_95U"])
        return 1, filled_count + 1
    
    if "OR" in sumstats.columns and "OR_95L" in sumstats.columns:
        log.write("    Filling SE from OR/OR_95L...", verbose=verbose)
        sumstats["SE"] = _convert_or_or95l_to_se(sumstats["OR"], sumstats["OR_95L"])
        return 1, filled_count + 1
    
    return 0, filled_count

def fill_mlog10p(sumstats: pd.DataFrame, log: Log, verbose: bool = True, filled_count: int = 0) -> Tuple[int, int]:
    """Fill MLOG10P column from P.
"""
    if "P" in sumstats.columns:
        log.write("    Filling MLOG10P from P...", verbose=verbose)
        sumstats["MLOG10P"] = _convert_p_to_mlog10p(sumstats["P"])
        return 1, filled_count + 1
    return 0, filled_count

def fill_extreme_mlog10p(sumstats: pd.DataFrame, df: Optional[str], log: Log, verbose: bool = True, filled_count: int = 0) -> Tuple[int, int]:
    """Fill MLOG10P using extreme value methods (for very small P-values).
    
    Tries extreme value methods first, falls back to P -> MLOG10P conversion as last resort.
"""
    # Try extreme value methods first
    if "Z" in sumstats.columns:
        log.write("    Filling MLOG10P from Z (extreme)...", verbose=verbose)
        sumstats = fill_extreme_mlog10(sumstats, "Z")
        return 1, filled_count + 1
    
    if "BETA" in sumstats.columns and "SE" in sumstats.columns:
        log.write("    Filling MLOG10P from BETA/SE (extreme, via Z)...", verbose=verbose)
        sumstats["Z"] = _convert_betase_to_z(sumstats["BETA"], sumstats["SE"])
        sumstats = fill_extreme_mlog10(sumstats, "Z")
        return 1, filled_count + 1
    
    if "CHISQ" in sumstats.columns and df is not None and df in sumstats.columns:
        log.write("    Filling MLOG10P from CHISQ/{} (extreme)...".format(df), verbose=verbose)
        sumstats = fill_extreme_mlog10_chisq(sumstats, "CHISQ", df)
        return 1, filled_count + 1
    
    # Last resort: convert from P
    if "P" in sumstats.columns:
        log.write("    Filling MLOG10P from P (fallback)...", verbose=verbose)
        sumstats["MLOG10P"] = _convert_p_to_mlog10p(sumstats["P"])
        return 1, filled_count + 1
    
    return 0, filled_count

def fill_maf(sumstats: pd.DataFrame, log: Log, verbose: bool = True, filled_count: int = 0) -> Tuple[int, int]:
    """Fill MAF column from EAF.
"""
    if "EAF" in sumstats.columns:
        log.write("    Filling MAF from EAF...", verbose=verbose)
        sumstats["MAF"] = _convert_eaf_to_maf(sumstats["EAF"])
        return 1, filled_count + 1
    return 0, filled_count

def fill_sig(sumstats: pd.DataFrame, log: Log, sig_level: float = 5e-8, verbose: bool = True, filled_count: int = 0) -> Tuple[int, int]:
    """Fill SIGNIFICANT column from P or MLOG10P.
"""
    if "P" in sumstats.columns:
        log.write("    Filling SIGNIFICANT from P (threshold={})...".format(sig_level), verbose=verbose)
        is_sig = sumstats["P"] < sig_level
    elif "MLOG10P" in sumstats.columns:
        log.write("    Filling SIGNIFICANT from MLOG10P (threshold={})...".format(sig_level), verbose=verbose)
        is_sig = sumstats["MLOG10P"] > np.log10(1/sig_level)
    else:
        return 0, filled_count
    
    sumstats["SIGNIFICANT"] = False
    sumstats.loc[is_sig, "SIGNIFICANT"] = True
    return 1, filled_count + 1

####################################################################################################################
def fill_extreme_mlog10(sumstats: pd.DataFrame, z: str) -> pd.DataFrame:
    mlog10p = _convert_z_to_mlog10p(sumstats[z])
    log10_pvalue = -mlog10p
    _assign_mantissa_exponent(sumstats, log10_pvalue)
    sumstats["MLOG10P"] = mlog10p
    return sumstats

def fill_extreme_mlog10_chisq(sumstats: pd.DataFrame, chisq: str, df: str) -> pd.DataFrame:
    #https://stackoverflow.com/a/46416222/199475
    import scipy.stats as ss
    log_pvalue = ss.chi2.logsf(sumstats[chisq], sumstats[df])
    log10_pvalue = log_pvalue/np.log(10)
    _assign_mantissa_exponent(sumstats, log10_pvalue)
    sumstats["MLOG10P"] = -log10_pvalue
    return sumstats

####################################################################################################################
def _try_fill_mlog10p(sumstats: pd.DataFrame, to_fill: List[str], df: Optional[str], log: Log, verbose: bool) -> Tuple[bool, List[str]]:
    """Attempt to fill MLOG10P column.
    
    Strategy:
    1. Try extreme value methods first (Z, BETA/SE, CHISQ/df)
    2. If that fails and P doesn't exist, try to fill P first, then retry
    3. Drop intermediate P column if it wasn't requested
    4. Always drop P_MANTISSA and P_EXPONENT (created by extreme methods)
    
Returns
        tuple: (success: bool, columns_to_remove: list)
"""
    columns_to_remove = []
    
    # Try extreme method first (includes P fallback)
    status, _ = fill_extreme_mlog10p(sumstats, df, log, verbose=verbose, filled_count=0)
    
    if status == 1:
        if not (set(to_fill) & _P_DECOMP_TARGETS):
            columns_to_remove.extend(["P_MANTISSA", "P_EXPONENT"])
        return True, columns_to_remove
    
    # If failed and P doesn't exist, try to create P first
    if "P" not in sumstats.columns:
        fill_p(sumstats, log, verbose=verbose, filled_count=0)
        # Retry extreme method (will now use P as fallback)
        status, _ = fill_extreme_mlog10p(sumstats, df, log, verbose=verbose, filled_count=0)
        
        # If P was created as intermediate step and not requested, mark for removal
        if "P" not in to_fill and "P" in sumstats.columns:
            columns_to_remove.append("P")
        
        # Drop P_MANTISSA and P_EXPONENT if MLOG10P was filled successfully
        if status == 1:
            if not (set(to_fill) & _P_DECOMP_TARGETS):
                columns_to_remove.extend(["P_MANTISSA", "P_EXPONENT"])
        
        return status == 1, columns_to_remove
    
    return False, columns_to_remove


def fill_iteratively(sumstats: pd.DataFrame, to_fill: List[str], log: Log, only_sig: bool, df: Optional[str], verbose: bool, sig_level: float) -> None:
    """Iteratively fill columns using available conversion pathways.
    
    This function attempts to fill target columns in multiple rounds, as newly filled
    columns may enable further conversions in subsequent rounds.
    
Parameters
        sumstats: DataFrame to fill
        to_fill: Set or list of column names to fill
        log: Log object for messages
        only_sig: Only fill significant variants
        df: Degrees of freedom column name
        verbose: Verbose logging
        sig_level: Significance threshold
"""
    # Define fill functions for standard columns
    fill_functions = {
        "OR": lambda: fill_or(sumstats, log, verbose=verbose, filled_count=0),
        "OR_95L": lambda: fill_or_95l(sumstats, log, verbose=verbose, filled_count=0),
        "OR_95U": lambda: fill_or_95u(sumstats, log, verbose=verbose, filled_count=0),
        "BETA": lambda: fill_beta(sumstats, log, verbose=verbose, filled_count=0),
        "SE": lambda: fill_se(sumstats, log, verbose=verbose, filled_count=0),
        "P": lambda: fill_p(sumstats, log, only_sig=only_sig, df=df, sig_level=sig_level, verbose=verbose, filled_count=0),
        "Z": lambda: fill_z(sumstats, log, verbose=verbose, filled_count=0),
        "CHISQ": lambda: fill_chisq(sumstats, log, verbose=verbose, filled_count=0),
        "MAF": lambda: fill_maf(sumstats, log, verbose=verbose, filled_count=0),
        "SIG": lambda: fill_sig(sumstats, log, sig_level=sig_level, verbose=verbose, filled_count=0),
    }
    
    # Convert to set for efficient operations
    remaining = set(to_fill)
    max_rounds = len(remaining) + 1
    
    # Iterate through rounds until all columns are filled or no progress is made
    for round_num in range(1, max_rounds + 1):
        round_filled = []
        columns_to_remove = []
        
        # Try to fill each remaining column
        for col in list(remaining):
            success = False
            
            if col == "MLOG10P":
                # Special handling for MLOG10P (always uses extreme methods)
                success, cols_to_remove = _try_fill_mlog10p(sumstats, remaining, df, log, verbose)
                columns_to_remove.extend(cols_to_remove)

            elif col in _P_DECOMP_TARGETS:
                if col not in remaining:
                    continue
                status, _ = fill_p_mantissa_exponent(
                    sumstats, log, df=df, verbose=verbose, filled_count=0,
                )
                if status == 1:
                    remaining -= _P_DECOMP_TARGETS
                    round_filled.extend(["P_MANTISSA", "P_EXPONENT"])
                    
            elif col in fill_functions:
                # Standard column filling
                status, _ = fill_functions[col]()
                success = (status == 1)
            
            # Update tracking if successful
            if success:
                remaining.remove(col)
                round_filled.append(col)
        
        # Remove intermediate columns that were created but not requested
        # Remove duplicates and only drop columns that actually exist
        columns_to_drop = [col for col in set(columns_to_remove) if col in sumstats.columns]
        if columns_to_drop:
            for col in columns_to_drop:
                del sumstats[col]
        
        # Log round results
        _log_round_results(round_num, round_filled, remaining, log, verbose)
        
        # Check termination conditions
        if not remaining:
            # All columns filled successfully
            break
        if not round_filled:
            # No progress made this round - cannot fill remaining columns
            break


def _log_round_results(
    round_num: int, 
    round_filled: List[str], 
    remaining: List[str], 
    log: Log, 
    verbose: bool
) -> None:
    """Log the results of a filling round.
"""
    if round_filled:
        log.write("  [Round {}] Filled: {}".format(round_num, round_filled), verbose=verbose)
        if remaining:
            log.write("  [Round {}] Remaining: {}".format(round_num, sorted(remaining)), verbose=verbose)
        else:
            log.write("  [Round {}] All columns filled!".format(round_num), verbose=verbose)
    elif remaining:
        log.write("  [Round {}] No progress. Unable to fill: {}".format(round_num, sorted(remaining)), verbose=verbose)

         
###Base functions########################################################################################

def _convert_betase_to_z(beta: Union[pd.Series, np.ndarray, float], se: Union[pd.Series, np.ndarray, float]) -> Union[pd.Series, np.ndarray, float]:
    return map_array_func(_conv.betase_to_z, beta, se)


def _convert_betase_to_p(beta: Union[pd.Series, np.ndarray, float], se: Union[pd.Series, np.ndarray, float]) -> Union[pd.Series, np.ndarray, float]:
    return map_array_func(_conv.betase_to_p, beta, se)


def _convert_betase_to_mlog10p(beta: Union[pd.Series, np.ndarray, float], se: Union[pd.Series, np.ndarray, float]) -> Union[pd.Series, np.ndarray, float]:
    return map_array_func(_conv.betase_to_mlog10p, beta, se)


def _convert_p_to_chisq(p: Union[pd.Series, np.ndarray, float]) -> Union[pd.Series, np.ndarray, float]:
    return map_array_func(_conv.p_to_chisq, p)


def _convert_z_to_chisq(z: Union[pd.Series, np.ndarray, float]) -> Union[pd.Series, np.ndarray, float]:
    return map_array_func(_conv.z_to_chisq, z)


def _convert_z_to_p(z: Union[pd.Series, np.ndarray, float]) -> Union[pd.Series, np.ndarray, float]:
    return map_array_func(_conv.z_to_p, z)


def _convert_z_to_mlog10p(z: Union[pd.Series, np.ndarray, float]) -> Union[pd.Series, np.ndarray, float]:
    return map_array_func(_conv.z_to_mlog10p, z)


def _convert_chisq_to_p(chisq: Union[pd.Series, np.ndarray, float]) -> Union[pd.Series, np.ndarray, float]:
    return map_array_func(_conv.chisq_to_p, chisq)


def _convert_mlog10p_to_p(mlog10p: Union[pd.Series, np.ndarray, float]) -> Union[pd.Series, np.ndarray, float]:
    return map_array_func(_conv.mlog10p_to_p, mlog10p)


def _convert_p_to_mlog10p(p: Union[pd.Series, np.ndarray, float]) -> Union[pd.Series, np.ndarray, float]:
    return map_array_func(_conv.p_to_mlog10p, p)


def _convert_or_to_beta(OR: Union[pd.Series, np.ndarray, float]) -> Union[pd.Series, np.ndarray, float]:
    return map_array_func(_conv.or_to_beta, OR)


def _convert_beta_to_or(beta: Union[pd.Series, np.ndarray, float]) -> Union[pd.Series, np.ndarray, float]:
    return map_array_func(_conv.beta_to_or, beta)


def _convert_betase_to_or_95l(beta: Union[pd.Series, np.ndarray, float], se: Union[pd.Series, np.ndarray, float]) -> Union[pd.Series, np.ndarray, float]:
    return map_array_func(_conv.betase_to_or_95l, beta, se)


def _convert_betase_to_or_95u(beta: Union[pd.Series, np.ndarray, float], se: Union[pd.Series, np.ndarray, float]) -> Union[pd.Series, np.ndarray, float]:
    return map_array_func(_conv.betase_to_or_95u, beta, se)


def _convert_betap_to_se(beta: Union[pd.Series, np.ndarray, float], p: Union[pd.Series, np.ndarray, float]) -> Union[pd.Series, np.ndarray, float]:
    return map_array_func(_conv.betap_to_se, beta, p)


def _convert_or_or95u_to_se(or_val: Union[pd.Series, np.ndarray, float], or_95u: Union[pd.Series, np.ndarray, float]) -> Union[pd.Series, np.ndarray, float]:
    return map_array_func(_conv.or_or95u_to_se, or_val, or_95u)


def _convert_or_or95l_to_se(or_val: Union[pd.Series, np.ndarray, float], or_95l: Union[pd.Series, np.ndarray, float]) -> Union[pd.Series, np.ndarray, float]:
    return map_array_func(_conv.or_or95l_to_se, or_val, or_95l)


def _convert_eaf_to_maf(eaf: Union[pd.Series, np.ndarray, float]) -> Union[pd.Series, np.ndarray, float]:
    return map_array_func(_conv.eaf_to_maf, eaf)

def rank_based_int(series: pd.Series, c: float = 3/8) -> pd.Series:
    """Perform rank-based inverse normal transformation.
    
Parameters
----------
series : pd.Series
    Input series to transform
c : float, default 3/8
    Blom's constant for rank transformation
Returns
-------
pd.Series
    Transformed series with normal distribution
"""
    from scipy.stats import norm
    #https://onlinelibrary.wiley.com/doi/10.1111/biom.13214
    n=sum(~series.isna())
    normalized_value = norm.ppf((series.rank()-c)/(n+1-2*c))
    return normalized_value


################################################################################################################################################################################

def _get_multi_min(
    sumstats_multi: pd.DataFrame,
    *,
    col: str,
    nstudy: int,
    log: Log,
    verbose: bool = True
) -> pd.DataFrame:
    """Add ``<col>_MIN`` and ``<col>_MIN_COL`` (the minimum over ``<col>_1``..``<col>_n``)."""
    sumstats_multi = sumstats_multi.copy(deep=False)  # two columns are added in place below
    cols =[]
    for i in range(nstudy):
        single_header = "{}_{}".format(col, i + 1)
        if single_header in sumstats_multi.columns:
            cols.append(single_header)

    combined_header = "{}_{}".format(col, "MIN")
    log.write("  -Filling {} using {}".format(combined_header,",".join(cols)), verbose=verbose)
    sumstats_multi[combined_header] = sumstats_multi[cols].min(axis=1)
    
    combined_header_index = "{}_{}_COL".format(col, "MIN")
    sumstats_multi[combined_header_index] = sumstats_multi[cols].idxmin(axis=1)
    return sumstats_multi
