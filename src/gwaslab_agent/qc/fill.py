"""L2 qc: derive missing statistics columns from present ones (fill_data) and the conversions behind it."""
from pathlib import Path
from typing import List, Optional, Tuple, Union
import pandas as pd
import numpy as np
from gwaslab_agent.common.log import Log
import gc
from gwaslab_agent.schema.status import is_status, write_status
from gwaslab_agent.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab_agent.algorithm._compat import map_array_func
from gwaslab_agent.algorithm.core import conversions as _conv

FILL_DATA_TARGETS = frozenset({
    "OR", "OR_95L", "OR_95U", "BETA", "SE", "P", "Z",
    "CHISQ", "MLOG10P", "MAF", "SIG", "P_MANTISSA", "P_EXPONENT", "EAF",
})

_P_DECOMP_TARGETS = frozenset({"P_MANTISSA", "P_EXPONENT"})

#: Order targets are filled in within a round: a column comes after the columns it is derived
#: from, so the significance columns of one call (Z, CHISQ, MLOG10P, P) share one source.
_FILL_ORDER = ("OR", "BETA", "SE", "OR_95L", "OR_95U", "Z", "CHISQ", "MLOG10P", "P",
               "P_MANTISSA", "P_EXPONENT", "MAF", "SIG")

#: Reserved column holding degrees of freedom for CHISQ conversions.
_DOF = "DOF"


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
) -> pd.DataFrame:
    """Derive missing statistics columns from the columns already present.

    Uses the relations between statistics (BETA/SE -> Z -> P -> MLOG10P, OR <-> BETA, ...)
    and fills in several rounds, so that a newly filled column can feed the next one. Within a
    round targets are filled in dependency order (Z before CHISQ, MLOG10P and P), and CHISQ and
    MLOG10P prefer Z, then BETA/SE (P only after an existing MLOG10P), so the columns of one
    call agree (CHISQ = Z²).
    P = 0 gives MLOG10P = inf (the variant stays the most significant) and a log warning;
    fill from BETA/SE or Z for a finite value.
    Only requested columns are added (``SIG`` writes ``SIGNIFICANT``; P_MANTISSA and
    P_EXPONENT come as a pair); intermediates (Z, P) are dropped and existing columns that
    were not requested are never changed. MLOG10P from Z or BETA/SE uses the normal
    log-survival function. CHISQ-to-P and CHISQ-to-MLOG10P use the DOF column as given (1.5
    stays 1.5; a missing DOF gives a missing value). P-to-CHISQ uses one degree of freedom.
    EAF is inferred from MAF with a reference VCF: EAF = 1 - MAF where the reference
    frequency of EA is >= 0.5, otherwise EAF = MAF.
    With ``overwrite``, rows without an inferred EAF (not in the reference, or MAF missing)
    keep their existing EAF.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics.
cols : list of str
    Columns to fill: OR, OR_95L, OR_95U, BETA, SE, P, Z, CHISQ, MLOG10P, MAF, SIG,
    P_MANTISSA, P_EXPONENT, EAF. Any other name raises ``UsageError``; EAF without
    ``ref_path`` raises ``UsageError`` and without CHR/POS/EA/NEA/MAF ``InputError``.
ref_path : Path, optional
    Reference VCF/BCF (indexed) with ALT allele frequencies in INFO; needed for EAF.
ref_alt_freq : str
    INFO field of ``ref_path`` holding the ALT allele frequency.
mapper : ChromosomeMapper, optional
    Chromosome name mapping between the table and ``ref_path``.
overwrite : bool
    Recompute requested columns that already exist (a float column keeps its dtype).
only_sig : bool
    With ``overwrite`` and an existing P, recompute P only for rows with P < ``sig_level``
    (STATUS ``filled`` = ``p`` on those rows).
sig_level : float
    Significance threshold on the P scale (for SIG and ``only_sig``).
log : Log
    Logger.

Returns
-------
pd.DataFrame
    A new table with the filled columns.
"""
    from gwaslab_agent.common.errors import UsageError

    to_fill = list(cols)
    sumstats = sumstats.copy(deep=False)  # filled columns are added in place below
    df = _DOF if _DOF in sumstats.columns else None

    unknown = [col for col in to_fill if col not in FILL_DATA_TARGETS]
    if unknown:
        raise UsageError(f"cannot fill {unknown}; supported columns: {sorted(FILL_DATA_TARGETS)}")
    if not to_fill:
        log.write(" -No valid columns to fill.")
        return sumstats

    if not overwrite:
        existing_cols = [col for col in to_fill if _output_column(col) in sumstats.columns]
        to_fill = [col for col in to_fill if _output_column(col) not in sumstats.columns]
        if existing_cols:
            log.write(" -Skipping existing columns: {}".format(existing_cols))
    if not to_fill:
        log.write(" -All target columns already exist.")
        return sumstats

    log.write(" -Target columns: {}".format(to_fill))
    original = dict(sumstats.dtypes)  # the columns before filling, and their dtypes
    requested = list(to_fill)
    still_missing = set()
    if "EAF" in to_fill:
        to_fill.remove("EAF")
        fill_eaf(sumstats, log, ref_path=ref_path, ref_alt_freq=ref_alt_freq, mapper=mapper)
    if to_fill:
        still_missing = fill_iteratively(sumstats, to_fill, log, only_sig, df, sig_level, overwrite=overwrite)
    _keep_requested_only(sumstats, original, requested)

    if still_missing:
        log.write(" -Warning: Could not fill: {}".format(sorted(still_missing)))
    else:
        log.write(" -Successfully filled all requested columns.")

    gc.collect()
    return sumstats


def _output_column(target: str) -> str:
    """Column written for a fill target (``SIG`` writes ``SIGNIFICANT``)."""
    return "SIGNIFICANT" if target == "SIG" else target


def _keep_requested_only(sumstats: pd.DataFrame, original: dict, targets: List[str]) -> None:
    """Drop intermediate columns that were added but not requested; keep float dtypes on overwrite.

    P_MANTISSA and P_EXPONENT are kept together when either was requested. Columns that
    existed before filling are never dropped.
"""
    keep = {_output_column(t) for t in targets}
    if keep & _P_DECOMP_TARGETS:
        keep |= _P_DECOMP_TARGETS
    for col in [c for c in sumstats.columns if c not in original and c not in keep]:
        del sumstats[col]
    for col in keep & set(original):
        dtype = original[col]
        if pd.api.types.is_float_dtype(dtype) and sumstats[col].dtype != dtype:
            sumstats[col] = sumstats[col].astype(dtype)


def fill_eaf(
    sumstats: pd.DataFrame,
    log: Log,
    *,
    ref_path: Optional[Path],
    ref_alt_freq: str = "AF",
    mapper: Optional[ChromosomeMapper] = None,
) -> Tuple[int, int]:
    """Fill EAF from MAF and the reference ALT frequency (in place on ``sumstats``).

    Only variants with standardised CHR/POS (STATUS ``coords_ok``, when STATUS exists) and
    non-missing MAF are looked up. Variants with no inferred EAF (not found in the reference,
    or MAF missing) keep their existing EAF (missing when there was no EAF column); STATUS
    ``filled`` gets ``eaf`` only on the rows whose EAF was inferred.
    Raises ``InputError`` when CHR, POS, EA, NEA or MAF is absent and ``UsageError`` without
    ``ref_path``.
"""
    from gwaslab_agent.common.errors import InputError, UsageError

    needed = ["CHR", "POS", "EA", "NEA", "MAF"]
    missing = [c for c in needed if c not in sumstats.columns]
    if missing:
        raise InputError(f"filling EAF needs column(s) {missing}")
    if ref_path is None:
        raise UsageError("filling EAF needs ref_path, a reference VCF/BCF with ALT allele frequencies")
    log.write("    Filling EAF from MAF using {} in {}...".format(ref_alt_freq, ref_path))
    to_check = sumstats[needed].notna().all(axis=1)
    if "STATUS" in sumstats.columns:
        to_check &= is_status(sumstats["STATUS"], preset="coords_ok")
    log.write("    Checking variants: {}".format(int(to_check.sum())))

    ref_ea_af = _lookup_ref_ea_af(
        sumstats.loc[to_check, ["CHR", "POS", "EA", "NEA"]],
        ref_path=ref_path, ref_alt_freq=ref_alt_freq, mapper=mapper, log=log,
    )
    maf = sumstats.loc[to_check, "MAF"].astype("float64")
    flipped = ref_ea_af >= 0.5
    eaf = pd.Series(np.where(flipped, 1 - maf, maf), index=maf.index)
    eaf[ref_ea_af.isna()] = np.nan
    inferred = pd.Series(False, index=sumstats.index)
    inferred.loc[to_check] = eaf.notna().to_numpy()
    had_eaf = "EAF" in sumstats.columns
    kept = int((~inferred & sumstats["EAF"].notna()).sum()) if had_eaf else 0
    if not had_eaf:
        sumstats["EAF"] = np.nan
    sumstats.loc[inferred, "EAF"] = eaf[inferred.loc[to_check].to_numpy()]
    write_status(sumstats, inferred, filled="eaf")  # EAF from the panel, per row
    log.write("    Flipping MAF to obtain EAF for {} variants".format(int((flipped & ref_ea_af.notna()).sum())))
    log.write("    Inferred EAF for {} variants; kept the existing EAF for {} variants; EAF is missing for {} variants".format(
        int(inferred.sum()), kept, int(sumstats["EAF"].isna().sum())))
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
    from gwaslab_agent.io.formats.contigs import open_variant_file

    if mapper is None:
        with log.muted():
            mapper = ChromosomeMapper(log=log)
    mapper.detect_reference_format(str(ref_path))
    out = np.full(len(variants), np.nan)
    with open_variant_file(ref_path) as vcf:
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

def _dof_values(sumstats: pd.DataFrame, df: str) -> np.ndarray:
    """Degrees of freedom as float64, used as given (1.5 stays 1.5); missing or text values give NaN."""
    return pd.to_numeric(sumstats[df], errors="coerce").to_numpy(dtype="float64", na_value=np.nan)


def _chisq_logsf(sumstats: pd.DataFrame, df: Optional[str]) -> np.ndarray:
    """Natural log of the chi-square upper tail of CHISQ, with the DOF column (1 when absent)."""
    import scipy.stats as ss

    chisq = sumstats["CHISQ"].to_numpy(dtype="float64", na_value=np.nan)
    dof = _dof_values(sumstats, df) if df is not None and df in sumstats.columns else 1
    return ss.chi2.logsf(chisq, dof)


def fill_p(sumstats: pd.DataFrame, log: Log, df: Optional[str] = None, only_sig: bool = False, sig_level: float = 5e-8, overwrite: bool = False, filled_count: int = 0) -> Tuple[int, int]:
    """Fill P from MLOG10P, Z, BETA/SE or CHISQ (with the DOF column ``df`` when given).

    With ``only_sig`` and ``overwrite`` and an existing P, only rows with P < ``sig_level`` are
    recomputed; STATUS ``filled`` gets ``p`` on those rows.
"""
    if "MLOG10P" in sumstats.columns:
        source, new = "MLOG10P", _convert_mlog10p_to_p(sumstats["MLOG10P"])
    elif "Z" in sumstats.columns:
        source, new = "Z", _convert_z_to_p(sumstats["Z"])
    elif "BETA" in sumstats.columns and "SE" in sumstats.columns:
        source, new = "BETA/SE", _convert_z_to_p(_convert_betase_to_z(sumstats["BETA"], sumstats["SE"]))
    elif "CHISQ" in sumstats.columns:
        if df is None:
            source, new = "CHISQ", _convert_chisq_to_p(sumstats["CHISQ"])
        else:
            from scipy import stats

            chisq = sumstats["CHISQ"].to_numpy(dtype="float64", na_value=np.nan)
            source = "CHISQ/{}".format(df)
            new = pd.Series(stats.chi2.sf(chisq, _dof_values(sumstats, df)), index=sumstats.index)
    else:
        return 0, filled_count
    if only_sig and overwrite and "P" in sumstats.columns:
        rows = (sumstats["P"] < sig_level).to_numpy(dtype=bool, na_value=False)
        log.write("    Filling P from {} for {} variants with P < {}...".format(source, int(rows.sum()), sig_level))
        write_status(sumstats, rows, filled="p")
        sumstats["P"] = sumstats["P"].astype("float64").where(~rows, np.asarray(new, dtype="float64"))
    else:
        log.write("    Filling P from {}...".format(source))
        sumstats["P"] = new
    return 1, filled_count + 1


def _assign_mantissa_exponent(
    sumstats: pd.DataFrame,
    log10_p: Union[pd.Series, np.ndarray],
    cols: Tuple[str, ...] = ("P_MANTISSA", "P_EXPONENT"),
) -> None:
    """Write P_MANTISSA and/or P_EXPONENT (those in ``cols``) from log10(P) values."""
    values = log10_p.to_numpy() if isinstance(log10_p, pd.Series) else np.asarray(log10_p)
    mantissa, exponent = _conv.log10_p_to_mantissa_exponent(values)
    for col, value in (("P_MANTISSA", mantissa), ("P_EXPONENT", exponent)):
        if col in cols:
            sumstats[col] = pd.Series(value, index=sumstats.index)


def fill_p_mantissa_exponent(
    sumstats: pd.DataFrame,
    log: Log,
    df: Optional[str] = None,
    filled_count: int = 0,
    cols: Tuple[str, ...] = ("P_MANTISSA", "P_EXPONENT"),
) -> Tuple[int, int]:
    """Fill P_MANTISSA and P_EXPONENT (those in ``cols``) from MLOG10P, P, Z, or CHISQ."""
    if "MLOG10P" in sumstats.columns:
        log.write("    Filling P_MANTISSA/P_EXPONENT from MLOG10P...")
        log10_p = -sumstats["MLOG10P"].astype(np.float64)
    elif "P" in sumstats.columns:
        log.write("    Filling P_MANTISSA/P_EXPONENT from P...")
        p = sumstats["P"].astype(np.float64)
        if (p <= 0).any():
            log.write(
                "    Warning: P contains zero or negative values; prefer MLOG10P for extreme hits.",
            )
        with np.errstate(divide="ignore", invalid="ignore"):
            log10_p = np.log10(p)
    elif "Z" in sumstats.columns:
        log.write("    Filling P_MANTISSA/P_EXPONENT from Z...")
        log10_p = -_convert_z_to_mlog10p(sumstats["Z"])
    elif "CHISQ" in sumstats.columns:
        log.write("    Filling P_MANTISSA/P_EXPONENT from CHISQ...")
        log10_p = _chisq_logsf(sumstats, df) / np.log(10)
    else:
        return 0, filled_count

    _assign_mantissa_exponent(sumstats, log10_p, cols)
    return 1, filled_count + 2


def fill_z(sumstats: pd.DataFrame, log: Log, filled_count: int = 0) -> Tuple[int, int]:
    """Fill Z column from BETA/SE.
"""
    if "BETA" in sumstats.columns and "SE" in sumstats.columns:
        log.write("    Filling Z from BETA/SE...")
        sumstats["Z"] = _convert_betase_to_z(sumstats["BETA"], sumstats["SE"])
        return 1, filled_count + 1
    return 0, filled_count

def fill_chisq(sumstats: pd.DataFrame, log: Log, filled_count: int = 0) -> Tuple[int, int]:
    """Fill CHISQ column from Z, BETA/SE or P.
"""
    if "Z" in sumstats.columns:
        log.write("    Filling CHISQ from Z...")
        sumstats["CHISQ"] = _convert_z_to_chisq(sumstats["Z"])
        return 1, filled_count + 1
    if "BETA" in sumstats.columns and "SE" in sumstats.columns:
        log.write("    Filling CHISQ from BETA/SE...")
        sumstats["CHISQ"] = _convert_z_to_chisq(_convert_betase_to_z(sumstats["BETA"], sumstats["SE"]))
        return 1, filled_count + 1
    if "P" in sumstats.columns:
        log.write("    Filling CHISQ from P...")
        sumstats["CHISQ"] = _convert_p_to_chisq(sumstats["P"])
        return 1, filled_count + 1
    return 0, filled_count

def fill_or(sumstats: pd.DataFrame, log: Log, filled_count: int = 0) -> Tuple[int, int]:
    """Fill OR from BETA (OR_95L and OR_95U are separate targets).
"""
    if "BETA" in sumstats.columns:
        log.write("    Filling OR from BETA...")
        sumstats["OR"] = _convert_beta_to_or(sumstats["BETA"])
        return 1, filled_count + 1
    return 0, filled_count

def fill_or_95l(sumstats: pd.DataFrame, log: Log, filled_count: int = 0) -> Tuple[int, int]:
    """Fill OR_95L column from BETA/SE.
"""
    if "BETA" in sumstats.columns and "SE" in sumstats.columns:
        log.write("    Filling OR_95L from BETA/SE...")
        sumstats["OR_95L"] = _convert_betase_to_or_95l(sumstats["BETA"], sumstats["SE"])
        return 1, filled_count + 1
    return 0, filled_count

def fill_or_95u(sumstats: pd.DataFrame, log: Log, filled_count: int = 0) -> Tuple[int, int]:
    """Fill OR_95U column from BETA/SE.
"""
    if "BETA" in sumstats.columns and "SE" in sumstats.columns:
        log.write("    Filling OR_95U from BETA/SE...")
        sumstats["OR_95U"] = _convert_betase_to_or_95u(sumstats["BETA"], sumstats["SE"])
        return 1, filled_count + 1
    return 0, filled_count

def fill_beta(sumstats: pd.DataFrame, log: Log, filled_count: int = 0) -> Tuple[int, int]:
    """Fill BETA column from OR.
"""
    if "OR" in sumstats.columns:
        log.write("    Filling BETA from OR...")
        sumstats["BETA"] = _convert_or_to_beta(sumstats["OR"])
        return 1, filled_count + 1
    return 0, filled_count

def fill_se(sumstats: pd.DataFrame, log: Log, filled_count: int = 0) -> Tuple[int, int]:
    """Fill SE column from BETA/P, OR/OR_95U, or OR/OR_95L.
"""
    if "BETA" in sumstats.columns and "P" in sumstats.columns:
        log.write("    Filling SE from BETA/P...")
        sumstats["SE"] = _convert_betap_to_se(sumstats["BETA"], sumstats["P"])
        return 1, filled_count + 1
    
    if "OR" in sumstats.columns and "OR_95U" in sumstats.columns:
        log.write("    Filling SE from OR/OR_95U...")
        sumstats["SE"] = _convert_or_or95u_to_se(sumstats["OR"], sumstats["OR_95U"])
        return 1, filled_count + 1
    
    if "OR" in sumstats.columns and "OR_95L" in sumstats.columns:
        log.write("    Filling SE from OR/OR_95L...")
        sumstats["SE"] = _convert_or_or95l_to_se(sumstats["OR"], sumstats["OR_95L"])
        return 1, filled_count + 1
    
    return 0, filled_count


def _derive_mlog10p(sumstats: pd.DataFrame, df: Optional[str] = None) -> Tuple[Optional[pd.Series], Optional[str]]:
    """-log10(P) computed without writing any column, and the column(s) it came from.

    Tries Z, then BETA/SE (via Z), then CHISQ with the DOF column ``df`` (only when given),
    then P. Z and CHISQ use log-survival functions, so P below the float64 range is kept.
    Returns ``(None, None)`` when none of these columns exist.
"""
    cols = sumstats.columns
    if "Z" in cols:
        return _convert_z_to_mlog10p(sumstats["Z"]), "Z"
    if "BETA" in cols and "SE" in cols:
        return _convert_z_to_mlog10p(_convert_betase_to_z(sumstats["BETA"], sumstats["SE"])), "BETA/SE"
    if "CHISQ" in cols and df is not None and df in cols:
        return pd.Series(-_chisq_logsf(sumstats, df) / np.log(10), index=sumstats.index), "CHISQ/{}".format(df)
    if "P" in cols:
        with np.errstate(divide="ignore"):  # P = 0 gives inf; fill_mlog10p reports it
            return _convert_p_to_mlog10p(sumstats["P"]), "P"
    return None, None


def fill_mlog10p(sumstats: pd.DataFrame, log: Log, df: Optional[str] = None, filled_count: int = 0) -> Tuple[int, int]:
    """Fill MLOG10P (see ``_derive_mlog10p``); when none of its inputs exist, P is filled first."""
    values, source = _derive_mlog10p(sumstats, df)
    if values is None and "P" not in sumstats.columns:
        fill_p(sumstats, log, df=df)  # an intermediate P; fill_data drops it when not requested
        values, source = _derive_mlog10p(sumstats, df)
    if values is None:
        return 0, filled_count
    log.write("    Filling MLOG10P from {}...".format(source))
    zero = int(np.isposinf(np.asarray(values, dtype="float64")).sum()) if source == "P" else 0
    if zero:
        log.warning(f"{zero} variants have P = 0: MLOG10P is inf there. Fill from BETA/SE or Z "
                    "for a finite value.")
    sumstats["MLOG10P"] = values
    return 1, filled_count + 1

def fill_maf(sumstats: pd.DataFrame, log: Log, filled_count: int = 0) -> Tuple[int, int]:
    """Fill MAF column from EAF.
"""
    if "EAF" in sumstats.columns:
        log.write("    Filling MAF from EAF...")
        sumstats["MAF"] = _convert_eaf_to_maf(sumstats["EAF"])
        return 1, filled_count + 1
    return 0, filled_count

def fill_sig(sumstats: pd.DataFrame, log: Log, sig_level: float = 5e-8, filled_count: int = 0) -> Tuple[int, int]:
    """Fill the SIGNIFICANT column (target ``SIG``) from P or MLOG10P; missing values give False.
"""
    if "P" in sumstats.columns:
        log.write("    Filling SIGNIFICANT from P (threshold={})...".format(sig_level))
        is_sig = sumstats["P"] < sig_level
    elif "MLOG10P" in sumstats.columns:
        log.write("    Filling SIGNIFICANT from MLOG10P (threshold={})...".format(sig_level))
        is_sig = sumstats["MLOG10P"] > np.log10(1/sig_level)
    else:
        return 0, filled_count
    sumstats["SIGNIFICANT"] = is_sig.to_numpy(dtype=bool, na_value=False)
    return 1, filled_count + 1

####################################################################################################################

def fill_iteratively(sumstats: pd.DataFrame, to_fill: List[str], log: Log, only_sig: bool, df: Optional[str], sig_level: float, overwrite: bool = False) -> set:
    """Fill the targets in ``to_fill`` in rounds, as newly filled columns may feed later ones.

    Columns are written in place on ``sumstats``; an intermediate P may be added for MLOG10P
    (``fill_data`` removes columns that were not requested). Returns the targets not filled.

Parameters
    sumstats: DataFrame to fill
    to_fill: Target names to fill
    log: Log object for messages
    only_sig: With ``overwrite``, recompute P only for rows with P < ``sig_level``
    df: Degrees of freedom column name
    sig_level: Significance threshold
    overwrite: Whether the targets are being recomputed (passed to ``fill_p``)
"""
    fill_functions = {
        "OR": lambda: fill_or(sumstats, log),
        "OR_95L": lambda: fill_or_95l(sumstats, log),
        "OR_95U": lambda: fill_or_95u(sumstats, log),
        "BETA": lambda: fill_beta(sumstats, log),
        "SE": lambda: fill_se(sumstats, log),
        "P": lambda: fill_p(sumstats, log, only_sig=only_sig, df=df, sig_level=sig_level, overwrite=overwrite),
        "Z": lambda: fill_z(sumstats, log),
        "CHISQ": lambda: fill_chisq(sumstats, log),
        "MLOG10P": lambda: fill_mlog10p(sumstats, log, df=df),
        "MAF": lambda: fill_maf(sumstats, log),
        "SIG": lambda: fill_sig(sumstats, log, sig_level=sig_level),
    }
    remaining = set(to_fill)
    for round_num in range(1, len(remaining) + 2):
        round_filled = []
        for col in [c for c in _FILL_ORDER if c in remaining]:
            if col not in remaining:
                continue
            if col in _P_DECOMP_TARGETS:
                write = tuple(c for c in sorted(_P_DECOMP_TARGETS) if c in remaining or c not in sumstats.columns)
                status, _ = fill_p_mantissa_exponent(sumstats, log, df=df, cols=write)
                if status == 1:
                    filled = [c for c in sorted(_P_DECOMP_TARGETS) if c in remaining]
                    remaining -= _P_DECOMP_TARGETS
                    round_filled.extend(filled)
            elif fill_functions[col]()[0] == 1:
                remaining.remove(col)
                round_filled.append(col)
        _log_round_results(round_num, round_filled, remaining, log)
        if not remaining or not round_filled:
            break
    return remaining


def _log_round_results(
    round_num: int, 
    round_filled: List[str], 
    remaining: List[str], 
    log: Log
) -> None:
    """Log the results of a filling round.
"""
    if round_filled:
        log.write("  [Round {}] Filled: {}".format(round_num, round_filled))
        if remaining:
            log.write("  [Round {}] Remaining: {}".format(round_num, sorted(remaining)))
        else:
            log.write("  [Round {}] All columns filled!".format(round_num))
    elif remaining:
        log.write("  [Round {}] No progress. Unable to fill: {}".format(round_num, sorted(remaining)))

         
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

def rank_based_int(series: pd.Series, c: float = 3/8) -> np.ndarray:
    """Perform rank-based inverse normal transformation.
    
Parameters
----------
series : pd.Series
    Input series to transform
c : float, default 3/8
    Blom's constant for rank transformation
Returns
-------
numpy.ndarray
    Normal quantiles in input row order, with missing positions preserved.
"""
    from gwaslab_agent.algorithm.core.phenotype import inverse_normal_ranks

    observed = series.notna().to_numpy()
    ranks = np.full(len(series), np.nan)
    ranks[observed] = series[observed].rank().to_numpy()
    return inverse_normal_ranks(ranks, c)


################################################################################################################################################################################

def _get_multi_min(
    sumstats_multi: pd.DataFrame,
    *,
    col: str,
    nstudy: int,
    log: Log
) -> pd.DataFrame:
    """Add ``<col>_MIN`` and ``<col>_MIN_COL`` (the minimum over ``<col>_1``..``<col>_n``)."""
    sumstats_multi = sumstats_multi.copy(deep=False)  # two columns are added in place below
    cols =[]
    for i in range(nstudy):
        single_header = "{}_{}".format(col, i + 1)
        if single_header in sumstats_multi.columns:
            cols.append(single_header)

    combined_header = "{}_{}".format(col, "MIN")
    log.write("  -Filling {} using {}".format(combined_header,",".join(cols)))
    sumstats_multi[combined_header] = sumstats_multi[cols].min(axis=1)
    
    combined_header_index = "{}_{}_COL".format(col, "MIN")
    sumstats_multi[combined_header_index] = sumstats_multi[cols].idxmin(axis=1)
    return sumstats_multi
