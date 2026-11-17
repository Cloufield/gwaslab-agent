"""L2 qc: standardise IDs (SNPID/rsID) and remove duplicates.

Every public function takes ``sumstats: pd.DataFrame`` first, everything else keyword-only, and
returns a new DataFrame; the input is never modified (ARCHITECTURE.md §5.3). STATUS digits are
updated here; metadata is updated by the L4 op. CHR/POS: ``qc/fix_chr_pos``; alleles and indel
normalisation: ``qc/fix_allele``; statistic flips: ``qc/flip``; sorting: ``qc/sort``; shared
helpers: ``qc/fix_helpers``.
"""

from typing import Literal, Optional
import pandas as pd

from gwaslab.schema.status import vchange_status, status_match
from gwaslab.common.log import Log
from gwaslab.common.version import _get_version
from gwaslab.common.decorators import with_logging

from gwaslab.reference.common_data import NA_STRINGS

from gwaslab.schema.dtypes import categorical_safe_str
from gwaslab.schema.dtypes import is_valid_dtype
from gwaslab.common.patterns import RSID_PATTERN, SNPID_PATTERN_EXTRACT, FLAGS, SNPID_SEP_PATTERN, SNPID_PATTERN_STRIP
from gwaslab.schema.dtypes import check_dataframe_shape
from gwaslab.qc.fill import fill_extreme_mlog10p
from gwaslab.qc.fix_helpers import _arrow_strings_back, _has_columns, _pl_status_steps, _status_back, _status_frame_column
from gwaslab.qc.sort import sort_coordinate


_SNPID_PATTERN_EXTRACT_CI = SNPID_PATTERN_EXTRACT.replace("chr", "[cC][hH][rR]").replace("[ACGT]", "[ACGTacgt]")
_RSID_PATTERN_CI = RSID_PATTERN.replace("^rs", "^[rR][sS]")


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
