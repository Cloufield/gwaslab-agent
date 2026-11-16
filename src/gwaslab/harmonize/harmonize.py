"""L2 harmonize: rsID -> CHR:POS, reference-sequence check and shared STATUS helpers."""
from typing import TYPE_CHECKING, Optional, List, Tuple, Union, Dict, Any
import pandas as pd
import numpy as np
import gc
import os
from gwaslab.common.log import Log
from gwaslab.io.formats.fasta import build_fasta_records, load_and_build_fasta_records

if TYPE_CHECKING:
    from gwaslab.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab.qc.fix_sumstats import _fix_chr
from gwaslab.qc.fix_sumstats import _fix_pos
from gwaslab.qc.fix_sumstats import _sort_column
from gwaslab.harmonize.steps import harmonize_step, resolve_mapper
from gwaslab.harmonize.run_plan import (
    collect_reference_file_info,
    estimate_run_plan,
)
from gwaslab.qc.fix_sumstats import _sort_coordinate
from gwaslab.schema.dtypes import categorical_safe_str
from gwaslab.schema.dtypes import categorical_str_len
from gwaslab.schema.chromosomes import get_chr_list
from gwaslab.algorithm.allele.complement import _maketrans
from gwaslab.schema.status import ensure_status_int, vchange_status

### CONSTANTS AND MAPPINGS ###
# Epsilon for floating point precision in frequency comparisons
# Used to handle floating point precision issues when comparing MAF values at threshold
FREQ_COMPARISON_EPSILON = 1e-6

# Temporary column: ALT AF of the allele-swapped VCF record (REF=EA, ALT=NEA).
# Filled only during infer_strand when both records exist; dropped before return.
INDEL_SWAPPED_AF_COL = "_INDEL_SWAPPED_AF"


def _indel_digit7_from_two_records_vec(
    af_direct: np.ndarray,
    af_swapped: np.ndarray,
    eaf: np.ndarray,
    daf_tolerance: float,
    ref_maf_threshold: float,
) -> np.ndarray:
    """STATUS digit 7 when both a direct and a swapped-allele VCF record exist.

    Independent DAFs (not 1-AF of the other record). Tie keeps alleles (3).
    Returns 3 (direct), 6 (rewrite to swapped record), 7 (DAF too large), or 8 (both fail MAF).
    """
    af_direct = np.asarray(af_direct, dtype=float)
    af_swapped = np.asarray(af_swapped, dtype=float)
    eaf = np.asarray(eaf, dtype=float)
    ok_direct = np.minimum(af_direct, 1.0 - af_direct) <= ref_maf_threshold + FREQ_COMPARISON_EPSILON
    ok_swapped = np.minimum(af_swapped, 1.0 - af_swapped) <= ref_maf_threshold + FREQ_COMPARISON_EPSILON
    daf_direct = np.where(ok_direct, np.abs(af_direct - eaf), np.inf)
    daf_swapped = np.where(ok_swapped, np.abs(af_swapped - (1.0 - eaf)), np.inf)
    both_fail_maf = ~ok_direct & ~ok_swapped
    direct_wins_or_tie = daf_direct <= daf_swapped
    best = np.where(direct_wins_or_tie, daf_direct, daf_swapped)
    digit = np.where(
        both_fail_maf,
        8,
        np.where(
            best >= daf_tolerance,
            7,
            np.where(direct_wins_or_tie, 3, 6),
        ),
    )
    return digit.astype(np.int64)


### HELPER FUNCTIONS FOR STATUS OPTIMIZATION ###
def _extract_status_digit(status_series: pd.Series, digit: int) -> pd.Series:
    """Extract a specific digit from status codes (optimized version).

Parameters
----------
status_series : pd.Series
    Series of status codes (7-digit integers)
digit : int
    Digit position (1-indexed from left: 1=leftmost, 7=rightmost)
Returns
-------
pd.Series
    Series of extracted digits (0-9)
"""
    status_int = status_series.astype('int64')
    # For 7-digit number: digit 7 (rightmost) = status_int % 10
    #                    digit 6 = (status_int // 10) % 10
    #                    digit 5 = (status_int // 100) % 10
    #                    digit 4 = (status_int // 1000) % 10
    power = 10 ** (7 - digit)
    return (status_int // power) % 10


def _rsid_assignment_eligible(status_series: pd.Series) -> pd.Series:
    """STATUS rows eligible for rsID assignment: digit 4 = 0, digit 5 in 0–4."""
    digit_4 = _extract_status_digit(status_series, 4)
    digit_5 = _extract_status_digit(status_series, 5)
    return (digit_4 == 0) & (digit_5.isin([0, 1, 2, 3, 4]))


def _rsid_invalid_mask(rsid_series: pd.Series) -> pd.Series:
    """True where rsID is missing or not ``rs[0-9]+`` (NA counts as invalid)."""
    return ~rsid_series.astype("string").str.match(r"^rs[0-9]+$", na=False)


def _prepare_rsid_overwrite(
    sumstats: pd.DataFrame,
    *,
    overwrite: str = "empty",
    rsid: str = "rsID",
    status: str = "STATUS",
    log: Log,
    verbose: bool = True,
) -> pd.DataFrame:
    """Apply overwrite once to existing rsIDs before TSV/VCF fill-empty cascade.

    Eligible rows use STATUS digit 4 = 0 and digit 5 in 0–4. ``overwrite``
    decides which of those existing rsIDs may be replaced:

    - ``"empty"``: leave existing values; later steps fill NA only
    - ``"invalid"``: clear non-``rs[0-9]+`` values (including NA) on eligible rows
    - ``"all"``: clear all eligible rsIDs
    """
    sumstats = sumstats.copy(deep=False)  # rsID is written below
    if rsid not in sumstats.columns:
        sumstats[rsid] = pd.Series(pd.NA, index=sumstats.index, dtype="string")
    else:
        sumstats[rsid] = sumstats[rsid].astype("string")

    if status not in sumstats.columns:
        log.write(" -STATUS column not found; skip rsID overwrite preparation...", verbose=verbose)
        return sumstats

    eligible = _rsid_assignment_eligible(sumstats[status])
    if overwrite == "empty":
        log.write(" -rsID overwrite mode: empty (fill missing eligible rsIDs only)...", verbose=verbose)
    elif overwrite == "invalid":
        clear_mask = eligible & _rsid_invalid_mask(sumstats[rsid])
        n_clear = int(clear_mask.sum())
        sumstats.loc[clear_mask, rsid] = pd.NA
        log.write(
            " -rsID overwrite mode: invalid (cleared {} eligible non-rsID values)...".format(n_clear),
            verbose=verbose,
        )
    elif overwrite == "all":
        n_clear = int(eligible.sum())
        sumstats.loc[eligible, rsid] = pd.NA
        log.write(
            " -rsID overwrite mode: all (cleared {} eligible rsIDs)...".format(n_clear),
            verbose=verbose,
        )
    else:
        raise ValueError("overwrite must be 'all', 'invalid', or 'empty'")
    return sumstats

PADDING_VALUE = 100

# chr(0) should not be used in the mapping dict because it's a reserved value.
# Instead of starting from chr(1), we start from chr(2) because this could be useful in the future
# to compute the complementary allele with a simple XOR operation (e.g. 2 ^ 1 = 3, 3 ^ 1 = 2, 4 ^ 1 = 5, 5 ^ 1 = 4, ...)
MAPPING = {
    "A": chr(2),
    "T": chr(3),
    "C": chr(4),
    "G": chr(5),
    "N": chr(6),
}
assert all(value != chr(0) for value in MAPPING.values()), "Mapping in the dictionary should not be equal to chr(0). This is a reserved value"

_COMPLEMENTARY_MAPPING = {
    "A": "T",
    "C": "G",
    "G": "C",
    "T": "A",
    "N": "N",
}
COMPLEMENTARY_MAPPING = {k: MAPPING[v] for k,v in _COMPLEMENTARY_MAPPING.items()}

TRANSLATE_TABLE = _maketrans(MAPPING)
TRANSLATE_TABLE_COMPL = _maketrans(COMPLEMENTARY_MAPPING)

#20220808
#################################################################################################################

####################################################################################################################

def _process_chrpos_task(task: Tuple[Any, ...]) -> pd.DataFrame:
    """Helper function for parallel processing of chromosome position tasks.
    This must be a module-level function to be picklable for multiprocessing.

Parameters
----------
task : tuple
    (dataframe, h5_file_path, chr_num, group, build, status, chrom, pos, log, task_num, verbose)
Returns
-------
DataFrame
    Updated subset of summary statistics with merged data.
"""
    df, h5_file, chr_num, group, build, status, chrom, pos, log, task_num, verbose = task
    return merge_chrpos(df, h5_file, chr_num, group, build, status, chrom, pos, log, task_num, verbose)

def merge_chrpos(
    sumstats_part: pd.DataFrame,
    h5_file_path: str,
    chr_num: Optional[int],
    group: int,
    build: str,
    status: str,
    chrom: str = "CHR",
    pos: str = "POS",
    log: Optional[Log] = None,
    task_num: Optional[int] = None,
    verbose: bool = True
) -> pd.DataFrame:
    """Merge chromosome position data from HDF5 group into sumstats_part using index-based matching.

    Simple and efficient version using pandas index operations:
    - Loads reference data from HDF5 with rsn as index
    - Uses pandas index intersection for fast matching
    - Vectorized assignment
    - Supports modulo 10 grouping (group_0 through group_9)
    - CHR extracted from filename (not stored in HDF5 since each file is chromosome-specific)
    - Uses rsn as index for efficient matching

Parameters
----------
sumstats_part : DataFrame
    Subset of summary statistics to update. Must have "rsn" as index.
h5_file_path : str
    Path to the chromosome-specific HDF5 file.
chr_num : int or None
    Chromosome number (extracted from filename). None for old single-file format.
group : int
    Group number (0-9 for mod10 grouping).
build : str
    Genome build version.
status : str
    Column name for status codes.
chrom : str, default "CHR"
    Column name for chromosome values.
pos : str, default "POS"
    Column name for position values.
log : Log, optional
    Logging object for progress output.
task_num : int, optional
    Task number for progress tracking.
verbose : bool, default True
    Verbose output.
Returns
-------
DataFrame
    Updated subset of summary statistics with merged data (rsn as index).
"""
    # Print task number if provided (no time, space at end)
    if log is not None and task_num is not None:
        log.write("{}".format(task_num), verbose=verbose, show_time=False, end=" ")

    # Validate group is within expected range (0-9 for mod10 grouping)
    if group is None or not (0 <= group <= 9):
        return sumstats_part

    # Ensure rsn is the index
    if sumstats_part.index.name != "rsn":
        if "rsn" in sumstats_part.columns:
            sumstats_part = sumstats_part.set_index("rsn")
        else:
            # Cannot proceed without rsn
            return sumstats_part

    try:
        # Use HDFStore context manager for efficient reading
        with pd.HDFStore(h5_file_path, mode='r') as store:
            key = "group_{}".format(group)
            if key in store:
                # Read reference data as DataFrame
                ref_df = store[key]

                # Ensure rsn is the index in reference DataFrame
                if ref_df.index.name != "rsn":
                    if "rsn" in ref_df.columns:
                        ref_df = ref_df.set_index("rsn")
                    else:
                        # Cannot find rsn, skip this group
                        return sumstats_part

                # Find intersection of indices (matched variants)
                matched_rsn = sumstats_part.index.intersection(ref_df.index)

                if len(matched_rsn) > 0:
                    # Ensure STATUS is integer before assignment
                    sumstats_part = ensure_status_int(sumstats_part, status)

                    # Update status codes for fixable variants
                    sumstats_part.loc[matched_rsn, status] = vchange_status(
                        sumstats_part.loc[matched_rsn, status], 1, "139", 3*int(build[0]))
                    sumstats_part.loc[matched_rsn, status] = vchange_status(
                        sumstats_part.loc[matched_rsn, status], 2, "987", 3*int(build[1]))

                    # Assign CHR from parameter (only if chr_num is provided and CHR is missing)
                    if chr_num is not None:
                        if chrom in sumstats_part.columns:
                            # Only assign CHR if it's missing (preserve existing values)
                            # Get CHR values for matched variants
                            matched_chr = sumstats_part.loc[matched_rsn, chrom]
                            # Find which ones are missing
                            missing_chr_indices = matched_chr[matched_chr.isna()].index
                            if len(missing_chr_indices) > 0:
                                sumstats_part.loc[missing_chr_indices, chrom] = chr_num
                        else:
                            sumstats_part[chrom] = pd.Series(dtype="Int64", index=sumstats_part.index)
                            sumstats_part.loc[matched_rsn, chrom] = chr_num

                    # Assign POS values from reference DataFrame (only if POS is missing)
                    if pos in sumstats_part.columns:
                        # Only assign POS if it's missing (preserve existing values)
                        # Get POS values for matched variants
                        matched_pos = sumstats_part.loc[matched_rsn, pos]
                        # Find which ones are missing
                        missing_pos_indices = matched_pos[matched_pos.isna()].index
                        if len(missing_pos_indices) > 0:
                            sumstats_part.loc[missing_pos_indices, pos] = ref_df.loc[missing_pos_indices, "POS"].astype("Int64")
                    else:
                        sumstats_part[pos] = pd.Series(dtype="Int64", index=sumstats_part.index)
                        sumstats_part.loc[matched_rsn, pos] = ref_df.loc[matched_rsn, "POS"].astype("Int64")
    except Exception as e:
        # Silently pass on errors (group might not exist or other issues)
        # In production, you might want to log this for debugging
        pass
    return sumstats_part

@harmonize_step(
    start_to_msg="assign CHR and POS using rsIDs",
    finished_msg="assigning CHR and POS using rsIDs",
    start_cols=["rsID"],
    start_function=".rsid_to_chrpos()",
    on_missing_cols="skip",
)
def _parallelize_rsid_to_chrpos(
    sumstats: pd.DataFrame,
    *,
    rsid: str = "rsID",
    chrom: str = "CHR",
    pos: str = "POS",
    path: Optional[str] = None,
    ref_rsid_to_chrpos_vcf: Optional[str] = None,
    ref_rsid_to_chrpos_hdf5: Optional[str] = None,
    build: str = "99",
    status: str = "STATUS",
    threads: int = 4,
    block_size: Optional[int] = None,
    log: Log,
    verbose: bool = True,
) -> pd.DataFrame:
    """Assign CHR and POS using rsIDs (uses fast HDF5-based parallel processing).

    This function uses optimized HDF5-based parallel processing which is much faster than
    the old TSV-based approach. It requires an HDF5 reference file (generated from VCF using
    `process_vcf_to_hfd5()`) or will auto-generate the path from a VCF reference file.

    This function assigns CHR and POS values to summary statistics by matching rsIDs against
    reference HDF5 files (one per chromosome) containing rsID to POS mappings. The HDF5 files
    are typically generated from a VCF file using `process_vcf_to_hfd5()` and contain
    precomputed POS values grouped by modulo 10 (rsID % 10). CHR is extracted from the filename.
    The function processes data in parallel using multiple CPU cores for improved performance
    on large datasets.

Parameters
----------
sumstats : pd.DataFrame
    Input summary statistics DataFrame containing variant data.
rsid : str, default "rsID"
    Column name containing rsID values in `sumstats`.
chrom : str, default "CHR"
    Column name for chromosome values to be updated.
pos : str, default "POS"
    Column name for position values to be updated.
path : str, optional
    Path to the HDF5 reference file. If not provided, must specify either `ref_rsid_to_chrpos_vcf`
    or `ref_rsid_to_chrpos_hdf5`.
ref_rsid_to_chrpos_vcf : str, optional
    Path to VCF file containing rsID to CHR:POS mappings. If provided, the corresponding HDF5 file
    path will be automatically generated using the mod10 naming convention.
ref_rsid_to_chrpos_hdf5 : str, optional
    Path to pre-generated HDF5 file containing rsID to CHR:POS mappings. Takes precedence over
    `ref_rsid_to_chrpos_vcf`.
build : str, default "99"
    Reference genome build identifier. "99" indicates unknown or unspecified build.
status : str, default "STATUS"
    Column name for status codes in `sumstats`.
threads : int, default 4
    Number of threads to use for parallel processing.
block_size : int, optional
    **Deprecated**: This parameter is ignored. The function now uses modulo 10 grouping
    (rsID % 10) to match the HDF5 file structure created by `process_vcf_to_hfd5()`.
verbose : bool, default True
    If True, print progress messages.
log : gwaslab.g_Log.Log
    Logging object for recording process information.
Returns
-------
pd.DataFrame
    New summary statistics DataFrame with CHR and POS values assigned based on rsID matches.
    Variants without valid rsIDs or matches will retain original values (or NaN if new columns were
    created).

Notes
-----
    - The HDF5 reference files are organized as one file per chromosome with groups named
      "group_0" through "group_9" (based on rsID % 10), each containing a DataFrame with
      columns "rsn" (int64) and "POS" (int32). CHR is extracted from the filename.
    - This function uses modulo 10 grouping to match the HDF5 structure created by
      `process_vcf_to_hfd5()`.
    - The HDF5 files follow the naming convention:
      `{vcf_file_name}.chr{chr_num}.rsID_CHR_POS_mod10.h5`
    - Non-valid rsIDs (containing non-numeric characters after "rs") are processed separately.
    - Optimized with vectorized operations and efficient HDF5 access using pandas index operations.
"""
    import os
    import glob
    import re
    from multiprocessing import Pool

    # ============================================================================
    # Step 2: Determine HDF5 file/directory path
    # ============================================================================
    if ref_rsid_to_chrpos_hdf5 is not None:
        path = ref_rsid_to_chrpos_hdf5
    elif ref_rsid_to_chrpos_vcf is not None:
        vcf_file_name = os.path.basename(ref_rsid_to_chrpos_vcf)
        vcf_dir_path = os.path.dirname(ref_rsid_to_chrpos_vcf)
        if vcf_dir_path == "":
            vcf_dir_path = "."
        # process_vcf_to_hfd5 returns a directory with separate files per chromosome
        path = vcf_dir_path

    if path is None:
        raise ValueError(
            "Please provide path to HDF5 file or VCF file "
            "(via ref_rsid_to_chrpos_hdf5 or ref_rsid_to_chrpos_vcf)."
        )

    # ============================================================================
    # Step 3: Preprocess rsIDs - extract numeric part
    # ============================================================================
    # Strip first 2 characters and convert to numeric (simple and fast)
    rsid_processed = categorical_safe_str(sumstats[rsid]).str[2:]
    sumstats = sumstats.assign(rsn=pd.to_numeric(rsid_processed, errors="coerce").astype("Int64"))

    # Log processing parameters
    log.write(" -Source hdf5 file: ", path, verbose=verbose)
    log.write(" -Threads to use: ", threads, verbose=verbose)
    log.write(" -Grouping method: modulo 10 (rsID % 10)", verbose=verbose)

    # ============================================================================
    # Step 4: Separate valid and invalid rsIDs
    # ============================================================================
    input_columns = sumstats.columns
    rsn_isna = sumstats["rsn"].isna()

    sumstats_nonrs = sumstats.loc[rsn_isna, :]
    sumstats_rs = sumstats.loc[~rsn_isna, :]

    log.write(" -Non-Valid rsIDs: ", sumstats_nonrs.shape[0], verbose=verbose)
    log.write(" -Valid rsIDs: ", len(sumstats_rs), verbose=verbose)

    # Early return if no valid rsIDs
    if len(sumstats_rs) == 0:
        log.write(" -No valid rsIDs to process", verbose=verbose)
        return sumstats_nonrs.drop(columns=["rsn"], errors='ignore')

    # ============================================================================
    # Step 5: Find HDF5 chromosome files and create mapping
    # ============================================================================
    # Build mapping of chromosome number -> HDF5 file path
    chr_to_h5_file = {}
    if os.path.isdir(path):
        # Look for chromosome-specific files (new design)
        h5_files = glob.glob(os.path.join(path, "*.chr*.rsID_CHR_POS_mod10.h5"))
        if h5_files:
            # New format: extract chromosome number from each filename
            for h5_file in h5_files:
                match = re.search(r'\.chr(\d+)\.', os.path.basename(h5_file))
                if match:
                    chr_to_h5_file[int(match.group(1))] = h5_file
        else:
            # Fallback: try old single-file format
            h5_files = glob.glob(os.path.join(path, "*.rsID_CHR_POS_mod10.h5"))
            if h5_files:
                chr_to_h5_file[None] = h5_files[0]
        if not chr_to_h5_file:
            raise ValueError(f"No HDF5 files found in directory: {path}")
    else:
        # Path is a single file (backward compatibility)
        chr_to_h5_file[None] = path

    log.write(" -Found HDF5 files for {} chromosome(s)".format(len(chr_to_h5_file)), verbose=verbose)

    # ============================================================================
    # Step 6: Initialize columns and prepare for processing
    # ============================================================================
    # Initialize CHR and POS columns if they don't exist
    if chrom not in input_columns:
        log.write(" -Initiating CHR ... ", verbose=verbose)
        sumstats_rs[chrom] = pd.Series(dtype="Int64", index=sumstats_rs.index)
    if pos not in input_columns:
        log.write(" -Initiating POS ... ", verbose=verbose)
        sumstats_rs[pos] = pd.Series(dtype="Int64", index=sumstats_rs.index)

    # Assign groups and set rsn as index for efficient matching
    sumstats_rs["group"] = sumstats_rs["rsn"] % 10
    sumstats_rs = sumstats_rs.set_index("rsn")

    # ============================================================================
    # Step 7: Create processing tasks
    # ============================================================================
    # Check if CHR column has values
    has_chr = chrom in sumstats_rs.columns and sumstats_rs[chrom].notna().any()

    tasks = []
    if has_chr and None not in chr_to_h5_file:
        # Process by chromosome: group data by chromosome, then by group
        log.write(" -Processing by chromosome (CHR column available)", verbose=verbose)
        for chr_num, chr_df in sumstats_rs.groupby(chrom):
            if chr_num in chr_to_h5_file:
                h5_file = chr_to_h5_file[chr_num]
                for group_id, group_df in chr_df.groupby("group"):
                    tasks.append((group_df, h5_file, int(chr_num), int(group_id), build, status, chrom, pos, log, len(tasks) + 1, verbose))
    else:
        # Search across all chromosomes: group by group, try all chromosome files
        log.write(" -Searching across all chromosomes (CHR column not available or single-file format)", verbose=verbose)
        for group_id, group_df in sumstats_rs.groupby("group"):
            for chr_num, h5_file in chr_to_h5_file.items():
                tasks.append((group_df, h5_file, chr_num, int(group_id), build, status, chrom, pos, log, len(tasks) + 1, verbose))

    log.write(" -Created {} processing tasks: ".format(len(tasks)), verbose=verbose)

    # ============================================================================
    # Step 8: Parallel lookup and assignment
    # ============================================================================
    if tasks:
        with Pool(threads) as pool:
            sumstats_rs_list = pool.map(_process_chrpos_task, tasks)

        # Print newline after all tasks complete
        log.write("", verbose=verbose, show_time=False, end="\n")

        # Concatenate preserving rsn index
        sumstats_rs = pd.concat(sumstats_rs_list)

        # Deduplicate if we searched across all chromosomes (keep matches with CHR/POS)
        if not has_chr or None in chr_to_h5_file:
            # Sort by match status (matched variants first), then deduplicate
            if chrom in sumstats_rs.columns and pos in sumstats_rs.columns:
                sumstats_rs['_match_priority'] = (sumstats_rs[chrom].notna() & sumstats_rs[pos].notna()).astype(int)
                sumstats_rs = sumstats_rs.sort_values(by='_match_priority', ascending=False, kind='mergesort')
                sumstats_rs = sumstats_rs.drop(columns=['_match_priority'])
            sumstats_rs = sumstats_rs[~sumstats_rs.index.duplicated(keep='first')]

        # Log match statistics
        if chrom in sumstats_rs.columns and pos in sumstats_rs.columns:
            matched = (sumstats_rs[chrom].notna() & sumstats_rs[pos].notna()).sum()
            log.write(" -Variants matched: {} / {}".format(matched, len(sumstats_rs)), verbose=verbose)
    else:
        log.write(" -No tasks to process", verbose=verbose)

    # ============================================================================
    # Step 9: Merge results and cleanup
    # ============================================================================
    log.write(" -Merging group data... ", verbose=verbose)

    # Drop temporary columns and reset index
    sumstats_rs = sumstats_rs.drop(columns=["group"], errors='ignore').reset_index()
    sumstats_nonrs = sumstats_nonrs.drop(columns=["rsn"], errors='ignore')

    # Merge back valid and invalid rsIDs
    log.write(" -Append data... ", verbose=verbose)
    sumstats = pd.concat([sumstats_rs, sumstats_nonrs], ignore_index=True)

    # ============================================================================
    # Step 10: Post-processing and validation
    # ============================================================================
    sumstats = _fix_chr(sumstats, log=log, verbose=verbose)
    sumstats = _fix_pos(sumstats, log=log, verbose=verbose)
    sumstats = _sort_column(sumstats, log=log, verbose=verbose)
    return sumstats
####################################################################################################################
# old version
#20240320 check if non-effect allele is aligned with reference genome
def _fast_check_status(
    x: pd.DataFrame,
    record: np.ndarray,
    starting_positions: np.ndarray,
    records_len: np.ndarray,
    powers_of_10: np.ndarray,
    chrom_order: np.ndarray
) -> np.ndarray:
    """Check if non-effect allele (NEA) is aligned with reference genome using vectorized operations.

    This function efficiently checks alignment status for multiple variants against a reference genome
    using numpy vectorization. It updates the status codes based on whether alleles match the reference,
    need flipping, or are not present in the reference.

Parameters
----------
x : pd.DataFrame
    DataFrame containing variant data with columns in order: ['CHR', 'POS', 'EA', 'NEA', 'STATUS'].
Note : Column names are not explicitly checked - the function expects specific column ordering.
record : np.array
    Concatenated reference genome sequence as a 1D numpy array of integers (after translation).
Note : This should already be padded in the caller to avoid out-of-bounds errors.
starting_positions : np.array
    1D array containing the starting index in `record` for each chromosome in `x`.
    Must correspond to chromosomes in `chrom_order` and be ordered accordingly (sorted).
records_len : np.array
    1D array containing the length of each chromosome's sequence in `record`.
    Must correspond to chromosomes in `chrom_order` and be ordered accordingly (sorted).
powers_of_10 : np.array
    Pre-computed array of powers of 10 for status digit extraction: [1000000, 100000, ..., 1].
    This avoids recreating it for each call.
chrom_order : np.array
    Sorted array of unique chromosome values in `x`. This ensures alignment between
    chromosome values and array indices in `starting_positions` and `records_len`.
    This avoids recomputing np.unique() and fixes a correctness bug.
Returns
-------
np.array
    Array of updated status strings after checking against the reference genome.

Notes
-----
    Status codes are stored as the 6th character (0-based index 5) of the status string:
    0: Alleles match reference (NEA == ref)
    1: Flipped Fixed
    2: Reverse_complementary Fixed
    3: Flipped (EA == ref but NEA != ref)
    4: Reverse_complementary (rev_NEA == ref)
    5: Reverse_complementary + Flipped
    6: Both alleles on genome but indistinguishable (indel)
    7: Reverse_complementary + both alleles on genome + indistinguishable
    8: Not on reference genome
    9: Unchecked
"""
    if x.empty:
        return np.array([])

    # x is expected to be a DataFrame with these columns in that order: ['CHR', 'POS', 'EA', 'NEA', 'STATUS']
    # In this way, we don't need to specify the columns names
    _chrom = x.iloc[:, 0]
    _pos = x.iloc[:, 1]
    _ea = x.iloc[:, 2]
    _nea = x.iloc[:, 3]
    _status = x.iloc[:, 4]

    # position of the status (i.e. x['STATUS']) that will be modified
    status_flip_idx = 5

    pos = _pos.values.astype(np.int64) # convert to int64 because they could be of type 'object'

    # Rebase the chromosome numbers to 0-based indexing
    # e.g. ['1', '2', '4', '2'] -> [0, 1, 2, 1]
    # This is needed because record is a single 1D array containing all the records for all the selected chromosomes,
    # so for instance if record contains the records for chr1, chr2, chr4 ([...chr1...chr2...chr4...]), we need to
    # rebase the chromosome numbers to 0-based indexing to index the correct record portion when we do starting_positions[chrom]
    # Note that in x there are only the rows for the same chromosomes for which we have the records in record
    # (i.e. we don't have rows for chr3 if we don't have the record for chr3). This filtering is done in the caller function
    # Use precomputed chrom_order from caller to avoid recomputing np.unique() and ensure correct alignment
    _chrom = _chrom.values
    chrom = np.searchsorted(chrom_order, _chrom) # Replace each value in '_chrom' with its corresponding index in chrom_order

    max_len_nea = categorical_str_len(_nea).max()
    max_len_ea = categorical_str_len(_ea).max()

    ########################################## mask for variants with out of range POS
    mask_outlier = pos > records_len[chrom]

    #########################################

    # Let's apply the same magic used for the fasta records (check build_fasta_records() for details) to convert the NEA and EA to
    # a numpy array of integers in a very fast way.
    # In that case we start from a pd.Series to we can apply some built-in methods.
    # Also, when doing nea.view('<u4'), each row will be automatically right-padded with zeros to reach the max_len_nea.
    # For this reason, we then replace the zeros with out padding value
    # (and that's why the mapping dict can't have chr(0) as a value, otherwise we would have zeros for both padding and a character)
    # Reshaping is needed because .view('<u4') will create a flattened array
    nea = _nea.str.translate(TRANSLATE_TABLE).to_numpy().astype(f'<U{max_len_nea}')
    nea = nea.view('<u4').reshape(-1, max_len_nea).astype(np.uint8)
    nea[nea == 0] = PADDING_VALUE # padding value
    ###########################################

    ###########################################
    # Create a mask holding True at the position of non-padding values
    mask_nea = nea != PADDING_VALUE

    # Let's do everything again for EA
    ea = _ea.str.translate(TRANSLATE_TABLE).to_numpy().astype(f'<U{max_len_ea}')
    ea = ea.view('<u4').reshape(-1, max_len_ea).astype(np.uint8)
    ea[ea == 0] = PADDING_VALUE # padding value
    ###########################################

    ###########################################
    mask_ea = ea != PADDING_VALUE


    # Optimized status conversion: work directly with integers instead of string conversion
    # Status codes are always 7-digit integers
    # Extract digits directly using integer operations (much faster than string conversion)
    assert (_status >= 1000000).all() and (_status <= 9999999).all(), "All status codes should be 7-digit integers"
    status_len = len(powers_of_10)  # Use length from pre-computed powers_of_10

    # Convert status to numpy array and extract digits using vectorized operations
    # powers_of_10 is pre-computed in check_status to avoid duplication
    status_vals = _status.values.astype(np.int64)
    # Extract all digits at once using broadcasting: (status // power) % 10
    status = ((status_vals[:, np.newaxis] // powers_of_10[np.newaxis, :]) % 10).astype(np.uint8)


    # Expand the position to a 2D array and subtract 1 to convert to 0-based indexing
    # e.g. [2, 21, 46] -> [[1], [20], [45]]
    pos = np.expand_dims(pos, axis=-1) - 1

    # Create a modified indices array specifying the starting position of each chromosome in the concatenated record array
    modified_indices = starting_positions[chrom]
    modified_indices = modified_indices[:, np.newaxis] # Add a new axis to modified_indices to align with the dimensions of pos

    # Create the range of indices: [0, ..., max_len_nea-1]
    indices_range = np.arange(max_len_nea)

    # Add the range of indices to the starting indices
    # e.g. pos = [[1], [20], [45]], indices_range = [0, 1, 2], indices = [[1, 2, 3], [20, 21, 22], [45, 46, 47]]
    indices = pos + indices_range

    # Modify indices to select the correct absolute position in the concatenated record array
    indices = indices + modified_indices

    # Note: record is already padded in check_status() to avoid out-of-bounds errors
    # This avoids duplicating the padding operation for each call

    # Index the record array using the computed indices.
    # Since we use np.take, indices must all have the same length, and this is why we added the padding to NEA
    # and we create the indices using max_len_nea (long story short, we can't obtain a scattered/ragged array)
    output_nea = np.take(record, indices, mode="clip")
    ##################################################################
    output_nea[mask_outlier] = PADDING_VALUE
    ##################################################################

    # Check if the NEA is equal to the reference sequence at the given position
    # In a non-matrix way, this is equivalent (for one single element) to:
    # nea == record[pos-1: pos+len(nea)-1]
    # where for example:
    #  a) nea = "AC", record = "ACTG", pos = 1 -> True
    #  b) nea = "T", record = "ACTG", pos = 3 -> True
    #  c) nea = "AG", record = "ACTG", pos = 1 -> False
    # Since we want to do everything in a vectorized way, we will compare the padded NEA with the output
    # and then we use the mask to focus only on the non-padded elements
    # Pseudo example (X represents the padding value):
    #  nea = ['AC', 'T'], record = 'ACTGAAG', pos = [1, 3]
    #  -> nea = ['AC', 'TX'], indices = [[1, 2], [3, 4]], mask = [[True, True], [True, False]], output_nea = [['A', 'C'], ['T', 'G']]
    #  -> nea == output_nea: [[True, True], [True, False]], mask: [[True, True], [True, False]]
    #  -> nea == output_nea + ~mask: [[True, True], [True, True]]
    #  -> np.all(nea == output_nea + ~mask, 1): [True, True]

    nea_eq_ref = np.all((nea == output_nea) + ~mask_nea, 1)

    # Let's do everything again for EA
    indices_range = np.arange(max_len_ea)
    indices = pos + indices_range
    indices = indices + modified_indices
    output_ea = np.take(record, indices, mode="clip")
    ##################################################################
    output_ea[mask_outlier] = PADDING_VALUE
    ##################################################################

    ea_eq_ref = np.all((ea == output_ea) + ~mask_ea, 1)

    # Only compute reverse complements for rows where both nea and ea don't match reference
    # This optimization avoids unnecessary computation for most straightforward SNP matches
    need_rev = (~nea_eq_ref) & (~ea_eq_ref)

    # Initialize reverse complement arrays with False (will be updated only for need_rev rows)
    rev_nea_eq_ref = np.zeros(len(nea_eq_ref), dtype=bool)
    rev_ea_eq_ref = np.zeros(len(ea_eq_ref), dtype=bool)

    if need_rev.any():
        # Build reverse complements only for rows that need it
        _nea_need_rev = _nea[need_rev]
        _ea_need_rev = _ea[need_rev]
        output_nea_need_rev = output_nea[need_rev]
        output_ea_need_rev = output_ea[need_rev]
        mask_nea_need_rev = mask_nea[need_rev]
        mask_ea_need_rev = mask_ea[need_rev]

        # Create the reverse complement of NEA for rows that need it
        # In this case, we manually left-pad the translated string with the padding value, since the padding done by view('<u4') would be right-padded
        # and that will make hard the reverse operation (because we would have e.g. [2, 2, 4, 100, ..., 100] which will be hard to convert into [4, 2, 2, 100, ..., 100])
        rev_nea_subset = _nea_need_rev.str.translate(TRANSLATE_TABLE_COMPL).str.pad(max_len_nea, 'left', chr(PADDING_VALUE)).to_numpy().astype(f'<U{max_len_nea}')
        rev_nea_subset = rev_nea_subset.view('<u4').reshape(-1, max_len_nea).astype(np.uint8)
        rev_nea_subset = rev_nea_subset[:, ::-1]

        # Create the reverse complement of EA for rows that need it
        rev_ea_subset = _ea_need_rev.str.translate(TRANSLATE_TABLE_COMPL).str.pad(max_len_ea, 'left', chr(PADDING_VALUE)).to_numpy().astype(f'<U{max_len_ea}')
        rev_ea_subset = rev_ea_subset.view('<u4').reshape(-1, max_len_ea).astype(np.uint8)
        rev_ea_subset = rev_ea_subset[:, ::-1]

        # Check reverse complements only for the subset
        rev_nea_eq_ref_subset = np.all((rev_nea_subset == output_nea_need_rev) + ~mask_nea_need_rev, 1)
        rev_ea_eq_ref_subset = np.all((rev_ea_subset == output_ea_need_rev) + ~mask_ea_need_rev, 1)

        # Update the full arrays with results for the subset
        rev_nea_eq_ref[need_rev] = rev_nea_eq_ref_subset
        rev_ea_eq_ref[need_rev] = rev_ea_eq_ref_subset

    masks_max_len = max(mask_nea.shape[1], mask_ea.shape[1])

    len_nea_eq_len_ea = np.all(
        np.pad(mask_nea, ((0,0),(0, masks_max_len-mask_nea.shape[1])), constant_values=False) ==
        np.pad(mask_ea, ((0,0),(0, masks_max_len-mask_ea.shape[1])), constant_values=False)
        , axis=1) # pad masks with False to reach same shape
    len_rev_nea_eq_rev_len_ea = len_nea_eq_len_ea

    # The following conditions replicates the if-else statements of the original check_status function:
    # https://github.com/Cloufield/gwaslab/blob/f6b4c4e58a26e5d67d6587141cde27acf9ce2a11/src/gwaslab/hm_harmonize_sumstats.py#L238

    # nea == ref && ea == ref && len(nea) != len(ea)
    status[nea_eq_ref * ea_eq_ref * ~len_nea_eq_len_ea, status_flip_idx] = 6

    # nea == ref && ea != ref
    status[nea_eq_ref * ~ea_eq_ref, status_flip_idx] = 0

    # nea != ref && ea == ref
    status[~nea_eq_ref * ea_eq_ref, status_flip_idx] = 3

    # nea != ref && ea != ref && rev_nea == ref && rev_ea == ref && len(rev_nea) != len(rev_ea)
    status[~nea_eq_ref * ~ea_eq_ref * rev_nea_eq_ref * rev_ea_eq_ref * ~len_rev_nea_eq_rev_len_ea, status_flip_idx] = 8

    # nea != ref && ea != ref && rev_nea == ref && rev_ea != ref
    status[~nea_eq_ref * ~ea_eq_ref * rev_nea_eq_ref * ~rev_ea_eq_ref, status_flip_idx] = 4

    # nea != ref && ea != ref && rev_nea != ref && rev_ea == ref
    status[~nea_eq_ref * ~ea_eq_ref * ~rev_nea_eq_ref * rev_ea_eq_ref, status_flip_idx] = 5

    # nea != ref && ea != ref && rev_nea != ref && rev_ea != ref
    status[~nea_eq_ref * ~ea_eq_ref * ~rev_nea_eq_ref * ~rev_ea_eq_ref, status_flip_idx] = 8

    # Convert back the (now modified) 2D status digit array to integers efficiently
    # Since 'status' is a 2D array of integers ranging from 0 to 9, we can build the integer representation
    # of each row using the efficient operation below (e.g. [1, 2, 3, 4, 5, 6, 7] -> 1234567).
    # This avoids the string conversion overhead we had before
    # Then convert to string array for compatibility with existing code
    status_flat = np.sum(status * powers_of_10[np.newaxis, :], axis=1)
    status_arr = status_flat.astype(f'<U{status_len}')

    return status_arr


def check_status(
    sumstats: pd.DataFrame,
    fasta_records_dict: Optional[Dict[int, Any]] = None,
    record: Optional[np.ndarray] = None,
    starting_positions_dict: Optional[Dict[int, int]] = None,
    records_len_dict: Optional[Dict[int, int]] = None,
    *,
    log: Log,
    verbose: bool = True
) -> np.ndarray:
    """Check status of variants against reference genome.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics DataFrame
fasta_records_dict : dict, optional
    Dictionary of FastaRecord objects (for backward compatibility)
record : np.ndarray, optional
    Pre-built concatenated numpy array of sequences (if provided, skips building)
starting_positions_dict : dict, optional
    Pre-built dictionary of starting positions (if provided, skips building)
records_len_dict : dict, optional
    Pre-built dictionary of record lengths (if provided, skips building)
log : Log, optional
    Logging object
verbose : bool, optional
    Verbose output
Returns
-------
np.ndarray
    Status values
"""
    chrom,pos,ea,nea,status = sumstats.columns

    # Use pre-built records if provided, otherwise build from dict
    if record is None or starting_positions_dict is None or records_len_dict is None:
        # Backward compatibility: build from dict
        record, starting_positions_dict, records_len_dict = build_fasta_records(fasta_records_dict, pos_as_dict=True, log=log, verbose=verbose)

    # Pre-compute maximum padding needed across both groups to avoid padding twice
    # This is more efficient than padding the record separately for each call
    max_len_nea_all = categorical_str_len(sumstats[nea]).max()
    max_len_ea_all = categorical_str_len(sumstats[ea]).max()
    max_padding_needed = max(max_len_nea_all, max_len_ea_all)

    # Pad the record once based on maximum needed padding
    # This avoids duplicating the padding operation in _fast_check_status
    record = np.pad(record, (0, max_padding_needed), constant_values=PADDING_VALUE)

    # Pre-compute powers_of_10 for status conversion (used in both calls)
    # Status codes are always 7-digit integers
    status_len = 7
    powers_of_10 = 10 ** np.arange(status_len - 1, -1, -1, dtype=np.int64)

    # In _fast_check_status(), several 2D numpy arrays are created and they are padded to have shape[1] == max_len_nea or max_len_ea
    # Since most of the NEA and EA strings are short, we perform the check first on the records having short NEA and EA strings,
    # and then we perform the check on the records having long NEA and EA strings. In this way we can speed up the process (since the
    # arrays are smaller) and save memory.
    max_len = 4 # this is a chosen value, we could compute it using some stats about the length and count of NEA and EA strings
    ea_len = categorical_str_len(sumstats[ea])
    nea_len = categorical_str_len(sumstats[nea])
    condition = (nea_len <= max_len) & (ea_len <= max_len)

    log.write(f"   -Checking records for ( len(NEA) <= {max_len} and len(EA) <= {max_len} )", verbose=verbose)
    sumstats_cond = sumstats[condition]
    # Sort chromosomes to ensure alignment with np.unique() inside _fast_check_status
    # This fixes a correctness bug where unsorted unique_chrom_cond could mismatch with sorted np.unique(_chrom)
    chrom_order_cond = np.sort(sumstats_cond[chrom].unique())
    starting_pos_cond = np.array([starting_positions_dict[k] for k in chrom_order_cond], dtype=np.int64)
    records_len_cond = np.array([records_len_dict[k] for k in chrom_order_cond], dtype=np.int64)

    sumstats.loc[condition, status] = _fast_check_status(sumstats_cond, record=record, starting_positions=starting_pos_cond, records_len=records_len_cond, powers_of_10=powers_of_10, chrom_order=chrom_order_cond)

    log.write(f"   -Checking records for ( len(NEA) > {max_len} or len(EA) > {max_len} )", verbose=verbose)
    sumstats_not_cond = sumstats[~condition]
    # Sort chromosomes to ensure alignment with np.unique() inside _fast_check_status
    chrom_order_not_cond = np.sort(sumstats_not_cond[chrom].unique())
    starting_not_pos_cond = np.array([starting_positions_dict[k] for k in chrom_order_not_cond], dtype=np.int64)
    records_len_not_cond = np.array([records_len_dict[k] for k in chrom_order_not_cond], dtype=np.int64)
    sumstats.loc[~condition, status] = _fast_check_status(sumstats_not_cond, record=record, starting_positions=starting_not_pos_cond, records_len=records_len_not_cond, powers_of_10=powers_of_10, chrom_order=chrom_order_not_cond)

    return sumstats[status].values

# load_fasta_auto is now imported from gwaslab.io.formats.fasta

@harmonize_step(
    start_to_msg="check if NEA is aligned with reference sequence",
    finished_msg="checking if NEA is aligned with reference sequence",
    start_cols=["CHR","POS","EA","NEA","STATUS"],
    start_function=".check_ref()",
    on_missing_cols="skip",
)
def _check_ref(
    sumstats: pd.DataFrame,
    *,
    ref_seq: str,
    chrom: str = "CHR",
    pos: str = "POS",
    ea: str = "EA",
    nea: str = "NEA",
    status: str = "STATUS",
    mapper: Optional['ChromosomeMapper'] = None,
    remove: bool = False,
    log: Log,
    verbose: bool = True,
    log_run_plan: bool = True,
    cpu_tier: Optional[str] = None,
    storage_profile: Optional[str] = None,
) -> pd.DataFrame:
    """Check if non-effect allele (NEA) is aligned with reference genome.

    This function checks whether the non-effect allele (NEA) in the summary statistics
    matches the reference genome sequence. It updates the status codes in the summary
    statistics DataFrame to reflect the alignment status.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics DataFrame containing variant data.
ref_seq : str
    Path to the reference genome FASTA file.
chrom : str, default "CHR"
    Column name for chromosome information in sumstats.
pos : str, default "POS"
    Column name for position information in sumstats.
ea : str, default "EA"
    Column name for effect allele in sumstats.
nea : str, default "NEA"
    Column name for non-effect allele in sumstats.
status : str, default "STATUS"
    Column name for status codes in sumstats.
mapper : ChromosomeMapper, optional
    ChromosomeMapper instance to use for chromosome name conversion; a default human
    mapper with notation detected from ``sumstats`` when omitted.
remove : bool, default False
    If True, remove variants not on the reference genome.
log : gwaslab.g_Log.Log
    Logging object for recording process information.
verbose : bool, default True
    If True, print progress messages.
log_run_plan : bool, default True
    Log reference file information and a time estimate before loading.
cpu_tier : str, optional
    CPU tier override for the time estimate.
storage_profile : str, optional
    Storage profile override for the time estimate.
Returns
-------
pd.DataFrame
    New summary statistics DataFrame with status codes reflecting
    alignment with reference genome.

Notes
-----
    The function uses the following status codes (6th character of status string):
    0: Alleles match reference (NEA == ref)
    3: Flipped (EA == ref but NEA != ref)
    4: Reverse_complementary (rev_NEA == ref)
    5: Reverse_complementary + Flipped
    6: Both alleles on genome but indistinguishable (indel)
    8: Not on reference genome
    9: Unchecked
"""
    mapper = resolve_mapper(sumstats, mapper, chrom=chrom, log=log, verbose=verbose)
    ref_seq = str(ref_seq)

    # Ensure STATUS is integer type before any operations
    sumstats = ensure_status_int(sumstats, status)

    log.write(" -Reference genome FASTA file: "+ str(ref_seq),verbose=verbose)

    sumstats = _sort_coordinate(sumstats, log=log, verbose=False)
    sumstats = sumstats.copy(deep=False)  # STATUS is written below

    # Convert chromlist to set for O(1) lookup instead of O(n)
    chromlist = get_chr_list(add_number=True)
    chromlist_set = set(chromlist)

    # Convert chroms_in_sumstats to set for O(1) lookup (compute set directly from unique)
    chroms_in_sumstats_set = set(sumstats[chrom].unique())  # load records from Fasta file only for the chromosomes present in the sumstats

    valid_pos_mask = ~sumstats[pos].isna() & (sumstats[pos] > 0)
    valid_alleles_mask = ~sumstats[nea].isna() & ~sumstats[ea].isna()
    to_check_est = int((valid_pos_mask & valid_alleles_mask).sum())

    if log_run_plan:
        ref_info = collect_reference_file_info(ref_seq, storage_profile=storage_profile)
        log.log_reference_file_info(ref_info, ref_type="FASTA", verbose=verbose)
        plan = estimate_run_plan(
            "fasta_load_check",
            ref_info=ref_info,
            chroms_loaded=len(chroms_in_sumstats_set),
            variants_to_check=to_check_est,
            cpu_tier=cpu_tier,
            storage_profile_override=storage_profile,
        )
        log.log_run_plan(plan, verbose=verbose)

    # Load, filter, and build FASTA records in a single pass for maximum performance
    record, starting_positions_dict, records_len_dict = load_and_build_fasta_records(
        str(ref_seq),
        chromlist_set,
        chroms_in_sumstats_set,
        mapper=mapper,
        pos_as_dict=True,
        log=log,
        verbose=verbose,
    )

    checked_any_records = False

    if len(records_len_dict) > 0:
        log.write(" -Checking records", verbose=verbose)
        all_records_keys_set = set(records_len_dict.keys())
        valid_chrom_mask = sumstats[chrom].isin(all_records_keys_set)

        to_check_ref = valid_chrom_mask & valid_pos_mask & valid_alleles_mask

        if to_check_ref.any():
            sumstats_to_check = sumstats.loc[to_check_ref, [chrom, pos, ea, nea, status]]
            sumstats.loc[to_check_ref, status] = check_status(
                sumstats_to_check,
                record=record,
                starting_positions_dict=starting_positions_dict,
                records_len_dict=records_len_dict,
                log=log,
                verbose=verbose,
            )
            checked_any_records = True
        log.write(" -Finished checking records", verbose=verbose)

    del record, starting_positions_dict, records_len_dict
    gc.collect()

    # Convert STATUS to integer only if we checked records or need to compute statistics
    # Optimize: check dtype once and convert directly, reuse status_int for digit extraction
    if checked_any_records or not remove:
        status_dtype = sumstats[status].dtype
        if status_dtype.name == 'category':
            status_int = categorical_safe_str(sumstats[status]).astype('int64')
            sumstats[status] = status_int.astype('Int64')
        elif status_dtype not in ['int64', 'Int64', 'int32', 'Int32']:
            status_int = sumstats[status].astype('int64')
            sumstats[status] = status_int.astype('Int64')
        else:
            # Already integer type, just ensure Int64
            status_int = sumstats[status].astype('int64')
            if status_dtype != 'Int64':
                sumstats[status] = status_int.astype('Int64')
    else:
        # No records checked, but we still need status_int for remove operation
        status_int = sumstats[status].astype('int64')

    # Compute available_to_check: variants with valid pos, nea, and ea
    # Reuse the masks we already computed
    available_to_check = (valid_pos_mask & valid_alleles_mask).sum()

    # Optimize: Extract 6th digit once instead of calling status_match 7 times
    # Digit 6 is the 2nd from right (1-indexed: 7=rightmost, 6=2nd from right)
    # For 7-digit number: extract using (status // 10) % 10
    digit_6 = (status_int // 10) % 10  # Extract 6th digit (2nd from right)

    # Use vectorized comparisons instead of multiple status_match calls
    status_0 = (digit_6 == 0).sum()
    status_3 = (digit_6 == 3).sum()
    status_4 = (digit_6 == 4).sum()
    status_5 = (digit_6 == 5).sum()
    status_6 = (digit_6 == 6).sum()
    #status_7 = (digit_6 == 7).sum()
    status_8 = (digit_6 == 8).sum()

    log.write(" -Variants allele on given reference sequence : ",status_0,verbose=verbose)
    log.write(" -Variants flipped : ",status_3,verbose=verbose)

    # Avoid division by zero
    if available_to_check > 0:
        raw_matching_rate = (status_3+status_0)/available_to_check
        flip_rate = status_3/available_to_check
        log.write("  -Raw Matching rate : ","{:.2f}%".format(raw_matching_rate*100),verbose=verbose)
        if raw_matching_rate <0.8:
            log.warning("Matching rate is low, please check if the right reference genome is used.")
        if flip_rate > 0.85 :
            log.write("  -Flipping variants rate > 0.85, it is likely that the EA is aligned with REF in the original dataset.",verbose=verbose)
    else:
        log.write("  -No variants available to check against reference.",verbose=verbose)

    log.write(" -Variants inferred reverse_complement : ",status_4,verbose=verbose)
    log.write(" -Variants inferred reverse_complement_flipped : ",status_5,verbose=verbose)
    log.write(" -Both allele on genome + unable to distinguish : ",status_6,verbose=verbose)
    #log.write(" -Reverse_complementary + both allele on genome + unable to distinguish: ",status_7)
    log.write(" -Variants not on given reference sequence : ",status_8,verbose=verbose)

    if remove is True:
        # Use the pre-computed digit_6 instead of calling status_match again
        sumstats = sumstats.loc[digit_6 != 8, :]
        log.write(" -Variants not on given reference sequence were removed.",verbose=verbose)

    return sumstats


#######################################################################################################################################

#20220721
def get_reverse_complementary_allele(a: str) -> str:
    from gwaslab.algorithm.allele.complement import reverse_complement
    return reverse_complement(a)

def is_palindromic(sumstats: pd.DataFrame, a1: str = "EA", a2: str = "NEA") -> pd.Series:
    from gwaslab.algorithm.allele.palindrome import is_palindromic_alleles
    return pd.Series(
        is_palindromic_alleles(
            categorical_safe_str(sumstats[a1]).to_numpy(),
            categorical_safe_str(sumstats[a2]).to_numpy(),
        ),
        index=sumstats.index,
    )
