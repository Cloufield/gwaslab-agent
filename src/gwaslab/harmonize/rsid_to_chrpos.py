"""L2 harmonize: rsID -> CHR:POS from HDF5 lookup tables, in parallel blocks."""

from typing import TYPE_CHECKING, Optional, Tuple, Any
import pandas as pd
from gwaslab.common.log import Log

if TYPE_CHECKING:
    pass
from gwaslab.qc.fix_chr_pos import fix_chr
from gwaslab.qc.fix_chr_pos import fix_pos
from gwaslab.qc.sort import sort_column
from gwaslab.harmonize.steps import harmonize_step
from gwaslab.schema.dtypes import categorical_safe_str
from gwaslab.schema.status import ensure_status_int, vchange_status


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
    except (OSError, KeyError):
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
    path: Optional[str] = None,
    ref_rsid_to_chrpos_vcf: Optional[str] = None,
    ref_rsid_to_chrpos_hdf5: Optional[str] = None,
    build: str = "99",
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
    rsid, chrom, pos, status = "rsID", "CHR", "POS", "STATUS"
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
    sumstats = fix_chr(sumstats, log=log, verbose=verbose)
    sumstats = fix_pos(sumstats, log=log, verbose=verbose)
    sumstats = sort_column(sumstats, log=log, verbose=verbose)
    return sumstats
