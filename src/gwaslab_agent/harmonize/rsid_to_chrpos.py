"""L2 harmonize: rsID -> CHR:POS from HDF5 lookup tables, in parallel blocks."""

from typing import TYPE_CHECKING, Optional, Tuple, Any
import numpy as np
import pandas as pd
from gwaslab_agent.common.log import Log

if TYPE_CHECKING:
    pass
from gwaslab_agent.qc.fix_chr_pos import fix_chr
from gwaslab_agent.qc.fix_chr_pos import fix_pos
from gwaslab_agent.qc.sort import sort_column
from gwaslab_agent.schema.dtypes import categorical_safe_str
from gwaslab_agent.schema.status import build_value, write_status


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
    return merge_chrpos(df, h5_file, chr_num, group, build, status, chrom, pos, log, task_num)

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
    task_num: Optional[int] = None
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
Returns
-------
DataFrame
    Updated subset of summary statistics with merged data (rsn as index).
"""
    # Print task number if provided (no time, space at end)
    if log is not None and task_num is not None:
        log.write("{}".format(task_num), show_time=False, end=" ")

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
        from gwaslab_agent.io.formats.hdf import read_rsid_group

        ref_df = read_rsid_group(h5_file_path, group)
    except (OSError, KeyError):
        # The group may be absent from this chromosome file.
        return sumstats_part
    if ref_df is None:
        return sumstats_part
    if ref_df.index.name != "rsn":
        if "rsn" not in ref_df.columns:
            return sumstats_part
        ref_df = ref_df.set_index("rsn")
    # One position per rsID in this file; sumstats rows may repeat an rsID.
    ref_pos = ref_df["POS"]
    ref_pos = ref_pos[~ref_pos.index.duplicated(keep="first")]
    matched = sumstats_part.index.isin(ref_pos.index)
    if not matched.any():
        return sumstats_part
    # CHR/POS now come from the reference, on its build
    write_status(sumstats_part, matched, col=status, build=build_value(build))
    if chrom not in sumstats_part.columns:
        sumstats_part[chrom] = pd.Series(dtype="Int64", index=sumstats_part.index)
    if pos not in sumstats_part.columns:
        sumstats_part[pos] = pd.Series(dtype="Int64", index=sumstats_part.index)
    if chr_num is not None:
        fill_chr = matched & sumstats_part[chrom].isna().to_numpy()
        if fill_chr.any():
            sumstats_part.loc[fill_chr, chrom] = chr_num
    # Only fill missing POS; existing values are kept.
    fill_pos = matched & sumstats_part[pos].isna().to_numpy()
    if fill_pos.any():
        values = ref_pos.reindex(sumstats_part.index[fill_pos]).astype("Int64").to_numpy()
        sumstats_part.loc[fill_pos, pos] = values
        write_status(sumstats_part, fill_pos, col=status, fixed="from_rsid")
    return sumstats_part

def _find_h5_files(path: str) -> dict:
    """Map chromosome number (None for the single-file format) to its HDF5 lookup file."""
    import glob
    import os
    import re

    if not os.path.isdir(path):
        # Path is a single file (backward compatibility)
        return {None: path}
    chr_to_h5_file = {}
    h5_files = glob.glob(os.path.join(path, "*.chr*.rsID_CHR_POS_mod10.h5"))
    for h5_file in h5_files:
        match = re.search(r'\.chr(\d+)\.', os.path.basename(h5_file))
        if match:
            chr_to_h5_file[int(match.group(1))] = h5_file
    if not h5_files:
        # Fallback: old single-file format
        h5_files = glob.glob(os.path.join(path, "*.rsID_CHR_POS_mod10.h5"))
        if h5_files:
            chr_to_h5_file[None] = h5_files[0]
    if not chr_to_h5_file:
        raise ValueError(f"No HDF5 files found in directory: {path}")
    return chr_to_h5_file


def _lookup_rows(sumstats_rs: pd.DataFrame, chr_to_h5_file: dict, *, build: str, status: str,
                 chrom: str, pos: str, threads: int, log: Log) -> pd.DataFrame:
    """Look up CHR/POS for rows indexed by ``rsn``; every row is returned once (``_row`` identifies it)."""
    from multiprocessing import Pool

    if None in chr_to_h5_file:
        by_chr = pd.Series(False, index=sumstats_rs.index)
        search = pd.Series(True, index=sumstats_rs.index)
    else:
        by_chr = sumstats_rs[chrom].isin(list(chr_to_h5_file)).fillna(False).astype(bool)
        search = sumstats_rs[chrom].isna()
    keep = sumstats_rs.loc[~(by_chr | search)]
    if len(keep) > 0:
        log.write(" -Variants on a chromosome without an HDF5 file (kept unchanged): {}".format(len(keep)))

    tasks = []
    for chr_num, chr_df in sumstats_rs.loc[by_chr].groupby(chrom):
        for group_id, group_df in chr_df.groupby("group"):
            tasks.append((group_df, chr_to_h5_file[chr_num], int(chr_num), int(group_id), build, status,
                          chrom, pos, log, len(tasks) + 1, log.shows_info))
    n_by_chr = len(tasks)
    for group_id, group_df in sumstats_rs.loc[search].groupby("group"):
        for chr_num, h5_file in chr_to_h5_file.items():
            tasks.append((group_df, h5_file, chr_num, int(group_id), build, status,
                          chrom, pos, log, len(tasks) + 1, log.shows_info))
    log.write(" -By chromosome: {} variants; searching all files: {} variants".format(
        int(by_chr.sum()), int(search.sum())))
    log.write(" -Created {} processing tasks: ".format(len(tasks)))
    if not tasks:
        return sumstats_rs

    with Pool(threads) as pool:
        results = pool.map(_process_chrpos_task, tasks)
    log.write("", show_time=False, end="\n")
    parts = [keep] + results[:n_by_chr]
    if len(results) > n_by_chr:
        searched = pd.concat(results[n_by_chr:])
        # A searched row appears once per file: keep its matched copy when there is one.
        priority = (searched[chrom].notna() & searched[pos].notna()).astype(int).to_numpy()
        searched = searched.iloc[np.argsort(-priority, kind="mergesort")]
        parts.append(searched[~searched["_row"].duplicated(keep="first").to_numpy()])
    out = pd.concat(parts)
    matched = (out[chrom].notna() & out[pos].notna()).sum()
    log.write(" -Variants matched: {} / {}".format(matched, len(out)))
    return out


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
log : gwaslab_agent.g_Log.Log
    Logging object for recording process information.
Returns
-------
pd.DataFrame
    New summary statistics DataFrame with every input row, in input order. Missing CHR and POS
    are filled from rsID matches; existing values are kept. A row with CHR is looked up in that
    chromosome's file only; a row without CHR is looked up in every file. Rows on a chromosome
    without a file, rows with invalid rsIDs and unmatched rows keep their values (or NA if new
    columns were created).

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

    # ============================================================================
    # Step 2: Determine HDF5 file/directory path
    # ============================================================================
    if ref_rsid_to_chrpos_hdf5 is not None:
        path = ref_rsid_to_chrpos_hdf5
    elif ref_rsid_to_chrpos_vcf is not None:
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
    log.write(" -Source hdf5 file: ", path)
    log.write(" -Threads to use: ", threads)
    log.write(" -Grouping method: modulo 10 (rsID % 10)")

    # ============================================================================
    # Step 4: Separate valid and invalid rsIDs
    # ============================================================================
    input_columns = sumstats.columns
    # Remember the input order; every input row is returned.
    sumstats = sumstats.assign(_row=range(len(sumstats)))
    rsn_isna = sumstats["rsn"].isna()

    sumstats_nonrs = sumstats.loc[rsn_isna, :]
    sumstats_rs = sumstats.loc[~rsn_isna, :]

    log.write(" -Non-Valid rsIDs: ", sumstats_nonrs.shape[0])
    log.write(" -Valid rsIDs: ", len(sumstats_rs))

    # Early return if no valid rsIDs
    if len(sumstats_rs) == 0:
        log.write(" -No valid rsIDs to process")
        return sumstats_nonrs.drop(columns=["rsn", "_row"], errors='ignore')

    # ============================================================================
    # Step 5: Find HDF5 chromosome files and create mapping
    # ============================================================================
    chr_to_h5_file = _find_h5_files(path)
    # ============================================================================
    # Step 6: Initialize columns and prepare for processing
    # ============================================================================
    # Initialize CHR and POS columns if they don't exist
    if chrom not in input_columns:
        log.write(" -Initiating CHR ... ")
        sumstats_rs[chrom] = pd.Series(dtype="Int64", index=sumstats_rs.index)
    if pos not in input_columns:
        log.write(" -Initiating POS ... ")
        sumstats_rs[pos] = pd.Series(dtype="Int64", index=sumstats_rs.index)

    # Assign groups and set rsn as index for efficient matching
    sumstats_rs["group"] = sumstats_rs["rsn"] % 10
    sumstats_rs = sumstats_rs.set_index("rsn")

    # ============================================================================
    # Step 7-8: Lookup. Rows whose CHR has an HDF5 file are looked up in that file; rows without
    # CHR (or with a single-file reference) are searched in every file; rows on a chromosome
    # without a file are kept unchanged.
    # ============================================================================
    sumstats_rs = _lookup_rows(sumstats_rs, chr_to_h5_file, build=build, status=status, chrom=chrom,
                               pos=pos, threads=threads, log=log)

    # ============================================================================
    # Step 9: Merge results and cleanup
    # ============================================================================
    log.write(" -Merging group data... ")
    sumstats_rs = sumstats_rs.drop(columns=["group"], errors='ignore').reset_index(drop=True)
    sumstats_nonrs = sumstats_nonrs.drop(columns=["rsn"], errors='ignore')
    log.write(" -Append data... ")
    sumstats = pd.concat([sumstats_rs, sumstats_nonrs], ignore_index=True)
    sumstats = sumstats.sort_values("_row", kind="mergesort").drop(columns=["_row"]).reset_index(drop=True)

    # ============================================================================
    # Step 10: Post-processing and validation
    # ============================================================================
    sumstats = fix_chr(sumstats, log=log)
    sumstats = fix_pos(sumstats, log=log)
    sumstats = sort_column(sumstats, log=log)
    return sumstats
