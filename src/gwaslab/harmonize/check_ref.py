"""L2 harmonize: check alleles against the reference sequence (FASTA) and set STATUS digit 7."""

from typing import TYPE_CHECKING, Optional, Dict, Any
import pandas as pd
import numpy as np
import gc
from gwaslab.common.log import Log
from gwaslab.io.formats.fasta import build_fasta_records, load_and_build_fasta_records

if TYPE_CHECKING:
    from gwaslab.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab.harmonize.steps import harmonize_step, resolve_mapper
from gwaslab.harmonize.plan_report import write_reference_file_info, write_run_plan
from gwaslab.harmonize.run_plan import (
    collect_reference_file_info,
    estimate_run_plan,
)
from gwaslab.qc.sort import sort_coordinate
from gwaslab.schema.dtypes import categorical_safe_str
from gwaslab.schema.dtypes import categorical_str_len
from gwaslab.schema.chromosomes import get_chr_list
from gwaslab.algorithm.allele.complement import _maketrans
from gwaslab.schema.status import ensure_status_int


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
    chrom, pos, ea, nea, status = "CHR", "POS", "EA", "NEA", "STATUS"
    mapper = resolve_mapper(sumstats, mapper, log=log, verbose=verbose)
    ref_seq = str(ref_seq)

    # Ensure STATUS is integer type before any operations
    sumstats = ensure_status_int(sumstats, status)

    log.write(" -Reference genome FASTA file: "+ str(ref_seq),verbose=verbose)

    sumstats = sort_coordinate(sumstats, log=log, verbose=False)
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
        write_reference_file_info(log, ref_info, ref_type="FASTA", verbose=verbose)
        plan = estimate_run_plan(
            "fasta_load_check",
            ref_info=ref_info,
            chroms_loaded=len(chroms_in_sumstats_set),
            variants_to_check=to_check_est,
            cpu_tier=cpu_tier,
            storage_profile_override=storage_profile,
        )
        write_run_plan(log, plan, verbose=verbose)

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
