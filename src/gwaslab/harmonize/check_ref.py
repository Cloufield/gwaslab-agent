"""L2 harmonize: check alleles against the reference sequence (FASTA) and set the STATUS ``align`` field."""

from typing import TYPE_CHECKING, Optional, Dict, Any
import pandas as pd
import numpy as np
import gc
from gwaslab.common.log import Log
from gwaslab.schema.status import is_status, write_status
from gwaslab.io.formats.fasta import build_fasta_records, load_and_build_fasta_records

if TYPE_CHECKING:
    from gwaslab.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab.harmonize.steps import resolve_mapper
from gwaslab.harmonize.plan_report import write_reference_file_info, write_run_plan
from gwaslab.harmonize.run_plan import (
    collect_reference_file_info,
    estimate_run_plan,
)
from gwaslab.qc.sort import sort_coordinate
from gwaslab.schema.dtypes import categorical_str_len
from gwaslab.schema.chromosomes import get_chr_list
from gwaslab.algorithm.allele.complement import _maketrans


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
    chrom_order: np.ndarray
) -> np.ndarray:
    """Check if non-effect allele (NEA) is aligned with reference genome using vectorized operations.

    This function efficiently checks alignment status for multiple variants against a reference genome
    using numpy vectorization. It updates the status codes based on whether alleles match the reference,
    need flipping, or are not present in the reference.

Parameters
----------
x : pd.DataFrame
    DataFrame containing variant data with columns in order: ['CHR', 'POS', 'EA', 'NEA'].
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
chrom_order : np.array
    Sorted array of unique chromosome values in `x`. This ensures alignment between
    chromosome values and array indices in `starting_positions` and `records_len`.
    This avoids recomputing np.unique() and fixes a correctness bug.
Returns
-------
np.array
    One outcome code per row (``_ALIGN_OF_OUTCOME``):

Notes
-----
    0: Alleles match reference (NEA == ref)
    3: Flipped (EA == ref but NEA != ref)
    4: Reverse_complementary (rev_NEA == ref)
    5: Reverse_complementary + Flipped
    6: Both alleles on genome but indistinguishable (indel)
    7: Both reverse complements on genome but indistinguishable (indel)
    8: Not on reference genome
    9: Unchecked
"""
    if x.empty:
        return np.array([])

    # x is expected to be a DataFrame with these columns in that order: ['CHR', 'POS', 'EA', 'NEA']
    # In this way, we don't need to specify the columns names
    _chrom = x.iloc[:, 0]
    _pos = x.iloc[:, 1]
    _ea = x.iloc[:, 2]
    _nea = x.iloc[:, 3]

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


    status = np.full(len(x), 9, dtype=np.uint8)  # outcome per row; 9: no condition below held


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
    status[nea_eq_ref * ea_eq_ref * ~len_nea_eq_len_ea] = 6

    # nea == ref && ea != ref
    status[nea_eq_ref * ~ea_eq_ref] = 0

    # nea != ref && ea == ref
    status[~nea_eq_ref * ea_eq_ref] = 3

    # nea != ref && ea != ref && rev_nea == ref && rev_ea == ref && len(rev_nea) != len(rev_ea)
    status[~nea_eq_ref * ~ea_eq_ref * rev_nea_eq_ref * rev_ea_eq_ref * ~len_rev_nea_eq_rev_len_ea] = 7  # → 8

    # nea != ref && ea != ref && rev_nea == ref && rev_ea != ref
    status[~nea_eq_ref * ~ea_eq_ref * rev_nea_eq_ref * ~rev_ea_eq_ref] = 4

    # nea != ref && ea != ref && rev_nea != ref && rev_ea == ref
    status[~nea_eq_ref * ~ea_eq_ref * ~rev_nea_eq_ref * rev_ea_eq_ref] = 5

    # nea != ref && ea != ref && rev_nea != ref && rev_ea != ref
    status[~nea_eq_ref * ~ea_eq_ref * ~rev_nea_eq_ref * ~rev_ea_eq_ref] = 8

    return status


def check_status(
    sumstats: pd.DataFrame,
    fasta_records_dict: Optional[Dict[int, Any]] = None,
    record: Optional[np.ndarray] = None,
    starting_positions_dict: Optional[Dict[int, int]] = None,
    records_len_dict: Optional[Dict[int, int]] = None,
    *,
    keep_rc_ambiguous: bool = False,
    log: Log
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
keep_rc_ambiguous : bool
    Keep outcome ``7`` for indels ambiguous after reverse-complementing (``rc_ambiguous``);
    by default they get ``8`` like variants not on the reference.
log : Log, optional
    Logging object
Returns
-------
np.ndarray
    One outcome code per row of ``sumstats`` (columns CHR, POS, EA, NEA), see ``_fast_check_status``.
"""
    chrom, pos, ea, nea = sumstats.columns

    # Use pre-built records if provided, otherwise build from dict
    if record is None or starting_positions_dict is None or records_len_dict is None:
        # Backward compatibility: build from dict
        record, starting_positions_dict, records_len_dict = build_fasta_records(fasta_records_dict, pos_as_dict=True, log=log)

    # Pre-compute maximum padding needed across both groups to avoid padding twice
    # This is more efficient than padding the record separately for each call
    max_len_nea_all = categorical_str_len(sumstats[nea]).max()
    max_len_ea_all = categorical_str_len(sumstats[ea]).max()
    max_padding_needed = max(max_len_nea_all, max_len_ea_all)

    # Pad the record once based on maximum needed padding
    # This avoids duplicating the padding operation in _fast_check_status
    record = np.pad(record, (0, max_padding_needed), constant_values=PADDING_VALUE)

    # In _fast_check_status(), several 2D numpy arrays are created and they are padded to have shape[1] == max_len_nea or max_len_ea
    # Since most of the NEA and EA strings are short, we perform the check first on the records having short NEA and EA strings,
    # and then we perform the check on the records having long NEA and EA strings. In this way we can speed up the process (since the
    # arrays are smaller) and save memory.
    max_len = 4 # this is a chosen value, we could compute it using some stats about the length and count of NEA and EA strings
    ea_len = categorical_str_len(sumstats[ea])
    nea_len = categorical_str_len(sumstats[nea])
    condition = (nea_len <= max_len) & (ea_len <= max_len)

    log.write(f"   -Checking records for ( len(NEA) <= {max_len} and len(EA) <= {max_len} )")
    sumstats_cond = sumstats[condition]
    # Sort chromosomes to ensure alignment with np.unique() inside _fast_check_status
    # This fixes a correctness bug where unsorted unique_chrom_cond could mismatch with sorted np.unique(_chrom)
    chrom_order_cond = np.sort(sumstats_cond[chrom].unique())
    starting_pos_cond = np.array([starting_positions_dict[k] for k in chrom_order_cond], dtype=np.int64)
    records_len_cond = np.array([records_len_dict[k] for k in chrom_order_cond], dtype=np.int64)

    outcome = np.full(len(sumstats), 9, dtype=np.int64)
    cond = condition.to_numpy(dtype=bool)
    outcome[cond] = _fast_check_status(sumstats_cond, record=record, starting_positions=starting_pos_cond, records_len=records_len_cond, chrom_order=chrom_order_cond)

    log.write(f"   -Checking records for ( len(NEA) > {max_len} or len(EA) > {max_len} )")
    sumstats_not_cond = sumstats[~condition]
    # Sort chromosomes to ensure alignment with np.unique() inside _fast_check_status
    chrom_order_not_cond = np.sort(sumstats_not_cond[chrom].unique())
    starting_not_pos_cond = np.array([starting_positions_dict[k] for k in chrom_order_not_cond], dtype=np.int64)
    records_len_not_cond = np.array([records_len_dict[k] for k in chrom_order_not_cond], dtype=np.int64)
    outcome[~cond] = _fast_check_status(sumstats_not_cond, record=record, starting_positions=starting_not_pos_cond, records_len=records_len_not_cond, chrom_order=chrom_order_not_cond)
    return outcome if keep_rc_ambiguous else np.where(outcome == 7, 8, outcome)


#: outcome of ``_fast_check_status`` → STATUS ``align``
_ALIGN_OF_OUTCOME = {0: "match", 3: "flip", 4: "rc", 5: "rc_flip", 6: "ambiguous", 7: "rc_ambiguous", 8: "not_on_ref"}


def _write_check_ref(sumstats: pd.DataFrame, checked, outcome: np.ndarray, status: str) -> None:
    """STATUS ``align`` (and ``source`` fasta) of the rows compared with the FASTA."""
    rows = np.flatnonzero(np.asarray(checked, dtype=bool))
    for code, align in _ALIGN_OF_OUTCOME.items():
        mask = np.zeros(len(sumstats), bool)
        mask[rows[outcome == code]] = True
        write_status(sumstats, mask, col=status, align=align, source="fasta")

# load_fasta_auto is now imported from gwaslab.io.formats.fasta

def _check_ref(
    sumstats: pd.DataFrame,
    *,
    ref_seq: str,
    mapper: Optional['ChromosomeMapper'] = None,
    remove: bool = False,
    log: Log,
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
    STATUS ``align`` (``source`` fasta) of each compared variant: ``match`` (NEA == ref),
    ``flip`` (EA == ref), ``rc`` / ``rc_flip`` (the same after reverse complement),
    ``ambiguous`` / ``rc_ambiguous`` (indel with both alleles on the genome) or ``not_on_ref``.
"""
    chrom, pos, ea, nea, status = "CHR", "POS", "EA", "NEA", "STATUS"
    mapper = resolve_mapper(sumstats, mapper, log=log)
    ref_seq = str(ref_seq)

    log.write(" -Reference genome FASTA file: "+ str(ref_seq))

    with log.muted():
        sumstats = sort_coordinate(sumstats, log=log)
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
        write_reference_file_info(log, ref_info, ref_type="FASTA")
        plan = estimate_run_plan(
            "fasta_load_check",
            ref_info=ref_info,
            chroms_loaded=len(chroms_in_sumstats_set),
            variants_to_check=to_check_est,
            cpu_tier=cpu_tier,
            storage_profile_override=storage_profile,
        )
        write_run_plan(log, plan)

    # Load, filter, and build FASTA records in a single pass for maximum performance
    record, starting_positions_dict, records_len_dict = load_and_build_fasta_records(
        str(ref_seq),
        chromlist_set,
        chroms_in_sumstats_set,
        mapper=mapper,
        pos_as_dict=True,
        log=log,
    )

    n_checked = 0  # rates are over the variants actually compared (CHR in the FASTA, valid POS and alleles)

    valid_chrom_mask = sumstats[chrom].isin(set(records_len_dict.keys()))
    # STATUS align no_ref: CHR has no sequence in the FASTA (position and alleles usable)
    missing_chromosome = ~valid_chrom_mask & valid_pos_mask & valid_alleles_mask
    write_status(sumstats, missing_chromosome, col=status,
                 align="no_ref", source="fasta")
    if len(records_len_dict) > 0:
        log.write(" -Checking records")

        to_check_ref = valid_chrom_mask & valid_pos_mask & valid_alleles_mask

        if to_check_ref.any():
            outcome = check_status(
                sumstats.loc[to_check_ref, [chrom, pos, ea, nea]],
                record=record,
                starting_positions_dict=starting_positions_dict,
                records_len_dict=records_len_dict, keep_rc_ambiguous=True, log=log)
            _write_check_ref(sumstats, to_check_ref, outcome, status)
            n_checked = int(to_check_ref.sum())
        log.write(" -Finished checking records")

    del record, starting_positions_dict, records_len_dict
    gc.collect()

    # counts over the table by STATUS align (variants checked now or before)
    status_0, status_3, status_4, status_5, status_6 = (
        int(is_status(sumstats[status], align=a).sum()) for a in ("match", "flip", "rc", "rc_flip", "ambiguous"))
    not_on_ref = is_status(sumstats[status], align=["not_on_ref", "rc_ambiguous"])
    status_8 = int(not_on_ref.sum())

    log.write(" -Variants allele on given reference sequence : ",status_0)
    log.write(" -Variants flipped : ",status_3)
    log.write(f" -Compared with FASTA: {n_checked:,} variants")
    log.write(f" -Skipped because chromosome was absent from FASTA: {missing_chromosome.sum():,} variants")

    # Avoid division by zero
    if n_checked > 0:
        raw_matching_rate = (status_3+status_0)/n_checked
        flip_rate = status_3/n_checked
        log.write("  -Raw Matching rate : ","{:.2f}%".format(raw_matching_rate*100))
        if raw_matching_rate <0.8:
            log.warning("Matching rate is low, please check if the right reference genome is used.")
        if flip_rate > 0.85 :
            log.write("  -Flipping variants rate > 0.85, it is likely that the EA is aligned with REF in the original dataset.")
    else:
        log.write("  -No variants available to check against reference.")

    log.write(" -Variants inferred reverse_complement : ",status_4)
    log.write(" -Variants inferred reverse_complement_flipped : ",status_5)
    log.write(" -Both allele on genome + unable to distinguish : ",status_6)
    #log.write(" -Reverse_complementary + both allele on genome + unable to distinguish: ",status_7)
    log.write(" -Variants not on given reference sequence : ",status_8)

    if remove is True:
        sumstats = sumstats.loc[~not_on_ref.to_numpy(), :]
        log.write(" -Variants not on given reference sequence were removed.")

    return sumstats
