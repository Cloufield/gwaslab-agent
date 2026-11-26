"""L2 ops: reference-panel VCF access for summary-statistics simulation (variants, standardized genotypes)."""
from __future__ import annotations

from shutil import which
from typing import List, Optional, Tuple, Union

import numpy as np
import pandas as pd

from gwaslab.common.errors import InputError
from gwaslab.common.log import Log
from gwaslab.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab.io.formats.vcf import auto_check_vcf_chr_dict

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import polars as pl


def _make_blocks_by_bp(pos: np.ndarray, window_bp: int) -> List[Tuple[int, int]]:
    """Partition sorted variant positions into blocks of ~window_bp basepairs.
    Returns half-open index intervals [start, end).
"""
    blocks: List[Tuple[int, int]] = []
    n = len(pos)
    i = 0
    while i < n:
        p0 = pos[i]
        j = i + 1
        while j < n and (pos[j] - p0) < window_bp:
            j += 1
        blocks.append((i, j))
        i = j
    return blocks


# =============================================================================
# VCF reading helpers
# =============================================================================

def _read_vcf_variants(
    vcf_path: str,
    region: Optional[Tuple[Union[int, str], int, int]] = None,
    vcf_chr_dict: Optional[dict] = None,
    tabix: Optional[bool] = None,
    mapper: Optional[ChromosomeMapper] = None,
    *,
    log: Log
) -> pl.DataFrame:
    """Read variants from VCF file and return Polars DataFrame with CHR, POS, EA, NEA, EAF, INFO.
    
Parameters
----------
vcf_path : str
    Path to VCF file
region : tuple, optional
    (chromosome, start, end) region to extract
vcf_chr_dict : dict, optional
    Chromosome mapping dictionary
tabix : bool, optional
    Whether to use tabix indexing
mapper : ChromosomeMapper, optional
    Chromosome mapper instance
log : Log, optional
    Logging object
Returns
-------
pl.DataFrame
    Polars DataFrame with columns: CHR, POS, EA, NEA, EAF, INFO (if available)
"""
    from allel import GenotypeArray
    from gwaslab.io.formats.vcf import read_vcf_arrays as read_vcf
    import polars as pl
    
    if tabix is None:
        tabix = which("tabix")
    
    # Get or create mapper
    if mapper is None:
        mapper = ChromosomeMapper(log=log)
        mapper.detect_reference_format(vcf_path)
    
    # Auto-detect chromosome dictionary if not provided
    if vcf_chr_dict is None:
        vcf_chr_dict = auto_check_vcf_chr_dict(vcf_path, None, log)
    
    # Read VCF data
    # Only load variant metadata fields (no genotypes) for fast loading
    # Note: scikit-allel automatically extracts standard INFO fields like AF as variants/AF.
    # We request both variants/INFO (for structured access) and variants/AF (for direct access).
    fields_variant_only = [
        "variants/CHROM",
        "variants/POS",
        "variants/REF",
        "variants/ALT",
        "variants/ID",
        "variants/INFO",  # Load entire INFO field for structured array access
        "variants/AF",    # Also request AF directly (scikit-allel auto-extracts standard INFO fields)
    ]
    
    if region is not None:
        chr_, start, end = region
        # Convert chromosome to reference format
        region_chr_ref = mapper.sumstats_to_reference(chr_, reference_file=vcf_path, as_string=True)
        region_str = f"{region_chr_ref}:{start}-{end}"
        log.write(f" -Loading VCF region: {region_str}")
        vcf_data = read_vcf(vcf_path, region=region_str, tabix=tabix, fields=fields_variant_only)
    else:
        log.write(" -Loading all variants from VCF")
        vcf_data = read_vcf(vcf_path, tabix=tabix, fields=fields_variant_only)
    
    if vcf_data is None or len(vcf_data["variants/POS"]) == 0:
        raise InputError("No variants found in VCF for the requested region.")
    
    # Extract variant information
    n_variants = len(vcf_data["variants/POS"])
    log.write(f" -Found {n_variants} variants")
    
    # Get chromosome (convert from reference format if needed)
    # Vectorized string conversion
    chr_data = vcf_data["variants/CHROM"]
    if isinstance(chr_data[0], bytes):
        # Vectorized bytes decoding
        chr_data = np.array([c.decode() if isinstance(c, bytes) else str(c) for c in chr_data], dtype=object)
    else:
        chr_data = np.array([str(c) for c in chr_data], dtype=object)
    
    # Convert chromosome names back to sumstats format (vectorized)
    if vcf_chr_dict:
        reverse_dict = {v: k for k, v in vcf_chr_dict.items()}
        # Vectorized mapping using numpy
        chr_array = np.array(chr_data, dtype=object)
        chr_data = np.array([reverse_dict.get(c, c) for c in chr_array], dtype=object)
    
    # Extract positions
    pos_data = vcf_data["variants/POS"].astype(np.int64)
    
    # Extract ID (SNP ID) from VCF if available (vectorized bytes decoding)
    snpid_data = None
    if "variants/ID" in vcf_data:
        snpid_data = vcf_data["variants/ID"]
        if isinstance(snpid_data[0], (bytes, np.bytes_)):
            snpid_data = np.char.decode(snpid_data.astype("S"), "utf-8")
        else:
            snpid_data = np.asarray(snpid_data, dtype=object)
        # Replace missing IDs ('.' or None) with None
        snpid_data = np.where((snpid_data == '.') | (snpid_data == 'None') | (snpid_data == ''), None, snpid_data)
    
    # Extract REF and ALT alleles (vectorized bytes decoding)
    ref_data = vcf_data["variants/REF"]
    if isinstance(ref_data[0], (bytes, np.bytes_)):
        ref_data = np.char.decode(ref_data.astype("S"), "utf-8")
    else:
        ref_data = np.asarray(ref_data, dtype=object)
    
    alt_data = vcf_data["variants/ALT"]
    # ALT can be 2D array (multiple ALT alleles per variant)
    if alt_data.ndim == 2:
        # Take first ALT allele
        alt_data = alt_data[:, 0]
    if isinstance(alt_data[0], (bytes, np.bytes_)):
        alt_data = np.char.decode(alt_data.astype("S"), "utf-8")
    else:
        alt_data = np.asarray(alt_data, dtype=object)
    
    # Extract EAF from INFO field (AF) if available, otherwise compute from genotypes
    # Note: scikit-allel automatically extracts standard INFO fields like AF as variants/AF,
    # not as variants/INFO["AF"]. Check both locations for compatibility.
    eaf_data = np.full(n_variants, np.nan, dtype=float)
    
    # First, try variants/AF (scikit-allel's automatic extraction)
    if "variants/AF" in vcf_data:
        af_info = vcf_data["variants/AF"]
        if af_info.ndim == 2:
            eaf_data = af_info[:, 0].astype(float)
        else:
            eaf_data = af_info.astype(float)
    # Fallback: try variants/INFO["AF"] (structured array access)
    elif "variants/INFO" in vcf_data and hasattr(vcf_data["variants/INFO"].dtype, 'names') and "AF" in vcf_data["variants/INFO"].dtype.names:
        af_info = vcf_data["variants/INFO"]["AF"]
        if af_info.ndim == 2:
            eaf_data = af_info[:, 0].astype(float)
        else:
            eaf_data = af_info.astype(float)
    
    # If EAF still missing, try to compute from genotypes (vectorized)
    if np.any(np.isnan(eaf_data)) and "calldata/GT" in vcf_data:
        # Compute AF from genotypes for missing values (vectorized)
        gt_array = GenotypeArray(vcf_data["calldata/GT"])
        n_alt = gt_array.to_n_alt(fill=-1)  # -1 for a missing call
        # Convert to float and handle missing genotypes (scikit-allel uses -1 for missing, not NaN)
        n_alt = n_alt.astype(float)
        n_alt[n_alt < 0] = np.nan  # Map missing genotypes (-1) to NaN
        # Vectorized: compute allele frequency: mean of alt allele counts / 2 (NaN-aware)
        computed_eaf = np.nanmean(n_alt, axis=1) / 2.0
        # Vectorized: fill in missing values using boolean indexing
        nan_mask = np.isnan(eaf_data)
        eaf_data[nan_mask] = computed_eaf[nan_mask]
    
    # If still missing, use a default (0.5 for common variants) - vectorized
    nan_count = np.isnan(eaf_data).sum()
    if nan_count > 0:
        log.warning(f" -{nan_count} variants have missing EAF, using default 0.5")
        eaf_data[np.isnan(eaf_data)] = 0.5
    
    # Extract INFO score if available
    info_data = np.full(n_variants, np.nan, dtype=float)
    if "variants/INFO" in vcf_data and "INFO" in vcf_data["variants/INFO"].dtype.names:
        info_data = vcf_data["variants/INFO"]["INFO"].astype(float)
    
    # Create Polars DataFrame directly for better performance
    # Convert object arrays to proper types for Polars
    data_dict = {
        "CHR": [str(c) for c in chr_data],  # Ensure string type
        "POS": pos_data,
        "EA": [str(a) for a in alt_data],  # Ensure string type
        "NEA": [str(r) for r in ref_data],  # Ensure string type
        "EAF": eaf_data,
    }
    
    # Add SNPID if available from VCF
    if snpid_data is not None:
        data_dict["SNPID"] = [str(s) if s is not None else None for s in snpid_data]
    
    # Add INFO if available
    if not np.all(np.isnan(info_data)):
        data_dict["INFO"] = info_data
    
    # Create Polars DataFrame with explicit types using Series to avoid object dtype
    # This ensures proper types from the start, which is required for sorting
    df = pl.DataFrame({
        "CHR": pl.Series("CHR", data_dict["CHR"], dtype=pl.Utf8),
        "POS": pl.Series("POS", data_dict["POS"], dtype=pl.Int64),
        "EA": pl.Series("EA", data_dict["EA"], dtype=pl.Utf8),
        "NEA": pl.Series("NEA", data_dict["NEA"], dtype=pl.Utf8),
        "EAF": pl.Series("EAF", data_dict["EAF"], dtype=pl.Float64),
    })
    
    # Add optional columns with proper types if they exist
    if "SNPID" in data_dict:
        df = df.with_columns(pl.Series("SNPID", data_dict["SNPID"], dtype=pl.Utf8))
    if "INFO" in data_dict:
        df = df.with_columns(pl.Series("INFO", data_dict["INFO"], dtype=pl.Float64))
    
    # Sort by position (Polars is much faster)
    # All columns are now properly typed (Utf8, Int64, Float64), so sorting will work
    df = df.sort(["CHR", "POS"])
    
    log.write(f" -Loaded {df.height} variants")
    return df


# =============================================================================
# Helper functions for global simulation (efficient X^T X approach)
# =============================================================================

def _decode_text(values: np.ndarray) -> np.ndarray:
    """VCF string fields as a str array (scikit-allel may return bytes)."""
    values = np.asarray(values)
    if values.size and isinstance(values.flat[0], (bytes, np.bytes_)):
        return np.char.decode(values.astype("S"), "utf-8")
    return np.asarray(values, dtype=str)


def _match_vcf_records(
    pos: np.ndarray,
    nea: np.ndarray,
    ea: np.ndarray,
    vcf_data: dict,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Match variants to VCF records on (POS, REF=NEA, ALT=EA).

    Each ALT of a multi-allelic record is its own key, so split records keep their own
    genotypes and an unsplit record is matched through the ALT equal to EA. The first VCF
    record wins for duplicated keys.

    Returns
    -------
    tuple of numpy.ndarray
        (indices into ``pos`` that matched, VCF record rows, 1-based ALT allele indices).
    """
    vcf_pos = np.asarray(vcf_data["variants/POS"], dtype=np.int64)
    vcf_ref = _decode_text(vcf_data["variants/REF"])
    vcf_alt = _decode_text(vcf_data["variants/ALT"])
    if vcf_alt.ndim == 1:
        vcf_alt = vcf_alt[:, np.newaxis]
    n_rec, n_alt = vcf_alt.shape
    records = pd.DataFrame({
        "POS": np.repeat(vcf_pos, n_alt),
        "NEA": np.repeat(vcf_ref, n_alt),
        "EA": vcf_alt.ravel(),
        "_ROW": np.repeat(np.arange(n_rec), n_alt),
        "_ALT_INDEX": np.tile(np.arange(1, n_alt + 1), n_rec),
    })
    records = records.loc[~records["EA"].isin(["", "."])].drop_duplicates(["POS", "NEA", "EA"], keep="first")
    query = pd.DataFrame({"POS": np.asarray(pos, dtype=np.int64), "NEA": np.asarray(nea, dtype=str),
                          "EA": np.asarray(ea, dtype=str), "_I": np.arange(len(pos))})
    hits = query.merge(records, on=["POS", "NEA", "EA"], how="inner").sort_values("_I")
    return (hits["_I"].to_numpy(dtype=int), hits["_ROW"].to_numpy(dtype=int),
            hits["_ALT_INDEX"].to_numpy(dtype=int))


def _ea_dosage(gt: np.ndarray, alt_index: np.ndarray) -> np.ndarray:
    """EA dosage (copies of the matched ALT) per variant and sample; NaN when a call is missing.

    Other ALT alleles of an unsplit multi-allelic record count as non-effect alleles.
    """
    gt = np.asarray(gt)
    missing = np.any(gt < 0, axis=2)
    count = (gt == np.asarray(alt_index)[:, None, None]).sum(axis=2).astype(np.float64)
    return np.where(missing, np.nan, count)


def _standardize_dosage(dosage: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Mean-impute missing dosages, then standardize each variant to sample mean 0 and variance 1.

    Parameters
    ----------
    dosage : numpy.ndarray
        ``(n_variants, n_samples)`` EA dosages with NaN for missing calls.

    Returns
    -------
    tuple of numpy.ndarray
        ``X`` of shape ``(n_samples, n_kept)`` and the boolean mask of kept (polymorphic) variants.
        A missing call is set to the variant's observed mean before standardizing, so it
        contributes 0 to ``X`` and ``diag((1/n) X^T X) = 1`` exactly.
    """
    G = np.asarray(dosage, dtype=np.float64).T
    observed = np.isfinite(G)
    n_obs = observed.sum(axis=0)
    mu = np.divide(np.where(observed, G, 0.0).sum(axis=0), n_obs,
                   out=np.full(G.shape[1], np.nan), where=n_obs > 0)
    G = np.where(observed, G, mu[np.newaxis, :])
    sd = G.std(axis=0, ddof=0)
    keep = (n_obs > 0) & (sd > 1e-10)
    X = (G[:, keep] - mu[np.newaxis, keep]) / sd[np.newaxis, keep]
    return X, keep


def _standardized_genotypes_one_chromosome(
    vcf_path: str,
    chrom: Union[int, str],
    pos: np.ndarray,
    nea: np.ndarray,
    ea: np.ndarray,
    tabix: Optional[bool],
    mapper: ChromosomeMapper,
    *,
    log: Log,
) -> Tuple[Optional[np.ndarray], np.ndarray]:
    """Standardized genotypes of the variants of one chromosome; (X, kept local indices)."""
    from gwaslab.io.formats.vcf import read_vcf_arrays as read_vcf

    region_chr_ref = mapper.sumstats_to_reference(chrom, reference_file=vcf_path, as_string=True)
    region_str = f"{region_chr_ref}:{int(pos.min())}-{int(pos.max())}"
    vcf_data = read_vcf(vcf_path, region=region_str, tabix=tabix,
                        fields=["variants/POS", "variants/REF", "variants/ALT", "calldata/GT"])
    empty = np.array([], dtype=int)
    if vcf_data is None or len(vcf_data["variants/POS"]) == 0 or "calldata/GT" not in vcf_data:
        log.warning(f" -No VCF genotypes for {region_str}")
        return None, empty
    local, rows, alt_index = _match_vcf_records(pos, nea, ea, vcf_data)
    if len(local) == 0:
        log.warning(f" -No variants matched in VCF for {region_str}")
        return None, empty
    X, keep = _standardize_dosage(_ea_dosage(vcf_data["calldata/GT"][rows], alt_index))
    if not keep.any():
        log.warning(f" -All matched variants are monomorphic in {region_str}")
        return None, empty
    return X, local[keep]


def _get_standardized_genotypes_for_block(
    vcf_path: str,
    variant_df: Union[pd.DataFrame, pl.DataFrame],
    start_idx: int,
    end_idx: int,
    region: Optional[Tuple[Union[int, str], int, int]] = None,
    vcf_chr_dict: Optional[dict] = None,
    tabix: Optional[bool] = None,
    mapper: Optional[ChromosomeMapper] = None,
    *,
    log: Log
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Extract and standardize panel genotypes for rows ``[start_idx, end_idx)`` of ``variant_df``.

    Variants are matched to VCF records on CHR, POS, REF (= NEA) and ALT (= EA); each
    chromosome of the block is read separately. The EA dosage of a matched record counts
    the matched ALT only. Missing calls are mean-imputed and each variant is standardized
    with its sample mean and SD, ``X_ij = (G_ij - mean_j) / sd_j``, so that ``diag(R) = 1``;
    monomorphic variants are dropped.

Parameters
----------
vcf_path : str
    Path to VCF file
variant_df : pd.DataFrame or pl.DataFrame
    Variants with CHR, POS, EA, NEA and EAF.
start_idx : int
    Start index of block in variant_df
end_idx : int
    End index of block in variant_df
region : tuple, optional
    Unused; the region of each chromosome is taken from the block positions.
vcf_chr_dict : dict, optional
    Unused; kept for call compatibility.
tabix : bool, optional
    Whether to use tabix indexing
mapper : ChromosomeMapper, optional
    Chromosome mapper instance
log : Log
    Logging object

Returns
-------
tuple
    (X, p, matched_indices): ``X`` is ``(n_samples, n_matched)``; ``p`` the block EAF of the
    matched variants; ``matched_indices`` their sorted indices within the block.
"""
    import polars as pl

    empty = (np.array([]).reshape(0, 0), np.array([]), np.array([], dtype=int))
    if tabix is None:
        tabix = which("tabix")
    if mapper is None:
        mapper = ChromosomeMapper(log=log)
        mapper.detect_reference_format(vcf_path)
    if isinstance(variant_df, pl.DataFrame):
        block = variant_df.slice(start_idx, end_idx - start_idx)
    else:
        block = variant_df.iloc[start_idx:end_idx]
    cols = {c: block[c].to_numpy() for c in ("CHR", "POS", "EA", "NEA", "EAF")}
    if len(cols["POS"]) == 0:
        return empty
    pos = cols["POS"].astype(np.int64)
    chrom_text = np.asarray(cols["CHR"], dtype=str)
    blocks, indices = [], []
    for chrom in pd.unique(chrom_text):
        on_chr = np.flatnonzero(chrom_text == chrom)
        X_chr, local = _standardized_genotypes_one_chromosome(
            vcf_path, cols["CHR"][on_chr[0]], pos[on_chr], cols["NEA"][on_chr], cols["EA"][on_chr],
            tabix, mapper, log=log,
        )
        if X_chr is not None:
            blocks.append(X_chr)
            indices.append(on_chr[local])
    if not blocks:
        return empty
    matched = np.concatenate(indices)
    order = np.argsort(matched, kind="stable")
    X = np.hstack(blocks)[:, order]
    matched = matched[order]
    return X, cols["EAF"][matched].astype(float), matched


def _chr_sort_key(x: Union[int, str]) -> Tuple[int, Union[int, str]]:
    """Natural sort key for chromosome identifiers."""
    x_str = str(x).lstrip("chrCHR")
    try:
        return (0, int(x_str))
    except ValueError:
        return (1, x_str)


def _autodetect_chromosomes_from_vcf(
    vcf_path: str,
    mapper: ChromosomeMapper,
    vcf_chr_dict: Optional[dict],
    *,
    log: Log,
) -> List[Union[int, str]]:
    """List chromosomes from VCF header contigs (no variant scan)."""

    contigs = mapper._extract_contigs_from_file(vcf_path)
    if not contigs:
        raise InputError("Could not detect chromosomes from VCF header contigs.")

    if vcf_chr_dict:
        reverse_dict = {v: k for k, v in vcf_chr_dict.items()}
        contigs = [reverse_dict.get(c, c) for c in contigs]

    unique_chrs = sorted({str(c) for c in contigs}, key=_chr_sort_key)
    log.write(
        f" -Auto-detected {len(unique_chrs)} chromosomes from VCF header: {unique_chrs[:5]}..."
        if len(unique_chrs) > 5
        else f" -Auto-detected {len(unique_chrs)} chromosomes from VCF header: {unique_chrs}",
    )
    return unique_chrs



def _get_standardized_genotypes_for_chromosome(
    vcf_path: str,
    variant_df: pl.DataFrame,
    start_idx: int,
    end_idx: int,
    vcf_chr_dict: Optional[dict] = None,
    tabix: Optional[bool] = None,
    mapper: Optional[ChromosomeMapper] = None,
    *,
    log: Log,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Load standardized genotypes for a contiguous chromosome slice in variant_df."""
    return _get_standardized_genotypes_for_block(
        vcf_path=vcf_path,
        variant_df=variant_df,
        start_idx=start_idx,
        end_idx=end_idx,
        region=None,
        vcf_chr_dict=vcf_chr_dict,
        tabix=tabix,
        mapper=mapper,
        log=log,
    )

