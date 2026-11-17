"""L2 ops: reference-panel VCF access for summary-statistics simulation (variants, standardized genotypes)."""
from __future__ import annotations

from shutil import which
from typing import List, Optional, Tuple, Union

import numpy as np
import pandas as pd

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
    log: Log,
    verbose: bool = True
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
verbose : bool
    Verbose flag
Returns
-------
pl.DataFrame
    Polars DataFrame with columns: CHR, POS, EA, NEA, EAF, INFO (if available)
"""
    from allel import GenotypeArray
    from allel import read_vcf
    import polars as pl
    
    if tabix is None:
        tabix = which("tabix")
    
    # Get or create mapper
    if mapper is None:
        mapper = ChromosomeMapper(log=log, verbose=verbose)
        mapper.detect_reference_format(vcf_path)
    
    # Auto-detect chromosome dictionary if not provided
    if vcf_chr_dict is None:
        vcf_chr_dict = auto_check_vcf_chr_dict(vcf_path, None, verbose, log)
    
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
        log.write(f" -Loading VCF region: {region_str}", verbose=verbose)
        vcf_data = read_vcf(vcf_path, region=region_str, tabix=tabix, fields=fields_variant_only)
    else:
        log.write(" -Loading all variants from VCF", verbose=verbose)
        vcf_data = read_vcf(vcf_path, tabix=tabix, fields=fields_variant_only)
    
    if vcf_data is None or len(vcf_data["variants/POS"]) == 0:
        raise ValueError("No variants found in VCF for the requested region.")
    
    # Extract variant information
    n_variants = len(vcf_data["variants/POS"])
    log.write(f" -Found {n_variants} variants", verbose=verbose)
    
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
        n_alt = gt_array.to_n_alt()  # Integer dtype, -1 for missing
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
        log.warning(f" -{nan_count} variants have missing EAF, using default 0.5", verbose=verbose)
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
    
    log.write(f" -Loaded {df.height} variants", verbose=verbose)
    return df


# =============================================================================
# Helper functions for global simulation (efficient X^T X approach)
# =============================================================================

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
    log: Log,
    verbose: bool = True
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Extract and standardize genotypes for a block of variants.
    
    Returns standardized genotype matrix X where:
        X_ij = (G_ij - 2p_j) / sqrt(2p_j(1-p_j))
    
Parameters
----------
vcf_path : str
    Path to VCF file
variant_df : pd.DataFrame
    DataFrame with variant information (must have CHR, POS, EA, NEA, EAF)
start_idx : int
    Start index of block in variant_df
end_idx : int
    End index of block in variant_df
region : tuple, optional
    Original region specification
vcf_chr_dict : dict, optional
    Chromosome mapping dictionary
tabix : bool, optional
    Whether to use tabix indexing
mapper : ChromosomeMapper, optional
    Chromosome mapper instance
log : Log, optional
    Logging object
verbose : bool
    Verbose flag
Returns
-------
tuple
    (X, p, matched_indices) where:
    - X: standardized genotype matrix (n_samples x n_variants), standardized using sample mean and SD
    - p: effect allele frequencies (n_variants,) - returned for compatibility but not used in standardization
    - matched_indices: indices in variant_df that were matched (n_variants,)
"""
    from allel import GenotypeArray
    from allel import read_vcf
    import polars as pl
    
    if tabix is None:
        tabix = which("tabix")
    
    # Get or create mapper
    if mapper is None:
        mapper = ChromosomeMapper(log=log, verbose=verbose)
        mapper.detect_reference_format(vcf_path)
    
    # Get block variant data - extract numpy arrays directly (avoid Polars→Pandas conversion)
    if isinstance(variant_df, pl.DataFrame):
        block_slice = variant_df.slice(start_idx, end_idx - start_idx)
        if block_slice.height == 0:
            return np.array([]).reshape(0, 0), np.array([]), np.array([], dtype=int)
        # Extract numpy arrays directly from Polars (much faster than converting to Pandas)
        block_pos = block_slice["POS"].to_numpy().astype(np.int64)
        block_nea = block_slice["NEA"].to_numpy()
        block_ea = block_slice["EA"].to_numpy()
        block_chr = block_slice["CHR"].to_numpy()
        block_eaf = block_slice["EAF"].to_numpy()
        # Need block_df for EAF lookup later, but only create if needed
        block_df = None  # Will create on-demand if needed
    else:
        block_df = variant_df.iloc[start_idx:end_idx]
        if len(block_df) == 0:
            return np.array([]).reshape(0, 0), np.array([]), np.array([], dtype=int)
        block_pos = block_df["POS"].values.astype(np.int64)
        block_nea = block_df["NEA"].values
        block_ea = block_df["EA"].values
        block_chr = block_df["CHR"].values
        block_eaf = block_df["EAF"].values
    
    # Determine region for this block
    chr_ = block_chr[0]
    start_pos = block_pos.min()
    end_pos = block_pos.max()
    
    # Convert chromosome to reference format
    region_chr_ref = mapper.sumstats_to_reference(chr_, reference_file=vcf_path, as_string=True)
    region_str = f"{region_chr_ref}:{start_pos}-{end_pos}"
    
    # Read VCF data for this block - minimal fields: POS, REF, ALT, GT
    vcf_data = read_vcf(
        vcf_path,
        region=region_str,
        tabix=tabix,
        fields=[
            "variants/POS",
            "variants/REF",
            "variants/ALT",
            "calldata/GT",
        ]
    )
    
    if vcf_data is None or len(vcf_data["variants/POS"]) == 0:
        log.warning(f" -No VCF data for block {start_idx}:{end_idx}", verbose=verbose)
        return np.array([]).reshape(0, 0), np.array([]), np.array([], dtype=int)
    
    # Match variants (vectorized bytes decoding)
    vcf_pos = vcf_data["variants/POS"].astype(np.int64)
    vcf_ref = vcf_data["variants/REF"]
    if isinstance(vcf_ref[0], (bytes, np.bytes_)):
        vcf_ref = np.char.decode(vcf_ref.astype("S"), "utf-8")
    else:
        vcf_ref = np.asarray(vcf_ref, dtype=object)
    
    vcf_alt = vcf_data["variants/ALT"]
    if vcf_alt.ndim == 2:
        vcf_alt = vcf_alt[:, 0]
    if isinstance(vcf_alt[0], (bytes, np.bytes_)):
        vcf_alt = np.char.decode(vcf_alt.astype("S"), "utf-8")
    else:
        vcf_alt = np.asarray(vcf_alt, dtype=object)
    
    # Match variants by position only (vectorized using np.isin)
    # Since VCF ALT = EA and VCF REF = NEA (by definition), we only need to match positions
    # Vectorized matching: find positions in block_pos that exist in vcf_pos
    matched_mask = np.isin(block_pos, vcf_pos)
    matched_block_indices = np.where(matched_mask)[0]
    
    if len(matched_block_indices) == 0:
        log.warning(f" -No variants matched in VCF for block {start_idx}:{end_idx}", verbose=verbose)
        return np.array([]).reshape(0, 0), np.array([]), np.array([], dtype=int)
    
    # Map block positions to VCF indices (take first match for each position)
    # Create sorted index for vcf_pos for efficient lookup
    vcf_pos_sorted_idx = np.argsort(vcf_pos)
    vcf_pos_sorted = vcf_pos[vcf_pos_sorted_idx]
    
    # Use searchsorted to find first match for each block position
    matched_positions = block_pos[matched_block_indices]
    vcf_match_idx = np.searchsorted(vcf_pos_sorted, matched_positions, side='left')
    # Ensure we don't go out of bounds
    vcf_match_idx = np.clip(vcf_match_idx, 0, len(vcf_pos_sorted) - 1)
    # Verify matches (positions must actually match)
    valid_match = vcf_pos_sorted[vcf_match_idx] == matched_positions
    matched_block_indices = matched_block_indices[valid_match]
    vcf_match_idx = vcf_match_idx[valid_match]
    # Map back to original vcf indices
    matched_indices = vcf_pos_sorted_idx[vcf_match_idx]
    
    if len(matched_indices) == 0:
        log.warning(f" -No variants matched in VCF for block {start_idx}:{end_idx}", verbose=verbose)
        return np.array([]).reshape(0, 0), np.array([]), np.array([], dtype=int)
    
    matched_indices = np.array(matched_indices, dtype=int)
    matched_block_indices = np.array(matched_block_indices, dtype=int)
    
    # Get genotypes
    if "calldata/GT" not in vcf_data:
        log.warning(" -No genotype data in VCF", verbose=verbose)
        return np.array([]).reshape(0, 0), np.array([]), np.array([], dtype=int)
    
    gt_array = GenotypeArray(vcf_data["calldata/GT"][matched_indices])
    n_alt = gt_array.to_n_alt()  # Shape: (n_variants, n_samples), integer dtype, -1 for missing
    # VCF ALT = EA, so n_alt directly represents EA dosage (0/1/2)
    
    # Convert to float and handle missing genotypes (scikit-allel uses -1 for missing, not NaN)
    n_alt = n_alt.astype(float)
    n_alt[n_alt < 0] = np.nan  # Map missing genotypes (-1) to NaN
    
    # Check for monomorphic variants (use nanstd to handle missing genotypes)
    variant_std = np.nanstd(n_alt, axis=1)
    polymorphic_mask = variant_std > 1e-10
    
    if polymorphic_mask.sum() == 0:
        log.warning(f" -All variants are monomorphic in block {start_idx}:{end_idx}", verbose=verbose)
        return np.array([]).reshape(0, 0), np.array([]), np.array([], dtype=int)
    
    # Filter to polymorphic variants
    n_alt_poly = n_alt[polymorphic_mask, :]
    matched_block_indices_poly = matched_block_indices[polymorphic_mask]
    
    # Get EAF from block data for matched variants
    # VCF ALT = EA, so EAF from VCF is already correct (no flipping needed)
    # Use pre-extracted block_eaf array (much faster than accessing block_df)
    if block_df is None:
        # Polars case: use pre-extracted array
        p = block_eaf[matched_block_indices_poly]
    else:
        # Pandas case: extract from DataFrame
        p = block_df.iloc[matched_block_indices_poly]["EAF"].values
    
    p = p.astype(float)
    
    # Standardize genotypes using sample statistics (not theoretical HWE values)
    # This ensures diag(R) = 1 exactly, preventing λGC inflation
    # 
    # Step 1: Transpose genotype matrix
    # n_alt is (n_variants, n_samples), we need (n_samples, n_variants) for standardization
    G = n_alt_poly.T.astype(np.float64, copy=False)  # Shape: (n_samples, n_variants)
    n_samples = G.shape[0]
    
    # Step 2: Compute sample-based standardization: X = (G - μ) / σ
    # where μ and σ are computed from the actual genotype matrix (not theoretical HWE)
    # This ensures each column has exactly mean=0 and var=1 in the sample
    # This is critical: theoretical standardization X = (G - 2p) / sqrt(2p(1-p)) 
    # only works in expectation under HWE and infinite samples. In finite samples,
    # it can lead to diag(R) ≠ 1 and λGC inflation.
    mu = np.nanmean(G, axis=0).astype(np.float64)  # Sample mean per variant (handles NaN)
    sd = np.nanstd(G, axis=0, ddof=0).astype(np.float64)  # Sample SD per variant (ddof=0 for population SD)
    
    # Step 3: Avoid division by zero for monomorphic variants
    # Should be filtered already, but safety check to prevent numerical errors
    sd = np.clip(sd, 1e-6, None).astype(np.float64)
    
    # Step 4: Standardize: X = (G - μ) / σ
    # Broadcast mu and sd across samples to standardize each variant
    X = ((G - mu[np.newaxis, :]) / sd[np.newaxis, :]).astype(np.float64)
    
    # Step 5: Handle missing data (NaN in genotypes)
    # Set to 0 (mean-centered) after standardization
    # After standardization, NaN values should be 0 since we subtract the mean
    X = np.where(np.isfinite(X), X, 0.0).astype(np.float64)
    
    return X, p, matched_block_indices_poly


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
    verbose: bool = True,
) -> List[Union[int, str]]:
    """List chromosomes from VCF header contigs (no variant scan)."""

    contigs = mapper._extract_contigs_from_file(vcf_path)
    if not contigs:
        raise ValueError("Could not detect chromosomes from VCF header contigs.")

    if vcf_chr_dict:
        reverse_dict = {v: k for k, v in vcf_chr_dict.items()}
        contigs = [reverse_dict.get(c, c) for c in contigs]

    unique_chrs = sorted({str(c) for c in contigs}, key=_chr_sort_key)
    log.write(
        f" -Auto-detected {len(unique_chrs)} chromosomes from VCF header: {unique_chrs[:5]}..."
        if len(unique_chrs) > 5
        else f" -Auto-detected {len(unique_chrs)} chromosomes from VCF header: {unique_chrs}",
        verbose=verbose,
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
    verbose: bool = False,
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
        verbose=verbose,
    )

