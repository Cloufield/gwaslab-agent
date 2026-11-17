"""L3 analysis: LD sources (PLINK bfile/pfile, VCF, precomputed matrix + map) for multi-study fine-mapping: detection, LD maps and matrices for a set of variants."""

import numpy as np
import pandas as pd

import gc
from typing import Optional, List, Dict, Any, Tuple, Union

from gwaslab.common.log import Log


from gwaslab.io.formats.plink import _process_plink_input_files
from gwaslab.analysis.ld_matrix import _calculate_ld_r
from shutil import which
from gwaslab.ops.ld import _load_ld_matrix, _load_ld_map


def _detect_ld_source_types(
    n_studies: int,
    ld_paths_list: List[Optional[str]],
    ld_maps_list: List[Optional[str]],
    bfiles: List[Optional[str]],
    pfiles: List[Optional[str]],
    vcfs: List[Optional[str]],
    log: Log,
    verbose: bool
) -> List[str]:
    """Detect LD source type for each study.
    
    Priority: ld_paths+ld_maps > bfile > pfile > vcf
    
Returns
        List of source types, one per study
"""
    ld_source_types = []
    for i in range(n_studies):
        source_type = _detect_ld_source_type(
            ld_path=ld_paths_list[i],
            ld_map_path=ld_maps_list[i],
            bfile=bfiles[i],
            pfile=pfiles[i],
            vcf=vcfs[i]
        )
        ld_source_types.append(source_type)
        log.write(" -Study {} will use LD source type: {}".format(i+1, source_type), verbose=verbose)
    return ld_source_types

def _get_all_ld_maps(
    n_studies: int,
    studies: List[str],
    ld_source_types: List[str],
    row: pd.Series,
    locus_sumstats: pd.DataFrame,
    ld_maps_list: List[Optional[str]],
    ld_map_dics_list: List[Optional[Dict[str, str]]],
    ld_map_kwargs: Dict[str, Any],
    bfiles: List[Optional[str]],
    pfiles: List[Optional[str]],
    vcfs: List[Optional[str]],
    window_kb: int,
    plink: str,
    plink2: str,
    threads: int,
    memory: Optional[int],
    overwrite: bool,
    tabix_list: List[Optional[Union[bool, str]]],
    log: Log,
    verbose: bool,
    **kwargs: Any
) -> List[pd.DataFrame]:
    """Get LD maps (variant information) for all studies.
    
    This is STEP 2: Extract variant information from each LD source
    without calculating LD matrices yet.
    
Returns
        List of LD maps, one per study
"""
    all_ld_maps = []
    log.write(" -Getting LD maps for all studies to determine common SNPs...", verbose=verbose)
    
    for i in range(n_studies):
        gc.collect()
        study_name = studies[i] if studies else "study_{}".format(i+1)
        
        log.write(" -Study {} ({}): Getting LD map from {}...".format(i+1, study_name, ld_source_types[i]), verbose=verbose)
        
        # Get LD map from source (variant information only, not LD matrix yet)
        ld_map = _get_ld_map_from_source(
            source_type=ld_source_types[i],
            study_index=i,
            row=row,
            locus_sumstats=locus_sumstats,
            ld_map_path=ld_maps_list[i],
            ld_map_rename_dic=ld_map_dics_list[i],
            ld_map_kwargs=ld_map_kwargs,
            bfile=bfiles[i],
            pfile=pfiles[i],
            vcf=vcfs[i],
            window_kb=window_kb,
            plink=plink,
            plink2=plink2,
            threads=threads,
            memory=memory,
            overwrite=overwrite,
            tabix=tabix_list[i],
            log=log,
            verbose=verbose,
            **kwargs
        )
        
        all_ld_maps.append(ld_map)
    
    return all_ld_maps

def _detect_ld_source_type(
    ld_path: Optional[str] = None,
    ld_map_path: Optional[str] = None,
    bfile: Optional[str] = None,
    pfile: Optional[str] = None,
    vcf: Optional[str] = None
) -> str:
    """Detect the type of LD source based on provided parameters.
    
Parameters
----------
ld_path : Optional[str]
    Path to pre-computed LD matrix file
ld_map_path : Optional[str]
    Path to LD map file (variant annotation file)
bfile : Optional[str]
    Path to PLINK bfile prefix
pfile : Optional[str]
    Path to PLINK pfile prefix
vcf : Optional[str]
    Path to VCF file
Returns
-------
str
    LD source type: "precomputed", "bfile", "pfile", or "vcf"
"""
    if ld_path is not None and ld_map_path is not None:
        return "precomputed"
    elif bfile is not None:
        return "bfile"
    elif pfile is not None:
        return "pfile"
    elif vcf is not None:
        return "vcf"
    else:
        raise ValueError("No LD source provided. Please provide one of: ld_path+ld_map_path, bfile, pfile, or vcf")

def _get_ld_map_from_source(
    source_type: str,
    study_index: int,
    row: pd.Series,
    locus_sumstats: pd.DataFrame,
    ld_map_path: Optional[str] = None,
    ld_map_rename_dic: Optional[Union[Dict[str, str], List[str]]] = None,
    ld_map_kwargs: Optional[Dict[str, Any]] = None,
    bfile: Optional[str] = None,
    pfile: Optional[str] = None,
    vcf: Optional[str] = None,
    window_kb: int = 1000,
    plink: str = "plink",
    plink2: str = "plink2",
    threads: int = 1,
    memory: Optional[int] = None,
    overwrite: bool = False,
    tabix: Optional[Union[bool, str]] = None,
    *, log: Log,
    verbose: bool = True,
    **kwargs: Any
) -> pd.DataFrame:
    """Get LD map (variant information) from any source type without calculating LD matrix.
    
    This is used in the first pass to determine common variants across all studies.
    Only variant information (CHR, POS, EA, NEA) is extracted, not LD values.
    
Parameters
----------
source_type : str
    Type of LD source: "precomputed", "bfile", "pfile", or "vcf"
study_index : int
    Index of the study (0-based)
row : pd.Series
    Lead variant information (CHR, POS, SNPID)
locus_sumstats : pd.DataFrame
    Summary statistics for the locus
ld_map_path : Optional[str]
    Path to LD map file (for precomputed source)
ld_map_rename_dic : Optional[Union[Dict[str, str], List[str]]]
    Dictionary mapping column names in LD map files
ld_map_kwargs : Optional[Dict[str, Any]]
    Additional keyword arguments for loading LD map files
bfile : Optional[str]
    Path to PLINK bfile prefix (for bfile source)
pfile : Optional[str]
    Path to PLINK pfile prefix (for pfile source)
vcf : Optional[str]
    Path to VCF file (for vcf source)
window_kb : int
    Window size in kilobases
plink : str
    Path to plink executable
plink2 : str
    Path to plink2 executable
threads : int
    Number of threads
memory : Optional[int]
    Memory limit in MB
overwrite : bool
    Whether to overwrite existing files
tabix : Optional[Union[bool, str]]
    Tabix executable path or True to auto-detect. If None, auto-detects.
    Used for efficient VCF region queries when reading VCF files.
log : Log
    Log object
verbose : bool
    Verbose output
    **kwargs : Any
    Additional keyword arguments
Returns
-------
pd.DataFrame
    LD map with columns: SNPID_bim, CHR, POS, EA_bim, NEA_bim, _INDEX_BIM
"""
    if source_type == "precomputed":
        if ld_map_path is None:
            raise ValueError("ld_map_path is required for precomputed LD source")
        log.write(" -Loading LD map for study {}...".format(study_index + 1), verbose=verbose)
        ld_map = _load_ld_map(ld_map_path, ld_map_rename_dic=ld_map_rename_dic, **ld_map_kwargs if ld_map_kwargs else {})
        if "_INDEX_BIM" not in ld_map.columns:
            ld_map["_INDEX_BIM"] = range(len(ld_map))
        return ld_map
    
    elif source_type in ["bfile", "pfile"]:
        # Logging already done at caller level
        
        # Process PLINK input files and get BIM/PVAR
        bfile_prefix, plink_log, ref_bims, filetype = _process_plink_input_files(
            chrlist=[row["CHR"]],
            bfile=bfile if source_type == "bfile" else None,
            pfile=pfile if source_type == "pfile" else None,
            vcf=None,
            plink_log="",
            threads=threads,
            log=log,
            load_bim=True,
            overwrite=overwrite,
            plink=plink,
            plink2=plink2,
            convert="bfile",
            **kwargs
        )
        
        if len(ref_bims) == 0:
            raise ValueError("No BIM/PVAR data loaded for study {}".format(study_index + 1))
        
        ref_bim = ref_bims[0]
        
        # Filter to locus window
        locus_ref_bim = ref_bim[
            (ref_bim["CHR_bim"] == str(row["CHR"])) &
            (ref_bim["POS_bim"] >= row["POS"] - window_kb * 1000) &
            (ref_bim["POS_bim"] <= row["POS"] + window_kb * 1000)
        ].copy()
        
        # Create LD map from BIM/PVAR
        ld_map = pd.DataFrame()
        ld_map["SNPID_bim"] = locus_ref_bim["SNPID"]
        # Keep CHR as int (convert from string if needed)
        if pd.api.types.is_string_dtype(locus_ref_bim["CHR_bim"]):
            ld_map["CHR"] = pd.to_numeric(locus_ref_bim["CHR_bim"], errors='coerce').astype('Int64')
        else:
            ld_map["CHR"] = locus_ref_bim["CHR_bim"].astype('Int64')
        ld_map["POS"] = locus_ref_bim["POS_bim"]
        ld_map["EA_bim"] = locus_ref_bim["EA_bim"]
        ld_map["NEA_bim"] = locus_ref_bim["NEA_bim"]
        ld_map["_INDEX_BIM"] = range(len(ld_map))
        
        return ld_map
    
    elif source_type == "vcf":
        from gwaslab.io.formats.vcf import read_vcf
        from gwaslab.io.formats.chromosome_mapper import ChromosomeMapper
        
        # Define region for VCF extraction
        # Ensure start position is at least 1 (chromosomes start at position 1)
        region_start = max(1, row["POS"] - window_kb * 1000)
        region_end = row["POS"] + window_kb * 1000
        region = (row["CHR"], region_start, region_end)
        
        # Get mapper and convert chromosome
        mapper = ChromosomeMapper(log=log, verbose=False)  # Reduce verbosity
        mapper.detect_reference_format(vcf)
        region_chr_ref = mapper.sumstats_to_reference(region[0], reference_file=vcf, as_string=True)
        region_str = f"{region_chr_ref}:{region[1]}-{region[2]}"
        
        # Auto-detect tabix if not provided (only log once if not already detected)
        if tabix is None:
            tabix = which("tabix")
            if not tabix:
                log.write(" -tabix not found, VCF will be read without indexing (slower)", verbose=verbose)
        elif tabix is True:
            tabix = which("tabix")
        
        # Read VCF (tabix enables efficient region queries for indexed VCF files)
        ref_genotype = read_vcf(vcf, region=region_str, tabix=tabix)
        if ref_genotype is None or len(ref_genotype.get("variants/POS", [])) == 0:
            raise ValueError("No variants found in VCF for study {}".format(study_index + 1))
        
        # Create LD map from VCF variants
        # Keep CHR as int (region[0] should already be int)
        ld_map = pd.DataFrame()
        ld_map["CHR"] = pd.Series([int(region[0])] * len(ref_genotype["variants/POS"]), dtype='Int64')
        ld_map["POS"] = ref_genotype["variants/POS"]
        ld_map["EA_bim"] = [alt[0] if len(alt) > 0 else "N" for alt in ref_genotype["variants/ALT"]]
        ld_map["NEA_bim"] = ref_genotype["variants/REF"]
        ld_map["SNPID_bim"] = ref_genotype.get("variants/ID", ["{}:{}".format(region[0], pos) for pos in ld_map["POS"]])
        ld_map["_INDEX_BIM"] = range(len(ld_map))
        
        return ld_map
    
    else:
        raise ValueError("Unknown LD source type: {}".format(source_type))

def _get_ld_matrix_for_common_variants(
    source_type: str,
    study_index: int,
    row: pd.Series,
    common_variants: pd.DataFrame,
    ld_path: Optional[str] = None,
    ld_map_path: Optional[str] = None,
    ld_fmt: str = "npz",
    ld_if_square: bool = False,
    ld_if_add_T: bool = False,
    bfile: Optional[str] = None,
    pfile: Optional[str] = None,
    vcf: Optional[str] = None,
    window_kb: int = 1000,
    out: str = "./",
    group: Optional[str] = None,
    study: Optional[str] = None,
    plink: str = "plink",
    plink2: str = "plink2",
    threads: int = 1,
    mode: str = "r",
    memory: Optional[int] = None,
    overwrite: bool = False,
    extra_plink_option: str = "",
    tabix: Optional[Union[bool, str]] = None,
    *, log: Log,
    verbose: bool = True,
    **kwargs: Any
) -> Tuple[np.ndarray, str]:
    """Get LD matrix for common variants only.
    
    For precomputed: Load full matrix and extract sub-matrix for common variants.
    For bfile/pfile/vcf: Calculate LD matrix using only common variants.
    
Returns
        (ld_matrix, plink_log) where ld_matrix has shape (len(common_variants), len(common_variants))
"""
    plink_log = ""
    index_suffix = "_{}".format(study_index + 1)
    index_col = "_INDEX_BIM" + index_suffix
    
    if source_type == "precomputed":
        # Load full LD matrix
        r_matrix = _load_ld_matrix(ld_path, fmt=ld_fmt, if_square=ld_if_square, if_add_T=ld_if_add_T, log=log, verbose=verbose)
        # Extract sub-matrix for common variants using original indices
        index_col = "_INDEX_BIM_{}".format(study_index + 1)
        indices = common_variants[index_col].values.astype(int)
        r_matrix = r_matrix[np.ix_(indices, indices)]
        # For precomputed, we use the original indices, so no need to return matched_sumstats
        return r_matrix, plink_log, None
    
    elif source_type in ["bfile", "pfile"]:
        # Calculate LD matrix using only common variants
        study_name = study if study else "study_{}".format(study_index + 1)
        matched_snp_list_path = "{}/{}_{}_{}.snplist.raw".format(out.rstrip("/"), study_name, row["SNPID"], window_kb)
        matched_sumstats_path = "{}/{}_{}_{}.sumstats".format(out.rstrip("/"), study_name, row["SNPID"], window_kb)
        
        # Export SNP list and sumstats for PLINK
        common_variants["SNPID"].to_csv(matched_snp_list_path, index=None, header=None)
        common_variants[["SNPID", "CHR", "POS", "EA", "NEA"]].to_csv(matched_sumstats_path, sep="\t", index=None)
        
        # Get bfile prefix
        bfile_prefix, _, _, filetype = _process_plink_input_files(
            chrlist=[row["CHR"]],
            bfile=bfile if source_type == "bfile" else None,
            pfile=pfile if source_type == "pfile" else None,
            vcf=None,
            plink_log="",
            threads=threads,
            log=log,
            load_bim=False,
            overwrite=overwrite,
            plink=plink,
            plink2=plink2,
            convert="bfile",
            **kwargs
        )
        
        # Calculate LD matrix
        matched_ld_matrix_path, plink_log = _calculate_ld_r(
            study=study_name,
            matched_sumstats_snpid=common_variants["SNPID"],
            row=row,
            bfile_prefix=bfile_prefix,
            threads=threads,
            window_kb=window_kb,
            out=out,
            plink_log=plink_log,
            log=log,
            memory=memory,
            mode=mode,
            filetype=filetype,
            plink=plink,
            plink2=plink2,
            ref_allele_path=matched_sumstats_path,
            extra_plink_option=extra_plink_option,
            verbose=verbose
        )
        
        # Load the calculated LD matrix
        # For bfile/pfile, the LD matrix is calculated for the matched variants only,
        # so it's already in the correct order and size matches common_variants
        r_matrix = np.loadtxt(matched_ld_matrix_path)
        return r_matrix, plink_log, None
    
    elif source_type == "vcf":
        # Calculate LD matrix from VCF using only common variants
        from gwaslab.ops.ld import get_ld_matrix_from_vcf
        from gwaslab.schema.region import format_region
        
        # Auto-detect tabix if not provided (only log if not found)
        if tabix is None:
            tabix = which("tabix")
            if not tabix:
                log.write(" -tabix not found, VCF will be read without indexing (slower)", verbose=verbose)
        elif tabix is True:
            tabix = which("tabix")
        
        # CRITICAL: _get_ld_matrix_from_vcf filters sumstats to region using _filter_region,
        # which uses strict boundaries (POS > start and POS < end, excluding boundaries).
        # However, _extract_variants_in_locus uses (POS >= start - window and POS < start + window).
        # To ensure common_variants pass the filter, we expand the region slightly to account
        # for boundary exclusion. We add 1bp to start (so POS > start-1 includes POS >= start)
        # and subtract 1bp from end (so POS < end+1 includes POS < end).
        # Also ensure start position is at least 1 (chromosomes start at position 1)
        region_start = max(1, row["POS"] - window_kb * 1000 - 1)  # Expand by 1bp to account for > vs >=
        region_end = row["POS"] + window_kb * 1000 + 1     # Expand by 1bp to account for < vs <=
        region = format_region(row["CHR"], region_start, region_end)
        
        # Keep CHR as int - _filter_region will handle normalization internally
        # Get LD matrix from VCF (will match common variants)
        # tabix enables efficient region queries for indexed VCF files
        matched_sumstats, ld_matrix = get_ld_matrix_from_vcf(
            common_variants,
            vcf_path=vcf,
            region=region,
            log=log,
            verbose=verbose,
            tabix=tabix
        )
        
        # Check if we got valid results
        if len(matched_sumstats) == 0 or ld_matrix.size == 0:
            raise ValueError("No variants matched in VCF for study {} after region filtering. "
                           "This may indicate a region format mismatch or that all variants were filtered out. "
                           "Common variants count: {}, Region: {}".format(
                               study_index + 1, len(common_variants), region))
        
        # CRITICAL: For VCF sources, the LD matrix returned by _get_ld_matrix_from_vcf
        # is already filtered to matched variants and is in the same order as matched_sumstats.
        # The matrix shape (n, n) matches len(matched_sumstats), so we need to use sequential
        # indices (0, 1, 2, ...) rather than the original _INDEX_BIM from the LD map extraction.
        # 
        # We return the matched_sumstats so the caller can update _INDEX_BIM accordingly.
        # For now, we'll handle this in the caller by checking if matrix shape matches variant count.
        
        # Convert r^2 to |r|
        ld_matrix = np.sqrt(np.abs(ld_matrix))
        
        # Return matched_sumstats so caller can verify order and update indices if needed
        # The matched_sumstats should be in the same order as the LD matrix rows/cols
        return ld_matrix, plink_log, matched_sumstats
    
    else:
        raise ValueError("Unknown LD source type: {}".format(source_type))


###################################################################################################################################################################
####################################################################################################
def _extract_variants_from_ld_matrix_m(
    merged_sumstats: pd.DataFrame, 
    r_matrix: np.ndarray, 
    out: str, 
    group: str, 
    row: pd.Series, 
    window_kb: int, 
    log: Log, 
    verbose: bool, 
    index: int
) -> str:
    """Extract sub-matrix from full LD matrix for matched variants.
    
    This function ensures the extracted LD matrix:
    1. Contains only variants in merged_sumstats (using _INDEX_BIM_{index+1})
    2. Has the same order as merged_sumstats
    3. Has allele flips corrected (negate rows/cols for flipped variants)
    
    The extracted matrix will have shape (len(merged_sumstats), len(merged_sumstats))
    and matches the variant order in merged_sumstats exactly.
"""
    # study suffixes starting from 1
    index_bim_header = "_INDEX_BIM_{}".format(index + 1) 
    flipped_header = "_FLIPPED_{}".format(index + 1) 
    
    # Get indices: these point to rows/columns in the full LD matrix
    # Each value in avaiable_index corresponds to a variant in merged_sumstats
    avaiable_index = merged_sumstats[index_bim_header].values 
    
    # Validate indices before extraction
    if len(avaiable_index) == 0:
        raise ValueError("No valid indices found for study {}. Cannot extract LD matrix.".format(index + 1))
    
    # Check if indices are within LD matrix bounds
    max_index = avaiable_index.max() if len(avaiable_index) > 0 else -1
    if max_index >= r_matrix.shape[0] or max_index < 0:
        raise ValueError("Invalid indices for study {}: max_index={}, matrix_shape={}".format(
            index + 1, max_index, r_matrix.shape))
    
    if r_matrix.size == 0:
        raise ValueError("LD matrix is empty for study {}. Cannot extract sub-matrix.".format(index + 1))
    
    # Get flip flags: True for variants where alleles are flipped
    flipped = merged_sumstats[flipped_header].values 
    
    # Extract sub-matrix using fancy indexing
    # np.ix_ creates index arrays for both dimensions, extracting the sub-matrix
    # The result has shape (len(merged_sumstats), len(merged_sumstats))
    # and the order matches merged_sumstats
    reduced_r_matrix = r_matrix[np.ix_(avaiable_index, avaiable_index)]
    
    # Correct for allele flips: if a variant's alleles are flipped, we negate
    # its row and column in the LD matrix. This is because LD is calculated
    # based on allele coding, and flipping alleles changes the sign of correlations.
    n_flipped = sum(flipped)
    if n_flipped > 0:
        log.write(" -Flipping LD matrix for {} variants...".format(n_flipped), verbose=verbose)
    reduced_r_matrix[flipped,:] = -1 * reduced_r_matrix[flipped,:]
    reduced_r_matrix[:,flipped] = -1 * reduced_r_matrix[:,flipped]

    output_prefix =  "{}/{}_{}_{}_{}".format(out.rstrip("/"),group,row["SNPID"],window_kb, index + 1)
    output_path = "{}.ld.gz".format(output_prefix)
    
    pd.DataFrame(reduced_r_matrix).to_csv(output_path,sep="\t",index=None,header=None)
    #reduced_r_matrix.to_csv("{}.ld.gz".format(output_prefix),se="\t")
    return output_path
