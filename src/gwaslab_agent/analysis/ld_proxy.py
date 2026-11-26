from shutil import which
import pandas as pd
import numpy as np
from typing import Optional, List, Dict, Any, Tuple
from gwaslab_agent.common.log import Log

from gwaslab_agent.io.formats.vcf import auto_check_vcf_chr_dict
from gwaslab_agent.ops.ld import _dosage_r2, _matched_vcf_rows, _vcf_allele_index, _vcf_ld_dosage
def _valid_effects(table: pd.DataFrame, suffixes: Tuple[str, ...]) -> np.ndarray:
    """Rows with finite BETA and positive finite SE for every suffix whose columns exist."""
    valid = np.ones(len(table), dtype=bool)
    for suffix in suffixes:
        if "BETA" + suffix in table and "SE" + suffix in table:
            beta = pd.to_numeric(table["BETA" + suffix], errors="coerce").to_numpy(dtype=float)
            se = pd.to_numeric(table["SE" + suffix], errors="coerce").to_numpy(dtype=float)
            valid &= np.isfinite(beta) & np.isfinite(se) & (se > 0)
    return valid


def _extract_with_ld_proxy(
    snplist: Optional[List[str]] = None,
    common_sumstats: Optional[pd.DataFrame] = None,
    sumstats1: Optional[pd.DataFrame] = None,
    vcf_path: Optional[str] = None, 
    vcf_chr_dict: Optional[Dict[str, str]] = None,
    tabix: Optional[str] = None,
    log: Optional[Log] = None, 
    window_kb: int = 100,
    ld_threshold: float = 0.8,
    suffixes: Tuple[str, str] = ("_1", "_2"),
) -> pd.DataFrame:
    """Extract variants from the two-study table, replacing unusable ones by an LD proxy.

A variant needs a proxy when it is absent from ``common_sumstats`` or its second-study
BETA/SE is missing or invalid (non-finite BETA, SE not positive and finite). A proxy is a
variant of ``common_sumstats`` within ``window_kb`` (inclusive) with valid BETA/SE in both
studies and LD r2 > ``ld_threshold`` with the variant; the highest r2 wins, ties broken by
distance and then position.

Parameters
----------
snplist : list or None
    List of SNP IDs to find proxies for.
common_sumstats : pandas.DataFrame or None
    Two-study table (BETA/SE with ``suffixes``).
sumstats1 : pandas.DataFrame or None
    First-study table with POS, EA_1 and NEA_1, used to locate variants needing a proxy.
vcf_path : str or None
    Path to the VCF file for reference genotypes.
vcf_chr_dict : dict or None
    Dictionary mapping chromosomes to VCF region strings.
tabix : str or None
    Path to tabix executable.
log : gwaslab_agent.g_Log.Log
    Logging object.
window_kb : int
    Size in kb for the flanking region around each SNP.
ld_threshold : float
    Minimum R^2 value to consider a proxy valid.
suffixes : tuple of str
    Column suffixes of the two studies.
Returns
-------
pandas.DataFrame
    Extracted summary statistics including matched proxies.
"""
    log = Log() if log is None else log
    log.write(" -Loading reference genotype...")
    log.write(" -reference vcf path : "+ vcf_path)
    if tabix is None:
        tabix = which("tabix")
    vcf_chr_dict = auto_check_vcf_chr_dict(vcf_path=vcf_path, vcf_chr_dict=vcf_chr_dict, log=log)

    usable_ids = set(common_sumstats.loc[_valid_effects(common_sumstats, suffixes[1:]), "SNPID"])
    no_need = [i for i in snplist if i in usable_ids]
    is_needed = [i for i in snplist if i not in usable_ids]
    extracted_sumstats = common_sumstats.loc[common_sumstats["SNPID"].isin(no_need), :]
    candidates = common_sumstats.loc[_valid_effects(common_sumstats, suffixes)]

    ld_proxies = []
    in_sumstats = sumstats1.loc[sumstats1["SNPID"].isin(is_needed), :]
    if len(in_sumstats) == 0:
        log.write(" -No available variants for LD proxy checking...Skipping... ")
    else:
        log.write(" -{} available variants for LD proxy checking... ".format(len(in_sumstats)))

    for index, row in in_sumstats.iterrows():
        snpid = row["SNPID"]
        chrom = int(row["CHR"])
        pos = int(row["POS"])
        start = max(1, pos - window_kb * 1000)
        end = pos + window_kb * 1000
        flanking_sumstats = candidates.loc[(candidates["CHR"] == chrom) & (candidates["POS"] >= start)
                                           & (candidates["POS"] <= end) & (candidates["SNPID"] != snpid)].copy()
        log.write(" -Extract {} variants in flanking region of {} for checking: {}:{}-{}".format(
            len(flanking_sumstats), snpid, chrom, start, end))
        if len(flanking_sumstats) == 0:
            log.write("  -No available variants in the region...Skipping!")
            continue
        flanking_sumstats = _get_rsq(row=in_sumstats.loc[index, ["POS", "NEA_1", "EA_1"]], sumstats=flanking_sumstats,
                                     row_pos=pos, vcf_path=vcf_path, region=(chrom, start, end), log=log,
                                     vcf_chr_dict=vcf_chr_dict, tabix=tabix)
        if flanking_sumstats is None:
            log.write("  -{} is not found in the vcf...Skipping!".format(snpid))
            continue
        flanking_sumstats = flanking_sumstats.loc[flanking_sumstats["RSQ"] > ld_threshold, :]
        log.write("  -Variants in LD with {} (RSQ > {}): {}".format(snpid, ld_threshold, len(flanking_sumstats)))
        if len(flanking_sumstats) > 0:
            best = (flanking_sumstats.assign(_DIST=(flanking_sumstats["POS"] - pos).abs())
                    .sort_values(["RSQ", "_DIST", "POS"], ascending=[False, True, True], kind="stable")
                    .iloc[[0]].drop(columns=["_DIST", "REFINDEX"], errors="ignore"))
            log.write("  -Proxy for {} is found: {} (LD RSQ= {})".format(
                snpid, best["SNPID"].iloc[0], best["RSQ"].iloc[0]))
            ld_proxies.append(best.assign(LD_REF_VARIANT=snpid))

    return pd.concat([extracted_sumstats, *ld_proxies], ignore_index=True)


def _extract_vcf_proxies_not_in_sumstats(
    ref_genotype: Optional[Dict[str, Any]], 
    vcf_proxies_df: pd.DataFrame, 
    chrom: int, 
    snpid: str, 
    ld_threshold: float, 
    common_sumstats: pd.DataFrame, 
    log: Log
) -> pd.DataFrame:
    """Extract proxy variants from VCF that are not in common_sumstats.
    
Parameters
----------
ref_genotype : dict
    VCF genotype data loaded from allel.read_vcf
vcf_proxies_df : pandas.DataFrame
    DataFrame with SNPID and RSQ columns for VCF variants
chrom : int
    Chromosome number
snpid : str
    Reference SNP ID
ld_threshold : float
    LD threshold
common_sumstats : pandas.DataFrame
    Summary statistics
log : Log
    Logging object
Returns
-------
pandas.DataFrame
    DataFrame with proxy variants from VCF not in sumstats
"""
    if ref_genotype is None or len(vcf_proxies_df) == 0:
        return pd.DataFrame()
    
    # Filter to variants not in common_sumstats and above threshold
    vcf_proxies_df = vcf_proxies_df.loc[
        (vcf_proxies_df["RSQ"] > ld_threshold) & 
        (~vcf_proxies_df["SNPID"].isin(common_sumstats["SNPID"].values)), :
    ]
    
    if len(vcf_proxies_df) == 0:
        return pd.DataFrame()
    
    # Create mapping from SNPID to index for efficient lookup
    vcf_id_to_idx = {ref_genotype["variants/ID"][i]: i 
                     for i in range(len(ref_genotype["variants/ID"]))}
    
    # Extract variant information from VCF
    vcf_variants = []
    for vcf_snpid in vcf_proxies_df["SNPID"].values:
        if vcf_snpid in vcf_id_to_idx:
            vcf_idx = vcf_id_to_idx[vcf_snpid]
            rsq_value = vcf_proxies_df.loc[vcf_proxies_df["SNPID"] == vcf_snpid, "RSQ"].values[0]
            
            # Extract ALT allele (first ALT if available, otherwise use REF)
            alt_alleles = ref_genotype["variants/ALT"][vcf_idx]
            ea = alt_alleles[0] if len(alt_alleles) > 0 else ref_genotype["variants/REF"][vcf_idx]
            
            vcf_variants.append({
                "SNPID": ref_genotype["variants/ID"][vcf_idx],
                "CHR": chrom,
                "POS": ref_genotype["variants/POS"][vcf_idx],
                "EA": ea,
                "NEA": ref_genotype["variants/REF"][vcf_idx],
                "RSQ": rsq_value,
                "LD_REF_VARIANT": snpid
            })
    
    if len(vcf_variants) > 0:
        result = pd.DataFrame(vcf_variants)
        log.write("  -Found {} proxy variants from VCF not in sumstats (RSQ > {})".format(
            len(result), ld_threshold))
        return result
    
    return pd.DataFrame()


def _extract_ld_proxy(
    sumstats: pd.DataFrame,
    *,
    snplist: List[str],
    vcf_path: str,
    vcf_chr_dict: Optional[Dict[str, str]] = None,
    tabix: Optional[str] = None,
    log: Log,
    window_kb: int = 500,
    ld_threshold: float = 0.8,
    include_all: bool = False
) -> pd.DataFrame:
    """Find LD proxies within the sumstats for SNPs in the list using a VCF reference.

Parameters
----------
sumstats : pandas.DataFrame
    Summary statistics with SNPID, CHR, POS, EA and NEA.
snplist : list of str
    SNPIDs to find proxies for.
vcf_path : str
    Reference genotype VCF (bgzipped and indexed).
vcf_chr_dict : dict, optional
    Map from chromosome numbers to VCF chromosome names; detected when omitted.
tabix : str, optional
    tabix executable; found on PATH when omitted.
log : Log
    Logger.
window_kb : int
    Half-width ``w`` (kb): the inclusive ``[POS - w, POS + w]``, clipped at 1.
ld_threshold : float
    Minimum r2 for a proxy.
include_all : bool
    Also return VCF variants in LD that are not in ``sumstats``.

Returns
-------
pandas.DataFrame
    Proxies (with RSQ and LD_REF_VARIANT) sorted by RSQ, descending.
"""
    from gwaslab_agent.io.formats.vcf import read_vcf_arrays as read_vcf
    common_sumstats = sumstats
    # Initialize VCF setup
    log.write(" -Loading reference genotype...")
    log.write(" -reference vcf path : "+ vcf_path)
    if tabix is None:
        tabix = which("tabix")
    vcf_chr_dict = auto_check_vcf_chr_dict(vcf_path=vcf_path, vcf_chr_dict=vcf_chr_dict, log=log)
    
    # Filter input SNPs
    in_sumstats = common_sumstats.loc[common_sumstats["SNPID"].isin(snplist), :]
    
    if len(in_sumstats) == 0:
        log.write(" -No available variants for LD proxy checking...Skipping... ")
        return pd.DataFrame()
    
    log.write(" -{} available variants for LD proxy checking... ".format(len(in_sumstats)))
    
    # Pre-compute common_sumstats SNPID set for faster lookups
    common_snpid_set = set(common_sumstats["SNPID"].values)
    all_ld_proxies = []

    # Process each SNP
    for index, row in in_sumstats.iterrows():
        snpid = row["SNPID"]
        chrom = int(row["CHR"])
        pos = int(row["POS"])
        start = max(1, pos - window_kb * 1000)
        end = pos + window_kb * 1000
        
        region = (chrom, start, end)
        
        # Extract flanking variants from sumstats
        flanking_sumstats = common_sumstats.query(
            'CHR == @chrom and @start <= POS <= @end', engine='python'
        )
        
        log.write(" -Extract {} variants in flanking region of {} for checking: {}:{}-{}".format(
            len(flanking_sumstats), snpid, chrom, start, end))

        if len(flanking_sumstats) == 0:
            log.write("  -No available variants in the region...Skipping!")
            continue

        # Calculate LD for variants in sumstats
        flanking_sumstats = _get_rsq(
            row=row[["POS", "NEA", "EA"]],
            sumstats=flanking_sumstats, 
            row_pos=pos, 
            vcf_path=vcf_path, 
            region=region,
            log=log, 
            vcf_chr_dict=vcf_chr_dict, 
            tabix=tabix
        )
        
        if flanking_sumstats is None:
            log.write("  -{} is not found in the vcf...Skipping!".format(snpid))
            continue
        
        # Filter by LD threshold
        flanking_sumstats = flanking_sumstats.loc[flanking_sumstats["RSQ"] > ld_threshold, :]
        log.write("  -Variants in LD with {} (RSQ > {}): {}".format(
            snpid, ld_threshold, len(flanking_sumstats)))
        
        # Process sumstats proxies
        if len(flanking_sumstats) > 0:
            flanking_sumstats["LD_REF_VARIANT"] = snpid
            
            # Log top proxy if found in common_sumstats
            for _, proxy_row in flanking_sumstats.iterrows():
                if proxy_row["SNPID"] in common_snpid_set:
                    log.write("  -Top Proxy for {} is found: {} (LD RSQ= {})".format(
                        snpid, proxy_row["SNPID"], proxy_row["RSQ"]))
                    break
            
            all_ld_proxies.append(flanking_sumstats)
        
        # Get variants from VCF that are not in sumstats if option is enabled
        if include_all:
            try:
                vcf_proxies_df = _get_rsq_single(
                    row=row[["POS", "NEA", "EA"]],
                    row_pos=pos, 
                    vcf_path=vcf_path, 
                    region=region,
                    log=log, 
                    vcf_chr_dict=vcf_chr_dict, 
                    tabix=tabix
                )
                
                if vcf_proxies_df is not None and len(vcf_proxies_df) > 0:
                    # Load VCF data once to extract variant information
                    ref_genotype = read_vcf(
                        vcf_path,
                        region=vcf_chr_dict[chrom] + ":" + str(start) + "-" + str(end),
                        tabix=tabix
                    )
                    
                    vcf_proxies = _extract_vcf_proxies_not_in_sumstats(
                        ref_genotype, vcf_proxies_df, chrom, snpid, ld_threshold,
                        common_sumstats, log
                    )
                    
                    if len(vcf_proxies) > 0:
                        all_ld_proxies.append(vcf_proxies)
                        
            except Exception as e:  # noqa: BLE001 — per-locus guard: the locus is skipped and logged
                log.write("  -Error calculating LD for VCF variants: {}".format(str(e)))
    
    # Combine all proxies
    if len(all_ld_proxies) == 0:
        log.write("No proxy variants were found at given LD rsq threshold.")
        return pd.DataFrame()
    
    ld_proxies = pd.concat(all_ld_proxies, ignore_index=True)
    
    # Drop REFINDEX column if it exists
    if "REFINDEX" in ld_proxies.columns:
        ld_proxies = ld_proxies.drop(columns=["REFINDEX"])
    
    return ld_proxies.sort_values(by="RSQ", ascending=False)

        


def _proxy_reference(vcf_path, region, vcf_chr_dict, tabix):
    from gwaslab_agent.io.formats.vcf import read_vcf_arrays

    chrom, start, end = region
    return read_vcf_arrays(vcf_path, region=f"{vcf_chr_dict[chrom]}:{start}-{end}", tabix=tabix)


def _get_rsq(
    row: pd.Series,
    sumstats: pd.DataFrame,
    row_pos: int,
    vcf_path: str,
    region: Tuple[int, int, int],
    log: Log,
    vcf_chr_dict: Dict[str, str],
    tabix: Optional[str],
) -> Optional[pd.DataFrame]:
    reference = _proxy_reference(vcf_path, region, vcf_chr_dict, tabix)
    lookup = _vcf_allele_index(reference)
    lead = lookup.get((row_pos, row.iloc[1], row.iloc[2]))
    if lead is None:
        log.write("  -Lead SNP not found with matching alleles in the reference VCF")
        return None
    result, matched, matches = _matched_vcf_rows(sumstats, lookup)
    result["RSQ"] = np.nan
    if matches:
        dosages = _vcf_ld_dosage(reference, [lead, *matches])
        result.loc[matched, "RSQ"] = _dosage_r2(dosages[:1], dosages[1:])[0]
    return result


def _get_rsq_single(
    row: pd.Series,
    row_pos: int,
    vcf_path: str,
    region: Tuple[int, int, int],
    log: Log,
    vcf_chr_dict: Dict[str, str],
    tabix: Optional[str],
) -> Optional[pd.DataFrame]:
    reference = _proxy_reference(vcf_path, region, vcf_chr_dict, tabix)
    lookup = _vcf_allele_index(reference)
    lead = lookup.get((row_pos, row.iloc[1], row.iloc[2]))
    if lead is None:
        log.write("  -Lead SNP not found with matching alleles in the reference VCF")
        return None
    ids = reference["variants/ID"]
    # The VCF-only output reports the first ALT and excludes the lead record.
    indices = [i for i, alt in enumerate(reference["variants/ALT"]) if i != lead[0]
               and np.atleast_1d(alt)[0] not in ("", ".")]
    dosages = _vcf_ld_dosage(reference, [lead, *((i, 1) for i in indices)])
    result = pd.DataFrame({"SNPID": ids[indices], "RSQ": _dosage_r2(dosages[:1], dosages[1:])[0]})
    return result.sort_values(by="RSQ", ascending=False)
