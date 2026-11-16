from typing import Optional, List, Dict, Any, Union, Tuple
import numpy as np
import pandas as pd
import subprocess
import os
import gc
from gwaslab.common.log import Log
from gwaslab.common.tools import _checking_plink_version
from gwaslab.harmonize.casting import _merge_mold_with_sumstats_by_chrpos
from gwaslab.schema.dtypes import categorical_safe_str
from gwaslab.ops.signals import get_lead
from gwaslab.io.formats.plink import _process_plink_input_files
from gwaslab.io.formats.compress import PANDAS_GZIP_COMPRESSION
from gwaslab.ops.filter import filter_variants
from gwaslab.analysis.ld_matrix import _extract_variants_in_locus
from gwaslab.analysis.ld_matrix import _export_snplist_and_locus_sumstats
from gwaslab.analysis.ld_matrix import _extract_variants_in_locus
from gwaslab.ops.ld import _load_ld_matrix, _load_ld_map
from gwaslab.qc.decorators import with_logging
@with_logging(
        start_to_msg="calculate LD matrix",
        finished_msg="calculating LD matrix",
        start_cols=["SNPID","CHR","POS","EA","NEA"],
        start_function="calculate_ld_matrix"
)
def _to_finemapping_using_ld(
    sumstats: pd.DataFrame,
    *,
    study: Optional[str] = None,
    ld_map_path: Optional[str] = None,
    ld_path: Optional[str] = None,
    ld_fmt: str = "npz",
    ld_if_square: bool = False,
    ld_if_add_T: bool = False,
    ld_map_rename_dic: Optional[Union[Dict[str, str], List[str]]] = None,
    ld_map_kwargs: Optional[Dict[str, Any]] = None,
    loci: Optional[List[str]] = None,
    out: str = "./",
    window_kb: int = 1000,
    sig_level: float = 5e-8,
    lead_window_kb: int = 1000,
    exclude_hla: bool = False,
    log: Log,
    suffixes: Optional[List[str]] = None,
    verbose: bool = True,
) -> Tuple[Optional[str], pd.DataFrame, str]:
    """Extract per-locus LD matrices from a precomputed LD matrix and write the fine-mapping inputs.

Parameters
----------
sumstats : pandas.DataFrame
    Summary statistics with SNPID, CHR, POS, EA, NEA and P (``P`` + ``suffixes[0]``).
study : str, optional
    Study name used in output file names.
ld_map_path : str, optional
    Variant map of the LD matrix.
ld_path : str, optional
    LD matrix file.
ld_fmt : str
    Format of ``ld_path`` (``npz`` or text).
ld_if_square : bool
    The stored matrix is square (not triangular).
ld_if_add_T : bool
    Add the transpose to fill a triangular matrix.
ld_map_rename_dic : dict or list, optional
    Column renaming for the LD map.
ld_map_kwargs : dict, optional
    Extra arguments for reading the LD map.
loci : list of str, optional
    SNPIDs of the lead variants; extracted with ``sig_level``/``lead_window_kb`` when omitted.
out : str
    Output directory.
window_kb : int
    Half-width of each locus (kb).
sig_level : float
    Significance level for automatic lead extraction.
lead_window_kb : int
    Window for automatic lead extraction (kb).
exclude_hla : bool
    Skip leads in the HLA region.
log : Log
    Logger.
suffixes : list of str, optional
    Column suffixes of merged studies (``[""]`` for one study).
verbose : bool
    Write progress to the log.

Returns
-------
tuple
    (file list path or None, file list DataFrame, empty log text).
"""
    if suffixes is None:
        suffixes=[""]
    if ld_map_kwargs is None:
        ld_map_kwargs={}
    
    if loci is None:
        log.write(" -Loci were not provided. All significant loci will be automatically extracted...",verbose=verbose)
        sig_df = get_lead(sumstats, p_col="P"+suffixes[0], mlog10p_col="MLOG10P"+suffixes[0],
                          window_kb=lead_window_kb, sig_level=sig_level, log=log, verbose=verbose)
    else:
        sig_df = sumstats.loc[sumstats["SNPID"].isin(loci),:]
    log.write(" -Number of loci: {}...".format(len(sig_df)),verbose=verbose)
    # Drop duplicate!!!!
    log.write(" -Dropping duplicated SNPIDs...",verbose=verbose)
    sumstats = sumstats.drop_duplicates(subset=["SNPID"])

    # init Filelist DataFrame
    output_file_list = pd.DataFrame(columns=["SNPID","SNPID_LIST","LD_R_MATRIX","LOCUS_SUMSTATS"])
    
    plink_log=""

    if exclude_hla==True:
        sig_df = filter_variants(sig_df, kind="hla", keep=False, log=log, verbose=verbose)
    
    sig_df = sig_df.reset_index()
    
    ## for each lead variant 
    for index, row in sig_df.iterrows():
        # extract snplist in each locus
        gc.collect()
        log.write(" -Locus #{}---------------------------------------------------------------".format(index+1))
        log.write(" -Processing locus with lead variant {} at CHR {} POS {} ...".format(row["SNPID"],row["CHR"],row["POS"]))
        locus_sumstats = _extract_variants_in_locus(sumstats, window_kb, locus = (row["CHR"],row["POS"]))
        
        ld_map = _load_ld_map(ld_map_path, ld_map_rename_dic = ld_map_rename_dic, **ld_map_kwargs )

        ## check available snps with reference file
        matched_sumstats = _merge_ld_map_with_sumstats(row=row, 
                                                    locus_sumstats=locus_sumstats, 
                                                    ld_map=ld_map,
                                                    log=log,suffixes=suffixes)
        if len(matched_sumstats)==0:
            log.write(" -No matching LD information... Skipping...")
            continue
        
        #########################################################################################################
        # create matched snp list
        matched_snp_list_path, matched_sumstats_path=_export_snplist_and_locus_sumstats(matched_sumstats=matched_sumstats, 
                                                                                       out=out, 
                                                                                       study=study, 
                                                                                       row=row, 
                                                                                       windowsizekb=window_kb,
                                                                                       log=log,
                                                                                       suffixes=suffixes)
        #########################################################################################################

        ## Calculate ld matrix using PLINK
        r_matrix = _load_ld_matrix(ld_path, fmt=ld_fmt, if_square=ld_if_square, if_add_T=ld_if_add_T, log=log, verbose=verbose)
        
        matched_ld_matrix_path = _extract_variants(matched_sumstats, r_matrix, out, study, row, window_kb, log=log, verbose=verbose)

        # print file list
        row_dict={}
        row_dict["SNPID"]=row["SNPID"]
        row_dict["SNPID_LIST"] = matched_snp_list_path
        row_dict["LD_R_MATRIX"] = matched_ld_matrix_path
        row_dict["LOCUS_SUMSTATS"] = matched_sumstats_path
        file_row = pd.Series(row_dict).to_frame().T
        output_file_list = pd.concat([output_file_list, file_row],ignore_index=True)
    
    if len(output_file_list)>0:
        output_file_list["STUDY"] = study
        nloci = len(output_file_list)
        output_file_list_path =  "{}/{}_{}loci_{}kb.filelist".format(out.rstrip("/"), study,nloci, window_kb)
        output_file_list.to_csv(output_file_list_path,index=None,sep="\t")
        log.write(" -File list is saved to: {}".format(output_file_list_path),verbose=verbose)
        log.write(" -Finished LD matrix calculation.",verbose=verbose)
    else:
        output_file_list_path=None
        log.write(" -No avaialable lead variants.",verbose=verbose)
        log.write(" -Stopped LD matrix calculation.",verbose=verbose)
    return output_file_list_path, output_file_list, plink_log




####################################################################################################
































####################################################################################################

def _extract_variants(
    merged_sumstats: pd.DataFrame,
    r_matrix: np.ndarray,
    out: str,
    study: str,
    row: pd.Series,
    windowsizekb: int,
    log: Log,
    verbose: bool
) -> str:
    
    avaiable_index = merged_sumstats["_INDEX_BIM"].values 

    flipped = merged_sumstats["_FLIPPED"].values 

    reduced_r_matrix = r_matrix[np.ix_(avaiable_index, avaiable_index)]
    
    log.write(" -Flipping LD matrix for {} variants...".format(sum(flipped)),verbose=verbose)
    reduced_r_matrix[flipped,:] = -1 * reduced_r_matrix[flipped,:]
    reduced_r_matrix[:,flipped] = -1 * reduced_r_matrix[:,flipped]

    snplist_path =   "{}/{}_{}_{}.snplist.raw".format(out.rstrip("/"),study,row["SNPID"],windowsizekb)
    output_prefix =  "{}/{}_{}_{}".format(out.rstrip("/"),study,row["SNPID"],windowsizekb)
    output_path = "{}.ld.gz".format(output_prefix)
    
    pd.DataFrame(reduced_r_matrix).to_csv(
        output_path,
        sep="\t",
        index=None,
        header=None,
        compression=PANDAS_GZIP_COMPRESSION,
    )
    #reduced_r_matrix.to_csv("{}.ld.gz".format(output_prefix),se="\t")
    return output_path

def _merge_ld_map_with_sumstats(
    row: pd.Series,
    locus_sumstats: pd.DataFrame,
    ld_map: pd.DataFrame,
    log: Optional[Log] = None,
    suffixes: Optional[List[str]] = None
) -> pd.DataFrame:
    '''align sumstats with bim
'''
    log = Log() if log is None else log

    index1= "_INDEX_SUMSTATS"
    index2= "_INDEX_BIM"
    locus_sumstats[index1] = locus_sumstats.index
    ld_map[index2] =  ld_map.index
    locus_sumstats["_FLIPPED"] = False
    
    if suffixes is None:
            suffixes=[""]
    
    log.write("   -Variants in locus ({}): {}".format(row["SNPID"],len(locus_sumstats)))
    # convert category to string
    locus_sumstats["EA"] = categorical_safe_str(locus_sumstats["EA"])
    locus_sumstats["NEA"] = categorical_safe_str(locus_sumstats["NEA"])
    
    # matching by SNPID
    # preserve bim keys (use intersection of keys from both frames, similar to a SQL inner join; preserve the order of the left keys.)
    combined_df = pd.merge(ld_map, locus_sumstats, on=["CHR","POS"],how="inner")
    # match allele
    perfect_match =  ((combined_df["EA"] == combined_df["EA_bim"]) & (combined_df["NEA"] == combined_df["NEA_bim"]) ) 
    log.write("   -Variants with perfect matched alleles:{}".format(sum(perfect_match)))

    # fliipped allele
    #ea_mis_match = combined_df["EA"] != combined_df["EA_bim"]
    flipped_match = ((combined_df["EA"] == combined_df["NEA_bim"])& (combined_df["NEA"] == combined_df["EA_bim"]))
    log.write("   -Variants with flipped alleles:{}".format(sum(flipped_match)))
    
    allele_match = perfect_match | flipped_match
    log.write("   -Total Variants matched:{}".format(sum(allele_match)))

    if row["SNPID"] not in combined_df.loc[allele_match,"SNPID"].values:
        log.warning("Lead variant was not available in reference!")
    
    # adjust statistics
    output_columns=["SNPID","CHR","POS","EA","NEA","_INDEX_BIM","_FLIPPED"]
    for suffix in suffixes:
        if ("BETA"+suffix in locus_sumstats.columns) and ("SE"+suffix in locus_sumstats.columns):
            #log.write("   -Flipping BETA{} for variants with flipped alleles...".format(suffix))
            #combined_df.loc[flipped_match,"BETA"+suffix] = - combined_df.loc[flipped_match,"BETA"+suffix]
            output_columns.append("BETA"+suffix)
            output_columns.append("SE"+suffix)
        if "Z" in locus_sumstats.columns:
            #log.write("   -Flipping Z{} for variants with flipped alleles...".format(suffix))
            #combined_df.loc[flipped_match,"Z"+suffix] = - combined_df.loc[flipped_match,"Z"+suffix]
            output_columns.append("Z"+suffix)
        if "EAF" in locus_sumstats.columns:
            #log.write("   -Flipping EAF{} for variants with flipped alleles...".format(suffix))
            #combined_df.loc[flipped_match,"EAF"+suffix] = 1 - combined_df.loc[flipped_match,"EAF"+suffix]
            output_columns.append("EAF"+suffix)
        if "N" in locus_sumstats.columns:
            output_columns.append("N"+suffix)
    combined_df.loc[flipped_match,"_FLIPPED"] = True
    return combined_df.loc[allele_match,output_columns]


############################################################################################################################################################################################################################################################
