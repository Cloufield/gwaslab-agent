"""LD for regional plots: r² from a VCF panel or from a precomputed LD matrix, joined to sumstats."""
from typing import TYPE_CHECKING, Optional, List, Dict, Any, Union, Tuple
from shutil import which
import copy
import re
import numpy as np
import pandas as pd
import scipy.sparse as sparse
from allel import GenotypeArray
from allel import read_vcf
from allel import rogers_huff_r_between
from gwaslab.common.log import Log
from gwaslab.schema.dtypes import categorical_safe_str
from gwaslab.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab.io.formats.compress import PANDAS_GZIP_COMPRESSION
from gwaslab.ops.filter import _filter_region

if TYPE_CHECKING:
    from gwaslab.sumstats.sumstats import Sumstats

def _get_lead_id(sumstats=None, region_ref=None, log=None, verbose=True):
    """Retrieve the lead variant index from sumstats based on rsID/SNPID/CHR:POS:NEA:EA in region_ref.

Returns
-------
lead_id : int or None
    Index of the lead variant if found, otherwise None.
"""
    region_ref_to_check = copy.copy(region_ref)
    # region_ref_single (not none) -> specified variant ID
    # convert region_ref_single -> lead_id(index)
    
    #
    try: 
        if len(region_ref_to_check)>0 and type(region_ref_to_check) is not str:
            region_ref_to_check = region_ref_to_check[0]
    except:
        pass
    
    # index of lead variant
    lead_id=None
    
    # match by rsID 
    if "rsID" in sumstats.columns:
        lead_id = sumstats.index[sumstats["rsID"] == region_ref_to_check].to_list()
    # match by SNPID
    if lead_id is None and "SNPID" in sumstats.columns:
        lead_id = sumstats.index[sumstats["SNPID"] == region_ref_to_check].to_list()

    # if duplicated, select the first one
    if type(lead_id) is list:
        if len(lead_id)>0:
            lead_id = int(lead_id[0])


    if region_ref_to_check is not None:
        if type(lead_id) is list:
            if len(lead_id)==0 :
                #try:
                # if region_ref_to_check is in CHR:POS:NEA:EA format
                matched_snpid = re.match("(chr)?[0-9]+:[0-9]+:[ATCG]+:[ATCG]+", region_ref_to_check,  re.IGNORECASE)    
                if matched_snpid is None:
                    # if not, pass
                    pass
                else:
                    # if region_ref_to_check is in CHR:POS:NEA:EA format, match by CHR:POS:NEA:EA
                    lead_snpid = matched_snpid.group(0).split(":")
                    if len(lead_snpid)==4:
                        lead_chr= int(lead_snpid[0])
                        lead_pos= int(lead_snpid[1])
                        lead_ea= lead_snpid[2]
                        lead_nea= lead_snpid[3]
                        chrpos_match = (sumstats["CHR"] == lead_chr) & (sumstats["POS"] == lead_pos)
                        eanea_match = ((sumstats["EA"] == lead_ea) & (sumstats["NEA"] == lead_nea)) | ((sumstats["EA"] == lead_nea) & (sumstats["NEA"] == lead_ea)) 
                        if "rsID" in sumstats.columns:
                            lead_id = sumstats.index[chrpos_match&eanea_match].to_list()
                        if "SNPID" in sumstats.columns:
                            lead_id = sumstats.index[chrpos_match&eanea_match].to_list()     
                if type(lead_id) is list:
                    if len(lead_id)>0:
                        lead_id = int(lead_id[0])   
                        log.warning("Trying matching variant {} using CHR:POS:EA:NEA to {}... ".format(region_ref_to_check,lead_id))

        if type(lead_id) is list:
            if len(lead_id)==0 :
                log.warning("Extracting variant: {} not found in sumstats.. Skipping..".format(region_ref_to_check))
                #lead_id = sumstats["scaled_P"].idxmax()
                lead_id = None
                return lead_id
        else:
            log.write(" -Reference variant ID: {} with Index {}".format(region_ref_to_check, lead_id), verbose=verbose)

    if lead_id is None:
        log.write(" -Extracting lead variant...", verbose=verbose)
        lead_id = sumstats["scaled_P"].idxmax()

    return lead_id

def process_vcf(sumstats, 
                vcf_path, 
                region,
                region_ref, 
                #region_ref_second, 
                log, 
                verbose, 
                pos ,
                nea,
                ea, 
                region_ld_threshold, 
                vcf_chr_dict,
                tabix):
    log.write("Start to load reference genotype...", verbose=verbose)
    log.write(" -reference vcf path : "+ vcf_path, verbose=verbose)

    # load genotype data of the targeted region
    ref_genotype = read_vcf(vcf_path,region=vcf_chr_dict[region[0]]+":"+str(region[1])+"-"+str(region[2]),tabix=tabix)
    if ref_genotype is None:
        log.warning("No data was retrieved. Skipping ...")
        ref_genotype=dict()
        ref_genotype["variants/POS"]=np.array([],dtype="int64")
    log.write(" -Retrieving index...", verbose=verbose)
    log.write(" -Ref variants in the region: {}".format(len(ref_genotype["variants/POS"])), verbose=verbose)
    # match sumstats pos and ref pos: 
    # get ref index for its first appearance of sumstats pos
     #######################################################################################
    def match_varaint(x):
        # x: "POS,NEA,EA"
        if np.any(ref_genotype["variants/POS"] == x.iloc[0]):
            # position match
            if len(np.where(ref_genotype["variants/POS"] == x.iloc[0] )[0])>1:  
            # multiple position matches
                for j in np.where(ref_genotype["variants/POS"] == x.iloc[0])[0]:
                # for each possible match, compare ref and alt
                    if x.iloc[1] == ref_genotype["variants/REF"][j]:
                        if x.iloc[2] in ref_genotype["variants/ALT"][j]:
                            return j
                    elif x.iloc[1] in ref_genotype["variants/ALT"][j]:
                        if x.iloc[2] == ref_genotype["variants/REF"][j]:
                            return j    
                return None
            else: 
                # single match
                return np.where(ref_genotype["variants/POS"] == x.iloc[0] )[0][0] 
        else:
            # no position match
            return None
    log.write(" -Matching variants using POS, NEA, EA ...", verbose=verbose)
    #############################################################################################
    sumstats["REFINDEX"] = sumstats[[pos,nea,ea]].apply(lambda x: match_varaint(x),axis=1)
    #############################################################################################

    #for loop to add LD information
    #############################################################################################
    for ref_n, region_ref_single in enumerate(region_ref):

        rsq = "RSQ_{}".format(ref_n)
        ld_single = "LD_{}".format(ref_n)
        lead = "LEAD_{}".format(ref_n)
        sumstats[lead]= 0

        # get lead variant id and pos
        if region_ref_single is None:
            # if not specified, use lead variant
            lead_id = sumstats["scaled_P"].idxmax()
        else:
            # figure out lead variant
            lead_id = _get_lead_id(sumstats, region_ref_single, log, verbose)
        
        lead_series = None
        if lead_id is None:
            
            matched_snpid = re.match("(chr)?[0-9]+:[0-9]+:[ATCG]+:[ATCG]+",region_ref_single,  re.IGNORECASE)
            
            if matched_snpid is None:
                sumstats[rsq] = None
                sumstats[rsq] = sumstats[rsq].astype("float")
                sumstats[ld_single] = 0    
                continue    
            else:
                
                lead_snpid = matched_snpid.group(0).split(":")[1:]
                lead_pos = int(lead_snpid[0])
                lead_snpid[0]= int(lead_snpid[0])
                lead_series = pd.Series(lead_snpid)
        else:
            lead_pos = sumstats.loc[lead_id,pos]

        
        # if lead pos is available: 
        if lead_pos in ref_genotype["variants/POS"]:
            
            # get ref index for lead snp
            if lead_series is None:
                lead_snp_ref_index = match_varaint(sumstats.loc[lead_id,[pos,nea,ea]])
                #lead_snp_ref_index = np.where(ref_genotype["variants/POS"] == lead_pos)[0][0]
            else:
                log.warning("Computing LD: {} not found in sumstats but found in reference...Still Computing...".format(region_ref_single))
                lead_snp_ref_index = match_varaint(lead_series)

            # non-na other snp index
            other_snps_ref_index = sumstats["REFINDEX"].dropna().astype("int").values
            # get genotype 
            
            lead_snp_genotype = GenotypeArray([ref_genotype["calldata/GT"][lead_snp_ref_index]]).to_n_alt()
            try:
                if len(set(lead_snp_genotype[0]))==1:
                    log.warning("The variant is mono-allelic in reference VCF. LD can not be calculated.")
            except:
                pass
            other_snp_genotype = GenotypeArray(ref_genotype["calldata/GT"][other_snps_ref_index]).to_n_alt()
            
            log.write(" -Calculating Rsq...", verbose=verbose)
            
            if len(other_snp_genotype)>1:
                valid_r2= np.power(rogers_huff_r_between(lead_snp_genotype,other_snp_genotype)[0],2)
            else:
                valid_r2= np.power(rogers_huff_r_between(lead_snp_genotype,other_snp_genotype),2)
            sumstats.loc[~sumstats["REFINDEX"].isna(),rsq] = valid_r2
        else:
            log.write(" -Lead SNP not found in reference...", verbose=verbose)
            sumstats[rsq]=None
            
            # 
            try:
                sumstats.loc[lead_id,rsq]=1
            except KeyError:
                pass
        
        sumstats[rsq] = sumstats[rsq].astype("float")
        sumstats[ld_single] = 0
        
        for index,ld_threshold in enumerate(region_ld_threshold):
            # No data,LD = 0
            # 0, 0.2  LD = 1
            # 1, 0.4  LD = 2
            # 2, 0.6  LD = 3
            # 3, 0.8  LD = 4
            # 4, 1.0  LD = 5
            # lead    LD = 6

            if index==0:
                to_change_color = sumstats[rsq]>-1
                sumstats.loc[to_change_color,ld_single] = 1
            to_change_color = sumstats[rsq]>ld_threshold
            sumstats.loc[to_change_color,ld_single] = index+2
        
        if lead_series is None:
            sumstats.loc[lead_id,ld_single] = len(region_ld_threshold)+2
            sumstats.loc[lead_id,lead] = 1

    ####################################################################################################    
    final_shape_col = "SHAPE"
    final_ld_col = "LD"
    final_rsq_col = "RSQ"

    sumstats[final_ld_col]  = 0
    sumstats[final_shape_col] = 1
    sumstats[final_rsq_col] = 0.0

    if len(region_ref)==1:
        if lead_id is not None:
            sumstats.loc[lead_id, final_shape_col] +=1 

    # Update SHAPE for variants with LD
    for i in range(len(region_ref)):
        ld_single = "LD_{}".format(i)
        current_rsq = "RSQ_{}".format(i)
        a_ngt_b = sumstats[final_rsq_col] < sumstats[current_rsq]
        #set levels with interval=100
        sumstats.loc[a_ngt_b, final_ld_col] = 100 * (i+1) + sumstats.loc[a_ngt_b, ld_single]
        sumstats.loc[a_ngt_b, final_rsq_col] = sumstats.loc[a_ngt_b, current_rsq]
        sumstats.loc[a_ngt_b, final_shape_col] = i + 1
    
    sumstats = sumstats.dropna(subset=[pos,nea,ea])

    # Set SHAPE=0 for variants with missing LD (no valid RSQ data)
    missing_ld_mask = (sumstats[final_rsq_col] == 0.0) & (sumstats[final_shape_col] == 1)
    sumstats.loc[missing_ld_mask, final_shape_col] = 0
    ####################################################################################################
    log.write("Finished loading reference genotype successfully!", verbose=verbose)
    return sumstats

# -############################################################################################################################################################################

def prepare_vcf_context(vcf_path, vcf_chr_dict=None, log=Log(), verbose=True):
    from shutil import which
    from gwaslab.io.formats.vcf import auto_check_vcf_chr_dict
    tabix = which("tabix")
    log.write(" -tabix will be used: {}".format(tabix), verbose=verbose)
    vcf_chr_dict = auto_check_vcf_chr_dict(vcf_path, vcf_chr_dict, verbose, log)
    return vcf_chr_dict, tabix

def process_ld(
    sumstats: pd.DataFrame,
    ld_path: str,
    ld_map_path: str,
    region: Tuple[int, int, int],
    region_ref: List[Optional[str]],
    log: Log,
    verbose: bool,
    pos: str,
    nea: str,
    ea: str,
    region_ld_threshold: float,
    ld_fmt: str = "npz",
    ld_if_square: bool = False,
    ld_if_add_T: bool = False,
    ld_map_rename_dic: Optional[Union[Dict[str, str], List[str]]] = None,
    ld_map_kwargs: Optional[Dict[str, Any]] = None
) -> pd.DataFrame:
    log.write("Start to load reference genotype...", verbose=verbose)
    log.write(" -reference ld matrix path : "+ ld_path, verbose=verbose)

    # load genotype data of the targeted region


    log.write(" -Retrieving index...", verbose=verbose)
    
    # match sumstats pos and ref pos: 
    # get ref index for its first appearance of sumstats pos
     #######################################################################################
    if ld_map_kwargs is None:
        ld_map_kwargs={}

    ld_map = _load_ld_map(ld_map_path, 
                          ld_map_rename_dic = ld_map_rename_dic, 
                          **ld_map_kwargs )
    
    log.write(" -Ref variants: {}".format( len(ld_map) ), verbose=verbose)

    ## check available snps with reference file
    sumstats = _merge_ld_map_with_sumstats_for_regional(
                                           locus_sumstats=sumstats, 
                                           ld_map=ld_map,
                                           log=log,
                                           suffixes=None,verbose=verbose)
    sumstats["REFINDEX"] = sumstats["_INDEX_BIM"]

    #############################################################################################
    
    r_matrix = _load_ld_matrix(ld_path, 
                               fmt=ld_fmt, 
                               if_square=ld_if_square, 
                               if_add_T=ld_if_add_T, 
                               log=log, 
                               verbose=verbose)

    #for loop to add LD information
    #############################################################################################
    for ref_n, region_ref_single in enumerate(region_ref):

        rsq = "RSQ_{}".format(ref_n)
        ld_single = "LD_{}".format(ref_n)
        lead = "LEAD_{}".format(ref_n)
        sumstats[lead]= 0

        # get lead variant id and pos
        if region_ref_single is None:
            # if not specified, use lead variant
            lead_id = sumstats["scaled_P"].idxmax()
        else:
            # figure out lead variant
            lead_id = _get_lead_id(sumstats, region_ref_single, log, verbose)
        
        lead_series = None
        if lead_id is None:
            
            matched_snpid = re.match("(chr)?[0-9]+:[0-9]+:[ATCG]+:[ATCG]+",region_ref_single,  re.IGNORECASE)
            
            if matched_snpid is None:
                sumstats[rsq] = None
                sumstats[rsq] = sumstats[rsq].astype("float")
                sumstats[ld_single] = 0    
                continue    
            else:
                
                lead_snpid = matched_snpid.group(0).split(":")[1:]
                lead_snpid[0]= int(lead_snpid[0])
                lead_series = pd.Series(lead_snpid)

        # if lead pos is available (and lead SNP is in reference; REFINDEX can be NaN if not matched):
        lead_snp_ref_index = sumstats.loc[lead_id, "REFINDEX"] if lead_id is not None else np.nan
        if pd.notna(lead_snp_ref_index):
            is_matched = ~sumstats["REFINDEX"].isna()

            ref_index = sumstats.loc[is_matched,"REFINDEX"].astype("Int64")
            
            sumstats.loc[is_matched, rsq] = r_matrix[int(lead_snp_ref_index), list(ref_index.values)]

        else:
            log.write(" -Lead SNP not found in reference...", verbose=verbose)
            sumstats[rsq]=None
            # 
            try:
                sumstats.loc[lead_id,rsq]=1
            except KeyError:
                pass
        
        sumstats[rsq] = sumstats[rsq].astype("float")
        sumstats[ld_single] = 0
        
        for index,ld_threshold in enumerate(region_ld_threshold):
            # No data,LD = 0
            # 0, 0.2  LD = 1
            # 1, 0.4  LD = 2
            # 2, 0.6  LD = 3
            # 3, 0.8  LD = 4
            # 4, 1.0  LD = 5
            # lead    LD = 6

            if index==0:
                to_change_color = sumstats[rsq]>-1
                sumstats.loc[to_change_color,ld_single] = 1
            to_change_color = sumstats[rsq]>ld_threshold
            sumstats.loc[to_change_color,ld_single] = index+2
        
        if lead_series is None:
            sumstats.loc[lead_id,ld_single] = len(region_ld_threshold)+2
            sumstats.loc[lead_id,lead] = 1

    ####################################################################################################    
    final_shape_col = "SHAPE"
    final_ld_col = "LD"
    final_rsq_col = "RSQ"

    sumstats[final_ld_col]  = 0
    sumstats[final_shape_col] = 1
    sumstats[final_rsq_col] = 0.0

    if len(region_ref)==1:
        if lead_id is not None:
            sumstats.loc[lead_id, final_shape_col] +=1 

    # Update SHAPE for variants with LD
    for i in range(len(region_ref)):
        ld_single = "LD_{}".format(i)
        current_rsq = "RSQ_{}".format(i)
        a_ngt_b = sumstats[final_rsq_col] < sumstats[current_rsq]
        #set levels with interval=100
        sumstats.loc[a_ngt_b, final_ld_col] = 100 * (i+1) + sumstats.loc[a_ngt_b, ld_single]
        sumstats.loc[a_ngt_b, final_rsq_col] = sumstats.loc[a_ngt_b, current_rsq]
        sumstats.loc[a_ngt_b, final_shape_col] = i + 1
    
    sumstats = sumstats.dropna(subset=[pos,nea,ea])

    # Set SHAPE=0 for variants with missing LD (no valid RSQ data)
    missing_ld_mask = (sumstats[final_rsq_col] == 0.0) & (sumstats[final_shape_col] == 1)
    sumstats.loc[missing_ld_mask, final_shape_col] = 0
    
    ####################################################################################################
    log.write("Finished loading reference genotype successfully!", verbose=verbose)
    return sumstats

def _load_ld_matrix(
    path: str,
    fmt: str = "npz",
    if_square: bool = False,
    if_add_T: bool = False,
    log: Log = Log(),
    verbose: bool = True
) -> np.ndarray:
    
    if fmt == "npz":
        log.write("   -Loading LD matrix from npz file...",verbose=verbose)
        r_matrix = sparse.load_npz(path).toarray()
    if fmt == "txt":
        log.write("   -Loading LD matrix from text file...",verbose=verbose)
        r_matrix = np.loadtxt(path, delimiter="\t")
        log.write("   -LD matrix shape : {}".format(r_matrix.shape), verbose=verbose)

    if if_add_T==True:
        log.write("   -Transforming LD matrix by adding its transpose...",verbose=verbose)
        r_matrix += r_matrix.T
    if if_square==True:
        log.write("   -Transforming LD matrix by squaring all elements...",verbose=verbose)
        r_matrix = np.power(r_matrix,2)
    return r_matrix

####################################################################################################
# LD Map Format Specification
####################################################################################################
r"""
LD Map Format in GWASLab
========================

The LD map is a variant annotation file that provides information about variants in the LD reference
matrix. It is used to match variants between summary statistics and the LD matrix by genomic position
and alleles.

Required Columns:
-----------------
The LD map must contain the following information (column names can be customized):

1. **SNPID** (default: "rsid"): Variant identifier (e.g., rsID or CHR:POS:REF:ALT format)
2. **CHR** (default: "chromosome"): Chromosome number (integer or string, e.g., 1, 2, "chr1", "chr2")
3. **POS** (default: "position"): Genomic position (integer, 1-based)
4. **EA** (default: "allele2"): Effect allele / Alternative allele (single nucleotide, e.g., "A", "T", "G", "C")
5. **NEA** (default: "allele1"): Non-effect allele / Reference allele (single nucleotide, e.g., "A", "T", "G", "C")

Note: The default mapping assumes "allele1" is the reference allele and "allele2" is the alternative allele.
This follows the convention where allele1 is typically the reference allele in PLINK BIM files.

File Format:
------------
- **Separator**: Default is whitespace (`\s+`), but can be customized via `ld_map_kwargs`
- **File type**: Text file (tab-delimited, space-delimited, or comma-delimited)
- **Header**: Can have header row (column names) or be headerless
- **Encoding**: UTF-8 or ASCII

Column Mapping:
---------------
After loading, columns are renamed to standard GWASLab internal names:
- SNPID → SNPID_bim
- CHR → CHR
- POS → POS
- EA → EA_bim
- NEA → NEA_bim

The "_bim" suffix indicates these are from the LD reference (similar to PLINK BIM file format).

Custom Column Names:
-------------------
You can specify custom column names in two ways:

1. **Dictionary mapping** (recommended):
   ```python
   ld_map_rename_dic = {
       "SNPID": "variant_id",
       "CHR": "chr",
       "POS": "pos",
       "EA": "alt_allele",
       "NEA": "ref_allele"
   }
   ```

2. **List of column names** (in order: SNPID, CHR, POS, NEA, EA):
   ```python
   ld_map_rename_dic = ["variant_id", "chr", "pos", "ref_allele", "alt_allele"]
   ```

Usage with LD Matrix:
---------------------
The LD map must correspond exactly to the LD matrix:
- Each row in the LD map corresponds to one row/column in the LD matrix
- The order of variants in the LD map must match the order in the LD matrix
- The `_INDEX_BIM` column (added automatically) stores the row index in the LD matrix (0-based)

Example LD Map File:
--------------------
```
rsid    chromosome    position    allele1    allele2
rs123   1            1000000      A          G
rs456   1            2000000      T          C
rs789   2            500000       G          A
```

Or without header (using custom column names):
```
rs123   1    1000000    A    G
rs456   1    2000000    T    C
rs789   2    500000     G    A
```

Matching with Summary Statistics:
---------------------------------
Variants are matched between the LD map and summary statistics by:
1. **CHR and POS**: Exact match on chromosome and position
2. **Alleles**: Either perfect match (EA==EA_bim & NEA==NEA_bim) or flipped match (EA==NEA_bim & NEA==EA_bim)
3. Flipped variants are marked with `_FLIPPED=True` and their LD values are negated

See Also:
---------
- `_load_ld_matrix`: Loads the corresponding LD matrix file
- `_merge_ld_map_with_sumstats`: Matches LD map with summary statistics
"""

def _load_ld_map(
    path: str,
    snpid: str = "rsid",
    chrom: str = "chromosome",
    pos: str = "position",
    ref: str = "allele1",
    alt: str = "allele2",
    ld_map_rename_dic: Optional[Union[Dict[str, str], List[str]]] = None,
    **ld_map_kwargs: Any
) -> pd.DataFrame:
    r"""Load LD map file (variant annotation file for LD matrix).
    
    The LD map provides variant information (CHR, POS, EA, NEA) that corresponds to the LD matrix.
    Each row in the LD map corresponds to one row/column in the LD matrix.
    
Parameters
----------
path : str
    Path to the LD map file (text file).
snpid : str, optional
    Column name for variant ID. Defaults to "rsid".
chrom : str, optional
    Column name for chromosome. Defaults to "chromosome".
pos : str, optional
    Column name for position. Defaults to "position".
ref : str, optional
    Column name for reference allele (NEA). Defaults to "allele1".
alt : str, optional
    Column name for alternative allele (EA). Defaults to "allele2".
ld_map_rename_dic : Optional[Union[Dict[str, str], List[str]]], optional
    Custom column name mapping. Can be:
    - Dict: {"SNPID": "col1", "CHR": "col2", "POS": "col3", "NEA": "col4", "EA": "col5"}
    - List: [SNPID_col, CHR_col, POS_col, NEA_col, EA_col] (in that order)
    Defaults to None (uses default column names).
    **ld_map_kwargs : Any
    Additional arguments passed to `pd.read_csv()` (e.g., `sep`, `header`, `usecols`).
    Default separator is whitespace (`\s+`).
Returns
-------
pd.DataFrame
    LD map DataFrame with columns: SNPID_bim, CHR, POS, EA_bim, NEA_bim.
    The `_INDEX_BIM` column is added automatically to store the row index in the LD matrix.
    
Notes
-----
    - The LD map must have the same number of rows as the LD matrix has rows/columns.
    - Variant order in the LD map must match the order in the LD matrix.
    - See module docstring above for detailed format specification.
"""
    
    if ld_map_rename_dic is not None:
        if type(ld_map_rename_dic) is dict:
            ld_map_rename_dic_to_use={ld_map_rename_dic["EA"]:'EA_bim', 
                                        ld_map_rename_dic["NEA"]:'NEA_bim', 
                                        ld_map_rename_dic["POS"]:'POS', 
                                        ld_map_rename_dic["CHR"]:'CHR',
                                        ld_map_rename_dic["SNPID"]:'SNPID_bim'
                                        }
            ld_map_kwargs["usecols"]=list(ld_map_rename_dic.values())
        else:
            ld_map_rename_dic_to_use={ld_map_rename_dic[4]:'EA_bim', 
                                        ld_map_rename_dic[3]:'NEA_bim', 
                                        ld_map_rename_dic[2]:'POS', 
                                        ld_map_rename_dic[1]:'CHR',
                                        ld_map_rename_dic[0]:'SNPID_bim'
                                        }
            ld_map_kwargs["usecols"]=ld_map_rename_dic
    else:
        ld_map_rename_dic_to_use={alt:'EA_bim', 
                                  ref:'NEA_bim', 
                                  pos:'POS', 
                                  chrom:'CHR',
                                  snpid:"SNPID_bim"
                                    }
        ld_map_kwargs["usecols"]=[chrom, pos, ref, alt, snpid]
    #rsid    chromosome      position        allele1 allele2
    if "sep" not in ld_map_kwargs:
        ld_map_kwargs["sep"] = r"\s+"
    
    ld_map = pd.read_csv(path,**ld_map_kwargs)
    ld_map = ld_map.rename(columns=ld_map_rename_dic_to_use, errors='ignore')
    # "SNPID",0:"CHR_bim",3:"POS_bim",4:"EA_bim",5:"NEA_bim"
    return ld_map

def _merge_ld_map_with_sumstats_for_regional(
    locus_sumstats: pd.DataFrame,
    ld_map: pd.DataFrame,
    log: Log = Log(),
    suffixes: Optional[List[str]] = None,
    verbose: bool = True
) -> pd.DataFrame:
    '''align sumstats with bim
'''

    index1= "_INDEX_SUMSTATS"
    index2= "_INDEX_BIM"
    locus_sumstats[index1] = locus_sumstats.index
    ld_map[index2] =  ld_map.index

    if suffixes is None:
            suffixes=[""]
    
    # convert category to string
    locus_sumstats["EA"] = categorical_safe_str(locus_sumstats["EA"])
    locus_sumstats["NEA"] = categorical_safe_str(locus_sumstats["NEA"])
    
    # matching by SNPID
    # preserve bim keys (use intersection of keys from both frames, similar to a SQL inner join; preserve the order of the left keys.)
    combined_df = pd.merge(locus_sumstats, ld_map, on=["CHR","POS"],how="left")
    combined_df[["EA_bim","NEA_bim"]] = combined_df[["EA_bim","NEA_bim"]].fillna("N")
    # match allele
    perfect_match =  ((combined_df["EA"] == combined_df["EA_bim"]) & (combined_df["NEA"] == combined_df["NEA_bim"]) ) 

    # fliipped allele
    #ea_mis_match = combined_df["EA"] != combined_df["EA_bim"]
    flipped_match = ((combined_df["EA"] == combined_df["NEA_bim"])& (combined_df["NEA"] == combined_df["EA_bim"]))
    
    not_matched = combined_df[index2].isna() 

    allele_match = perfect_match | flipped_match 

    log.write("   -Total Variants matched:{}".format( sum(allele_match) ),verbose=verbose)
    log.write("   -Total Variants not in reference:{}".format(sum(not_matched)),verbose=verbose)
    
    return combined_df.loc[allele_match | not_matched,:]


def _get_ld_matrix_from_vcf(sumstats_or_dataframe: Union['Sumstats', pd.DataFrame], 
                vcf_path: Optional[str] = None, 
                region: Optional[Tuple[Union[int, str], int, int]] = None,
                log: Log = Log(), 
                verbose: bool = True, 
                pos: str = "POS",
                nea: str = "NEA",
                ea: str = "EA", 
                mapper: Optional[ChromosomeMapper] = None,
                tabix: Optional[bool] = None,
                export_path: Optional[str] = None) -> Tuple[pd.DataFrame, np.ndarray, np.ndarray]:
    """Calculate full LD matrix from VCF file and return both the LD matrix and corresponding sumstats.
    
Parameters
----------
sumstats_or_dataframe : Sumstats or pd.DataFrame
    Sumstats object or DataFrame to process.
vcf_path : str
    Path to the VCF file
region : tuple
    Region specification (chromosome, start, end)
log : Log
    Logging object
verbose : bool
    Verbose flag
pos : str
    Position column name
nea : str
    Non-effect allele column name
ea : str
    Effect allele column name
mapper : ChromosomeMapper, optional
    ChromosomeMapper instance to use for chromosome name conversion.
    If not provided, creates a default mapper with automatic format detection.
tabix : bool
    Whether to use tabix indexing
export_path : str, optional
    Path to export the results. If provided, sumstats and LD matrix will be saved.
    Files will be named based on the region (e.g., chr1_1000_2000_sumstats.tsv.gz).
Returns
-------
tuple
    (matched_sumstats, ld_matrix, valid_indices) where:
    - matched_sumstats: Subset of sumstats with valid variants, ordered to match ld_matrix
    - ld_matrix: Full LD matrix as numpy array (r^2 values)
    - valid_indices: Indices of variants used in LD calculation
"""
    import pandas as pd
    # Handle both DataFrame and Sumstats object
    if isinstance(sumstats_or_dataframe, pd.DataFrame):
        sumstats = sumstats_or_dataframe
    else:
        sumstats = sumstats_or_dataframe.data.copy()
    
    sumstats = _filter_region(sumstats.copy(), region, log=log, verbose=False)  # Reduce verbosity

    if tabix is None:
        tabix = which("tabix")
    
    # Get or create mapper
    if mapper is None:
        mapper = ChromosomeMapper(log=log, verbose=False)  # Reduce verbosity
        # Auto-detect reference format from VCF file
        mapper.detect_reference_format(vcf_path)
    
    # Convert region chromosome to reference format
    # as_string=True for region string formatting
    region_chr_ref = mapper.sumstats_to_reference(region[0], reference_file=vcf_path, as_string=True)
    # load genotype data of the targeted region
    region_str = f"{region_chr_ref}:{region[1]}-{region[2]}"
    ref_genotype = read_vcf(vcf_path,region=region_str,tabix=tabix)
    if ref_genotype is None:
        log.warning("No data was retrieved. Skipping ...")
        ref_genotype=dict()
        ref_genotype["variants/POS"]=np.array([],dtype="int64")
    n_ref_variants = len(ref_genotype["variants/POS"])
    log.write(" -Loading VCF region {}:{} ({} variants)...".format(region_chr_ref, f"{region[1]}-{region[2]}", n_ref_variants), verbose=verbose)
    # match sumstats pos and ref pos: 
    # get ref index for its first appearance of sumstats pos
     #######################################################################################
    def match_variant(x):
        # x: "POS,NEA,EA"
        if np.any(ref_genotype["variants/POS"] == x.iloc[0]):
            # position match
            matches = np.where(ref_genotype["variants/POS"] == x.iloc[0])[0]
            if len(matches) > 1:  
                # multiple position matches
                for j in matches:
                    # for each possible match, compare ref and alt
                    if x.iloc[1] == ref_genotype["variants/REF"][j]:
                        if x.iloc[2] in ref_genotype["variants/ALT"][j]:
                            return j
                    elif x.iloc[1] in ref_genotype["variants/ALT"][j]:
                        if x.iloc[2] == ref_genotype["variants/REF"][j]:
                            return j    
                return None
            else: 
                # single match
                #log.write("  -Single match found for position {}".format(x.iloc[0]), verbose=verbose)
                return matches[0]
        else:
            # no position match
            return None
    #############################################################################################
    sumstats["REFINDEX"] = sumstats[[pos,nea,ea]].apply(lambda x: match_variant(x),axis=1)
    #############################################################################################
    
    # Report matching results
    matched_count = sumstats["REFINDEX"].notna().sum()
    unmatched_count = len(sumstats) - matched_count
    
    # Get non-na SNP indices for LD calculation
    valid_indices = sumstats["REFINDEX"].dropna().astype("int").values
    
    # Calculate full LD matrix using allel's standard method
    if len(valid_indices) > 0:
        # Get genotypes for all valid SNPs
        all_snp_genotypes = GenotypeArray(ref_genotype["calldata/GT"][valid_indices]).to_n_alt()
        
        # Calculate pairwise LD matrix using allel's rogers_huff_r function
        log.write(" -Computing LD matrix for {} variants (matched: {}, unmatched: {})...".format(
            len(valid_indices), matched_count, unmatched_count), verbose=verbose)
        r_values = rogers_huff_r_between(all_snp_genotypes, all_snp_genotypes)
        ld_matrix = np.power(r_values, 2)  # Convert r to r^2
        
        # Create a subset of sumstats that matches the order of the LD matrix
        # First get the indices of non-na entries
        non_na_indices = sumstats.index[sumstats["REFINDEX"].notna()]
        matched_sumstats = sumstats.loc[non_na_indices].copy()
        
        # Remove rows with missing pos, nea, or ea values while preserving order
        # We need to do this carefully to maintain the correspondence with ld_matrix
        na_mask = matched_sumstats[[pos, nea, ea]].isna().any(axis=1)
        clean_indices = matched_sumstats.index[~na_mask]
        matched_sumstats = matched_sumstats.loc[clean_indices]
        
        # Also need to filter ld_matrix and valid_indices to match
        clean_original_indices = np.where(~na_mask)[0]
        if len(clean_original_indices) > 0:
            ld_matrix = ld_matrix[np.ix_(clean_original_indices, clean_original_indices)]
            # Update valid_indices to match the cleaned data
            valid_indices = valid_indices[clean_original_indices]
        else:
            ld_matrix = np.array([]).reshape(0, 0)
            log.warning(" -No valid variants after cleaning, LD matrix is empty", verbose=verbose)
    else:
        log.warning(" -No valid indices found for LD calculation, returning empty results", verbose=verbose)
        ld_matrix = np.array([]).reshape(0, 0)
        matched_sumstats = sumstats.iloc[[]].copy()  # Empty DataFrame with same structure
    
    # Export results if export_path is provided
    if export_path is not None:
        import os
        # Create export directory if it doesn't exist
        os.makedirs(export_path, exist_ok=True)
        
        # Automatically construct prefix based on region
        if region is not None:
            prefix = "chr{}_{}_{}".format(region[0], region[1], region[2])
        else:
            prefix = "ld"
        
        # Export matched sumstats
        sumstats_export_path = os.path.join(export_path, "{}_sumstats.tsv.gz".format(prefix))
        log.write(" -Exporting matched sumstats to: {}".format(sumstats_export_path), verbose=verbose)
        matched_sumstats.to_csv(
            sumstats_export_path,
            sep="\t",
            index=False,
            compression=PANDAS_GZIP_COMPRESSION,
        )
        
        # Export LD matrix
        ld_matrix_export_path = os.path.join(export_path, "{}_ldmatrix.npy".format(prefix))
        log.write(" -Exporting LD matrix to: {}".format(ld_matrix_export_path), verbose=verbose)
        np.save(ld_matrix_export_path, ld_matrix)
        
        log.write(" -Export completed successfully!", verbose=verbose)
    
    # Return both the LD matrix and the matched sumstats
    return matched_sumstats, ld_matrix