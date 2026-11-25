"""L2 ops: VCF LD for regional plots and precomputed LD input readers."""
from __future__ import annotations

from gwaslab.io.formats.tabular import read_delimited, write_delimited

from pathlib import Path
from typing import Optional, List, Dict, Any, Union, Tuple
from shutil import which
import copy
import re
import numpy as np
import pandas as pd
from gwaslab.common.log import Log
from gwaslab.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab.io.formats.compress import PANDAS_GZIP_COMPRESSION
from gwaslab.io.formats.matrix import read_matrix, write_matrix
from gwaslab.ops.filter import filter_region
from gwaslab.schema.region import parse_region

def _vcf_allele_index(genotypes):
    """Index REF/ALT pairs in either orientation, keeping VCF order for duplicates."""
    lookup = {}
    if genotypes is None:
        return lookup
    rows = zip(genotypes["variants/POS"], genotypes["variants/REF"], genotypes["variants/ALT"])
    for row, (pos, ref, alts) in enumerate(rows):
        for alt_index, alt in enumerate(np.atleast_1d(alts), start=1):
            if alt in ("", ".", ref):
                continue
            lookup.setdefault((pos, ref, alt), (row, alt_index))
            lookup.setdefault((pos, alt, ref), (row, alt_index))
    return lookup


def _vcf_ld_dosage(genotypes, matches):
    """Count the matched ALT, coding incomplete or other-ALT calls as missing."""
    rows, alt_indices = np.asarray(matches, dtype=int).T
    calls = genotypes["calldata/GT"][rows]
    target = calls == alt_indices[:, None, None]
    missing = np.any((calls != 0) & ~target, axis=2)
    return np.where(missing, -1, target.sum(axis=2)).astype(np.int8)


def _dosage_r(left, right):
    r"""Signed dosage correlation over the samples called for both variants.

    Parameters
    ----------
    left, right : array-like
        Genotype counts, one row per variant; missing calls are excluded
        pair by pair.

    Returns
    -------
    numpy.ndarray
        ``(len(left), len(right))`` correlations clipped to [-1, 1].

    Notes
    -----
    For paired dosages $x_i,y_i$ and their means $\bar x,\bar y$ over the
    jointly observed samples,

    $$
    r=\frac{\sum_i (x_i-\bar x)(y_i-\bar y)}
      {\sqrt{\sum_i (x_i-\bar x)^2\sum_i (y_i-\bar y)^2}}.
    $$

    Replacing one biallelic diploid dosage by $2-x_i$ reverses the sign of
    $r$ and preserves $r^2$. The squared LD used by the proxy and VCF
    matrix routes is $r^2$ from this function.

    References
    ----------
    [PLINK 2.0 linkage disequilibrium documentation](https://www.cog-genomics.org/plink/2.0/ld).

    Rogers, A. R., & Huff, C. (2009). [Linkage disequilibrium between loci with unknown phase](https://pmc.ncbi.nlm.nih.gov/articles/PMC2710162/). Genetics, 182(3), 839–844.
    """
    from allel import rogers_huff_r_between

    shape = (len(left), len(right))
    if not all(shape):
        return np.empty(shape, dtype=np.float32)
    r = np.asarray(rogers_huff_r_between(left, right)).reshape(shape)
    return np.clip(r, -1, 1)


def _dosage_r2(left, right):
    """Squared dosage correlation over the samples called for both variants."""
    return np.square(_dosage_r(left, right))


def _matched_vcf_rows(sumstats, lookup, pos="POS", nea="NEA", ea="EA"):
    matches = [lookup.get(key) for key in sumstats[[pos, nea, ea]].itertuples(index=False, name=None)]
    matched = np.array([match is not None for match in matches], dtype=bool)
    ref_indices = [None if match is None else match[0] for match in matches]
    return sumstats.assign(REFINDEX=ref_indices), matched, [match for match in matches if match is not None]


def _get_lead_id(sumstats=None, region_ref=None, log=None):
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
    if region_ref_to_check is not None and not isinstance(region_ref_to_check, str) and len(region_ref_to_check) > 0:
        region_ref_to_check = region_ref_to_check[0]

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
            log.write(" -Reference variant ID: {} with Index {}".format(region_ref_to_check, lead_id))

    if lead_id is None:
        log.write(" -Extracting lead variant...")
        lead_id = sumstats["scaled_P"].idxmax()

    return lead_id

def process_vcf(sumstats,
                *,
                vcf_path,
                region,
                region_ref,
                #region_ref_second,
                log,
                pos ,
                nea,
                ea,
                region_ld_threshold,
                vcf_chr_dict,
                tabix):
    from gwaslab.io.formats.vcf import read_vcf_arrays as read_vcf

    log.write(" -Loading reference genotype...")
    log.write(" -reference vcf path : "+ vcf_path)

    # load genotype data of the targeted region
    ref_genotype = read_vcf(vcf_path,region=vcf_chr_dict[region[0]]+":"+str(region[1])+"-"+str(region[2]),tabix=tabix)
    lookup = _vcf_allele_index(ref_genotype)
    sumstats, matched, matches = _matched_vcf_rows(sumstats, lookup, pos, nea, ea)
    other_dosages = _vcf_ld_dosage(ref_genotype, matches) if matches else None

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
            lead_id = _get_lead_id(sumstats, region_ref_single, log)

        if lead_id is not None:
            lead_key = tuple(sumstats.loc[lead_id, [pos, nea, ea]])
        else:
            variant_id = re.fullmatch(r"(?:chr)?[0-9]+:([0-9]+):([ATCG]+):([ATCG]+)", str(region_ref_single), re.I)
            lead_key = (int(variant_id[1]), variant_id[2].upper(), variant_id[3].upper()) if variant_id else None

        lead_match = lookup.get(lead_key)
        sumstats[rsq] = np.nan
        if lead_match is not None and other_dosages is not None:
            lead_dosage = _vcf_ld_dosage(ref_genotype, [lead_match])
            log.write(" -Calculating Rsq...")
            sumstats.loc[matched, rsq] = _dosage_r2(lead_dosage, other_dosages)[0]
        elif lead_id is not None:
            log.write(" -Lead SNP not found in reference...")
            sumstats.loc[lead_id, rsq] = 1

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

        if lead_id is not None:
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
    return sumstats

# -############################################################################################################################################################################

def prepare_vcf_context(vcf_path, vcf_chr_dict, log):
    from shutil import which
    from gwaslab.io.formats.vcf import auto_check_vcf_chr_dict
    tabix = which("tabix")
    log.write(" -tabix will be used: {}".format(tabix))
    vcf_chr_dict = auto_check_vcf_chr_dict(vcf_path, vcf_chr_dict, log)
    return vcf_chr_dict, tabix

def _load_ld_matrix(
    path: str,
    fmt: str = "npz",
    if_square: bool = False,
    *,
    log: Log,
):

    from scipy.sparse import issparse

    log.write(f"   -Loading LD matrix from {fmt} file...")
    r_matrix = read_matrix(path, fmt=fmt, delimiter="\t" if fmt == "txt" else None)
    if issparse(r_matrix):
        r_matrix = r_matrix.tocsr()
    if if_square:
        log.write("   -Transforming LD matrix by squaring all elements...")
        r_matrix = r_matrix.power(2) if issparse(r_matrix) else np.square(r_matrix)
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
3. Signed correlations are aligned to the summary-statistics effect alleles.

See Also:
---------
- `_load_ld_matrix`: Loads the corresponding LD matrix file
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

    ld_map = read_delimited(path,**ld_map_kwargs)
    ld_map = ld_map.rename(columns=ld_map_rename_dic_to_use, errors='ignore')
    # "SNPID",0:"CHR_bim",3:"POS_bim",4:"EA_bim",5:"NEA_bim"
    return ld_map

def get_ld_matrix_from_vcf(sumstats: pd.DataFrame,
                *,
                vcf_path: Path,
                region: str,
                mapper: Optional[ChromosomeMapper] = None,
                tabix: Optional[str] = None,
                export_path: Optional[Path] = None,
                species: Optional[str] = None,
                log: Log) -> Tuple[pd.DataFrame, np.ndarray]:
    """Calculate the r² matrix of the variants of a region from a VCF panel.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics with CHR, POS, EA and NEA.
vcf_path : Path
    Reference panel VCF/BCF (tabix-indexed for speed).
region : str
    ``CHR:START-END`` (1-based, inclusive).
mapper : ChromosomeMapper, optional
    Chromosome name mapper; detected from the VCF when not given.
tabix : str, optional
    Path of the tabix binary; looked up on PATH when not given.
export_path : Path, optional
    Directory to write ``chr<CHR>_<START>_<END>_sumstats.tsv.gz`` and ``..._ldmatrix.npy``.
log : Log
    Log to write to.

Returns
-------
tuple of (pd.DataFrame, np.ndarray)
    The region's allele-matched variants in matrix order and their r² matrix.
    Each pair uses the samples with complete genotypes for its REF/ALT alleles.
"""
    from gwaslab.io.formats.vcf import read_vcf_arrays as read_vcf
    if vcf_path is None:
        raise TypeError("get_ld_matrix_from_vcf needs vcf_path")
    vcf_path = str(vcf_path)
    region_text = region
    region = parse_region(region_text, species)
    with log.muted():
        sumstats = filter_region(sumstats, region=region_text, species=species, log=log)

    if tabix is None:
        tabix = which("tabix")

    if mapper is None:
        with log.muted():
            mapper = ChromosomeMapper(species=species or "homo sapiens", log=log)
        # Auto-detect reference format from VCF file
        mapper.detect_reference_format(vcf_path)

    # region chromosome in the reference's notation (as_string for the region string)
    region_chr_ref = mapper.sumstats_to_reference(region[0], reference_file=vcf_path, as_string=True)
    # load genotype data of the targeted region
    region_str = f"{region_chr_ref}:{region[1]}-{region[2]}"
    ref_genotype = read_vcf(vcf_path,region=region_str,tabix=tabix)
    annotated, matched, matches = _matched_vcf_rows(sumstats, _vcf_allele_index(ref_genotype))
    matched_sumstats = annotated.iloc[matched]
    ld_matrix = np.empty((0, 0), dtype=np.float32)
    if matches:
        dosages = _vcf_ld_dosage(ref_genotype, matches)
        log.write(f" -Computing LD matrix for {len(matches)} variants "
                  f"(matched: {len(matches)}, unmatched: {len(sumstats) - len(matches)})...")
        ld_matrix = _dosage_r2(dosages, dosages)
    else:
        log.warning(" -No matching VCF variants, returning an empty LD matrix")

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
        log.write(" -Exporting matched sumstats to: {}".format(sumstats_export_path))
        write_delimited(matched_sumstats,
            sumstats_export_path,
            sep="\t",
            index=False,
            compression=PANDAS_GZIP_COMPRESSION,
        )

        # Export LD matrix
        ld_matrix_export_path = os.path.join(export_path, "{}_ldmatrix.npy".format(prefix))
        log.write(" -Exporting LD matrix to: {}".format(ld_matrix_export_path))
        write_matrix(ld_matrix_export_path, ld_matrix)

        log.write(" -Export completed successfully!")

    # Return both the LD matrix and the matched sumstats
    return matched_sumstats, ld_matrix
