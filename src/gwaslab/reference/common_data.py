from gwaslab.common.package_data import DATA_DIR
from typing import List, Union
import os
import json
import tarfile
import pandas as pd
from os import path
from gwaslab.reference.download import download_ref
from gwaslab.reference.download import check_and_download
from gwaslab.reference.download import update_formatbook
from gwaslab.common.settings import options

# reading from files    
###################################################################################################################    
def get_high_ld(build: str) -> str:
    """Get the path to the high LD region file for the specified genome build.
    
Parameters
    build (str): Genome build version ('19' or '38') indicating which reference genome to use
    
Returns
    str: Path to the high LD region BED file for the specified genome build
"""
    if build=="19":
        #data_path =  path.dirname(__file__) + '/data/high_ld/high_ld_hla_hg19.bed.gz'
        data_path = path.join(DATA_DIR,"high_ld","high_ld_hla_hg19.bed.gz")
    elif build=="38":
        #data_path =  path.dirname(__file__) + '/data/high_ld/high_ld_hla_hg38.bed.gz'
        data_path = path.join(DATA_DIR,"high_ld","high_ld_hla_hg38.bed.gz")
    else:
        raise _unsupported_build(build, "high-LD regions")
    return data_path

def get_par(build: str) -> str:
    """Get the path to the pseudo-autosomal region (PAR) file for the specified genome build.
    
Parameters
    build (str): Genome build version ('19' or '38') indicating which reference genome to use
    
Returns
    str: Path to the PAR region BED file for the specified genome build
"""
    if build=="19":
        data_path = path.join(DATA_DIR,"chrx_par","chrx_par_hg19.bed.gz")
    elif build=="38":
        data_path = path.join(DATA_DIR,"chrx_par","chrx_par_hg38.bed.gz")
    else:
        raise _unsupported_build(build, "PAR regions")
    return data_path


def _unsupported_build(build, what: str):
    from gwaslab.common.errors import InputError

    return InputError(f"bundled {what} exist for builds 19 and 38, not {build!r}; set_build() or infer_build()")


def _read_formatbook_entry(fmt: str) -> dict:
    """Load one format spec object from the formatbook JSON.
"""
    data_path = options.paths["formatbook"]
    if not path.exists(data_path):
        update_formatbook()
    dicts = json.load(open(data_path))
    return dicts[fmt]


def _format_dict_mapped_entries(dic_dict: dict) -> dict:
    """Keep only raw→canonical pairs with a real canonical name (exclude JSON ``null`` / non-strings).
"""
    return {k: v for k, v in dic_dict.items() if isinstance(v, str)}


def get_format_dict(fmt: str, inverse: bool = False) -> tuple:
    """Retrieve format dictionary and metadata for a specified format.

Parameters
    fmt (str): Format name to look up in the format book
    inverse (bool): If True, return inverted dictionary with value-key mapping

Returns
    tuple:
    - dict: Metadata associated with the format
    - dict: Format dictionary mapping fields, or inverted mapping if specified
"""
    entry = _read_formatbook_entry(fmt)
    dic_meta = entry["meta_data"]
    mapped = _format_dict_mapped_entries(entry["format_dict"])
    if inverse is True:
        inv_dic = {v: k for k, v in mapped.items()}
        return dic_meta, inv_dic
    return dic_meta, mapped


def get_format_inverse_for_export(fmt: str) -> tuple:
    """Canonical→raw rename map plus ``format_dict_2`` coalesce rules for GWASLab→target export.

Returns
    tuple:
    - dict: format ``meta_data``
    - dict: inverse rename map (canonical→raw) excluding canonicals merged via coalesce
    - list: ``[{"raw": str, "canon_order": [primary, secondary, ...]}, ...]``
"""
    entry = _read_formatbook_entry(fmt)
    dic_meta = entry["meta_data"]
    dic_dict = entry["format_dict"]
    mapped = _format_dict_mapped_entries(dic_dict)
    fd2 = entry.get("format_dict_2") or {}
    coalesce_groups = []
    coalesce_canons = set()
    if isinstance(fd2, dict):
        for raw, sec in fd2.items():
            if not isinstance(sec, str) or not sec:
                continue
            pri = dic_dict.get(raw)
            if pri is None or not isinstance(pri, str) or pri == sec:
                continue
            coalesce_groups.append({"raw": raw, "canon_order": [pri, sec]})
            coalesce_canons.add(pri)
            coalesce_canons.add(sec)
    inv_dic = {}
    for k, v in mapped.items():
        if v in coalesce_canons:
            continue
        inv_dic[v] = k
    return dic_meta, inv_dic, coalesce_groups
def get_formats_list() -> List[str]:
    """Retrieve a list of available format names from the format book.
    
Returns
    list: Format names available in the format book
"""
    #data_path =  path.dirname(__file__) + '/data/formatbook.json'
    data_path = options.paths["formatbook"]
    dicts = json.load(open(data_path))
    format_list = list(dicts.keys())
    return format_list
# Module-level cache for recombination rate data
_RECOMBINATION_RATE_CACHE = {}


def _recombination_chrom_candidates(chrom: Union[str, int]) -> List[str]:
    """Return filename chrom candidates to try for recombination map (supports both 23 and X, etc.).
"""
    if isinstance(chrom, str) and chrom.isdigit():
        c = int(chrom)
    else:
        c = chrom
    if c in (23, "X", "x"):
        return ["23", "X"]
    if c in (24, "Y", "y"):
        return ["24", "Y"]
    if c in (25, "MT", "M", "mt", "m"):
        return ["25", "MT"]
    return [str(chrom)]


def get_recombination_rate(chrom: Union[str, int], build: str) -> pd.DataFrame:
    """Retrieve recombination rate data for a specific chromosome and genome build.
    
    Results are cached for faster subsequent access.
    For chr X/Y/MT, tries both numeric (chr23, chr24, chr25) and name (chrX, chrY, chrMT) filenames.
    
Parameters
    chrom (str or int): Chromosome number or name (e.g. 23 or "X" for chr X)
    build (str): Genome build version ('19' or '38') to use
    
Returns
    pandas.DataFrame: Recombination rate data with columns 'Rate(cM/Mb)' and 'Position(bp)'
                     Returns empty DataFrame if build is not supported or data is unavailable
"""
    cache_key = f"{build}_{chrom}"
    
    # Check cache first
    if cache_key in _RECOMBINATION_RATE_CACHE:
        return _RECOMBINATION_RATE_CACHE[cache_key].copy()
    #http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/working/20110106_recombination_hotspots/

    candidates = _recombination_chrom_candidates(chrom)
    recombination_rate = None

    if build == "19":
        base = options.paths["data_directory"] + "recombination/hg19/"
        prefix, suffix = "genetic_map_GRCh37_chr", ".txt.gz"
    elif build == "38":
        base = options.paths["data_directory"] + "recombination/hg38/"
        prefix, suffix = "genetic_map_GRCh38_chr", ".txt.gz"
    else:
        recombination_rate = pd.DataFrame(columns=["Rate(cM/Mb)", "Position(bp)"])
        _RECOMBINATION_RATE_CACHE[cache_key] = recombination_rate.copy()
        return recombination_rate

    for c in candidates:
        data_path = base + prefix + c + suffix
        if path.exists(data_path):
            recombination_rate = pd.read_csv(data_path, sep="\t")
            break

    if recombination_rate is None:
        if build == "19":
            if not path.exists(base):
                os.makedirs(base)
            download_ref("recombination_hg19", directory=base)
            with tarfile.open(base + "recombination_hg19.tar.gz") as tf:
                tf.extractall(base)
        else:
            if not path.exists(base):
                os.makedirs(base)
            download_ref("recombination_hg38", directory=base)
            with tarfile.open(base + "recombination_hg38.tar.gz") as tf:
                tf.extractall(base)
        for c in candidates:
            data_path = base + prefix + c + suffix
            if path.exists(data_path):
                recombination_rate = pd.read_csv(data_path, sep="\t")
                break
        if recombination_rate is None:
            recombination_rate = pd.DataFrame(columns=["Rate(cM/Mb)", "Position(bp)"])

    _RECOMBINATION_RATE_CACHE[cache_key] = recombination_rate.copy()
    return recombination_rate
####################################################################################################################
def get_chain(from_build: str, to_build: str) -> str:    
    """Get the path to a chain file for liftover between genome builds.
    
    First checks for built-in chain files in the package data directory.
    If not found, falls back to downloading from reference.json.
    
Parameters
----------
from_build : str
    Source genome build (e.g., "19" for hg19/GRCh37)
to_build : str
    Target genome build (e.g., "38" for hg38/GRCh38)
Returns
-------
str
    Path to the chain file
"""
    # Map build numbers to chain file names
    chain_files = {
        ("19", "38"): "hg19ToHg38.over.chain.gz",
        ("38", "19"): "hg38ToHg19.over.chain.gz",
    }
    
    # Check for built-in chain file first
    chain_filename = chain_files.get((str(from_build), str(to_build)))
    if chain_filename:
        builtin_chain_path = path.join(DATA_DIR, "chains", chain_filename)
        if path.exists(builtin_chain_path):
            return builtin_chain_path
    
    # Fall back to download mechanism
    chain_path = check_and_download("{}to{}".format(from_build, to_build))
    return chain_path
####################################################################################################################

####################################################################################################################   
def _inch_to_point(inch: float) -> float:
    #dpi: Dots per Inch
    #points: 1/72 inch
    return inch*72
        
NA_STRINGS=["na","NA","Na","Nan","NaN","<NA>","null","NULL","#N/A","#VALUE!","N/A","n/a","missing",""]
