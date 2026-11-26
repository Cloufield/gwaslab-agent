from gwaslab_agent.io.files import has_chr_placeholder
from gwaslab_agent.io.formats.tabular import read_delimited
from typing import List, Optional

import pandas as pd
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.schema.dtypes import check_datatype
from gwaslab_agent.schema.dtypes import check_dataframe_memory_usage
from gwaslab_agent.qc.fix_chr_pos import fix_chr, fix_pos
import re
import os

def _read_pipcs(data: pd.DataFrame,
                *,
                prefix: str,
                study: Optional[str] = None,
                group: Optional[str] = None,
                studie_names: Optional[List[str]] = None,
                sep: str = ",",
                log: Log) -> pd.DataFrame:
    """Load PIP and credible-set results written by a fine-mapping run.

Parameters
----------
data : pandas.DataFrame
    Summary statistics; SNPID, CHR and POS are merged in when the files lack CHR.
prefix : str
    Path of the result file; ``@`` in the file name loads every matching locus file
    (the matched part becomes LOCUS).
study : str, optional
    Value of the STUDY column.
group : str, optional
    Value of the GROUP column (multi-study fine-mapping).
studie_names : list of str, optional
    Unused; kept for call compatibility. With ``group``, the files must have a PIP
    (or ``variable_prob``) column; InputError otherwise.
sep : str
    Field separator of the result files.
log : Log
    Logger.

Returns
-------
pandas.DataFrame
    PIP, CREDIBLE_SET_INDEX and N_SNP per variant with CHR and POS.
"""
    log.write(" -Loading PIP and CREDIBLE_SET_INDEX from file...")
    log.write(" -File:{}".format(prefix))

    if has_chr_placeholder(prefix):
        log.write(" -Detected @ in path: load all matching pipcs files ...")
        pipcs_path_list = []
        pipcs_loci_list = []

        dirname = os.path.dirname(prefix)
        files = os.listdir(dirname)
        target_file_name = os.path.basename(prefix).replace('@', r'([\w:_]+)')
        for file in files:
            if re.search(target_file_name, file) is not None:
                pipcs_path_list.append(dirname+"/"+file)
                pipcs_loci_list.append(re.search(target_file_name, file)[1])

        pipcs_single_list=[]
        for index,pipcs_path in enumerate(pipcs_path_list):
            log.write(" -Loading {}:".format(pipcs_loci_list[index]) + pipcs_path)
            pipcs_single = read_delimited(pipcs_path, sep=sep)
            if "LOCUS" not in pipcs_single.columns:
                pipcs_single["LOCUS"]=pipcs_loci_list[index]
            pipcs_single_list.append(pipcs_single)

        pipcs = pd.concat(pipcs_single_list, axis=0, ignore_index=True) 
    else:
        pipcs = read_delimited(prefix, sep=sep)
    
    if "CHR" not in pipcs.columns:
        log.write(" -Merging CHR and POS from main dataframe...")
        pipcs = _merge_chrpos(data,pipcs)

    pipcs = pipcs.rename(columns={
        "cs":"CREDIBLE_SET_INDEX",
        "variable_prob":"PIP",
        "variable":"N_SNP"
    })

    # Fix CHR and POS columns using standard gwaslab functions
    # This ensures proper formatting and prevents errors when plotting
    # Use skip_status=True to avoid issues with STATUS column (NAType errors)
    if "CHR" in pipcs.columns:
        log.write(" -Fixing CHR column...")
        pipcs = fix_chr(pipcs, remove=True, skip_status=True, log=log)
    
    if "POS" in pipcs.columns:
        log.write(" -Fixing POS column...")
        pipcs = fix_pos(pipcs, remove=True, skip_status=True, log=log)

    log.write(" -Current pipcs Dataframe shape :",len(pipcs)," x ", len(pipcs.columns)) 
    
    if group is not None:
        pipcs["GROUP"] = group
    if study is not None:
        pipcs["STUDY"] = study

    pipcs = _process_pip(pipcs, group, studie_names)

    check_datatype(pipcs,log=log)
    check_dataframe_memory_usage(pipcs,log=log)
    return pipcs

def _merge_chrpos(data,pipcs):
    df = pd.merge(pipcs, data,on="SNPID",how="left")
    return df

def _process_pip(pipcs, group, studie_names):
    if group is not None and "PIP" not in pipcs.columns:
        raise InputError(f"Fine-mapping result of group {group} has no PIP or variable_prob column")
    return pipcs
