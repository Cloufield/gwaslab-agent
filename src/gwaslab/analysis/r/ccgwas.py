from typing import Optional, List, Dict, Any, Union
import subprocess
import os
import gc
import pandas as pd
import numpy as np
from gwaslab.common.log import Log
from gwaslab.common.tools import _checking_r_version
from gwaslab.common.tools import _check_susie_version
from gwaslab.analysis.ld_matrix import _extract_variants_in_locus

def _run_ccgwas(
    sumstats_pair: pd.DataFrame,
    *,
    r: str = "Rscript",
    group: str = "Group1",
    studies: Optional[List[str]] = None,
    prevalences: Optional[List[Optional[float]]] = None,
    ldsc_h2: Optional[List[Optional[pd.DataFrame]]] = None,
    ldsc_rg: Optional[pd.DataFrame] = None,
    nstudy: int = 2,
    K_A1A0: Optional[float] = None,
    K_A1A0_high: Optional[float] = None,
    K_A1A0_low: Optional[float] = None,
    K_B1B0: Optional[float] = None,
    K_B1B0_high: Optional[float] = None,
    K_B1B0_low: Optional[float] = None,
    h2l_A1A0: Optional[float] = None,
    h2l_B1B0: Optional[float] = None,
    rg_A1A0_B1B0: Optional[float] = None,
    intercept_A1A0_B1B0: Optional[float] = None,
    m: float = 1e4,
    N_A1: Optional[int] = None,
    N_B1: Optional[int] = None,
    N_A0: Optional[int] = None,
    N_B0: Optional[int] = None,
    N_overlap_A0B0: int = 0,
    out: str = "./",
    log: Log = Log(),
    verbose: bool = True
) -> Dict[str, str]:
    """Run CC-GWAS (R) on a wide two-study table of case-control studies.

Parameters
----------
sumstats_pair : pandas.DataFrame
    Wide table with SNPID, CHR, POS, EA, NEA and EAF/OR/SE/P/N_EFF with suffixes ``_1``
    and ``_2``.
r : str
    Rscript executable.
group : str
    Prefix of the output files.
studies : list of str
    Names of the two disorders (A and B).
prevalences : list of float, optional
    Population prevalence of each disorder; sets ``K_*`` (and their +/-10% bounds) when
    those are not given.
ldsc_h2 : list of pandas.DataFrame, optional
    LDSC heritability summaries of the two studies (``h2_liab``); used when ``h2l_*`` are
    not given.
ldsc_rg : pandas.DataFrame, optional
    LDSC genetic-correlation table (``p1``, ``p2``, ``rg``, ``gcov_int``); used when
    ``rg_A1A0_B1B0`` / ``intercept_A1A0_B1B0`` are not given.
nstudy : int
    Number of studies (2).
K_A1A0, K_A1A0_high, K_A1A0_low, K_B1B0, K_B1B0_high, K_B1B0_low : float, optional
    Prevalences of A and B with their upper and lower bounds.
h2l_A1A0, h2l_B1B0 : float, optional
    Liability-scale heritabilities.
rg_A1A0_B1B0, intercept_A1A0_B1B0 : float, optional
    Genetic correlation and its LDSC cross-trait intercept.
m : float
    Number of independent causal variants.
N_A1, N_B1, N_A0, N_B0, N_overlap_A0B0 : int, optional
    Cases, controls and overlapping controls.
out : str
    Output directory.
log : Log
    Logger.
verbose : bool
    Write progress to the log.

Returns
-------
dict of str to str
    ``input_1``, ``input_2`` (CC-GWAS input tables) and ``prefix`` (CC-GWAS output prefix).
"""
    log.write(" Start to run CCGWAS from command line:", verbose=verbose)
    log.write(" -Methods: : {}...".format("Peyrot, W. J., & Price, A. L. (2021). Identifying loci with different allele frequencies among cases of eight psychiatric disorders using CC-GWAS. Nature genetics, 53(4), 445-454."),verbose=verbose)
    #"SNP, CHR, BP, EA, NEA, FRQ, OR, SE, P, Neff"
    log.write(" -Running CCGWAS for: {}...".format(group),verbose=verbose)
    
    snp_info_cols=["SNPID","CHR","POS","EA","NEA"]
    stats_cols=["EAF","OR","SE","P","N_EFF"]

    prevalences = list(prevalences) if prevalences is not None else [None, None]
    if K_A1A0 is None and prevalences[0] is not None:
          K_A1A0 = float(prevalences[0])
          K_A1A0_high = 1.1 * K_A1A0 if K_A1A0_high is None else K_A1A0_high
          K_A1A0_low = K_A1A0 / 1.1 if K_A1A0_low is None else K_A1A0_low
    if K_B1B0 is None and prevalences[1] is not None:
          K_B1B0 = float(prevalences[1])
          K_B1B0_high = 1.1 * K_B1B0 if K_B1B0_high is None else K_B1B0_high
          K_B1B0_low = K_B1B0 / 1.1 if K_B1B0_low is None else K_B1B0_low

    if h2l_A1A0 is None and ldsc_h2 is not None and ldsc_h2[0] is not None:
        h2l_A1A0 = ldsc_h2[0].loc[0, "h2_liab"]
    if h2l_B1B0 is None and ldsc_h2 is not None and ldsc_h2[1] is not None:
        h2l_B1B0 = ldsc_h2[1].loc[0, "h2_liab"]
    if ldsc_rg is not None and (rg_A1A0_B1B0 is None or intercept_A1A0_B1B0 is None):
        pair_rows = ldsc_rg.loc[(ldsc_rg["p1"] == studies[0]) & (ldsc_rg["p2"] == studies[1]), :]
        if len(pair_rows) > 0:
            if rg_A1A0_B1B0 is None:
                rg_A1A0_B1B0 = pair_rows.iloc[0, ldsc_rg.columns.get_loc("rg")]
            if intercept_A1A0_B1B0 is None:
                intercept_A1A0_B1B0 = pair_rows.iloc[0, ldsc_rg.columns.get_loc("gcov_int")]
    missing = [k for k, v in {"K_A1A0": K_A1A0, "K_B1B0": K_B1B0, "h2l_A1A0": h2l_A1A0, "h2l_B1B0": h2l_B1B0,
                              "rg_A1A0_B1B0": rg_A1A0_B1B0, "intercept_A1A0_B1B0": intercept_A1A0_B1B0}.items()
               if v is None]
    if missing:
        raise ValueError("CC-GWAS needs {} (give them, or the prevalences and LDSC results)".format(", ".join(missing)))
    out_dir = out.rstrip("/") + "/"
    os.makedirs(out_dir, exist_ok=True)

    # prepare input files sumstats_multi
    for i in range(nstudy):
        output_cols = snp_info_cols + list(map(lambda x: x+"_{}".format(i+1), stats_cols))

        dic= {"SNPID":"SNP",
              "POS":"BP",
              "EAF_{}".format(i+1):"FRQ",
              "OR_{}".format(i+1):"OR",
              "SE_{}".format(i+1):"SE",
              "P_{}".format(i+1):"P",
              "N_EFF_{}".format(i+1):"Neff"
              }

        sumstats_pair[output_cols].rename(columns=dic).to_csv("{}{}_{}.txt.gz".format(out_dir, group, studies[i]),index=None,sep="\t")
    
    output_prefix = "{out_dir}{group}_ccgwas".format(out_dir=out_dir, group=group)
    r_log=""
    log = _checking_r_version(r, log=log)

    rscript='''
library(data.table)
library(R.utils)
library(CCGWAS)

CCGWAS( outcome_file = "{output_prefix}" , 
        A_name = "{study1}" , 
        B_name = "{study2}" , 
        sumstats_fileA1A0 = "{out_dir}{group}_{study1}.txt.gz" ,
        sumstats_fileB1B0 = "{out_dir}{group}_{study2}.txt.gz" ,
        K_A1A0 = {K_A1A0} , 
        K_A1A0_high = {K_A1A0_high} , 
        K_A1A0_low = {K_A1A0_low},  

        K_B1B0 ={K_B1B0} , 
        K_B1B0_high ={K_B1B0_high} , 
        K_B1B0_low = {K_B1B0_low} , 

        h2l_A1A0 ={h2l_A1A0}, 
        h2l_B1B0 = {h2l_B1B0} , 
        rg_A1A0_B1B0 = {rg_A1A0_B1B0} , 

        intercept_A1A0_B1B0 = {intercept_A1A0_B1B0} , 
        m = {m} ,  
        N_A1 =  {N_A1} , 
        N_B1 =  {N_B1} , 
        N_A0 =  {N_A0} , 
        N_B0 =  {N_B0} , 
        N_overlap_A0B0 =  {N_overlap_A0B0} )
        '''.format(
            output_prefix=output_prefix,
            out_dir=out_dir,
            study1=studies[0],
            study2=studies[1],
            group=group,
            K_A1A0 = K_A1A0 , 
            K_A1A0_high = K_A1A0_high , 
            K_A1A0_low = K_A1A0_low ,  
            K_B1B0 =K_B1B0 , 
            K_B1B0_high = K_B1B0_high , 
            K_B1B0_low =K_B1B0_low , 
            h2l_A1A0 = h2l_A1A0 , 
            h2l_B1B0 = h2l_B1B0 , 
            rg_A1A0_B1B0 = rg_A1A0_B1B0 , 
            intercept_A1A0_B1B0 = intercept_A1A0_B1B0 , 
            m = m,
            N_A1 = N_A1,
            N_B1 = N_B1,
            N_A0 = N_A0 , 
            N_B0 = N_B0 , 
            N_overlap_A0B0 = N_overlap_A0B0,
        )

    with open("_{}_gwaslab_ccgwas_temp.R".format( group),"w") as file:
            file.write(rscript)

    script_run_r = "{} _{}_gwaslab_ccgwas_temp.R".format(r, group )
    
    try:
        log.write(" -Running CCGWAS from command line...", verbose=verbose)
        output = subprocess.check_output(script_run_r, stderr=subprocess.STDOUT, shell=True,text=True)
        r_log+= output + "\n"
        #os.remove("_{}_{}_gwaslab_hyprcoloc_temp.R".format(study,locus))
    except subprocess.CalledProcessError as e:
        log.write(e.output)
        #os.remove("_{}_{}_gwaslab_hyprcoloc_temp.R".format(study,locus))
    log.write(" -Finishing CCGWAS for {}...".format(group),verbose=verbose)
    log.write("Finished Case-case GWAS using CCGWAS.", verbose=verbose)
    return {"input_1": "{}{}_{}.txt.gz".format(out_dir, group, studies[0]),
            "input_2": "{}{}_{}.txt.gz".format(out_dir, group, studies[1]),
            "prefix": output_prefix}
