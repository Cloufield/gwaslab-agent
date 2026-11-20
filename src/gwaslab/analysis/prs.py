from gwaslab.io.formats.tabular import read_delimited, write_delimited
from typing import Optional, Tuple, List
import os
import shlex
from pathlib import Path
import gc
import pandas as pd
from gwaslab.common.log import Log
from gwaslab.common.process import run_process
from gwaslab.io.formats.plink import _process_plink_input_files, _load_bim_single, _load_pvar_single
from gwaslab.common.tools import require_tool
from gwaslab.schema.dtypes import categorical_safe_str

def _calculate_prs(sumstats: pd.DataFrame,
          *,
          bfile: Optional[str] = None,
          pfile: Optional[str] = None,
          vcf: Optional[str] = None,
          study: Optional[str] = None,
          out: str = "./",
          id_to_use: Optional[str] = None,
          threads: int = 1,
          memory: Optional[int] = None,
          overwrite: bool = False,
          mode: Optional[str] = None,
          delete: bool = True,
          plink: str = "plink",
          plink2: str = "plink2",
          log: Log) -> pd.DataFrame:
    """Score target genotypes with PLINK2 using the effects in the sumstats (per chromosome).

Parameters
----------
sumstats : pandas.DataFrame
    Summary statistics with CHR, POS, EA, NEA and BETA (the scoring model).
bfile, pfile, vcf : str, optional
    Target genotypes (PLINK1, PLINK2 or VCF); ``@`` is the chromosome.
study : str, optional
    Name used in the model and score file names.
out : str
    Output directory of the model and score files.
id_to_use : str, optional
    Variant ID column matched to the reference IDs; CHR, POS and alleles when omitted.
threads : int
    PLINK threads.
memory : int, optional
    PLINK memory limit (MB).
overwrite : bool
    Overwrite converted reference files.
mode : str, optional
    Extra ``--score`` modifiers (for example ``center``).
delete : bool
    Delete the per-chromosome model files.
plink, plink2 : str
    PLINK binaries.
log : Log
    Logger.

Returns
-------
pandas.DataFrame
    Per-sample score sums over chromosomes and SCORE1_AVG_recal (SCORE1_SUM / DENOM).
"""
    chrlist = list(sumstats["CHR"].unique())
    chrlist.sort()
    plink_log = ""
    bfile_prefix, plink_log, ref_bim, filetype = _process_plink_input_files(
                                                                chrlist=chrlist,
                                                                bfile=bfile,
                                                                pfile=pfile,
                                                                vcf=vcf,
                                                                plink_log=plink_log,
                                                                threads=threads,
                                                                log=log,
                                                                load_bim=False,
                                                                overwrite=overwrite,
                                                                plink=plink,
                                                                plink2=plink2)
    score_file_path_list =[]
    for index, chrom in enumerate(chrlist):
        chr_sumstats = sumstats.loc[sumstats["CHR"]==chrom,:]

        chr_sumstats_matched = _match_snpid_with_bim(chrom = chrom,
                                                     chr_sumstats = chr_sumstats,
                                                     bfile_prefix= bfile_prefix,
                                                     id_to_use=id_to_use,
                                                     log=log,filetype=filetype)

        model_path =   "{}/{}_{}.model".format(out.rstrip("/"),study, chrom)
        log.write("  -Model file is saved to : {} .".format(model_path))
        write_delimited(chr_sumstats_matched, model_path,sep="\t",index=None)

        score_file_path, plink_log = _run_calculate_prs(study=study,
                           chrom=chrom ,
                           model_path=model_path,
                           bfile_prefix=bfile_prefix,
                           threads=threads,
                           out=out,
                           plink_log=plink_log,
                           log=log,
                           memory=memory,
                           mode=mode,filetype=filetype,plink2=plink2)
        score_file_path_list.append(score_file_path)
        if delete == True:
            os.remove(model_path)
    combined_results_summary = _combine_all_chr_prs(score_file_path_list)
    return combined_results_summary




def _run_calculate_prs(
    study: str,
    chrom: int,
    model_path: str,
    bfile_prefix: str,
    threads: int,
    out: str,
    plink_log: str,
    log: Log,
    memory: Optional[int],
    filetype: str,
    plink2: str,
    mode: Optional[str] = None
) -> Tuple[str, str]:
    
    log.write(" -Calculating PRS for Chr {}...".format(chrom))
    prefix = bfile_prefix.replace("@", str(chrom))
    flags = ["--" + filetype, prefix, "--chr", str(chrom)]
    score_path, tool_log = _run_plink_score(
        model_path, flags, threads=threads, memory=memory, mode=mode, plink2=plink2, log=log,
    )
    return score_path, plink_log + tool_log + "\n"


def _run_plink_score(model_path, genotype_args, *, threads=1, memory=None, mode=None, plink2="plink2", log):
    """Run the common PLINK 2 score exchange for a prepared three-column model."""
    require_tool(plink2, "PLINK2", log=log)
    prefix = str(Path(model_path).with_suffix(""))
    args = [plink2, *genotype_args, "--score", str(model_path), "1", "2", "3", "header",
            *shlex.split(mode or ""), "cols=+scoresums,+denom", "ignore-dup-ids",
            "--threads", str(threads), "--out", prefix]
    if memory is not None:
        args.extend(("--memory", str(memory)))
    result = run_process(args, check=True)
    output = prefix + ".sscore"
    log.write(f" -Finished calculating PRS: {output}")
    return output, result.output



def _match_snpid_with_bim(
    chrom: int,
    chr_sumstats: pd.DataFrame,
    bfile_prefix: str,
    filetype: str,
    id_to_use: Optional[str] = None,
    *,
    log: Log
) -> pd.DataFrame:
    
    #load bim 
    log.write("   -#variants in model for Chr {} : {}".format(chrom, len(chr_sumstats))) 
    if filetype == "bfile":
        single_bim = _load_bim_single(chrom, bfile_prefix, log)
    else:
        single_bim = _load_pvar_single(chrom, bfile_prefix, log)
    if id_to_use is None:
        
        # create temp ID
        
        chr_sumstats = chr_sumstats.assign(_TEMP_ID=chr_sumstats["POS"].astype("Int64"))
        
        single_bim["_TEMP_ID"]=single_bim["POS_bim"].astype("Int64")

        # merge by pos
        chr_sumstats_bim = pd.merge(chr_sumstats, single_bim, on="_TEMP_ID", how="inner")
        chr_sumstats_bim["EA"] = categorical_safe_str(chr_sumstats_bim["EA"])
        chr_sumstats_bim["NEA"] = categorical_safe_str(chr_sumstats_bim["NEA"])
        
        # effect allele in NEA_bim or EA_bim
        if "NEA" in chr_sumstats.columns:
            # match both EA and NEA
            is_allele_perfect_match = (chr_sumstats_bim["EA"] == chr_sumstats_bim["EA_bim"]) & (chr_sumstats_bim["NEA"] == chr_sumstats_bim["NEA_bim"])
            is_allele_flipped_match = (chr_sumstats_bim["EA"] == chr_sumstats_bim["NEA_bim"])& (chr_sumstats_bim["NEA"] == chr_sumstats_bim["EA_bim"])
            is_allele_matched = is_allele_flipped_match | is_allele_perfect_match
        else:
            # match only EA
            is_allele_rough_match = (chr_sumstats_bim["EA"] == chr_sumstats_bim["EA_bim"]) | (chr_sumstats_bim["EA"] == chr_sumstats_bim["NEA_bim"])
            is_allele_matched = is_allele_rough_match   
    else:
        chr_sumstats_bim = pd.merge(chr_sumstats, single_bim, left_on=id_to_use, right_on="SNPID_bim", how="inner")
        ea = categorical_safe_str(chr_sumstats_bim["EA"])
        is_allele_matched = (ea == chr_sumstats_bim["EA_bim"]) | (ea == chr_sumstats_bim["NEA_bim"])
    
    matched_cols = ["SNPID_bim", "EA", "BETA"]
    
    matched_sumstats = chr_sumstats_bim.loc[is_allele_matched, matched_cols]
    log.write("   -#variants matched for Chr {} : {}".format(chrom, len(matched_sumstats))) 
    return matched_sumstats





def _combine_all_chr_prs(score_file_path_list: List[str], *, preserve_sample_ids=False) -> pd.DataFrame:
    combined_results = pd.DataFrame()
    read_options = {}
    if preserve_sample_ids:
        read_options = {
            "dtype": dict.fromkeys(("#FID", "IID", "#IID"), "string"),
            "keep_default_na": False,
            "na_values": dict.fromkeys(("ALLELE_CT", "DENOM", "NAMED_ALLELE_DOSAGE_SUM", "SCORE1_SUM", "SCORE1_AVG"), "NA"),
        }
    for score_file_path in score_file_path_list:
        score_file = read_delimited(score_file_path, sep="\t", **read_options)
        combined_results = pd.concat([combined_results, score_file],ignore_index=True)
        gc.collect()
    
    grouby_columns=[]
    if "#FID" in combined_results.columns:
        grouby_columns.append("#FID")
    if "IID" in combined_results.columns:
        grouby_columns.append("IID")
    if "#IID" in combined_results.columns:
        grouby_columns.append("#IID")

    combined_results_summary = combined_results.groupby(grouby_columns)[["ALLELE_CT","DENOM","NAMED_ALLELE_DOSAGE_SUM","SCORE1_SUM"]].sum()
    combined_results_summary["SCORE1_AVG_recal"] = combined_results_summary["SCORE1_SUM"] / combined_results_summary["DENOM"] 
    return combined_results_summary.reset_index()
