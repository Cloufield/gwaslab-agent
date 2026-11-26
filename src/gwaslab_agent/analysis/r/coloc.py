from gwaslab_agent.io.formats.tabular import read_delimited
from typing import Optional, Tuple
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import gc
import pandas as pd
from gwaslab_agent.analysis.ld_validation import read_ld_filelist, read_locus_ld
from gwaslab_agent.common.log import Log
from gwaslab_agent.common.errors import OpError
from gwaslab_agent.common.process import run_process
from gwaslab_agent.common.tools import require_tool


def _run_coloc_susie(
    filepath: Optional[str],
    *,
    r: str = "Rscript",
    types: Optional[Tuple[str, str]] = None,
    ns: Optional[Tuple[int, int]] = None,
    fillldna: bool = False,
    delete: bool = False,
    coloc_kwargs: str = "",
    susie_kwargs: str = "",
    d1_kwargs: str = "",
    d2_kwargs: str = "",
    out: Optional[str] = None,
    log: Log
) -> pd.DataFrame:
    """Run coloc.abf and coloc.susie (R) for every locus of a fine-mapping file list.

Parameters
----------
filepath : str or None
    File list written by ``analysis.ld_matrix._to_finemapping`` (columns STUDY, SNPID,
    LD_R_MATRIX, LOCUS_SUMSTATS); locus tables hold BETA_1/SE_1 and BETA_2/SE_2.
r : str
    Rscript executable.
types : tuple of str, optional
    coloc trait types of the two studies (``cc`` or ``quant``); ``("cc", "cc")`` when None.
ns : tuple of int
    Sample sizes of the two studies.
fillldna : bool
    Fill symmetric, off-diagonal LD NaN pairs with zero.
delete : bool
    Delete the per-locus result files after reading them.
coloc_kwargs, susie_kwargs, d1_kwargs, d2_kwargs : str
    Extra R arguments appended to ``coloc.susie``, ``runsusie`` and the two datasets.
out : str, optional
    Directory of the result files; next to the locus tables when None.
log : Log
    Logger.

Returns
-------
pandas.DataFrame
    coloc.abf and coloc.susie summaries of every locus (METHOD column).
"""
    log.write(" -Running coloc.susie from command line:")

    if filepath is None:
        log.write(" -File path is None.")
        return pd.DataFrame()
    
    if types is None:
        types = ("cc","cc")
    log.write(" -Phenotype types: {} and {}".format(types[0],types[1]))

    if ns is None:
        raise ValueError("ns (sample sizes of the two studies) is required")
    log.write(" -Ns: {} and {}".format(ns[0],ns[1]))

    filelist = read_ld_filelist(filepath)
    r_log=""
    # write R script
    locus_pip_cs = pd.DataFrame()

    require_tool(r, "R", log=log)

    for _, row in filelist.iterrows():
        gc.collect()
        checked = read_locus_ld(row, filepath, fillldna=fillldna, log=log)
        ld_r_matrix = str(checked.matrix_path)
        sumstats = str(checked.sumstats_path)

        if out is None:
            output_prefix = sumstats.replace(".sumstats.gz","")
        else:
            output_prefix = os.path.join(out, os.path.basename(sumstats.replace(".sumstats.gz","")))
        
        log.write(" -Running for: {} - {}".format(row["SNPID"],row["STUDY"] ))
        log.write("  -Locus sumstats:{}".format(sumstats))
        log.write("  -LD r matrix:{}".format(ld_r_matrix))
        log.write("  -output_prefix:{}".format(output_prefix))
        
        try:
            with TemporaryDirectory(prefix="gwaslab-coloc-ld-") as directory:
                staged_stats, staged_matrix = checked.stage_for_r(Path(directory), "locus")
                rscript='''
                library(coloc)

                df = read.csv({sumstats_path},sep="\t",header=TRUE,colClasses=c(SNPID="character"))

                R <- as.matrix(read.csv({ld_r_matrix_path},sep="\t",header=FALSE))

                rownames(R)<-df[,"SNPID"]
                colnames(R)<-df[,"SNPID"]

                D1 <- list( "LD"=R, "beta"=df[,"BETA_1"],"varbeta"=df[,"SE_1"]**2,"snp"=df[,"SNPID"],"position"=df[,"POS"],"type"="{type1}","N"={n1}{d1_kwargs})
                D2 <- list( "LD"=R, "beta"=df[,"BETA_2"],"varbeta"=df[,"SE_2"]**2,"snp"=df[,"SNPID"],"position"=df[,"POS"],"type"="{type2}","N"={n2}{d2_kwargs})

                abf <- coloc.abf(dataset1=D1,dataset2=D2)
                write.csv(t(data.frame(abf$summary)) , {abf_path}, row.names = FALSE)

                S1=runsusie(D1{susie_kwargs})
                S2=runsusie(D2{susie_kwargs})

                susie.res=coloc.susie(S1,S2{coloc_kwargs})

                write.csv(susie.res$summary, {susie_path}, row.names = FALSE)

                '''.format(sumstats_path=json.dumps(staged_stats),
                           ld_r_matrix_path=json.dumps(staged_matrix),
                            type1 = types[0],
                            n1 =ns[0],
                            d1_kwargs = d1_kwargs,
                            type2= types[1],
                            d2_kwargs = d2_kwargs,
                            n2= ns[1],
                            susie_kwargs = susie_kwargs,
                            coloc_kwargs = coloc_kwargs,
                            abf_path=json.dumps(output_prefix + ".coloc.abf"),
                            susie_path=json.dumps(output_prefix + ".coloc.susie"))

                log.write("  -coloc abf script: {}".format("coloc.abf(dataset1=D1,dataset2=D2)"))
                log.write("  -coloc susie script: {}".format("coloc.susie(S1,S2)"))

                script = Path(directory) / "coloc.R"
                script.write_text(rscript, encoding="utf-8")
                output = run_process([r, str(script)], check=True).output
            log.write(" Running coloc.SuSieR from command line...")
            r_log+= output + "\n"
            
            pip_cs = read_delimited("{}.coloc.abf".format(output_prefix), sep=",")
            if len(pip_cs)==0:
                 log.write("  -SuSieR result for {} is empty. Please check parameters.".format(output_prefix))
            else:
                pip_cs["LOCUS"] = row["SNPID"]
                pip_cs["STUDY"] = row["STUDY"]
                pip_cs["HIT1"] = row["SNPID"]
                pip_cs["METHOD"] = "abf"
                locus_pip_cs = pd.concat([locus_pip_cs,pip_cs],ignore_index=True)

            pip_cs = read_delimited("{}.coloc.susie".format(output_prefix), sep=",")
            if len(pip_cs)==0:
                 log.write("  -SuSieR result for {} is empty. Please check parameters.".format(output_prefix))
            else:
                pip_cs["LOCUS"] = row["SNPID"]
                pip_cs["STUDY"] = row["STUDY"]
                pip_cs["METHOD"] = "susie"
                locus_pip_cs = pd.concat([locus_pip_cs,pip_cs],ignore_index=True)
            
            
            if delete == True:
                os.remove("{}.coloc.susie".format(output_prefix))
                os.remove("{}.coloc.abf".format(output_prefix))
            else:
                log.write("  -coloc-abf result summary to: {}".format("{}.coloc.abf".format(output_prefix)))
                log.write("  -coloc-susie result summary to: {}".format("{}.coloc.susie".format(output_prefix)))
                
        except OpError as e:
            log.write(str(e))
    
    return locus_pip_cs
