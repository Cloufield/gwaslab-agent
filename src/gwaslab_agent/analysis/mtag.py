from gwaslab_agent.io.formats.tabular import write_delimited
from typing import Optional, List, Dict
import shlex
import pandas as pd
from gwaslab_agent.common.errors import InputError, OpError
from gwaslab_agent.common.log import Log
from gwaslab_agent.common.process import run_process
from gwaslab_agent.common.paths import _path

def _run_mtag(sumstats_multi: pd.DataFrame,
                     *,
                     python: str = "python",
                     mtag: str = "",
                     study: str = "Group1",
                     special_flags: str = "",
                     ld_ref_panel: Optional[str] = None,
                     traits: Optional[List[str]] = None,
                     out_prefix: Optional[str] = None,
                     perfect_gencov: bool = False, 
                     equal_h2: bool = False, 
                     no_overlap: bool = False, 
                     fdr: bool = False,
                     n_min: int = 0,
                     nstudy: int = 2,
                     log: Log) -> Dict[str, str]:
    """Run MTAG (command line) on a wide table of ``nstudy`` studies.

Returns
-------
dict of str to str
    ``input_<i>`` (MTAG input tables) and ``prefix`` (MTAG output prefix).

Raises
------
InputError
    A ``rsID``/``CHR``/``POS``/``EA``/``NEA`` or ``Z_i``/``P_i``/``EAF_i``/``N_i`` column is missing.
OpError
    MTAG exits with a non-zero code.
"""
    log.write(" -Running MTAG from command line:")

    if traits is None:
         traits_to_form_string = [ 'trait_{}'.format(i+1) for i in range(nstudy)]
    else:
         traits_to_form_string = ['{}'.format(i) for i in traits]
    
    # snpid    chr    bpos    a1    a2    freq    z    pval    n
    
    output_snp_info_cols =["rsID","CHR","POS","EA","NEA"]
    needed = output_snp_info_cols + [f"{col}_{i+1}" for i in range(nstudy) for col in ["Z","P","EAF","N"]]
    missing = [col for col in needed if col not in sumstats_multi.columns]
    if missing:
        raise InputError(f"MTAG needs columns missing from the input: {', '.join(missing)}")
    sumstats_paths = []
    for i in range(nstudy):
        output_stats_cols=[]
        for col in ["Z","P","EAF","N"]:
            output_stats_cols.append("{}_{}".format(col, i+1))

        rename_dict = {
             "rsID":"snpid",
             "CHR":"chr",
             "POS":"bpos",
             "EA":"a1",
             "NEA":"a2",
             "EAF_{}".format( i+1) :"freq",
             "Z_{}".format( i+1)   :"z",
             "P_{}".format( i+1)   :"pval",
             "N_{}".format( i+1)   :"n",

        }
        csv_path = _path(study = study,
                    trait = traits_to_form_string[i],
                    suffix="tsv.gz")

        write_delimited(sumstats_multi[output_snp_info_cols+ output_stats_cols].rename(columns=rename_dict), csv_path, index=None,sep="\t")
        sumstats_paths.append(csv_path)
    
    if out_prefix is None:
        out_prefix = _path(study=study,
                           nstudy = nstudy)

    argv = [python, mtag] + shlex.split(special_flags or "")
    for flag, on in (("--perfect_gencov", perfect_gencov), ("--equal_h2", equal_h2),
                     ("--no_overlap", no_overlap), ("--fdr", fdr)):
        if on and flag not in argv:
            argv.append(flag)
    if ld_ref_panel is not None:
        argv += ["--ld_ref_panel", str(ld_ref_panel)]
    argv += ["--sumstats", ",".join(sumstats_paths), "--out", str(out_prefix),
             "--n_min", str(n_min), "--stream_stdout"]

    # run the program directly (no shell script, no background job); the log keeps the command
    log.write("MTAG command: {} ".format(shlex.join(argv)))

    log.write(" -Running MTAG from command line...")
    result = run_process(argv)
    log.write(result.output)
    if not result.ok:
        raise OpError(f"MTAG failed (exit code {result.returncode}):\n{result.tail()}")

    outputs = {"input_{}".format(i + 1): path for i, path in enumerate(sumstats_paths)}
    outputs["prefix"] = out_prefix
    return outputs
