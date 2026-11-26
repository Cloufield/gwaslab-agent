"""MAGMA gene and gene-set analysis, run from the command line."""

from gwaslab_agent.io.formats.tabular import write_delimited
from typing import Dict, Optional
import os
import pandas as pd
from gwaslab_agent.common.errors import OpError
from gwaslab_agent.common.log import Log
from gwaslab_agent.common.process import run_process
from gwaslab_agent.ops.filter import filter_variants


def _run_magma(
    sumstats: pd.DataFrame,
    *,
    magma: str = "magma",
    study: str = "Study1",
    exclude_hla: bool = True,
    window_up_kb: int = 35,
    window_down_kb: int = 10,
    id_to_use: str = "rsID",
    ref: Optional[str] = None,
    gene_loc: Optional[str] = None,
    set_annot: Optional[str] = None,
    out_dir: Optional[str] = None,
    delete: bool = True,
    build: str,
    log: Log
) -> Dict[str, str]:
    """Run MAGMA gene annotation, gene analysis and (optionally) gene-set analysis.

Parameters
----------
sumstats : pandas.DataFrame
    Summary statistics with CHR, POS, P, N and the variant ID column ``id_to_use``.
magma : str
    MAGMA executable.
study : str
    Output file name prefix.
exclude_hla : bool
    Drop variants in the HLA region first.
window_up_kb : int
    Upstream window around genes for annotation (kb).
window_down_kb : int
    Downstream window around genes for annotation (kb).
id_to_use : str
    Variant ID column (must match the reference panel IDs).
ref : str, optional
    PLINK binary prefix of the LD reference panel (``--bfile``).
gene_loc : str, optional
    Gene location file (``--gene-loc``).
set_annot : str, optional
    Gene-set file; runs the gene-set analysis when given.
out_dir : str, optional
    Output directory (default: current directory).
delete : bool
    Delete the temporary SNP location and P-value files.
build : str
    Genome build, for the HLA region.
log : Log
    Logger.

Raises
------
OpError
    A MAGMA step exits with a non-zero code.

Returns
-------
dict
    Paths of the MAGMA outputs (``genes_annot``, ``genes_out``, ``genes_raw``, and
    ``gsa_out`` with ``set_annot``).
"""
    log.write(" -Running magma from command line:")

    if exclude_hla==True:
        sumstats = filter_variants(sumstats, kind="hla", keep=False, log=log)

    out = os.path.join("./" if out_dir is None else out_dir, study)

    snploc="{}.rsid.chr.pos.tsv".format(out)
    pval="{}.rsid.p.n.tsv".format(out)

    log.write(f" -writing temp file for --snp-loc:{snploc}")
    loc_cols = [id_to_use, "CHR", "POS"]
    write_delimited(sumstats[loc_cols].dropna().rename(columns={id_to_use:"SNP"}), snploc,index=None, sep="\t")

    log.write(f" -writing temp file for --pval:{pval}")
    p_cols = [id_to_use, "P", "N"]
    write_delimited(sumstats[p_cols].dropna().rename(columns={id_to_use:"SNP"}), pval,index=None, sep="\t")

    window = "{},{}".format(window_up_kb, window_down_kb)
    log.write(f" --annotate window: {window}")
    log.write(f" --gene-loc: {gene_loc}")
    log.write(f" --bfile: {ref}")
    log.write(f" Output prefix: {out}")

    bash_script=f'''#!/bin/bash
set -e

{magma} --annotate window={window}  --snp-loc {snploc} --gene-loc {gene_loc} --out {out}

{magma} --bfile {ref} --pval {pval} ncol=N --gene-annot {out}.genes.annot --out {out}
'''
    outputs = {"genes_annot": f"{out}.genes.annot", "genes_out": f"{out}.genes.out", "genes_raw": f"{out}.genes.raw"}
    if set_annot is not None:
        bash_script+=f'''
{magma} --gene-results {out}.genes.raw --set-annot {set_annot} --out {out}
'''
        outputs["gsa_out"] = f"{out}.gsa.out"
    log.write(f"Script: {bash_script}")

    log.write(" Running magma from command line...")
    result = run_process(bash_script)
    if not result.ok:
        log.write(result.output)
        raise OpError(f"MAGMA failed (exit code {result.returncode}); temp files kept: {snploc}, {pval}\n"
                      f"{result.tail()}")
    if delete == True:
        os.remove(snploc)
        os.remove(pval)

    return outputs
