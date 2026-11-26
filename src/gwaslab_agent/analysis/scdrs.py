"""scDRS (single-cell disease relevance score), run from the command line."""
from typing import Dict, Optional
import os
import pandas as pd
from gwaslab_agent.common.errors import OpError
from gwaslab_agent.common.log import Log
from gwaslab_agent.common.process import run_process
from gwaslab_agent.io.formats.tabular import read_delimited


def _run_scdrs(
    sumstats: pd.DataFrame,
    *,
    scdrs: str = "scdrs",
    python: str = "python",
    study: str = "Study1",
    conda_env: Optional[str] = None,
    zscore_file: Optional[str] = None,
    out_file: Optional[str] = None,
    h5ad_file: Optional[str] = None,
    out_folder: Optional[str] = None,
    group_analysis: Optional[str] = None,
    gene_analysis: bool = False,
    gs_species: str = "human",
    h5ad_species: str = "human",
    flag_filter_data: bool = True,
    flag_raw_count: bool = True,
    munge_gs: bool = True,
    compute_score: bool = True,
    perform_downstream: bool = True,
    out_dir: str = "./",
    log: Log
) -> Dict[str, str]:
    """Run the scDRS munge-gs, compute-score and perform-downstream steps.

Parameters
----------
sumstats : pandas.DataFrame
    Summary statistics (not read; scDRS starts from the MAGMA z-score file).
scdrs : str
    scDRS command-line script.
python : str
    Python interpreter that runs ``scdrs``.
study : str
    Trait name used in output file names.
conda_env : str, optional
    Conda environment activated before running.
zscore_file : str, optional
    Gene z-score file (for example from MAGMA) for ``munge-gs``.
out_file : str, optional
    Gene-set file written by ``munge-gs``; ``<out_dir>/<study>.gs`` when omitted.
h5ad_file : str, optional
    Single-cell data (``.h5ad``).
out_folder : str, optional
    Output folder of ``compute-score`` and ``perform-downstream``; ``out_dir`` when omitted.
group_analysis : str, optional
    Cell annotation column for ``--group-analysis``.
gene_analysis : bool
    Run ``--gene-analysis``.
gs_species : str
    Species of the gene set.
h5ad_species : str
    Species of the single-cell data.
flag_filter_data : bool
    Filter cells and genes.
flag_raw_count : bool
    The single-cell data are raw counts.
munge_gs, compute_score, perform_downstream : bool
    Run ``munge-gs``, ``compute-score`` and ``perform-downstream``.
out_dir : str
    Output directory.
log : Log
    Logger.

Returns
-------
dict
    Paths of the outputs: ``gs_file`` and ``out_folder``.

Raises
------
OpError
    A scDRS step exits with a non-zero code.
"""
    log.write(" -Running scDRS from command line:")

    log.write(f" Output prefix: {out_dir}")
    if out_file is None:
        out_file = os.path.join(out_dir, f"./{study}.gs")
    if out_folder is None:
        out_folder = out_dir

    score_file = _score_file(out_folder, out_file, zscore_file, munge_gs, study)

    conda_env_string = "" if conda_env is None else f'eval "$(conda shell.bash hook)"\nconda activate {conda_env}\n'

    analysis_string = ""
    if group_analysis is not None:
        analysis_string = f"--group-analysis {group_analysis} "
    if gene_analysis == True:
        analysis_string += "--gene-analysis"

    bash_script=f'''#!/bin/bash
set -e
{conda_env_string}
'''

    if munge_gs==True:
        bash_script+=f'''
{python} {scdrs} munge-gs \
    --out-file {out_file} \
    --zscore-file {zscore_file} \
    --weight zscore \
    --n-max 1000

'''

    if compute_score==True:
        bash_script+=f'''
{python} {scdrs} compute-score \
    --h5ad-file {h5ad_file} \
    --h5ad-species {h5ad_species} \
    --gs-file {out_file} \
    --gs-species {gs_species} \
    --out-folder {out_folder} \
    --flag-filter-data {flag_filter_data} \
    --flag-raw-count {flag_raw_count} \
    --n-ctrl 1000 \
    --flag-return-ctrl-raw-score False \
    --flag-return-ctrl-norm-score True

'''

    if perform_downstream==True:
        bash_script+=f'''
{python} {scdrs} perform-downstream {analysis_string} \
    --h5ad-file {h5ad_file} \
    --score-file {score_file} \
    --out-folder {out_folder} \
    --min_genes 250 \
    --min_cells 50 \
    --knn_n_neighbors 15 \
    --knn_n_pcs 20 \
    --flag-filter-data {flag_filter_data} \
    --flag-raw-count {flag_raw_count}

'''
    log.write(f"Script: {bash_script}")

    log.write(" Running scDRS from command line...")
    result = run_process(["bash", "-c", bash_script])
    if not result.ok:
        log.write(result.output)
        raise OpError(f"scDRS failed (exit code {result.returncode}):\n{result.tail()}")
    return {"gs_file": out_file, "out_folder": out_folder}


def _score_file(out_folder: str, gs_file: str, zscore_file: Optional[str], munge_gs: bool, study: str) -> str:
    """``<out_folder>/<trait>.full_score.gz``, the file ``compute-score`` writes per gene-set trait.

    The trait comes from the ``TRAIT`` column of an existing gene-set file, or from the z-score
    file header when ``munge-gs`` writes the gene-set file in the same run; several traits use
    scDRS's ``@`` wildcard. ``study`` is used when neither file can be read.
    """
    traits: list = []
    if not munge_gs and gs_file is not None and os.path.exists(gs_file):
        traits = read_delimited(gs_file, usecols=["TRAIT"])["TRAIT"].astype("string").unique().tolist()
    elif zscore_file is not None and os.path.exists(zscore_file):
        # munge-gs names each trait after a z-score column (the first column holds the genes)
        traits = read_delimited(zscore_file, nrows=0).columns[1:].tolist()
    if len(traits) == 0:
        traits = [study]
    trait = traits[0] if len(traits) == 1 else "@"
    return os.path.join(out_folder, f"{trait}.full_score.gz")
