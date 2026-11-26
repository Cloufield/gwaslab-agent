"""SuSiE-RSS fine-mapping (R package susieR) run through ``RScriptRunner``."""

from gwaslab_agent.io.formats.tabular import read_delimited
from typing import Optional, Union, Dict, Tuple
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import pandas as pd
from gwaslab_agent.common.log import Log
from gwaslab_agent.common.tools import require_r_package, require_tool
from gwaslab_agent.analysis.runners.r import RScriptRunner, RExecutionResult
from gwaslab_agent.analysis.runners.result_manager import ResultManager
from gwaslab_agent.common.paths import _path


def _prepare_paths(
    row: pd.Series,
    sumstats: str,
    study: str,
    output_dir: Optional[str],
    log: Log
) -> Dict[str, str]:
    """Prepare all file paths needed for SuSieR execution.
    
Parameters
        row: Row from filelist DataFrame
        sumstats: Path to locus sumstats file
        study: Study name
        output_dir: Output directory (if None, uses sumstats directory)
        log: Log instance
    
Returns
        Dict with keys: output_prefix, pipcs_file, diagnostic_file, 
                       pipcs_basename, diagnostic_basename, working_dir
"""
    # Determine output directory
    working_dir = output_dir if output_dir is not None else (
        os.path.dirname(sumstats) if os.path.dirname(sumstats) else "./"
    )
    
    # Generate output prefix (with or without base_name from sumstats)
    base_name = os.path.basename(sumstats).replace(".sumstats.gz", "").replace(".sumstats", "")
    if base_name:
        # base_name already contains study and locus information, so use it directly
        # and only add the analysis suffix
        with log.muted():
            output_prefix = _path(
                out=f"{base_name}_susie",
                directory=working_dir,
                log=log
            )
    else:
        with log.muted():
            output_prefix = _path(
                study=study,
                snpid=row["SNPID"],
                analysis="susie",
                directory=working_dir,
                log=log
            )
    
    # Generate full paths for output files
    with log.muted():
        pipcs_file_full = _path(
            out=output_prefix,
            suffix="pipcs",
            log=log
        )
    with log.muted():
        diagnostic_file_full = _path(
            out=output_prefix,
            suffix="png",
            log=log
        )
    
    # Get basenames for R script (files written relative to working_dir)
    pipcs_basename = os.path.basename(pipcs_file_full)
    diagnostic_basename = os.path.basename(diagnostic_file_full)
    
    return {
        "output_prefix": output_prefix,
        "pipcs_file": pipcs_file_full,
        "diagnostic_file": diagnostic_file_full,
        "pipcs_basename": pipcs_basename,
        "diagnostic_basename": diagnostic_basename,
        "working_dir": working_dir
    }


def _build_r_script(
    sumstats: str,
    ld_r_matrix: str,
    row: pd.Series,
    mode: str,
    n: Optional[Union[int, str]],
    max_iter: int,
    min_abs_corr: float,
    refine: str,
    L: int,
    susie_kwargs: str,
    pipcs_basename: str,
    diagnostic_basename: str
) -> Tuple[str, str]:
    """Build R script content for SuSieR execution.
    
Parameters
        sumstats: Path to sumstats file
        ld_r_matrix: Path to LD matrix file
        row: Row from filelist DataFrame
        mode: Mode for susie_rss ("z" or "bs")
        n: Sample size (or None to use mean from sumstats)
        max_iter: Maximum iterations
        min_abs_corr: Minimum absolute correlation
        refine: Refine parameter
        L: Number of effects
        susie_kwargs: Additional kwargs for susie_rss
        pipcs_basename: Basename for PIPCS output file
        diagnostic_basename: Basename for diagnostic image
    
Returns
        Tuple of (rscript_content, susie_rss_call_string)
"""
    # Determine input format based on mode
    if mode == "z":
        input_params = "z = sumstats$Z"
        kriging_input = "sumstats$Z"
    else:
        input_params = "bhat = sumstats$BETA,shat = sumstats$SE"
        kriging_input = "sumstats$BETA/sumstats$SE"
    
    # Build susie_rss call string for logging
    susie_rss_call = "susie_rss({}, n = {}, R = R, max_iter = {}, min_abs_corr={}, refine = {}, L = {}{})".format(
        input_params,
        n if n is not None else "n",
        max_iter,
        min_abs_corr,
        refine,
        L,
        susie_kwargs
    )
    
    # Build full R script
    rscript = '''
library(susieR)

sumstats <- read.csv({}, sep="\t", colClasses=c(SNPID="character"))
R <- as.matrix(read.csv({}, sep="\t", header=FALSE))

n <- {}

fitted_rss1 <- susie_rss({}, n = {}, R = R, max_iter = {}, min_abs_corr={}, refine = {}, L = {}{})

susie_fitted_summary <- summary(fitted_rss1)

output <- susie_fitted_summary$vars
output$SNPID <- sumstats$SNPID[susie_fitted_summary$vars$variable]
output$LOCUS <- {}
output$STUDY <- {}

write.csv(output, {}, row.names = FALSE)

png(filename={})
diagnostic <- kriging_rss({}, R, n=n)
diagnostic$plot
dev.off()
    '''.format(
        json.dumps(sumstats),
        json.dumps(ld_r_matrix),
        n if n is not None else "floor(mean(sumstats$N))",
        input_params,
        n if n is not None else "n",
        max_iter,
        min_abs_corr,
        refine,
        L,
        susie_kwargs,
        json.dumps(row["SNPID"]),
        json.dumps(row["STUDY"]),
        json.dumps(pipcs_basename),
        json.dumps(diagnostic_basename),
        kriging_input
    )
    
    return rscript, susie_rss_call


def _process_susie_result(
    result: RExecutionResult,
    result_manager: ResultManager,
    row: pd.Series,
    paths: Dict[str, str],
    delete: bool,
    show_diagnostic: bool,
    log: Log
) -> Optional[pd.DataFrame]:
    """Process successful SuSieR execution result.
    
Parameters
        result: Execution result from R script
        result_manager: ResultManager instance
        row: Row from filelist DataFrame
        paths: Path dictionary from _prepare_paths
        delete: Whether to delete output files after reading
        show_diagnostic: Whether to display diagnostic image
        log: Log instance
    
Returns
        DataFrame with results, or None if processing failed
"""
    if not result.success:
        return None
    
    pipcs_file = paths["pipcs_file"]
    
    # Read and process output file
    if pipcs_file not in result.output_files:
        log.warning("  -Expected output file not found: {}".format(pipcs_file))
        return None
    
    pipcs_path = result.output_files[pipcs_file]
    pip_cs = read_delimited(pipcs_path, sep=",", dtype={"SNPID": "string"})
    pip_cs["LOCUS"] = row["SNPID"]
    pip_cs["STUDY"] = row["STUDY"]
    
    # Show preview of results
    result_manager.preview_dataframe(pipcs_file, result=result, n_rows=3)
    
    # Handle file deletion
    if delete:
        os.remove(pipcs_path)
        log.write("  -Removed output file: {}".format(pipcs_path))
    else:
        log.write("  -SuSieR result summary to: {}".format(pipcs_file))
    
    # Display diagnostic image if requested
    if show_diagnostic:
        result_manager.show_image(
            paths["diagnostic_file"],
            result=result,
            title=f"SuSieR Diagnostic Plot - {row['SNPID']} ({row['STUDY']})"
        )
    
    return pip_cs


def _create_execution_log(
    result_manager: ResultManager,
    result: RExecutionResult,
    rscript: str,
    row: pd.Series,
    study: str,
    output_prefix: str,
    working_dir: str,
    r_path: str,
    log: Log
) -> None:
    """Create log file for R script execution.
    
Parameters
        result_manager: ResultManager instance
        result: Execution result
        rscript: R script content
        row: Row from filelist DataFrame
        study: Study name
        output_prefix: Output prefix
        working_dir: Working directory
        r_path: Path to Rscript executable
        log: Log instance
"""
    r_log_file = _path(
        study=study,
        snpid=row['SNPID'],
        analysis="susie",
        result_type="log",
        directory=working_dir,
        tmp=True,
        suffix="log",
        log=log
    )
    
    try:
        metadata = {
            "Study": study,
            "SNPID": row['SNPID'],
            "Output prefix": output_prefix
        }
        result_manager.create_r_log(
            result=result,
            script_content=rscript,
            log_file_path=r_log_file,
            working_dir=working_dir,
            metadata=metadata,
            r_path=r_path,
            package_name="susieR"
        )
    except Exception as e:  # noqa: BLE001 — saving the R log is optional; failure is logged
        log.warning("  -Could not save R log to file: {}".format(str(e)))


def _run_susie_rss(
    sumstats: pd.DataFrame,
    *,
    filelist: Optional[str],
    r: str = "Rscript",
    mode: str = "bs",
    out_dir: Optional[str] = None,
    max_iter: int = 100,
    min_abs_corr: float = 0.5,
    refine: bool = False,
    L: int = 10,
    fillldna: bool = False,
    n: Optional[int] = None,
    delete: bool = False,
    susie_args: str = "",
    log: Log,
    timeout: Optional[float] = None,
    show_diagnostic: bool = True
) -> pd.DataFrame:
    """Run SuSiE-RSS fine-mapping (susieR) for each locus of a fine-mapping file list.

Parameters
----------
sumstats : pandas.DataFrame
    Summary statistics; SNPID, CHR and POS are merged into the results.
filelist : str or None
    File list written by ``calculate_ld_matrix``/``extract_ld_matrix`` (columns SNPID,
    LD_R_MATRIX, LOCUS_SUMSTATS, STUDY). None returns an empty table.
r : str
    Rscript executable.
mode : str
    ``bs`` (BETA and SE) or ``z`` (Z scores) as susie_rss input.
out_dir : str, optional
    Output directory; defaults to the directory of each locus file.
max_iter : int
    Maximum number of IBSS iterations.
min_abs_corr : float
    Minimum absolute correlation (purity) of a credible set.
refine : bool
    Refine the fit to escape local optima.
L : int
    Maximum number of effects.
fillldna : bool
    Fill symmetric, off-diagonal LD NaN pairs with zero.
n : int, optional
    Sample size; the mean N of the locus file when omitted.
delete : bool
    Delete the per-locus result files after reading them.
susie_args : str
    Extra arguments appended to the ``susie_rss`` call (for example ``", coverage=0.9"``).
log : Log
    Logger.
timeout : float, optional
    Timeout of each R script (seconds).
show_diagnostic : bool
    Show the kriging diagnostic plot of each locus.

Returns
-------
pandas.DataFrame
    PIP and credible set index (CREDIBLE_SET_INDEX) per variant, with LOCUS, STUDY, CHR, POS.
"""
    if filelist is None:
        log.write(" -File path is None.")
        return pd.DataFrame()
    
    from gwaslab_agent.analysis.ld_validation import read_ld_filelist, read_locus_ld
    filelist_df = read_ld_filelist(filelist)
    locus_pip_cs = pd.DataFrame()
    
    require_tool(r, "R", log=log)
    require_r_package("susieR", r=r, log=log)
    
    # Initialize runners and managers
    runner = RScriptRunner(
        r=r,
        log=log,
        timeout=timeout,
        temp_dir=out_dir,
        cleanup=True
    )
    result_manager = ResultManager(log=log)
    
    # Process each locus
    for _, row in filelist_df.iterrows():
        
        checked = read_locus_ld(row, filelist, fillldna=fillldna, log=log)
        study = row["STUDY"]
        ld_r_matrix = str(checked.matrix_path)
        locus_sumstats = str(checked.sumstats_path)
        
        # Prepare paths
        paths = _prepare_paths(row, locus_sumstats, study, out_dir, log)
        
        log.write(" -Running for: {} - {}".format(row["SNPID"], row["STUDY"]))
        log.write("  -Locus sumstats:{}".format(locus_sumstats))
        log.write("  -LD r matrix:{}".format(ld_r_matrix))
        log.write("  -output_prefix:{}".format(paths["output_prefix"]))
        
        with TemporaryDirectory(prefix="gwaslab-susie-ld-") as directory:
            staged_stats, staged_matrix = checked.stage_for_r(Path(directory), "locus")
            # Build R script
            rscript, susie_rss_call = _build_r_script(
                sumstats=staged_stats,
                ld_r_matrix=staged_matrix,
                row=row,
                mode=mode,
                n=n,
                max_iter=max_iter,
                min_abs_corr=min_abs_corr,
                refine="TRUE" if refine else "FALSE",
                L=L,
                susie_kwargs=susie_args,
                pipcs_basename=paths["pipcs_basename"],
                diagnostic_basename=paths["diagnostic_basename"]
            )

            log.write("  -SuSieR script: {}".format(susie_rss_call))

            # Execute R script
            log.write("  -Running SuSieR from command line...")
            with log.muted():  # the R runner's own lines stay in the log, not on screen
                result = runner.execute(
                    script_content=rscript,
                    expected_outputs=[paths["pipcs_file"], paths["diagnostic_file"]],
                    temp_prefix=f"susie_{study}_{row['SNPID']}",
                    temp_suffix=".R",
                    timeout=timeout,
                    working_dir=paths["working_dir"]
                )

        # Trace result
        result_manager.trace(
            result=result,
            identifier=row['SNPID'],
            parameters={
                "study": study,
                "locus": row["SNPID"],
                "output_prefix": paths["output_prefix"]
            }
        )
        
        # Create execution log
        _create_execution_log(
            result_manager=result_manager,
            result=result,
            rscript=rscript,
            row=row,
            study=study,
            output_prefix=paths["output_prefix"],
            working_dir=paths["working_dir"],
            r_path=r,
            log=log
        )
        
        # Process results
        pip_cs = _process_susie_result(
            result=result,
            result_manager=result_manager,
            row=row,
            paths=paths,
            delete=delete,
            show_diagnostic=show_diagnostic,
            log=log
        )
        
        if pip_cs is not None:
            locus_pip_cs = pd.concat([locus_pip_cs, pip_cs], ignore_index=True)
    
    # Finalize results    
    if not locus_pip_cs.empty:
        locus_pip_cs = locus_pip_cs.rename(columns={
            "variable": "N_SNP",
            "variable_prob": "PIP",
            "cs": "CREDIBLE_SET_INDEX"
        })
        locus_pip_cs = pd.merge(
            locus_pip_cs,
            sumstats[["SNPID", "CHR", "POS"]],
            on="SNPID",
            how="left"
        )
    
    return locus_pip_cs


def _get_cs_lead(pipcs: pd.DataFrame) -> pd.DataFrame:
    """Extract lead variants from credible sets.
    
Parameters
        pipcs: DataFrame with PIPCS results
    
Returns
        DataFrame with lead variants (highest PIP per credible set)
"""
    leads = pipcs.loc[pipcs["CREDIBLE_SET_INDEX"] > 0, :]
    # Stable: of tied PIPs, the first row of the credible set is the lead.
    leads = leads.sort_values(by="PIP", ascending=False, kind="stable").drop_duplicates(
        subset=["STUDY", "LOCUS", "CREDIBLE_SET_INDEX"]
    )
    return leads
