from gwaslab_agent.io.formats.tabular import read_delimited
from typing import Optional, Tuple, List, Dict
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd
from gwaslab_agent.analysis.ld_validation import (
    iter_study_ld,
    order_ld_studies,
    read_ld_filelist,
)
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.analysis.runners.r import RScriptRunner, RExecutionResult
from gwaslab_agent.analysis.runners.result_manager import ResultManager
from gwaslab_agent.common.paths import _path


def _prepare_paths(
    filelist: pd.DataFrame,
    output_dir: Optional[str],
    log: Log
) -> Dict[str, str]:
    """Prepare all file paths needed for MESuSiE execution.
    
Parameters
        filelist: DataFrame with study information
        output_dir: Output directory (if None, uses first sumstats directory)
        log: Log instance
    
Returns
        Dict with keys: output_prefix, pipcs_file, rds_file, diagnostic_files,
                       stacked_plot_file, working_dir, and basenames
"""
    # Determine output directory from first sumstats file
    first_sumstats = filelist.iloc[0]["LOCUS_SUMSTATS"]
    working_dir = output_dir if output_dir is not None else (
        os.path.dirname(first_sumstats) if os.path.dirname(first_sumstats) else "./"
    )
    
    # Get group and locus from first row
    group = filelist.iloc[0]["GROUP"]
    locus = filelist.iloc[0]["LOCUS"]
    
    # Generate output prefix using out parameter (since _path doesn't have 'group' parameter)
    with log.muted():
        output_prefix = _path(
            out=f"{group}_{locus}_mesusie",
            directory=working_dir,
            log=log
        )
    
    # Generate full paths for output files
    with log.muted():
        pipcs_file = _path(
            out=output_prefix,
            suffix="pipcs",
            log=log
        )
    with log.muted():
        rds_file = _path(
            out=output_prefix,
            suffix="rds",
            log=log
        )
    with log.muted():
        stacked_plot_file = _path(
            out=output_prefix,
            suffix="stacked_regions.png",
            log=log
        )
    with log.muted():
        cscs_index_file = _path(
            out=output_prefix,
            suffix="cscs_index",
            log=log
        )
    with log.muted():
        cspurity_file = _path(
            out=output_prefix,
            suffix="cspurity",
            log=log
        )
    with log.muted():
        cscs_category_file = _path(
            out=output_prefix,
            suffix="cscs_category",
            log=log
        )
    with log.muted():
        cscs_i_file = _path(
            out=output_prefix,
            suffix="cscs_i",
            log=log
        )
    with log.muted():
        cscs_snpid_file = _path(
            out=output_prefix,
            suffix="cscs_snpid",
            log=log
        )
    
    # Diagnostic files (one per study)
    diagnostic_files = []
    for index, row in filelist.iterrows():
        with log.muted():
            diagnostic_file = _path(
                out=f"{group}_{locus}_mesusie_diagnostic_{index}",
                suffix="png",
                directory=working_dir,
                log=log
            )
        diagnostic_files.append(diagnostic_file)
    
    # Get basenames for R script (files written relative to working_dir)
    pipcs_basename = os.path.basename(pipcs_file)
    rds_basename = os.path.basename(rds_file)
    stacked_plot_basename = os.path.basename(stacked_plot_file)
    cscs_index_basename = os.path.basename(cscs_index_file)
    cspurity_basename = os.path.basename(cspurity_file)
    cscs_category_basename = os.path.basename(cscs_category_file)
    cscs_i_basename = os.path.basename(cscs_i_file)
    cscs_snpid_basename = os.path.basename(cscs_snpid_file)
    diagnostic_basenames = [os.path.basename(f) for f in diagnostic_files]
    
    return {
        "output_prefix": output_prefix,
        "pipcs_file": pipcs_file,
        "rds_file": rds_file,
        "stacked_plot_file": stacked_plot_file,
        "cscs_index_file": cscs_index_file,
        "cspurity_file": cspurity_file,
        "cscs_category_file": cscs_category_file,
        "cscs_i_file": cscs_i_file,
        "cscs_snpid_file": cscs_snpid_file,
        "diagnostic_files": diagnostic_files,
        "pipcs_basename": pipcs_basename,
        "rds_basename": rds_basename,
        "stacked_plot_basename": stacked_plot_basename,
        "cscs_index_basename": cscs_index_basename,
        "cspurity_basename": cspurity_basename,
        "cscs_category_basename": cscs_category_basename,
        "cscs_i_basename": cscs_i_basename,
        "cscs_snpid_basename": cscs_snpid_basename,
        "diagnostic_basenames": diagnostic_basenames,
        "working_dir": working_dir,
        "group": group,
        "locus": locus
    }


def _build_r_script(
    filelist: pd.DataFrame,
    ns: List[int],
    paths: Dict[str, str],
    L: int = 10,
    mesusie_kwargs: str = ""
) -> Tuple[str, str]:
    """Build R script content for MESuSiE execution.
    
Parameters
        filelist: DataFrame with study information
        ns: List of sample sizes for each study
        paths: Path dictionary from _prepare_paths
        L: Number of effects (default: 10)
        mesusie_kwargs: Additional kwargs for meSuSie_core
    
Returns
        Tuple of (rscript_content, mesusie_call_string)
"""
    group = paths["group"]
    locus = paths["locus"]
    pipcs_basename = paths["pipcs_basename"]
    rds_basename = paths["rds_basename"]
    stacked_plot_basename = paths["stacked_plot_basename"]
    cscs_index_basename = paths["cscs_index_basename"]
    cspurity_basename = paths["cspurity_basename"]
    cscs_category_basename = paths["cscs_category_basename"]
    cscs_i_basename = paths["cscs_i_basename"]
    cscs_snpid_basename = paths["cscs_snpid_basename"]
    diagnostic_basenames = paths["diagnostic_basenames"]
    
    # Build MESuSiE call string for logging
    mesusie_call = "meSuSie_core(ld_list, summ_stat_list, L = {}{})".format(
        L,
        mesusie_kwargs
    )
    
    # Initialize R script
    r_script_init = '''
library(MESuSiE)
ld_list <- list()
summ_stat_list <- list()
    '''
    
    r_scripts_for_loading = [r_script_init]
    
    # Build loading section for each study
    study0 = None
    for index, row in filelist.iterrows():
        if index == 0:
            study0 = row["STUDY"]
        
        study = json.dumps(row["STUDY"])
        ld_r_matrix = row["LD_R_MATRIX"]
        sumstats = row["LOCUS_SUMSTATS"]
        n = ns[index]
        diagnostic_basename = diagnostic_basenames[index] if index < len(diagnostic_basenames) else f"diagnostic_{group}_{locus}_{index}.png"
        
        rscript = '''
sum{index} <- read.csv({sumstats}, sep="\t", colClasses=c(SNPID="character"))
sum{index}$SNP <- sum{index}$SNPID
sum{index}$Beta <- sum{index}$BETA
sum{index}$Se <- sum{index}$SE
sum{index}$Z <- sum{index}$BETA/sum{index}$SE
sum{index}$N <- {n}
ld{index} <- as.matrix(read.csv({ld_r_matrix}, sep="\t", header=FALSE))
rownames(ld{index}) <- colnames(ld{index}) <- sum{index}$SNPID
ld_list[[{study}]] <- ld{index}
summ_stat_list[[{study}]] <- sum{index}

png(filename={diagnostic_basename})
diagnostic <- kriging_rss(summ_stat_list[[{study}]]$Z, ld_list[[{study}]])
diagnostic$plot
dev.off()
        '''.format(
            index=index,
            study=study,
            n=n,
            sumstats=json.dumps(sumstats),
            ld_r_matrix=json.dumps(ld_r_matrix),
            diagnostic_basename=json.dumps(diagnostic_basename)
        )
        r_scripts_for_loading.append(rscript)
    
    rscript_loading = "".join(r_scripts_for_loading)
    
    # Build computing section
    rscript_computing = '''
MESuSiE_res <- {mesusie_call}
    '''.format(mesusie_call=mesusie_call)
    
    # Build output section
    rscript_output = '''
saveRDS(MESuSiE_res, file = "{rds_basename}")
pips <- cbind(summ_stat_list[[{study0}]]$SNP, summ_stat_list[[{study0}]]$CHR, summ_stat_list[[{study0}]]$POS, MESuSiE_res$pip_config)
colnames(pips)[1] <- "SNPID"
colnames(pips)[2] <- "CHR"
colnames(pips)[3] <- "POS"
pips <- data.frame(pips)
pips[c("CREDIBLE_SET_INDEX")] <- 0 
pips[c("CS_CATEGORY")] <- NA
for (i in 1:length(MESuSiE_res$cs$cs)) {{
    pips[MESuSiE_res$cs$cs[[i]], c("CREDIBLE_SET_INDEX")] <- i
    pips[MESuSiE_res$cs$cs[[i]], c("CS_CATEGORY")] <- MESuSiE_res$cs$cs_category[[i]]
}}
write.csv(pips, "{pipcs_basename}", row.names = FALSE)

write.csv(MESuSiE_res$cs$cs_index, "{cscs_index_basename}", row.names = FALSE)
write.csv(MESuSiE_res$cs$purity, "{cspurity_basename}", row.names = FALSE)
write.csv(MESuSiE_res$cs$cs_category, "{cscs_category_basename}", row.names = FALSE)

for (p in MESuSiE_res$cs$cs) {{
  write(p, "{cscs_i_basename}", append=TRUE, sep="\\t", ncolumns=10000000)
  write(summ_stat_list[[{study0}]]$SNP[p], "{cscs_snpid_basename}", append=TRUE, sep="\\t", ncolumns=10000000)
}}
    '''.format(
        rds_basename=rds_basename,
        study0=json.dumps(study0),
        pipcs_basename=pipcs_basename,
        cscs_index_basename=cscs_index_basename,
        cspurity_basename=cspurity_basename,
        cscs_category_basename=cscs_category_basename,
        cscs_i_basename=cscs_i_basename,
        cscs_snpid_basename=cscs_snpid_basename
    )
    
    # Build plotting section
    rscript_plotting = '''
png(filename="{stacked_plot_basename}")
MESuSiE_Plot(MESuSiE_res, ld_list, summ_stat_list)
dev.off()
    '''.format(stacked_plot_basename=stacked_plot_basename)
    
    rscript = rscript_loading + rscript_computing + rscript_output + rscript_plotting
    
    return rscript, mesusie_call


def _process_mesusie_result(
    result: RExecutionResult,
    result_manager: ResultManager,
    filelist: pd.DataFrame,
    paths: Dict[str, str],
    delete: bool,
    show_diagnostic: bool,
    log: Log
) -> Optional[pd.DataFrame]:
    """Process successful MESuSiE execution result.
    
Parameters
        result: Execution result from R script
        result_manager: ResultManager instance
        filelist: DataFrame with study information
        paths: Path dictionary from _prepare_paths
        delete: Whether to delete output files after reading
        show_diagnostic: Whether to display diagnostic images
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
    
    # Add locus information from first row
    pip_cs["LOCUS"] = filelist.iloc[0]["LOCUS"]
    pip_cs["GROUP"] = filelist.iloc[0]["GROUP"]
    
    # Show preview of results
    result_manager.preview_dataframe(pipcs_file, result=result, n_rows=3)
    
    # Handle file deletion
    if delete:
        os.remove(pipcs_path)
        log.write("  -Removed output file: {}".format(pipcs_path))
    else:
        log.write("  -MESuSiE result summary to: {}".format(pipcs_file))
    
    # Display diagnostic images if requested
    if show_diagnostic:
        for i, diagnostic_file in enumerate(paths["diagnostic_files"]):
            if diagnostic_file in result.output_files:
                result_manager.show_image(
                    diagnostic_file,
                    result=result,
                    title=f"MESuSiE Diagnostic Plot - {paths['locus']} (Study {i+1})"
                )
        
        # Also show stacked plot if available
        if paths["stacked_plot_file"] in result.output_files:
            result_manager.show_image(
                paths["stacked_plot_file"],
                result=result,
                title=f"MESuSiE Stacked Regions - {paths['locus']}"
            )
    
    return pip_cs


def _create_execution_log(
    result_manager: ResultManager,
    result: RExecutionResult,
    rscript: str,
    filelist: pd.DataFrame,
    paths: Dict[str, str],
    working_dir: str,
    r_path: str,
    log: Log
) -> None:
    """Create log file for R script execution.
    
Parameters
        result_manager: ResultManager instance
        result: Execution result
        rscript: R script content
        filelist: DataFrame with study information
        paths: Path dictionary from _prepare_paths
        working_dir: Working directory
        r_path: Path to Rscript executable
        log: Log instance
"""
    r_log_file = _path(
        out=f"{paths['group']}_{paths['locus']}_mesusie",
        result_type="log",
        directory=working_dir,
        tmp=True,
        suffix="log",
        log=log
    )
    
    try:
        metadata = {
            "Group": paths["group"],
            "Locus": paths["locus"],
            "N_studies": len(filelist),
            "Studies": ", ".join(filelist["STUDY"].unique().tolist()),
            "Output prefix": paths["output_prefix"]
        }
        result_manager.create_r_log(
            result=result,
            script_content=rscript,
            log_file_path=r_log_file,
            working_dir=working_dir,
            metadata=metadata,
            r_path=r_path,
            package_name="MESuSiE"
        )
    except Exception as e:  # noqa: BLE001 — saving the R log is optional; failure is logged
        log.warning("  -Could not save R log to file: {}".format(str(e)))


def _mesusie_ld_inputs(locus, rows, filepath, *, study_names, sizes, fillldna, log):
    rows = order_ld_studies(locus, rows, study_names, allow_study_labels=True)
    if "SUBSTUDY" not in rows:
        log.warning(f"Locus {locus}: inferred input study order from legacy STUDY labels")
    checked, locus_ns = [], []
    studies = iter_study_ld(locus, rows, filepath, sizes=sizes, fillldna=fillldna, log=log)
    for index, (inputs, _, _, n) in enumerate(studies):
        checked.append(inputs)
        locus_ns.append(n)
        rows.loc[index, ["LOCUS_SUMSTATS", "LD_R_MATRIX"]] = str(inputs.sumstats_path), str(inputs.matrix_path)
    return rows, checked, locus_ns


def _run_mesusie(
    filepath: Optional[str],
    r: str = "Rscript",
    ns: Optional[List[int]] = None,
    fillldna: bool = False,
    delete: bool = False,
    ncols: Optional[List[int]] = None,
    *, log: Log,
    study_names: List[str],
    timeout: Optional[float] = None,
    show_diagnostic: bool = True,
    L: int = 10,
    mesusie_kwargs: str = "",
    out: Optional[str] = None,
    reference_data: Optional[pd.DataFrame] = None,
    group_name: Optional[str] = None,
    study_name: Optional[str] = None
) -> pd.DataFrame:
    """Run cross-ancestry finemapping using MESuSiE from command line using the RScriptRunner framework.
    
Parameters
        filepath: Path to filelist containing study information
        r: Path to Rscript executable (default: "Rscript")
        ns: List of sample sizes for each study (default: None, uses ncols if provided)
        fillldna: Fill symmetric, off-diagonal LD NaN pairs with zero.
        delete: Delete output files after reading (default: False)
        ncols: List of sample sizes (alternative to ns, kept for compatibility)
        study_names: Study labels in input order
        log: Log instance (default: new Log)
        timeout: Timeout for R script execution in seconds (default: None)
        show_diagnostic: Show diagnostic images inline (IPython) or log their paths (default: True)
        L: Number of effects (default: 10)
        mesusie_kwargs: Additional kwargs for meSuSie_core (default: "")
        out: Output directory (default: None, uses sumstats directory)
        reference_data: Optional DataFrame with SNPID, CHR, POS for merging (default: None)
        group_name: Optional group name to add to results (default: None)
        study_name: Optional study name to add to results (default: None)
    
Returns
        DataFrame with finemapping results (processed with CHR/POS merged and GROUP/STUDY set if provided)
"""
    # Log citation
    log.write(" -Citation: Gao, B., & Zhou, X. (2024). MESuSiE enables scalable and powerful multi-ancestry fine-mapping of causal variants in genome-wide association studies. Nature genetics, 56(1), 170-179.")
    
    # Early return if no filepath
    if filepath is None:
        log.write(" -File path is None.")
        return pd.DataFrame()
    
    filelist = read_ld_filelist(filepath)
    if filelist.empty:
        return pd.DataFrame()
    if "GROUP" not in filelist:
        filelist["GROUP"] = group_name or "_".join(study_names)
    sizes = ns if ns is not None else ncols
    if sizes is not None and len(sizes) != len(study_names):
        raise InputError(f"Expected {len(study_names)} sample sizes, one per input study")
    by_locus = filelist.groupby("LOCUS", sort=False)

    # Initialize runners and managers (reused for all loci)
    runner = RScriptRunner(
        r=r,
        log=log,
        timeout=timeout,
        temp_dir=out,
        cleanup=True
    )
    result_manager = ResultManager(log=log)
    
    all_results = []
    
    for locus, locus_rows in by_locus:
        locus_rows, checked, locus_ns = _mesusie_ld_inputs(
            locus, locus_rows, filepath, study_names=study_names, sizes=sizes, fillldna=fillldna, log=log)
        log.write(f" -Locus {locus}, sample sizes: {locus_ns}")

        # Prepare paths for this locus
        paths = _prepare_paths(locus_rows, out, log)
        
        log.write("  -Running for group: {} - locus: {}".format(paths["group"], paths["locus"]))
        log.write("  -Number of studies: {}".format(len(locus_rows)))
        for index, row in locus_rows.iterrows():
            log.write("  -Study {}: {} - {}".format(index, row["STUDY"], row["SNPID"]))
            log.write("    -Locus sumstats: {}".format(row["LOCUS_SUMSTATS"]))
            log.write("    -LD r matrix: {}".format(row["LD_R_MATRIX"]))
        
        log.write("  -Output prefix: {}".format(paths["output_prefix"]))
        
        with TemporaryDirectory(prefix="gwaslab-mesusie-ld-") as directory:
            r_rows = locus_rows.copy()
            for index, data in enumerate(checked):
                r_rows.loc[index, ["LOCUS_SUMSTATS", "LD_R_MATRIX"]] = data.stage_for_r(Path(directory), f"study{index}")
            # Build R script for this locus
            rscript, mesusie_call = _build_r_script(
                filelist=r_rows,
                ns=locus_ns,
                paths=paths,
                L=L,
                mesusie_kwargs=mesusie_kwargs
            )

            log.write("  -MESuSiE script: {}".format(mesusie_call))

            # Collect all expected output files
            expected_outputs = [
                paths["pipcs_file"],
                paths["rds_file"],
                paths["stacked_plot_file"],
                paths["cscs_index_file"],
                paths["cspurity_file"],
                paths["cscs_category_file"],
                paths["cscs_i_file"],
                paths["cscs_snpid_file"]
            ] + paths["diagnostic_files"]

            # Execute R script
            log.write("  -Running MESuSiE from command line...")
            with log.muted():  # the R runner's own lines stay in the log, not on screen
                result = runner.execute(
                    script_content=rscript,
                    expected_outputs=expected_outputs,
                    temp_prefix=f"mesusie_{paths['group']}_{paths['locus']}",
                    temp_suffix=".R",
                    timeout=timeout,
                    working_dir=paths["working_dir"]
                )

        # Trace result
        result_manager.trace(
            result=result,
            identifier=f"{paths['group']}_{paths['locus']}",
            parameters={
                "group": paths["group"],
                "locus": paths["locus"],
                "n_studies": len(locus_rows),
                "output_prefix": paths["output_prefix"]
            }
        )
        
        # Create execution log
        _create_execution_log(
            result_manager=result_manager,
            result=result,
            rscript=rscript,
            filelist=locus_rows,
            paths=paths,
            working_dir=paths["working_dir"],
            r_path=r,
            log=log
        )
        
        # Process results
        pip_cs = _process_mesusie_result(
            result=result,
            result_manager=result_manager,
            filelist=locus_rows,
            paths=paths,
            delete=delete,
            show_diagnostic=show_diagnostic,
            log=log
        )
        
        if pip_cs is None:
            log.warning("  -Failed to process MESuSiE results for locus {}".format(locus))
            continue
        
        all_results.append(pip_cs)
        log.write("  -Completed locus {}: {} variants".format(locus, len(pip_cs)))
    
    # Combine all results
    if len(all_results) == 0:
        log.write(" -No results generated")
        return pd.DataFrame()
    
    combined_results = pd.concat(all_results, ignore_index=True)
    log.write(" -Combined results from {} loci: {} total variants".format(
        len(all_results), len(combined_results)
    ))
    
    # Post-process results: merge CHR/POS, set GROUP/STUDY, rename columns
    if not combined_results.empty:
        # Merge CHR and POS from reference data if not present
        if reference_data is not None:
            if "CHR" not in combined_results.columns or "POS" not in combined_results.columns:
                log.write(" -Merging CHR and POS from reference data...")
                combined_results = pd.merge(
                    combined_results,
                    reference_data[["SNPID", "CHR", "POS"]],
                    on="SNPID",
                    how="left"
                )
        
        # Set GROUP and STUDY columns if provided (overrides filelist values if provided)
        if group_name is not None:
            combined_results["GROUP"] = group_name
        if study_name is not None:
            combined_results["STUDY"] = study_name
        
        # Rename columns if needed (for compatibility)
        rename_map = {
            "cs": "CREDIBLE_SET_INDEX",
            "variable_prob": "PIP",
            "variable": "N_SNP"
        }
        for old_col, new_col in rename_map.items():
            if old_col in combined_results.columns and new_col not in combined_results.columns:
                combined_results = combined_results.rename(columns={old_col: new_col})
    
    return combined_results
