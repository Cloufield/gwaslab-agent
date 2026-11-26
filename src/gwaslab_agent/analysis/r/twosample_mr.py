"""TwoSampleMR adapter for the explicit R backend."""

from __future__ import annotations

import json
import os
from pathlib import Path

import pandas as pd

from gwaslab_agent.analysis.runners.r import RScriptRunner
from gwaslab_agent.common.errors import OpError
from gwaslab_agent.common.log import Log
from gwaslab_agent.common.tools import require_r_package
from gwaslab_agent.io.formats.tabular import write_delimited


def _r_string(value: Path | str) -> str:
    """Quote an R string literal, including Windows paths and study names."""
    return json.dumps(str(value), ensure_ascii=False)


def _mr_r_script(
    input_path: Path, *, exposure: str, outcome: str, methods: list[str], paths: dict[str, Path],
) -> str:
    arguments = ", ".join(_r_string(method) for method in methods)
    summaries = {
        "mr": f"mr(dat, method_list = c({arguments}))",
        "heterogeneity": "mr_heterogeneity(dat)",
        "pleiotropy": "mr_pleiotropy_test(dat)",
        "singlesnp": "mr_singlesnp(dat)",
        "leaveoneout": "mr_leaveoneout(dat)",
    }
    script = f"""
    library(TwoSampleMR)
    pair <- read.csv({_r_string(input_path)}, colClasses = c(SNPID = "character", EA = "character", NEA = "character"))
    format_study <- function(i, name, type) {{
        cols <- c("SNPID", "EA", "NEA", paste0(c("BETA", "SE", "EAF", "N"), "_", i))
        study <- pair[, cols]
        study$PHENO <- study$STUDY_ID <- name
        format_data(study, type = type, snp_col = "SNPID", beta_col = paste0("BETA_", i),
                    se_col = paste0("SE_", i), effect_allele_col = "EA", other_allele_col = "NEA",
                    eaf_col = paste0("EAF_", i), samplesize_col = paste0("N_", i),
                    phenotype_col = "PHENO", id_col = "STUDY_ID")
    }}
    dat <- harmonise_data(
        format_study(1, {_r_string(exposure)}, "exposure"),
        format_study(2, {_r_string(outcome)}, "outcome"), action = 1)
    """
    for key, expression in summaries.items():
        script += f"\n    write.csv({expression}, {_r_string(paths[key])}, row.names = FALSE)"
    return script


def _run_two_sample_mr_r(
    pair: pd.DataFrame, *, exposure: str, outcome: str, methods: list[str], r: str,
    paths: dict[str, Path], columns: dict[str, tuple[str, ...]], log: Log, report_versions: bool = False,
) -> dict[str, str | None]:
    r = os.fspath(r)
    if os.sep in r or (os.altsep and os.altsep in r):
        r = str(Path(r).expanduser().resolve())
    version = require_r_package("TwoSampleMR", r=r, log=log)
    work = next(iter(paths.values())).parent
    input_path = work / "instruments.csv"
    write_delimited(pair, input_path, index=False, sep=",")
    script = _mr_r_script(input_path, exposure=exposure, outcome=outcome, methods=methods, paths=paths)
    outputs = [str(path) for path in paths.values()]
    runtime = work / "r-version.txt"
    if report_versions:
        script += f'\n    writeLines(paste(R.version$major, R.version$minor, sep = "."), {_r_string(runtime)})'
        outputs.append(str(runtime))
    runner = RScriptRunner(r=r, log=log, timeout=None, temp_dir=str(work))
    result = runner.execute(script, expected_outputs=outputs,
                            temp_prefix="twosamplemr", working_dir=str(work))
    if not result.success:
        raise OpError("TwoSampleMR failed: " + "\n".join([*result.errors, result.output.strip()]).strip())
    # Some upstream functions return a data frame with no schema for insufficient SNPs.
    for key, path in paths.items():
        with path.open(encoding="utf-8") as file:
            empty_schema = file.readline().strip() in ("", '""')
        if empty_schema:
            write_delimited(pd.DataFrame(columns=columns[key]), path, index=False, sep=",")
    return {"TwoSampleMR": version, "R": runtime.read_text(encoding="utf-8").strip()} if report_versions else {}
